"""Central cache ownership for dashboard experiment and preload state.

The process-wide :data:`EXPERIMENT_STORE` singleton holds loaded
:class:`~cryodrgn.dashboard.data.DashboardExperiment` instances, explorer
thumbnail preload batches, per-workdir epoch lists, and trajectory k-NN graph
arrays.  Invalidation is coordinated through :meth:`ExperimentStore.clear_all`
and :meth:`ExperimentStore.clear_preloads_for_experiment`.
"""

from __future__ import annotations

import os
import re
import threading

from cryodrgn.dashboard.data import DashboardExperiment, list_z_epochs, load_experiment

# A run folder, epoch and k-means id, and the folder the dashboard was started in (None
# when unknown), where the files the run names are also looked for: two dashboards of
# one process (a notebook's) started in two folders may find different files.
ExperimentKey = tuple[str, int, int, str | None]
# The thumbnails of a loaded run: its run folder, epoch, the id of the k-means folder it
# was loaded from (not the one asked for, -1 without ``--kmeans``) and the folder its
# dashboard was started in, then two axes and the rows they are taken from.
PreloadKey = tuple[str, int, int, str | None, str, str, tuple]
PreloadValue = tuple[list[int], list[str], float]
TrajGraphKey = tuple[str, int, int, int]
TrajGraphValue = tuple["np.ndarray", "np.ndarray", "_csr_matrix"]


def has_k_means_labels(workdir: str, epoch: int, kmeans: int = -1) -> bool:
    """Whether ``analyze.{epoch}`` holds the labels of the k-means folder that a run is
    loaded with (``load_experiment``): ``kmeans{kmeans}``, or with -1 the first folder
    named ``kmeans`` and a number that the analysis folder lists. ``cryodrgn analyze``
    makes the analysis folder first and writes the labels only after the PC volumes.
    """
    analysis = os.path.join(workdir, f"analyze.{int(epoch)}")

    if kmeans != -1:
        return os.path.isfile(
            os.path.join(analysis, f"kmeans{int(kmeans)}", "labels.pkl")
        )

    try:
        names = os.listdir(analysis)
    except OSError:
        return False

    folders = [
        name
        for name in names
        if re.match(r"^kmeans[0-9]+$", name)
        and os.path.isdir(os.path.join(analysis, name))
    ]

    return bool(folders) and os.path.isfile(
        os.path.join(analysis, folders[0], "labels.pkl")
    )


def can_be_loaded(workdir: str, epoch: int, kmeans: int = -1) -> bool:
    """Whether the run of ``epoch`` can be loaded now with the k-means id ``kmeans``: a
    ``z.{epoch}.pkl`` beside an ``analyze.{epoch}/`` that holds its k-means labels
    (``has_k_means_labels``).
    """
    z = os.path.join(workdir, f"z.{int(epoch)}.pkl")

    return os.path.isfile(z) and has_k_means_labels(workdir, epoch, kmeans)


class ExperimentStore:
    """Owns long-lived dashboard caches for a single server process."""

    def __init__(self) -> None:
        self.experiments: dict[ExperimentKey, DashboardExperiment] = {}
        self.preloads: dict[PreloadKey, PreloadValue] = {}
        self.traj_graph_neighbors: dict[TrajGraphKey, TrajGraphValue] = {}
        self._epochs_by_workdir: dict[tuple[str, int], tuple[int, list[int]]] = {}
        self._load_lock = threading.Lock()

    def get_experiment(
        self,
        workdir: str,
        epoch: int,
        kmeans: int,
        start_folder: str | None = None,
    ) -> DashboardExperiment:
        """Return a cached experiment, loading from disk on first access; what the run
        names is looked for from ``start_folder``, the folder the dashboard was started
        in, too (first, for the relative paths of its configuration: see
        ``load_experiment``), and the run is kept for that folder.
        """
        key: ExperimentKey = (workdir, int(epoch), int(kmeans), start_folder)
        exp = self.experiments.get(key)
        if exp is None:
            # The server is threaded and a page fires several requests at once; without
            # the lock each of them would read the run from disk and redo the PCA.
            with self._load_lock:
                exp = self.experiments.get(key)
                if exp is None:
                    exp = load_experiment(
                        workdir,
                        epoch=int(epoch),
                        kmeans=int(kmeans),
                        start_folder=start_folder,
                    )
                    self.experiments[key] = exp
        return exp

    def epochs_for_workdir(self, workdir: str, kmeans: int = -1) -> list[int]:
        """Epochs whose run can be loaded with the k-means id ``kmeans`` (-1: the first
        k-means folder of each analysis): a ``z.N.pkl`` beside an ``analyze.N/`` that
        holds the labels of that folder (``has_k_means_labels``). The list is kept with
        the time of the run folder read before it is listed: a ``z.N.pkl`` or
        ``analyze.N`` made or removed there changes that time, and the folder is listed
        again. Labels written into an ``analyze.N`` change no time of the run folder, so
        a list is kept only when every analysis listed has them, and never when it is
        empty: a folder with an analysis under way, or with no epoch to offer, is listed
        again at each call, so that the analysis is seen once it is done. Nor does
        removing them: a kept list may still offer an epoch whose k-means were removed
        since, so what takes an epoch to show looks at its labels again.
        """
        key = (workdir, int(kmeans))
        try:
            folder_time = os.stat(workdir).st_mtime_ns
        except OSError:
            folder_time = None
        cached = self._epochs_by_workdir.get(key)

        if cached is not None and cached[0] == folder_time:
            return cached[1]

        analysed = list_z_epochs(workdir)
        epochs = [ep for ep in analysed if has_k_means_labels(workdir, ep, kmeans)]

        if epochs and len(epochs) == len(analysed) and folder_time is not None:
            self._epochs_by_workdir[key] = (folder_time, epochs)
        else:
            self._epochs_by_workdir.pop(key, None)

        return epochs

    def loaded_epochs(
        self, workdir: str, kmeans: int, start_folder: str | None = None
    ) -> set[int]:
        """Epochs of this run folder whose run is loaded for this k-means id and this
        folder the dashboard was started in (``get_experiment``).
        """
        return {
            ep
            for wd, ep, km, start in list(self.experiments)
            if (wd, km, start) == (workdir, kmeans, start_folder)
        }

    def clear_epochs_for_workdir(self, workdir: str) -> None:
        """Drop the memoised epoch lists for one workdir (of each k-means id)."""
        for key in [key for key in list(self._epochs_by_workdir) if key[0] == workdir]:
            self._epochs_by_workdir.pop(key, None)

    def clear_preloads_for_experiment(self, exp: DashboardExperiment) -> int:
        """Drop the explorer's thumbnails of this loaded run: those kept for its run
        folder, epoch and k-means id, and the folder its dashboard was started in (the
        first four parts of a ``PreloadKey``). Those of a dashboard of this process
        started in another folder are kept, for its pages.
        """
        prefix = (
            exp.workdir,
            int(exp.epoch),
            int(exp.kmeans_folder_id),
            exp.start_folder,
        )
        to_drop = [k for k in list(self.preloads.keys()) if k[:4] == prefix]
        for key in to_drop:
            del self.preloads[key]
        return len(to_drop)

    def clear_all(self) -> None:
        """Drop experiments, preloads, and trajectory graph neighbours.

        A run that cannot be loaded again now stays (``can_be_loaded``): its epoch is
        off its run folder's list while its analysis is made again, and the pages that
        show it keep it in use until they switch themselves (``resolve_epoch``), not
        when another browser does. Such a run stays until its epoch is listed again (the
        next clear after that drops it), and in memory meanwhile: one whose analysis is
        removed for good stays as long as the process. Only the runs that go are taken
        out: a request between emptying the runs and putting back those that stay would
        find a run that stays missing.
        """
        gone = [
            key
            for key in list(self.experiments)
            if can_be_loaded(key[0], key[1], key[2])
        ]
        for key in gone:
            self.experiments.pop(key, None)
        self.preloads.clear()
        self.traj_graph_neighbors.clear()


EXPERIMENT_STORE = ExperimentStore()
