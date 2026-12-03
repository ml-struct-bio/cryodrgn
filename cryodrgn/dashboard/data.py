"""Load heterogeneous-reconstruction outputs for dashboard UIs.

Mirrors the ``filter`` command for the dashboard pages.
"""

from __future__ import annotations

import os
import re
import threading
from dataclasses import dataclass, field
from functools import cached_property
from typing import Any, Callable

import numpy as np
import pandas as pd
import yaml
from scipy.spatial import transform

from cryodrgn import analysis, utils
from cryodrgn.dataset import TiltSeriesData
from cryodrgn.source import CsSource, ImageSource, StarfileSource


def list_z_epochs(workdir: str) -> list[int]:
    """Sorted epochs with both ``z.{{epoch}}.pkl`` and ``analyze.{{epoch}}/``
    under ``workdir``."""
    if not os.path.isdir(workdir):
        return []
    out: list[int] = []
    with os.scandir(workdir) as it:
        for entry in it:
            if not entry.is_file():
                continue
            m = re.fullmatch(r"z\.([0-9]+)\.pkl", entry.name)
            if not m:
                continue
            ep = int(m.group(1))
            if os.path.isdir(os.path.join(workdir, f"analyze.{ep}")):
                out.append(ep)
    return sorted(out)


def discover_analyzed_workdirs(parent: str) -> list[str]:
    """Direct subfolders of ``parent`` with at least one analyzed epoch.

    Each candidate must have a ``z.N.pkl`` next to an ``analyze.N/`` folder.
    """
    if not os.path.isdir(parent):
        return []
    out: list[str] = []
    try:
        names = sorted(os.listdir(parent), key=str.lower)
    except OSError:
        return []
    for name in names:
        path = os.path.join(parent, name)
        if os.path.isdir(path) and list_z_epochs(path):
            out.append(os.path.abspath(path))
    return out


TILT_NO_THUMBNAILS_MSG = (
    "Tilt-series data does not include single-particle thumbnails in this view."
)
TILT_ABINIT_NO_IMAGES_MSG = (
    "This is a tilt-series ab initio run: each point is a particle made of several "
    "tilt images, and the dashboard does not yet map particles to their images, so "
    "particle thumbnails are turned off for it."
)
TILT_ABINIT_NO_EXPORT_MSG = (
    "Selections cannot be saved for tilt-series ab initio runs yet: their --ind "
    "files list tilt images, and the dashboard does not yet convert the selected "
    "particles into tilt images."
)
TILT_ABINIT_NO_PLOT_INDS_MSG = (
    "index files of tilt-series ab initio runs may list tilt images, and the "
    "dashboard does not yet convert tilt images into particles."
)


# ``DashboardExperiment._tilt_map`` before the star file has been read.
_TILT_MAP_UNREAD: Any = object()


def is_tilt_series_abinit(train_configs: dict[str, Any]) -> bool:
    """True for a tilt-series (subtomogram averaging) ``cryodrgn abinit`` run.

    These runs do not set ``model_args.encode_mode``; they are marked by
    ``training.subtomogram_averaging``. Their ``z.N.pkl`` has one row per
    particle, while the particle stack, the CTF table and ``pose.N.pkl`` have
    one row per tilt image. Older configs store that tilt-image filter in
    ``ind``. Current abinit stores particle indices in ``ind`` and any
    tilt-image filter in ``tilt_ind``.
    """
    training = train_configs.get("training")
    return isinstance(training, dict) and bool(training.get("subtomogram_averaging"))


def configured_path(name: str | None, start_folder: str | None) -> str | None:
    """Where a file or folder that a run's configuration names is.

    cryoDRGN writes these paths absolute. A relative one, written by hand, is taken from
    ``start_folder``, the folder the dashboard was started in, when it is there, as the
    dashboard took it while it worked in that folder (``cryodrgn dashboard`` works in
    the root of the file system): ``.`` is that folder. Else it is left as it is, for
    what opens it to take from the current folder, as cryoDRGN takes it, or to fail
    with its error.
    """
    if not name or os.path.isabs(name) or not start_folder:
        return name

    there = os.path.join(start_folder, name)

    return there if os.path.exists(there) else name


class _StacksFoundFromTheStartFolder:
    """What ``open_particle_images`` adds to cryoDRGN's sources of .star and .cs files:
    a stack that one of them names and that cryoDRGN does not find where it looks (the
    current folder, then the ``datadir`` given in training, else the file's own folder)
    is looked for from ``start_folder``, the folder the dashboard was started in.
    """

    def __init__(self, path: str, *, start_folder: str | None, **options) -> None:
        self.start_folder = start_folder
        super().__init__(path, **options)

    def parse_filename(self, filename: str) -> str:
        try:
            return super().parse_filename(filename)
        except ValueError:  # cryoDRGN's "Cannot find file": its error, unless found
            if self.start_folder:
                there = os.path.join(self.start_folder, filename)

                if os.path.exists(there):
                    return there

            raise


class _StarfileStacks(_StacksFoundFromTheStartFolder, StarfileSource):
    """The particles of a .star file (``open_particle_images``)."""


class _CsStacks(_StacksFoundFromTheStartFolder, CsSource):
    """The particles of a cryoSPARC .cs file (``open_particle_images``)."""


def open_particle_images(
    particles: str, datadir: str = "", start_folder: str | None = None
) -> ImageSource:
    """The particle images of a run (``particles``, with the ``datadir`` it was trained
    with), opened lazily as cryoDRGN opens them; but a stack that a .star or .cs file
    names and that cryoDRGN does not find is also looked for from ``start_folder``, the
    folder the dashboard was started in. A run trained in a RELION or cryoSPARC project
    folder without ``--datadir`` names its stacks from that folder
    (``Extract/job007/...``), where cryoDRGN finds them only as the folder it runs in,
    and ``cryodrgn dashboard`` works in the root of the file system. A stack found
    nowhere fails with cryoDRGN's error.
    """
    sources = {".star": _StarfileStacks, ".cs": _CsStacks}
    source = sources.get(os.path.splitext(particles)[-1])

    if source is None:
        return ImageSource.from_file(particles, lazy=True, datadir=datadir)

    return source(particles, start_folder=start_folder, datadir=datadir, lazy=True)


@dataclass
class DashboardExperiment:
    """Everything the dashboard needs for scatter / pair-grid / image preview."""

    workdir: str
    epoch: int
    kmeans_folder_id: int
    plot_df: pd.DataFrame
    all_indices: np.ndarray
    train_configs: dict[str, Any]
    particles_path: str
    datadir: str
    enc_mode: str
    kmeans_labels: np.ndarray
    umap: np.ndarray | None
    pc: np.ndarray
    z: np.ndarray
    # Tilt-series ab initio run: rows are particles, images are per tilt.
    tilt_abinit: bool = False
    # The folder the dashboard was started in (None when unknown): the relative paths of
    # the run's configuration are taken from it first (``configured_path``), and the
    # stacks its particle file names are looked for there when cryoDRGN does not find
    # them.
    start_folder: str | None = None
    # Reads the tilt map of a tilt-series run from its star file. Parsing a large
    # star file is slow, so loading a run only stores how to do it:
    # ``tilt_by_particle`` calls this once, when a page first needs an image.
    tilt_map_loader: Callable[[], list[np.ndarray] | None] | None = field(
        default=None, repr=False, compare=False
    )
    _tilt_map: Any = field(
        default=_TILT_MAP_UNREAD, init=False, repr=False, compare=False
    )
    _tilt_map_lock: Any = field(
        default_factory=threading.Lock, init=False, repr=False, compare=False
    )
    _image_source: object | None = field(
        default=None, init=False, repr=False, compare=False
    )
    user_covariate_columns: list[str] = field(
        default_factory=list, init=False, repr=False, compare=False
    )
    # What pages keep of the run's files for the run as loaded, each with the stamp of
    # the files it was made from: the catalog of analyze's volumes, their markers and
    # the catalog's replies (``volume_slice_viewer``), the sampled table of the 3-D
    # landscape (``landscape_full_3d``). A run loaded again starts with none.
    kept: dict = field(default_factory=dict, init=False, repr=False, compare=False)
    # Held while ``kept`` is read or written: the server answers a page's requests in
    # threads of their own.
    kept_lock: Any = field(
        default_factory=threading.Lock, init=False, repr=False, compare=False
    )

    @cached_property
    def numeric_columns(self) -> list[str]:
        """Numeric ``plot_df`` columns except ``index``.

        Cached per instance; ``plot_df`` is fixed after load.
        """
        return [
            c
            for c in self.plot_df.select_dtypes(include=[np.number]).columns
            if c != "index"
        ]

    @cached_property
    def color_covariate_columns(self) -> list[str]:
        """Columns available for scatter colour (numeric plus user-loaded labels)."""
        out = list(self.numeric_columns)
        for c in self.user_covariate_columns:
            if c in self.plot_df.columns and c not in out:
                out.append(c)
        return out

    @property
    def tilt_by_particle(self) -> list[np.ndarray] | None:
        """Per particle id, star-file image indices, lowest dose first.

        ``None`` when this run is not a tilt series or its tilt groups do not
        match the plotted particles. The first call reads the star file.
        """
        if self._tilt_map is _TILT_MAP_UNREAD:
            with self._tilt_map_lock:
                if self._tilt_map is _TILT_MAP_UNREAD:
                    loader = self.tilt_map_loader
                    self._tilt_map = loader() if loader is not None else None
        return self._tilt_map

    @property
    def can_preview_particles(self) -> bool:
        """Whether the pages that show particle images are offered for this run.

        A tilt-series VAE run needs its tilt map for that. Every page asks this,
        so it must not be what reads the star file: until the map has been read
        the answer is whether there is one to read, afterwards whether it was
        usable. ``particle_images_unavailable`` reads the map and is exact.
        """
        if self.enc_mode != "tilt":
            return True
        if self._tilt_map is _TILT_MAP_UNREAD:
            return self.tilt_map_loader is not None
        return self._tilt_map is not None

    @property
    def particle_images_unavailable(self) -> str | None:
        """Why this run has no image per plotted row (``None`` when it has one).

        For a tilt-series ab initio run, row ``i`` of the table is particle ``i``
        but image ``i`` of the stack is a tilt image of some other particle, so
        showing it would be wrong rather than merely unhelpful. A parsed tilt
        map removes that refusal: the montage then uses the lowest-dose tilt.
        """
        if self.tilt_by_particle is not None:
            return None
        if self.enc_mode == "tilt":
            return TILT_NO_THUMBNAILS_MSG
        if self.tilt_abinit:
            return TILT_ABINIT_NO_IMAGES_MSG
        return None

    def image_stack_index(self, row_index: int, tilt: int = 0) -> int:
        """Stack index for plot row ``row_index``.

        Without a tilt map this is the dataset index. With one, ``tilt`` 0 is
        the lowest-dose image of that particle and larger values step up in dose.
        """
        particle = int(self.all_indices[int(row_index)])
        tilt_map = self.tilt_by_particle
        if tilt_map is None:
            return particle
        tilts = tilt_map[particle]
        if len(tilts) == 0:
            raise RuntimeError("This particle has no tilt images.")
        return int(tilts[min(max(int(tilt), 0), len(tilts) - 1)])

    def tilt_count_for_row(self, row_index: int) -> int:
        tilt_map = self.tilt_by_particle
        if tilt_map is None:
            return 1
        return len(tilt_map[int(self.all_indices[int(row_index)])])

    @property
    def selection_export_unavailable(self) -> str | None:
        """Why selected rows cannot be written as a dataset-index file (or ``None``)."""
        if self.tilt_abinit:
            return TILT_ABINIT_NO_EXPORT_MSG
        return None

    @property
    def analyze_dir(self) -> str:
        return os.path.join(self.workdir, f"analyze.{self.epoch}")

    @property
    def kmeans_dir(self) -> str:
        return os.path.join(self.analyze_dir, f"kmeans{self.kmeans_folder_id}")

    @property
    def weights_path(self) -> str:
        return os.path.join(self.workdir, f"weights.{self.epoch}.pkl")

    @property
    def z_pkl_path(self) -> str:
        return os.path.join(self.workdir, f"z.{self.epoch}.pkl")

    @property
    def landscape_dir(self) -> str:
        return os.path.join(self.workdir, f"landscape.{self.epoch}")

    @property
    def landscape_full_dir(self) -> str:
        return os.path.join(self.workdir, f"landscape_full.{self.epoch}")

    def particle_image_source(self):
        """Lazily opened particle stack shared by explorer thumbnail preload."""
        if self._image_source is None:
            self._image_source = open_particle_images(
                self.particles_path, self.datadir or "", self.start_folder
            )
        return self._image_source


def load_experiment(
    workdir: str,
    epoch: int = -1,
    kmeans: int = -1,
    start_folder: str | None = None,
) -> DashboardExperiment:
    """Build a :class:`DashboardExperiment` from a training output folder.

    When ``epoch`` is ``-1``, uses the latest epoch that has both ``z.N.pkl``
    and ``analyze.N/``. When ``kmeans`` is ``-1``, uses the first ``kmeans*``
    directory found under that analysis folder. ``start_folder`` is the folder the
    dashboard was started in: the relative paths of the run's configuration are taken
    from it first (``configured_path``), and the stacks of its particles are also
    looked for there (``open_particle_images``).
    """
    train_configs_file = os.path.join(workdir, "config.yaml")
    if not os.path.isfile(train_configs_file):
        raise ValueError("Missing config.yaml file in given output folder!")

    has_z_pkl = any(re.fullmatch(r"z\.[0-9]+\.pkl", fl) for fl in os.listdir(workdir))
    if not has_z_pkl:
        raise NotImplementedError(
            "Dashboard scatter views need heterogeneous outputs (z.N.pkl)."
        )

    with open(train_configs_file) as f:
        train_configs = yaml.safe_load(f)

    if epoch == -1:
        analyzed = list_z_epochs(workdir)
        if not analyzed:
            raise ValueError(
                "No epochs with analysis outputs — run `cryodrgn analyze` for at "
                f"least one epoch (need {workdir}/analyze.N/ next to z.N.pkl)."
            )
        epoch = max(analyzed)

    anlzdir = os.path.join(workdir, f"analyze.{epoch}")
    if not os.path.isdir(anlzdir):
        raise ValueError(
            f"No analysis available for epoch {epoch} — "
            f"first run `cryodrgn analyze {workdir} {epoch}`"
        )

    z = utils.load_pkl(os.path.join(workdir, f"z.{epoch}.pkl"))

    ds_args = train_configs["dataset_args"]
    pose_pkl = ds_args.get("poses") or os.path.join(
        workdir,
        f"pose.{epoch}.pkl",
    )
    # ``abinit --no-trans`` saves the rotations alone instead of a (rot, trans) pair.
    poses = utils.load_pkl(configured_path(pose_pkl, start_folder))
    if isinstance(poses, (tuple, list)):
        rot = poses[0]
        trans = poses[1] if len(poses) > 1 else None
    else:
        rot, trans = poses, None

    ctf_path = configured_path(ds_args["ctf"], start_folder)
    ctf_params = utils.load_pkl(ctf_path) if ctf_path is not None else None

    enc_mode = train_configs["model_args"].get("encode_mode", "autodec")

    ind_raw = ds_args["ind"]
    if isinstance(ind_raw, int):
        indices = slice(ind_raw)
    elif ind_raw is not None:
        indices = utils.load_pkl(configured_path(ind_raw, start_folder))
    else:
        indices = None

    imgs_fl = configured_path(ds_args["particles"], start_folder)
    datadir = configured_path(ds_args.get("datadir"), start_folder) or ""
    tilt_abinit = is_tilt_series_abinit(train_configs)
    images = None  # the particle images, when loading opens them

    if tilt_abinit:
        # Rows of z are particles. Older runs stored tilt-image indices in
        # ``ind``. Current abinit stores particle indices there and puts a
        # tilt-image list in ``tilt_ind`` when one was passed.
        all_indices = np.arange(z.shape[0])
    elif ctf_params is not None and enc_mode != "tilt":
        all_indices = np.arange(ctf_params.shape[0])
    elif enc_mode == "tilt":
        # ``z`` is one row per particle; ``all_indices`` are particle ids for the
        # explorer and selection export. Do not parse a large ``.star`` unless an
        # old config forces the legacy ``np.arange(n)`` → ``[ind]`` pattern.
        if indices is None:
            all_indices = np.arange(z.shape[0], dtype=np.int64)
        elif isinstance(indices, slice):
            n_particles = int(indices.stop)
            all_indices = np.arange(n_particles, dtype=np.int64)
            if n_particles != z.shape[0]:
                raise ValueError(
                    f"Tilt-series z has {z.shape[0]} rows but --ind kept "
                    f"{n_particles} particles."
                )
        else:
            all_indices = np.asarray(indices, dtype=np.int64).ravel()
            if all_indices.shape[0] != z.shape[0]:
                raise ValueError(
                    f"Tilt-series z has {z.shape[0]} rows but the particle "
                    f"index list has {all_indices.shape[0]} entries."
                )
    else:  # opened to count the particles, and kept for their images
        try:
            images = open_particle_images(imgs_fl, datadir, start_folder)
            n_images = len(images)
        except ValueError:  # cryoDRGN's "Cannot find file" under the datadir
            if not datadir:
                raise

            # A datadir that no longer holds them (a copy of the stacks, since
            # removed): counted where cryoDRGN looks without one, the folder of the
            # particle file, and not kept, so that their images fail with cryoDRGN's
            # error, which names the datadir.
            n_images = len(open_particle_images(imgs_fl, "", start_folder))
        all_indices = np.arange(n_images)

    # Per-tilt tables (CTF, poses) are sliced by tilt-image indices. A new
    # abinit config records those separately from particle ``ind``.
    table_indices = indices
    if tilt_abinit and "tilt_ind" in ds_args:
        tilt_raw = ds_args.get("tilt_ind")
        if isinstance(tilt_raw, int):
            table_indices = slice(tilt_raw)
        elif tilt_raw is not None:
            table_indices = utils.load_pkl(configured_path(tilt_raw, start_folder))
        else:
            table_indices = None
    if table_indices is not None:
        ctf_params = ctf_params[table_indices, :] if ctf_params is not None else None
        if not tilt_abinit and enc_mode != "tilt":
            all_indices = all_indices[table_indices]
        if "poses" in ds_args:
            rot = rot[table_indices, :, :]
            trans = trans[table_indices, :] if trans is not None else None

    pc, _ = analysis.run_pca(z)
    umap_path = os.path.join(anlzdir, "umap.pkl")
    umap = utils.load_pkl(umap_path) if os.path.isfile(umap_path) else None

    if kmeans == -1:
        kmeans_dirs = [
            d
            for d in os.listdir(anlzdir)
            if os.path.isdir(os.path.join(anlzdir, d))
            and re.match(r"^kmeans[0-9]+$", d)
        ]
        if not kmeans_dirs:
            raise RuntimeError("No k-means outputs found under the analysis folder.")
        kmeans_dir = os.path.join(anlzdir, kmeans_dirs[0])
    else:
        kmeans_dir = os.path.join(anlzdir, f"kmeans{kmeans}")
        if not os.path.isdir(kmeans_dir):
            raise ValueError(f"No k-means results for k={kmeans}.")

    km_match = re.search(r"kmeans(\d+)$", os.path.basename(kmeans_dir))
    kmeans_folder_id = int(km_match.group(1)) if km_match else kmeans

    kmeans_lbls = utils.load_pkl(os.path.join(kmeans_dir, "labels.pkl"))
    znorm = np.sum(z**2, axis=1) ** 0.5

    def read_tilt_map() -> list[np.ndarray] | None:
        """Tilt images of each particle (``DashboardExperiment.tilt_by_particle``).

        This parses the whole star file, which loading a run must not do.
        """
        from cryodrgn.dashboard.tilt_images import build_tilt_by_particle

        # The star rows the run read. Older abinit configs list them in ``ind``;
        # current ones list particles in ``ind`` or rows in ``tilt_ind``, which
        # abinit turns into rows as below. A config that does not fit its star
        # file gets no tilt map (no montage), never images of other particles.
        keep_tilts = indices if tilt_abinit else None
        if tilt_abinit and "tilt_ind" in ds_args:
            tilt_raw = ds_args.get("tilt_ind")
            if isinstance(tilt_raw, int):
                tilt_raw = np.arange(tilt_raw)
            elif tilt_raw is not None:
                tilt_raw = utils.load_pkl(configured_path(tilt_raw, start_folder))
            try:
                keep_tilts = TiltSeriesData.image_indices_for_abinit(
                    imgs_fl, ind_raw if isinstance(ind_raw, int) else indices, tilt_raw
                )
            except ValueError:
                return None
        tilt_map = build_tilt_by_particle(
            imgs_fl,
            n_particles=int(z.shape[0]) if tilt_abinit else None,
            keep_tilt_indices=keep_tilts,
        )
        if tilt_map is not None and enc_mode == "tilt":
            if len(all_indices) == 0 or int(np.max(all_indices)) >= len(tilt_map):
                return None
        return tilt_map

    if rot.shape[0] == z.shape[0]:
        plot_df = analysis.load_dataframe(
            z=z,
            pc=pc,
            euler=transform.Rotation.from_matrix(rot).as_euler("zyz", degrees=True),
            trans=trans,
            labels=kmeans_lbls,
            umap=umap,
            znorm=znorm,
        )
        if ctf_params is not None:
            plot_df["df1"] = ctf_params[:, 2]
            plot_df["df2"] = ctf_params[:, 3]
            plot_df["dfang"] = ctf_params[:, 4]
            plot_df["phase"] = ctf_params[:, 8]
    else:
        plot_df = analysis.load_dataframe(
            z=z, pc=pc, labels=kmeans_lbls, umap=umap, znorm=znorm
        )

    exp = DashboardExperiment(
        workdir=workdir,
        epoch=epoch,
        kmeans_folder_id=kmeans_folder_id,
        plot_df=plot_df,
        all_indices=all_indices,
        train_configs=train_configs,
        particles_path=imgs_fl,
        datadir=datadir,
        enc_mode=enc_mode,
        kmeans_labels=np.asarray(kmeans_lbls),
        umap=umap,
        pc=pc,
        z=z,
        tilt_abinit=tilt_abinit,
        start_folder=start_folder,
        tilt_map_loader=read_tilt_map if tilt_abinit or enc_mode == "tilt" else None,
    )
    # The particles were counted in it: their images do not look for the stacks again.
    exp._image_source = images

    return exp


def particle_image_array(
    exp: DashboardExperiment, row_index: int, tilt: int = 0
) -> np.ndarray:
    """Return a single 2D real-space image for dataframe row ``row_index``.

    ``tilt`` selects which exposure to read when the run is a tilt series.
    ``0`` is the lowest dose.
    """
    unavailable = exp.particle_images_unavailable
    if unavailable:
        raise RuntimeError(unavailable)
    g = exp.image_stack_index(int(row_index), tilt)
    img = exp.particle_image_source().images(g, as_numpy=True)
    if img.ndim == 3:
        img = img[0]
    return np.asarray(img, dtype=np.float32)
