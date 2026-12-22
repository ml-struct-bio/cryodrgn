"""On-demand decoder volumes + ChimeraX static PNGs and rotating GIFs.

For the particle explorer. ChimeraX rendering lives in
:mod:`cryodrgn.dashboard.chimerax_animation` (shared with landscape vol-PCA and
trajectory creator).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import logging
import os
import re
import shutil
import tempfile
import threading
import time
from concurrent.futures import Future, ThreadPoolExecutor, wait
from dataclasses import dataclass
from typing import Sequence

import numpy as np
from cryodrgn.dashboard import chimerax_animation as cx
from cryodrgn.dashboard import decode_workers
from cryodrgn.dashboard.analyze_volume_options import (
    VolumeOptions,
    analyze_default_apix,
    analyze_volume_probe,
    ctf_parameters_file,
    header_options,
    options_from_analyze_volume,
)
from cryodrgn.dashboard.data import DashboardExperiment
from cryodrgn.dashboard.tempdirs import make_tempdir, session_root
from cryodrgn.dashboard.volume_caches import VolumeJobStore, VolumeMrcCache

# Re-export unified ChimeraX animation API (backward compatible).
DEFAULT_GIF_FRAMES = cx.DEFAULT_GIF_FRAMES
DEFAULT_CHIMERAX_PARALLEL = cx.DEFAULT_CHIMERAX_PARALLEL
GIF_DURATION_S = cx.GIF_DURATION_S
EXPLORER_GIF_DURATION_S = cx.EXPLORER_GIF_DURATION_S
explorer_rotation_gif_frames = cx.explorer_rotation_gif_frames
rotation_turn_y_increments = cx.rotation_turn_y_increments
LANDSCAPE_ROTATE_BATCH_MIN_TASKS = cx.LANDSCAPE_ROTATE_BATCH_MIN_TASKS
LANDSCAPE_ROTATE_MAX_VOL_PARALLEL = cx.LANDSCAPE_ROTATE_MAX_VOL_PARALLEL
PARALLEL_VOLUME_JOB_CAP = cx.PARALLEL_VOLUME_JOB_CAP
CHIMERAX_MAX_CONCURRENT_SLOTS = cx.CHIMERAX_MAX_CONCURRENT_SLOTS
ChimeraxViewTurn = cx.ChimeraxViewTurn
ChimeraxPngTask = cx.ChimeraxPngTask
LandscapeRotateSpec = cx.LandscapeRotateSpec
LandscapeStaticView = cx.LandscapeStaticView
chimerax_view_matrix_camera_arg = cx.chimerax_view_matrix_camera_arg
format_chimerax_view_matrix_display = cx.format_chimerax_view_matrix_display
chimerax_volume_color_spec = cx.chimerax_volume_color_spec
normalize_chimerax_view_turns = cx.normalize_chimerax_view_turns
chimerax_path = cx.chimerax_path
run_chimerax_cmds = cx.run_chimerax_cmds
parallel_jobs = cx.parallel_jobs
chimerax_animation_meta = cx.chimerax_animation_meta
mrc_to_rotating_gif = cx.mrc_to_rotating_gif
mrc_to_rotating_gif_single_session = cx.mrc_to_rotating_gif_single_session
batch_landscape_rotate_gifs = cx.batch_landscape_rotate_gifs
render_landscape_rotate_gifs = cx.render_landscape_rotate_gifs
render_landscape_cycle_static_views = cx.render_landscape_cycle_static_views
render_static_png = cx.render_static_png
render_static_pngs_parallel = cx.render_static_pngs_parallel
render_rotating_gif = cx.render_rotating_gif
landscape_rotate_render_strategy = cx.landscape_rotate_render_strategy
landscape_rotate_parallel_jobs = cx.landscape_rotate_parallel_jobs
_chimerax_render_cmds = cx._chimerax_render_cmds
_chimerax_rotation_session_cmds = cx._chimerax_rotation_session_cmds
_mpl_retrim_png = cx._mpl_retrim_png

logger = logging.getLogger(__name__)

_MONTAGE_SAFE_LETTERS: tuple[str, ...] = tuple(
    chr(c)
    for c in range(ord("A"), ord("Z") + 1)
    if c not in (ord("I"), ord("O"), ord("U"))
)


def montage_cell_label(idx: int) -> str:
    """Montage-style label for linear index ``idx`` (0-based).

    Matches the particle explorer grid.
    """
    idx = int(idx)
    if idx < 0:
        raise ValueError("montage_cell_label idx must be non-negative")
    letters = _MONTAGE_SAFE_LETTERS
    n = len(letters)
    if idx < n:
        return letters[idx]
    j = idx - n
    return letters[j // n] + letters[j % n]


_mrc_cache = VolumeMrcCache()
_job_store = VolumeJobStore()

# Test / diagnostic aliases (backward compatible).
_VOL_MRC_CACHE = _mrc_cache.entries
_VOL_CACHE_LOCK = _mrc_cache.lock
_VOL_CACHE_MAX_ENTRIES = _mrc_cache._max_entries

# The name of the thread that decodes a path drawn as it decodes, as tests see it.
PIPELINE_DECODE_THREAD = "cryodrgn-decode-while-drawing"

# The name of a volume of analyze's, and its number.
_VOLUME_NUMBER = re.compile(r"vol_(\d+)\.mrc")


def _vol_cache_evict_unlocked(token: str) -> None:
    _mrc_cache.evict_unlocked(token)


def _register_vol_mrc_cache(
    mrc_dir: str, vol_files: list[str], rows: tuple[int, ...]
) -> str:
    return _mrc_cache.register(mrc_dir, vol_files, rows)


def _cached_volume_numbers(
    name: str, numbers: object, n: int, *, distinct: bool = True
) -> list[int]:
    """The request's list ``name``: volumes of a decode's cache of ``n`` volumes, each
    by its place in the decode (from 0), and none twice when ``distinct``.
    """
    if not (
        isinstance(numbers, list)
        and numbers
        and all(
            isinstance(i, int) and not isinstance(i, bool) and 0 <= i < n
            for i in numbers
        )
        and (not distinct or len(set(numbers)) == len(numbers))
    ):
        raise ValueError(
            f"{name} must be a list of {'distinct ' if distinct else ''}numbers of "
            f"cached volumes (0 to {n - 1})."
        )

    return numbers


def hold_cached_volumes(token: str, cache_indices: list[int]) -> str:
    """Link the volumes ``cache_indices`` of a decode's cache into a folder of their
    own, in that order, and return the folder.

    A decode that keeps volumes of the decode before it holds them first: registering
    its own cache may make room by dropping the older one, and its files with it.
    """
    meta = _mrc_cache.require_meta(token)
    vol_files = list(meta["vol_files"])
    kept = _cached_volume_numbers("keep_cache_indices", cache_indices, len(vol_files))
    held_dir = make_tempdir(prefix="cryodrgn_trajectory_kept_")
    try:
        for i, number in enumerate(kept):
            src = vol_files[number]

            if not os.path.isfile(src):
                raise ValueError(
                    "Cached volume files are no longer available. Regenerate first."
                )

            dst = os.path.join(held_dir, f"kept_{i:05d}.mrc")
            try:
                os.link(src, dst)
            except OSError:  # a file system without links, or another one
                shutil.copy2(src, dst)
    except Exception:
        shutil.rmtree(held_dir, ignore_errors=True)
        raise

    return held_dir


def keep_held_volumes(token: str, held_dir: str, rows: list[int]) -> None:
    """Put the volumes held in ``held_dir`` (:func:`hold_cached_volumes`) into the cache
    ``token``, ahead of the volumes it has: ``rows`` are their slots on the path now,
    -1 for one that is not on it. The folder becomes part of the cache's own.
    """
    meta = _mrc_cache.require_meta(token)
    kept_dir = os.path.join(str(meta["mrc_dir"]), "kept")
    shutil.move(held_dir, kept_dir)
    names = [f"kept_{i:05d}.mrc" for i in range(len(rows))]
    _mrc_cache.put_first(
        token,
        [os.path.join(kept_dir, name) for name in names],
        tuple(int(r) for r in rows),
    )


def volume_cell_gif_from_cache(
    token: str,
    cell_index: int,
    *,
    rows_expected: tuple[int, ...],
    gif_frames: int | None = None,
    chimerax_cpus: int = DEFAULT_CHIMERAX_PARALLEL,
) -> bytes:
    """One rotating GIF from a .mrc path kept after montage PNG generation.

    See :func:`generate_montage_volume_pngs`.
    """
    chimerax_cpus = max(1, min(int(chimerax_cpus), 32))
    if gif_frames is None:
        gif_frames = explorer_rotation_gif_frames(chimerax_cpus)
    else:
        gif_frames = max(4, min(int(gif_frames), 120))
    # ``require_meta`` already holds ``_mrc_cache.lock`` (``_VOL_CACHE_LOCK``);
    # do not nest another acquire — ``threading.Lock`` is not re-entrant.
    meta = _mrc_cache.require_meta(token, rows_expected=rows_expected)
    vfs = meta["vol_files"]
    if cell_index < 0 or cell_index >= len(vfs):
        raise ValueError("cell_index out of range for cached volumes.")
    mrc_path = vfs[cell_index]
    with tempfile.TemporaryDirectory(
        prefix="cryodrgn_explorer_gif_", dir=session_root()
    ) as gif_dir:
        out_gif = os.path.join(gif_dir, "cell.gif")
        cx.render_rotating_gif(
            mrc_path,
            out_gif,
            gif_frames=gif_frames,
            ncpus=chimerax_cpus,
            gif_duration_s=EXPLORER_GIF_DURATION_S,
        )
        with open(out_gif, "rb") as fh:
            return fh.read()


def _box_and_pixel_size(path: str) -> tuple[tuple[int, int, int], float]:
    """The grid of an ``.mrc`` file, voxels along z, y and x, and its pixel size."""
    from cryodrgn.mrcfile import MRCHeader

    header = MRCHeader.parse(path)
    fields = header.fields

    return (int(fields["nz"]), int(fields["ny"]), int(fields["nx"])), header.apix


def _volume_order_files(
    volume_order: object, vol_files: list[str], analyze_volumes: dict[str, dict]
) -> list[str]:
    """The files ``volume_order`` names, in its order (``save_cached_volumes_to_dir``).

    Every volume of cryodrgn analyze named must have the grid and pixel size of the
    decoded volumes: copied beside them, it would be another map of the same path.
    """
    n = len(vol_files)
    if not (
        isinstance(volume_order, list)
        and volume_order
        and all(
            (isinstance(i, int) and not isinstance(i, bool) and 0 <= i < n)
            or (isinstance(i, str) and i in analyze_volumes)
            for i in volume_order
        )
    ):
        raise ValueError(
            f"volume_order must be a list of numbers of cached volumes (0 to {n - 1}) "
            "and ids of volumes of cryodrgn analyze."
        )

    named = sorted({i for i in volume_order if isinstance(i, str)})
    if named:
        if not os.path.isfile(vol_files[0]):
            raise ValueError(
                "Cached volume files are no longer available. Regenerate first."
            )

        box, apix = _box_and_pixel_size(vol_files[0])
        for vol_id in named:
            entry = analyze_volumes[vol_id]
            if not os.path.isfile(entry["path"]):
                raise ValueError(
                    f"The volume file of cryodrgn analyze for {entry['title']} is no "
                    f"longer there: {entry['path']}"
                )

            its_box, its_apix = _box_and_pixel_size(entry["path"])
            if its_box != box or abs(its_apix - apix) > 1e-4 * max(apix, its_apix):
                raise ValueError(
                    f"The volume of cryodrgn analyze for {entry['title']} is "
                    f"{'x'.join(map(str, its_box[::-1]))} voxels of {its_apix:g} Å, "
                    f"the decoded volumes {'x'.join(map(str, box[::-1]))} of "
                    f"{apix:g} Å: they cannot be saved as one path."
                )

    return [
        analyze_volumes[i]["path"] if isinstance(i, str) else vol_files[i]
        for i in volume_order
    ]


def save_cached_volumes_to_dir(
    token: str,
    out_dir: str,
    *,
    filename_prefix: str = "volume",
    volume_order: list | None = None,
    analyze_volumes: dict[str, dict] | None = None,
) -> list[str]:
    """Copy cached decoded ``.mrc`` files to a user-selected folder.

    The files are numbered in the order of ``volume_order``, one for each point of the
    path as it now visits them: a cached volume by its place in the decode (from 0),
    or a volume of cryodrgn analyze by its id among ``analyze_volumes`` (catalog
    entries by id, with ``path`` and ``title``), copied as it is once its grid and
    pixel size are found to be the decoded volumes'. A volume the path visits twice
    (one particle at two of its points) is written for both, and one it no longer
    visits is left out. Without the list, the cached volumes in the order they were
    decoded.

    Returns absolute output paths in save order.
    """
    if not out_dir:
        raise ValueError("Choose an output folder.")
    out_dir = os.path.abspath(out_dir)
    meta = _mrc_cache.require_meta(token)
    vol_files = list(meta["vol_files"])
    if not vol_files:
        raise ValueError("No cached volumes available to save.")

    if volume_order is not None:
        vol_files = _volume_order_files(volume_order, vol_files, analyze_volumes or {})

    os.makedirs(out_dir, exist_ok=True)
    saved_paths: list[str] = []
    for i, src in enumerate(vol_files, start=1):
        if not os.path.isfile(src):
            raise ValueError(
                "Cached volume files are no longer available. Regenerate first."
            )
        dst = os.path.join(out_dir, f"{filename_prefix}_{i:03d}.mrc")
        shutil.copy2(src, dst)
        saved_paths.append(dst)

    return saved_paths


def torch_cuda_available() -> bool:
    """True if ``torch.cuda.is_available()`` (import errors count as False)."""
    try:
        import torch

        return bool(torch.cuda.is_available())
    except Exception:
        return False


def explorer_volumes_eligible(exp: DashboardExperiment) -> bool:
    """GPU present, SPA (not tilt), and weights file exists for this epoch."""
    if not exp.can_preview_particles:
        return False
    if not torch_cuda_available():
        return False
    return os.path.isfile(exp.weights_path)


def _config_yaml_path(workdir: str) -> str:
    y = os.path.join(workdir, "config.yaml")
    if os.path.isfile(y):
        return y
    p = os.path.join(workdir, "config.pkl")
    if os.path.isfile(p):
        return p
    raise FileNotFoundError(f"No config.yaml or config.pkl under {workdir}")


def _is_drgnai_config(train_configs: dict) -> bool:
    return "data_norm_mean" in train_configs


def volume_job_progress_register(
    token: str,
    total: int,
    workers: int,
    phase: str,
    *,
    rerender: bool = False,
) -> None:
    _job_store.progress_register(token, total, workers, phase, rerender=rerender)


def volume_job_progress_set_done(token: str, done: int) -> None:
    _job_store.progress_set_done(token, done)


def volume_job_progress_snapshot(token: str) -> dict[str, object] | None:
    return _job_store.progress_snapshot(token)


def volume_job_progress_unregister(token: str) -> None:
    _job_store.progress_unregister(token)


def cuda_gpu_count_for_decode() -> int:
    """CUDA devices available for parallel trajectory volume decoding."""
    try:
        import torch

        if torch.cuda.is_available():
            return max(1, int(torch.cuda.device_count()))
    except Exception:
        pass
    return 1


def trajectory_volume_pipeline_enabled() -> bool:
    """Whether decode and ChimeraX render overlap for trajectory volumes."""
    raw = os.environ.get("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", "1").strip().lower()
    return raw not in ("0", "false", "no", "off")


def volume_job_progress_register_pipeline(
    token: str,
    total: int,
    *,
    n_gpus: int,
    n_cpus: int,
    display_total: int | None = None,
) -> None:
    _job_store.progress_register_pipeline(
        token, total, n_gpus=n_gpus, n_cpus=n_cpus, display_total=display_total
    )


def volume_job_progress_update_pipeline(
    token: str,
    *,
    decode_done: int | None = None,
    render_done: int | None = None,
) -> None:
    _job_store.progress_update_pipeline(
        token, decode_done=decode_done, render_done=render_done
    )


def volume_job_partial_register(token: str, total: int) -> None:
    _job_store.partial_register(token, total)


def volume_job_partial_set_image(token: str, index: int, png_bytes: bytes) -> None:
    _job_store.partial_set_image(token, index, png_bytes)


def volume_job_partial_update_decode(token: str, decode_done: int) -> None:
    _job_store.partial_update_decode(token, decode_done)


def volume_job_partial_mark_complete(
    token: str, view_matrix: str | None = None
) -> None:
    _job_store.partial_mark_complete(token, view_matrix)


def volume_job_partial_snapshot(token: str) -> dict[str, object] | None:
    return _job_store.partial_snapshot(token)


def volume_job_partial_unregister(token: str) -> None:
    _job_store.partial_unregister(token)


def _vol_mrc_index_from_name(name: str) -> int | None:
    m = re.search(r"vol_(\d+)", name)
    if not m:
        return None
    return int(m.group(1)) - 1


def _scan_decoded_mrc_paths(mrc_dir: str) -> dict[int, str]:
    """The decoded volumes in ``mrc_dir`` by their index, in the order of the indices
    (not the folder's, which is the file system's): those found together are drawn in
    the order of the path.
    """
    out: dict[int, str] = {}
    if not os.path.isdir(mrc_dir):
        return out
    with os.scandir(mrc_dir) as it:
        for entry in it:
            if not entry.is_file():
                continue
            idx = _vol_mrc_index_from_name(entry.name)
            if idx is not None:
                out[idx] = entry.path

    return dict(sorted(out.items()))


_MRC_HEADER_BYTES = 1024


def _ready_decoded_mrc_paths(
    mrc_map: dict[int, str],
    stable_sizes: dict[str, int],
) -> tuple[dict[int, str], dict[str, int]]:
    """Return MRC paths whose on-disk size has stabilized (decode finished writing)."""
    ready: dict[int, str] = {}
    next_sizes: dict[str, int] = {}
    for idx, path in mrc_map.items():
        try:
            size = os.path.getsize(path)
        except OSError:
            continue
        next_sizes[path] = size
        if size >= _MRC_HEADER_BYTES and stable_sizes.get(path) == size:
            ready[idx] = path
    return ready, next_sizes


def _count_vol_mrc_in_dir(mrc_dir: str) -> int:
    if not os.path.isdir(mrc_dir):
        return 0
    n = 0
    with os.scandir(mrc_dir) as it:
        for entry in it:
            if entry.is_file() and re.search(r"vol_\d+", entry.name):
                n += 1
    return n


def _run_decode_with_mrc_progress(
    mrc_dir: str,
    n_total: int,
    progress_token: str | None,
    decode_fn,
) -> None:
    if not progress_token:
        decode_fn()
        return

    stop = threading.Event()

    def _watch() -> None:
        while not stop.is_set():
            volume_job_progress_set_done(progress_token, _count_vol_mrc_in_dir(mrc_dir))
            if _count_vol_mrc_in_dir(mrc_dir) >= n_total:
                break
            time.sleep(0.15)
        volume_job_progress_set_done(progress_token, n_total)

    watcher = threading.Thread(target=_watch, daemon=True)
    watcher.start()
    try:
        decode_fn()
    finally:
        stop.set()
        watcher.join(timeout=2.0)
        volume_job_progress_set_done(progress_token, n_total)


def _count_png_in_dir(png_dir: str) -> int:
    if not os.path.isdir(png_dir):
        return 0
    n = 0
    with os.scandir(png_dir) as it:
        for entry in it:
            if entry.is_file() and entry.name.lower().endswith(".png"):
                n += 1
    return n


def _run_chimerax_render_with_png_progress(
    png_dir: str,
    n_total: int,
    progress_token: str | None,
    *,
    n_cpus: int,
    rerender: bool,
    render_fn,
) -> None:
    if not progress_token:
        render_fn()
        return

    volume_job_progress_register(
        progress_token, n_total, n_cpus, "chimerax", rerender=rerender
    )
    stop = threading.Event()

    def _watch() -> None:
        while not stop.is_set():
            volume_job_progress_set_done(progress_token, _count_png_in_dir(png_dir))
            if _count_png_in_dir(png_dir) >= n_total:
                break
            time.sleep(0.15)
        volume_job_progress_set_done(progress_token, n_total)

    watcher = threading.Thread(target=_watch, daemon=True)
    watcher.start()
    try:
        render_fn()
    finally:
        stop.set()
        watcher.join(timeout=2.0)
        volume_job_progress_set_done(progress_token, n_total)


def _coerce_z_decode_matrix(z_values: np.ndarray, zdim: int) -> np.ndarray:
    """Return ``z_values`` as ``(n, zdim)`` for ``np.savetxt`` / ``eval_vol``."""
    z_values = np.asarray(z_values, dtype=np.float64)
    zdim = int(zdim)
    if zdim < 1:
        raise ValueError(f"zdim must be positive; got {zdim}.")
    if z_values.ndim == 1:
        if z_values.size == zdim:
            z_values = z_values.reshape(1, zdim)
        elif z_values.size % zdim != 0:
            raise ValueError(
                f"z_values length {z_values.size} is not a multiple of zdim {zdim}."
            )
        else:
            z_values = z_values.reshape(-1, zdim)
    elif z_values.ndim == 2:
        if z_values.shape[1] != zdim:
            raise ValueError(
                f"z_values must have zdim {zdim}; got shape {z_values.shape}."
            )
    else:
        raise ValueError(f"z_values must be 1D or 2D; got shape {z_values.shape}.")
    return z_values


@dataclass(frozen=True)
class DecodeRun:
    """What a decode needs of a run: its folder, the epoch of the weights it uses, the
    latent dimension, the training configuration, and the options analyze made the
    run's volumes with, which the decode follows (``volume_options_of``).

    Decodes run in the decode workers (:mod:`cryodrgn.dashboard.decode_workers`),
    which are sent this and nothing else of the run. The loaded run
    (``DashboardExperiment``) holds a lock, which cannot be pickled, and the run's
    tables, which the workers do not read.
    """

    workdir: str
    epoch: int
    zdim: int
    train_configs: dict
    options: VolumeOptions = VolumeOptions()

    @classmethod
    def of(cls, exp: DashboardExperiment) -> "DecodeRun":
        run = cls(exp.workdir, int(exp.epoch), int(exp.z.shape[1]), exp.train_configs)

        return dataclasses.replace(run, options=volume_options_of(exp, run))


# Guards the two tables only, never held across a decode: a run whose options are known
# is not kept waiting by another run's decode of its point.
_OPTIONS_LOCK = threading.Lock()
_OPTIONS_OF_RUNS: dict[tuple, VolumeOptions] = {}

# One lock for each key: the first decode that needs the options works them out, and
# the others of that key wait for it.
_OPTIONS_WORKED_OUT: dict[tuple, threading.Lock] = {}


def _file_stamp(path: str) -> tuple | None:
    try:
        st = os.stat(path)
    except OSError:
        return None

    return st.st_mtime_ns, st.st_size


def volume_options_of(exp: DashboardExperiment, run: DecodeRun) -> VolumeOptions:
    """The options analyze made this run's volumes with, for its decodes to follow
    (:mod:`cryodrgn.dashboard.analyze_volume_options`): read from a volume of
    analyze's, the k-means folder the dashboard shows first, and reproduced by a decode
    of its point. Worked out once for each weights, configuration and volume, as the
    files are (two folders that link them share it); a run with no volume of analyze's
    is decoded with analyze's defaults. When the decode of the point fails, so does the
    decode that asked (the next one tries again): its volumes would not be analyze's.
    """
    key, probe = _options_key(exp, run)
    with _OPTIONS_LOCK:
        if key in _OPTIONS_OF_RUNS:
            return _OPTIONS_OF_RUNS[key]

        working_out = _OPTIONS_WORKED_OUT.setdefault(key, threading.Lock())

    with working_out:
        with _OPTIONS_LOCK:
            if key in _OPTIONS_OF_RUNS:  # worked out meanwhile
                return _OPTIONS_OF_RUNS[key]

        # An error is not kept: tried again.
        options = _work_out_options(run, probe, exp.start_folder)
        with _OPTIONS_LOCK:
            _OPTIONS_OF_RUNS[key] = options

        return options


def _options_key(exp: DashboardExperiment, run: DecodeRun) -> tuple:
    """What a run's options are kept under (its weights, configuration and analyze's
    volume, as the files are), and analyze's volume and point they are worked out from
    (``analyze_volume_probe``; ``None`` for a run of which analyze made no volume).
    Analyze's defaults are kept for the file of CTF parameters their pixel size is read
    from, as it is (the run may name it from the folder the dashboard was started in).
    """
    probe = analyze_volume_probe(exp.analyze_dir, first=(exp.kmeans_dir,))
    weights = os.path.realpath(os.path.join(run.workdir, f"weights.{run.epoch}.pkl"))

    if probe:
        source = ("volume", os.path.realpath(probe[0]), _file_stamp(probe[0]))
    else:
        ctf = ctf_parameters_file(run.workdir, run.train_configs, exp.start_folder)
        source = ("defaults", os.path.realpath(run.workdir), exp.start_folder)
        source += (os.path.realpath(ctf), _file_stamp(ctf)) if ctf else (None, None)

    key = (
        weights,
        _file_stamp(weights),
        json.dumps(run.train_configs, sort_keys=True, default=str),
        source,
    )

    return key, probe


def eval_vol_options_of(exp: DashboardExperiment) -> list[str]:
    """The options of ``cryodrgn eval_vol`` that make this run's volumes as analyze made
    its own, as the decodes follow them (``volume_options_of``): those worked out
    already, if a decode has, else those a header of analyze's volumes shows (no
    decode: the pixel size, box and crop); and the number of analyze's first volume
    when it is not 1.
    """
    run = DecodeRun(exp.workdir, int(exp.epoch), int(exp.z.shape[1]), exp.train_configs)
    key, probe = _options_key(exp, run)
    with _OPTIONS_LOCK:
        options = _OPTIONS_OF_RUNS.get(key)

    if probe is None:
        if options is None:
            apix = analyze_default_apix(
                run.workdir, run.train_configs, exp.start_folder
            )
            options = VolumeOptions(apix=apix)

        return options.eval_vol_args()

    if options is None:
        options = header_options(probe[0], full_box=_full_box(run))

    args = options.eval_vol_args()
    folder = os.path.dirname(probe[0])
    numbers = [
        int(m.group(1)) for m in map(_VOLUME_NUMBER.fullmatch, os.listdir(folder)) if m
    ]
    first = min(numbers)  # of analyze's names, whichever volume the options came from

    if first != 1:
        args += ["--vol-start-index", f"{first}"]

    return args


def _full_box(run: DecodeRun) -> int | None:
    """The box of the run's decoder; ``None`` for a DRGN-AI run, which analyze decodes
    at its own box only.
    """
    if _is_drgnai_config(run.train_configs):
        return None

    return int(run.train_configs["lattice_args"]["D"]) - 1


def _work_out_options(
    run: DecodeRun, probe, start_folder: str | None = None
) -> VolumeOptions:
    """The options of ``volume_options_of``, from ``probe`` (analyze's volume and its
    point, or ``None``): the decode of the point and the comparison run in the first
    GPU's decode worker, which writes in a folder of this process's. Without a probe,
    analyze's defaults, with the folder the dashboard was started in (``start_folder``)
    for a relative path of the CTF parameters.
    """
    if probe is None:
        options = VolumeOptions(
            apix=analyze_default_apix(run.workdir, run.train_configs, start_folder)
        )
        logger.info(
            "%s has no volume of analyze's: decodes follow its defaults (%s).",
            run.workdir,
            options.describe(),
        )

        return options

    path, z = probe
    work_dir = make_tempdir(prefix="cryodrgn_decode_probe_")
    try:
        probe_args = (_decode_raw_volume, run, path, z, _full_box(run), work_dir)
        options, reproduced = decode_workers.call(0, _options_in_a_worker, *probe_args)
    except Exception as err:  # not kept: the next decode tries again
        raise RuntimeError(
            f"Could not work out the options analyze made {path} with, which "
            f"decodes follow: {err}"
        ) from err
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    if reproduced:
        logger.info(
            "Decodes of %s follow analyze's %s: %s.",
            run.workdir,
            path,
            options.describe(),
        )
    else:
        logger.warning(
            "A decode of the point of analyze's %s does not reproduce it: "
            "decodes follow its header only (%s).",
            path,
            options.describe(),
        )

    return options


def _options_in_a_worker(decode, run: DecodeRun, path: str, z, full_box, work_dir):
    """In a decode worker: the options analyze made the volume ``path`` with, and
    whether they reproduce it, worked out as ``options_from_analyze_volume`` does from
    decodes of its point ``z`` by ``decode`` (``_decode_raw_volume``, or a test's
    stand-in) in ``work_dir``.
    """
    return options_from_analyze_volume(
        path,
        lambda apix, downsample: decode(
            run, z, apix=apix, downsample=downsample, work_dir=work_dir
        ),
        full_box=full_box,
    )


def _decode_raw_volume(
    run: DecodeRun,
    z: np.ndarray,
    *,
    apix: float,
    downsample: int | None,
    work_dir: str | None = None,
) -> np.ndarray:
    """The volume at ``z`` as ``cryodrgn eval_vol`` makes it before it processes it,
    at this pixel size and box, on the GPU of the decode worker it runs in (the CPU
    without one), written for a moment in a folder of ``work_dir``.
    """
    import torch

    device = 0 if torch.cuda.is_available() else None

    if _is_drgnai_config(run.train_configs):
        from cryodrgn import models_ai as models

        vg = _drgnai_volume_generator(run, device_id=device or 0)
        vol = models.eval_volume_method(
            vg.hypervolume,
            vg.lattice,
            vg.zdim,
            vg.data_norm,
            zval=np.asarray(z),
            radius=vg.radius_mask,
        )

        return vol.cpu().numpy().astype(np.float32)

    from cryodrgn.commands import eval_vol
    from cryodrgn.mrcfile import parse_mrc

    with tempfile.TemporaryDirectory(
        prefix="cryodrgn_decode_probe_", dir=work_dir or session_root()
    ) as out_dir:
        zfile = os.path.join(out_dir, "z_values.txt")
        np.savetxt(zfile, np.asarray(z, dtype=np.float64).reshape(1, -1))
        argv = [
            os.path.join(run.workdir, f"weights.{run.epoch}.pkl"),
            "--config",
            _config_yaml_path(run.workdir),
            "--zfile",
            zfile,
            "-o",
            out_dir,
            "--Apix",
            f"{apix}",
        ]

        if downsample:
            argv += ["-d", f"{downsample}"]

        if device is not None:
            argv += ["--device", f"{device}"]

        parser = argparse.ArgumentParser()
        eval_vol.add_args(parser)
        eval_vol.main(parser.parse_args(argv))
        vol, _ = parse_mrc(os.path.join(out_dir, "vol_001.mrc"))

        return np.asarray(vol, dtype=np.float32)


def _decode_z_values_classic(
    run: DecodeRun,
    z_values: np.ndarray,
    out_dir: str,
    device: int = 0,
    vol_start_index: int = 1,
) -> None:
    """Decode arbitrary z-values to ``.mrc`` volumes using classic cryoDRGN."""
    from cryodrgn import analysis

    os.makedirs(out_dir, exist_ok=True)
    z_values = _coerce_z_decode_matrix(z_values, run.zdim)
    zfile = os.path.join(out_dir, f"z_values_{int(vol_start_index):04d}.txt")
    np.savetxt(zfile, z_values)
    weights = os.path.join(run.workdir, f"weights.{run.epoch}.pkl")
    cfg = _config_yaml_path(run.workdir)
    analysis.gen_volumes(
        weights,
        cfg,
        zfile,
        out_dir,
        device=device,
        vol_start_index=vol_start_index,
        **run.options.gen_volumes_kwargs(),
    )


def _drgnai_volume_generator(run: DecodeRun, device_id: int = 0):
    """Build a DRGN-AI ``VolumeGenerator`` from checkpoint + train config."""
    import torch

    from cryodrgn import models_ai as models
    from cryodrgn.analysis_drgnai import VolumeGenerator
    from cryodrgn.lattice import Lattice

    ckpt_path = os.path.join(run.workdir, f"weights.{run.epoch}.pkl")
    try:
        checkpoint = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    except TypeError:
        checkpoint = torch.load(ckpt_path, map_location="cpu")
    hypervolume_params = checkpoint["hypervolume_params"]
    hypervolume = models.HyperVolume(**hypervolume_params)
    hypervolume.load_state_dict(checkpoint["hypervolume_state_dict"])
    hypervolume.eval()
    if torch.cuda.is_available():
        device = torch.device(f"cuda:{int(device_id)}")
    else:
        device = torch.device("cpu")
    hypervolume.to(device)

    lattice = Lattice(
        checkpoint["hypervolume_params"]["resolution"],
        extent=0.5,
        device=device,
    )
    zdim = int(checkpoint["hypervolume_params"]["z_dim"])
    radius_mask = checkpoint.get("output_mask_radius")
    tc = run.train_configs
    data_norm = (
        float(tc.get("data_norm_mean", 0.0)),
        float(tc.get("data_norm_std", 1.0)),
    )
    # As analyze makes a DRGN-AI run's volumes: of its options, only these two count.
    vg = VolumeGenerator(
        hypervolume,
        lattice,
        zdim,
        invert=run.options.invert,
        radius_mask=radius_mask,
        data_norm=data_norm,
        vol_start_index=1,
        apix=run.options.apix,
    )
    return vg


def _decode_z_values_drgnai(
    run: DecodeRun,
    z_values: np.ndarray,
    out_dir: str,
    *,
    device: int = 0,
    vol_start_index: int = 1,
) -> None:
    """Decode arbitrary z-values to ``.mrc`` volumes using DRGN-AI."""
    from cryodrgn import models_ai as models
    from cryodrgn.mrcfile import write_mrc

    os.makedirs(out_dir, exist_ok=True)
    z_values = _coerce_z_decode_matrix(z_values, run.zdim)
    vg = _drgnai_volume_generator(run, device_id=device)
    vol_start_index = int(vol_start_index)
    for i, z in enumerate(z_values):
        out_mrc = "{}/{}{:03d}.mrc".format(out_dir, "vol_", i + vol_start_index)
        vol = models.eval_volume_method(
            vg.hypervolume,
            vg.lattice,
            vg.zdim,
            vg.data_norm,
            zval=z,
            radius=vg.radius_mask,
        )
        if vg.invert:
            vol *= -1
        write_mrc(out_mrc, vol.cpu().numpy().astype(np.float32), Apix=vg.apix)


def _decode_z_values_worker(
    run: DecodeRun,
    z_values: np.ndarray,
    out_dir: str,
    *,
    device: int = 0,
    vol_start_index: int = 1,
) -> None:
    if _is_drgnai_config(run.train_configs):
        _decode_z_values_drgnai(
            run,
            z_values,
            out_dir,
            device=device,
            vol_start_index=vol_start_index,
        )
    else:
        _decode_z_values_classic(
            run,
            z_values,
            out_dir,
            device=device,
            vol_start_index=vol_start_index,
        )


def _decode_in_a_worker(
    decode, run: DecodeRun, z_values, out_dir: str, vol_start_index: int, shared: bool
) -> None:
    """In a decode worker: ``decode`` (``_decode_z_values_worker``, or a test's
    stand-in) of ``z_values`` into ``out_dir`` on the worker's GPU (the CPU without
    one), the volumes numbered from ``vol_start_index``. A share of a decode on several
    GPUs (``shared``) is written to a folder of its own and moved in once whole.

    A request that fails removes its folder: a decode of it that starts after that
    does nothing, rather than make the folder again (eval_vol makes the folder it
    writes to), which would be left behind.
    """
    if not os.path.isdir(out_dir):
        return

    import torch

    device = 0 if torch.cuda.is_available() else None  # the one GPU the worker sees

    if not shared:
        decode(run, z_values, out_dir, device=device, vol_start_index=vol_start_index)

        return

    work_dir = tempfile.mkdtemp(prefix="cryodrgn_decode_", dir=out_dir)
    try:
        decode(run, z_values, work_dir, device=device, vol_start_index=vol_start_index)
        for name in os.listdir(work_dir):
            if name.endswith(".mrc"):
                os.replace(os.path.join(work_dir, name), os.path.join(out_dir, name))
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def start_decode_workers(exp: DashboardExperiment) -> None:
    """Start the decode worker of each GPU as a page that decodes the run ``exp``
    opens, in the background, and have it import what the run's decodes import: the
    first decode then waits for none of them. Each GPU's: a path is shared out between
    them all, and waits for the last. (On two H100s, a first path took 6.3 s with no
    worker started, 3.8 s with the first GPU's only, and 1.4 s with both; the next
    ones 0.45 s.) CUDA starts with the first decode: a context would hold some 500 MiB
    of each GPU, for the 0.15 s it saves.
    """
    drgnai = _is_drgnai_config(exp.train_configs)
    for gpu in range(cuda_gpu_count_for_decode()):
        decode_workers.start(gpu, _ready_to_decode, drgnai)


def _ready_to_decode(drgnai: bool) -> None:
    """In a decode worker: import what a decode of a DRGN-AI run (``drgnai``), or of
    a run of cryoDRGN's, imports.
    """
    if drgnai:
        from cryodrgn import analysis_drgnai  # noqa: F401
    else:
        from cryodrgn import analysis  # noqa: F401


def _decode_on_the_first_gpu(run: DecodeRun, z_values, mrc_dir: str) -> None:
    """Decode ``z_values`` into ``mrc_dir`` in the decode worker of the first GPU."""
    whole = (_decode_z_values_worker, run, z_values, mrc_dir, 1, False)
    decode_workers.call(0, _decode_in_a_worker, *whole)


def _decode_z_values_parallel_impl(
    exp: DashboardExperiment,
    z_values: np.ndarray,
    mrc_dir: str,
    n_gpus: int,
) -> None:
    """Decode ``z_values`` into ``mrc_dir``, shared out between the decode workers of
    ``n_gpus`` GPUs in runs of neighbours, a share for each GPU.
    """
    run = DecodeRun.of(exp)  # what goes to the workers: not the loaded run
    z_values = _coerce_z_decode_matrix(z_values, run.zdim)
    chunks = [c for c in np.array_split(z_values, n_gpus) if len(c)]
    if len(chunks) <= 1:
        _decode_on_the_first_gpu(run, z_values, mrc_dir)

        return

    os.makedirs(mrc_dir, exist_ok=True)
    calls = []
    vol_start = 1
    for gpu, chunk in enumerate(chunks):
        # Looked up now, as a test may have put a stand-in in its place.
        share = (_decode_z_values_worker, run, chunk, mrc_dir, vol_start, True)
        calls.append((gpu, _decode_in_a_worker, share, {}))
        vol_start += len(chunk)
    decode_workers.call_each(calls)


def _sorted_vol_mrc_paths(mrc_dir: str, n_take: int) -> list[str]:
    indexed: list[tuple[int, str]] = []
    with os.scandir(mrc_dir) as it:
        for entry in it:
            if not entry.is_file():
                continue
            m = re.search(r"vol_(\d+)", entry.name)
            if m:
                indexed.append((int(m.group(1)), entry.path))
    indexed.sort(key=lambda t: t[0])
    paths = [p for _, p in indexed]
    if len(paths) < n_take:
        raise RuntimeError(
            f"Expected {n_take} volumes, found {len(paths)} under {mrc_dir}."
        )
    return paths[:n_take]


def _decode_z_values_to_vol_paths(
    exp: DashboardExperiment,
    z_values: np.ndarray,
    mrc_dir: str,
    *,
    progress_token: str | None = None,
) -> list[str]:
    z_values = np.asarray(z_values)
    n_total = len(z_values)
    n_gpus = cuda_gpu_count_for_decode()

    def _decode() -> None:
        if n_gpus <= 1:
            _decode_on_the_first_gpu(DecodeRun.of(exp), z_values, mrc_dir)
        else:
            _decode_z_values_parallel_impl(exp, z_values, mrc_dir, n_gpus)

    if progress_token:
        # The GPUs the decode keeps busy: one share of neighbours a GPU.
        used = max(1, min(n_gpus, n_total))
        volume_job_progress_register(progress_token, n_total, used, "decode")
        _run_decode_with_mrc_progress(mrc_dir, n_total, progress_token, _decode)
    else:
        _decode()
    return _sorted_vol_mrc_paths(mrc_dir, n_total)


def _remove_decode_folder(folder: str) -> None:
    """Remove the folder of a request's decode once the request has failed. A decode
    may still be writing in it (a path drawn as it decodes is answered before its
    decode ends), so the folder is first moved aside: the decode's next volume then
    finds no folder and fails. Removed where it is, the folder would be kept by a
    volume written after its files were listed, and filled with the rest of the path.
    """
    aside = f"{folder}.removed"
    try:
        os.rename(folder, aside)
    except OSError:  # gone already, or it cannot be moved: removed where it is
        aside = folder

    shutil.rmtree(aside, ignore_errors=True)

    if os.path.isdir(aside):  # a volume that was being opened as the folder moved
        shutil.rmtree(aside, ignore_errors=True)


def generate_trajectory_volume_b64_list(
    exp: DashboardExperiment,
    z_values: np.ndarray,
    *,
    progress_token: str | None = None,
    trajectory_slot_indices: list[int] | None = None,
    include_transfer_payloads: bool = True,
) -> tuple[list[dict[str, object]], str]:
    """Decode trajectory z values and optionally return VTK/slice transfer blobs.

    Returns ``(volume_payloads, cache_token)``. When ``include_transfer_payloads``
    is true each payload has ``volume_b64``, ``D``, and ``index``. When false
    (Generate / cache-only), payloads are lightweight ``{index, decoded: true}``
    markers so the client can arm Render without shipping multi-hundred-MB
    base64 volumes after decode.
    """
    z_values = np.asarray(z_values, dtype=np.float64)
    if z_values.ndim != 2 or z_values.shape[1] != exp.z.shape[1]:
        raise ValueError(
            f"z_values must be (n, {exp.z.shape[1]}); got shape {z_values.shape}"
        )

    n_total = int(z_values.shape[0])
    if trajectory_slot_indices is not None:
        rows = tuple(int(i) for i in trajectory_slot_indices)
        if len(rows) != n_total:
            raise ValueError("trajectory_slot_indices length must match z_values rows.")
    else:
        rows = tuple(range(n_total))

    mrc_dir = make_tempdir(prefix="cryodrgn_trajectory_mrc_")
    try:
        vol_files = _decode_z_values_to_vol_paths(
            exp, z_values, mrc_dir, progress_token=progress_token
        )
        if not include_transfer_payloads:
            token = _register_vol_mrc_cache(mrc_dir, vol_files, rows)
            payloads = [
                {"index": int(rows[i]), "decoded": True} for i in range(len(vol_files))
            ]
            return payloads, token

        from cryodrgn.dashboard.volume_slice_viewer import (
            apply_reconstruction_window,
            vtk_transfer_volume_payload,
        )
        from cryodrgn.mrcfile import parse_mrc

        payloads = []
        for i, vf in enumerate(vol_files):
            vol, _ = parse_mrc(vf)
            vol = apply_reconstruction_window(np.asarray(vol, dtype=np.float32), exp)
            transfer = vtk_transfer_volume_payload(vol)
            payloads.append(
                {
                    "index": int(rows[i]),
                    **transfer,
                }
            )
        token = _register_vol_mrc_cache(mrc_dir, vol_files, rows)
        return payloads, token
    except Exception:
        _remove_decode_folder(mrc_dir)
        raise


def _normalize_volume_color_list(
    volume_colors: Sequence[str | None] | None,
    n: int,
) -> list[str | None] | None:
    """Pad / trim optional per-volume colours to length ``n`` (``None`` = ChimeraX default)."""
    if volume_colors is None or n < 1:
        return None
    out: list[str | None] = []
    for i in range(n):
        if i >= len(volume_colors) or volume_colors[i] is None:
            out.append(None)
            continue
        s = str(volume_colors[i]).strip()
        out.append(s or None)
    if not any(c is not None for c in out):
        return None
    return out


def _chimerax_png_bytes_from_mrc_paths(
    vol_files: list[str],
    *,
    chimerax_cpus: int = DEFAULT_CHIMERAX_PARALLEL,
    view_matrix_camera: str | None = None,
    view_turns: list[tuple[str, float]] | None = None,
    volume_level: float | None = None,
    volume_colors: Sequence[str | None] | None = None,
    progress_token: str | None = None,
    rerender: bool = False,
) -> tuple[list[bytes], str | None]:
    """Render ChimeraX PNG bytes from cached ``.mrc`` paths (parallel when ``cpus > 1``).

    Every volume is drawn at one contour level: ``volume_level``, or, when it is
    ``None``, the level suggested for the first file, which the route's reply brings.
    """
    if not vol_files:
        return [], None
    from cryodrgn.dashboard.chimerax_animation import (
        mrc_iso_metadata,
        resolve_chimerax_volume_level,
    )

    level = resolve_chimerax_volume_level(vol_files[0], volume_level)
    if level is None:
        # Not ChimeraX's sdLevel 2, a level of each volume's own.
        try:
            level = mrc_iso_metadata(vol_files[0])["level"]
        except Exception:
            # A first file that cannot be read is left to ChimeraX, which says why.
            pass

    cc = max(1, min(int(chimerax_cpus), 32))
    n_total = len(vol_files)
    colors = _normalize_volume_color_list(volume_colors, n_total)

    def _render(png_dir: str) -> tuple[list[str], str | None]:
        views = [
            LandscapeStaticView(
                mrc_path=vf,
                out_png=os.path.join(png_dir, f"cell_{i}.png"),
                volume_level=level,
                volume_color=(colors[i] if colors is not None else None),
                view_turns=view_turns,
                view_matrix_camera=view_matrix_camera,
                report_view_matrix=(i == 0),
            )
            for i, vf in enumerate(vol_files)
        ]
        # One scale and position for every frame: the page crops them all to one box.
        return render_landscape_cycle_static_views(
            views, chimerax_cpus=cc, shared_framing=True
        )

    with tempfile.TemporaryDirectory(
        prefix="cryodrgn_trajectory_png_", dir=session_root()
    ) as png_dir:
        paths: list[str] = []
        view_matrix: str | None = None

        def _do_render() -> None:
            nonlocal paths, view_matrix
            paths, view_matrix = _render(png_dir)

        _run_chimerax_render_with_png_progress(
            png_dir,
            n_total,
            progress_token,
            n_cpus=parallel_jobs(cc, n_total),
            rerender=rerender,
            render_fn=_do_render,
        )
        png_bytes_list: list[bytes] = []
        for pth in paths:
            with open(pth, "rb") as fh:
                png_bytes_list.append(fh.read())
    return png_bytes_list, view_matrix


def rerender_chimerax_pngs_from_volume_cache(
    token: str,
    *,
    chimerax_cpus: int = DEFAULT_CHIMERAX_PARALLEL,
    view_matrix_camera: str | None = None,
    view_turns: list[tuple[str, float]] | None = None,
    volume_level: float | None = None,
    volume_colors: Sequence[str | None] | None = None,
    progress_token: str | None = None,
    cache_indices: list[int] | None = None,
) -> tuple[list[bytes], str | None]:
    """Re-render ChimeraX PNGs from a prior trajectory/montage decode cache: of all
    its volumes in the order of the decode, or of the volumes ``cache_indices`` (each
    by its place in the decode) in the order of that list.
    """
    meta = _mrc_cache.require_meta(token)
    vol_files = list(meta["vol_files"])

    if cache_indices is not None:
        drawn = _cached_volume_numbers("cache_indices", cache_indices, len(vol_files))
        vol_files = [vol_files[i] for i in drawn]

    return _chimerax_png_bytes_from_mrc_paths(
        vol_files,
        chimerax_cpus=chimerax_cpus,
        view_matrix_camera=view_matrix_camera,
        view_turns=view_turns,
        volume_level=volume_level,
        volume_colors=volume_colors,
        progress_token=progress_token,
        rerender=True,
    )


def primary_mrc_path_from_volume_cache(token: str, index: int = 0) -> str | None:
    """A cached ``.mrc`` path for a volume cache token: the first, or the one at
    ``index`` (the first a render of some of the volumes drew), if any.
    """
    meta = _mrc_cache.get_meta(token)
    if not meta:
        return None
    vol_files = meta.get("vol_files") or []
    return str(vol_files[index]) if 0 <= index < len(vol_files) else None


def volume_cache_slot_indices(
    token: str, cache_indices: list[int] | None = None
) -> tuple[int, ...]:
    """Trajectory slot indices for each cached volume in ``images`` order.

    For trajectory PNG cache tokens created by
    :func:`generate_trajectory_volume_pngs`, the stored ``rows`` metadata
    aligns each cached PNG back onto the corresponding slider index. A volume kept
    from an earlier decode that is not on the path has -1. With ``cache_indices``,
    the slots of those volumes, in the order of that list.
    """
    meta = _mrc_cache.require_meta(token)
    rows = meta.get("rows") or ()
    if not rows:
        return ()

    rows = tuple(int(r) for r in rows)

    if cache_indices is not None:
        drawn = _cached_volume_numbers("cache_indices", cache_indices, len(rows))
        rows = tuple(rows[i] for i in drawn)

    return rows


def trajectory_volume_b64_list_from_cache(
    token: str,
    exp: DashboardExperiment,
    *,
    first: int = 0,
) -> tuple[list[dict[str, object]], int]:
    """VTK/slice ``volume_b64`` payloads of a prior decode's cached volumes, from the
    volume ``first`` on: as many as one reply carries (``VOLUME_REPLY_CHARS``, one at
    least), and how many volumes the decode has. A page asks for the rest in turn.
    """
    from cryodrgn.dashboard.volume_slice_viewer import (
        VOLUME_REPLY_CHARS,
        apply_reconstruction_window,
        sent_volume_chars,
        vtk_transfer_volume_payload,
    )
    from cryodrgn.mrcfile import parse_mrc

    meta = _mrc_cache.require_meta(token)
    vol_files = list(meta["vol_files"])

    if vol_files and not 0 <= first < len(vol_files):
        raise ValueError(f"first must be from 0 to {len(vol_files) - 1}.")

    # Align dense cache order onto trajectory slider slots (partial decode of
    # interiors leaves endpoints out of the MRC cache).
    try:
        slot_indices = volume_cache_slot_indices(token)
    except ValueError:
        slot_indices = ()
    if slot_indices and len(slot_indices) != len(vol_files):
        slot_indices = ()

    if not all(os.path.isfile(vf) for vf in vol_files[first:]):
        raise ValueError(
            "Cached volume files are no longer available. Regenerate first."
        )

    payloads: list[dict[str, object]] = []
    chars = 0
    for i in range(first, len(vol_files)):
        size = sent_volume_chars(vol_files[i])

        if payloads and chars + size > VOLUME_REPLY_CHARS:
            break

        chars += size
        vol, _ = parse_mrc(vol_files[i])
        vol = apply_reconstruction_window(np.asarray(vol, dtype=np.float32), exp)
        transfer = vtk_transfer_volume_payload(vol)
        slot_idx = int(slot_indices[i]) if slot_indices else int(i)
        payloads.append({"index": slot_idx, **transfer})

    return payloads, len(vol_files)


def _pipelined_decode_and_chimerax_pngs(
    exp: DashboardExperiment,
    z_values: np.ndarray,
    mrc_dir: str,
    png_dir: str,
    *,
    chimerax_cpus: int = DEFAULT_CHIMERAX_PARALLEL,
    view_matrix_camera: str | None = None,
    view_turns: list[tuple[str, float]] | None = None,
    volume_level: float | None = None,
    volume_colors: Sequence[str | None] | None = None,
    progress_token: str | None = None,
    trajectory_slot_indices: list[int] | None = None,
    n_trajectory_total: int | None = None,
    progress_display_total: int | None = None,
) -> tuple[list[bytes], str | None, list[str]]:
    """Decode trajectory z values while rendering ChimeraX PNGs as each .mrc appears."""
    from cryodrgn.dashboard.chimerax_animation import resolve_chimerax_volume_level

    z_values = np.asarray(z_values, dtype=np.float64)
    n_total = len(z_values)
    slot_indices = (
        [int(i) for i in trajectory_slot_indices]
        if trajectory_slot_indices is not None
        else list(range(n_total))
    )
    if len(slot_indices) != n_total:
        raise ValueError("trajectory_slot_indices length must match z_values rows.")
    colors = _normalize_volume_color_list(volume_colors, n_total)
    n_partial_ui = (
        int(n_trajectory_total) if n_trajectory_total is not None else n_total
    )
    cc = max(1, min(int(chimerax_cpus), 32))
    n_jobs = parallel_jobs(cc, n_total)
    n_gpus = cuda_gpu_count_for_decode()
    os.makedirs(mrc_dir, exist_ok=True)
    os.makedirs(png_dir, exist_ok=True)

    if progress_token:
        volume_job_progress_register_pipeline(
            progress_token,
            n_total,
            n_gpus=max(1, min(n_gpus, n_total)),  # the GPUs the decode keeps busy
            n_cpus=n_jobs,
            display_total=progress_display_total,
        )
        volume_job_partial_register(progress_token, n_partial_ui)

    decode_exc: list[BaseException] = []
    decode_done = threading.Event()
    # Once a render has failed, or the decode, no other render starts: the request is
    # answered with the failure's words.
    render_failed = threading.Event()

    def _decode() -> None:
        try:
            if n_gpus <= 1:
                _decode_on_the_first_gpu(DecodeRun.of(exp), z_values, mrc_dir)
            else:
                _decode_z_values_parallel_impl(exp, z_values, mrc_dir, n_gpus)
        except BaseException as err:
            decode_exc.append(err)
            render_failed.set()
        finally:
            decode_done.set()

    decode_thread = threading.Thread(
        target=_decode, daemon=True, name=PIPELINE_DECODE_THREAD
    )
    decode_thread.start()

    scheduled: set[int] = set()
    rendered: dict[int, bytes] = {}
    view_matrix: str | None = None
    iso_level: float | None = None
    render_lock = threading.Lock()
    # Lock framing across the batch: one volume bootstraps ``view orient`` and
    # the resulting camera matrix is reused so every frame shares centering and
    # scale. That camera is framed on the grid's box (``fit_grid``), so that frames
    # drawn in other requests share it too. No frame is cropped on its own: the page
    # crops them all to one box.
    framing_lock = threading.Lock()
    shared_view_matrix_camera: str | None = view_matrix_camera
    framing_bootstrap_claimed = view_matrix_camera is not None
    framing_ready = threading.Event()
    if view_matrix_camera is not None:
        framing_ready.set()

    frame_dpi: list[int] = []

    def _frame_dpi(mrc_path: str) -> int:
        """One size for every frame: worked out once, from the view the request asked
        for (not from the camera of its first frame, printed to five digits)."""
        with framing_lock:
            if not frame_dpi:
                frame_dpi.append(
                    cx.trajectory_frame_dpi(
                        mrc_path,
                        view_turns=view_turns,
                        view_matrix_camera=view_matrix_camera,
                    )
                )

            return frame_dpi[0]

    def _render_one(idx: int, mrc_path: str) -> tuple[int, bytes | None, str | None]:
        nonlocal shared_view_matrix_camera, view_matrix, framing_bootstrap_claimed
        out_png = os.path.join(png_dir, f"cell_{idx}.png")
        vol_color = colors[idx] if colors is not None else None
        is_bootstrap = False
        if shared_view_matrix_camera is None:
            with framing_lock:
                if not framing_bootstrap_claimed:
                    framing_bootstrap_claimed = True
                    is_bootstrap = True
        if is_bootstrap:
            try:
                vm = render_static_png(
                    mrc_path,
                    out_png,
                    dpi=_frame_dpi(mrc_path),
                    volume_level=iso_level,
                    volume_color=vol_color,
                    view_turns=view_turns,
                    view_matrix_camera=None,
                    report_view_matrix=True,
                    fit_grid=True,
                    crop_content=False,
                    stop=render_failed,
                )
            except BaseException:
                # No camera will come: the renders waiting for it start no ChimeraX.
                render_failed.set()
                framing_ready.set()
                raise
            cam = None
            # A first volume that shows nothing leaves ChimeraX's camera where it was,
            # perhaps never fitted to a map: then each volume is oriented on its own.
            if vm and not cx.shows_nothing(out_png):
                try:
                    cam = chimerax_view_matrix_camera_arg(vm)
                except ValueError:
                    cam = None
            with framing_lock:
                shared_view_matrix_camera = cam
                framing_ready.set()
            with open(out_png, "rb") as fh:
                data = fh.read()
            return idx, data, vm

        if not framing_ready.wait(timeout=600):
            # Timed out waiting for the seed camera; fall back to independent orient.
            use_camera = None
            use_turns = view_turns
        else:
            use_camera = shared_view_matrix_camera
            # Shared camera already includes any seed turns.
            use_turns = None if use_camera is not None else view_turns

        if render_failed.is_set():
            return idx, None, None

        vm = render_static_png(
            mrc_path,
            out_png,
            dpi=_frame_dpi(mrc_path),
            volume_level=iso_level,
            volume_color=vol_color,
            view_turns=use_turns,
            view_matrix_camera=use_camera,
            report_view_matrix=False,
            fit_grid=True,
            crop_content=False,
            stop=render_failed,
        )
        with open(out_png, "rb") as fh:
            data = fh.read()
        return idx, data, vm

    def _render_unless_one_failed(
        idx: int, mrc_path: str
    ) -> tuple[int, bytes | None, str | None]:
        """``_render_one``, but not once another render of the request has failed,
        also while it waited for a ChimeraX slot: then no image (``None``).
        """
        if render_failed.is_set():
            return idx, None, None

        try:
            return _render_one(idx, mrc_path)
        except cx.RenderSkipped:
            return idx, None, None
        except BaseException:
            render_failed.set()
            raise

    pending: dict[Future[tuple[int, bytes | None, str | None]], int] = {}
    mrc_stable_sizes: dict[str, int] = {}

    def _collect_finished(*, block: bool = False) -> None:
        nonlocal view_matrix
        if not pending:
            return

        done, _ = wait(
            tuple(pending),
            timeout=None if block else 0.1,
            return_when="FIRST_COMPLETED",
        )

        for fut in done:
            i, data, vm = fut.result()
            pending.pop(fut, None)

            if data is None:  # not drawn: another render failed, and its error comes
                continue

            with render_lock:
                rendered[i] = data
                if vm and view_matrix is None:
                    view_matrix = vm

            if progress_token:
                volume_job_partial_set_image(progress_token, slot_indices[i], data)

    def _pipeline_loop(executor: ThreadPoolExecutor) -> None:
        nonlocal iso_level, mrc_stable_sizes
        while len(rendered) < n_total:
            if decode_exc:
                raise decode_exc[0]

            mrc_map = _scan_decoded_mrc_paths(mrc_dir)
            ready_map, mrc_stable_sizes = _ready_decoded_mrc_paths(
                mrc_map, mrc_stable_sizes
            )
            decode_count = len(ready_map)
            if progress_token:
                volume_job_progress_update_pipeline(
                    progress_token,
                    decode_done=decode_count,
                    render_done=len(rendered),
                )
                volume_job_partial_update_decode(progress_token, decode_count)

            if iso_level is None and volume_level is not None:
                iso_level = resolve_chimerax_volume_level(None, volume_level)

            # ``iso_level is None`` → ChimeraX ``sdLevel 2`` per volume; render as
            # each .mrc becomes ready (no need to wait on a shared absolute level).
            for idx, mrc_path in ready_map.items():
                if idx in scheduled or idx < 0 or idx >= n_total:
                    continue
                scheduled.add(idx)
                fut = executor.submit(_render_unless_one_failed, idx, mrc_path)
                pending[fut] = idx

            _collect_finished()

            if len(rendered) >= n_total:
                break

            if decode_done.is_set() and not pending:
                all_mrc = _scan_decoded_mrc_paths(mrc_dir)
                if len(all_mrc) < n_total:
                    missing_files = [i for i in range(n_total) if i not in all_mrc]
                    if missing_files:
                        raise RuntimeError(
                            "Decode finished but volumes missing at indices: "
                            f"{missing_files}"
                        )

            if not pending:
                time.sleep(0.05)

        decode_thread.join()
        if decode_exc:
            raise decode_exc[0]

        while pending:
            _collect_finished(block=True)
            if progress_token:
                mrc_map = _scan_decoded_mrc_paths(mrc_dir)
                volume_job_progress_update_pipeline(
                    progress_token,
                    decode_done=len(mrc_map),
                    render_done=len(rendered),
                )

    executor = ThreadPoolExecutor(max_workers=n_jobs)
    try:
        _pipeline_loop(executor)
    except BaseException:
        # A render failed, or the decode did: the renders not yet started never do,
        # and those under way end. The request is answered at once, and its folder
        # removed: a share of the decode that has not started finds it gone and does
        # nothing, and one under way stops at its next volume, which it cannot write.
        render_failed.set()
        executor.shutdown(wait=True, cancel_futures=True)
        raise

    executor.shutdown(wait=True)
    vol_files = _sorted_vol_mrc_paths(mrc_dir, n_total)
    png_bytes_list = [rendered[i] for i in range(n_total)]

    if progress_token:
        volume_job_partial_mark_complete(progress_token, view_matrix)
        volume_job_progress_update_pipeline(
            progress_token,
            decode_done=n_total,
            render_done=n_total,
        )
        volume_job_progress_set_done(progress_token, n_total)

    return png_bytes_list, view_matrix, vol_files


def generate_trajectory_volume_pngs(
    exp: DashboardExperiment,
    z_values: np.ndarray,
    *,
    chimerax_cpus: int = DEFAULT_CHIMERAX_PARALLEL,
    view_matrix_camera: str | None = None,
    view_turns: list[tuple[str, float]] | None = None,
    volume_level: float | None = None,
    volume_colors: Sequence[str | None] | None = None,
    progress_token: str | None = None,
    pipeline: bool | None = None,
    trajectory_slot_indices: list[int] | None = None,
    n_trajectory_total: int | None = None,
    progress_display_total: int | None = None,
) -> tuple[list[bytes], str]:
    """Decode volumes along a z-space trajectory and render ChimeraX static PNGs.

    ``z_values`` is an ``(n_points, zdim)`` array of z-latent-space coordinates
    (e.g. from direct interpolation or nearest-neighbor lookup).
    Returns ``(png_bytes_list, cache_token)``.
    """
    z_values = np.asarray(z_values, dtype=np.float64)
    if z_values.ndim != 2 or z_values.shape[1] != exp.z.shape[1]:
        raise ValueError(
            f"z_values must be (n, {exp.z.shape[1]}); got shape {z_values.shape}"
        )

    mrc_dir = make_tempdir(prefix="cryodrgn_trajectory_mrc_")
    use_pipeline = (
        trajectory_volume_pipeline_enabled() if pipeline is None else bool(pipeline)
    )
    try:
        if use_pipeline:
            with tempfile.TemporaryDirectory(
                prefix="cryodrgn_trajectory_png_", dir=session_root()
            ) as png_dir:
                (
                    png_bytes_list,
                    _view_matrix,
                    vol_files,
                ) = _pipelined_decode_and_chimerax_pngs(
                    exp,
                    z_values,
                    mrc_dir,
                    png_dir,
                    chimerax_cpus=chimerax_cpus,
                    view_matrix_camera=view_matrix_camera,
                    view_turns=view_turns,
                    volume_level=volume_level,
                    volume_colors=volume_colors,
                    progress_token=progress_token,
                    trajectory_slot_indices=trajectory_slot_indices,
                    n_trajectory_total=n_trajectory_total,
                    progress_display_total=progress_display_total,
                )
        else:
            vol_files = _decode_z_values_to_vol_paths(
                exp, z_values, mrc_dir, progress_token=progress_token
            )
            if progress_token:
                cc = max(1, min(int(chimerax_cpus), 32))
                volume_job_progress_register(
                    progress_token,
                    len(vol_files),
                    parallel_jobs(cc, len(vol_files)),
                    "chimerax",
                    rerender=False,
                )
            png_bytes_list, _view_matrix = _chimerax_png_bytes_from_mrc_paths(
                vol_files,
                chimerax_cpus=chimerax_cpus,
                view_matrix_camera=view_matrix_camera,
                view_turns=view_turns,
                volume_level=volume_level,
                volume_colors=volume_colors,
                progress_token=progress_token,
                rerender=False,
            )
        # Store the mapping between the returned PNG order and the trajectory
        # slot indices that each PNG belongs to. This is required so the
        # frontend can re-align cached ChimeraX renders back onto the correct
        # slider indices after partial decoding.
        rows = (
            tuple(int(i) for i in trajectory_slot_indices)
            if trajectory_slot_indices is not None
            else tuple(range(int(z_values.shape[0])))
        )
        token = _register_vol_mrc_cache(mrc_dir, vol_files, rows)
        return png_bytes_list, token
    except Exception:
        _remove_decode_folder(mrc_dir)
        raise


def generate_montage_volume_pngs(
    exp: DashboardExperiment,
    rows: list[int],
    *,
    chimerax_cpus: int = DEFAULT_CHIMERAX_PARALLEL,
) -> tuple[list[bytes], str]:
    """Decode volumes for ``rows``, static ChimeraX PNG per cell, and cache .mrc paths.

    Returns ``(png_bytes_list, cache_token)``. The token is required for
    :func:`volume_cell_gif_from_cache` so animations reuse the same decoded volumes.
    """
    rows = [int(r) for r in rows]
    n = len(exp.z)
    if not rows or any(r < 0 or r >= n for r in rows):
        raise ValueError("Invalid plot row indices for volume generation.")

    mrc_dir = make_tempdir(prefix="cryodrgn_explorer_mrc_")
    try:
        zsel = exp.z[np.asarray(rows, dtype=int)]
        vol_files = _decode_z_values_to_vol_paths(exp, zsel, mrc_dir)
        cc = max(1, min(int(chimerax_cpus), 32))
        with tempfile.TemporaryDirectory(
            prefix="cryodrgn_explorer_png_", dir=session_root()
        ) as png_dir:
            tasks = [
                (i, vf, os.path.join(png_dir, f"cell_{i}.png"), 100)
                for i, vf in enumerate(vol_files)
            ]
            paths = render_static_pngs_parallel(tasks, chimerax_cpus=cc)
            png_bytes_list: list[bytes] = []
            for pth in paths:
                with open(pth, "rb") as fh:
                    png_bytes_list.append(fh.read())
        token = _register_vol_mrc_cache(mrc_dir, vol_files, tuple(rows))
        return png_bytes_list, token
    except Exception:
        _remove_decode_folder(mrc_dir)
        raise
