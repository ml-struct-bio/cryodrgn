"""Dashboard support for the ``analyze_landscape_full`` 3D volume-landscapes view.

Loads ``landscape.{epoch}/landscape_full`` pickles (``z.sampled.pkl``,
``ind.sampled.pkl``, ``vol_pca_all.pkl``, …) and builds the sampled ``plot_df``
used for colouring and the volume-landscape 3D scatter (axes restricted to
``landscape_vol_PC*`` from ``vol_pca_all.pkl``).
"""

from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

from cryodrgn import utils
from cryodrgn.dashboard.column_names import (
    VOL_LANDSCAPE_3D_PLOT_DF_ROW,
    VOL_LANDSCAPE_IS_SKETCH_CENTROID,
    VOL_LANDSCAPE_NEAREST_SKETCH_VOL,
)
from cryodrgn.dashboard.data import DashboardExperiment
from cryodrgn.dashboard.particle_explorer import _file_stamp

_LANDSCAPE_FULL_SUBDIR = "landscape_full"
_LANDSCAPE_VOL_PC_COL_RE = re.compile(r"^landscape_vol_PC(\d+)$")

# The rows of the sketch's centres, kept for each run folder and epoch with the stamp of
# the sketch's files (``_sketch_stamp``); a read that fails is not kept.
_SKETCH_CENTERS_IND_CACHE: dict[tuple[str, int], tuple[tuple, np.ndarray]] = {}

# What the sampled table of the 3-D landscape reads of ``analyze_landscape_full``'s
# outputs.
_LANDSCAPE_FULL_FILES = (
    "ind.sampled.pkl",
    "z.sampled.pkl",
    "vol_pca_all.pkl",
    "umap_vol_pca.pkl",
    os.path.join("full_clustering", "cluster_labels.pkl"),
)


def _sketch_stamp(workdir: str, epoch: int) -> tuple | None:
    """What the sampled table reads of this epoch's sketch (``analyze_landscape``):
    which ``vol_pca_K.pkl`` and ``kmeansK`` it is, when the names in that folder (its
    volumes) last changed, and the time and size of its volumes' PCA and of the rows of
    its centres. ``None`` without a sketch.
    """
    from cryodrgn.dashboard.landscape_volpca import (
        landscape_dir_for_epoch,
        resolve_kmeans_sketch_bundle,
    )

    landscape_dir = landscape_dir_for_epoch(workdir, int(epoch))
    try:
        k_sketch, kmeans_dir = resolve_kmeans_sketch_bundle(landscape_dir)
        folder_time = os.stat(kmeans_dir).st_mtime_ns
    except OSError:
        return None

    return (
        k_sketch,
        folder_time,
        _file_stamp(os.path.join(landscape_dir, f"vol_pca_{k_sketch}.pkl")),
        _file_stamp(os.path.join(kmeans_dir, "centers_ind.txt")),
    )


def _landscape_full_sampled_df_stamp(exp: DashboardExperiment) -> tuple:
    """What the sampled table is made from: the time and size of each file it reads of
    ``analyze_landscape_full``'s outputs, the sketch (``_sketch_stamp``), and the
    columns of the run as loaded, to which a covariate loaded from a file adds one.
    """
    outdir = landscape_full_outdir(exp.workdir, exp.epoch)

    return (
        tuple(_file_stamp(os.path.join(outdir, n)) for n in _LANDSCAPE_FULL_FILES),
        _sketch_stamp(exp.workdir, exp.epoch),
        tuple(exp.plot_df.columns),
    )


def _sketch_centers_ind_for_epoch(workdir: str, epoch: int) -> np.ndarray | None:
    """Centroid particle row-indices (`centers_ind.txt`) for this epoch's sketch, kept
    with the stamp of the sketch's files; ``None``, which is not kept, when there is no
    sketch or its files cannot be read.
    """
    key = (workdir, int(epoch))
    stamp = _sketch_stamp(workdir, epoch)
    cached = _SKETCH_CENTERS_IND_CACHE.get(key)

    if stamp is not None and cached is not None and cached[0] == stamp:
        return cached[1]

    try:
        from cryodrgn.dashboard.landscape_volpca import (
            load_sketch_centroid_plot_df_rows,
            load_vol_pca_matrix,
            resolve_kmeans_sketch_bundle,
            landscape_dir_for_epoch,
        )

        landscape_dir = landscape_dir_for_epoch(workdir, int(epoch))
        k_sketch, kmeans_dir = resolve_kmeans_sketch_bundle(landscape_dir)
        centers = load_vol_pca_matrix(landscape_dir, k_sketch)
        n_expected = int(centers.shape[0])
        centers_ind = load_sketch_centroid_plot_df_rows(kmeans_dir, n_expected)
    except Exception:
        _SKETCH_CENTERS_IND_CACHE.pop(key, None)

        return None

    if stamp is not None:
        _SKETCH_CENTERS_IND_CACHE[key] = (stamp, centers_ind)

    return centers_ind


LANDSCAPE_FULL_3D_LEAD_HTML = (
    '<p class="cryo-dash-lead">Double-click a point to add or remove the nearest '
    "k-means sketch volume to the animation, or choose volumes to animate at random."
    "<br /><br />"
    "Use toggle or histogram selection to filter volumes based on color covariates.</p>"
)

LANDSCAPE_FULL_3D_LEGEND_CONTEXT_EXTRA: dict[str, str] = {
    "scope": "landscape_full_sampled"
}


def landscape_full_outdir(workdir: str, epoch: int) -> str:
    """``analyze_landscape_full`` output dir (``landscape.N/landscape_full``)."""
    return os.path.join(workdir, f"landscape.{int(epoch)}", _LANDSCAPE_FULL_SUBDIR)


def landscape_full_ready(workdir: str, epoch: int) -> bool:
    """True when ``z.sampled.pkl`` and ``ind.sampled.pkl`` exist for this epoch."""
    d = landscape_full_outdir(workdir, int(epoch))
    return os.path.isfile(os.path.join(d, "z.sampled.pkl")) and os.path.isfile(
        os.path.join(d, "ind.sampled.pkl")
    )


def landscape_full_vol_pca_all_path(workdir: str, epoch: int) -> str:
    """Path to ``vol_pca_all.pkl`` under ``landscape.{epoch}/landscape_full``."""
    return os.path.join(landscape_full_outdir(workdir, int(epoch)), "vol_pca_all.pkl")


def landscape_full_vol_pca_dim(workdir: str, epoch: int) -> int | None:
    """Number of volume PCA columns in ``vol_pca_all.pkl`` (``None`` if missing)."""
    p = landscape_full_vol_pca_all_path(workdir, int(epoch))
    if not os.path.isfile(p):
        return None
    try:
        v = np.asarray(utils.load_pkl(p), dtype=np.float64)
    except Exception:
        return None
    if v.ndim != 2 or v.shape[1] < 1:
        return None
    return int(v.shape[1])


def landscape_full_3d_ready(workdir: str, epoch: int) -> bool:
    """True when sampled latents exist and ``vol_pca_all.pkl`` has >= 3 columns."""
    if not landscape_full_ready(workdir, int(epoch)):
        return False
    n_pc = landscape_full_vol_pca_dim(workdir, int(epoch))
    return n_pc is not None and n_pc >= 3


def landscape_full_vol_pca_axis_columns(df: pd.DataFrame) -> list[str]:
    """Sorted ``landscape_vol_PC*`` columns in ``df`` (from ``vol_pca_all.pkl``)."""
    found: list[tuple[int, str]] = []
    for name in df.columns:
        m = _LANDSCAPE_VOL_PC_COL_RE.fullmatch(str(name))
        if m:
            found.append((int(m.group(1)), str(name)))
    found.sort(key=lambda t: t[0])
    return [t[1] for t in found]


def landscape_full_sampled_numeric_covariates(df: pd.DataFrame) -> list[str]:
    """Numeric columns for the colour selector (excludes helpers)."""
    skip = frozenset(
        {
            "index",
            VOL_LANDSCAPE_3D_PLOT_DF_ROW,
            VOL_LANDSCAPE_NEAREST_SKETCH_VOL,
            VOL_LANDSCAPE_IS_SKETCH_CENTROID,
        }
    )
    return [c for c in df.select_dtypes(include=[np.number]).columns if c not in skip]


def attach_landscape_nearest_sketch_vol_column(
    exp: DashboardExperiment, base: pd.DataFrame
) -> pd.DataFrame:
    """Add ``VOL_LANDSCAPE_NEAREST_SKETCH_VOL`` when sketch volumes exist (for GIFs)."""
    if VOL_LANDSCAPE_NEAREST_SKETCH_VOL in base.columns:
        return base
    from cryodrgn.dashboard.landscape_volpca import (
        kmeans_sorted_vol_indices,
        landscape_analysis_ready,
        landscape_dir_for_epoch,
        load_sketch_centroid_plot_df_rows,
        load_vol_pca_matrix,
        resolve_kmeans_sketch_bundle,
    )

    if not landscape_analysis_ready(exp.workdir, exp.epoch):
        return base
    landscape_dir = landscape_dir_for_epoch(exp.workdir, exp.epoch)
    try:
        k_sketch, kmeans_dir = resolve_kmeans_sketch_bundle(landscape_dir)
    except FileNotFoundError:
        return base
    vol_pc_cols = landscape_full_vol_pca_axis_columns(base)
    if not vol_pc_cols:
        return base
    centers = load_vol_pca_matrix(landscape_dir, k_sketch)
    sorted_vols = kmeans_sorted_vol_indices(kmeans_dir)
    n = int(centers.shape[0])
    vol_ids = sorted_vols[:n] if len(sorted_vols) >= n else sorted_vols
    if len(vol_ids) < n:
        return base
    d_plot = len(vol_pc_cols)
    d_ctr = int(centers.shape[1])
    d = min(d_plot, d_ctr)
    if d < 1:
        return base
    use_cols = vol_pc_cols[:d]
    x = base[use_cols].to_numpy(dtype=np.float64)
    c = centers[:, :d].astype(np.float64)
    xx = np.sum(x * x, axis=1, keepdims=True)
    cc = np.sum(c * c, axis=1, keepdims=True).T
    dist2 = xx + cc - 2.0 * (x @ c.T)
    nearest_rows = np.argmin(dist2, axis=1).astype(np.int64)
    nearest_vol = np.array([vol_ids[int(r)] for r in nearest_rows], dtype=np.int64)
    out = base.copy()
    out[VOL_LANDSCAPE_NEAREST_SKETCH_VOL] = nearest_vol
    is_cent = np.zeros(len(out), dtype=np.int64)
    try:
        centers_ind = load_sketch_centroid_plot_df_rows(kmeans_dir, n)
    except (FileNotFoundError, OSError, ValueError):
        # Sketch-centroid indices are optional; leave is_cent as zeros.
        pass
    else:
        plot_rows = out[VOL_LANDSCAPE_3D_PLOT_DF_ROW].to_numpy(dtype=np.int64)
        # Mark sketch-centroid particles directly by their plot-row indices.
        # This avoids relying on any particular ordering alignment between
        # `centers_ind.txt` and the k-means volume-id mapping used for
        # `nearest_vol`.
        is_cent = np.isin(plot_rows, centers_ind).astype(np.int64, copy=False)
    out[VOL_LANDSCAPE_IS_SKETCH_CENTROID] = is_cent
    return out


def _build_landscape_full_sampled_plot_df(exp: DashboardExperiment) -> pd.DataFrame:
    """Merge ``ind.sampled.pkl`` / ``z.sampled.pkl`` with the analysis table.

    Adds volume covariates from ``vol_pca_all.pkl`` to the sampled rows.
    """
    outdir = landscape_full_outdir(exp.workdir, exp.epoch)
    ind_path = os.path.join(outdir, "ind.sampled.pkl")
    z_path = os.path.join(outdir, "z.sampled.pkl")
    if not (os.path.isfile(ind_path) and os.path.isfile(z_path)):
        raise FileNotFoundError(
            f"Landscape full outputs missing under {outdir} (expected "
            "ind.sampled.pkl and z.sampled.pkl from analyze_landscape_full)."
        )

    ind = np.asarray(utils.load_pkl(ind_path), dtype=np.int64)
    z_s = np.asarray(utils.load_pkl(z_path), dtype=np.float64)
    if z_s.ndim != 2:
        raise ValueError("z.sampled.pkl must contain a 2-D array.")
    if len(ind) != len(z_s):
        raise ValueError("ind.sampled.pkl and z.sampled.pkl have different lengths.")
    zdim = int(exp.z.shape[1])
    if z_s.shape[1] != zdim:
        raise ValueError(f"z.sampled.pkl width {z_s.shape[1]} != run z dim {zdim}.")

    n_full = len(exp.plot_df)
    if ind.min() < 0 or ind.max() >= n_full:
        raise ValueError(
            "ind.sampled.pkl contains row indices outside the current analysis table."
        )

    # Ensure sketch-centroid particle rows are present.
    # `ind.sampled.pkl` is a performance sample; if it drops centroid rows, the
    # volume-landscape UI cannot show italics for those volumes.
    # We union the sketch centroid rows (`centers_ind.txt`) into the sampled indices.
    centers_ind = _sketch_centers_ind_for_epoch(exp.workdir, exp.epoch)
    if centers_ind is not None and len(centers_ind):
        ind_used = np.unique(
            np.concatenate([ind, centers_ind.astype(np.int64, copy=False)])
        )
        ind_used = ind_used[(ind_used >= 0) & (ind_used < n_full)]
    else:
        ind_used = ind

    base = exp.plot_df.iloc[ind_used].copy().reset_index(drop=True)
    zdim = int(exp.z.shape[1])
    z_used = np.asarray(exp.z[ind_used], dtype=np.float64)
    for i in range(zdim):
        base[f"z{i}"] = z_used[:, i]

    base[VOL_LANDSCAPE_3D_PLOT_DF_ROW] = ind_used.astype(np.int64, copy=False)

    n_particles = n_full
    vol_all_path = os.path.join(outdir, "vol_pca_all.pkl")
    if os.path.isfile(vol_all_path):
        v = np.asarray(utils.load_pkl(vol_all_path), dtype=np.float64)
        if v.ndim == 2 and v.shape[0] == n_particles:
            for j in range(v.shape[1]):
                base[f"landscape_vol_PC{j + 1}"] = v[ind_used, j]

    umap_path = os.path.join(outdir, "umap_vol_pca.pkl")
    if os.path.isfile(umap_path):
        u = np.asarray(utils.load_pkl(umap_path), dtype=np.float64)
        if u.ndim == 2 and u.shape[0] == n_particles and u.shape[1] >= 2:
            base["landscape_vol_UMAP1"] = u[ind_used, 0]
            base["landscape_vol_UMAP2"] = u[ind_used, 1]

    cl_path = os.path.join(outdir, "full_clustering", "cluster_labels.pkl")
    if os.path.isfile(cl_path):
        cl = np.asarray(utils.load_pkl(cl_path), dtype=np.int64)
        if cl.shape[0] == n_particles:
            base["landscape_vol_cluster"] = cl[ind_used]

    return attach_landscape_nearest_sketch_vol_column(exp, base)


def landscape_full_sampled_plot_df(exp: DashboardExperiment) -> pd.DataFrame:
    """The sampled plot table, kept on the run as loaded with the stamp of what it is
    made from (``_landscape_full_sampled_df_stamp``): a table made again replaces the
    one kept, and a run loaded again starts without one.
    """
    stamp = _landscape_full_sampled_df_stamp(exp)
    with exp.kept_lock:
        kept = exp.kept.get("landscape table")

    if kept is not None and kept[0] == stamp:
        return kept[1]

    built = _build_landscape_full_sampled_plot_df(exp)
    with exp.kept_lock:
        exp.kept["landscape table"] = (stamp, built)

    return built
