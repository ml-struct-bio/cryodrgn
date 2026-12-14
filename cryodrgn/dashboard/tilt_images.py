"""Map each plotted particle to its tilt images, lowest dose first.

A tilt-series star file lists one row per tilt image. cryoDRGN's latent
coordinates have one row per particle. The montage shows the lowest-dose tilt
unless the user steps to another tilt of that same particle.

Dose order follows the first column that is present and finite for every tilt
of the particle:

* ``_rlnAccumulatedDose``, smallest first
* otherwise ``_rlnMicrographPreExposure``, smallest first
* otherwise ``_rlnCtfScalefactor``, largest first

The last of these is the order cryoDRGN already uses for ``tilt_numbers``:
the highest CTF scale factor is tilt 0, the least-exposed image. When none of
the columns is usable, the star file's own order is kept and its first image
is the default.
"""

from __future__ import annotations

import logging

import numpy as np

logger = logging.getLogger(__name__)


def lowest_dose_order(
    indices: np.ndarray,
    *,
    accumulated_dose: np.ndarray | None = None,
    pre_exposure: np.ndarray | None = None,
    ctf_scale: np.ndarray | None = None,
) -> np.ndarray:
    """Return ``indices`` sorted so the lowest-dose tilt is first."""
    indices = np.asarray(indices, dtype=int)
    n = int(indices.shape[0])
    if n == 0:
        return indices

    def usable(values: np.ndarray | None) -> np.ndarray | None:
        if values is None:
            return None
        arr = np.asarray(values, dtype=float)
        if arr.shape != (n,) or not np.isfinite(arr).all():
            return None
        return arr

    dose = usable(accumulated_dose)
    if dose is not None:
        return indices[np.argsort(dose, kind="mergesort")]
    exposure = usable(pre_exposure)
    if exposure is not None:
        return indices[np.argsort(exposure, kind="mergesort")]
    scale = usable(ctf_scale)
    if scale is not None:
        return indices[np.argsort(-scale, kind="mergesort")]
    return indices.copy()


def _series(frame, column: str) -> np.ndarray | None:
    if column not in frame.columns:
        return None
    return frame[column].to_numpy()


def build_tilt_by_particle(
    particles_path: str,
    *,
    n_particles: int | None = None,
    keep_tilt_indices: np.ndarray | slice | None = None,
) -> list[np.ndarray] | None:
    """Tilt-stack indices per particle, lowest dose first.

    Returns ``None`` when ``particles_path`` is not a tilt-series star file, or
    when a required particle count does not match the groups that remain after
    ``keep_tilt_indices``. The latter refuses the map rather than showing an
    image from the wrong particle.

    Indices are positions in the star file, which is how the image reader
    addresses a star stack. ``keep_tilt_indices`` lists the star rows an ab
    initio run read: its ``--tilt-ind``, its ``--ind`` particles expanded to
    their tilt images, or, in configs older than ``--tilt-ind``, its ``--ind``
    (which then listed tilt images). A VAE tilt run leaves it unset: its
    ``--ind`` file lists particles, and the caller indexes this list with
    those particle ids.
    """
    path = str(particles_path or "")
    if not path.lower().endswith(".star"):
        return None
    try:
        from cryodrgn.dataset import TiltSeriesData
        from cryodrgn.starfile import parse_star

        star_df, _optics = parse_star(path)
        groups, _tilt_to_particle = TiltSeriesData.parse_particle_tilt(path)
    except Exception:
        logger.warning("Could not read tilt groups from %s", path, exc_info=True)
        return None

    keep: set[int] | None = None
    if isinstance(keep_tilt_indices, slice):
        keep = {int(i) for i in np.arange(len(star_df))[keep_tilt_indices]}
    elif keep_tilt_indices is not None:
        keep = {int(i) for i in np.asarray(keep_tilt_indices).ravel()}

    ordered: list[np.ndarray] = []
    for group in groups:
        idxs = np.asarray(group, dtype=int)
        if keep is not None:
            idxs = np.asarray([int(i) for i in idxs if int(i) in keep], dtype=int)
        if idxs.size == 0:
            continue
        sub = star_df.iloc[idxs]
        ordered.append(
            lowest_dose_order(
                idxs,
                accumulated_dose=_series(sub, "_rlnAccumulatedDose"),
                pre_exposure=_series(sub, "_rlnMicrographPreExposure"),
                ctf_scale=_series(sub, "_rlnCtfScalefactor"),
            )
        )
    if not ordered:
        return None
    if n_particles is not None and len(ordered) != int(n_particles):
        logger.warning(
            "Tilt groups (%s) do not match plotted particles (%s); "
            "particle images stay off.",
            len(ordered),
            n_particles,
        )
        return None
    return ordered
