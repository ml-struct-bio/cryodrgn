"""What the two volume test files share: the run they serve, the stand-ins' readers, and
the views and cameras ChimeraX was asked for.

For ``test_dashboard_volumes.py`` and ``test_dashboard_volume_requests.py``.
"""

import os
import re
import shutil
import threading
from contextlib import contextmanager

import numpy as np
from scipy.spatial.transform import Rotation

from cryodrgn import utils
from tests.dashboard.conftest import (
    DASHBOARD_ANALYZE_EPOCH,
    _dashboard_write_minimal_landscape_full,
    _dashboard_write_minimal_landscape_volpca,
)


ANALYZE = f"analyze.{DASHBOARD_ANALYZE_EPOCH}"
LANDSCAPE = f"landscape.{DASHBOARD_ANALYZE_EPOCH}"
SKETCH_VOLUMES = [1, 2, 3]
SKETCH_STATES = [0, 1, 1]


EXPLORER = "/api/explorer_volume_media"
CATALOG = "/api/volume_viewer/analyze_volumes_chimerax_batch"
TRAJECTORY = "/api/trajectory_volumes"
ANIMATIONS = "/api/landscape_volpca/generate_animations"


def linked_run(src: str, dst: str, *, own=(), without=()) -> str:
    """``src`` as a folder of links: quick to make. ``own`` entries are copied, to be
    changed by a test; ``without`` are left out."""
    os.makedirs(dst)
    for name in os.listdir(src):
        if name.startswith("landscape.") or name in without:
            continue
        there, here = os.path.join(src, name), os.path.join(dst, name)
        if name not in own:
            os.symlink(there, here)
        elif os.path.isdir(there):
            shutil.copytree(there, here)
        else:
            shutil.copy2(there, here)
    return dst


def run_with_landscape(src: str, dst: str, *, full: bool = False) -> str:
    """A linked copy of the run with a volume landscape of three real maps in two
    states (and, with ``full``, the per-particle outputs of ``analyze_landscape_full``)."""
    run = linked_run(src, dst, own=(ANALYZE,))
    sketch = os.path.join(_dashboard_write_minimal_landscape_volpca(run), "kmeans3")
    for vol in SKETCH_VOLUMES:
        shutil.copy2(
            os.path.join(run, ANALYZE, "kmeans5", f"vol_{vol:03d}.mrc"),
            os.path.join(sketch, f"vol_{vol:03d}.mrc"),
        )
    states = os.path.join(run, LANDSCAPE, "sketch_clustering_0.5")
    os.makedirs(states)
    utils.save_pkl(np.array(SKETCH_STATES), os.path.join(states, "state_labels.pkl"))
    if full:
        _dashboard_write_minimal_landscape_full(run)
    return run


def sketch_volume(run_folder: str, vol: int) -> str:
    return os.path.join(run_folder, LANDSCAPE, "kmeans3", f"vol_{vol:03d}.mrc")


AXES = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}


def after_turns(*turns) -> np.ndarray:
    """The rotation of ChimeraX's camera after ``turn <axis> <degrees>`` commands from
    its standard view: ChimeraX turns the scene by moving the camera the other way."""
    out = np.eye(3)
    for axis, degrees in turns:
        vec = np.asarray(AXES.get(axis, axis), dtype=float)
        step = Rotation.from_rotvec(-np.radians(degrees) * vec / np.linalg.norm(vec))
        out = out @ step.as_matrix()
    return out


def direction(render: dict) -> np.ndarray:
    """The rotation part of the camera an image was drawn from."""
    return np.asarray(render["camera"]).reshape(3, 4)[:, :3]


def camera_of(view_matrix: str) -> np.ndarray:
    """The twelve numbers of a ``view_matrix`` reply ("camera 1,0,0,...")."""
    return np.asarray([float(v) for v in view_matrix.replace("camera", "").split(",")])


def same_camera(a, b) -> bool:
    """Equal to the five digits ChimeraX prints a camera with."""
    return np.allclose(np.asarray(a), np.asarray(b), rtol=1e-4, atol=1e-4)


def same_direction(renders, expected=None) -> bool:
    first = direction(renders[0]) if expected is None else expected
    return all(np.allclose(direction(r), first, atol=1e-4) for r in renders)


def shown(renders) -> list:
    """Which volume each image shows: a particle row, or a catalog identity."""
    return [r["volume"].get("row", r["volume"].get("catalog")) for r in renders]


def latents(renders) -> np.ndarray:
    """The latent vector each image's volume was decoded at, one row per image."""
    return np.array([r["volume"]["z"] for r in renders])


def turns_once_round(frames) -> bool:
    """Do the frames of a rotating GIF turn about y in equal steps, a full turn in all?"""
    steps = [direction(a).T @ direction(b) for a, b in zip(frames, frames[1:])]
    return np.allclose(steps, after_turns(("y", 360 / len(frames))), atol=1e-5)


@contextmanager
def unreadable(path: str):
    """The volume file at ``path`` is empty for a while, as after a failed copy."""
    kept = path + ".kept"
    os.replace(path, kept)
    try:
        with open(path, "wb"):
            pass
        yield
    finally:
        os.replace(kept, path)


class Brake:
    """Holds the stand-in decode until the test lets volumes through (never for ever)."""

    def __init__(self) -> None:
        self._free = threading.Semaphore(0)

    def __call__(self, _position: int) -> None:
        if not self._free.acquire(timeout=30):
            raise RuntimeError("the test did not let the decode go on")

    def let_through(self, count: int) -> None:
        for _ in range(count):
            self._free.release()


def rgb_hex(css: str) -> str:
    """``rgb(0, 37, 255)`` or ``rgba(...)`` as ``#0025ff``."""
    return "#%02x%02x%02x" % tuple(int(v) for v in re.findall(r"\d+", css)[:3])
