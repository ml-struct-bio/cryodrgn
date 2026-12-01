"""What the two volume test files share: the run they serve, the stand-ins' readers, and
the views and cameras ChimeraX was asked for.

For ``test_dashboard_volumes.py`` and ``test_dashboard_volume_requests.py``, and
``drgnai_run`` for ``gpu_suite.py`` too.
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
from tests.dashboard.stand_ins import nothing_shown_map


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


def drgnai_run(
    src: str,
    dst: str,
    *,
    params: dict,
    norm: bool = True,
    device: str = "cpu",
    analyze_volumes: bool = False,
    invert: bool = False,
    apix: float | None = None,
) -> str:
    """The run ``src`` as a ``cryodrgn abinit`` (DRGN-AI) run at ``dst``: a DRGN-AI
    decoder of random weights (``models_ai.HyperVolume(**params)``) in place of its
    own, saved from ``device`` (a run trained on a GPU saves tensors of that GPU), and
    the configuration that marks such a run (``data_norm_mean``).

    ``norm`` keeps the run's ``dataset_args.norm``, which abinit does not write (and
    which ``eval_vol`` reads before ``data_norm_*``, unlike the dashboard). With
    ``analyze_volumes`` the volumes of the k-means folder are made again by the new
    decoder, as analyze makes a DRGN-AI run's (``analysis_drgnai.VolumeGenerator``),
    inverted with ``invert`` and at ``apix`` (by default the source volumes'): else they
    are the source run's.
    """
    import torch
    import yaml

    from cryodrgn import models_ai
    from cryodrgn.analysis_drgnai import VolumeGenerator
    from cryodrgn.lattice import Lattice
    from cryodrgn.mrcfile import parse_mrc

    weights = f"weights.{DASHBOARD_ANALYZE_EPOCH}.pkl"
    run = linked_run(src, dst, without=(weights, "config.yaml", ANALYZE))
    kmeans = next(
        n
        for n in sorted(os.listdir(os.path.join(src, ANALYZE)))
        if n.startswith("kmeans")
    )
    linked_run(
        os.path.join(src, ANALYZE),
        os.path.join(run, ANALYZE),
        without=(kmeans,) if analyze_volumes else (),
    )
    torch.manual_seed(0)
    decoder = models_ai.HyperVolume(**params).to(device).eval()
    checkpoint = {
        "hypervolume_params": params,
        "hypervolume_state_dict": decoder.state_dict(),
        "output_mask_radius": params["resolution"] // 2,
    }
    torch.save(checkpoint, os.path.join(run, weights))
    with open(os.path.join(src, "config.yaml")) as fh:
        configs = yaml.safe_load(fh)
    configs.update(data_norm_mean=0.0, data_norm_std=2.0)

    if not norm:
        configs["dataset_args"].pop("norm", None)

    with open(os.path.join(run, "config.yaml"), "w") as fh:
        yaml.safe_dump(configs, fh)

    if analyze_volumes:
        there, here = os.path.join(src, ANALYZE, kmeans), os.path.join(
            run, ANALYZE, kmeans
        )
        made = [n for n in os.listdir(there) if re.fullmatch(r"vol_\d+\.mrc", n)]
        linked_run(there, here, without=made)

        if apix is None:
            apix = parse_mrc(os.path.join(there, sorted(made)[0]))[1].apix

        generator = VolumeGenerator(
            decoder,
            Lattice(params["resolution"], extent=0.5, device=device),
            params["z_dim"],
            invert,
            checkpoint["output_mask_radius"],
            data_norm=(0.0, 2.0),
            apix=apix,
        )
        with torch.no_grad():
            generator.gen_volumes(
                here, np.loadtxt(os.path.join(there, "z_values.txt"), ndmin=2)
            )

    return run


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


@contextmanager
def nothing_to_show(path: str):
    """The map at ``path`` shows nothing for a while, at any contour level the dashboard
    asks for (``nothing_shown_map``).
    """
    from cryodrgn.mrcfile import parse_mrc, write_mrc

    data, header = parse_mrc(path)
    empty = nothing_shown_map(np.asarray(data).shape)
    kept = path + ".kept"
    os.replace(path, kept)
    try:
        write_mrc(path, empty, header=header)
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
