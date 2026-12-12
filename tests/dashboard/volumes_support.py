"""What the two volume test files share: the run they serve, the stand-ins' readers, and
the views and cameras ChimeraX was asked for.

For ``test_dashboard_volumes.py`` and ``test_dashboard_volume_requests.py``, and
``drgnai_run`` for ``gpu_suite.py`` too, ``JobClock`` for the trajectory files too,
``until_workers_ready`` for the tests of the decode workers and ``gpu_suite.py`` too.
"""

import os
import re
import select
import shutil
import threading
import time
from contextlib import contextmanager

import numpy as np
from scipy.spatial.transform import Rotation

from cryodrgn import utils
from tests.dashboard.browser_support import BROWSER_REPORTS_ENV
from tests.dashboard.conftest import (
    DASHBOARD_ANALYZE_EPOCH,
    _dashboard_write_minimal_landscape_full,
    _dashboard_write_minimal_landscape_volpca,
)
from tests.dashboard.stand_ins import (
    FakeChimeraX,
    images_read,
    nothing_shown_map,
    read_render_frames,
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
        # The generator writes its points as well: through a link, into src's run.
        linked_run(there, here, without=[*made, "z_values.txt"])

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
    """Do the frames of a rotating GIF turn about y in equal steps, a full turn in all?
    If they do not, the test fails here and the failure says what they show instead
    (``_turning_seen``): a False would leave ``assert False`` and no word of what was
    drawn.
    """
    steps = [direction(a).T @ direction(b) for a, b in zip(frames, frames[1:])]
    if np.allclose(steps, after_turns(("y", 360 / len(frames))), atol=1e-5):
        return True

    try:
        seen = _turning_seen(frames)
    except Exception as exc:  # saying what was seen must not take the failure's place
        seen = (
            f"A rotating GIF of {len(frames)} frames does not turn once round; what "
            f"it shows instead could not be said ({type(exc).__name__}: {exc})."
        )

    raise AssertionError(seen)


def _turn_made(step: np.ndarray) -> str:
    """A change of the camera's direction as the ``turn`` that makes it ("y 90"), with
    the axis in full where it is none of ChimeraX's three.
    """
    step = np.asarray(step, dtype=float)

    # Asked for the turn of a matrix that is none, scipy fails for some (a mirror, all
    # zeros) and answers for the rest with that of the nearest one that is (for twice
    # the identity: no turn). Such a matrix is said as it is.
    if not np.allclose(step @ step.T, np.eye(3), atol=1e-3) or np.linalg.det(step) < 0:
        return f"no turn at all: {np.round(step, 6).tolist()}"

    # ChimeraX turns the scene by moving the camera the other way (``after_turns``).
    turn = -Rotation.from_matrix(step).as_rotvec()
    degrees = float(np.degrees(np.linalg.norm(turn)))

    if degrees < 1e-4:
        return "none"

    axis = turn / np.linalg.norm(turn)
    for name, vec in AXES.items():
        along = float(axis @ np.asarray(vec))

        if np.abs(axis - along * np.asarray(vec)).max() < 1e-6:
            # A half turn is the same either way round.
            half = degrees > 180 - 1e-4
            return f"{name} {degrees if half else np.sign(along) * degrees:.6g}"

    return "({:.6f}, {:.6f}, {:.6f}) {:.6g}".format(*axis, degrees)


def _repeats_counted(words) -> str:
    """``words`` in a line, a word that comes several times in a row said once, with
    the count in words: "y 90 x3" would read as a turn about x.
    """
    runs: list = []
    for word in words:
        if runs and runs[-1][0] == word:
            runs[-1][1] += 1
        else:
            runs.append([word, 1])

    return " | ".join(w if n == 1 else f"{n} times {w}" for w, n in runs)


def _image_seen(frames) -> str:
    """What the frames of one image show, in a line: which picture of its volume each
    is (ChimeraX counts them from 0 as it saves them), the volume, and the turn from
    each frame to the next. Of frames that all show one volume, as a rotating GIF's do,
    it names those whose turn to the next is not the one ``turns_once_round`` expects.
    """
    saved = " ".join("-" if frame is None else str(frame["frame"]) for frame in frames)
    line = f"{len(frames)} frame{'' if len(frames) == 1 else 's'}, saved as {saved}"

    if any(frame is None for frame in frames):
        return f"{line} (-: a frame that shows nothing)"

    volumes = shown(frames)
    steps = [direction(a).T @ direction(b) for a, b in zip(frames, frames[1:])]
    one_volume = len(set(volumes)) == 1
    line += ", of volume" + (
        f" {volumes[0]}" if one_volume else "s " + " ".join(map(str, volumes))
    )

    if steps:
        line += f", turns {_repeats_counted(_turn_made(step) for step in steps)}"

    if one_volume:
        expected = after_turns(("y", 360 / len(frames)))
        off = [
            f"{n}>{n + 1}"
            for n, step in enumerate(steps)
            if not np.allclose(step, expected, atol=1e-5)
        ]
        line += f", off: frames {' '.join(off)}" if off else ""

    return line


def _start_seen(start: dict, first: float) -> str:
    """One start of the fake ChimeraX in a line: when it began, counted from the
    ``first``, and for how long it ran (two that ran at once show here), the pictures
    it saved, the turns it was told to make, and how it ended, with ChimeraX's words if
    it failed. A start that a test made to hang has not ended.
    """
    saved = [os.path.basename(path) for path in start["saved"]]
    turns = [c.split(None, 1)[1] for c in start["commands"] if c.startswith("turn ")]
    when = f"at {start['started'] - first:.2f} s"
    names = f" ({saved[0]} to {saved[-1]})" if saved else ""
    told = f"told to turn {_repeats_counted(turns)}" if turns else "told no turn"
    ended = f"status {start['status']}"

    if start.get("hung"):
        ended = "made to hang"
    else:
        when += f" for {start['seconds']:.2f} s"

        if start.get("error"):
            ended += f" ({start['error']})"

    return f"{when}, {len(saved)} pictures saved{names}, {told}, {ended}"


def _starts_seen(fake) -> list:
    """What the fake ChimeraX was started for since its records were last forgotten
    (``FakeChimeraX.forget``), a line a start, in the order they ended.
    """
    starts = fake.launches()
    first = min((start["started"] for start in starts), default=0.0)
    lines = [
        "The fake ChimeraX's starts since they were last forgotten, in the order they "
        'ended ("at": when each began, counted from the first; "for": how long it ran):'
    ]

    said = [f"  {n}: {_start_seen(start, first)}" for n, start in enumerate(starts, 1)]

    return lines + (said or ["  none on record"])


def _turning_seen(frames) -> str:
    """What a failure of ``turns_once_round`` says: the turn it expected, what every
    image the test has read shows (``_image_seen``; the test's report keeps them under
    these names), and what the fake ChimeraX in use was started for (``_starts_seen``).
    A picture in another one's place (saved as 0 1 3 2, drawn by turns that were right)
    can then be told from a camera that was set wrong.
    """
    expected = _turn_made(after_turns(("y", 360 / len(frames))))
    lines = [
        f"A rotating GIF of {len(frames)} frames does not turn once round: from each "
        f"frame to the next the turn should be {expected}.",
        "Every image the test has read, oldest first, by its name in evidence/ of the "
        f"test's report (a folder of its own where ${BROWSER_REPORTS_ENV} names one); "
        'frames are counted from 0. "saved as": which picture of its volume each frame '
        'is, by the count ChimeraX kept while it saved them. "off": where the frames '
        "all show one volume, those whose turn to the next is not a full turn about y "
        "shared out evenly.",
    ]
    checked = None
    for name, image in images_read().items():
        try:
            seen = read_render_frames(image, empty=True)
        except Exception as exc:  # one of them may be the damaged one
            lines.append(f"  {name}: cannot be read ({type(exc).__name__}: {exc})")
            continue

        lines.append(f"  {name}: {_image_seen(seen)}")
        checked = len(lines) - 1 if seen == frames else checked

    if checked is None:
        lines.append(f"  the frames checked, of none of them: {_image_seen(frames)}")
    else:
        lines[checked] += "  <-- the one checked"

    fake = FakeChimeraX.in_use()

    if fake is not None:
        try:
            lines += _starts_seen(fake)
        except Exception as exc:  # the images are said all the same
            why = f"{type(exc).__name__}: {exc}"
            lines.append(f"The fake ChimeraX's starts could not be said ({why}).")

    return "\n".join(lines)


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
    """Holds the stand-in decode until the test lets volumes through (never for ever).

    Set as a stand-in GPU's ``hold``, it is two named pipes in the stand-in GPU's
    folder, which the test keeps open. Before each volume the stand-in decoder, in the
    decode worker it runs in, writes a byte to one (``arrived`` waits for them) and
    reads a byte of the other (``let_through`` writes them). Taken away (``hold =
    None``), it lets every decode go on.
    """

    def __init__(self) -> None:
        self.path = None
        self._go = self._came = None

    def attach(self, path: str) -> None:
        for end in (path, path + ".came"):
            os.mkfifo(end)
        # Each pipe is open both ways here: no write waits for the other side.
        self._go = os.open(path, os.O_RDWR)
        self._came = os.open(path + ".came", os.O_RDWR)
        self.path = path

    def detach(self) -> None:
        if self._go is None:
            return

        for end in (self.path, self.path + ".came"):
            os.remove(end)
        os.close(self._go)  # a decode held reads the end of the pipe, and goes on
        os.close(self._came)
        self._go = self._came = None

    def let_through(self, count: int) -> None:
        os.write(self._go, b"." * count)

    def arrived(self, count: int = 1, timeout_s: float = 60.0) -> None:
        """Wait until ``count`` more volumes have come to the brake."""
        ends = time.monotonic() + timeout_s
        while count > 0:
            left = ends - time.monotonic()

            if left <= 0 or not select.select([self._came], [], [], left)[0]:
                raise RuntimeError(f"{count} more volumes never came to the brake")

            count -= len(os.read(self._came, count))

    def wake(self) -> None:
        """Wake ``arrived`` as a volume that came would: for a request that ended before
        its decode came to the brake.
        """
        os.write(self._came, b".")


def starting_workers() -> list:
    """The threads that start decode workers ahead of their first calls and get them
    ready (``decode_workers.start``: a page that decodes starts them as it opens), as
    long as they run.
    """
    return [
        thread
        for thread in threading.enumerate()
        if thread.name.startswith("start-the-decode-worker-of-gpu-")
    ]


def until_workers_ready(timeout_s: float = 60.0) -> None:
    """Wait until the decode workers started ahead of their first calls are ready
    (``timeout_s`` at most for each).
    """
    for thread in starting_workers():
        thread.join(timeout_s)


def rgb_hex(css: str) -> str:
    """``rgb(0, 37, 255)`` or ``rgba(...)`` as ``#0025ff``."""
    return "#%02x%02x%02x" % tuple(int(v) for v in re.findall(r"\d+", css)[:3])


class JobClock:
    """The clock by which the server keeps its decode and render jobs, which a test sets
    ``ahead`` (in seconds) instead of waiting.
    """

    def __init__(self, monkeypatch) -> None:
        from cryodrgn.dashboard import volume_caches

        self.ahead = 0.0
        self._real = volume_caches.time.monotonic
        # In place of the module ``time`` there, of which only ``monotonic`` is used.
        monkeypatch.setattr(volume_caches, "time", self)

    def monotonic(self) -> float:
        return self._real() + self.ahead
