"""Stand-ins for the dashboard's GPU decode and its ChimeraX renders, for browser tests.

The stand-ins keep the one property such tests need, identity. The stand-in decoder writes,
into each volume, the latent vector it was asked for (and the particle row when that vector
is a particle's own); the stand-in renderer draws each volume as a few pixels that spell out
that vector, or a hash of the data for the catalog volumes. ``read_identity`` reads them back
from an image the page shows. Everything else in the server is the real code.

A test module makes its server from ``stand_in_dashboard`` and opens the page with its
driver::

    @pytest.fixture(scope="module")
    def stand_in_server(dashboard_workdir):
        with stand_in_dashboard(dashboard_workdir) as server:
            yield server

    @pytest.fixture
    def traj(browser_page, stand_in_server):
        return TrajectoryPage(browser_page, stand_in_server["url"]).open()

The landscape pages draw the sketched volumes of a run, which are files on disk:
``stand_in_volume_renders`` replaces their two ChimeraX renderers by renders that name
each volume by its number, and ``volumes_in_gif`` reads an animation back.

One level lower, for tests of the decode and the ChimeraX renders themselves:
``stand_in_gpu`` replaces only ``cryodrgn eval_vol`` (the decode on the GPU) and
``fake_chimerax`` only the ChimeraX program, with an executable that saves real images
which ``read_render`` reads back (which volume, colour and view it was asked for).
``chimerax_stand_in_dashboard`` is a live dashboard with both. The dashboard's own
decode, cache and ChimeraX code then runs as it does in use.
"""

import base64
import fcntl
import hashlib
import io
import json
import os
import re
import select
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.request
import zlib
from contextlib import contextmanager
from functools import partial

import numpy as np
import pytest

# The dashboard's decode of a share as this module finds it, before any test has put a
# stand-in in its place: ``decode_on_a_stand_in_gpu`` runs it.
from cryodrgn.dashboard.particle_explorer import (
    _decode_z_values_worker as _dashboards_decode_worker,
)
from tests.dashboard.browser_support import keep_for_the_report, kept_for_the_report
from tests.dashboard.conftest import (
    _patch_explorer_volumes_eligible,
    dashboard_live_server,
)

# A decoded stand-in volume starts with this value, then the particle row (-1 for a point
# between particles), then the latent vector.
_MAGIC = 7340.0
_Z_OFFSET = 128.0
_Z_SCALE = 65536.0


def nothing_shown_map(shape) -> np.ndarray:
    """A map of which ChimeraX 1.9 shows nothing at a level above zero, at 2 SDs or at
    the level it opens the map at (``nov30_b1_b6/smoke_cx/rev``): zeros, but for -1 at
    every hundredth value. (A map of zeros at 2 SDs shows the faces of its box.)
    """
    vol = np.zeros(shape, dtype=np.float32)
    vol.reshape(-1)[::100] = -1.0

    return vol


def _fake_volume(z: np.ndarray, row: int, size: int) -> np.ndarray:
    """A smooth blob (so iso-level helpers see an ordinary map) carrying ``z`` and ``row``."""
    ax = np.linspace(-1.0, 1.0, size, dtype=np.float32)
    zz, yy, xx = np.meshgrid(ax, ax, ax, indexing="ij")
    vol = np.exp(-4.0 * (xx * xx + yy * yy + zz * zz)).astype(np.float32)
    flat = vol.reshape(-1)
    flat[0] = _MAGIC
    flat[1] = float(row)
    flat[2 : 2 + len(z)] = z.astype(np.float32)
    return vol


def _fake_decoder(volume_size: int, apix: float = 1.0):
    """Stand-in for ``particle_explorer._decode_z_values_to_vol_paths`` (the GPU
    decode), writing ``volume_size`` voxels a side of ``apix`` Å.
    """

    def decode(exp, z_values, mrc_dir, *, progress_token=None):
        from cryodrgn.mrcfile import write_mrc

        z_values = np.asarray(z_values, dtype=np.float64).reshape(len(z_values), -1)
        z_all = np.asarray(exp.z, dtype=np.float64)
        paths = []
        for i, z in enumerate(z_values):
            gap = np.abs(z_all - z).max(axis=1)
            row = int(np.argmin(gap)) if float(gap.min()) < 1e-6 else -1
            path = os.path.join(mrc_dir, f"vol_{i + 1:03d}.mrc")
            write_mrc(path, _fake_volume(z, row, volume_size), Apix=apix)
            paths.append(path)
        return paths

    return decode


def _identity_png(data: np.ndarray, zdim: int) -> bytes:
    """A few pixels naming the volume: kind, particle row or data hash, latent vector."""
    from PIL import Image

    flat = np.asarray(data, dtype=np.float32).reshape(-1)
    width = 2 + zdim
    img = Image.new("RGB", (width, 3), (255, 255, 255))
    px = img.load()
    if abs(float(flat[0]) - _MAGIC) < 1e-3:
        row = int(round(float(flat[1]))) + 1
        px[0, 0] = (40, (row >> 8) & 255, row & 255)
        for k in range(zdim):
            v = int(round((float(flat[2 + k]) + _Z_OFFSET) * _Z_SCALE))
            px[2 + k, 0] = ((v >> 16) & 255, (v >> 8) & 255, v & 255)
    else:
        digest = hashlib.sha1(flat.tobytes()).digest()
        px[0, 0] = (80, digest[0], digest[1])
        px[1, 0] = (digest[2], digest[3], digest[4])
    for x in range(width):  # a fixed pattern: never "mostly blank"
        px[x, 1] = ((37 * x) % 256, 0, 255 - (37 * x) % 256)
        px[x, 2] = (0, (91 * x) % 256, 0)
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    return buf.getvalue()


def _fake_renderer(zdim: int):
    """Stand-in for ``render_landscape_cycle_static_views`` (ChimeraX)."""

    def render(views, *, chimerax_cpus=1, **_kwargs):
        from cryodrgn.mrcfile import parse_mrc

        paths = []
        for view in views:
            data, _ = parse_mrc(view.mrc_path)
            with open(view.out_png, "wb") as fh:
                fh.write(_identity_png(data, zdim))
            paths.append(view.out_png)
        return paths, None

    return render


def read_identity(src: str, zdim: int) -> dict:
    """What a stand-in image names: ``{"row": int, "z": [...]}`` or ``{"catalog": hash}``."""
    from PIL import Image

    b64 = src.split(",", 1)[1] if src.startswith("data:") else src
    img = Image.open(io.BytesIO(base64.b64decode(b64))).convert("RGB")
    px = img.load()
    kind, a, b = px[0, 0]
    if kind == 40:
        z = []
        for k in range(zdim):
            r, g, bb = px[2 + k, 0]
            z.append(((r << 16) | (g << 8) | bb) / _Z_SCALE - _Z_OFFSET)
        return {"row": ((a << 8) | b) - 1, "z": z}
    c, d, e = px[1, 0]
    return {"catalog": bytes([a, b, c, d, e]).hex()}


def catalog_identity(mrc_path: str) -> str:
    from cryodrgn.mrcfile import parse_mrc

    data, _ = parse_mrc(mrc_path)
    flat = np.asarray(data, dtype=np.float32).reshape(-1)
    return hashlib.sha1(flat.tobytes()).digest()[:5].hex()


@contextmanager
def stand_in_dashboard(dashboard_workdir: str):
    """A live dashboard whose GPU decode and ChimeraX renders are the stand-ins above.

    Yields ``{"url", "zdim", "workdir"}``. The server runs in this process, so the
    stand-ins are module patches, undone on exit.
    """
    from cryodrgn.dashboard import particle_explorer, volume_slice_viewer
    from cryodrgn.dashboard.data import load_experiment
    from cryodrgn.mrcfile import parse_mrc

    exp = load_experiment(dashboard_workdir)
    zdim = int(np.asarray(exp.z).shape[1])
    # Decoded as the run's own decode would be: on the grid and at the pixel size of
    # the volumes of cryodrgn analyze, which Save writes beside them.
    pc1 = os.path.join(dashboard_workdir, "analyze.2", "pc1", "vol_001.mrc")
    size, apix = 16, 1.0
    if os.path.isfile(pc1):
        volume, header = parse_mrc(pc1)
        size, apix = int(np.asarray(volume).shape[0]), header.apix

    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", "0")
        mp.setattr(
            particle_explorer,
            "_decode_z_values_to_vol_paths",
            _fake_decoder(size, apix),
        )
        render = _fake_renderer(zdim)
        mp.setattr(particle_explorer, "render_landscape_cycle_static_views", render)
        mp.setattr(volume_slice_viewer, "render_landscape_cycle_static_views", render)
        with _patch_explorer_volumes_eligible(True), dashboard_live_server(
            dashboard_workdir
        ) as url:
            yield {"url": url, "zdim": zdim, "workdir": dashboard_workdir}


# ---------------------------------------------------------------------------
# The landscape pages: renders that name a sketched volume by its number
# ---------------------------------------------------------------------------


def _volume_of(mrc_path: str) -> int:
    return int(re.search(r"vol_(\d+)\.mrc$", os.path.basename(mrc_path)).group(1))


def _colour_of(volume: int) -> tuple[int, int, int]:
    return ((volume * 67) % 256, (volume * 131) % 256, 255 - (volume * 29) % 256)


def volumes_in_gif(gif: bytes) -> list[int]:
    """The volumes a stand-in animation shows, in the order it plays them."""
    from PIL import Image

    names = {_colour_of(volume): volume for volume in range(1, 200)}
    played: list[int] = []
    with Image.open(io.BytesIO(gif)) as image:
        for frame in range(getattr(image, "n_frames", 1)):
            image.seek(frame)
            r, g, b = image.convert("RGB").getpixel((0, 0))
            volume = min(
                names.items(),
                key=lambda kv: abs(kv[0][0] - r)
                + abs(kv[0][1] - g)
                + abs(kv[0][2] - b),
            )[1]
            if not played or played[-1] != volume:
                played.append(volume)
    return played


@contextmanager
def stand_in_volume_renders(view: str | None = "camera 1,0,0,0,0,1,0,0,0,0,1,0"):
    """ChimeraX replaced, for the landscape pages, by renders that name their volume.

    Each volume is drawn as one flat colour (``volumes_in_gif`` reads them back). The
    view is reported the way ChimeraX reports it: the one asked for, or ``view`` when
    none was (``None``: a ChimeraX that reports no view). Yields the list of what the
    renderer was asked for: one dict per volume, with the view it was to be drawn from.
    """
    from PIL import Image

    from cryodrgn.dashboard import landscape_volpca

    asked: list[dict] = []

    def reported(camera: str | None, wanted: bool) -> str | None:
        if not (wanted and view):
            return None
        return "camera " + camera if camera else view

    def cycle(views, chimerax_cpus=1):
        told = None
        for one in views:
            volume = _volume_of(one.mrc_path)
            Image.new("RGB", (12, 12), _colour_of(volume)).save(one.out_png)
            told = told or reported(one.view_matrix_camera, one.report_view_matrix)
            asked.append(
                {
                    "volume": volume,
                    "colour": one.volume_color,
                    "turns": list(one.view_turns or []),
                    "camera": one.view_matrix_camera,
                }
            )
        return [one.out_png for one in views], told

    def rotate(specs, gif_frames, chimerax_cpus):
        rendered = []
        for spec in specs:
            volume, camera = int(spec["vol_key"]), spec["view_matrix_camera"]
            Image.new("RGB", (12, 12), _colour_of(volume)).save(spec["out_gif"])
            rendered.append((volume, reported(camera, spec.get("report_view_matrix"))))
            asked.append(
                {
                    "volume": volume,
                    "colour": spec["volume_color"],
                    "turns": list(spec["view_turns"] or []),
                    "camera": camera,
                    "frames": gif_frames,
                }
            )
        return rendered

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(landscape_volpca, "render_landscape_cycle_static_views", cycle)
        patch.setattr(landscape_volpca, "batch_landscape_rotate_gifs", rotate)
        yield asked


# ---------------------------------------------------------------------------
# One level lower: only the GPU and the ChimeraX program are replaced
# ---------------------------------------------------------------------------


class StandInGPU:
    """The stand-in GPU of ``stand_in_gpu``: the run's latent dimension, a brake,
    particles whose volumes come out empty, and what it decoded.

    The stand-in decodes in the dashboard's decode workers, other processes, which read
    what a test asks of it in files of its folder ``control``. ``hold``, when a test
    sets it to a ``Brake``, holds each volume until the test lets it through (never for
    ever), to see what the dashboard shows meanwhile. The volumes of the particle rows
    in ``empty`` are maps that show nothing at any contour level the dashboard asks for
    (``nothing_shown_map``). ``decodes()`` says which process decoded what, and when.
    """

    def __init__(self, zdim: int, control: str) -> None:
        self.zdim = zdim
        self.control = control
        self._hold = None

    @property
    def hold(self):
        return self._hold

    @hold.setter
    def hold(self, brake) -> None:
        if self._hold is not None:
            self._hold.detach()

        self._hold = brake

        if brake is not None:
            brake.attach(os.path.join(self.control, _BRAKE))

    @property
    def empty(self) -> set:
        return _empty_rows(self.control)

    @empty.setter
    def empty(self, rows) -> None:
        part = os.path.join(self.control, _EMPTY + ".part")
        with open(part, "w") as fh:
            fh.write(" ".join(str(int(row)) for row in rows))
        os.replace(part, os.path.join(self.control, _EMPTY))

    def decodes(self) -> list:
        """What the stand-in decoded so far, in the order the decodes ended: for each,
        the process (``pid``), its decode worker's GPU (``gpu``), ``what`` it decoded
        (``"volumes"``, or analyze's ``"point"``), of which run (``run``, its folder),
        and when it started and ended (``time.monotonic``, which every process of the
        machine shares).
        """
        try:
            with open(os.path.join(self.control, _DECODES)) as fh:
                return [json.loads(line) for line in fh if line.strip()]
        except OSError:
            return []


# Files of a stand-in GPU's folder: its brake (``Brake``), its empty particle rows, and
# the log of its decodes.
_BRAKE = "brake"
_EMPTY = "empty"
_DECODES = "decodes"


def _empty_rows(control: str | None) -> set:
    try:
        with open(os.path.join(control, _EMPTY)) as fh:
            return {int(row) for row in fh.read().split()}
    except (OSError, TypeError):
        return set()


def _logged(control: str | None, what: str, run, started: float) -> None:
    """Add a decode, which started at ``started`` and ends now, to the stand-in GPU's
    log.
    """
    from cryodrgn.dashboard.decode_workers import worker_gpu

    if control is None:
        return

    line = dict(pid=os.getpid(), gpu=worker_gpu(), what=what, run=run.workdir)
    line.update(start=started, end=time.monotonic())
    with open(os.path.join(control, _DECODES), "a") as fh:
        fh.write(json.dumps(line) + "\n")


def _at_the_brake(brake: str, cap_s: float = 30.0) -> None:
    """Wait for the test to let one volume through the brake ``brake`` (``Brake``: two
    named pipes the test keeps open), in whichever process this runs: say so on one,
    then take a byte of the other. With no brake, or one taken away, go on at once.
    """
    try:
        came = os.open(brake + ".came", os.O_WRONLY | os.O_NONBLOCK)
    except OSError:  # no brake, or the test took it away
        return

    try:
        go = os.open(brake, os.O_RDONLY | os.O_NONBLOCK)
    except OSError:
        os.close(came)

        return

    try:
        os.write(came, b".")
        ends = time.monotonic() + cap_s
        while True:
            left = ends - time.monotonic()

            if left <= 0 or not select.select([go], [], [], left)[0]:
                raise RuntimeError("the test did not let the decode go on")

            try:
                os.read(go, 1)  # a byte the test wrote, or none: the brake is gone

                return
            except BlockingIOError:  # another decode took the byte
                continue
    finally:
        os.close(go)
        os.close(came)


def _say_as_eval_vol(config: str, z_values, device) -> None:
    """What ``cryodrgn eval_vol`` logs and prints of a decode, through its own logger: a
    warning when it is given no GPU, its configuration (printed, on standard output),
    and each latent vector (``cryodrgn dashboard -v`` shows them).
    """
    import pprint

    from cryodrgn import config as configs
    from cryodrgn.commands.eval_vol import logger

    if device is None:
        logger.info("Use cuda False")
        logger.warning("WARNING: No GPUs detected")

    logger.info("Loaded configuration:")
    pprint.pprint(configs.load(config))
    for z in z_values:
        logger.info(z)


def _fake_gen_volumes(volume_size: int, control: str | None = None):
    """Stand-in for ``cryodrgn.analysis.gen_volumes`` (``cryodrgn eval_vol`` on a GPU).

    It reads the z file the dashboard wrote and writes one stand-in volume per line,
    named as ``eval_vol`` names them, in the folder it is given, which it makes as
    eval_vol does; it logs and prints what eval_vol does. Each file appears complete,
    under its final name. It takes eval_vol's options as eval_vol does where a header
    shows them: the pixel size, the box of ``downsample`` and of ``crop`` (which moves
    the origin). The others it marks (``read_stand_in_volume``). Each volume also
    carries, in its last voxel, the GPU of the decode worker that decoded it, plus one.
    The stand-in GPU's brake and empty particle rows are read from its folder
    ``control``.
    """

    def gen_volumes(
        weights,
        config,
        zfile,
        outdir,
        *,
        vol_start_index=1,
        device=None,
        Apix=None,
        flip=False,
        downsample=None,
        invert=None,
        low_pass=None,
        crop=None,
    ):
        from cryodrgn import utils
        from cryodrgn.dashboard.decode_workers import worker_gpu
        from cryodrgn.mrcfile import write_mrc

        apix = 1.0 if Apix is None else float(Apix)
        gpu = worker_gpu()

        for needed in (weights, config, zfile):
            if not os.path.isfile(needed):
                raise FileNotFoundError(needed)
        _held_or_failed(os.path.dirname(weights), gpu)
        epoch = re.search(r"weights\.(\d+)\.pkl$", weights).group(1)
        z_path = os.path.join(os.path.dirname(weights), f"z.{epoch}.pkl")
        z_all = np.asarray(utils.load_pkl(z_path), dtype=np.float64)
        empty = _empty_rows(control)
        z_values = np.loadtxt(zfile, ndmin=2)
        _say_as_eval_vol(config, z_values, device)
        os.makedirs(outdir, exist_ok=True)
        for i, z in enumerate(z_values):
            if control is not None:
                _at_the_brake(os.path.join(control, _BRAKE))
            gap = np.abs(z_all - z).max(axis=1)
            row = int(np.argmin(gap)) if float(gap.min()) < 1e-6 else -1
            volume = _fake_volume(z, row, int(downsample or volume_size))

            if row in empty:
                volume = nothing_shown_map(volume.shape)

            flat = volume.reshape(-1)
            flat[-2] = float(bool(flip)) + 2.0 * float(bool(invert))
            flat[-3] = float(low_pass or 0.0)

            if gpu is not None and row not in empty:  # a mark would show
                flat[-1] = 1.0 + gpu

            origin = {}

            if crop:  # what names the volume and the marks are kept
                cut = (volume.shape[0] - int(crop)) // 2
                end = cut + int(crop)
                head, marks = flat[: 2 + len(z)].copy(), flat[-3:].copy()
                volume = np.ascontiguousarray(volume[cut:end, cut:end, cut:end])
                volume.reshape(-1)[: 2 + len(z)] = head
                volume.reshape(-1)[-3:] = marks
                origin = dict(xorg=cut * apix, yorg=cut * apix, zorg=cut * apix)

            part = os.path.join(outdir, f".part_{i}.mrc")
            write_mrc(part, volume, Apix=apix, **origin)
            os.replace(
                part, os.path.join(outdir, f"vol_{i + int(vol_start_index):03d}.mrc")
            )

    return gen_volumes


# Files a test puts in a run's folder to hold or fail the stand-in GPU's decodes of that
# run, in whichever decode worker they run.
HOLD_DECODES = "stand_in_hold"
FAIL_DECODES = "stand_in_fail"

# A file a test puts in a run's folder to have each decode of the stand-in GPU leave
# its marks beside it (``decode_marks``), in whichever process it runs: when it ended,
# and when it failed as its folder was removed under it.
MARK_DECODES = "stand_in_marks"
_DECODE_MARKS = ("decode_ended", "failed_in_a_removed_folder")


def _marking_decodes(gen_volumes):
    """``gen_volumes``, which leaves the marks of ``MARK_DECODES``."""

    def marked(weights, config, zfile, outdir, **kwargs):
        folder = os.path.dirname(weights)

        if not os.path.exists(os.path.join(folder, MARK_DECODES)):
            return gen_volumes(weights, config, zfile, outdir, **kwargs)

        def mark(kind: str) -> None:
            name = f"{kind}_{time.time_ns()}_{os.getpid()}"
            open(os.path.join(folder, name), "w").close()

        try:
            return gen_volumes(weights, config, zfile, outdir, **kwargs)
        except OSError:
            if not os.path.isdir(outdir):
                mark("failed_in_a_removed_folder")

            raise
        finally:
            mark("decode_ended")

    return marked


def decode_marks(folder: str) -> dict:
    """The marks the stand-in GPU's decodes left in ``folder`` (``MARK_DECODES``), by
    kind: the time (ns, as ``time.time_ns``) of each.
    """
    marks: dict = {kind: [] for kind in _DECODE_MARKS}
    for name in os.listdir(folder):
        kind, _, rest = name.rpartition("_")[0].rpartition("_")

        if kind in marks:
            marks[kind].append(int(rest))

    return {kind: sorted(times) for kind, times in marks.items()}


def _held_or_failed(folder: str, gpu, cap_s: float = 60.0) -> None:
    """A decode of the run in ``folder`` raises while ``FAIL_DECODES`` is there, and
    waits while ``HOLD_DECODES`` is (at most ``cap_s``) when it names the GPU of the
    decode worker (or none), after saying so with a file of its own (``held_<pid>``)
    beside it. The decode of analyze's point (``gpu`` "probe") is held only when the
    file names it, and never fails.
    """
    if gpu != "probe" and os.path.exists(os.path.join(folder, FAIL_DECODES)):
        raise RuntimeError("the stand-in GPU failed this decode")

    hold = os.path.join(folder, HOLD_DECODES)
    try:
        with open(hold) as fh:
            named = fh.read().split()
    except OSError:
        return

    if not named and gpu != "probe" or str(gpu) in named:
        open(os.path.join(folder, f"held_{os.getpid()}_{time.time_ns()}"), "w").close()
        ends = time.monotonic() + cap_s
        while os.path.exists(hold) and time.monotonic() < ends:
            time.sleep(0.02)


# The variables of the thread counts of numerical libraries (joblib's list): the decode
# workers set each to their own count; the render processes take this process's, or,
# where it sets none, a share of the CPUs as joblib gives its workers.
THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMBA_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


def _in_a_decode_worker() -> None:
    """The stand-in GPU decodes in the dashboard's decode workers only, as a real one
    does: never in the server's own process, which holds no CUDA context.
    """
    from cryodrgn.dashboard.decode_workers import worker_gpu

    if worker_gpu() is None:
        raise RuntimeError("a decode ran in the dashboard's own process")


def decode_on_a_stand_in_gpu(
    run, z_values, out_dir, *, device=0, vol_start_index=1, size=16, control=None
) -> None:
    """Stand-in for ``particle_explorer._decode_z_values_worker``: it runs the
    dashboard's own decode of a share, with only ``cryodrgn eval_vol`` replaced. The
    dashboard sends it to its decode workers as it sends the real one, pickled by name
    (a worker imports it from here, and the stand-in with it), and it refuses to run
    anywhere else. Each volume carries the GPU of the worker that decoded it in its
    last voxel (``read_stand_in_volume``).
    """
    from cryodrgn import analysis

    _in_a_decode_worker()
    started = time.monotonic()
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(
            analysis, "gen_volumes", _marking_decodes(_fake_gen_volumes(size, control))
        )
        _dashboards_decode_worker(
            run, z_values, out_dir, device=device, vol_start_index=vol_start_index
        )
    _logged(control, "volumes", run, started)


def read_stand_in_volume(mrc_path: str, zdim: int) -> dict:
    """What a volume of the stand-in GPU holds: its row of the run (-1 for a point
    between particles), its latent vector, the GPU of the decode worker that decoded it
    (None for a volume no stand-in GPU marked), and the options of eval_vol it was
    decoded with (``options``: ``apix``, ``box``, ``origin`` in voxels, ``flip``,
    ``invert``, ``low_pass``).
    """
    from cryodrgn.mrcfile import parse_mrc

    data, header = parse_mrc(mrc_path)
    flat = np.asarray(data, dtype=np.float32).reshape(-1)
    mark, flags, low_pass = float(flat[-1]), int(flat[-2]), float(flat[-3])

    return {
        "row": int(flat[1]),
        "z": flat[2 : 2 + zdim].astype(np.float64),
        "gpu": int(mark) - 1 if mark >= 1 else None,
        "options": {
            "apix": header.apix,
            "box": int(header.fields["nx"]),
            "origin": round(header.origin[0] / header.apix),
            "flip": bool(flags & 1),
            "invert": bool(flags & 2),
            "low_pass": low_pass or None,
        },
    }


def _decode_analyzes_point(run, z, *, apix, downsample, work_dir=None, control=None):
    """Stand-in for ``particle_explorer._decode_raw_volume`` (a decode of one of
    analyze's points on a GPU, which the dashboard compares with analyze's volume of
    it): analyze's volume itself, the one of the run's analyze folder at the point
    ``z``, as eval_vol makes it with no option but the pixel size. Like the stand-in's
    other decodes it runs in a decode worker only, says what eval_vol says, and
    ``HOLD_DECODES`` holds it when the file names ``probe``.
    """
    from cryodrgn.mrcfile import parse_mrc

    _in_a_decode_worker()
    started = time.monotonic()
    _held_or_failed(run.workdir, "probe")
    _say_as_eval_vol(os.path.join(run.workdir, "config.yaml"), [z], None)
    analyze_dir = os.path.join(run.workdir, f"analyze.{run.epoch}")
    for folder in sorted(os.listdir(analyze_dir)):
        listed = os.path.join(analyze_dir, folder, "z_values.txt")

        if not os.path.isfile(listed):
            continue

        for i, point in enumerate(np.loadtxt(listed, ndmin=2)):
            if np.array_equal(point, z):
                names = sorted(
                    n for n in os.listdir(os.path.dirname(listed)) if n.endswith(".mrc")
                )
                data = parse_mrc(os.path.join(os.path.dirname(listed), names[i]))[0]
                _logged(control, "point", run, started)

                return np.asarray(data, dtype=np.float32)

    raise FileNotFoundError(f"no volume of analyze's at {z}")


@contextmanager
def stand_in_gpu(workdir: str, *, gpus: int = 1):
    """The dashboard decodes volumes without a GPU; yields a ``StandInGPU``.

    Only ``cryodrgn eval_vol`` and the questions "is there a GPU?" and "how many?" are
    replaced. What the dashboard does around them is the real code: whether the run can
    decode at all, the options analyze made the run's volumes with (worked out from
    analyze's volume of one point and the stand-in GPU's decode of it, which is that
    volume: ``_decode_analyzes_point``), the z file, the decode workers (real processes,
    one for each stand-in GPU), the decode progress, the volume cache. The dashboard's
    decode of a share (``_decode_z_values_worker``) is ``decode_on_a_stand_in_gpu``,
    which replaces ``eval_vol`` in the decode workers. With ``gpus`` more than one, the
    dashboard shares each decode of several volumes out between that many workers, one
    share a GPU, as on a machine with that many GPUs.
    """
    from cryodrgn.dashboard import particle_explorer, routes_analysis
    from cryodrgn.dashboard.data import load_experiment
    from cryodrgn.mrcfile import parse_mrc

    exp = load_experiment(workdir)
    pc1 = os.path.join(exp.analyze_dir, "pc1", "vol_001.mrc")
    size = int(np.asarray(parse_mrc(pc1)[0]).shape[0]) if os.path.isfile(pc1) else 16
    with tempfile.TemporaryDirectory(prefix="stand_in_gpu_") as control:
        gpu = StandInGPU(int(np.asarray(exp.z).shape[1]), control)
        each_share = partial(decode_on_a_stand_in_gpu, size=size, control=control)
        point = partial(_decode_analyzes_point, control=control)
        with pytest.MonkeyPatch.context() as mp:
            mp.setattr(particle_explorer, "torch_cuda_available", lambda: True)
            # Both names of the count: routes_analysis imports it by name.
            for module in (particle_explorer, routes_analysis):
                mp.setattr(module, "cuda_gpu_count_for_decode", lambda: gpus)
            mp.setattr(particle_explorer, "_decode_raw_volume", point)
            mp.setattr(particle_explorer, "_decode_z_values_worker", each_share)
            try:
                yield gpu
            finally:
                gpu.hold = None


def writes_no_volume(run, z_values, out_dir, *, device=0, vol_start_index=1) -> None:
    """Stand-in for ``particle_explorer._decode_z_values_worker`` of a decode that ends
    without an error and without a volume.
    """


def fails_while(marker: str, decode, *args, **kwargs):
    """``decode(*args, **kwargs)``, but while the file ``marker`` is there it fails as a
    GPU out of memory does, once: the failure takes the file away.
    """
    try:
        os.remove(marker)
    except FileNotFoundError:
        return decode(*args, **kwargs)

    raise RuntimeError("CUDA out of memory")


# ``cryodrgn dashboard`` on stand-in GPUs, in a process of its own, started as the
# ``cryodrgn`` command starts it: ``python <this script> <gpus> <run> <its other
# arguments>``. A script's own folder goes first on its ``sys.path``, not the folder it
# is started in, and the render processes run the script again as ``__mp_main__``:
# hence the guard.
STAND_IN_DASHBOARD = """
import sys

from cryodrgn.command_line import main_commands

if __name__ == "__main__":
    from tests.dashboard.stand_ins import stand_in_gpu

    gpus, run, *arguments = sys.argv[1:]
    with stand_in_gpu(run, gpus=int(gpus)):
        sys.argv[1:] = ["dashboard", run, *arguments]
        main_commands()
"""

_REPOSITORY = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)


class StandInDashboard:
    """``cryodrgn dashboard <run>`` on ``gpus`` stand-in GPUs, in a process of its own
    and a session of its own, as a user starts it in a terminal (``options``: more of
    its command line; ``cwd``: the folder it is started in, else the tests'): its
    replies, what it printed, and the processes it started. On the way out, whatever of
    it still runs is killed. The machine's own GPUs are hidden from it: on any machine
    its decode workers see none, and the stand-in GPUs decode on the CPU.

    It serves on a port the system chooses (``--port 0``), which it binds before it
    prints its link (``serving_socket``): its requests go to the port the link names.
    A port found free before the dashboard starts can be taken by another program
    before the dashboard binds it, and that program would answer them.
    """

    TOKEN = "stand-in-dashboard"
    # The folder of the script it runs, removed on the way out (a subclass that starts
    # another command has none).
    _script_folder = None
    # The line with its link, which names the port it serves on.
    _LINK = re.compile(r"^cryoDRGN dashboard: http://127\.0\.0\.1:(\d+)/")

    def __init__(
        self, run: str, *, gpus: int, tmp_dir: str, options=(), cwd=None
    ) -> None:
        env = dict(os.environ, TMPDIR=str(tmp_dir), CRYODRGN_DASHBOARD_TOKEN=self.TOKEN)
        env["CUDA_VISIBLE_DEVICES"] = ""
        path = (_REPOSITORY, env.get("PYTHONPATH"))
        env["PYTHONPATH"] = os.pathsep.join(p for p in path if p)
        self._script_folder = tempfile.mkdtemp(prefix="stand_in_dashboard_")
        script = os.path.join(self._script_folder, "cryodrgn")
        with open(script, "w") as fh:
            fh.write(STAND_IN_DASHBOARD)
        self._start([sys.executable, script, str(gpus), run], options, env, cwd)

    def _start(self, argv: list, options, env: dict, cwd=None) -> None:
        """Start ``argv``, the dashboard's command line up to its options, with
        ``options`` after its own, in ``env`` and the folder ``cwd``.
        """
        argv = [*argv, "--no-browser", "--port", "0", *options]
        self._served_on: int | None = None
        self._link_read = threading.Event()
        self.process = subprocess.Popen(
            argv,
            cwd=cwd,
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            start_new_session=True,
        )
        self._printed: list[str] = []
        self._reading = threading.Thread(target=self._read, daemon=True)
        self._reading.start()

    def _read(self) -> None:
        for line in self.process.stdout:
            self._printed.append(line)
            found = None if self._served_on else self._LINK.match(line)

            if found:
                self._served_on = int(found[1])
                self._link_read.set()

        self._link_read.set()  # it ended: no link to wait for

    def _port(self, timeout_s: float) -> int | None:
        """The port its link names, once it has printed it (``timeout_s`` at most):
        None if it has not, or ended without one.
        """
        self._link_read.wait(timeout_s)

        return self._served_on

    @property
    def port(self) -> int:
        """The port it serves on, as its link names it: waits for the link."""
        port = self._port(120)

        if port is None:
            raise RuntimeError(f"the dashboard printed no link:\n{self.printed()}")

        return port

    def __enter__(self) -> "StandInDashboard":
        return self

    def __exit__(self, *exc) -> None:
        left = family(self.process.pid)

        if self.process.poll() is None:
            self.process.kill()

        self.process.wait()
        for pid in still_running(left):
            try:
                os.kill(pid, signal.SIGKILL)
            except ProcessLookupError:  # it ended meanwhile
                pass
        self._reading.join(10)
        self.process.stdout.close()

        if self._script_folder is not None:
            shutil.rmtree(self._script_folder, ignore_errors=True)

    def printed(self) -> str:
        """What it printed, on either stream: all of it once it has ended."""
        if self.process.poll() is not None:
            self.all_ended(10)

        return "".join(self._printed)

    def all_ended(self, timeout_s: float) -> bool:
        """Wait until it and the processes it started have all ended (``timeout_s`` at
        most): its output then ends, as they all write to it.
        """
        self._reading.join(timeout_s)

        return not self._reading.is_alive()

    def ask(self, route: str, body: dict | None = None, timeout_s: float = 120.0):
        """The status and JSON of a request, a POST of ``body`` (a GET without one): the
        text of a reply that is not JSON (a page, or the page of an error the server
        did not catch).
        """
        data = None if body is None else json.dumps(body).encode()
        request = urllib.request.Request(
            f"http://127.0.0.1:{self.port}{route}",
            data=data,
            headers={
                "X-Cryodrgn-Token": self.TOKEN,
                "Content-Type": "application/json",
            },
        )
        try:
            with urllib.request.urlopen(request, timeout=timeout_s) as reply:
                return reply.status, _json_or_text(reply.read())
        except urllib.error.HTTPError as err:
            return err.code, _json_or_text(err.read())

    def answering(self, timeout_s: float = 120.0) -> "StandInDashboard":
        """Wait until it answers a request (``timeout_s`` at most): its link names the
        port it serves on once it has bound it, and it answers there once it serves.
        """
        ends = time.monotonic() + timeout_s
        if self._port(timeout_s) is None:
            raise RuntimeError(f"the dashboard printed no link:\n{self.printed()}")

        while True:
            try:
                self.ask("/api/trajectory_volumes_decode_progress?job_id=up", None, 5)

                return self
            except OSError:  # it does not serve yet
                if self.process.poll() is not None or time.monotonic() > ends:
                    raise RuntimeError(
                        f"the dashboard never answered:\n{self.printed()}"
                    )

            try:  # its end would mean that it never answers
                self.process.wait(timeout=0.1)
            except subprocess.TimeoutExpired:
                pass


def _json_or_text(body: bytes):
    try:
        return json.loads(body or b"null")
    except ValueError:
        return body.decode(errors="replace")


def family(pid: int) -> dict:
    """The processes that ``pid`` started, and those that they started, running now:
    for each its number and when it started, so that another process that later takes
    a number is not taken for one of them (``still_running``).
    """
    stats = {}
    for name in os.listdir("/proc"):
        stat = _stat(int(name)) if name.isdigit() else None

        if stat is not None:
            stats[int(name)] = stat
    found, parents = {}, [pid]
    while parents:
        parent = parents.pop()
        for child, (ppid, started, _) in stats.items():
            if ppid == parent and child not in found:
                found[child] = started
                parents.append(child)

    return found


def still_running(processes: dict, timeout_s: float = 0.0) -> list:
    """Those of ``processes`` (``family``) that still run, once they have all ended or
    ``timeout_s`` has gone by. It waits for their pidfds; on a system that gives none
    (Linux before 5.3, or a container that forbids them) it looks in /proc instead.
    """
    ends, running = time.monotonic() + timeout_s, {}
    try:
        for pid, started in processes.items():
            try:
                ended = _process_fd(pid)
            except ProcessLookupError:
                continue
            except OSError:  # no pidfd on this system
                return _still_running_in_proc(processes, ends)

            if _runs(pid, started):
                running[ended] = pid
            else:  # gone, or another
                os.close(ended)
        while running and time.monotonic() < ends:
            left = ends - time.monotonic()
            for ended in select.select(list(running), [], [], left)[0]:
                del running[ended]
                os.close(ended)
    finally:
        for ended in running:
            os.close(ended)

    return sorted(running.values())


def _still_running_in_proc(processes: dict, ends: float) -> list:
    """``still_running`` on a system without pidfds: a look in /proc every 20 ms."""
    while True:
        running = [pid for pid, started in processes.items() if _runs(pid, started)]

        if not running or time.monotonic() >= ends:
            return sorted(running)

        time.sleep(0.02)


def _runs(pid: int, started) -> bool:
    """Whether process ``pid``, which started at ``started`` (``family``), runs."""
    stat = _stat(pid)

    return stat is not None and stat[1] == started and stat[2] != "Z"


def _process_fd(pid: int) -> int:
    """A file descriptor that becomes readable when process ``pid`` ends (Linux's
    pidfd): from ``os.pidfd_open``, or from the system call itself where Python was
    built without it.
    """
    if hasattr(os, "pidfd_open"):
        return os.pidfd_open(pid)

    import ctypes

    fd = ctypes.CDLL(None, use_errno=True).syscall(434, pid, 0)  # pidfd_open

    if fd < 0:
        errno = ctypes.get_errno()
        raise OSError(errno, os.strerror(errno))  # ProcessLookupError when gone

    return fd


def _stat(pid: int) -> tuple | None:
    """The parent, start time and state of process ``pid`` (``/proc/<pid>/stat``)."""
    try:
        with open(f"/proc/{pid}/stat") as fh:
            fields = fh.read().rsplit(")", 1)[1].split()
    except (OSError, IndexError):
        return None

    return int(fields[1]), int(fields[19]), fields[0]


# The picture the fake ChimeraX saves: a square of cells in a black frame on the
# background colour. Each cell is one of eight colours (three bits), so the picture is
# still readable after the dashboard has cropped and rescaled it and made a GIF of it.
_RENDER_CELLS = 20

_FAKE_CHIMERAX_SOURCE = r'''#!@PYTHON@ -IS
"""A stand-in for the ChimeraX executable (written by tests/dashboard/stand_ins.py).

usage: chimerax [--offscreen] --exit --cmd "<command> ; ..." [--cmd "<command> ; ..."]

It runs the commands the dashboard sends and saves real PNG files that spell out what
it was asked to draw. Anything else is refused, as ChimeraX refuses a command. It ends
as ChimeraX 1.9 does: with --offscreen at the first failure, with status 70; in a window
once every --cmd ran, a failure ending only its own --cmd, with status 0 and its words
only in the log it saves. It is never started without --exit (ChimeraX would stay open
in a window after a failure).
"""
import fcntl
import hashlib
import json
import math
import os
import shlex
import signal
import struct
import sys
import time
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
ZDIM, CELLS, MAGIC = @ZDIM@, @CELLS@, @MAGIC@
COLOURS = {
    "black": "000000", "white": "ffffff", "red": "ff0000", "green": "008000",
    "blue": "0000ff", "yellow": "ffff00", "cyan": "00ffff", "magenta": "ff00ff",
    "gray": "808080", "grey": "808080", "orange": "ffa500", "purple": "800080",
    "tan": "d2b48c", "salmon": "fa8072", "gold": "ffd700", "pink": "ffc0cb",
    "cornflowerblue": "6495ed", "lightgray": "d3d3d3", "lightgrey": "d3d3d3",
}
IDENTITY = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
FIT_SLOPE = math.tan(math.radians(15.0))  # half of a 30 degree field of view
LONG = 3.0  # what a volume shows is this many times as long along z as across


class UserError(Exception):
    """A command that ChimeraX refuses."""

    kind = "UserError"


class LimitationError(UserError):
    kind = "LimitationError"


class Exit(Exception):
    pass


def matmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def apply(m, v):
    return [sum(m[i][k] * v[k] for k in range(3)) for i in range(3)]


def transposed(m):
    return [[m[j][i] for j in range(3)] for i in range(3)]


def rotation(axis, degrees):
    norm = math.sqrt(sum(c * c for c in axis))
    if norm < 1e-12:
        raise UserError('Invalid "axis" argument: Axis must be non-zero')
    x, y, z = (c / norm for c in axis)
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    t = 1.0 - c
    return [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]


def colour(spec):
    """RGBA, and whether the colour was given by name."""
    text = spec.strip()
    named = not text.startswith("#")
    digits = COLOURS.get(text.lower()) if named else text[1:]
    if digits is not None and len(digits) in (3, 4):
        digits = "".join(ch * 2 for ch in digits)
    try:
        if digits is None or len(digits) not in (6, 8):
            raise ValueError(spec)
        rgba = [int(digits[i : i + 2], 16) for i in range(0, len(digits), 2)]
    except ValueError:
        raise UserError('Invalid "color" argument: Invalid color name or specifier')
    return (rgba + [255])[:4], named


def number(text, what):
    try:
        value = float(text)
    except ValueError:
        raise UserError('Invalid "%s" argument: Expected a number' % what)
    if not abs(value) < 1e30:
        raise UserError('Invalid "%s" argument: Expected a finite number' % what)
    return value


class Volume:
    """One open map: what names it, and where its surface sits in the scene."""

    def __init__(self, path, name):
        try:
            with open(path, "rb") as fh:
                raw = fh.read()
        except OSError as err:
            raise UserError("No such file/path: %s (%s)" % (path, err.strerror))
        if len(raw) < 1024:
            raise UserError("MRC file is truncated.  Failed reading 1 values, type int32")
        nx, ny, nz, mode = struct.unpack_from("<4i", raw, 0)
        start = 1024 + struct.unpack_from("<i", raw, 92)[0]
        count = nx * ny * nz
        if min(nx, ny, nz) < 1 or mode != 2 or raw[208:212] != b"MAP ":
            raise UserError("%s is not a float32 MRC map" % path)
        if start < 1024 or len(raw) < start + 4 * count:
            raise UserError(
                "MRC file is truncated.  Failed reading %d values, type float32" % count
            )
        data = raw[start : start + 4 * count]
        digest = hashlib.sha1(data).digest()
        head = struct.unpack_from("<%df" % (2 + ZDIM), data, 0) if count >= 2 + ZDIM else ()
        self.decoded = bool(head) and abs(head[0] - MAGIC) < 1e-3
        self.row = min(int(round(head[1])) + 1, 65535) if self.decoded else 0
        self.z = list(head[2:]) if self.decoded else [0.0] * ZDIM
        self.hash = digest[:5]
        self.name = name
        self.grid = (nx, ny, nz)
        xlen, mx = struct.unpack_from("<f", raw, 40)[0], struct.unpack_from("<i", raw, 28)[0]
        self.pixel = xlen / mx if mx > 0 and 0 < xlen < 1e30 else 1.0
        size = nx * self.pixel
        # The surface of a map is not at the middle of its box, nor as wide: derive both
        # from the data, so that two maps never ask for the same fitted camera.
        self.centre = [size * (0.5 + 0.02 * (digest[5 + k] - 128) / 128.0) for k in range(3)]
        self.radius = size * (0.2 + 0.2 * digest[8] / 255.0)
        self.rgba, self.named = [178, 178, 178, 255], False
        # Until a ``volume`` command sets its level, the map is at the level ChimeraX
        # opens it at (``opening``).
        self.level, self.sd_level, self.opening = 0.0, False, True
        self.saves = 0
        values = struct.unpack_from("<%df" % count, data, 0)
        self.max = max(values)
        self.mean = sum(values) / count
        square = sum(v * v for v in values) / count
        self.sd = math.sqrt(max(square - self.mean**2, 0.0))
        # The opening level is the 99th percentile of the map's values, rounded up: a
        # map 1% or more of which holds its largest value (zeros, say) shows nothing.
        self.opening_shows = values.count(self.max) < 0.01 * count

    def shows_something(self):
        """Whether anything of the map reaches its contour level, as in ChimeraX 1.9: a
        level of x SDs is x times the SD, from zero, and a map of zeros at a level of
        zero shows the faces of its box.
        """
        if self.opening:
            return self.opening_shows

        level = self.level * self.sd if self.sd_level else self.level

        return self.max >= level

    def number_in_name(self):
        digits = "".join(ch for ch in self.name if ch.isdigit())
        return min(int(digits), 254) if digits else 255


class Session:
    def __init__(self, offscreen, opengl):
        self.offscreen, self.opengl = offscreen, opengl
        self.volume = None
        self.rotation, self.position = IDENTITY, [0.0, 0.0, 0.0]
        self.by_matrix, self.pad = False, 0.0
        # The centre of rotation, as ChimeraX keeps it: worked out by its method only
        # when it is asked for after a change (``stale``), and kept until the next.
        self.pivot_method, self.pivot, self.stale = "front center", [0.0] * 3, True
        self.views = {}  # named views: camera rotation and position
        self.dust, self.lighting, self.background = None, "", [0, 0, 0, 255]
        self.log, self.saved, self.errors = [], [], []
        self.outline = False  # the map's outline box is shown (never in a picture here)

    # -- what ChimeraX says -----------------------------------------------------------

    def say(self, text):
        self.log.append(text)
        if self.offscreen:  # a window keeps its log to itself
            sys.stdout.write("INFO:\n%s\n" % text)

    def something_shown(self):
        return self.volume is not None and (
            self.outline or self.volume.shows_something()
        )

    def extent(self):
        """Where what is shown sits: centre, half its width, and how many times as long
        along z. The map's surface (``Volume``), or, with its outline box shown, the
        whole box of its grid: the same for every map of one grid."""
        vol = self.volume
        if self.outline:
            sides = [n * vol.pixel for n in vol.grid]

            return [s / 2.0 for s in sides], 0.5 * math.sqrt(sum(s * s for s in sides)), 1.0

        return vol.centre, vol.radius, LONG

    def shown(self):
        """The volume, when anything of it is shown: else ChimeraX's words."""
        if not self.something_shown():
            raise UserError("No displayed objects specified.")

        return self.volume

    def fail(self, err):
        """ChimeraX's words for a failure, which a window keeps in its log."""
        self.errors.append(str(err))
        self.log.append('<font color="crimson"><b>%s<br>\n</b></font>' % err)

    # -- the view ---------------------------------------------------------------------

    def fit(self, pad):
        """Fit what is shown in the window."""
        self.shown()
        centre, radius, _ = self.extent()
        back = apply(self.rotation, [0.0, 0.0, radius * (1.0 + pad) / FIT_SLOPE])
        self.position = [c + b for c, b in zip(centre, back)]
        if self.pivot_method in ("front center", "center of view"):
            self.stale = True

    def view_direction(self):
        return [-v for v in apply(self.rotation, [0.0, 0.0, 1.0])]

    def depth(self, point):
        """How far ``point`` lies in front of the camera, along its line of sight."""
        ahead = self.view_direction()

        return sum((p - c) * a for p, c, a in zip(point, self.position, ahead))

    def front_centre(self):
        """ChimeraX's "front center": the centre of what is shown when the view is
        zoomed out (as wide there as its longest side), else the front of it at the
        middle of the window. What a volume shows is a box ``LONG`` times as long along
        z as across: the fit, along z, is zoomed in.
        """
        if not self.something_shown():
            return None

        (centre, radius, long), ahead = self.extent(), self.view_direction()
        half = [radius, radius, long * radius]
        if 2.0 * self.depth(centre) * FIT_SLOPE >= 2.0 * max(half):
            return list(centre)

        reach = min(h / abs(a) for h, a in zip(half, ahead) if abs(a) > 1e-9)
        at = self.depth(centre) - reach

        return [c + at * a for c, a in zip(self.position, ahead)]

    def centre_of_rotation(self):
        if self.stale:
            self.stale = False
            if self.pivot_method == "front center":
                self.pivot = self.front_centre() or self.pivot
            elif self.pivot_method == "center of view" and self.something_shown():
                self.pivot = list(self.extent()[0])  # between its clip planes

        return self.pivot

    def turn(self, axis, degrees):
        centre = self.centre_of_rotation()
        step = rotation(axis, -degrees)
        about = matmul(matmul(self.rotation, step), transposed(self.rotation))
        arm = apply(about, [p - c for p, c in zip(self.position, centre)])
        self.position = [c + a for c, a in zip(centre, arm)]
        self.rotation = matmul(self.rotation, step)

    def camera(self):
        return [v for i in range(3) for v in self.rotation[i] + [self.position[i]]]

    # -- commands ---------------------------------------------------------------------

    def run(self, text):
        self.log.append("> " + text)
        if self.offscreen:
            sys.stdout.write("INFO:\nExecuting: %s\n" % text)
        try:
            words = shlex.split(text)
        except ValueError:
            raise UserError("incomplete quoted text")
        handler = getattr(self, "cmd_" + words[0], None)
        if handler is None:
            raise UserError("Unknown command: %s" % text)
        handler(words[1:], text)

    def cmd_open(self, args, text):
        if not args or (len(args) > 1 and (len(args) != 3 or args[1] != "name")):
            raise UserError("Expected: open <map> [name <name>]")
        if self.volume is not None:
            raise UserError("this stand-in shows one map at a time: close #1 first")
        self.volume = vol = Volume(args[0], args[2] if len(args) == 3 else "")
        self.dust = None  # the specks of a map opened since are shown
        self.outline = False
        self.say(
            "Opened %s as #1, grid size %d,%d,%d, pixel %.3g, step 1, values float32"
            % ((vol.name or os.path.basename(args[0]),) + vol.grid + (vol.pixel,))
        )
        if vol.shows_something():  # the camera looks at a map it opens, if it can
            self.rotation = IDENTITY
            self.fit(0.05)

    def cmd_close(self, args, text):
        if args not in ([], ["#1"]):
            raise UserError("Unknown command: %s" % text)
        self.volume = None

    def cmd_set(self, args, text):
        if len(args) != 2 or args[0] != "bgColor":
            raise UserError("Unknown command: %s" % text)
        self.background = colour(args[1])[0]

    def cmd_volume(self, args, text):
        if self.volume is None:
            raise UserError("No volumes specified")

        if len(args) == 2 and args[0] == "color":
            self.volume.rgba, self.volume.named = colour(args[1])
        elif len(args) == 3 and args[0] == "#1" and args[1] in ("level", "sdLevel"):
            self.volume.level = number(args[2], args[1])
            self.volume.sd_level = args[1] == "sdLevel"
            self.volume.opening = False
            self.stale = True  # another surface
        elif (
            len(args) == 3
            and args[:2] == ["#1", "showOutlineBox"]
            and args[2] in ("true", "false")
        ):
            self.outline = args[2] == "true"
            self.stale = True  # another extent of what is shown
        elif args == ["center", "#1"]:
            # Its centre is used only with ``symmetry``; it is the centre of what is
            # shown, and there is none when nothing is.
            if not self.something_shown():
                raise UserError(
                    'Invalid "center" argument: Center argument has no object bounds'
                )
        else:
            raise UserError("Unknown command: %s" % text)

    def cmd_surface(self, args, text):
        if args[:3] != ["dust", "all", "size"] or len(args) != 4:
            raise UserError("Unknown command: %s" % text)
        self.dust = number(args[3], "size")

    def cmd_lighting(self, args, text):
        if len(args) != 1 or args[0] not in ("soft", "simple", "full", "default", "flat"):
            raise UserError("Unknown command: %s" % text)
        self.lighting = args[0]

    def cmd_view(self, args, text):
        if not args:
            # A fit of what is shown, if anything is, in the direction it is seen from.
            self.view(False, 0.05)
        elif args == ["matrix"]:
            numbers = ",".join("%.5g" % v for v in self.camera())
            models = "#1,1,0,0,0,0,1,0,0,0,0,1,0" if self.volume else ""
            self.say("view matrix camera %s\nview matrix models %s\n" % (numbers, models))
        elif args[:2] == ["matrix", "camera"] and len(args) == 3:
            values = [number(v, "camera") for v in args[2].split(",")]
            if len(values) != 12:
                raise UserError('Invalid "camera" argument: Expected 12 floats')
            self.rotation = [values[4 * i : 4 * i + 3] for i in range(3)]
            self.position = [values[4 * i + 3] for i in range(3)]
            self.by_matrix, self.pad = True, 0.0
        elif args in (["#1", "orient"], ["orient"]):
            self.by_matrix, self.pad = False, 0.0
            self.view(args[0] == "#1", 0.05, orient=True)
        elif args[:-1] in (["#1", "pad"], ["pad"]) and len(args) in (2, 3):
            pad = number(args[-1], "pad")
            self.view(args[0] == "#1", pad)
            self.pad = pad
        elif args[:2] == ["cofr", "false"] and len(args) in (2, 4):
            if len(args) == 4 and args[2] != "pad":
                raise UserError("Unknown command: %s" % text)

            # A fit that leaves the centre of rotation as it is.
            if self.something_shown():
                self.fit(number(args[3], "pad") if len(args) == 4 else 0.05)
        elif len(args) == 2 and args[0] == "name":
            reserved = ("clip", "cofr", "delete", "frames", "initial", "list")
            reserved += ("matrix", "orient", "zalign", "pad", "position")
            if any(word.startswith(args[1]) for word in reserved):
                raise UserError('view name "%s" conflicts with a view option' % args[1])

            self.views[args[1]] = (self.rotation, list(self.position), self.by_matrix)
        elif len(args) == 1 and args[0] in self.views:
            rotation, position, self.by_matrix = self.views[args[0]]
            self.rotation, self.position = rotation, list(position)
        else:
            raise UserError("Unknown command: %s" % text)

    def view(self, model, pad, *, orient=False):
        """``view`` with ``#1`` (``model``): what is shown must fit, and the centre of
        rotation is its centre. Without, a fit of what is shown, if anything is (else
        the camera stays as it was, ``orient`` or not), and the front center.
        """
        if model or self.something_shown():
            if orient:
                self.rotation = IDENTITY

            self.fit(pad)

        self.pivot_method = "center of view" if model else "front center"
        self.stale = True

    def cmd_zoom(self, args, text):
        if len(args) != 1:
            raise UserError("Expected: zoom <factor>")

        factor = number(args[0], "factor")
        if factor <= 0:
            raise UserError("zoom factor must be positive")

        # ChimeraX moves the camera toward or away from the centre of rotation, which it
        # works out for that.
        pivot, ahead = self.centre_of_rotation(), self.view_direction()
        step = (1.0 - 1.0 / factor) * self.depth(pivot)
        self.position = [c + step * a for c, a in zip(self.position, ahead)]

    def cmd_cofr(self, args, text):
        methods = {
            "frontCenter": "front center",
            "centerOfView": "center of view",
            "fixed": "fixed",
        }
        if not args:
            point = self.centre_of_rotation()
            self.say(
                "Center of rotation: %.5g %.5g %.5g  %s"
                % (tuple(point) + (self.pivot_method,))
            )
        elif len(args) == 1 and args[0] in methods:
            self.pivot_method, self.stale = methods[args[0]], True
        elif len(args) == 1 and len(args[0].split(",")) == 3:
            self.pivot = [number(v, "pivot") for v in args[0].split(",")]
            self.pivot_method, self.stale = "fixed", False
        else:
            raise UserError("Unknown command: %s" % text)

    def cmd_turn(self, args, text):
        if len(args) != 2:
            raise UserError("Expected: turn <axis> <angle>")
        named = {"x": [1.0, 0.0, 0.0], "y": [0.0, 1.0, 0.0], "z": [0.0, 0.0, 1.0]}
        axis = named.get(args[0]) or [number(v, "axis") for v in args[0].split(",")]
        if len(axis) != 3:
            raise UserError('Invalid "axis" argument: Expected 3 floats')
        self.turn(axis, number(args[1], "angle"))

    def cmd_log(self, args, text):
        if len(args) != 2 or args[0] != "save":
            raise UserError("Unknown command: %s" % text)
        if self.offscreen:  # as ChimeraX 1.9 answers without its window
            sys.stdout.write("WARNING:\nno log tool to save\n")
            return

        body = "".join(
            line if line.startswith("<font") else "<div>%s</div>\n" % line
            for line in self.log
        )
        with open(args[1], "w") as fh:
            fh.write("<html><body>\n<h1>ChimeraX Log</h1>\n%s</body></html>\n" % body)

    def cmd_save(self, args, text):
        options = dict(zip(args[1::2], args[2::2]))
        if not args or len(args) % 2 != 1 or set(options) - {"width", "height"}:
            raise UserError("Expected: save <file.png> [width <w>] [height <h>]")
        if not args[0].lower().endswith(".png"):
            raise UserError("this stand-in saves PNG images only: %s" % args[0])
        if self.offscreen and not self.opengl:
            raise LimitationError(
                "Unable to save images because OpenGL rendering is not available"
            )
        width, height = (int(number(options.get(k, 512), k)) for k in ("width", "height"))
        if not (0 < width < 65536 and 0 < height < 65536):
            raise UserError("image size out of range")
        blob = picture(width, height, self.background, self.cells(width, height))
        try:
            with open(args[0] + ".part", "wb") as fh:
                fh.write(blob)
            os.replace(args[0] + ".part", args[0])
        except OSError as err:
            raise UserError("Cannot save %s: %s" % (args[0], err.strerror))
        self.saved.append(args[0])
        if self.volume is not None:
            self.volume.saves += 1

    def cmd_exit(self, args, text):
        raise Exit()

    # -- the picture ------------------------------------------------------------------

    def cells(self, width, height):
        """The colours of the picture's cells, row by row: what is drawn, as data."""
        vol = self.volume
        if vol is None or not vol.shows_something():
            return None  # an empty scene

        if self.depth(vol.centre) <= 0.0:
            return None  # behind the camera

        flags = (
            (1 if self.offscreen else 0)
            | (2 if self.pad else 0)
            | (4 if self.dust is not None else 0)
            | (8 if self.by_matrix else 0)
            | (16 if vol.sd_level else 0)
            | (32 if vol.decoded else 0)
            | (64 if self.lighting == "soft" else 0)
            | (128 if vol.named else 0)
        )
        body = struct.pack(
            "<4B2H5s%df4B3f12f2H" % ZDIM,
            1, ZDIM, flags, vol.number_in_name(), min(vol.saves, 65535), vol.row,
            vol.hash, *(vol.z + vol.rgba + [vol.level, self.pad, self.dust or 0.0]),
            *self.camera(), width, height,
        )
        body += struct.pack("<I", zlib.crc32(body) & 0xFFFFFFFF)
        bits = "".join("{:08b}".format(byte) for byte in body).ljust(3 * CELLS * CELLS, "0")
        black, edge = b"\x00\x00\x00", [b"\x00\x00\x00"] * (CELLS + 2)
        rows = [edge]
        for r in range(CELLS):
            row = [black]
            for c in range(CELLS):
                at = 3 * (r * CELLS + c)
                row.append(bytes(255 * int(bit) for bit in bits[at : at + 3]))
            rows.append(row + [black])
        return rows + [edge]


def picture(width, height, background, cells):
    """A PNG of the cells, in the middle of an otherwise empty picture."""
    ground = bytes(background[:3])
    lines = [b"\x00" + ground * width] * height
    if cells is not None:
        side = max(1, int(0.8 * min(width, height)) // len(cells))
        left = (width - side * len(cells)) // 2
        top = (height - side * len(cells)) // 2
        for r, row in enumerate(cells):
            line = b"".join(cell * side for cell in row)
            line = ground * max(left, 0) + line[3 * max(-left, 0) :]
            line = (line + ground * width)[: 3 * width]
            for y in range(top + r * side, top + (r + 1) * side):
                if 0 <= y < height:
                    lines[y] = b"\x00" + line

    def chunk(tag, data):
        check = zlib.crc32(tag + data) & 0xFFFFFFFF
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", check)

    header = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    return (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", header)
        + chunk(b"IDAT", zlib.compress(b"".join(lines), 1))
        + chunk(b"IEND", b"")
    )


FLAGS = ("--offscreen", "--exit", "--nogui", "--nostatus", "--silent")


def arguments(argv):
    """The flags and the --cmd texts, in order; None when ChimeraX would refuse them."""
    flags, cmds, i = set(), [], 0
    while i < len(argv):
        if argv[i] in FLAGS:
            flags.add(argv[i])
            i += 1
        elif argv[i] == "--cmd" and i + 1 < len(argv):
            cmds.append(argv[i + 1])
            i += 2
        else:
            return None

    return flags, cmds


def record(fields):
    name = os.path.join(HERE, "launches", "%020d_%d" % (time.time_ns(), os.getpid()))
    with open(name + ".part", "w") as fh:
        json.dump(fields, fh)

    os.replace(name + ".part", name + ".json")


def claim(kind):
    """A token that a test left for the next start (``hang`` or ``hold``), when this
    start takes one: else None. The start that makes the token's ``.taken`` file has
    it, and it alone removes the token: a file is made once, and whoever else tries is
    refused. That a removal raised no error did not name one start: macOS jobs of the
    CI ended with two hung starts and none held for a single ``hang`` token, as if
    both had been told that their removal of it worked.
    """
    folder = os.path.join(HERE, kind)
    for token in sorted(os.listdir(folder)) if os.path.isdir(folder) else []:
        try:
            open(os.path.join(HERE, "%s_%s.taken" % (kind, token)), "x").close()
            os.remove(os.path.join(folder, token))
        except OSError:
            continue  # another start took it, or the test took it back

        return token

    return None


def hang(fields):
    """A start told to hang (``FakeChimeraX.hanging``): it says so at once, starts a
    helper that holds its output open, as ChimeraX's own helpers do, and waits to be
    stopped.
    """
    import subprocess

    claimed = claim("hang")
    if claimed is None:
        return

    cap = float(claimed.split("_")[-1])
    sleep = "import time; time.sleep(%r)" % cap
    helper = subprocess.Popen([sys.executable, "-c", sleep])
    record(dict(fields, hung=True, pid=os.getpid(), helpers=[helper.pid]))
    time.sleep(cap)
    sys.exit(75)


def hold(fields):
    """A start told to wait (``FakeChimeraX.holding``): it says so at once, waits until
    the test lets it go (60 s at most), then runs as any other.
    """
    if claim("hold") is None:
        return

    said = dict(pid=os.getpid(), ppid=os.getppid(), commands=fields["commands"])
    name = os.path.join(HERE, "held", "%020d_%d.json" % (time.time_ns(), os.getpid()))
    with open(name + ".part", "w") as fh:
        json.dump(said, fh)

    os.replace(name + ".part", name)

    def give_up(_signum, _frame):
        raise TimeoutError

    signal.signal(signal.SIGALRM, give_up)
    signal.alarm(60)
    try:
        with open(os.path.join(HERE, "hold.lock")) as lock:
            fcntl.flock(lock, fcntl.LOCK_SH)  # the test holds it as long as it waits
    except TimeoutError:
        pass
    finally:
        signal.alarm(0)


def served(display):
    """Whether a stand-in Xvfb serves ``display`` (``write_stand_in_xvfb``): it holds
    a lock of its socket while it lives. Any display is, when there is none about.
    """
    root = os.environ.get("CRYODRGN_TEST_XVFB_ROOT")
    if not root:
        return True

    held = os.path.join(root, "sockets", "X%s.held" % display.lstrip(":"))
    try:
        fd = os.open(held, os.O_RDONLY)
    except OSError:
        return False

    try:
        fcntl.flock(fd, fcntl.LOCK_SH | fcntl.LOCK_NB)
    except OSError:
        return True  # its server holds it
    finally:
        os.close(fd)

    return False


def main(argv):
    started = time.time()
    parsed = arguments(argv)
    offscreen = bool(parsed) and "--offscreen" in parsed[0]
    display = os.environ.get("DISPLAY", "")
    fields = {
        "argv": argv,
        "offscreen": offscreen,
        "exit": bool(parsed) and "--exit" in parsed[0],
        "display": display,
        "cmds": [],
        "commands": [],
        "saved": [],
        "errors": [],
        "error": "",
        "status": 0,
        "hung": False,
        "pid": os.getpid(),
        "ppid": os.getppid(),
        "helpers": [],
        "started": started,
    }

    if parsed is None or not parsed[1] or not fields["exit"]:
        why = "started without --exit" if parsed and parsed[1] else "usage"
        sys.stderr.write('usage: chimerax [--offscreen] --exit --cmd "<commands>"\n')
        record(dict(fields, error=why, status=2, seconds=time.time() - started))

        return 2

    if not offscreen and not (display and served(display)):  # as Qt: no window
        why = "could not connect to display"
        sys.stderr.write("qt.qpa.xcb: %s\n" % why)
        record(dict(fields, error=why, status=1, seconds=time.time() - started))

        return 1

    cmds = [[c.strip() for c in text.split(";") if c.strip()] for text in parsed[1]]
    fields["cmds"] = cmds
    fields["commands"] = [c for group in cmds for c in group]
    hang(fields)
    hold(fields)
    try:
        with open(os.path.join(HERE, "options.json")) as fh:
            options = json.load(fh)
    except (OSError, ValueError):
        options = {}

    session = Session(offscreen, bool(options.get("opengl", True)))
    if not offscreen:
        sys.stdout.write("UCSF ChimeraX version: 1.9 (a stand-in for tests)\n")
    elif not session.opengl:
        sys.stdout.write("NOTE: Offscreen rendering is not available.\n")

    status = 0
    for group in cmds:
        try:
            for text in group:
                session.run(text)
        except Exit:
            pass  # with --exit, the --cmd arguments after it still run
        except UserError as err:
            session.fail(err)

            if offscreen:  # ChimeraX 1.9 without a window ends at once, with 70
                sys.stderr.write(
                    "Traceback (most recent call last):\n"
                    '  File "chimerax/core/commands/cli.py", in run\n'
                    "chimerax.core.errors.%s: %s\n" % (err.kind, err)
                )
                sys.stdout.write("ERROR:\n%s\n" % err)
                status = 70
                break

            # In a window the failure ends its own --cmd only, and ChimeraX's words go
            # to its log alone: the next --cmd runs.
    fields.update(
        saved=session.saved,
        errors=session.errors,
        error=session.errors[0] if session.errors else "",
        status=status,
        seconds=time.time() - started,
    )
    record(fields)

    return status


sys.exit(main(sys.argv[1:]))
'''


def write_fake_chimerax(folder: str, zdim: int, *, opengl: bool = True) -> str:
    """Write the fake ChimeraX executable into ``folder`` and return its path.

    The program takes what the dashboard sends (``[--offscreen] --exit --cmd "a ; b"``,
    and in a window ``--cmd "log save <file>"``), keeps a camera as ChimeraX does
    (``view orient``, ``turn``, ``zoom``, ``view pad``, ``view matrix camera``, named
    views, ``cofr``; ``view matrix`` prints it) and saves each image as a PNG of the
    size asked for, which ``read_render`` reads back. It sets contour levels as
    ChimeraX 1.9 does (the level it opens a map at, x SDs from zero), and of a volume
    that shows nothing at its level, or that lies behind the camera, it draws an empty
    scene in the background colour (white, as the dashboard sets it): ``view #1 orient``
    and ``view #1 pad`` then fail, "No displayed objects specified.", and without a
    model they leave the camera where it was. It turns the view about ChimeraX's "front
    center" unless told otherwise (``cofr``), and takes what a volume shows to be a box
    three times as long along z as across, about whose front ChimeraX turns a fitted
    view. A command it does not know, a bad argument or a volume file that is not a
    float32 MRC map fails as in ChimeraX 1.9. With ``--offscreen`` the first failure
    ends it: an error on stderr, exit status 70, and no image for that ``save`` or any
    later one. In a window a failure ends only its own ``--cmd``, the program ends with
    0 when all have run, and its words are only in the log that ``log save`` writes.
    Started without ``--exit`` it refuses to run, as a ChimeraX in a window would stay
    open; in a window without a display it does not start, nor on a display that no
    stand-in Xvfb serves while there is one about (``stand_in_xvfb``). With
    ``opengl=False`` it cannot draw with ``--offscreen``, like a ChimeraX without
    OSMesa: ``save`` then fails with its ``LimitationError``, while it still draws when
    started without ``--offscreen`` on a display. It keeps the size of the specks it is
    told to hide (``surface dust``) for the volume open. Every start leaves a record
    (``FakeChimeraX.launches``); ``FakeChimeraX.hanging`` makes starts that hang,
    ``FakeChimeraX.holding`` starts that wait for the test.
    """
    path = os.path.join(folder, "chimerax")
    source = _FAKE_CHIMERAX_SOURCE
    for name, value in (
        ("PYTHON", sys.executable),
        ("ZDIM", str(min(int(zdim), 16))),
        ("CELLS", str(_RENDER_CELLS)),
        ("MAGIC", repr(_MAGIC)),
    ):
        source = source.replace(f"@{name}@", value)
    os.makedirs(os.path.join(folder, "launches"), exist_ok=True)
    with open(os.path.join(folder, "options.json"), "w") as fh:
        json.dump({"opengl": bool(opengl)}, fh)
    with open(path, "w") as fh:
        fh.write(source)
    os.chmod(path, 0o755)

    return path


class FakeChimeraX:
    """The fake ChimeraX of ``fake_chimerax``: where it is, and what it was started for."""

    def __init__(self, path: str) -> None:
        self.path = path
        self._folder = os.path.dirname(path)
        self._hold = None

    @classmethod
    def in_use(cls) -> "FakeChimeraX | None":
        """The fake that ``CHIMERAX_PATH`` names now, as ``fake_chimerax`` sets it: None
        when it names none, or a program that is not one.
        """
        path = os.environ.get("CHIMERAX_PATH")
        if path and os.path.isdir(os.path.join(os.path.dirname(path), "launches")):
            return cls(path)

        return None

    def launches(self) -> list:
        """One record per start of the program, oldest first: ``argv``, ``offscreen``,
        ``exit`` (started with ``--exit``), ``display``, ``ppid`` (the process that
        started it: the server, or a render process), ``cmds`` (the commands of each
        ``--cmd``), ``commands`` (all of them), ``saved`` (the images it wrote),
        ``errors`` (ChimeraX's words for each failure), ``error`` (the first), exit
        ``status``, ``started`` (when, as ``time.time()``: with ``seconds`` it tells
        whether two starts ran at once) and ``seconds``; a start of ``hanging`` says
        ``hung``, its ``pid`` and its ``helpers``. A test that reads them has them in
        its report if it fails (``keep_its_starts``).
        """
        folder = os.path.join(self._folder, "launches")
        records = []
        for name in sorted(os.listdir(folder)):
            if name.endswith(".json"):
                with open(os.path.join(folder, name)) as fh:
                    records.append(json.load(fh))

        self.keep_its_starts(records)

        return records

    def keep_its_starts(self, read=None) -> None:
        """Hand the starts over for the report of the running test, should it fail: as
        they are by then, or as last ``read`` where the fake has gone with its block.
        """
        folder = os.path.join(self._folder, "launches")
        keep_for_the_report(
            f"chimerax-starts-{os.path.basename(self._folder)}.json",
            lambda: self.launches() if os.path.isdir(folder) else read,
        )

    def forget(self) -> None:
        """Drop the records, to count the launches of what comes next; a test that
        fails has those in its report."""
        folder = os.path.join(self._folder, "launches")
        for name in os.listdir(folder):
            os.remove(os.path.join(folder, name))

        self.keep_its_starts()

    def set(self, *, opengl: bool) -> None:
        """Whether the program can draw with ``--offscreen`` (see ``write_fake_chimerax``)."""
        with open(os.path.join(self._folder, "options.json"), "w") as fh:
            json.dump({"opengl": bool(opengl)}, fh)

    @contextmanager
    def hanging(self, starts: int = 1, *, cap_s: float = 60.0):
        """The next ``starts`` starts of the program, in any process, do not end by
        themselves, as a ChimeraX left open: each says so in its record at once
        (``hung``, ``pid``, its ``helpers``), starts a helper that holds its output
        open, and waits until it is stopped, or until ``cap_s`` has passed (then it ends
        with 75). What is still running at the end of the block is stopped.
        """
        folder = os.path.join(self._folder, "hang")
        os.makedirs(folder, exist_ok=True)
        for i in range(starts):
            token = f"{time.time_ns()}_{i}_{float(cap_s)}"
            open(os.path.join(folder, token), "w").close()

        try:
            yield self
        finally:
            for name in os.listdir(folder):
                try:
                    os.remove(os.path.join(folder, name))
                except FileNotFoundError:
                    pass  # a start took it in the meantime

            self.stop_what_is_left()

    @contextmanager
    def holding(self, starts: int = 1):
        """The next ``starts`` starts of the program, in any process, wait until the
        test lets them go (``release``, or the end of the block; a minute at most), then
        run as any other. Each says so at once (``held``: those of this block). The test
        holds a lock of a file that they wait to share.
        """
        lock = open(os.path.join(self._folder, "hold.lock"), "w")
        fcntl.flock(lock, fcntl.LOCK_EX)
        self._hold = lock
        folder = os.path.join(self._folder, "hold")
        os.makedirs(folder, exist_ok=True)
        shutil.rmtree(os.path.join(self._folder, "held"), ignore_errors=True)
        os.makedirs(os.path.join(self._folder, "held"))
        for i in range(starts):
            open(os.path.join(folder, f"{time.time_ns()}_{i}"), "w").close()

        try:
            yield self
        finally:
            for name in os.listdir(folder):
                try:
                    os.remove(os.path.join(folder, name))
                except FileNotFoundError:
                    pass  # a start took it in the meantime

            self.release()

    def held(self) -> list:
        """The starts of ``holding`` that waited (or still wait), oldest first: their
        ``pid``, ``ppid`` and ``commands``.
        """
        folder = os.path.join(self._folder, "held")
        records = []
        for name in sorted(os.listdir(folder)) if os.path.isdir(folder) else ():
            if name.endswith(".json"):
                with open(os.path.join(folder, name)) as fh:
                    records.append(json.load(fh))

        return records

    def release(self) -> None:
        """Let the held starts go on."""
        lock, self._hold = self._hold, None

        if lock is not None:
            lock.close()

    def left_running(self) -> list:
        """The processes of hung starts that still run (a zombie has ended), as ``ps``
        tells on Linux and macOS.
        """
        alive = []
        for start in self.launches():
            for pid in [start["pid"], *start["helpers"]] if start.get("hung") else []:
                state = subprocess.run(
                    ["ps", "-o", "stat=", "-p", str(pid)],
                    capture_output=True,
                    text=True,
                ).stdout.strip()
                if state and not state.startswith("Z"):
                    alive.append(pid)

        return alive

    def stop_what_is_left(self) -> None:
        for pid in self.left_running():
            try:
                os.kill(pid, signal.SIGKILL)
            except OSError:
                pass  # it ended in the meantime


@contextmanager
def fake_chimerax(zdim: int, *, opengl: bool = True):
    """Make a fake the dashboard's ChimeraX, started with ``--offscreen``; yields a
    ``FakeChimeraX``.

    Nothing can reach the real program meanwhile: ``CHIMERAX_PATH`` names the fake, and
    the dashboard's render processes are ended on the way in and out, so that none of
    them keeps another environment than the process itself.
    """
    from cryodrgn.dashboard import chimerax_animation

    with tempfile.TemporaryDirectory(prefix="fake_chimerax_") as folder:
        fake = FakeChimeraX(write_fake_chimerax(folder, zdim, opengl=opengl))
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv("CHIMERAX_PATH", fake.path)
            mp.setenv("CRYODRGN_CHIMERAX_XVFB", "0")
            # Set by the dashboard when --offscreen fails; restored with the rest.
            mp.setenv(chimerax_animation._OFFSCREEN_UNAVAILABLE_ENV, "")
            chimerax_animation.stop_render_workers()
            try:
                yield fake
            finally:
                fake.release()
                fake.stop_what_is_left()
                chimerax_animation._OFFSCREEN_UNAVAILABLE.discard(fake.path)
                chimerax_animation.stop_render_workers()


@contextmanager
def chimerax_stand_in_dashboard(workdir: str, *, opengl: bool = True):
    """A live dashboard that decodes with ``stand_in_gpu`` and draws with ``fake_chimerax``.

    Yields ``{"url", "zdim", "workdir", "gpu", "chimerax"}``. Decode and render overlap
    as they do in use (the volume pipeline is left on).
    """
    with stand_in_gpu(workdir) as gpu, fake_chimerax(gpu.zdim, opengl=opengl) as fake:
        with dashboard_live_server(workdir) as url:
            yield {
                "url": url,
                "zdim": gpu.zdim,
                "workdir": workdir,
                "gpu": gpu,
                "chimerax": fake,
            }


# ---------------------------------------------------------------------------
# A stand-in for Xvfb, the virtual display ChimeraX draws on without --offscreen
# ---------------------------------------------------------------------------

_STAND_IN_XVFB_SOURCE = r'''#!@PYTHON@ -IS
"""A stand-in for Xvfb (written by tests/dashboard/stand_ins.py).

usage: Xvfb [:<display>] [-displayfd <fd>] [-screen 0 <WxHxD>] [-nolisten tcp]

It acts as X.Org's Xvfb 1.20 does where the dashboard's start of it depends on it, in
a folder of the test's own (CRYODRGN_TEST_XVFB_ROOT) that stands for the machine's
/tmp: no real display is touched. The socket of a display is a lock of the kernel's,
held while it lives and freed as it dies, as the bind of a socket is. With -displayfd
it makes no lock file, takes the display it is told (with none, the first whose socket
is free), and writes the number and a newline to the file descriptor once it is ready.
Told a display without it, it takes that display's lock file as X.Org does (written
aside, then linked into place): when a live server holds it, it ends with 1, "Server
is already active" (after TAKEN_WAIT_S; X.Org ends at once, and sleeps 2 s only while
another start's lock written aside is there); when a dead one does, it takes it over.
Either way, when another server holds the socket of the display it is told, it ends
with 1, "Cannot establish any listening sockets". SIGTERM and SIGINT end it, its socket
file and lock removed; SIGKILL leaves them. It logs each start, readiness, refusal and
end, and lives ten minutes at most.
"""
import ctypes
import fcntl
import json
import os
import select
import signal
import sys
import time

ROOT = os.environ["CRYODRGN_TEST_XVFB_ROOT"]
LOCKS, SOCKETS = os.path.join(ROOT, "locks"), os.path.join(ROOT, "sockets")
TAKEN_WAIT_S = float(os.environ.get("CRYODRGN_TEST_XVFB_TAKEN_WAIT_S") or "1")
NO_DISPLAYFD = os.environ.get("CRYODRGN_TEST_XVFB_NO_DISPLAYFD") == "1"
LIFE_S = 600.0


def log(**fields):
    fields.update(pid=os.getpid(), ppid=os.getppid(), t=time.time())
    with open(os.path.join(ROOT, "log.jsonl"), "a") as fh:
        fh.write(json.dumps(fields) + "\n")


def parent_death_signal():
    """The signal the kernel is to send this process as the thread that started it
    ends (Linux), else None.
    """
    try:
        sig = ctypes.c_int(0)
        ctypes.CDLL(None, use_errno=True).prctl(2, ctypes.byref(sig), 0, 0, 0)
    except (OSError, AttributeError):
        return None

    return sig.value


def pause(seconds):
    select.select([], [], [], seconds)  # a signal ends it, by its handler


def refuse(option):
    sys.stderr.write("Unrecognized option: %s\nuse: X [:<display>] [option]\n" % option)
    sys.exit(1)


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        pass

    return True


def hold_socket(n):
    """The socket of display n when it is free: a lock this process holds while it
    lives. Else None.
    """
    fd = os.open(os.path.join(SOCKETS, "X%d.held" % n), os.O_CREAT | os.O_RDWR, 0o600)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        os.close(fd)

        return None

    open(os.path.join(SOCKETS, "X%d" % n), "w").close()

    return fd


def take_lock(n):
    lock = os.path.join(LOCKS, ".X%d-lock" % n)
    aside = os.path.join(LOCKS, ".tX%d-lock.%d" % (n, os.getpid()))
    with open(aside, "w") as fh:
        fh.write("%10d\n" % os.getpid())

    try:
        while True:
            try:
                os.link(aside, lock)

                return lock
            except FileExistsError:
                pass

            try:
                with open(lock) as fh:
                    holder = int(fh.read().strip())
            except (OSError, ValueError):
                holder = None

            if holder is not None and alive(holder):
                log(event="refused", display=n, why="lock", holder=holder)
                pause(TAKEN_WAIT_S)
                sys.stderr.write("Server is already active for display %d\n" % n)
                sys.exit(1)

            try:
                os.remove(lock)  # its server is dead: taken over
            except FileNotFoundError:
                pass
    finally:
        os.remove(aside)


def main(argv):
    display = displayfd = None
    i = 0
    while i < len(argv):
        if argv[i].startswith(":") and argv[i][1:].isdigit():
            display = int(argv[i][1:])
        elif argv[i] == "-displayfd" and i + 1 < len(argv) and not NO_DISPLAYFD:
            displayfd = int(argv[i + 1])
            i += 1
        elif argv[i] == "-screen" and i + 2 < len(argv):
            i += 2
        elif argv[i] == "-nolisten" and i + 1 < len(argv):
            i += 1
        else:
            refuse(argv[i])

        i += 1

    log(event="start", argv=argv, pdeathsig=parent_death_signal())
    taken = {"display": None, "lock": None}

    def end(signum, _frame):
        if taken["display"] is not None:
            socket = os.path.join(SOCKETS, "X%d" % taken["display"])
            for path in (socket, taken["lock"]):
                try:
                    os.remove(path or "")
                except FileNotFoundError:
                    pass

        log(event="end", display=taken["display"], signal=signum)
        os._exit(0)

    for sig in (signal.SIGTERM, signal.SIGINT):
        signal.signal(sig, end)

    if displayfd is not None and display is None:
        display = next(n for n in range(1000) if hold_socket(n) is not None)
    else:
        display = 0 if display is None else display
        if displayfd is None:
            taken["lock"] = take_lock(display)

        if hold_socket(display) is None:
            if taken["lock"]:
                os.remove(taken["lock"])

            log(event="refused", display=display, why="socket")
            sys.stderr.write("Cannot establish any listening sockets\n")
            sys.exit(1)

    taken["display"] = display
    log(event="ready", display=display, displayfd=displayfd is not None)
    if displayfd is not None:
        os.write(displayfd, b"%d\n" % display)
        os.close(displayfd)

    pause(LIFE_S)
    end(None, None)


main(sys.argv[1:])
'''


def write_stand_in_xvfb(folder: str) -> str:
    """Write the stand-in Xvfb into ``folder`` (``bin/Xvfb``, beside the folders that
    stand for the machine's /tmp); return the folder of the program.

    It takes the options the dashboard gives Xvfb (a display, ``:N``, ``-displayfd``,
    ``-screen``, ``-nolisten``), and what the variables ``CRYODRGN_TEST_XVFB_*`` tell
    it: its folder (``ROOT``); that it is older than X.Org 1.13 and refuses
    ``-displayfd`` as an option it does not know (``NO_DISPLAYFD``); how long it waits
    before it ends when a live server holds the lock file of the display it is told
    (``TAKEN_WAIT_S``, 1 s: longer than a start that waits a fixed time to see whether
    it ends would wait).
    """
    for sub in ("bin", "locks", "sockets"):
        os.makedirs(os.path.join(folder, sub), exist_ok=True)

    path = os.path.join(folder, "bin", "Xvfb")
    with open(path, "w") as fh:
        fh.write(_STAND_IN_XVFB_SOURCE.replace("@PYTHON@", sys.executable))

    os.chmod(path, 0o755)

    return os.path.dirname(path)


class StandInXvfb:
    """The stand-in Xvfb of ``stand_in_xvfb``: what its servers said and left."""

    def __init__(self, root: str) -> None:
        self.root = root
        self._started: list = []

    def log(self) -> list:
        """Each ``start``, ``ready``, ``refused`` and ``end`` of a server, in order."""
        path = os.path.join(self.root, "log.jsonl")

        if not os.path.isfile(path):
            return []

        with open(path) as fh:
            return [json.loads(line) for line in fh]

    def ready(self) -> dict:
        """Each server that served a display, by its pid: its ``display`` (a number),
        ``ppid`` (the process that started it), and ``displayfd`` (it was started with
        ``-displayfd``).
        """
        return {e["pid"]: e for e in self.log() if e["event"] == "ready"}

    def refused(self) -> list:
        """The displays of the servers that ended unready, their display taken."""
        return [e["display"] for e in self.log() if e["event"] == "refused"]

    def ended(self) -> dict:
        """The signal each server ended with, by its pid: ``None`` for one that lived
        out its ten minutes. A server that was killed (SIGKILL) is not in it.
        """
        return {e["pid"]: e["signal"] for e in self.log() if e["event"] == "end"}

    def serving(self, display: int) -> bool:
        """Whether a live server holds the socket of ``display``."""
        held = os.path.join(self.root, "sockets", f"X{display}.held")
        try:
            fd = os.open(held, os.O_RDONLY)
        except FileNotFoundError:
            return False

        try:
            fcntl.flock(fd, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except OSError:
            return True
        finally:
            os.close(fd)

        return False

    def left(self) -> dict:
        """What servers left behind them: ``locks`` (lock files) and ``sockets`` (the
        displays whose socket file is there while no live server serves them).
        """
        sockets = os.listdir(os.path.join(self.root, "sockets"))
        displays = [int(name[1:]) for name in sockets if name[1:].isdigit()]

        return {
            "locks": sorted(os.listdir(os.path.join(self.root, "locks"))),
            "sockets": sorted(d for d in displays if not self.serving(d)),
        }

    @staticmethod
    def ends_within(pid: int, seconds: float) -> bool:
        """Whether the process ``pid``, of another parent, ends within ``seconds``: it
        is looked for every 20 ms (a zombie has ended).
        """
        deadline = time.monotonic() + seconds
        while time.monotonic() < deadline:
            try:
                with open(f"/proc/{pid}/stat") as stat:
                    if stat.read().rsplit(")", 1)[1].split()[0] == "Z":
                        return True
            except (FileNotFoundError, ProcessLookupError):
                # ProcessLookupError: it was reaped while its file was opened or read.
                return True

            select.select([], [], [], 0.02)

        return False

    def start(self, display: int) -> str:
        """Start a server as people start Xvfb, on a display of their choosing
        (``Xvfb :<display>``): "ready", or "refused" when another server holds that
        display, as soon as it says which; "neither" when it ended without saying, or
        has not said within ten seconds. ``stop_all`` ends it.
        """
        program = os.path.join(self.root, "bin", "Xvfb")
        server = subprocess.Popen([program, f":{display}"], stderr=subprocess.DEVNULL)
        self._started.append(server)
        deadline = time.monotonic() + 10
        while True:
            ended = server.poll() is not None
            said = [e["event"] for e in self.log() if e["pid"] == server.pid]

            if said and said[-1] in ("ready", "refused"):
                return said[-1]

            if ended or time.monotonic() > deadline:
                return "neither"

            select.select([], [], [], 0.02)

    def stop_all(self) -> None:
        """Kill every server that was started and still runs (a test's leftovers)."""
        for e in self.log():
            if e["event"] == "start":
                try:
                    os.kill(e["pid"], signal.SIGKILL)
                except ProcessLookupError:
                    pass

        for server in self._started:
            server.wait()


@contextmanager
def stand_in_xvfb(folder: str, *, displayfd: bool = True):
    """The stand-in Xvfb first on ``PATH``, the machine's /tmp it stands for in
    ``folder`` (``write_stand_in_xvfb``); yields a ``StandInXvfb``.

    With ``displayfd`` False it is older than X.Org 1.13. The fake ChimeraX draws in a
    window only on a display that one of its servers serves. The dashboard's render
    processes, which take on ``PATH`` as they start, are ended on the way in and out,
    and so is the virtual display of this process.
    """
    from cryodrgn.dashboard import chimerax_animation

    root = os.path.join(folder, "xvfb")
    xvfb = StandInXvfb(root)
    programs = write_stand_in_xvfb(root)
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("PATH", programs + os.pathsep + os.environ.get("PATH", ""))
        mp.setenv("CRYODRGN_TEST_XVFB_ROOT", root)

        if not displayfd:
            mp.setenv("CRYODRGN_TEST_XVFB_NO_DISPLAYFD", "1")

        chimerax_animation.stop_render_workers()
        chimerax_animation._shutdown_shared_xvfb()
        try:
            yield xvfb
        finally:
            chimerax_animation.stop_render_workers()
            chimerax_animation._shutdown_shared_xvfb()
            xvfb.stop_all()


def _render_from_pixels(rgb: np.ndarray) -> dict:
    """What one picture by the fake ChimeraX says, however it was cropped or rescaled."""
    ys, xs = np.nonzero((rgb < 96).all(axis=2))

    if not len(ys):
        raise ValueError("no picture by the fake ChimeraX in this image")

    y0, y1, x0, x1 = int(ys.min()), int(ys.max()) + 1, int(xs.min()), int(xs.max()) + 1
    n = _RENDER_CELLS + 2  # the black frame is one cell wide
    middle = np.arange(1, n - 1) + 0.5
    rows = (y0 + middle * (y1 - y0) / n).astype(int)
    cols = (x0 + middle * (x1 - x0) / n).astype(int)
    blob = np.packbits(rgb[np.ix_(rows, cols)] > 127).tobytes()
    zdim = blob[1]
    layout = struct.Struct(f"<4B2H5s{zdim}f4B3f12f2H")

    if blob[0] != 1 or layout.size + 4 > len(blob):
        raise ValueError("not a picture by the fake ChimeraX (on a white background)")

    if blob[layout.size : layout.size + 4] != struct.pack(
        "<I", zlib.crc32(blob[: layout.size]) & 0xFFFFFFFF
    ):
        raise ValueError("a damaged picture by the fake ChimeraX")

    f = layout.unpack_from(blob)
    flags, rgba = f[2], f[7 + zdim : 11 + zdim]
    level, pad, dust = (float(f"{v:.6g}") for v in f[11 + zdim : 14 + zdim])
    height, width = rgb.shape[:2]

    return {
        "pixels": [width, height],
        "box": [
            round(x0 / width, 3),
            round(y0 / height, 3),
            round(x1 / width, 3),
            round(y1 / height, 3),
        ],
        "volume": (
            {"row": f[5] - 1, "z": list(f[7 : 7 + zdim])}
            if flags & 32
            else {"catalog": f[6].hex()}
        ),
        "color": "#" + bytes(rgba[: 3 if rgba[3] == 255 else 4]).hex(),
        "color_by_name": bool(flags & 128),
        "level": {"sd" if flags & 16 else "level": level},
        "camera": list(f[14 + zdim : 26 + zdim]),
        "view": "matrix" if flags & 8 else "orient",
        "fit": pad if flags & 2 else None,
        "frame": f[4],
        "name": f[3],
        "offscreen": bool(flags & 1),
        "dust": dust if flags & 4 else None,
        "soft_light": bool(flags & 64),
        "size": [f[26 + zdim], f[27 + zdim]],
    }


def read_render_frames(src, *, empty: bool = False) -> list:
    """Every frame of an image by the fake ChimeraX (a PNG has one), each as a dict.

    ``src`` is what a page shows (a ``data:`` URL), base64 text, or the file's bytes.
    Per frame: ``pixels`` (width and height of the image as it is now), ``box`` (where
    the drawing sits in it: left, top, right, bottom as fractions; ChimeraX draws it in
    the middle 80%), ``volume`` (as ``read_identity`` returns it: ``{"row", "z"}`` for a
    stand-in decode, ``{"catalog": hash}`` otherwise, equal to ``catalog_identity``),
    ``color`` (``#rrggbb``) and ``color_by_name``, ``level`` (``{"sd": 2.0}`` or
    ``{"level": x}``), ``camera`` (the twelve numbers of ChimeraX's camera matrix: three
    rows of rotation and position), ``view`` (``"matrix"`` when it was set with ``view
    matrix camera``, ``"orient"`` when with ``view orient`` and turns), ``fit`` (the
    padding of a ``view pad`` since, else ``None``), ``frame`` (images saved before it
    for the same open volume), ``name`` (the number in the name the volume was opened
    under), ``offscreen``, ``dust`` (the size of the specks hidden, in A: ``surface
    dust``; ``None`` when none are), ``soft_light`` and ``size`` (as asked for). A frame
    that shows nothing (an empty scene) is ``None`` with ``empty``, else an error.

    The image is kept for the report of the running test (``images_read``), before it
    is read: one that cannot be read is the one to look at afterwards, and the error
    says which it is, and which of its frames. With it go the starts of the fake
    ChimeraX in use, which drew it (``FakeChimeraX.keep_its_starts``).
    """
    from PIL import Image, ImageSequence

    if isinstance(src, str):
        src = base64.b64decode(src.split(",", 1)[1] if src.startswith("data:") else src)

    read = images_read()
    name = next((kept_as for kept_as, image in read.items() if image == src), None)
    if name is None:
        name = f"render-{len(read) + 1:03d}.{'gif' if src[:3] == b'GIF' else 'png'}"
        keep_for_the_report(name, src)
        fake = FakeChimeraX.in_use()
        if fake is not None:
            fake.keep_its_starts()

    with Image.open(io.BytesIO(src)) as img:
        frames = [
            np.asarray(frame.convert("RGB")) for frame in ImageSequence.Iterator(img)
        ]

    renders = []
    for n, rgb in enumerate(frames):
        try:
            render = None if empty and _shows_nothing(rgb) else _render_from_pixels(rgb)
        except ValueError as exc:
            where = f"frame {n}, counted from 0, of the {len(frames)} of {name}"
            raise ValueError(f"{exc} ({where} in the test's report)") from None

        renders.append(render)

    return renders


def images_read() -> dict:
    """The images the running test has read so far (``read_render_frames``), oldest
    first, by the names they have in its report should it fail: ``render-001.gif``.
    One read again keeps its name.
    """
    return {
        name: data
        for name, data in kept_for_the_report().items()
        if name.startswith("render-")
    }


def _shows_nothing(rgb: np.ndarray) -> bool:
    """A frame with no picture by the fake ChimeraX in it (whose black frame alone is a
    tenth of it at least): next to no dark pixels, those of a corner label at most.
    """
    return float((rgb < 96).all(axis=2).mean()) < 0.01


def read_render(src, *, empty: bool = False) -> dict | None:
    """The first (or only) frame of an image by the fake ChimeraX."""
    return read_render_frames(src, empty=empty)[0]
