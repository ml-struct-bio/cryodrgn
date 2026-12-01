"""Unified ChimeraX volume rendering for dashboard animations.

Shared by the particle explorer montage, 3D landscape vol-PCA animations,
and trajectory creator volume strips.

- One ChimeraX session per volume for rotation GIFs (not one process per frame).
- Multi-volume sessions pack several landscape volumes per ChimeraX process.
- Parallel landscape retrim via a thread pool after each session.
- Hybrid parallel across volumes when ``n_vols * gif_frames`` is large enough.
- Parallel worker cap of :data:`PARALLEL_VOLUME_JOB_CAP` (8) on shared nodes.
- Global ChimeraX concurrency limit via semaphore.
"""

from __future__ import annotations

import atexit
import concurrent.futures.thread  # noqa: F401  (see _stop_live_chimerax)
import functools
import html
import io
import logging
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import tempfile
import threading
import time
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

logger = logging.getLogger(__name__)

DEFAULT_GIF_FRAMES = 40
DEFAULT_CHIMERAX_PARALLEL = 16
GIF_DURATION_S = 3.0
# Particle explorer montage cell GIFs: fixed loop length, constant deg/frame.
EXPLORER_GIF_DURATION_S = 4.0


def explorer_rotation_gif_frames(chimerax_cpus: int) -> int:
    """Default explorer rotation frame count: ``2 * chimerax_cpus`` (clamped 4–120)."""
    cpus = max(1, min(int(chimerax_cpus), 32))
    return max(4, min(cpus * 2, 120))


# Parallelize across volumes when total frame work is large enough.
LANDSCAPE_ROTATE_BATCH_MIN_TASKS = 48
# Cap parallel volume workers — ChimeraX oversubscribes above ~8 on shared nodes.
PARALLEL_VOLUME_JOB_CAP = 8
LANDSCAPE_ROTATE_MAX_VOL_PARALLEL = PARALLEL_VOLUME_JOB_CAP
# Global ChimeraX process slots on shared nodes.
CHIMERAX_MAX_CONCURRENT_SLOTS = max(
    1, int(os.environ.get("CRYODRGN_CHIMERAX_MAX_CONCURRENT", "4") or "4")
)
_CHIMERAX_SLOT_SEM = threading.Semaphore(CHIMERAX_MAX_CONCURRENT_SLOTS)

ChimeraxViewTurn = tuple[str, float]


def rotation_turn_y_increments(gif_frames: int) -> list[float]:
    """Per-frame ``turn y`` degrees for one full 360° loop at constant angular speed.

    ChimeraX ``turn`` is relative to the current orientation, so each frame after the
    first uses the same increment (``360 / n`` degrees).
    """
    n = max(4, int(gif_frames))
    step = 360.0 / n
    return [0.0 if i == 0 else step for i in range(n)]


class ChimeraxUnavailableError(EnvironmentError):
    """ChimeraX, or the display it needs to save images, is not available.

    Routes answer it with ``need_chimerax`` (HTTP 503); any other ``OSError`` during a
    render is a failure and is logged.
    """


def chimerax_path() -> str:
    """ChimeraX executable from ``CHIMERAX_PATH`` (process environment) or raise.

    When the dashboard was started without ``CHIMERAX_PATH``, the UI can save a path
    in the Flask session; the server mirrors that into ``os.environ`` on each request
    so ChimeraX subprocesses (including joblib workers) see the same executable.
    """
    p = os.environ.get("CHIMERAX_PATH", "").strip()
    if not p:
        raise ChimeraxUnavailableError(
            "CHIMERAX_PATH is not set. Set it to your ChimeraX executable "
            "(same as for cryodrgn-experiments pipelines), use the dashboard header "
            '"ChimeraX…" control if shown, or restart after exporting CHIMERAX_PATH.'
        )
    return p


def _env_truthy_flag(name: str) -> bool | None:
    """Parse an optional boolean env override (``1``/``0``, ``true``/``false``, …)."""
    raw = os.environ.get(name, "").strip().lower()
    if not raw:
        return None
    if raw in ("1", "true", "yes", "on"):
        return True
    if raw in ("0", "false", "no", "off"):
        return False
    return None


def use_chimerax_xvfb() -> bool:
    """Whether to run ChimeraX under a virtual X11 display instead of ``--offscreen``.

    ChimeraX ``--offscreen`` requires OSMesa/EGL. On many HPC login nodes those are
    missing, so ChimeraX starts but ``save`` fails with ``OpenGL rendering is not
    available``. A local ``Xvfb`` display *without* ``--offscreen`` uses software GL.

    Override with ``CRYODRGN_CHIMERAX_XVFB=1`` / ``0``. Default: use Xvfb when
    ``DISPLAY`` is unset or empty.
    """
    forced = _env_truthy_flag("CRYODRGN_CHIMERAX_XVFB")
    if forced is not None:
        return forced
    return not bool(os.environ.get("DISPLAY", "").strip())


def _chimerax_opengl_unavailable(out: str, err: str) -> bool:
    """True when ChimeraX failed because OpenGL / offscreen rendering is missing."""
    blob = f"{err}\n{out}".lower()
    return (
        "opengl rendering is not available" in blob
        or "unable to save images because opengl" in blob
        or "limitationerror: unable to save images" in blob
    )


# ChimeraX executables whose ``--offscreen`` mode failed for lack of OpenGL. The
# failure costs a full ChimeraX launch, so it is paid once per executable rather
# than once per image. The environment variable hands the result to the worker
# processes that render in parallel (``_carrying_chimerax_environ``).
_OFFSCREEN_UNAVAILABLE: set[str] = set()
_OFFSCREEN_UNAVAILABLE_ENV = "CRYODRGN_CHIMERAX_OFFSCREEN_UNAVAILABLE"

# How long a ChimeraX start may take, when set (``chimerax_time_limit``).
CHIMERAX_TIMEOUT_ENV = "CRYODRGN_CHIMERAX_TIMEOUT_S"

# What a render reads from the environment that the server changes while it runs: the
# ChimeraX named in the page header (``context.py``) and a failed ``--offscreen``
# start remembered; and the time limit, which tests set.
_CHIMERAX_ENVIRON = ("CHIMERAX_PATH", _OFFSCREEN_UNAVAILABLE_ENV, CHIMERAX_TIMEOUT_ENV)


def _offscreen_known_unavailable(cx: str) -> bool:
    return (
        cx in _OFFSCREEN_UNAVAILABLE
        or os.environ.get(_OFFSCREEN_UNAVAILABLE_ENV, "") == cx
    )


def _remember_offscreen_unavailable(cx: str) -> None:
    _OFFSCREEN_UNAVAILABLE.add(cx)
    os.environ[_OFFSCREEN_UNAVAILABLE_ENV] = cx


def _run_in_environ(environ: dict[str, str | None], func, *args, **kwargs):
    """Run ``func`` once ``environ`` is this process's environment (``None``: unset)."""
    for name, value in environ.items():
        if value is None:
            os.environ.pop(name, None)
        else:
            os.environ[name] = value

    return func(*args, **kwargs)


def _carrying_chimerax_environ(func):
    """``func`` as a task for joblib's worker processes that first takes on the
    server's ChimeraX environment of this moment. A worker keeps the environment it
    started with, and the workers are reused: one started before the user named
    ChimeraX in the header, or before ``--offscreen`` failed, would not know.
    """
    environ = {name: os.environ.get(name) for name in _CHIMERAX_ENVIRON}

    return functools.partial(_run_in_environ, environ, func)


_SHARED_XVFB_LOCK = threading.Lock()
_SHARED_XVFB_PROC: subprocess.Popen | None = None
_SHARED_XVFB_DISPLAY: str | None = None


def _shutdown_shared_xvfb() -> None:
    """Terminate the process-local Xvfb started by :func:`_ensure_shared_xvfb_display`."""
    global _SHARED_XVFB_PROC, _SHARED_XVFB_DISPLAY
    with _SHARED_XVFB_LOCK:
        proc = _SHARED_XVFB_PROC
        _SHARED_XVFB_PROC = None
        _SHARED_XVFB_DISPLAY = None
    if proc is None:
        return
    try:
        proc.terminate()
        proc.wait(timeout=5)
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass


def _ensure_shared_xvfb_display() -> str:
    """Start (or reuse) a process-local ``Xvfb`` and return its ``DISPLAY`` value.

    Prefer a managed ``Xvfb`` over ``xvfb-run`` so parallel joblib workers do not race
    on ``xvfb-run`` cleanup (which can yield exit code 1 after a successful render).
    """
    global _SHARED_XVFB_PROC, _SHARED_XVFB_DISPLAY
    with _SHARED_XVFB_LOCK:
        if (
            _SHARED_XVFB_PROC is not None
            and _SHARED_XVFB_PROC.poll() is None
            and _SHARED_XVFB_DISPLAY
        ):
            return _SHARED_XVFB_DISPLAY
        xvfb_bin = shutil.which("Xvfb")
        if not xvfb_bin:
            raise ChimeraxUnavailableError(
                "ChimeraX image saves need OpenGL, but --offscreen/OSMesa is unavailable "
                "on this host and Xvfb was not found on PATH. Install Xvfb "
                "(e.g. xorg-x11-server-Xvfb), set a working DISPLAY, or set "
                "CRYODRGN_CHIMERAX_XVFB=0 if your ChimeraX build supports true offscreen."
            )
        last_err = ""
        for display_num in range(90, 200):
            lock_path = f"/tmp/.X{display_num}-lock"
            if os.path.exists(lock_path):
                continue
            display = f":{display_num}"
            try:
                proc = subprocess.Popen(
                    [
                        xvfb_bin,
                        display,
                        "-screen",
                        "0",
                        "1024x768x24",
                        "-nolisten",
                        "tcp",
                    ],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.PIPE,
                    text=True,
                )
            except OSError as err:
                last_err = str(err)
                continue
            # Brief settle; abort if Xvfb dies immediately (display taken, etc.).
            time.sleep(0.2)
            if proc.poll() is not None:
                err_txt = ""
                try:
                    err_txt = (proc.stderr.read() if proc.stderr else "") or ""
                except Exception:
                    pass
                last_err = err_txt.strip() or f"Xvfb exited with {proc.returncode}"
                continue
            _SHARED_XVFB_PROC = proc
            _SHARED_XVFB_DISPLAY = display
            atexit.register(_shutdown_shared_xvfb)
            return display
        raise ChimeraxUnavailableError(
            "Could not start Xvfb for ChimeraX rendering"
            + (f": {last_err}" if last_err else ".")
        )


class ChimeraxTimeoutError(RuntimeError):
    """ChimeraX did not finish within its time limit, and was stopped."""


def chimerax_time_limit(cmds: Sequence[str]) -> float:
    """How long one ChimeraX start with ``cmds`` may take before it is stopped:
    ``CRYODRGN_CHIMERAX_TIMEOUT_S`` when set (1 s at the least, a week at the most,
    which "inf" asks for), else 120 s and 30 s per image it saves, and 600 s at the
    least.

    A start takes 4 to 12 s. On della-rse, alone, one still of a 256^3 map took 65 s at
    a level inside its solvent, and its 40 frames of a rotation 82 s (``map_cx`` of
    ``nov30_b1_b6``). Eight renders share the CPUs, and larger maps take longer: the
    limit is there for a start that never ends, not to cut a slow one short.
    """
    told = os.environ.get(CHIMERAX_TIMEOUT_ENV, "").strip()
    try:
        told_s = float(told) if told else math.nan
    except ValueError:
        told_s = math.nan

    if not math.isnan(told_s):  # "inf" asks for the longest
        return min(max(1.0, told_s), _LONGEST_CHIMERAX_START_S)

    images = sum(1 for cmd in cmds if cmd.lstrip().startswith("save "))

    return max(600.0, 120.0 + 30.0 * images)


# The longest time limit a start can be given: a week (waits are counted in ms).
_LONGEST_CHIMERAX_START_S = 7 * 24 * 3600.0


# The sessions of the ChimeraX starts that run in this process. In a session of its own
# ChimeraX does not get the terminal's Ctrl-C: those still running are ended when the
# process exits, before Python waits for the threads of its thread pools (renders run in
# them, each waiting for its ChimeraX). A start interrupted otherwise is ended where it
# waits (``_chimerax_subprocess``).
_LIVE_CHIMERAX: set[int] = set()
_LIVE_CHIMERAX_LOCK = threading.Lock()


def _stop_live_chimerax() -> None:
    with _LIVE_CHIMERAX_LOCK:
        sessions = list(_LIVE_CHIMERAX)
        _LIVE_CHIMERAX.clear()

    for pid in sessions:
        try:
            os.killpg(pid, signal.SIGKILL)
        except OSError:
            pass  # it ended in the meantime


atexit.register(_stop_live_chimerax)
# Hooks registered there run in reverse order, before the threads are joined; the thread
# pools' own hook (which joins them) was registered on import, so this one runs first.
if hasattr(threading, "_register_atexit"):
    threading._register_atexit(_stop_live_chimerax)


def _end_chimerax_session(proc: subprocess.Popen) -> None:
    """Kill a ChimeraX start's whole session and reap it, its output drained for at most
    10 s: a process that left the session may still hold it.
    """
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass  # it ended in the meantime

    try:
        proc.communicate(timeout=10)
    except subprocess.TimeoutExpired:
        proc.stdout.close()
        proc.stderr.close()
        proc.wait()


def _chimerax_subprocess(
    cx: str, cmds: Sequence[str], *, xvfb: bool, log_path: str | None = None
) -> subprocess.CompletedProcess[str]:
    """Start ChimeraX once (``--offscreen``, or a window on the virtual display) and
    wait for it to end.

    It gets ``--exit`` and the commands as one ``--cmd``, so that it always ends: in a
    window, without ``--exit``, it stays open after a command fails. In a window it also
    saves its log to ``log_path`` (a ``--cmd`` of its own, which runs when the commands
    failed too): its words about a failure are nowhere else. It starts in a session of
    its own with nothing on its standard input, and when it outlives its time limit
    (``chimerax_time_limit``) the whole session is ended: the helper processes ChimeraX
    starts, and ChimeraX itself when ``CHIMERAX_PATH`` is a script that starts it. So
    is it when the wait is interrupted otherwise, and when the process exits
    (``_stop_live_chimerax``).
    """
    args = [cx]
    env = None
    if xvfb:
        # A GL context in a window on the virtual display: no --offscreen.
        env = {**os.environ, "DISPLAY": _ensure_shared_xvfb_display()}
    else:
        args.append("--offscreen")

    args += ["--exit", "--cmd", " ; ".join(cmds)]
    if xvfb and log_path:
        args += ["--cmd", f"log save {shlex.quote(log_path)}"]

    limit = chimerax_time_limit(cmds)
    proc = subprocess.Popen(
        args,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        start_new_session=True,
    )
    with _LIVE_CHIMERAX_LOCK:
        _LIVE_CHIMERAX.add(proc.pid)

    try:
        out, err = proc.communicate(timeout=limit)
    except subprocess.TimeoutExpired:
        _end_chimerax_session(proc)

        raise ChimeraxTimeoutError(
            f"ChimeraX did not finish within {limit:g} s and was stopped."
        ) from None
    except BaseException:
        # Interrupted otherwise (Ctrl-C reaches a joblib worker, not ChimeraX).
        _end_chimerax_session(proc)
        raise
    finally:
        with _LIVE_CHIMERAX_LOCK:
            _LIVE_CHIMERAX.discard(proc.pid)

    return subprocess.CompletedProcess(args, proc.returncode, out, err)


# ChimeraX's words for what went wrong: in a window in its log only, without a window
# on stderr.
_CHIMERAX_LOG_ERROR_RE = re.compile(r'<font color="crimson"><b>(.*?)</b></font>', re.S)
_CHIMERAX_STDERR_ERROR_RE = re.compile(r"^chimerax\.core\.errors\.\w+: (.*)$", re.M)


def _chimerax_errors(err: str, log_path: str | None) -> list[str]:
    said = [line.strip() for line in _CHIMERAX_STDERR_ERROR_RE.findall(err or "")]
    if log_path and os.path.isfile(log_path):
        with open(log_path, encoding="utf-8", errors="replace") as fh:
            log = fh.read()

        for raw in _CHIMERAX_LOG_ERROR_RE.findall(log):
            said.append(" ".join(html.unescape(re.sub(r"<[^>]+>", " ", raw)).split()))

    return said


def run_chimerax_cmds(
    cmds: list[str], *, images: Sequence[str] = ()
) -> tuple[str, str]:
    """Run ChimeraX with semicolon-separated commands (offscreen or Xvfb).

    See ``pipelines/tile.py``. Limited by :data:`CHIMERAX_MAX_CONCURRENT_SLOTS`.
    When ``--offscreen`` fails for missing OpenGL, retries once under Xvfb
    unless ``CRYODRGN_CHIMERAX_XVFB=0``, and later calls for the same executable
    go to Xvfb directly.

    ``images`` are the files the commands save. In a window ChimeraX ends with 0
    whatever failed, so a missing image is the failure, told in ChimeraX's words.
    """
    cx = chimerax_path()
    if _env_truthy_flag("CRYODRGN_CHIMERAX_XVFB") is False:
        attempts = [False]
    elif use_chimerax_xvfb():
        attempts = [True]
    elif _offscreen_known_unavailable(cx):
        attempts = [True]
    else:
        # Prefer --offscreen when DISPLAY is set; fall back to Xvfb on OpenGL failure.
        attempts = [False, True]

    last_out, last_err, last_code = "", "", 0
    said: list[str] = []
    with _CHIMERAX_SLOT_SEM, tempfile.TemporaryDirectory(
        prefix="cryodrgn_chimerax_log_"
    ) as log_dir:
        for attempt_idx, xvfb in enumerate(attempts):
            log_path = os.path.join(log_dir, f"start_{attempt_idx}.html")
            proc = _chimerax_subprocess(cx, cmds, xvfb=xvfb, log_path=log_path)
            last_out, last_err = proc.stdout or "", proc.stderr or ""
            last_code = int(proc.returncode)
            said = _chimerax_errors(last_err, log_path)
            # Some ChimeraX builds return 0 after a LimitationError on ``save``.
            opengl_missing = _chimerax_opengl_unavailable(last_out, last_err)
            ok = last_code == 0 and not opengl_missing
            if ok:
                break
            if not xvfb and attempt_idx + 1 < len(attempts) and opengl_missing:
                _remember_offscreen_unavailable(cx)
                continue
            if opengl_missing and last_code == 0:
                last_code = 70
            break

    if last_code == 0:
        missing = [os.path.basename(p) for p in images if not os.path.isfile(p)]
        if missing:
            raise RuntimeError(
                f"ChimeraX drew no image ({', '.join(missing[:3])}"
                f"{' and more' if len(missing) > 3 else ''}).\n"
                + ("\n".join(said) or "ChimeraX said nothing about it.")
            )

    if last_code != 0:
        hint = ""
        if _chimerax_opengl_unavailable(last_out, last_err):
            hint = (
                "\nChimeraX could not create an OpenGL context for image saves. "
                "On headless hosts install Xvfb and retry (or export "
                "CRYODRGN_CHIMERAX_XVFB=1). If --offscreen/OSMesa works on this "
                "machine, export CRYODRGN_CHIMERAX_XVFB=0."
            )
        raise RuntimeError(
            f"ChimeraX exited with {last_code}.{hint}\n{last_err}\n{last_out}"
        )
    return last_out, last_err


_CHIMERAX_MATRIX_NUM_RE = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")


def chimerax_view_matrix_camera_arg(text: str | None) -> str | None:
    """Parse UI/API matrix text into comma-separated floats.

    For ``view matrix camera``.
    """
    if text is None:
        return None
    raw = str(text).strip()
    if not raw:
        return None
    if raw.lower().startswith("camera"):
        raw = raw[6:].strip()
    nums = _CHIMERAX_MATRIX_NUM_RE.findall(raw)
    if len(nums) < 12:
        raise ValueError(
            "ChimeraX view matrix must contain 12 numbers "
            "(optionally prefixed with 'camera')."
        )
    floats = [float(n) for n in nums[:12]]
    if not all(np.isfinite(f) for f in floats):
        raise ValueError("ChimeraX view matrix numbers must be finite.")
    return ",".join(f"{f:g}" for f in floats)


def format_chimerax_view_matrix_display(camera_arg: str | None) -> str:
    """Format comma-separated camera floats for the dashboard textarea."""
    if not camera_arg or not str(camera_arg).strip():
        return ""
    return "camera " + str(camera_arg).strip()


_DEFAULT_CHIMERAX_VOLUME_COLOR = "cornflowerblue"
_HEX_COLOR_RE = re.compile(r"#([0-9a-fA-F]{3,4}|[0-9a-fA-F]{6}|[0-9a-fA-F]{8})")
_BARE_HEX_COLOR_RE = re.compile(r"[0-9a-fA-F]{6}|[0-9a-fA-F]{8}")
_RGB_COLOR_RE = re.compile(
    r"rgba?\(\s*([0-9.]+)\s*,\s*([0-9.]+)\s*,\s*([0-9.]+)\s*(?:,\s*([0-9.]+)\s*)?\)",
    re.IGNORECASE,
)
_NAMED_COLOR_RE = re.compile(r"[A-Za-z][A-Za-z0-9]*")


def chimerax_volume_color_spec(color: str | None) -> str:
    """A ChimeraX ``volume color`` argument from a Plotly or CSS colour.

    Accepts ``#rgb``/``#rrggbb`` (with or without alpha), bare ``rrggbb``, ``rgb()`` and
    ``rgba()`` (as hex) and plain colour names. The colour comes from the request and is
    written into a ChimeraX command script, where ``;`` would start another command, so
    anything else is replaced by the default colour.
    """
    s = (color or "").strip()
    if not s:
        return _DEFAULT_CHIMERAX_VOLUME_COLOR
    if _HEX_COLOR_RE.fullmatch(s):
        return s
    if _BARE_HEX_COLOR_RE.fullmatch(s):  # before names: "ff5500" is hex
        return "#" + s
    if _NAMED_COLOR_RE.fullmatch(s):
        return s
    m = _RGB_COLOR_RE.fullmatch(s)
    if m:
        rgb = [min(255, max(0, round(float(v)))) for v in m.groups()[:3]]
        hexes = "".join(f"{v:02x}" for v in rgb)
        if m.group(4) is not None:
            alpha = float(m.group(4))
            hexes += (
                f"{min(255, max(0, round(alpha * 255 if alpha <= 1 else alpha))):02x}"
            )
        return "#" + hexes
    logger.warning(
        "Not a colour, using %s instead: %r", _DEFAULT_CHIMERAX_VOLUME_COLOR, s
    )
    return _DEFAULT_CHIMERAX_VOLUME_COLOR


def _normalize_chimerax_turn_axis(axis_raw) -> str:
    """Validate a ChimeraX ``turn`` axis: ``x``/``y``/``z`` or a ``ax,ay,az`` vector.

    A custom axis lets the dashboard send an exact axis-angle rotation (matching the
    VTK camera) as a single ``turn`` command, avoiding lossy Euler decomposition.
    """
    axis = str(axis_raw).strip().lower()
    if axis in ("x", "y", "z"):
        return axis
    parts = [p for p in re.split(r"[,\s]+", axis) if p]
    if len(parts) != 3:
        raise ValueError(f"Invalid ChimeraX view rotation axis: {axis_raw!r}.")
    comps: list[float] = []
    for p in parts:
        try:
            val = float(p)
        except ValueError:
            raise ValueError(f"Invalid ChimeraX view rotation axis: {axis_raw!r}.")
        if not np.isfinite(val):
            raise ValueError("ChimeraX view rotation axis must be finite.")
        comps.append(val)
    norm = float(np.sqrt(sum(c * c for c in comps)))
    if norm < 1e-9:
        raise ValueError("ChimeraX view rotation axis must be non-zero.")
    comps = [c / norm for c in comps]
    return ",".join(f"{c:.6f}" for c in comps)


def normalize_chimerax_view_turns(
    view_turns: Sequence[tuple[str, float]] | None,
) -> list[ChimeraxViewTurn]:
    """Validated ChimeraX ``turn <axis> <degrees>`` commands for the base view."""
    out: list[ChimeraxViewTurn] = []
    if not view_turns:
        return out
    for axis_raw, degrees_raw in view_turns:
        axis = _normalize_chimerax_turn_axis(axis_raw)
        degrees = float(degrees_raw)
        if not np.isfinite(degrees):
            raise ValueError("ChimeraX view rotation degrees must be finite.")
        if abs(degrees) > 1e-9:
            out.append((axis, degrees))
    return out


def _extract_chimerax_view_matrix_text(
    stdout: str,
    stderr: str,
    log_path: str | None = None,
) -> str | None:
    """Best-effort extraction of ChimeraX ``view matrix`` output from logs."""
    chunks = [x for x in (stdout, stderr) if x]
    if log_path and os.path.isfile(log_path):
        try:
            with open(log_path, encoding="utf-8", errors="replace") as fh:
                chunks.append(fh.read())
        except OSError:
            # View-matrix log is optional; parse stdout/stderr only.
            pass
    text = "\n".join(chunks)
    if not text.strip():
        return None
    text = html.unescape(re.sub(r"<[^>]+>", "\n", text))
    lines = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        low = line.lower()
        if low.startswith("executing:") or low == "view matrix":
            continue
        lines.append(line)
    num_re = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"

    def _matrix_from_text(label: str, txt: str) -> str | None:
        nums = re.findall(num_re, txt)
        if len(nums) < 12:
            return None
        return label + " " + ",".join(nums[:12])

    camera_lines = [ln for ln in lines if "camera" in ln.lower()]
    for line in camera_lines:
        got = _matrix_from_text("camera", line)
        if got:
            return got
    joined = "\n".join(lines)
    m = re.search(r"camera\b(.{0,800})", joined, flags=re.IGNORECASE | re.DOTALL)
    if m:
        got = _matrix_from_text("camera", m.group(1))
        if got:
            return got
    return None


def _view_matrix_camera_from_report(text: str | None) -> str | None:
    """Parse ChimeraX ``view matrix`` report text into a camera argument."""
    if not text:
        return None
    try:
        return chimerax_view_matrix_camera_arg(text)
    except ValueError:
        return None


def _chimerax_content_crop(img: np.ndarray, *, margin_frac: float = 0.03) -> np.ndarray:
    """Trim excess ChimeraX background so density fills the square retrim canvas."""
    if img.ndim == 2:
        plane = img.astype(np.float64)
    else:
        plane = np.mean(img[..., :3], axis=2, dtype=np.float64)
    is_float = np.issubdtype(img.dtype, np.floating)
    thresh = 0.985 if is_float else 250.0
    mask = plane < thresh
    if not np.any(mask):
        return img
    ys, xs = np.where(mask)
    y0, y1 = int(ys.min()), int(ys.max()) + 1
    x0, x1 = int(xs.min()), int(xs.max()) + 1
    h, w = int(img.shape[0]), int(img.shape[1])
    pad_y = max(1, int(round(margin_frac * h)))
    pad_x = max(1, int(round(margin_frac * w)))
    y0 = max(0, y0 - pad_y)
    y1 = min(h, y1 + pad_y)
    x0 = max(0, x0 - pad_x)
    x1 = min(w, x1 + pad_x)
    if (y1 - y0) * (x1 - x0) >= int(0.97 * h * w):
        return img
    return img[y0:y1, x0:x1]


# Kept in an image (a PNG's text, a GIF's comment) whose volume shows nothing at its
# contour level: ChimeraX drew a frame of one colour (``shows_nothing``).
_NOTHING_SHOWN = "cryodrgn: the volume shows nothing at this contour level"


def _frame_of_one_colour(png: str) -> bool:
    """Whether ChimeraX's own frame is of one colour: its volume shows nothing."""
    from PIL import Image

    with Image.open(png) as im:
        grey = np.asarray(im.convert("L"), dtype=np.float32)

    return float(grey.std()) < 0.5


def shows_nothing(image: str | bytes) -> bool:
    """Whether an image or GIF of the renders here (a file, or its bytes) shows a volume
    that shows nothing at its contour level (every piece smaller than the dust ChimeraX
    hides, or the level above the map's maximum): ChimeraX drew it white, and the image
    says so.
    """
    from PIL import Image

    src = io.BytesIO(image) if isinstance(image, (bytes, bytearray)) else image
    with Image.open(src) as im:
        said = im.info.get("Comment") or im.info.get("comment") or ""

    if isinstance(said, bytes):
        said = said.decode("utf-8", "replace")

    return _NOTHING_SHOWN in said


def nothing_shown_warning(
    names: Sequence[object], *, noun: str | None = "Volume"
) -> str | None:
    """What a page says of the volumes ``names`` (each after ``noun``, when given) whose
    frames are white (``shows_nothing``): ``None`` when there are none.
    """
    white = [str(name) for name in names]
    if not white:
        return None

    if len(white) == 1:
        named = f"{noun} {white[0]}" if noun else white[0]

        return f"{named} shows nothing at this contour level: its frame is white."

    listed = ", ".join(white[:-1]) + " and " + white[-1]
    named = f"{noun}s {listed}" if noun else listed

    return f"{named} show nothing at this contour level: their frames are white."


def _mpl_retrim_png(
    out_png: str,
    dpi: int,
    *,
    corner_label: str | None = None,
    crop_content: bool = False,
    nothing_shown: bool = False,
) -> None:
    """Re-save ``out_png`` with matplotlib for uniform framing.

    Pads to a centered square and fills the figure edge-to-edge (no subplot
    margins) so GIF and volume-viewer frames stay aligned across rotation
    angles and across volumes that share a camera matrix. ``nothing_shown`` is
    kept in the file (``shows_nothing``).
    """
    import matplotlib.pyplot as plt
    import numpy as np

    img = np.asarray(plt.imread(out_png))
    if img.ndim == 2:
        img = np.stack([img, img, img], axis=-1)
    elif img.shape[2] == 1:
        img = np.repeat(img, 3, axis=2)

    if crop_content:
        img = _chimerax_content_crop(img)
    is_float = np.issubdtype(img.dtype, np.floating)
    h, w, c = int(img.shape[0]), int(img.shape[1]), int(img.shape[2])
    side = max(h, w)
    pad_y = (side - h) // 2
    pad_x = (side - w) // 2

    canvas = np.empty((side, side, c), dtype=img.dtype)
    if is_float:
        canvas[:] = 1.0
        if c == 4:
            canvas[..., 3] = 1.0
    else:
        canvas[:] = 255
        if c == 4:
            canvas[..., 3] = 255
    canvas[pad_y : pad_y + h, pad_x : pad_x + w] = img

    fig, ax = plt.subplots(figsize=(5, 5))
    # Avoid default subplot margins so whitespace is not re-cut differently
    # from frame to frame when the PNG is shown with object-fit: contain.
    ax.set_position([0.0, 0.0, 1.0, 1.0])
    ax.imshow(canvas, interpolation="nearest", aspect="equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xlim(-0.5, side - 0.5)
    ax.set_ylim(side - 0.5, -0.5)
    if corner_label:
        fs = max(11, int(dpi * 0.14))
        ax.text(
            0.02,
            0.98,
            corner_label,
            transform=ax.transAxes,
            fontsize=fs,
            fontweight="bold",
            color="#1a1a1a",
            ha="left",
            va="top",
            bbox=dict(
                boxstyle="round,pad=0.28",
                facecolor="white",
                edgecolor="#374151",
                linewidth=0.8,
                alpha=0.92,
            ),
        )

    metadata = {"Comment": _NOTHING_SHOWN} if nothing_shown else None
    fig.savefig(out_png, dpi=dpi, bbox_inches=None, pad_inches=0, metadata=metadata)
    plt.close(fig)


_ISO_SLIDER_RANK_LO = 2.0
_ISO_SLIDER_RANK_HI = 99.5
# Default ChimeraX contour when the client has not set an absolute iso level.
_DEFAULT_CHIMERAX_SD_LEVEL = 2.0


def volume_percentile_samples(
    values: np.ndarray, max_samples: int = 65536
) -> np.ndarray:
    """Sorted subsample of finite voxel values (matches dashboard JS helper)."""
    flat = np.asarray(values, dtype=np.float64).ravel()
    flat = flat[np.isfinite(flat)]
    if flat.size == 0:
        return np.array([0.0, 1.0], dtype=np.float64)
    step = max(1, flat.size // max(1, int(max_samples)))
    samples = flat[::step]
    return np.sort(samples)


def iso_slider_data_range(samples: np.ndarray) -> tuple[float, float]:
    """Map-data range spanned by the iso slider (2nd–99.5th percentile)."""
    samples = np.asarray(samples, dtype=np.float64)
    if samples.size < 2:
        return 0.0, 1.0
    lo, hi = np.percentile(samples, (_ISO_SLIDER_RANK_LO, _ISO_SLIDER_RANK_HI))
    lo, hi = float(lo), float(hi)
    if hi <= lo:
        lo, hi = float(samples[0]), float(samples[-1])
    return lo, hi


def suggest_iso_data_value(samples: np.ndarray) -> float:
    """Default contour as mean + 2σ (matches ChimeraX ``sdLevel 2``).

    Mirrors ``volume_3d_utils.js``. Used for the dashboard iso slider, and by a
    ChimeraX drawing whose request gives no level (see
    :func:`resolve_chimerax_volume_level`).
    """
    samples = np.asarray(samples, dtype=np.float64)
    if samples.size == 0:
        return 0.0
    if samples.size == 1:
        return float(samples[0])
    mean = float(np.mean(samples))
    std = float(np.std(samples))
    if not np.isfinite(mean):
        return 0.0
    if not (std > 0) or not np.isfinite(std):
        return mean
    return mean + _DEFAULT_CHIMERAX_SD_LEVEL * std


def mrc_iso_metadata(
    mrc_path: str,
    *,
    iso_level: float | None = None,
) -> dict[str, float]:
    """Iso slider range and effective ChimeraX contour level for one map."""
    from cryodrgn.mrcfile import parse_mrc

    vol, _ = parse_mrc(mrc_path)
    samples = volume_percentile_samples(np.asarray(vol, dtype=np.float64))
    lo, hi = iso_slider_data_range(samples)
    level = (
        float(iso_level) if iso_level is not None else suggest_iso_data_value(samples)
    )
    if not np.isfinite(level):
        level = suggest_iso_data_value(samples)
    return {"min": lo, "max": hi, "level": level}


def resolve_chimerax_volume_level(
    mrc_path: str | None,
    iso_level: float | None,
) -> float | None:
    """The ``volume #1 level`` a request asked for (``iso_level``), or ``None``.

    With ``None``, :func:`chimerax_render_cmds` emits ``volume #1 sdLevel 2``, a level
    of each volume's own. Of the trajectory creator's drawings, only the streaming
    decode-and-render (not used by the page) draws so, each volume as soon as it is
    decoded. A drawing of several volumes in one request (catalog volumes, decoded
    volumes drawn again) draws them all at the level :func:`mrc_iso_metadata` suggests
    for its first volume instead, the level its reply brings. ``mrc_path`` is not used.
    """
    _ = mrc_path
    if iso_level is not None and np.isfinite(float(iso_level)):
        return float(iso_level)
    return None


def chimerax_iso_response_fields(
    mrc_path: str | None,
    *,
    iso_level: float | None = None,
) -> dict[str, object]:
    """JSON fields ``iso_range`` and ``iso_level`` for dashboard clients."""
    if not mrc_path:
        return {}
    meta = mrc_iso_metadata(mrc_path, iso_level=iso_level)
    return {
        "iso_range": {"min": meta["min"], "max": meta["max"]},
        "iso_level": meta["level"],
    }


# Match ``cryodrgn.commands_utils.make_movies`` epilogue for surface display.
_CHIMERAX_VOLUME_DISPLAY_POLISH: tuple[str, ...] = (
    "surface dust all size 10",
    "lighting soft",
)
# ChimeraX ``view pad`` fraction for landscape cycle stills (zoom-to-fit in frame).
# The view commands name no model: ``view #1 orient`` and ``view #1 pad`` fail when the
# volume shows nothing at its level (every piece smaller than the dust ChimeraX hides,
# or the level above the map's maximum), and the commands after them, the save among
# them, never run. Without a model they never fail, and draw the same images. For the
# same reason there is no ``volume center #1``: its centre is used only with a
# ``symmetry`` given too, and it fails on a map that shows nothing at the level
# ChimeraX opens it at (a map of zeros): "Center argument has no object bounds".
_LANDSCAPE_CYCLE_VIEW_PAD = 0.05

# Without a model, ``view orient`` leaves ChimeraX turning the view about its "front
# center": for a map longer along the line of sight than across it, the front of the
# map at the middle of the window, so that a turning map swings out of its frames.
# ``view #1 orient`` turned it about the centre of what is shown. These commands do so
# without a model, and never fail: zoomed out (for maps up to 170 times as long along
# the line of sight as across), the front centre is the centre of what is shown;
# ``cofr`` works it out (``zoom`` worked one out before it), ``cofr fixed`` keeps it.
# The view is set back after them: the camera asked for again, or the one ``view
# orient`` gave, saved as a named view (a fit would not move a camera when nothing is
# shown).
_CHIMERAX_PIVOT_AT_CENTRE: tuple[str, ...] = (
    "zoom 0.01",
    "cofr frontCenter",
    "cofr",
    "cofr fixed",
)
_CHIMERAX_FITTED_VIEW = "cryodrgn_fitted"


def _chimerax_view_cmds(
    view_matrix_camera: str | None,
    view_turns: Sequence[tuple[str, float]] | None,
) -> list[str]:
    """Set the view: the camera asked for, else the standard view turned by
    ``view_turns``. Turns after it are about the centre of what is shown.
    """
    if view_matrix_camera:
        # VTK exports an absolute camera matrix; skip ``view orient`` so it is not
        # composed on top of a default orientation (which would mismatch the VTK view).
        camera = f"view matrix camera {view_matrix_camera} "

        return [camera, *_CHIMERAX_PIVOT_AT_CENTRE, camera]

    fitted = _CHIMERAX_FITTED_VIEW
    cmds = ["view orient ", f"view name {fitted} ", *_CHIMERAX_PIVOT_AT_CENTRE]
    cmds.append(f"view {fitted} ")
    for axis, degrees in normalize_chimerax_view_turns(view_turns):
        cmds.append(f"turn {axis} {degrees} ")

    return cmds


def chimerax_render_cmds(
    mrc_path: str,
    out_png: str,
    dpi: int,
    *,
    vol_name: str,
    turn_y: float | None,
    volume_color: str | None = None,
    volume_level: float | None = None,
    view_turns: Sequence[tuple[str, float]] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    view_matrix_log_path: str | None = None,
    fit_volume_in_view: bool = False,
) -> list[str]:
    """ChimeraX cmd list rendering a single view with optional camera turns."""
    qvol = shlex.quote(mrc_path)
    qpng = shlex.quote(out_png)
    vc = chimerax_volume_color_spec(volume_color)
    cmds = [
        f"open {qvol} name {vol_name} ",
        "set bgColor white ",
        f"volume color {vc} ",
    ]
    if volume_level is not None and np.isfinite(float(volume_level)):
        cmds.append(f"volume #1 level {float(volume_level):g} ")
    else:
        cmds.append(f"volume #1 sdLevel {_DEFAULT_CHIMERAX_SD_LEVEL:g} ")
    cmds.extend(_CHIMERAX_VOLUME_DISPLAY_POLISH)
    cmds += _chimerax_view_cmds(view_matrix_camera, view_turns)
    if turn_y is not None:
        cmds.append(f"turn y {turn_y} ")
    if fit_volume_in_view:
        cmds.append(f"view pad {_LANDSCAPE_CYCLE_VIEW_PAD:g} ")
    if report_view_matrix:
        cmds.append("view matrix ")
        if view_matrix_log_path:
            cmds.append(f"log save {shlex.quote(view_matrix_log_path)} ")
    cmds += [f"save {qpng} width {dpi * 5} height {dpi * 5} ", "exit"]
    return cmds


def render_static_png(
    mrc_path: str,
    out_png: str,
    dpi: int = 100,
    *,
    volume_color: str | None = None,
    volume_level: float | None = None,
    corner_label: str | None = None,
    view_turns: Sequence[tuple[str, float]] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    fit_volume_in_view: bool = False,
) -> str | None:
    """Single ChimeraX view, with optional base-view turns."""
    matrix_log = os.path.splitext(out_png)[0] + "_view_matrix.html"
    cmds = _chimerax_render_cmds(
        mrc_path,
        out_png,
        dpi,
        vol_name="vol000",
        turn_y=None,
        volume_color=volume_color,
        volume_level=volume_level,
        view_turns=view_turns,
        view_matrix_camera=view_matrix_camera,
        report_view_matrix=report_view_matrix,
        view_matrix_log_path=matrix_log if report_view_matrix else None,
        fit_volume_in_view=fit_volume_in_view,
    )
    out, err = run_chimerax_cmds(cmds, images=[out_png])
    _mpl_retrim_png(
        out_png,
        dpi,
        corner_label=corner_label,
        crop_content=True,
        nothing_shown=_frame_of_one_colour(out_png),
    )
    if report_view_matrix:
        try:
            return _extract_chimerax_view_matrix_text(out, err, matrix_log)
        finally:
            try:
                os.remove(matrix_log)
            except OSError:
                # Best-effort removal of the temporary view-matrix log.
                pass
    return None


ChimeraxPngTask = (
    tuple[int, str, str, int]
    | tuple[int, str, str, int, str | None]
    | tuple[int, str, str, int, str | None, str | None]
)


def render_static_pngs_parallel(
    tasks: Sequence[ChimeraxPngTask],
    *,
    chimerax_cpus: int,
) -> list[str]:
    """Run :func:`render_static_png` for each task in parallel.

    Each task is ``(sort_index, mrc_path, out_png_path, dpi)`` or with optional
    ``volume_color`` and/or ``corner_label`` (hex or ChimeraX color name).
    Returns ``out_png`` paths sorted by ``sort_index``.

    The first task establishes a shared ChimeraX camera matrix so later cells
    keep the same centering instead of each volume auto-fitting independently.
    """
    ordered = sorted(tasks, key=lambda t: int(t[0]))
    n = len(ordered)
    if n == 0:
        return []

    def _render_task(
        task: ChimeraxPngTask,
        *,
        view_matrix_camera: str | None = None,
        report_view_matrix: bool = False,
    ) -> tuple[int, str, str | None]:
        if len(task) == 6:
            idx, mrc_path, out_png, dpi, vcol, clab = task
            vm = render_static_png(
                mrc_path,
                out_png,
                dpi=dpi,
                volume_color=vcol,
                corner_label=clab,
                view_matrix_camera=view_matrix_camera,
                report_view_matrix=report_view_matrix,
            )
        elif len(task) == 5:
            idx, mrc_path, out_png, dpi, vcol = task
            vm = render_static_png(
                mrc_path,
                out_png,
                dpi=dpi,
                volume_color=vcol,
                view_matrix_camera=view_matrix_camera,
                report_view_matrix=report_view_matrix,
            )
        else:
            idx, mrc_path, out_png, dpi = task
            vm = render_static_png(
                mrc_path,
                out_png,
                dpi=dpi,
                view_matrix_camera=view_matrix_camera,
                report_view_matrix=report_view_matrix,
            )
        return int(idx), out_png, vm

    seed_idx, seed_png, seed_vm = _render_task(ordered[0], report_view_matrix=True)
    # A first volume that shows nothing leaves ChimeraX's camera where it was, perhaps
    # never fitted to a map: then each volume is oriented on its own.
    shared_camera = (
        None if shows_nothing(seed_png) else _view_matrix_camera_from_report(seed_vm)
    )
    pairs: list[tuple[int, str]] = [(seed_idx, seed_png)]
    rest = ordered[1:]
    if not rest:
        return [seed_png]

    n_jobs = parallel_jobs(chimerax_cpus, len(rest))

    def _one(task: ChimeraxPngTask) -> tuple[int, str]:
        idx, out_png, _vm = _render_task(
            task, view_matrix_camera=shared_camera, report_view_matrix=False
        )
        return idx, out_png

    if n_jobs <= 1:
        pairs.extend(_one(t) for t in rest)
    else:
        try:
            from joblib import Parallel, delayed

            task = delayed(_carrying_chimerax_environ(_one))
            pairs.extend(Parallel(n_jobs=n_jobs)(task(t) for t in rest))
        except ImportError:
            pairs.extend(_one(t) for t in rest)
    pairs.sort(key=lambda x: x[0])
    return [p for _, p in pairs]


LandscapeRotateSpec = dict[str, Any]


def _assemble_rotation_pngs_to_gif(
    frame_paths: list[str],
    out_gif: str,
    gif_frames: int,
    *,
    gif_duration_s: float = GIF_DURATION_S,
    nothing_shown: bool = False,
) -> None:
    from PIL import Image

    images = [Image.open(p) for p in frame_paths]
    duration_s = max(0.5, float(gif_duration_s))
    frame_ms = max(20, int(duration_s * 1000 / gif_frames))
    images[0].save(
        out_gif,
        save_all=True,
        append_images=images[1:],
        duration=frame_ms,
        loop=0,
        comment=_NOTHING_SHOWN.encode() if nothing_shown else b"",
    )
    for im in images:
        im.close()


def chimerax_rotation_session_cmds(
    mrc_path: str,
    frame_pngs: Sequence[tuple[str, float, str | None]],
    dpi: int,
    *,
    volume_color: str | None = None,
    view_turns: Sequence[ChimeraxViewTurn] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    vol_name: str = "vol000",
) -> tuple[list[str], str | None]:
    """Build one ChimeraX script: open once, save each rotation, single exit."""
    qvol = shlex.quote(mrc_path)
    vc = chimerax_volume_color_spec(volume_color)
    cmds: list[str] = [
        f"open {qvol} name {vol_name} ",
        "set bgColor white ",
        f"volume color {vc} ",
        *_CHIMERAX_VOLUME_DISPLAY_POLISH,
    ]
    matrix_log: str | None = None
    cmds += _chimerax_view_cmds(view_matrix_camera, view_turns)
    for i, (png, rot, frame_color) in enumerate(frame_pngs):
        if frame_color:
            cmds.append(f"volume color {chimerax_volume_color_spec(frame_color)} ")
        if report_view_matrix and i == 0:
            matrix_log = os.path.splitext(png)[0] + "_view_matrix.html"
            cmds.append("view matrix ")
            if matrix_log:
                cmds.append(f"log save {shlex.quote(matrix_log)} ")
        cmds.append(f"turn y {float(rot)} ")
        qpng = shlex.quote(png)
        cmds.append(f"save {qpng} width {dpi * 5} height {dpi * 5} ")
    cmds.append("exit")
    return cmds, matrix_log


@dataclass(frozen=True)
class RotationVolumeInSession:
    """One volume's rotation frames inside a shared ChimeraX session."""

    mrc_path: str
    vol_name: str
    frame_pngs: tuple[tuple[str, float, str | None], ...]
    volume_color: str | None = None
    view_turns: Sequence[ChimeraxViewTurn] | None = None
    view_matrix_camera: str | None = None
    report_view_matrix: bool = False


def chimerax_multi_volume_rotation_session_cmds(
    volumes: Sequence[RotationVolumeInSession],
    dpi: int,
) -> tuple[list[str], str | None]:
    """One ChimeraX script: open each volume in turn, save frames, single exit."""
    if not volumes:
        raise ValueError("chimerax_multi_volume_rotation_session_cmds requires volumes")
    cmds = ["set bgColor white "]
    matrix_log: str | None = None
    for vi, vol in enumerate(volumes):
        qvol = shlex.quote(vol.mrc_path)
        vc = chimerax_volume_color_spec(vol.volume_color)
        cmds.extend(
            [
                f"open {qvol} name {vol.vol_name} ",
                f"volume color {vc} ",
                *_CHIMERAX_VOLUME_DISPLAY_POLISH,
                *_chimerax_view_cmds(vol.view_matrix_camera, vol.view_turns),
            ]
        )
        for fi, (png, rot, frame_color) in enumerate(vol.frame_pngs):
            if frame_color:
                cmds.append(f"volume color {chimerax_volume_color_spec(frame_color)} ")
            if vol.report_view_matrix and fi == 0 and matrix_log is None:
                matrix_log = os.path.splitext(png)[0] + "_view_matrix.html"
                cmds.append("view matrix ")
                cmds.append(f"log save {shlex.quote(matrix_log)} ")
            cmds.append(f"turn y {float(rot)} ")
            qpng = shlex.quote(png)
            cmds.append(f"save {qpng} width {dpi * 5} height {dpi * 5} ")
        if vi < len(volumes) - 1:
            cmds.append("close #1 ")
    cmds.append("exit")
    return cmds, matrix_log


_RETRIM_PIPELINE_WORKERS = 8


def _pipeline_worker_count(n_pngs: int) -> int:
    return max(1, min(_RETRIM_PIPELINE_WORKERS, max(1, n_pngs)))


def _retrim_rotation_pngs(
    pngs: Sequence[str],
    dpi: int,
    *,
    corner_label: str | None = None,
    landscape: bool = False,
) -> None:
    """Retrim rotation frames (thread pool for large landscape batches)."""
    if corner_label is not None:
        for png in pngs:
            _mpl_retrim_png(png, dpi, corner_label=corner_label)
        return
    if landscape and len(pngs) > 2:
        from concurrent.futures import ThreadPoolExecutor

        workers = _pipeline_worker_count(len(pngs))
        with ThreadPoolExecutor(max_workers=workers) as ex:
            list(ex.map(lambda p: _mpl_retrim_png(p, dpi), pngs))
        return
    for png in pngs:
        _mpl_retrim_png(png, dpi)


def landscape_rotate_session_groups(
    specs: Sequence[LandscapeRotateSpec],
    chimerax_cpus: int,
) -> list[list[LandscapeRotateSpec]]:
    """Partition rotate specs into groups for multi-volume sessions."""
    specs = list(specs)
    n_vol = len(specs)
    if n_vol <= 1:
        return [specs]
    n_jobs = landscape_rotate_parallel_jobs(chimerax_cpus, n_vol)
    if n_jobs <= 1:
        return [specs]
    per = (n_vol + n_jobs - 1) // n_jobs
    return [specs[i : i + per] for i in range(0, n_vol, per)]


def render_rotating_gif_single_session(
    mrc_path: str,
    out_gif: str,
    *,
    gif_frames: int = DEFAULT_GIF_FRAMES,
    dpi: int = 100,
    volume_color: str | None = None,
    volume_colors: Sequence[str] | None = None,
    corner_label: str | None = None,
    view_turns: Sequence[ChimeraxViewTurn] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    landscape_rotate: bool = False,
    gif_duration_s: float | None = None,
) -> str | None:
    """One ChimeraX subprocess per volume (all rotation frames in one session)."""

    gif_frames = max(4, int(gif_frames))
    frame_rots = rotation_turn_y_increments(gif_frames)
    loop_duration_s = (
        GIF_DURATION_S if gif_duration_s is None else float(gif_duration_s)
    )
    per_frame_colors: list[str | None] | None = None
    if volume_colors is not None:
        per_frame_colors = [
            str(c).strip() if c is not None and str(c).strip() else None
            for c in volume_colors
        ]
        if len(per_frame_colors) < gif_frames:
            per_frame_colors.extend([None] * (gif_frames - len(per_frame_colors)))
        else:
            per_frame_colors = per_frame_colors[:gif_frames]

    tmpdir = tempfile.mkdtemp(prefix="cryodrgn_rot_session_")
    try:
        frame_pngs: list[tuple[str, float, str | None]] = []
        for fi, rot in enumerate(frame_rots):
            png = os.path.join(tmpdir, f"f{fi:03d}.png")
            fc = None
            if per_frame_colors is not None and fi < len(per_frame_colors):
                fc = per_frame_colors[fi]
            frame_pngs.append((png, float(rot), fc))
        cmds, matrix_log = chimerax_rotation_session_cmds(
            mrc_path,
            frame_pngs,
            dpi,
            volume_color=volume_color,
            view_turns=view_turns,
            view_matrix_camera=view_matrix_camera,
            report_view_matrix=report_view_matrix,
        )
        paths = [p for p, _, _ in frame_pngs]
        out, err = run_chimerax_cmds(cmds, images=paths)
        nothing_shown = _frame_of_one_colour(paths[0])
        _retrim_rotation_pngs(
            paths,
            dpi,
            corner_label=corner_label,
            landscape=landscape_rotate,
        )
        view_matrix = (
            _extract_chimerax_view_matrix_text(out, err, matrix_log)
            if report_view_matrix and matrix_log
            else None
        )
        _assemble_rotation_pngs_to_gif(
            paths,
            out_gif,
            gif_frames,
            gif_duration_s=loop_duration_s,
            nothing_shown=nothing_shown,
        )
        return view_matrix
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def landscape_rotate_render_strategy(
    n_volumes: int, gif_frames: int, chimerax_cpus: int
) -> str:
    """Choose serial or parallel one-session-per-volume rendering."""
    n_volumes = max(0, int(n_volumes))
    gif_frames = max(1, int(gif_frames))
    cpus = max(1, int(chimerax_cpus))
    total = n_volumes * gif_frames
    min_tasks = max(LANDSCAPE_ROTATE_BATCH_MIN_TASKS, cpus * 4)

    if n_volumes <= 1 or total < min_tasks:
        return "serial_session"

    return "parallel_session"


def landscape_rotate_parallel_jobs(chimerax_cpus: int, n_volumes: int) -> int:
    """Worker count for parallel one-session-per-volume rendering."""
    cpus = max(1, min(int(chimerax_cpus), 32))
    n_volumes = max(0, int(n_volumes))
    return max(1, min(cpus, n_volumes, LANDSCAPE_ROTATE_MAX_VOL_PARALLEL))


def _render_landscape_rotate_spec(
    spec: LandscapeRotateSpec,
    *,
    gif_frames: int,
    dpi: int,
) -> tuple[int, str | None]:
    """Render one landscape rotate GIF via a single ChimeraX session."""
    vol_key = int(spec["vol_key"])
    per_frame = spec.get("frame_volume_colors")
    vm = render_rotating_gif_single_session(
        str(spec["mrc_path"]),
        str(spec["out_gif"]),
        gif_frames=gif_frames,
        dpi=dpi,
        volume_color=spec.get("volume_color"),
        volume_colors=per_frame,
        view_turns=spec.get("view_turns"),
        view_matrix_camera=spec.get("view_matrix_camera"),
        report_view_matrix=bool(spec.get("report_view_matrix")),
        landscape_rotate=True,
    )
    return vol_key, vm


def _rotation_frame_plan(
    spec: LandscapeRotateSpec,
    *,
    gif_frames: int,
    tmpdir: str,
) -> tuple[int, str, list[tuple[str, float, str | None]], list[str | None] | None]:
    """PNG paths and per-frame colours for one landscape rotate volume."""
    vol_key = int(spec["vol_key"])
    frame_rots = rotation_turn_y_increments(gif_frames)
    per_frame_colors: list[str | None] | None = None
    volume_colors = spec.get("frame_volume_colors")
    if volume_colors is not None:
        per_frame_colors = [
            str(c).strip() if c is not None and str(c).strip() else None
            for c in volume_colors
        ]
        if len(per_frame_colors) < gif_frames:
            per_frame_colors.extend([None] * (gif_frames - len(per_frame_colors)))
        else:
            per_frame_colors = per_frame_colors[:gif_frames]
    frame_pngs: list[tuple[str, float, str | None]] = []
    for fi, rot in enumerate(frame_rots):
        fc = chimerax_volume_color_spec(spec.get("volume_color"))
        if per_frame_colors is not None:
            raw = per_frame_colors[fi]
            if raw:
                fc = chimerax_volume_color_spec(raw)
        png = os.path.join(tmpdir, f"v{vol_key:03d}_f{fi:03d}.png")
        frame_pngs.append((png, float(rot), fc))
    return vol_key, str(spec["out_gif"]), frame_pngs, per_frame_colors


def render_multi_volume_rotate_session(
    group_specs: Sequence[LandscapeRotateSpec],
    *,
    gif_frames: int,
    dpi: int,
) -> list[tuple[int, str | None]]:
    """Render a group of landscape rotate GIFs in one ChimeraX subprocess."""
    if not group_specs:
        return []
    gif_frames = max(4, int(gif_frames))
    tmpdir = tempfile.mkdtemp(prefix="cryodrgn_landscape_multivol_")
    view_matrix: str | None = None
    try:
        volumes: list[RotationVolumeInSession] = []
        plans: list[tuple[int, str, list[tuple[str, float, str | None]]]] = []
        for si, spec in enumerate(group_specs):
            vol_key, out_gif, frame_pngs, _ = _rotation_frame_plan(
                spec, gif_frames=gif_frames, tmpdir=tmpdir
            )
            plans.append((vol_key, out_gif, frame_pngs))
            volumes.append(
                RotationVolumeInSession(
                    mrc_path=str(spec["mrc_path"]),
                    vol_name=f"vol{si:03d}",
                    frame_pngs=tuple(frame_pngs),
                    volume_color=spec.get("volume_color"),
                    view_turns=spec.get("view_turns"),
                    view_matrix_camera=spec.get("view_matrix_camera"),
                    report_view_matrix=bool(spec.get("report_view_matrix")),
                )
            )
        cmds, matrix_log = chimerax_multi_volume_rotation_session_cmds(volumes, dpi)
        all_pngs = [png for _, _, fps in plans for png, _, _ in fps]
        out, err = run_chimerax_cmds(cmds, images=all_pngs)
        if matrix_log:
            view_matrix = _extract_chimerax_view_matrix_text(out, err, matrix_log)

        nothing_shown = [_frame_of_one_colour(fps[0][0]) for _, _, fps in plans]
        _retrim_rotation_pngs(all_pngs, dpi, landscape=True)
        results: list[tuple[int, str | None]] = []
        for i, (vol_key, out_gif, frame_pngs) in enumerate(plans):
            paths = [p for p, _, _ in frame_pngs]
            _assemble_rotation_pngs_to_gif(
                paths, out_gif, gif_frames, nothing_shown=nothing_shown[i]
            )
            vm_out: str | None = None
            if volumes[i].report_view_matrix and view_matrix:
                vm_out = view_matrix
            results.append((vol_key, vm_out))
        return results
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def render_landscape_rotate_gifs(
    vol_specs: Sequence[LandscapeRotateSpec],
    *,
    gif_frames: int,
    chimerax_cpus: int,
    dpi: int = 100,
) -> list[tuple[int, str | None]]:
    """Hybrid scheduler with multi-volume ChimeraX sessions."""
    vol_specs = list(vol_specs)
    gif_frames = max(4, int(gif_frames))
    ncpus = max(1, min(int(chimerax_cpus), 32))
    n_vol = len(vol_specs)
    if n_vol == 0:
        return []
    strategy = landscape_rotate_render_strategy(n_vol, gif_frames, ncpus)
    if strategy in ("serial_session", "parallel_session"):
        specs = list(vol_specs)
        use_multivol = n_vol >= 1

        def _one(s: LandscapeRotateSpec) -> tuple[int, str | None]:
            return _render_landscape_rotate_spec(s, gif_frames=gif_frames, dpi=dpi)

        def _render_group(
            group: list[LandscapeRotateSpec],
        ) -> list[tuple[int, str | None]]:
            return render_multi_volume_rotate_session(
                group, gif_frames=gif_frames, dpi=dpi
            )

        if use_multivol:
            groups = landscape_rotate_session_groups(specs, ncpus)
            if len(groups) == 1:
                pairs = _render_group(groups[0])
            else:
                try:
                    from joblib import Parallel, delayed

                    task = delayed(_carrying_chimerax_environ(_render_group))
                    batch_results = Parallel(n_jobs=len(groups))(
                        task(g) for g in groups
                    )
                except ImportError:
                    batch_results = [_render_group(g) for g in groups]
                pairs = [p for batch in batch_results for p in batch]
            pairs.sort(key=lambda x: x[0])
            return pairs

        n_jobs = landscape_rotate_parallel_jobs(ncpus, n_vol)
        if strategy == "serial_session" or n_jobs <= 1:
            return [_one(s) for s in specs]
        try:
            from joblib import Parallel, delayed

            task = delayed(_carrying_chimerax_environ(_one))

            return Parallel(n_jobs=n_jobs)(task(s) for s in specs)
        except ImportError:
            return [_one(s) for s in specs]
    return []


def parallel_jobs(chimerax_cpus: int, n_tasks: int) -> int:
    """Effective parallel workers for volume-level ChimeraX jobs."""
    cpus = max(1, min(int(chimerax_cpus), 32))
    n_tasks = max(0, int(n_tasks))
    if n_tasks <= 0:
        return 1
    return max(1, min(cpus, n_tasks, PARALLEL_VOLUME_JOB_CAP))


def chimerax_animation_meta(chimerax_cpus: int | None = None) -> dict[str, int]:
    """Meta fields for API responses (default / effective CPUs and concurrency cap)."""
    default = max(1, min(int(DEFAULT_CHIMERAX_PARALLEL), 32))
    if chimerax_cpus is None:
        effective = default
    else:
        effective = max(1, min(int(chimerax_cpus), 32))
    return {
        "chimerax_cpus_default": default,
        "chimerax_cpus_effective": effective,
        "chimerax_max_concurrent": CHIMERAX_MAX_CONCURRENT_SLOTS,
        "chimerax_parallel_volume_cap": PARALLEL_VOLUME_JOB_CAP,
    }


@dataclass(frozen=True)
class LandscapeStaticView:
    """One static ChimeraX PNG for landscape cycle mode."""

    mrc_path: str
    out_png: str
    volume_color: str | None = None
    volume_level: float | None = None
    view_turns: Sequence[ChimeraxViewTurn] | None = None
    view_matrix_camera: str | None = None
    report_view_matrix: bool = False


def render_landscape_cycle_static_views(
    views: Sequence[LandscapeStaticView],
    *,
    chimerax_cpus: int,
) -> tuple[list[str], str | None]:
    """Render cycle-mode static PNGs in parallel (one ChimeraX process per volume).

    Every volume uses the batch view direction (shared ``view_turns`` or pinned
    camera matrix) and then ``view pad`` so the map fits the image. Zoom is
    per volume so no frame is clipped when map sizes differ across the cycle.
    """
    views = list(views)
    if not views:
        return [], None

    pinned_camera = next(
        (v.view_matrix_camera for v in views if v.view_matrix_camera), None
    )
    n_jobs = parallel_jobs(chimerax_cpus, len(views))

    def _one(i: int, view: LandscapeStaticView) -> tuple[int, str, str | None]:
        use_camera = view.view_matrix_camera or pinned_camera
        use_turns = None if use_camera else view.view_turns
        report = bool(view.report_view_matrix and pinned_camera is None and i == 0)
        vm = render_static_png(
            view.mrc_path,
            view.out_png,
            dpi=100,
            volume_color=view.volume_color,
            volume_level=view.volume_level,
            view_turns=use_turns,
            view_matrix_camera=use_camera,
            report_view_matrix=report,
            fit_volume_in_view=True,
        )
        return i, view.out_png, vm

    if n_jobs <= 1 or len(views) == 1:
        pairs = [_one(i, v) for i, v in enumerate(views)]
    else:
        try:
            from joblib import Parallel, delayed

            task = delayed(_carrying_chimerax_environ(_one))
            pairs = Parallel(n_jobs=n_jobs)(task(i, v) for i, v in enumerate(views))
        except ImportError:
            pairs = [_one(i, v) for i, v in enumerate(views)]
    pairs.sort(key=lambda x: x[0])
    view_matrix_text = next((m for _, _, m in pairs if m), None)
    paths = [p for _, p, _ in pairs]
    return paths, view_matrix_text


def render_rotating_gif(
    mrc_path: str,
    out_gif: str,
    *,
    gif_frames: int = DEFAULT_GIF_FRAMES,
    ncpus: int = DEFAULT_CHIMERAX_PARALLEL,
    dpi: int = 100,
    volume_color: str | None = None,
    volume_colors: Sequence[str] | None = None,
    corner_label: str | None = None,
    view_turns: Sequence[ChimeraxViewTurn] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    gif_duration_s: float | None = None,
) -> str | None:
    """Rotating GIF via one ChimeraX session per volume (preferred over per-frame processes)."""
    _ = ncpus  # kept for API compatibility; session path does not fan out frames
    return render_rotating_gif_single_session(
        mrc_path,
        out_gif,
        gif_frames=gif_frames,
        dpi=dpi,
        volume_color=volume_color,
        volume_colors=volume_colors,
        corner_label=corner_label,
        view_turns=view_turns,
        view_matrix_camera=view_matrix_camera,
        report_view_matrix=report_view_matrix,
        gif_duration_s=gif_duration_s,
    )


# Backward-compatible aliases used across the dashboard codebase.
mrc_to_rotating_gif_single_session = render_rotating_gif_single_session
mrc_to_rotating_gif = render_rotating_gif
batch_landscape_rotate_gifs = render_landscape_rotate_gifs
_chimerax_render_cmds = chimerax_render_cmds
_chimerax_rotation_session_cmds = chimerax_rotation_session_cmds
