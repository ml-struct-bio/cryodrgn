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
import contextlib
import contextvars
import ctypes
import functools
import html
import io
import itertools
import logging
import math
import os
import queue
import re
import shlex
import shutil
import signal
import struct
import subprocess
import sys
import tempfile
import threading
from collections.abc import Sequence
from concurrent.futures import InvalidStateError
from dataclasses import dataclass
from typing import Any

import numpy as np

from cryodrgn.dashboard.tempdirs import make_tempdir, session_root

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
    so ChimeraX subprocesses (including the render processes) see the same executable.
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
# processes that render in parallel (``_carrying_chimerax_environ``), and what one of
# them finds comes back with its task's outcome (``_outcome_of``).
_OFFSCREEN_UNAVAILABLE: set[str] = set()
_OFFSCREEN_UNAVAILABLE_ENV = "CRYODRGN_CHIMERAX_OFFSCREEN_UNAVAILABLE"

# How long a ChimeraX start may take, when set (``chimerax_time_limit``).
CHIMERAX_TIMEOUT_ENV = "CRYODRGN_CHIMERAX_TIMEOUT_S"

# What a render reads from the environment that the server changes while it runs: the
# ChimeraX named in the page header (``context.py``) and a failed ``--offscreen``
# start remembered; and the time limit, which tests set.
_CHIMERAX_ENVIRON = ("CHIMERAX_PATH", _OFFSCREEN_UNAVAILABLE_ENV, CHIMERAX_TIMEOUT_ENV)

# The server's virtual display, which its render processes are told with each task.
_XVFB_DISPLAY_ENV = "CRYODRGN_CHIMERAX_XVFB_DISPLAY"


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


def _chimerax_environ(display: str) -> dict:
    """The server's ChimeraX environment of this moment (``_CHIMERAX_ENVIRON``), and
    ``display``, its virtual display (``_XVFB_DISPLAY_ENV``): taken once for a drawing
    (``_carrying_chimerax_environ``).
    """
    environ = {name: os.environ.get(name) for name in _CHIMERAX_ENVIRON}
    environ[_XVFB_DISPLAY_ENV] = display or None

    return environ


def _carrying_chimerax_environ(func, environ: dict):
    """``func`` as a task for the render processes that first takes on ``environ``, the
    server's ChimeraX environment as the task's drawing began (``_chimerax_environ``),
    with what the server knows, as the task is sent, of that ChimeraX's
    ``--offscreen``. A worker keeps the environment it started with, and the workers
    are reused: one started before the user named ChimeraX in the header, or before
    ``--offscreen`` failed, would not know. The rest is not read again: a request of
    another browser sets ``CHIMERAX_PATH`` to the ChimeraX named there
    (``context.py``), which is not this drawing's.
    """
    cx = (environ.get("CHIMERAX_PATH") or "").strip()

    if cx and _offscreen_known_unavailable(cx):
        environ = {**environ, _OFFSCREEN_UNAVAILABLE_ENV: cx}

    return functools.partial(_run_in_environ, environ, func)


_SHARED_XVFB_LOCK = threading.Lock()
_SHARED_XVFB_PROC: subprocess.Popen | None = None
_SHARED_XVFB_DISPLAY: str | None = None
_SHARED_XVFB_EXIT_HOOK = False

# How long Xvfb may take to say that it is ready.
XVFB_START_TIMEOUT_S = 10.0

# The displays of the dashboard's virtual X servers: from 1000 up, far above those that
# people and programs ask for by number (":0" up, ssh's ":10" up, xvfb-run's ":99" up),
# ten for each user (the user's id modulo 5000: the highest display, 51053, still has a
# TCP port, 6000 + N). A start tries the first of its user's ten, then the next of the
# 64 from there that no other X server holds.
XVFB_FIRST_DISPLAY = 1000
XVFB_DISPLAYS_PER_USER = 10
_XVFB_USER_BLOCKS = 5000
XVFB_DISPLAY_TRIES = 64

# What X.Org's servers say as they end when another server holds the display they
# were told: its sockets (with -displayfd, which makes no lock file), or its lock file.
_XVFB_DISPLAY_TAKEN = (
    "server already running",
    "Cannot establish any listening sockets",
    "Server is already active for display",
)


def _libc_prctl():
    """libc's ``prctl`` on Linux, else ``None``. It is found here, so that a child that
    asks for a signal as its parent ends makes one C call between fork and exec.
    """
    if not sys.platform.startswith("linux"):
        return None

    try:
        return ctypes.CDLL(None, use_errno=True).prctl
    except (OSError, AttributeError):
        return None


_PRCTL = _libc_prctl()

# The option of ``prctl`` that has the kernel send a child a signal as its parent ends.
_PR_SET_PDEATHSIG = 1


def _signal_when_its_thread_ends():
    """What a child runs before its program starts, on Linux: the kernel is to send it
    SIGTERM when the thread that started it ends, as all of them do when this process
    is killed (``prctl(PR_SET_PDEATHSIG)``). ``None`` elsewhere: Xvfb then ends with the
    exit hook of this process only.
    """
    if _PRCTL is None:
        return None

    return functools.partial(_PRCTL, _PR_SET_PDEATHSIG, int(signal.SIGTERM), 0, 0, 0)


_SIGNAL_WHEN_ITS_THREAD_ENDS = _signal_when_its_thread_ends()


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


def xvfb_displays() -> range:
    """The displays a start of Xvfb tries, in order: from the first of this user's
    block up.
    """
    uid = os.getuid() if hasattr(os, "getuid") else 0
    first = XVFB_FIRST_DISPLAY + XVFB_DISPLAYS_PER_USER * (uid % _XVFB_USER_BLOCKS)

    return range(first, first + XVFB_DISPLAY_TRIES)


class _DisplayTaken(Exception):
    """Another X server holds the display that Xvfb was told."""


def _start_xvfb_on(xvfb_bin: str, display: int) -> tuple[subprocess.Popen, str]:
    """Start Xvfb on ``display``; return it and its ``DISPLAY`` value, or raise
    ``_DisplayTaken`` when another server holds that display.

    With ``-displayfd`` the X server writes its display to a pipe once it accepts
    connections; it makes no lock file. Told a display, it takes that one (X.Org 1.16
    and later; earlier ones choose the first free display from 0 up, and say which),
    or ends at once when another server's socket is bound there. A thread of this
    process starts it, then waits for it to end: on Linux Xvfb is sent SIGTERM when
    that thread ends, so a process that is killed takes its Xvfb with it (which
    removes its socket as it ends). The signal follows the thread that started Xvfb,
    not the process: started from the thread of a request, Xvfb would end with the
    request.
    """
    started: dict = {}
    ready = threading.Event()
    said = tempfile.TemporaryFile()  # not a pipe, which nobody reads and which fills up

    def keep() -> None:
        read_end, write_end = os.pipe()
        try:
            proc = subprocess.Popen(
                [xvfb_bin, f":{display}", "-displayfd", str(write_end)]
                + ["-screen", "0", "1024x768x24", "-nolisten", "tcp"],
                pass_fds=(write_end,),
                stdin=subprocess.DEVNULL,
                stdout=subprocess.DEVNULL,
                stderr=said,
                start_new_session=True,  # the terminal's Ctrl-C and hangup stay away
                preexec_fn=_SIGNAL_WHEN_ITS_THREAD_ENDS,
            )
        except OSError as err:
            os.close(read_end)
            started["error"] = str(err)
            ready.set()

            return
        finally:
            os.close(write_end)

        started["proc"] = proc
        with os.fdopen(read_end, "rb") as told:  # nothing when it ends first
            started["display"] = told.readline().decode("ascii", "replace").strip()

        ready.set()
        proc.wait()

    threading.Thread(target=keep, name="cryodrgn-xvfb", daemon=True).start()
    in_time = ready.wait(XVFB_START_TIMEOUT_S)
    proc, taken = started.get("proc"), started.get("display", "")

    if in_time and taken.isdigit():
        said.close()

        return proc, f":{taken}"

    if proc is not None:
        proc.kill()
        proc.wait()

    said.seek(0)
    words = said.read().decode("utf-8", "replace").strip()
    said.close()

    if in_time and any(phrase in words for phrase in _XVFB_DISPLAY_TAKEN):
        raise _DisplayTaken(words)

    if "Unrecognized option: -displayfd" in words:
        raise ChimeraxUnavailableError(
            f"{xvfb_bin} cannot say when it is ready (-displayfd, an option of X.Org's "
            "servers since 1.13): install a newer Xvfb, or set "
            "CRYODRGN_CHIMERAX_XVFB=0 if your ChimeraX build supports true offscreen."
        )

    if not in_time:
        why = f"it was not ready within {XVFB_START_TIMEOUT_S:g} s"
    else:
        why = started.get("error") or words[-800:] or f"it ended with {proc.returncode}"

    raise ChimeraxUnavailableError(
        f"Could not start Xvfb for ChimeraX rendering: {why}"
    )


def _start_xvfb(xvfb_bin: str) -> tuple[subprocess.Popen, str]:
    """Start Xvfb on the first display of this user's block that no other X server
    holds (``xvfb_displays``); return it and its ``DISPLAY`` value.
    """
    displays = xvfb_displays()
    for display in displays:
        try:
            return _start_xvfb_on(xvfb_bin, display)
        except _DisplayTaken:
            continue

    raise ChimeraxUnavailableError(
        "Could not start Xvfb for ChimeraX rendering: other X servers hold displays "
        f":{displays[0]} to :{displays[-1]}."
    )


def _ensure_shared_xvfb_display() -> str:
    """Start (or reuse) a process-local ``Xvfb`` and return its ``DISPLAY`` value.

    Prefer a managed ``Xvfb`` over ``xvfb-run`` so parallel render processes do not race
    on ``xvfb-run`` cleanup (which can yield exit code 1 after a successful render).
    The server starts it, and its render processes draw on it too
    (``_display_for_renders``); a render process starts one of its own only when it
    was told none (``_xvfb_display``).
    """
    global _SHARED_XVFB_PROC, _SHARED_XVFB_DISPLAY, _SHARED_XVFB_EXIT_HOOK
    global _XVFB_FAILED_UNNEEDED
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
                "(e.g. xorg-x11-server-Xvfb), or set CRYODRGN_CHIMERAX_XVFB=0 if your "
                "ChimeraX build supports true offscreen."
            )

        _SHARED_XVFB_PROC, _SHARED_XVFB_DISPLAY = _start_xvfb(xvfb_bin)
        _XVFB_FAILED_UNNEEDED = False  # the render processes are told it from now on

        if not _SHARED_XVFB_EXIT_HOOK:
            atexit.register(_shutdown_shared_xvfb)
            _SHARED_XVFB_EXIT_HOOK = True

        return _SHARED_XVFB_DISPLAY


def _xvfb_display() -> str:
    """The display ChimeraX draws on in a window: the server's virtual display, which
    a render process is told with each task, else this process's own.
    """
    return os.environ.get(_XVFB_DISPLAY_ENV) or _ensure_shared_xvfb_display()


# Whether the server's virtual display failed to start while the renders might not
# need it (``_display_for_renders``): it is not tried again until they do, or until it
# starts for a render in the server's own thread (``_ensure_shared_xvfb_display``).
_XVFB_FAILED_UNNEEDED = False


def _display_for_renders() -> str:
    """The virtual display that the render processes are to draw on in a window: this
    process's, started here if it is not running. "" when no ChimeraX is named, when it
    is to draw with ``--offscreen`` only, and when Xvfb does not start while
    ``--offscreen`` may still draw: a render that then needs a display starts one of its
    own, or says why it cannot. A failed start is raised only when the renders are
    known to need Xvfb (``use_chimerax_xvfb``, or ``--offscreen`` known to fail), and
    is not tried again for each drawing until they are; once it runs, every drawing is
    told it.
    """
    global _XVFB_FAILED_UNNEEDED
    cx = os.environ.get("CHIMERAX_PATH", "").strip()

    if not cx or _env_truthy_flag("CRYODRGN_CHIMERAX_XVFB") is False:
        return ""

    needed = use_chimerax_xvfb() or _offscreen_known_unavailable(cx)

    if _XVFB_FAILED_UNNEEDED and not needed:
        return ""

    try:
        return _ensure_shared_xvfb_display()
    except ChimeraxUnavailableError:
        if needed:
            raise

        _XVFB_FAILED_UNNEEDED = True

        return ""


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


# Whether this process is one of the server's render processes, the only ones where
# ``_render_outcome`` runs: the ChimeraX it starts ends with it (``_killed_with``).
_RENDER_PROCESS = False


def _killed_with(parent: int) -> None:
    """What a ChimeraX start of the render process ``parent`` runs before ChimeraX, on
    Linux: the kernel is to kill it when the thread that started it ends
    (``prctl(PR_SET_PDEATHSIG)``), the thread that runs the process's tasks, which
    ends with the process; and it ends at once when that process has ended already,
    which the kernel would not tell it. In a session of its own, ChimeraX would
    otherwise go on drawing after its render process was killed: loky kills a render
    process with what it started as its pool breaks, but lists those before it kills
    the process, and the kernel, out of memory, kills the process alone. The task is
    then sent again, to a new pool, and two ChimeraX would draw into its files at
    once, one of them read while the other writes it.
    """
    _PRCTL(_PR_SET_PDEATHSIG, int(signal.SIGKILL), 0, 0, 0)

    if os.getppid() != parent:
        os._exit(1)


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
    (``_stop_live_chimerax``). Started by a render process, the program started here
    is also killed as that process ends, however it ends (``_killed_with``): ChimeraX,
    or the script of ``CHIMERAX_PATH``, whose ChimeraX then goes on. The server's own
    starts are not: Python code between fork and exec is not safe in a process with
    threads, as the server's are.
    """
    args = [cx]
    env = None
    if xvfb:
        # A GL context in a window on the virtual display: no --offscreen.
        env = {**os.environ, "DISPLAY": _xvfb_display()}
    else:
        args.append("--offscreen")

    args += ["--exit", "--cmd", " ; ".join(cmds)]
    if xvfb and log_path:
        args += ["--cmd", f"log save {shlex.quote(log_path)}"]

    limit = chimerax_time_limit(cmds)
    killed_with = None

    if _RENDER_PROCESS and _PRCTL is not None:
        killed_with = functools.partial(_killed_with, os.getpid())

    proc = subprocess.Popen(
        args,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        start_new_session=True,
        preexec_fn=killed_with,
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
        # Interrupted otherwise (Ctrl-C reaches a render process, not ChimeraX).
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


class RenderSkipped(Exception):
    """A render that started no ChimeraX, or did not start it again on the virtual
    display: another render of its request had failed (``run_chimerax_cmds``'s
    ``stop``).
    """


# The stop of the request whose task a render process runs (``_render_outcome``), for
# the ChimeraX starts of that task, which are given none.
_TASK_STOP: contextvars.ContextVar = contextvars.ContextVar(
    "cryodrgn_render_task_stop", default=None
)


@contextlib.contextmanager
def _unless_stopped(stop: threading.Event | None):
    """The block, unless ``stop`` is set (then ``RenderSkipped``); a failure in it sets
    ``stop``.
    """
    if stop is not None and stop.is_set():
        raise RenderSkipped("Another render of the request failed.")

    try:
        yield
    except BaseException:
        if stop is not None:
            stop.set()

        raise


def run_chimerax_cmds(
    cmds: list[str],
    *,
    images: Sequence[str] = (),
    stop: threading.Event | None = None,
) -> tuple[str, str]:
    """Run ChimeraX with semicolon-separated commands (offscreen or Xvfb).

    See ``pipelines/tile.py``. Limited by :data:`CHIMERAX_MAX_CONCURRENT_SLOTS`.
    When ``--offscreen`` fails for missing OpenGL, retries once under Xvfb
    unless ``CRYODRGN_CHIMERAX_XVFB=0``, and later calls for the same executable
    go to Xvfb directly.

    ``images`` are the files the commands save. In a window ChimeraX ends with 0
    whatever failed, so a missing image is the failure, told in ChimeraX's words.

    ``stop``, an event of the renders of one request: once it is set, ChimeraX is not
    started (``RenderSkipped``). It is looked at once a slot is taken, and again before
    ChimeraX is started a second time on the virtual display; a failure sets it before
    the slot is given back: a render that waits for a slot when another fails starts no
    ChimeraX. In a render process it is the stop of the request whose task runs there,
    unless another is given.
    """
    if stop is None:
        stop = _TASK_STOP.get()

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
    with _CHIMERAX_SLOT_SEM, _unless_stopped(stop), tempfile.TemporaryDirectory(
        prefix="cryodrgn_chimerax_log_"
    ) as log_dir:
        for attempt_idx, xvfb in enumerate(attempts):
            if attempt_idx and stop is not None and stop.is_set():
                raise RenderSkipped("Another render of the request failed.")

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

        # Raised in the slot still, so that ``stop`` is set before the slot is free.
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
    import numpy as np
    from matplotlib.figure import Figure
    from matplotlib.image import imread

    img = np.asarray(imread(out_png))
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

    # A figure of this call's own, not one of pyplot's: frames are re-saved on several
    # threads at once, and pyplot can hand two threads that ask it for a new figure at
    # the same moment one figure. Both frames are then drawn on it, and a frame is saved
    # white or with the other's picture. No list holds this figure, so there is nothing
    # to close.
    fig = Figure(figsize=(5, 5))
    ax = fig.subplots()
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


_ISO_SLIDER_RANK_LO = 2.0
_ISO_SLIDER_RANK_HI = 99.5
# Default ChimeraX contour when the client has not set an absolute iso level.
_DEFAULT_CHIMERAX_SD_LEVEL = 2.0


# The most voxels of a volume its level and slider range are taken from. A map of up to
# 64**3 voxels is taken whole: in a small map, mean + 2 SD hangs on a few hundred voxels
# (in the 64-pixel maps of the dashboard tests the top 100 hold half the variance), and a
# quarter of its voxels can put the level 5-10% off. Larger maps come within 0.2% of the
# level of all their voxels at 128 and at 256 pixels.
_PERCENTILE_SAMPLES = 262144
# Where the subsample of a larger volume is taken: the golden-ratio sequence over its
# raveled voxels, which spreads any number of points evenly over the box. Every
# (size // count)-th voxel does not: of a 256-pixel box that is a few planes of x (one
# face with 65,536 samples), and the contour level and the slider's range then come from
# background alone.
_SAMPLE_GOLDEN_RATIO = 0.6180339887498949


def volume_percentile_samples(
    values: np.ndarray, max_samples: int = _PERCENTILE_SAMPLES
) -> np.ndarray:
    """Sorted subsample of finite voxel values (matches dashboard JS helper)."""
    flat = np.asarray(values, dtype=np.float64).ravel()
    count = max(1, int(max_samples))
    if flat.size > count:
        spots = np.mod((np.arange(count) + 0.5) * _SAMPLE_GOLDEN_RATIO, 1.0)
        flat = flat[(spots * flat.size).astype(np.int64)]
    flat = flat[np.isfinite(flat)]
    if flat.size == 0:
        return np.array([0.0, 1.0], dtype=np.float64)
    return np.sort(flat)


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


# The specks ChimeraX hides of a volume (``surface dust``): the pieces of its surface no
# longer than this, the longest side of a piece's box in A. It is a tenth of the map's
# longest side, and 10 A at the most, as ``cryodrgn.commands_utils.make_movies`` hides
# them: maps 100 A across or more are drawn as with that, and a map of 30 A (64 voxels
# of 0.47 A) keeps its main piece, 9 to 10 A long at 2 SDs, which 10 A hides. ChimeraX's
# own Hide Dust hides pieces up to ten voxels long: 30 A at 3 A a voxel.
DUST_SIZE_A = 10.0
DUST_FRACTION_OF_MAP = 0.1


def _map_extent_a(mrc_path: str) -> float | None:
    """The longest side of the map at ``mrc_path``, in A, as ChimeraX reads it from the
    header: the grid times its step along each axis (``xlen / mx`` and so on, 1 A
    without a cell); ``None`` when the header cannot be read. It is read here, not with
    ``cryodrgn.mrcfile``, which imports torch: a second and half a GB more in each
    render process.
    """
    try:
        with open(mrc_path, "rb") as fh:
            head = fh.read(76)
    except OSError:
        return None

    if len(head) < 76:
        return None

    # The byte order is the one in which the first size is a size, as in ChimeraX.
    order = "<" if 0 < struct.unpack_from("<i", head)[0] < 65536 else ">"
    columns_rows_sections = struct.unpack_from(order + "3i", head, 0)
    sampling = struct.unpack_from(order + "3i", head, 28)
    cell = struct.unpack_from(order + "3f", head, 40)
    axes = struct.unpack_from(order + "3i", head, 64)

    if min(columns_rows_sections) < 1:
        return None

    grid = list(columns_rows_sections)

    if sorted(axes) == [1, 2, 3]:  # the axis of the columns, the rows and the sections
        for size, axis in zip(columns_rows_sections, axes):
            grid[axis - 1] = size

    if all(count > 0 for count in sampling) and all(length > 0 for length in cell):
        steps = [length / count for length, count in zip(cell, sampling)]
    else:
        steps = [1.0, 1.0, 1.0]

    return max(size * step for size, step in zip(grid, steps))


def chimerax_dust_size(mrc_path: str) -> float:
    """The ``surface dust`` size of the map at ``mrc_path``, in A: a tenth of its
    longest side, ``DUST_SIZE_A`` at the most and when its header cannot be read
    (ChimeraX then says what is wrong with the file).
    """
    extent = _map_extent_a(mrc_path)

    if extent is None or not math.isfinite(extent) or extent <= 0:
        return DUST_SIZE_A

    return min(DUST_SIZE_A, DUST_FRACTION_OF_MAP * extent)


def _chimerax_volume_display_polish(mrc_path: str) -> list[str]:
    """How a volume is drawn once its level is set: its specks hidden
    (``chimerax_dust_size``), in soft light.
    """
    return [
        f"surface dust all size {chimerax_dust_size(mrc_path):.4g}",
        "lighting soft",
    ]


# ChimeraX ``view pad`` fraction for landscape cycle stills (zoom-to-fit in frame).
# The view commands name no model: ``view #1 orient`` and ``view #1 pad`` fail when the
# volume shows nothing at its level (every piece smaller than the dust ChimeraX hides,
# or the level above the map's maximum), and the commands after them, the save among
# them, never run. Without a model they never fail, and draw the same images. For the
# same reason there is no ``volume center #1``: its centre is used only with a
# ``symmetry`` given too, and it fails on a map that shows nothing at the level
# ChimeraX opens it at (a map of zeros): "Center argument has no object bounds".
_LANDSCAPE_CYCLE_VIEW_PAD = 0.05

# The DPI of a trajectory's frames seen from the standard view (five inches square:
# 700 px). They are framed on the map's whole box (``fit_grid``) and cropped by the
# page to the density of all of them, which keeps about as many pixels of a map as a
# 500 px frame zoomed to it. From another direction the box's fit is further away
# (up to 1.41 times, along a diagonal): the frames are drawn larger by as much
# (``trajectory_frame_dpi``), up to ``TRAJECTORY_FRAME_MAX_DPI`` (1000 px).
TRAJECTORY_FRAME_DPI = 140
TRAJECTORY_FRAME_MAX_DPI = 200

# ChimeraX's field of view, across the window: 30 degrees.
_CHIMERAX_HALF_FIELD_TAN = math.tan(math.radians(15.0))


def _turns_rotation(turns: Sequence[ChimeraxViewTurn]) -> np.ndarray:
    """The rotation of ChimeraX's camera after ``turn`` commands from its standard
    view: ChimeraX turns the scene by moving the camera the other way."""
    out = np.eye(3)
    for axis, degrees in turns:
        names = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}
        vec = np.asarray(
            names.get(axis) or [float(v) for v in re.split(r"[,\s]+", axis) if v],
            dtype=float,
        )
        norm = float(np.linalg.norm(vec))
        if norm < 1e-12:
            continue
        x, y, z = vec / norm
        k = np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
        angle = -math.radians(float(degrees))
        step = np.eye(3) + math.sin(angle) * k + (1.0 - math.cos(angle)) * (k @ k)
        out = out @ step

    return out


def _box_fit_reach(rotation: np.ndarray, sides: Sequence[float]) -> float:
    """How far from its centre ChimeraX's ``view`` puts the camera to fit a box of
    ``sides`` seen with camera ``rotation`` (its axes as columns), but for a factor of
    its padding: the reach that keeps every corner inside the field of view."""
    half = 0.5 * np.asarray(sides, dtype=float)
    reach = -math.inf
    for signs in itertools.product((-1.0, 1.0), repeat=3):
        x, y, z = rotation.T @ (half * np.asarray(signs))
        reach = max(reach, max(abs(x), abs(y)) / _CHIMERAX_HALF_FIELD_TAN + z)

    return reach


def trajectory_frame_dpi(
    mrc_path: str,
    *,
    view_turns: Sequence[tuple[str, float]] | None = None,
    view_matrix_camera: str | None = None,
) -> int:
    """The DPI of a trajectory frame of ``mrc_path`` drawn from the camera asked for,
    else from the standard view turned by ``view_turns``: ``TRAJECTORY_FRAME_DPI`` as
    many times larger as its grid's box is further away than from the standard view
    (``fit_grid``), so that the map keeps as many pixels. One for all the maps of one
    grid seen from one direction; ``TRAJECTORY_FRAME_DPI`` for a file it cannot read.
    """
    from cryodrgn.mrcfile import MRCHeader

    try:
        header = MRCHeader.parse(mrc_path).fields
        sides = []
        for axis in "xyz":
            count, cells = header[f"n{axis}"], header[f"m{axis}"]
            size = header[f"{axis}len"]
            pixel = size / cells if cells > 0 and 0 < size < 1e30 else 1.0
            sides.append(float(count) * pixel)
        if min(sides) <= 0 or not all(np.isfinite(sides)):
            return TRAJECTORY_FRAME_DPI
        if view_matrix_camera:
            numbers = [float(v) for v in view_matrix_camera.split(",")]
            rotation = np.asarray(numbers, dtype=float).reshape(3, 4)[:, :3]
        else:
            rotation = _turns_rotation(normalize_chimerax_view_turns(view_turns))
        further = _box_fit_reach(rotation, sides) / _box_fit_reach(np.eye(3), sides)
    except (OSError, ValueError, KeyError, struct.error):
        return TRAJECTORY_FRAME_DPI

    dpi = round(TRAJECTORY_FRAME_DPI * max(1.0, further))

    return int(min(TRAJECTORY_FRAME_MAX_DPI, dpi))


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


def _chimerax_level_cmd(volume_level: float | None) -> str:
    """The contour level of a drawing, still or rotating: the one the page asks for,
    else 2 SDs (``sdLevel``), as the dashboard's stills are drawn by default.
    """
    if volume_level is not None and np.isfinite(float(volume_level)):
        return f"volume #1 level {float(volume_level):g} "

    return f"volume #1 sdLevel {_DEFAULT_CHIMERAX_SD_LEVEL:g} "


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
    fit_grid: bool = False,
) -> list[str]:
    """ChimeraX cmd list rendering a single view with optional camera turns.

    ``fit_grid`` frames the map's whole box, not what its surface shows: the box's
    outline is shown while the view is set (the camera asked for, or the standard
    view and its turns) and fitted from that direction, then hidden. Maps of one grid
    then get one camera, whatever their density and level, a map that shows nothing
    gets it too, and a camera asked for cannot miss the map.
    """
    qvol = shlex.quote(mrc_path)
    qpng = shlex.quote(out_png)
    vc = chimerax_volume_color_spec(volume_color)
    cmds = [
        f"open {qvol} name {vol_name} ",
        "set bgColor white ",
        f"volume color {vc} ",
        _chimerax_level_cmd(volume_level),
    ]
    cmds.extend(_chimerax_volume_display_polish(mrc_path))
    if fit_grid:
        cmds.append("volume #1 showOutlineBox true ")
    cmds += _chimerax_view_cmds(view_matrix_camera, view_turns)
    if fit_grid:
        cmds += ["view ", "volume #1 showOutlineBox false "]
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
    fit_grid: bool = False,
    crop_content: bool = True,
    stop: threading.Event | None = None,
) -> str | None:
    """Single ChimeraX view, with optional base-view turns; ``stop`` as for
    ``run_chimerax_cmds``. ``fit_grid`` as for ``_chimerax_render_cmds``.
    ``crop_content`` trims the background around this one image's density; frames
    that are to share a scale (a trajectory's) are left whole, at ChimeraX's square
    size, and cropped together by the page.
    """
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
        fit_grid=fit_grid,
    )
    out, err = run_chimerax_cmds(cmds, images=[out_png], stop=stop)
    _mpl_retrim_png(
        out_png,
        dpi,
        corner_label=corner_label,
        crop_content=crop_content,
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
        pairs.extend(render_in_pool(_one, [(t,) for t in rest], n_jobs=n_jobs))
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
    volume_level: float | None = None,
    view_turns: Sequence[ChimeraxViewTurn] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    vol_name: str = "vol000",
) -> tuple[list[str], str | None]:
    """Build one ChimeraX script: open once, save each rotation, single exit. The
    volume is drawn at the level of the stills (``_chimerax_level_cmd``).
    """
    qvol = shlex.quote(mrc_path)
    vc = chimerax_volume_color_spec(volume_color)
    cmds: list[str] = [
        f"open {qvol} name {vol_name} ",
        "set bgColor white ",
        f"volume color {vc} ",
        _chimerax_level_cmd(volume_level),
        *_chimerax_volume_display_polish(mrc_path),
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
    volume_level: float | None = None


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
                _chimerax_level_cmd(vol.volume_level),
                *_chimerax_volume_display_polish(vol.mrc_path),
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
    volume_level: float | None = None,
    corner_label: str | None = None,
    view_turns: Sequence[ChimeraxViewTurn] | None = None,
    view_matrix_camera: str | None = None,
    report_view_matrix: bool = False,
    landscape_rotate: bool = False,
    gif_duration_s: float | None = None,
) -> str | None:
    """One ChimeraX subprocess per volume (all rotation frames in one session), at
    ``volume_level`` (else 2 SDs, as the stills).
    """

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
            volume_level=volume_level,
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
        volume_level=spec.get("volume_level"),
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
                    volume_level=spec.get("volume_level"),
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
                batch_results = render_in_pool(
                    _render_group, [(g,) for g in groups], n_jobs=len(groups)
                )
                pairs = [p for batch in batch_results for p in batch]
            pairs.sort(key=lambda x: x[0])
            return pairs

        n_jobs = landscape_rotate_parallel_jobs(ncpus, n_vol)
        if strategy == "serial_session" or n_jobs <= 1:
            return [_one(s) for s in specs]

        return render_in_pool(_one, [(s,) for s in specs], n_jobs=n_jobs)

    return []


# ---------------------------------------------------------------------------
# The processes that draw several volumes at once: a pool of the dashboard's own
# ---------------------------------------------------------------------------

# How many processes draw at once, for all requests together (each runs one ChimeraX
# start at a time), and how long one stays when it has nothing to draw. They are not
# joblib's workers: joblib ends all of its workers when one of its tasks fails, and two
# calls of other sizes at once can wait for each other for ever.
RENDER_POOL_SIZE = PARALLEL_VOLUME_JOB_CAP
RENDER_POOL_IDLE_S = 300.0

# How long a drawing waits for its renders before it looks again whether the pool can
# still answer them: one whose manager thread died never would (``_RenderPool.run``).
RENDER_POOL_CHECK_S = 1.0

# How long a render that began in a pool that broke waits, before it is sent again,
# for loky to have ended that pool's processes (``_RenderPool._ended``). loky kills
# them one after the other, each after it listed the machine's processes: eight took
# 0.3 to 0.8 s on della-rse at a load of 50 to 80.
RENDER_POOL_END_S = 60.0

# How long ``stop`` (and ``close``, when no render is under way as it begins) waits for
# the renders under way to end before it ends them with their processes, as ``close``
# does at once (``_RenderPool._shut_down``). A render waits for one ChimeraX start at a
# time, which takes 4 to 80 s (``chimerax_time_limit``), and the tests' stand-in a
# fraction of a second. One still under way then may never end: a ChimeraX start is
# waited for with no time limit until its program is running, and on della-rse a
# security agent that checks each program run (fanotify) left such starts waiting for
# days. loky would wait for that render for ever.
RENDER_POOL_STOP_S = 120.0

# What the renders left in a pool whose manager thread died fail with
# (``_RenderPool._shut_down``).
_NO_MANAGER = (
    "The render processes were ended, as the thread that hands them their renders had "
    "stopped (the dashboard's terminal says why); the next drawing starts new ones."
)

# What a render still under way ``RENDER_POOL_STOP_S`` after the render processes were
# told to stop fails with (``_RenderPool._end_under_way``).
_STOPPED_UNDER_WAY = (
    "The render was ended with its render process: the render processes were told to "
    "stop, and it was still under way {:g} s later."
)


class _RenderStopped(Exception):
    """The failure of a render ended with its process as the render processes were
    stopped (``_STOPPED_UNDER_WAY``).
    """


# The thread counts that the render processes, and the ChimeraX they start, are given.
_THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMBA_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


@dataclass(frozen=True)
class _StopFile:
    """``threading.Event``'s ``is_set``, ``set`` and ``clear`` for the tasks of one call
    to the render pool, in whichever process they run: a file of the server's, there
    once it is set.
    """

    path: str

    def is_set(self) -> bool:
        return os.path.exists(self.path)

    def set(self) -> None:
        with contextlib.suppress(OSError):  # the server's folder is gone: it is ending
            open(self.path, "a").close()

    def clear(self) -> None:
        with contextlib.suppress(OSError):
            os.remove(self.path)


@dataclass(frozen=True)
class _TaskToken:
    """A task's leave to begin, a file of the server's: the task takes it as it begins
    in a render process, or the server takes it back once the request no longer waits
    for the task. A file is removed once, so only one of them has it: the server knows
    then whether the task began.
    """

    path: str

    def give(self) -> None:
        open(self.path, "x").close()

    def take(self) -> bool:
        try:
            os.remove(self.path)
        except OSError:  # taken already, or the server's folder is gone: it is ending
            return False

        return True


def _render_outcome(
    task, args: tuple, stop: _StopFile | None = None, token: _TaskToken | None = None
) -> tuple:
    """``task(*args)`` in a render process: ``(True, value, found)``, or ``(False,
    (kind, message), found)`` for what it raised, where ``found`` names each ChimeraX
    whose ``--offscreen`` start failed for OpenGL in the task, for the server to
    remember (``_outcome_of``). It never raises: what it raised keeps its kind, which
    the routes answer with 503, 400 or 500 (``_RENDER_FAILURES``), where the pool would
    only say that the render did not run; and an error that cannot be sent back (it
    does not pickle here, or does not unpickle in the server) would break the pool that
    the other requests' renders run in.

    ``stop`` is set once a task of its call has failed: a task that begins then does
    not run (``"skipped"``), the ChimeraX starts of one under way look at it
    (``run_chimerax_cmds``), and one that fails sets it before its process takes
    another task. A task whose ``token`` the server took back does not run either. The
    ChimeraX starts of the process end with it from now on (``_killed_with``).
    """
    global _RENDER_PROCESS
    _RENDER_PROCESS = True
    skipped = ("skipped", "Another render of the request failed.")

    if token is not None and not token.take():
        return False, skipped, ()

    if stop is not None and stop.is_set():
        return False, skipped, ()

    known = set(_OFFSCREEN_UNAVAILABLE)

    def found() -> tuple:
        return tuple(sorted(_OFFSCREEN_UNAVAILABLE - known))

    marked = _TASK_STOP.set(stop)
    try:
        return True, task(*args), found()
    except RenderSkipped:
        return False, skipped, found()
    except ChimeraxUnavailableError as err:
        failure = ("unavailable", str(err))
    except ChimeraxTimeoutError as err:
        failure = ("timeout", str(err))
    except ValueError as err:
        failure = ("value", str(err))
    except BaseException as err:  # Ctrl-C in the terminal reaches these processes too
        failure = ("error", str(err) or type(err).__name__)
    finally:
        _TASK_STOP.reset(marked)

    if stop is not None:
        stop.set()

    return False, failure, found()


# What each kind of failure of ``_render_outcome`` is raised as in the request: the
# routes answer the first with 503 (``need_chimerax``), the third with 400, all else
# with 500.
_RENDER_FAILURES = {
    "unavailable": ChimeraxUnavailableError,
    "timeout": ChimeraxTimeoutError,
    "value": ValueError,
}


def _outcome_of(future) -> tuple:
    """The ``_render_outcome`` of a task, ``(ok, value)``, or what the pool says of a
    task it could not run: ``"broken"`` when a render process ended while the task was
    in the pool (killed, or out of memory, maybe while it ran another request's task),
    else when the pool was stopped or could not send the task. A ChimeraX whose
    ``--offscreen`` start failed for OpenGL in the task is remembered here
    (``_remember_offscreen_unavailable``): the server's own renders, and the tasks it
    sends later (those of the same drawing among them), to these render processes or
    to new ones, go straight to the virtual display.
    """
    from joblib.externals.loky import BrokenProcessPool

    try:
        ok, value, found = future.result()
    except BrokenProcessPool as err:
        return False, ("broken", f"A render process ended while it drew: {err}")
    except _RenderStopped as err:
        return False, ("stopped", str(err))
    except BaseException as err:  # also a Ctrl-C that loky sends back from a process
        return False, ("error", f"The render did not run ({type(err).__name__}): {err}")

    for cx in found:
        _remember_offscreen_unavailable(cx)

    return ok, value


class _RenderPool:
    """The processes that draw volumes for every request: loky's
    ``ProcessPoolExecutor`` of ``RENDER_POOL_SIZE`` processes, made when first needed
    and made again when it broke (one of its processes died), when its manager thread
    died (``_manager_ended``) or did not run once a submit failed (``_send``), and when
    its processes' temporary folder is gone (``_end_if_folder_gone``). Their temporary
    folders, and those of the ChimeraX they start, are in a folder of this process's
    own (``TMPDIR``), which goes when it ends: renders killed as it stops leave none.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._executor = None
        self._folder = ""  # the TMPDIR of the executor's processes
        self._submit_failed = False
        self._closed = False
        self._exit_hook = False
        self._counting = threading.Lock()
        self._under_way = 0
        self._calls = itertools.count(1)

    def _current(self):
        from joblib.externals.loky import ProcessPoolExecutor, cpu_count

        self._end_if_manager_ended()
        self._end_if_folder_gone()
        with self._lock:
            if self._closed:
                raise RuntimeError("The dashboard is stopping: nothing more is drawn.")

            if self._executor is None:
                # As joblib gives its workers: this process's counts when it sets
                # them, else its CPUs shared out between the processes.
                share = str(max(1, cpu_count() // RENDER_POOL_SIZE))
                env = {name: os.environ.get(name, share) for name in _THREAD_VARIABLES}
                self._folder = env["TMPDIR"] = make_tempdir(prefix="cryodrgn_render_")
                self._executor = ProcessPoolExecutor(
                    max_workers=RENDER_POOL_SIZE,
                    timeout=RENDER_POOL_IDLE_S,
                    env=env,
                )
                self._submit_failed = False

            return self._executor

    def _forget(self, executor) -> None:
        with self._lock:
            if self._executor is executor:
                self._executor = None

    @staticmethod
    def _manager_ended(executor) -> bool:
        """Whether loky's manager thread of ``executor``, which hands its tasks to its
        processes and answers them, has ended while the executor was in use. It dies
        when a process that it starts itself, for tasks that wait as one of the
        processes idled out, cannot start (the user's limit of processes reached, say):
        loky never starts it again, and the tasks would wait for ever. The executor
        holds it in a private attribute only: ``None`` before the first task is sent
        and once the executor is shut down; a thread made but not started yet cannot be
        joined: a submit is starting it, or its start was refused, and then the submit's
        failure ends the executor (``_send``).
        """
        thread = getattr(executor, "_executor_manager_thread", None)

        if thread is None:
            return False

        try:
            thread.join(0)
        except RuntimeError:
            return False

        return not thread.is_alive()

    def _end_if_manager_ended(self) -> None:
        """End the executor of the moment once its manager thread has ended
        (``_manager_ended``), as ``close`` would: its processes are killed with what
        they run, and the tasks in it fail, saying why (``_shut_down``). The next render
        makes a new one.
        """
        with self._lock:
            executor = self._executor

            if executor is None or not self._manager_ended(executor):
                return

            self._executor = None

        self._shut_down(executor, kill=True)

    def _end_if_folder_gone(self) -> None:
        """End the executor of the moment once its processes' temporary folder is gone:
        it goes with this process's own (``session_root``) when that is removed while
        the dashboard serves, as a cleaner of /tmp removes folders left unused for days.
        A process keeps the ``TMPDIR`` it started with, and loky starts the executor's
        later processes with the same one: a process that made a temporary file before
        the folder went fails at its next ("No such file or directory"), and the others
        make theirs elsewhere (in /tmp, say). The executor is ended as one whose manager
        thread died (``_end_if_manager_ended``): its processes are killed with what they
        run, whose files went with the folder. The next render makes a new one, in a new
        folder. Each render sent costs one ``stat`` here.
        """
        with self._lock:
            executor = self._executor

            if executor is None or os.path.isdir(self._folder):
                return

            self._executor = None

        self._shut_down(executor, kill=True)

    def _send(self, executor, sent: tuple):
        """``executor.submit(*sent)``. A submit that raises anything but a broken or
        shut-down pool (a process that could not start, or loky's manager thread) is
        marked on the pool before the error goes on: loky queued the task before it
        started its processes and its manager thread. An executor whose manager thread
        does not run then (its first processes did not all start, so none was made; or
        the start of the one made was refused, and loky never starts another) would
        never hand the task to a process, nor end its processes: it is taken away and
        ended at once, its processes killed and its task failed (``_shut_down``), and
        the next render makes a new one. Otherwise the task stays in the queue, for the
        processes left or those that a later submit starts. While loky starts
        processes, it may hand the task to one left already. The caller takes back the
        task's token, so that it ends without drawing when a process takes it, or, when
        one took it first, raises the failure without waiting for it and leaves the stop
        set, so that it starts no ChimeraX again (``run``). With no process left, none
        takes it, and loky would wait for it for ever as the pool is shut down:
        ``close`` kills the processes then, and ``stop`` when none is left.
        """
        from joblib.externals.loky import BrokenProcessPool
        from joblib.externals.loky.process_executor import ShutdownExecutorError

        try:
            return executor.submit(*sent)
        except (BrokenProcessPool, ShutdownExecutorError):
            raise
        except BaseException:
            # Under loky's submit lock too: no other drawing's submit starts the
            # executor's processes and manager thread meanwhile, and one that comes
            # after finds it shut down, and goes to a new executor (``_submit``).
            with self._lock, executor._shutdown_lock:
                self._submit_failed = True
                thread = getattr(executor, "_executor_manager_thread", None)
                ended = self._executor is executor and (
                    thread is None or thread.ident is None
                )

                if ended:
                    executor._flags.shutdown = True
                    self._executor = None

            if ended:
                self._shut_down(executor, kill=True)

            raise

    def _submit(self, task, args: tuple, stop: _StopFile, token: _TaskToken):
        """``task(*args)`` sent to the pool, through ``_render_outcome`` with ``stop``
        and ``token``: a new executor takes it when the one of the moment is broken, or
        was stopped meanwhile (``_send``). Its future, and the executor that took it.
        """
        from joblib.externals.loky import BrokenProcessPool
        from joblib.externals.loky.process_executor import ShutdownExecutorError

        sent = (_render_outcome, task, args, stop, token)
        executor = self._current()
        try:
            future = self._send(executor, sent)
        except (BrokenProcessPool, ShutdownExecutorError):
            self._forget(executor)
            executor = self._current()
            future = self._send(executor, sent)

        with self._counting:
            self._under_way += 1

        future.add_done_callback(self._done)
        self._close_at_exit()

        return future, executor

    @staticmethod
    def _ended(executor) -> bool:
        """Whether the processes of ``executor``, which broke, have all ended, within
        ``RENDER_POOL_END_S``. As an executor breaks, loky's manager thread fails the
        tasks in it at once, then kills its processes one after the other, each with
        what it started, and ends: until then, a process may still draw a task that
        began there, into the files that the task sent again draws into. There is none
        to wait for when the thread never ran (it handed out no task), or when the
        executor was shut down once it had ended.
        """
        thread = getattr(executor, "_executor_manager_thread", None)

        if thread is None or thread.ident is None:
            return True

        thread.join(RENDER_POOL_END_S)

        return not thread.is_alive()

    def _done(self, _future) -> None:
        with self._counting:
            self._under_way -= 1

    def _close_at_exit(self) -> None:
        """Close the pool as this process exits, before loky's own exit hook, which
        waits for the renders under way. Both are hooks of
        ``threading._register_atexit``, which run last registered first, and loky
        registered its own as it started its first executor, before any task was sent
        here.
        """
        with self._lock:
            hooked, self._exit_hook = self._exit_hook, True

        if hooked:
            return

        try:
            if hasattr(threading, "_register_atexit"):
                threading._register_atexit(self.close)
            else:
                atexit.register(self.close)
        except RuntimeError:  # this process is exiting already
            pass

    @staticmethod
    def _take_back(running: dict) -> None:
        """Leave in ``running`` only the tasks under way: of those that have not begun,
        loky cancels what it has not queued for its processes yet, and the token of each
        is taken back, so that it ends at once whenever a process takes it.
        """
        for future, (*_, token) in list(running.items()):
            cancelled = future.cancel()

            if token.take() or cancelled:
                del running[future]

    def run(self, func, arg_tuples: Sequence[tuple], *, n_jobs: int) -> list:
        """``func(*args)`` for each of ``arg_tuples`` in the pool's processes, at most
        ``n_jobs`` of them at once, each as a task that takes on the server's ChimeraX
        environment and virtual display as the drawing began, with what the server
        knows of that ChimeraX's ``--offscreen`` as the task is sent (what an earlier
        task found among it) (``_carrying_chimerax_environ``, ``_display_for_renders``);
        their values, in order. Once one has failed, none of them begins: no more are
        sent, those sent that have not begun are taken back (``_TaskToken``), and the
        failure is marked (``_StopFile``) before its process takes another task. The
        first failure is raised once the tasks under way have ended: their files are in
        folders that the caller removes then. A task whose submit failed once a process
        had taken it (``_send``) is not waited for, as it has no future: the failure is
        raised without it, and the mark stays, so that the task starts no ChimeraX
        again (on the virtual display, after ``--offscreen``) into folders the caller
        has removed. Those taken back end at once whenever a process takes them, behind
        other requests' renders, which go on in the same processes. A task in the pool
        when one of its processes ended is sent once more, to a new pool; one that had
        begun there only once that pool's processes have ended (``_ended``), else it
        fails: it may still draw there, into the files of the task sent again. That is
        waited for once for each pool, by a drawing that has failed too, as when a
        task sent once more is in a pool that breaks again: its tasks under way there
        end before its failure is raised. A mark that a process of that pool left is
        removed then, unless the drawing has failed: the tasks that are sent once more
        would be skipped for it, while one that was sent once more already fails and
        has its failure marked anew. loky kills what a process started
        before the process itself, and one that ran in between took the end of its
        ChimeraX for a failure of its task. A task's own failure whose outcome the pool
        lost is not told apart from that: the task is drawn again, and fails again
        unless its failure has passed. While none ends, the pool is
        looked at every ``RENDER_POOL_CHECK_S``: one whose manager thread died is
        ended, and the tasks in it fail, saying why (``_end_if_manager_ended``).
        """
        from joblib.externals.loky import FIRST_COMPLETED, wait

        environ = _chimerax_environ(_display_for_renders())
        call = next(self._calls)
        stop = _StopFile(os.path.join(session_root(), f"cryodrgn_render_failed_{call}"))
        tokens = (
            _TaskToken(os.path.join(session_root(), f"cryodrgn_render_{call}_task_{n}"))
            for n in itertools.count()
        )
        queued = [(i, tuple(args), False) for i, args in enumerate(arg_tuples)]
        values: list = [None] * len(queued)
        running: dict = {}
        ended: dict = {}  # whether a pool that broke under a begun task has ended
        failure = None
        keep_stop = False  # set for a task under way that is not waited for
        try:
            while running or (queued and failure is None):
                while queued and failure is None and len(running) < max(1, n_jobs):
                    i, args, again = queued.pop(0)
                    token = next(tokens)
                    task = _carrying_chimerax_environ(func, environ)
                    given = False
                    try:
                        token.give()
                        given = True
                        future, executor = self._submit(task, args, stop, token)
                    except Exception as err:  # stopping, or no process can start
                        failure = ("error", f"Could not draw: {err}")
                        stop.set()

                        if given and not token.take():
                            # A process took the task as loky started others: it is
                            # under way, with no future to wait for (``_send``).
                            keep_stop = True
                    else:
                        running[future] = (i, args, again, executor, token)

                if failure is not None:
                    self._take_back(running)

                done, _ = wait(
                    tuple(running),
                    timeout=RENDER_POOL_CHECK_S,
                    return_when=FIRST_COMPLETED,
                )

                if running and not done:
                    self._end_if_manager_ended()

                for future in done:
                    i, args, again, executor, token = running.pop(future)
                    began = not token.take()  # one that never began left its token
                    ok, value = _outcome_of(future)
                    broken = not ok and value[0] == "broken"
                    broke = broken and not again

                    # Once for each pool, whether or not the drawing has failed: also
                    # for a task sent again whose new pool broke too, which fails.
                    if broken and began and executor not in ended:
                        ended[executor] = self._ended(executor)

                        # loky kills what a process started before the process: one
                        # that ran in between marked the end of its ChimeraX as a
                        # failure. The pool has ended, and those of its tasks that
                        # are sent again would be skipped for that mark. One that
                        # was sent again already fails below, and sets the mark anew.
                        if ended[executor] and failure is None:
                            stop.clear()

                    if ok:
                        values[i] = value
                    elif broke and (not began or ended[executor]):
                        queued.insert(0, (i, args, True))
                    elif failure is None or failure[0] == "skipped":
                        # The failure's own words, rather than a skipped task's.
                        failure = value
                        stop.set()
        finally:
            self._take_back(running)  # interrupted: what has not begun does not

            if not keep_stop:
                stop.clear()

        if failure is not None:
            kind, message = failure
            raise _RENDER_FAILURES.get(kind, RuntimeError)(message)

        return values

    def pids(self) -> list:
        """The process ids of the render processes of this moment."""
        with self._lock:
            executor = self._executor

        processes = getattr(executor, "_processes", None) or {}

        return sorted(processes.copy())

    @staticmethod
    def _shut_down(executor, *, kill: bool, wait_s: float | None = None) -> None:
        """Shut ``executor`` down: its processes killed with what they run when
        ``kill``, else let go once the tasks in it are done. loky's manager thread does
        that and answers each task; what it leaves as it ends, nothing ever will. That
        is the processes started for a submit that failed before a manager ran (they
        ran no task, and would wait for one for ``RENDER_POOL_IDLE_S`` and hold this
        process's exit, which waits for them), and the processes and tasks of an
        executor whose manager died (``_manager_ended``) or never started (``_send``).
        Those processes are killed here with what they started, before those tasks
        fail, saying why: a request answered then has nothing of its own still drawing.
        A manager thread whose start was refused is not waited for: it cannot be joined.
        One that runs, told to kill, fails the executor's tasks, then looks up those it
        had not handed out yet, which it no longer finds, and dies on the first
        (``KeyError``, with a traceback in the terminal): they are taken from it before.
        It would die too on a task taken back before it handed it out (``_take_back``),
        which it cannot fail (``InvalidStateError``): such a task is taken out of the
        executor with its id (``_unqueue``).

        With ``wait_s``, the tasks under way when it is not to kill are waited for that
        long at most: those still under way then never end, and loky's thread would
        wait for them for ever. They fail, saying so, and the processes are killed with
        what they run, as when ``kill`` (``_end_under_way``).
        """
        from joblib.externals.loky.backend.utils import kill_process_tree
        from joblib.externals.loky.process_executor import ShutdownExecutorError

        if kill:
            _RenderPool._unqueue(executor)

        thread = getattr(executor, "_executor_manager_thread", None)
        joinable = thread is None or thread.ident is not None
        bounded = wait_s is not None and not kill and thread is not None and joinable
        wakeup = executor._executor_manager_thread_wakeup  # shutdown lets go of it
        executor.shutdown(wait=joinable and not bounded, kill_workers=kill)

        if bounded:
            thread.join(wait_s)

            if thread.is_alive():
                _RenderPool._end_under_way(executor, thread, wakeup, wait_s)

        processes, tasks = executor._processes, executor._pending_work_items
        try:
            while processes:
                _, process = processes.popitem()

                if process.is_alive():  # else it ended: its pid may be another's now
                    kill_process_tree(process)

                process.join()
        finally:
            while tasks:
                _, task = tasks.popitem()
                with contextlib.suppress(InvalidStateError):  # cancelled
                    task.future.set_exception(ShutdownExecutorError(_NO_MANAGER))

    @staticmethod
    def _unqueue(executor) -> None:
        """Take from loky's manager thread of ``executor`` the tasks that it has not
        handed out yet, before it is told to kill: it would look them up, once it has
        failed the executor's tasks, and die on the first it no longer finds. Of those,
        a task taken back (``_take_back``) is taken out of the executor too: told to
        kill, loky's thread would try to fail it, and die on it.
        """
        items = executor._pending_work_items
        with contextlib.suppress(queue.Empty):
            while True:
                work_id = executor._work_ids.get_nowait()
                item = items.get(work_id)

                if item is not None and item.future.cancelled():
                    items.pop(work_id, None)

    @staticmethod
    def _end_under_way(executor, thread, wakeup, waited_s: float) -> None:
        """End the tasks of ``executor`` still under way ``waited_s`` after it was shut
        down to let its processes go: loky's manager ``thread`` waits for them, and
        would for ever. They fail here, saying so (``_STOPPED_UNDER_WAY``), rather than
        in loky's words: they are taken from the thread first (``_unqueue``). Then the
        thread is told to kill, as ``close`` tells it, and woken (``wakeup``, its own,
        which ``shutdown`` let go of): it kills the processes with what they run, and
        ends. It is waited for ``RENDER_POOL_END_S`` at most: the processes it leaves
        are killed after (``_shut_down``).
        """
        _RenderPool._unqueue(executor)
        items = executor._pending_work_items
        while items:
            try:
                _, item = items.popitem()
            except KeyError:  # the thread answered the last one meanwhile
                break

            with contextlib.suppress(InvalidStateError):  # cancelled, or answered
                item.future.set_exception(
                    _RenderStopped(_STOPPED_UNDER_WAY.format(waited_s))
                )

        executor._flags.flag_as_shutting_down(kill_workers=True)
        with executor._shutdown_lock, contextlib.suppress(OSError):
            wakeup.wakeup()  # nothing once the thread has ended: it closed its wakeup

        thread.join(RENDER_POOL_END_S)

    def stop(self) -> None:
        """Let the render processes go once the renders under way are done. The next
        render starts new ones, which take on the environment of that moment. After a
        failed submit, with no process left to take its task, the pool is shut down
        without waiting for that task (``_send``). A render still under way
        ``RENDER_POOL_STOP_S`` later is ended with the processes: it fails, saying so,
        and so does the request that waits for it (``_end_under_way``).
        """
        with self._lock:
            executor, self._executor = self._executor, None
            failed = self._submit_failed

        if executor is not None:
            self._shut_down(
                executor,
                kill=failed and not executor._processes,
                wait_s=RENDER_POOL_STOP_S,
            )

    def close(self) -> None:
        """End the render processes and refuse later renders, without waiting for a
        render under way: while one is, or once a submit failed (its task may wait for a
        process that never starts, ``_send``), they are killed with what they started
        (a request under way fails), else they are let go, and those sent meanwhile are
        waited for ``RENDER_POOL_STOP_S`` at most (``stop``). The server's virtual
        display, which they drew on, ends as the server exits.
        """
        with self._lock:
            executor, self._executor = self._executor, None
            self._closed = True
            failed = self._submit_failed

        with self._counting:
            busy = self._under_way > 0

        if executor is not None:
            self._shut_down(executor, kill=busy or failed, wait_s=RENDER_POOL_STOP_S)


_RENDER_POOL = _RenderPool()


def render_in_pool(func, arg_tuples: Sequence[tuple], *, n_jobs: int) -> list:
    """``func(*args)`` for each of ``arg_tuples``, at most ``n_jobs`` at once, in the
    dashboard's render processes; their values, in order (``_RenderPool.run``).
    """
    return _RENDER_POOL.run(func, arg_tuples, n_jobs=n_jobs)


def render_worker_pids() -> list:
    """The process ids of the render processes, for tests and diagnostics."""
    return _RENDER_POOL.pids()


def stop_render_workers() -> None:
    """End the render processes once their renders are done: new ones start with the
    next render, in the environment of that moment (``_RenderPool.stop``).
    """
    _RENDER_POOL.stop()


def close_render_workers() -> None:
    """End the render processes now, and refuse later renders: the dashboard is
    stopping (``_RenderPool.close``). It runs as this process exits, too.
    """
    _RENDER_POOL.close()


def reopen_render_workers() -> None:
    """Take renders again once closed (``close_render_workers``): a dashboard serves
    again in this process. The next render starts new render processes.
    """
    with _RENDER_POOL._lock:
        _RENDER_POOL._closed = False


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
    shared_framing: bool = False,
) -> tuple[list[str], str | None]:
    """Render cycle-mode static PNGs in parallel (one ChimeraX process per volume).

    Every volume uses the batch view direction (shared ``view_turns`` or pinned
    camera matrix). By default each then gets ``view pad`` and its own content crop,
    so the map fits the image: zoom is per volume, and no frame is clipped when map
    sizes differ across the cycle.

    With ``shared_framing`` the frames share one scale and position instead, as a
    trajectory's must, also when drawn in other requests: each volume is framed on
    its grid's box from the batch direction (``fit_grid``), which gives maps of one
    grid one camera; no ``view pad``, and no image cut to its own density.
    """
    views = list(views)
    if not views:
        return [], None

    pinned_camera = next(
        (v.view_matrix_camera for v in views if v.view_matrix_camera), None
    )
    n_jobs = parallel_jobs(chimerax_cpus, len(views))
    # One size for the batch: its volumes are seen from one direction.
    frame_dpi = 100
    if shared_framing:
        frame_dpi = trajectory_frame_dpi(
            views[0].mrc_path,
            view_turns=None if pinned_camera else views[0].view_turns,
            view_matrix_camera=pinned_camera,
        )

    def _one(i: int, view: LandscapeStaticView) -> tuple[int, str, str | None]:
        use_camera = view.view_matrix_camera or pinned_camera
        use_turns = None if use_camera else view.view_turns
        report = bool(view.report_view_matrix and pinned_camera is None and i == 0)
        vm = render_static_png(
            view.mrc_path,
            view.out_png,
            dpi=frame_dpi,
            volume_color=view.volume_color,
            volume_level=view.volume_level,
            view_turns=use_turns,
            view_matrix_camera=use_camera,
            report_view_matrix=report,
            fit_volume_in_view=not shared_framing,
            fit_grid=shared_framing,
            crop_content=not shared_framing,
        )
        return i, view.out_png, vm

    if n_jobs <= 1 or len(views) == 1:
        pairs = [_one(i, v) for i, v in enumerate(views)]
    else:
        pairs = render_in_pool(_one, list(enumerate(views)), n_jobs=n_jobs)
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
    volume_level: float | None = None,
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
        volume_level=volume_level,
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
