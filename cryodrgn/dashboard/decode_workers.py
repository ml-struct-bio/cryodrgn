"""Worker processes that decode volumes, one for each GPU.

Every decode of the dashboard runs in one of these processes, never in the server's
own: the server then holds no CUDA context, renders and other pages' failures cannot
end a decode, and torch, cryodrgn and CUDA start once for each GPU, not for each decode.
A page that decodes has them started as it opens (``start``), in the background: its
first decode then need not wait for them.

A worker sees its own GPU only, as its device 0 (``CUDA_VISIBLE_DEVICES``, set before
its Python starts), and runs one call at a time: calls for a busy GPU wait for it, and
are served in the order they came. A call that raises in a worker raises the same error
here, or a RuntimeError that names its type when the server cannot raise it as it is,
and the worker goes on. A worker that dies (a crash, the machine out of memory) fails
the one call it was running, with a message that says how it ended, and the next call
starts a new one. A worker ends on its own within a second of its server's end
(even in the middle of a call), or after ``idle_s()`` without a call, which gives its
GPU back. ``stop`` ends them all at once.

A call is a function and its arguments, pickled as a file is (``pickle``): a function
of a module, which the worker imports by name, or an object such as a
``functools.partial`` of one. What it gives back is pickled the same way: a tensor
crosses by value, and is to be on the CPU (one on a GPU would come back on a GPU of the
server's). What it logs and prints reaches the terminal as the dashboard's own lines
do: its warnings and errors always, the rest only when the dashboard says more
(``cryodrgn dashboard -v``).
"""

from __future__ import annotations

import atexit
import collections
import logging
import multiprocessing
import os
import pickle
import signal
import subprocess
import sys
import threading
import time
import traceback
from concurrent.futures import FIRST_EXCEPTION, Future, wait

logger = logging.getLogger(__name__)

# CPU threads of a worker. Its decodes run on the GPU, and a torch of 64 threads on a
# quota of 32 CPUs makes a decode on the CPU a hundred times slower.
THREADS = 4

IDLE_ENV = "CRYODRGN_DASHBOARD_DECODE_IDLE_S"
IDLE_S = 600.0

_THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMBA_NUM_THREADS",
)

# A worker's Python takes the server's ``sys.path`` before it imports cryodrgn, so that
# it runs the server's code (under pytest, the tree tested and its stand-ins). Until
# then it leaves out the folder it runs in, which ``-c`` puts first (``''``; not with
# PYTHONSAFEPATH): a select.py there would be imported in place of the standard one.
_BOOT = (
    "import sys; sys.path[:] = [path for path in sys.path if path]; "
    "import multiprocessing.connection as c; "
    "conn = c.Connection(int(sys.argv[1])); sys.path[:] = conn.recv(); "
    "import cryodrgn.dashboard.decode_workers as w; "
    "w.serve(conn, int(sys.argv[2]), int(sys.argv[3]))"
)

# How often a worker looks whether its server is still there.
_WATCH_S = 0.5

# The longest wait for a call that the system can time (24 days): longer is for ever.
_LONGEST_WAIT_S = 2e6

_gpu: int | None = None  # in a worker, the GPU it decodes on


class DecodeWorkerError(RuntimeError):
    """A decode worker ended before it answered, or the dashboard is stopping."""


class WorkerTraceback(Exception):
    """Where a call failed in its worker: the cause of the error raised here."""


def idle_s() -> float:
    """How long a worker waits for a call before it ends: ``IDLE_ENV`` seconds (``inf``
    for never), else ten minutes.
    """
    try:
        seconds = float(os.environ.get(IDLE_ENV, IDLE_S))
    except ValueError:
        return IDLE_S

    return seconds if seconds >= 0 else IDLE_S  # NaN is not >= 0 either


def worker_gpu() -> int | None:
    """The GPU this process decodes on, in a decode worker; ``None`` elsewhere."""
    return _gpu


def serve(conn, gpu: int, server: int) -> None:
    """A worker's life, in its own process: take each call it is sent, run it and
    answer, until the server is gone or sends nothing for ``idle_s()``.
    """
    global _gpu
    _gpu = gpu
    _end_with(server)

    import torch

    torch.set_num_threads(THREADS)
    idle = idle_s()
    idle = None if idle > _LONGEST_WAIT_S else idle  # for ever
    shown = sys.stdout
    hidden = open(os.devnull, "w")

    while conn.poll(idle):
        try:
            fn, args, kwargs, level = pickle.loads(conn.recv_bytes())
            read = None
        except EOFError:  # the server is gone
            return
        except Exception as err:  # a call it cannot read, as of a module it lacks
            read = err, traceback.format_exc()

        try:
            conn.send(True)  # taken: from now on, an end of this worker fails the call
        except OSError:  # the server is gone
            return

        if read is not None:
            answer = (False, _portable(read[0]), read[1])
        else:
            _say_as_the_dashboard(level, shown, hidden)
            try:
                answer = (True, fn(*args, **kwargs), None)
            except BaseException as err:  # SystemExit too: it ends the call only
                answer = (False, _portable(err), traceback.format_exc())
                _let_go_of_its_frames(err)

        usable = _gpu_usable()
        try:
            message = pickle.dumps(answer)
        except Exception as err:  # what the call gave back cannot be pickled
            said = f"What the call gave back cannot be sent back: {err}"
            message = pickle.dumps((False, RuntimeError(said), answer[2]))

        try:
            conn.send_bytes(message)
        except OSError:  # the server is gone
            return

        if not usable:
            return


def _let_go_of_its_frames(err: BaseException) -> None:
    """Free what the frames of a failed call held, such as a decode's tensors on its
    GPU, now rather than at the next call: the error and those it came from keep no
    frames (their text, which goes back to the server, is taken already).
    """
    errors, seen = [err], set()
    while errors:
        error = errors.pop()

        if error is None or id(error) in seen:
            continue

        seen.add(id(error))
        traceback.clear_frames(error.__traceback__)
        error.__traceback__ = None
        errors += [error.__cause__, error.__context__]


def _portable(err: BaseException) -> Exception:
    """``err`` as the server is to raise it: itself, when it is an ``Exception`` the
    server can make again from its pickle; else a RuntimeError that says the same (a
    ``SystemExit`` of argparse's, an error class whose arguments are not its message).
    """
    if isinstance(err, Exception):
        try:
            pickle.loads(pickle.dumps(err))

            return err
        except Exception:
            pass

    return RuntimeError(f"{type(err).__name__}: {err}")


def _end_with(server: int) -> None:
    """End this worker within a second of the end of its server, even in the middle of
    a call: a server killed outright (SIGKILL, the machine out of memory) cannot end
    it, and the end of the pipe is read only between calls.
    """

    def watch() -> None:
        while os.getppid() == server:
            time.sleep(_WATCH_S)

        os._exit(1)

    threading.Thread(target=watch, name="end-with-the-server", daemon=True).start()


def _say_as_the_dashboard(level: int, shown, hidden) -> None:
    """Let a call's log lines and printed output through as the dashboard lets its own
    through, at ``level``: eval_vol logs each latent vector of a decode and prints its
    whole configuration, which the terminal shows with ``cryodrgn dashboard -v`` only.
    Warnings and errors always reach it.
    """
    logging.getLogger("cryodrgn").setLevel(level)
    sys.stdout = shown if level <= logging.INFO else hidden


def _gpu_usable() -> bool:
    """Give the GPU memory torch keeps for later back, and say whether CUDA still works:
    some of its errors (an illegal memory access) leave it unusable for the rest of the
    process, which then ends, so that the next call starts a new one.
    """
    import torch

    if not torch.cuda.is_initialized():
        return True

    try:
        torch.cuda.synchronize()
        torch.cuda.empty_cache()
    except Exception:
        return False

    return True


def _visible_device(gpu: int) -> str:
    """``CUDA_VISIBLE_DEVICES`` of the worker of GPU ``gpu``, numbered as the server's
    torch numbers them: that one of the devices the server sees, or none.
    """
    seen = os.environ.get("CUDA_VISIBLE_DEVICES")

    if seen is None:
        return str(gpu)

    devices = [device.strip() for device in seen.split(",") if device.strip()]

    return devices[gpu] if gpu < len(devices) else ""


def _exit_code(process: subprocess.Popen) -> int | None:
    """How the process ended; ``None`` if it lives on (it is then killed)."""
    try:
        return process.wait(timeout=5)
    except subprocess.TimeoutExpired:  # it closed its end of the pipe but lives on
        process.kill()

        return None


def _how_it_ended(process: subprocess.Popen, code: int | None) -> str:
    stopped = getattr(process, "stopped", None)  # set by _Worker.stop

    if stopped == "closed":
        return "it was stopped, as the dashboard is stopping"

    if stopped:
        how = "it was stopped"
    elif code is None:
        how = "it stopped answering, and was killed"
    elif code == -signal.SIGKILL:
        how = "it was killed (SIGKILL), most often as the machine ran out of memory"
    elif code < 0:
        try:
            how = f"it was ended by {signal.Signals(-code).name}"
        except ValueError:
            how = f"it was ended by signal {-code}"
    else:
        how = f"it exited with status {code}"

    return f"{how}; the next decode starts a new one"


class _InTurn:
    """A lock handed over in the order it was asked for: a thread that lets it go and
    asks again at once waits behind those that asked before.
    """

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._held = False
        self._waiting: collections.deque[threading.Event] = collections.deque()

    def __enter__(self) -> "_InTurn":
        with self._lock:
            if not self._held:
                self._held = True

                return self

            turn = threading.Event()
            self._waiting.append(turn)

        try:
            turn.wait()
        except BaseException:  # interrupted: give the turn up, or on if it came
            with self._lock:
                if turn.is_set():
                    self._hand_over()
                else:
                    self._waiting.remove(turn)
            raise

        return self

    def __exit__(self, *exc) -> None:
        with self._lock:
            self._hand_over()

    def _hand_over(self) -> None:
        if self._waiting:
            self._waiting.popleft().set()  # held still: its next owner has it
        else:
            self._held = False

    def waiting(self) -> int:
        with self._lock:
            return len(self._waiting)


class _Worker:
    """The worker process of one GPU, started when a call needs it, or ahead of it."""

    def __init__(self, gpu: int) -> None:
        self.gpu = gpu
        self.turn = _InTurn()  # held for the length of a call
        self._guard = threading.Lock()  # held while the process starts or is stopped
        self.process: subprocess.Popen | None = None
        self.conn = None
        self.closed = False

    def alive(self) -> bool:
        process = self.process

        return process is not None and process.poll() is None

    def _running(self):
        """This GPU's worker process and its end of their pipe, started if need be."""
        with self._guard:
            if self.closed:
                raise DecodeWorkerError("The dashboard is stopping: no more decodes.")

            if not self.alive():
                self._start()

            return self.process, self.conn

    def _start(self) -> None:
        if self.conn is not None:
            self.conn.close()

        try:
            cwd = os.getcwd()
        except OSError:  # the server's folder is gone: ``''`` finds nothing there
            cwd = None

        paths = [path or cwd for path in sys.path if path or cwd]
        here, there = multiprocessing.Pipe()
        command = [sys.executable, *(f"-W{option}" for option in sys.warnoptions)]
        command += ["-c", _BOOT, str(there.fileno()), str(self.gpu), str(os.getpid())]
        command.append("cryodrgn-decode-worker")  # its name in ps
        env = dict(os.environ, CUDA_VISIBLE_DEVICES=_visible_device(self.gpu))
        env.update((name, str(THREADS)) for name in _THREAD_VARIABLES)
        try:
            self.process = subprocess.Popen(
                command,
                env=env,
                pass_fds=(there.fileno(),),
                stdin=subprocess.DEVNULL,
                start_new_session=True,  # Ctrl-C is for the server to act on
            )
        except OSError as err:
            here.close()
            raise DecodeWorkerError(
                f"Could not start the decode worker of GPU {self.gpu}: {err}"
            ) from err
        finally:
            there.close()

        self.conn = here
        try:
            here.send(paths)
        except OSError:
            pass  # it has ended already: the call says how

    def start(self, fn, args) -> None:
        """Start this worker in the background, unless it runs, and have it run
        ``fn(*args)`` first: a call that comes meanwhile waits for it, as for any call.
        """
        if self.alive():
            return

        threading.Thread(
            target=self._start_with,
            args=(fn, args),
            name=f"start-the-decode-worker-of-gpu-{self.gpu}",
            daemon=True,
        ).start()

    def _start_with(self, fn, args) -> None:
        try:  # not wanted once a call has started the worker
            self.call(fn, args, {}, begin=lambda: not self.alive())
        except Exception as err:  # the calls meet it too, and say what it is
            logger.debug(
                "The decode worker of GPU %s could not get ready ahead: %s",
                self.gpu,
                err,
            )

    def call(self, fn, args, kwargs, begin=None):
        """Run the call once this worker is free; ``begin()``, when given, is asked
        then whether it is still wanted (``None`` is returned when it is not).
        """
        with self.turn:
            if begin is not None and not begin():
                return None

            # Said as the dashboard says its own lines (``cryodrgn dashboard -v``).
            level = logging.getLogger("cryodrgn.dashboard").getEffectiveLevel()
            try:
                process, conn = self._send((fn, args, kwargs, level))
                try:
                    ok, value, remote = pickle.loads(conn.recv_bytes())
                except (EOFError, OSError):
                    how = _how_it_ended(process, _exit_code(process))
                    raise DecodeWorkerError(
                        f"The decode worker of GPU {self.gpu} ended before it "
                        f"answered: {how}."
                    ) from None
            except Exception:  # not sent (pickling), or answered: the pipe is in step
                raise
            except BaseException:  # interrupted halfway (a test's time limit)
                self.stop()
                raise

        if not ok:
            raise value from WorkerTraceback(
                f"in the worker of GPU {self.gpu}:\n{remote}"
            )

        return value

    def _send(self, call):
        """Hand ``call`` to this GPU's worker: the process that took it and its pipe.

        A worker that ended before it took the call (when idle, say) never saw it: a
        new one takes it.
        """
        message = pickle.dumps(call)  # what cannot be pickled fails here, as itself
        for attempt in (1, 2):
            process, conn = self._running()
            try:
                conn.send_bytes(message)
                conn.recv()

                return process, conn
            except (EOFError, OSError):
                code = _exit_code(process)

                if attempt == 2:
                    how = _how_it_ended(process, code)
                    raise DecodeWorkerError(
                        f"The decode worker of GPU {self.gpu} ended before it took "
                        f"the call: {how}."
                    ) from None

    def stop(self, *, close: bool = False) -> None:
        with self._guard:
            self.closed = self.closed or close

            if self.alive():
                self.process.stopped = "closed" if self.closed else "stopped"
                self.process.kill()
                try:  # not for ever: a process stuck in the GPU's driver ends later
                    self.process.wait(timeout=2)
                except subprocess.TimeoutExpired:
                    pass


class _Shares:
    """The calls of one ``call_each``: which have started, and whether one failed."""

    def __init__(self, n: int) -> None:
        self.futures = [Future() for _ in range(n)]
        self._lock = threading.Lock()
        self._started: set[int] = set()
        self._failed = False

    def run(self, i: int, worker: _Worker, fn, args, kwargs) -> None:
        try:
            result = worker.call(fn, args, kwargs, begin=lambda: self._begin(i))
            self.futures[i].set_result(result)
        except BaseException as err:
            with self._lock:
                self._failed = True
            self.futures[i].set_exception(err)

    def _begin(self, i: int) -> bool:
        with self._lock:
            if not self._failed:
                self._started.add(i)

            return not self._failed

    def results(self) -> list:
        done, _ = wait(self.futures, return_when=FIRST_EXCEPTION)
        failed = [f.exception() for f in done if f.exception() is not None]

        if failed:
            with self._lock:
                self._failed = True
                under_way = [self.futures[i] for i in self._started]
            wait(under_way)

            raise failed[0]

        return [future.result() for future in self.futures]


class DecodeWorkers:
    """The decode workers of this process, one for each GPU it decodes on."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._workers: dict[int, _Worker] = {}
        self._closed = False

    def _worker(self, gpu: int) -> _Worker:
        with self._lock:
            if self._closed:
                raise DecodeWorkerError("The dashboard is stopping: no more decodes.")

            return self._workers.setdefault(int(gpu), _Worker(int(gpu)))

    def start(self, gpu: int, fn, /, *args) -> None:
        """Start the worker of GPU ``gpu`` now, in the background, unless it runs, and
        have it run ``fn(*args)`` first (import what its calls need, say): its first
        call then need not wait for either. What goes wrong is left for the calls to
        meet.
        """
        try:
            worker = self._worker(gpu)
        except DecodeWorkerError:  # the dashboard is stopping
            return

        worker.start(fn, args)

    def call(self, gpu: int, fn, /, *args, **kwargs):
        """``fn(*args, **kwargs)`` in the worker of GPU ``gpu``, once that worker is
        free: what it returns, or the error it raises.
        """
        return self._worker(gpu).call(fn, args, kwargs)

    def call_each(self, calls) -> list:
        """Several calls at once, each ``(gpu, fn, args, kwargs)`` in its GPU's worker:
        their results, in order. When one fails, those that have not started are
        dropped, and its error is raised once those under way have ended: nothing it
        started runs on behind the caller's back.
        """
        workers = [self._worker(gpu) for gpu, _, _, _ in calls]  # all, or none starts
        shares = _Shares(len(calls))
        for i, (worker, (_, fn, args, kwargs)) in enumerate(zip(workers, calls)):
            threading.Thread(
                target=shares.run, args=(i, worker, fn, args, kwargs), daemon=True
            ).start()

        return shares.results()

    def pids(self) -> dict[int, int]:
        """The process of each GPU's worker that runs now."""
        with self._lock:
            workers = list(self._workers.values())

        return {w.gpu: w.process.pid for w in workers if w.alive()}

    def waiting(self) -> dict[int, int]:
        """The calls that wait for each GPU's worker, behind the one it runs."""
        with self._lock:
            workers = list(self._workers.values())

        return {w.gpu: w.turn.waiting() for w in workers}

    def stop(self, *, close: bool = False) -> None:
        """End every worker now: calls under way fail, and the GPUs are free. The next
        call starts new workers, unless ``close`` (the dashboard is stopping).
        """
        with self._lock:
            self._closed = self._closed or close
            workers = list(self._workers.values())

        for worker in workers:
            worker.stop(close=close)


_WORKERS = DecodeWorkers()
start = _WORKERS.start
call = _WORKERS.call
call_each = _WORKERS.call_each
pids = _WORKERS.pids
waiting = _WORKERS.waiting
stop = _WORKERS.stop


def close() -> None:
    """End every worker and start no other: the dashboard is stopping."""
    _WORKERS.stop(close=True)


atexit.register(close)
