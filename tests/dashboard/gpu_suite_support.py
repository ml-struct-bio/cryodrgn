"""What the GPU suite's own test files share beside the fixtures of ``gpu_suite.py``
(``gpu_suite_server.py``, ``gpu_suite_pages.py``, ``gpu_suite_runs.py``). pytest never
collects it, and CI imports nothing of it.

- ``Dashboard``: ``cryodrgn dashboard`` in a process of its own, as a user starts it in
  a terminal, decoding on this machine's GPUs; only ChimeraX is the test's fake.
- ``on_the_gpus``: what nvidia-smi says each process holds on each GPU.
- ``GpuFiller``: a process of the test's own that takes all but a little of one GPU's
  memory, as another job does on a shared machine. It refuses a GPU that a process of
  someone else's is on, and it ends with the test, however the test ends.
- ``classic_run``: the fixture run with a decoder of a larger box and random weights,
  and analyze's k-means volumes made again of it.
- ``wait_until``: wait for a condition of the processes, the files or the GPUs.
"""

import os
import socket
import subprocess
import sys
import threading
import time

import numpy as np
import pytest
import torch

from cryodrgn.dashboard.decode_workers import _visible_device

from tests.dashboard.conftest import DASHBOARD_ANALYZE_EPOCH
from tests.dashboard.stand_ins import StandInDashboard, family
from tests.dashboard.volumes_support import ANALYZE, linked_run

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GPUS = torch.cuda.device_count() if torch.cuda.is_available() else 0

# How often a wait looks again at what it waits for: the processes, files and GPUs it
# reads send no event of their own.
_LOOK_EVERY_S = 0.1


def wait_until(condition, timeout_s: float, what: str):
    """``condition()`` once it is true; a ``TimeoutError`` that names ``what`` when it
    is still false after ``timeout_s`` (not an ``AssertionError``: a strict expected
    failure must not take a wait for its defect).
    """
    ends = time.monotonic() + timeout_s
    pause = threading.Event()
    while True:
        value = condition()

        if value:
            return value

        if time.monotonic() > ends:
            raise TimeoutError(f"after {timeout_s:.0f} s, still not: {what}")

        pause.wait(_LOOK_EVERY_S)


def until_empty(probe, timeout_s: float):
    """``probe()`` once it is empty (what a test expects of it), or what it still is
    after ``timeout_s``: what is left of something that takes a moment to go.
    """
    ends = time.monotonic() + timeout_s
    pause = threading.Event()
    while True:
        value = probe()

        if not value or time.monotonic() > ends:
            return value

        pause.wait(_LOOK_EVERY_S)


def in_a_thread(fn, *args) -> tuple:
    """Run ``fn(*args)`` in a thread of its own: the thread, and a dict that gets its
    result (``"value"``) or its error (``"error"``).
    """
    out = {}

    def run() -> None:
        try:
            out["value"] = fn(*args)
        except BaseException as err:
            out["error"] = err

    thread = threading.Thread(target=run, daemon=True)
    thread.start()

    return thread, out


# ---------------------------------------------------------------------------
# What the GPUs hold, as nvidia-smi lists it
# ---------------------------------------------------------------------------


def _nvidia_smi(query: str) -> list:
    """The rows of an ``nvidia-smi --query-...`` as lists of their fields."""
    try:
        listed = subprocess.run(
            ["nvidia-smi", query, "--format=csv,noheader,nounits"],
            capture_output=True,
            text=True,
            check=True,
            timeout=60,
        ).stdout
    except FileNotFoundError:
        raise RuntimeError("no nvidia-smi: what the GPUs hold cannot be read")

    return [[part.strip() for part in line.split(",")] for line in listed.splitlines()]


def _mib(field: str) -> int:
    return int(field) if field.isdigit() else 0


def _gpu_numbers() -> dict:
    """The number by which this process's torch knows each GPU it sees, by UUID."""
    return {f"GPU-{torch.cuda.get_device_properties(i).uuid}": i for i in range(GPUS)}


def compute_apps() -> list:
    """Each process nvidia-smi lists on a GPU that this process sees: its process id,
    the GPU's number (as this process's torch numbers it) and the MiB it holds there.
    """
    numbers = _gpu_numbers()
    rows = _nvidia_smi("--query-compute-apps=pid,gpu_uuid,used_memory")

    return [
        (int(pid), numbers[uuid], _mib(used))
        for pid, uuid, used in rows
        if uuid in numbers
    ]


def on_the_gpus(pids) -> dict:
    """For each of ``pids`` that nvidia-smi lists, the MiB it holds on each GPU."""
    held = {}
    for pid, gpu, mib in compute_apps():
        if pid in pids:
            held.setdefault(pid, {})[gpu] = mib

    return held


def gpu_memory_used(gpu: int) -> int:
    """The MiB of GPU ``gpu`` in use, by any process."""
    numbers = _gpu_numbers()
    for uuid, used in _nvidia_smi("--query-gpu=uuid,memory.used"):
        if numbers.get(uuid) == gpu:
            return _mib(used)

    raise RuntimeError(f"nvidia-smi does not list GPU {gpu}")


def the_suites_processes() -> set:
    """The processes of this run of the suite: the one that started the tests (pytest-
    xdist's controller, or this process without it) and every process it started.
    """
    root = os.getppid() if os.environ.get("PYTEST_XDIST_WORKER") else os.getpid()

    return {root, *family(root)}


# ---------------------------------------------------------------------------
# A GPU filled by another job
# ---------------------------------------------------------------------------

# ``python -c _FILLER <MiB to leave>``, its GPU alone visible: takes the GPU's memory
# until ``leave`` MiB are free, prints how much it left, and holds it until its input
# closes. It ends with the process that started it: as that one ends, however it ends,
# its input closes, and the kernel ends it too (PR_SET_PDEATHSIG) while it fills.
_FILLER = r"""
import ctypes
import os
import sys

parent = os.getppid()
try:
    ctypes.CDLL(None).prctl(1, 9)  # PR_SET_PDEATHSIG, SIGKILL
except Exception:
    pass

if os.getppid() != parent:
    os._exit(0)

import torch

leave = int(sys.argv[1]) * 2**20
blocks = []
for size in (4096, 256, 16, 2):
    while torch.cuda.mem_get_info(0)[0] - size * 2**20 >= leave:
        try:
            blocks.append(torch.empty(size * 2**20, dtype=torch.uint8, device="cuda"))
        except RuntimeError:
            break

print(f"left {torch.cuda.mem_get_info(0)[0] // 2**20} MiB", flush=True)
sys.stdin.read()
"""

# Above this, memory that nvidia-smi lists no process for is someone else's (a process
# it cannot see from a container, say): the GPU is not filled.
_UNLISTED_MIB = 1024


class GpuFiller:
    """A process of the test's own that takes the memory of GPU ``gpu`` until only
    ``leave_mib`` MiB are free, as another job on a shared machine does, and gives it
    all back when the block ends. It fails the test instead (``pytest.fail``) when a
    process that is not this suite's is on that GPU, or holds memory there that
    nvidia-smi lists no process for: filling the GPU would starve someone's work.
    """

    def __init__(self, gpu: int, *, leave_mib: int) -> None:
        self.gpu = gpu
        self.leave_mib = leave_mib
        self.process = None
        self.left_mib = None

    def _refuse_anothers_gpu(self) -> None:
        apps = [(pid, mib) for pid, gpu, mib in compute_apps() if gpu == self.gpu]
        ours = the_suites_processes()
        others = [f"{pid} ({mib} MiB)" for pid, mib in apps if pid not in ours]

        if others:
            pytest.fail(
                f"GPU {self.gpu} is not filled: processes that are not this suite's "
                f"are on it ({', '.join(others)}), whose work would run out of memory"
            )

        unlisted = gpu_memory_used(self.gpu) - sum(mib for _, mib in apps)

        if unlisted > _UNLISTED_MIB:
            pytest.fail(
                f"GPU {self.gpu} is not filled: {unlisted} MiB of it are held by "
                "processes nvidia-smi does not list (in a container it cannot see "
                "them), whose work would run out of memory"
            )

    def __enter__(self) -> "GpuFiller":
        self._refuse_anothers_gpu()
        env = dict(
            os.environ,
            CUDA_VISIBLE_DEVICES=_visible_device(self.gpu),
            PYTORCH_NO_CUDA_MEMORY_CACHING="1",  # each block its own, to the MiB
        )
        self.process = subprocess.Popen(
            [sys.executable, "-c", _FILLER, str(self.leave_mib)],
            env=env,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        )
        said = self.process.stdout.readline().strip()

        if not said.startswith("left "):
            self.__exit__(None, None, None)
            raise RuntimeError(f"GPU {self.gpu} could not be filled: {said!r}")

        self.left_mib = int(said.split()[1])

        return self

    def __exit__(self, *exc) -> None:
        process, self.process = self.process, None

        if process is None:
            return

        process.stdin.close()
        try:
            process.wait(timeout=30)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
        process.stdout.close()
        wait_until(
            lambda: not on_the_gpus({process.pid}),
            60,
            f"the filler of GPU {self.gpu} has given its memory back",
        )


# ---------------------------------------------------------------------------
# ``cryodrgn dashboard`` on the GPUs, in a process of its own
# ---------------------------------------------------------------------------

# ``python -c _DASHBOARD <run> <its other arguments>``: the command a user types.
_DASHBOARD = """
import sys

from cryodrgn.command_line import main_commands

sys.argv[1:] = ["dashboard", *sys.argv[1:]]
main_commands()
"""

# The last word of a decode worker's command line (``decode_workers._Worker._start``),
# which its GPU's number comes two words before.
_DECODE_WORKER = b"cryodrgn-decode-worker"


class Dashboard(StandInDashboard):
    """``cryodrgn dashboard <run>`` as a user starts it in a terminal, in a process and
    a session of its own, decoding on this machine's GPUs (``options``: more of its
    command line). Its temporary folders are made in ``tmp_dir``, and it draws with the
    ChimeraX the test's environment names (the fake). As ``StandInDashboard``: its
    replies, what it printed, and the processes it started, killed on the way out.
    """

    TOKEN = "gpu-suite"

    def __init__(self, run: str, *, tmp_dir: str, options=()) -> None:
        with socket.socket() as probe:
            probe.bind(("127.0.0.1", 0))
            self.port = probe.getsockname()[1]
        env = dict(os.environ, TMPDIR=str(tmp_dir), CRYODRGN_DASHBOARD_TOKEN=self.TOKEN)
        # This checkout, not a cryodrgn installed in the environment.
        path = (ROOT, env.get("PYTHONPATH"))
        env["PYTHONPATH"] = os.pathsep.join(p for p in path if p)
        argv = [sys.executable, "-c", _DASHBOARD, run]
        argv += ["--no-browser", "--port", str(self.port), *options]
        self.process = subprocess.Popen(
            argv,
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

    def decode_workers(self) -> dict:
        """Its decode workers that run now: the process of each GPU's."""
        workers = {}
        for pid in family(self.process.pid):
            try:
                with open(f"/proc/{pid}/cmdline", "rb") as fh:
                    argv = fh.read().split(b"\0")
            except OSError:  # it ended meanwhile
                continue

            if _DECODE_WORKER in argv:
                workers[int(argv[argv.index(_DECODE_WORKER) - 2])] = pid

        return workers


# ---------------------------------------------------------------------------
# A run whose decodes need more of a GPU
# ---------------------------------------------------------------------------


def classic_run(src: str, dst: str, *, box: int, device: int) -> str:
    """The run ``src`` at ``dst``, with a decoder of its own model but of a box of
    ``box`` (``lattice_args.D``) and random weights, and the volumes of its k-means
    folder made again of it by ``analysis.gen_volumes`` on GPU ``device``, as analyze
    makes them (the pixel size of the source's).
    """
    import yaml

    from cryodrgn import analysis, models
    from cryodrgn.mrcfile import MRCHeader

    epoch = DASHBOARD_ANALYZE_EPOCH
    weights = [n for n in os.listdir(src) if n.startswith("weights")]
    run = linked_run(src, dst, without=(*weights, "config.yaml", ANALYZE))
    with open(os.path.join(src, "config.yaml")) as fh:
        configs = yaml.safe_load(fh)
    configs["lattice_args"]["D"] = box + 1
    config = os.path.join(run, "config.yaml")
    with open(config, "w") as fh:
        yaml.safe_dump(configs, fh)

    torch.manual_seed(0)
    model, _ = models.HetOnlyVAE.load(config)
    checkpoint = os.path.join(run, f"weights.{epoch}.pkl")
    torch.save({"model_state_dict": model.state_dict(), "epoch": epoch}, checkpoint)

    kmeans = next(
        n
        for n in sorted(os.listdir(os.path.join(src, ANALYZE)))
        if n.startswith("kmeans")
    )
    there, here = os.path.join(src, ANALYZE, kmeans), os.path.join(run, ANALYZE)
    linked_run(os.path.join(src, ANALYZE), here, without=(kmeans,))
    made = sorted(n for n in os.listdir(there) if n.startswith("vol_"))
    here = linked_run(there, os.path.join(here, kmeans), without=made)
    apix = MRCHeader.parse(os.path.join(there, made[0])).apix
    analysis.gen_volumes(
        checkpoint,
        config,
        os.path.join(here, "z_values.txt"),
        here,
        device=device,
        Apix=apix,
    )
    torch.cuda.empty_cache()

    return run


def rms_gap(volume: np.ndarray, made: np.ndarray) -> float:
    """How far a volume is from the one analyze made of its point: the root mean square
    of their difference relative to that of analyze's (as the dashboard measures it
    when it works out analyze's options).
    """
    made = made.astype(np.float64)
    scale = float(np.sqrt(np.mean(made**2))) or 1.0

    return float(np.sqrt(np.mean((volume.astype(np.float64) - made) ** 2))) / scale
