"""Calls that the tests of the decode workers send them in place of decodes: functions
of a module, which a worker imports by name. The module imports little, so that a worker
starts quickly.
"""

import os
import sys
import time


class Picky(Exception):
    """An error whose arguments are not its message: it cannot be made again from its
    pickle, as some libraries' errors cannot.
    """

    def __init__(self, what: str, why: str) -> None:
        super().__init__(f"{what}: {why}")


ERRORS = {
    "ValueError": ValueError,
    "RuntimeError": RuntimeError,
    "Picky": Picky,
    "SystemExit": SystemExit,
}


def facts(names=()) -> dict:
    """What the worker it runs in is: its process, GPU, threads, the variables
    ``names`` of its environment, and whether the server's main script was run in it.
    """
    import torch

    from cryodrgn.dashboard.decode_workers import worker_gpu

    started_with = None

    if os.path.isfile("/proc/self/environ"):  # the environment it was started with
        with open("/proc/self/environ", "rb") as fh:
            pairs = (item.split(b"=", 1) for item in fh.read().split(b"\0") if item)
            started_with = {k.decode(): v.decode() for k, v in pairs}

    return {
        "pid": os.getpid(),
        "gpu": worker_gpu(),
        "torch threads": torch.get_num_threads(),
        "environment": {name: os.environ.get(name) for name in names},
        "started with": started_with,
        "main script": getattr(sys.modules["__main__"], "__file__", None),
        "own session": os.getsid(0) == os.getpid(),
    }


def module_file(name: str) -> str:
    """The file that the worker it runs in imports the module ``name`` from."""
    import importlib

    return importlib.import_module(name).__file__


def writes_z_values(path: str) -> dict:
    """Write a z file as a decode does (``np.savetxt``, which looks up the folder it
    runs in) and read it back: the GPU of the worker it runs in, and what was read.
    """
    import numpy as np

    from cryodrgn.dashboard.decode_workers import worker_gpu

    np.savetxt(path, [[1.0, 2.0]])

    return {"gpu": worker_gpu(), "read back": np.loadtxt(path, ndmin=2).tolist()}


def fails_with(kind: str, args: tuple, *_decode, **_options):
    """Raise the error ``ERRORS[kind](*args)``, made here: also as a stand-in for a
    decode (``_decode_z_values_worker``), whose arguments it takes and leaves.
    """
    raise ERRORS[kind](*args)


def gives_back_a_lock():
    import threading

    return threading.Lock()


class Held:
    """What a failed call held in its frame, as a decode holds its tensors."""


_LAST_HELD = []  # a weak reference to what the last call of fails_holding held


def fails_holding() -> None:
    """Fail while a local variable holds an object, as a decode that ran out of memory
    holds its tensors.
    """
    import weakref

    held = Held()
    _LAST_HELD[:] = [weakref.ref(held)]
    raise RuntimeError("out of memory, as a decode can run out")


def what_the_last_failure_held_lives() -> bool:
    """Whether what the last ``fails_holding`` held lives on in this worker."""
    import gc

    gc.collect()

    return bool(_LAST_HELD) and _LAST_HELD[0]() is not None


def dies_of(signum: int) -> None:
    os.kill(os.getpid(), signum)


def leaves_cuda_unusable(message: str) -> None:
    """Fail as a CUDA error that leaves CUDA unusable for the rest of the process does
    (an illegal memory access): the worker's check after the call says so.
    """
    from cryodrgn.dashboard import decode_workers

    decode_workers._gpu_usable = lambda: False

    raise RuntimeError(message)


def held(brake: str) -> tuple:
    """Wait at the brake ``brake`` until the test lets it through: its process, and
    when it came to the brake and when it left.
    """
    from tests.dashboard.stand_ins import _at_the_brake

    came = time.monotonic()
    _at_the_brake(brake, cap_s=60.0)

    return os.getpid(), came, time.monotonic()


def now() -> tuple:
    """Its process, and when it ran."""
    return os.getpid(), time.monotonic()


def gets_ready_at(brake: str, drgnai: bool) -> None:
    """Stand-in for ``particle_explorer._ready_to_decode``, whose argument it takes and
    leaves: wait at the brake ``brake`` until the test lets it through.
    """
    held(brake)


def marks(path: str) -> None:
    """Add a mark to the file ``path``, which counts the calls."""
    with open(path, "a") as fh:
        fh.write(".")


def opens(path: str) -> str:
    """Open the file ``path`` and read it: of a FIFO with no writer, the open never
    returns, as one held by a security agent's check does not.
    """
    with open(path) as fh:
        return fh.read()


def modules() -> list:
    """The modules imported in the worker it runs in."""
    return sorted(sys.modules)


def imported_through_a_path_hook(entry: str, folder: str, name: str) -> str:
    """Where the process it runs in imports the module ``name`` from, through a path
    hook that answers the ``sys.path`` entry ``entry`` (a name of no folder) with the
    folder ``folder``, and no other entry: as the hook of an editable install of
    setuptools answers its own entry, which each Python puts on ``sys.path`` with the
    hook as it starts. The module's file, or the import's error.
    """
    import importlib
    import importlib.machinery

    def hook(path: str):
        if path != entry:
            raise ImportError(f"only {entry} is answered here")

        loaders = (importlib.machinery.SourceFileLoader, [".py"])

        return importlib.machinery.FileFinder(folder, loaders)

    sys.path_hooks.append(hook)
    sys.path_importer_cache.pop(entry, None)  # looked up before the hook was there
    try:
        return importlib.import_module(name).__file__
    except ImportError as err:
        return f"{type(err).__name__}: {err}"
