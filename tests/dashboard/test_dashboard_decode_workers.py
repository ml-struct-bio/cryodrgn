"""The decode workers (``cryodrgn.dashboard.decode_workers``): every decode of the
dashboard runs in a process of its own GPU, never in the server's.

What no page shows: which process decoded what, which workers a page starts as it
opens, in which order two pages' decodes are served, what a failure or a worker that
dies does to the other decodes, what comes back of an error, how soon a stopped
dashboard ends and what it leaves, and what reaches its terminal. A dashboard run again
in the process that ran it, or made there with ``create_app`` once it returned (its
decodes and drawings answered). The stand-in GPUs of ``stand_in_gpu`` decode in real
worker processes, on the CPU; the tests of the workers themselves send them the calls
of ``tests/dashboard/worker_calls.py``.

What it needs of the folders it works in. The folder it was started in (removed before
or after a worker started; paths, ``PATH`` and ``sys.path`` entries named relative to
it; a checkout that ``python -c`` found by it; the ``sys.path`` entry of an editable
install, which names no folder, and that of a folder not made yet, which names none of
the root's). Its temporary folder (removed under a live worker, and while ``cryodrgn
dashboard`` serves, after a decode and a drawing in each of its render processes). The
folder workers start in (``decode_workers.FOLDER``, holding a ``select.py``).
"""

import logging
import operator
import os
import pickle
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from functools import partial

import pytest
import torch

import cryodrgn
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import (
    chimerax_animation,
    decode_workers,
    particle_explorer,
    tempdirs,
)
from cryodrgn.dashboard.app import create_app
from cryodrgn.dashboard.chimerax_animation import RENDER_POOL_SIZE
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.decode_workers import DecodeWorkerError, DecodeWorkers
from cryodrgn.dashboard.tempdirs import session_root
from tests.dashboard import worker_calls
from tests.dashboard.stand_ins import (
    HOLD_DECODES,
    MARK_DECODES,
    THREAD_VARIABLES,
    FakeChimeraX,
    StandInDashboard,
    decode_marks,
    fake_chimerax,
    family,
    stand_in_gpu,
    still_running,
)
from tests.dashboard.volumes_support import (
    ANALYZE,
    CATALOG,
    EXPLORER,
    TRAJECTORY,
    Brake,
    drgnai_run,
    linked_run,
    run_with_landscape,
    starting_workers,
    until_workers_ready,
)

pytestmark = pytest.mark.dashboard

REPOSITORY = os.path.dirname(os.path.dirname(os.path.abspath(cryodrgn.__file__)))

SLICES = "/api/volume_viewer/decode"
PATH = {"x": "PC1", "y": "PC2", "mode": "direct", "anchor_indices": [5, 9, 20, 31]}
# A path of seven points for the viewers, as the trajectory creator's Generate asks for
# it: on two GPUs, four points are decoded on the first and three on the second.
GENERATE = dict(PATH, n_points=1, render_backend="vtk", omit_volume_transfer=True)
# The packages of which a decode imports modules: a worker started ahead of its first
# decode has imported them all (torch imports more of its own as it decodes: those are
# small).
DECODE_PACKAGES = {
    "cryodrgn",
    "matplotlib",
    "nbformat",
    "pandas",
    "scipy",
    "seaborn",
    "sklearn",
}
REQUESTS = {
    "the explorer's grid": (EXPLORER, {"rows": [3, 7, 11], "mode": "static"}),
    "one particle": (EXPLORER, {"rows": [3], "mode": "static"}),
    "the slice viewer": (SLICES, {"row": 3}),
    "a path, for the viewers": (TRAJECTORY, GENERATE),
    "a path, decoded and drawn at once": (
        TRAJECTORY,
        dict(PATH, n_points=1, render_backend="chimerax"),
    ),
}

# What a dashboard is asked once the folder it was started in is gone: decodes, a
# drawing of several volumes at once (in its render processes), and what reads
# analyze's text files.
GONE = {
    "the slice viewer": (SLICES, {"row": 3}),
    "the explorer's grid": (EXPLORER, {"rows": [3, 7, 11], "mode": "static"}),
    "analyze's volumes, drawn": (
        CATALOG,
        {"ids": ["kmeans:0", "kmeans:1"], "chimerax_cpus": 2},
    ),
    "analyze's volumes": ("/api/volume_viewer/analyze_volumes", None),
    "the k-means centres as a path": (
        "/api/trajectory_kmeans_centers",
        {"x": "z0", "y": "z1", "mode": "direct"},
    ),
    "the volume landscape": ("/api/landscape_volpca/scatter", None),
}

# The entry that an editable install of setuptools (``pip install -e``) of a project
# with a namespace package puts on ``sys.path``: a name of no folder, which the
# install's path hook answers.
EDITABLE_ENTRY = "__editable__.a_project_of_the_users-1.0.finder.__path_hook__"
NAMESPACE = "a_namespace_of_the_users"


@pytest.fixture(scope="module")
def run_folder(dashboard_workdir, tmp_path_factory) -> str:
    """The fixture run as a folder of links of its own."""
    root = tmp_path_factory.mktemp("decode workers")

    return run_with_landscape(dashboard_workdir, str(root / "run"))


@pytest.fixture(scope="module")
def drgnai_folder(dashboard_workdir, tmp_path_factory) -> str:
    """The fixture run as a ``cryodrgn abinit`` (DRGN-AI) run: a small DRGN-AI decoder
    of random weights in place of its own.
    """
    params = {
        "resolution": 17,
        "z_dim": int(load_experiment(dashboard_workdir).z.shape[1]),
        "n_layers": 1,
        "hidden_dim": 8,
        "pe_type": "gaussian",
        "pe_dim": 4,
        "feat_sigma": 0.5,
        "domain": "hartley",
    }
    root = tmp_path_factory.mktemp("drgnai run")

    return drgnai_run(dashboard_workdir, str(root / "out"), params=params)


@pytest.fixture
def workers():
    """The dashboard's decode workers, none of them left from earlier tests (they keep
    the environment they started with) and none left after.
    """
    decode_workers.stop()
    yield decode_workers
    decode_workers.stop()


@pytest.fixture
def opened_again_after():
    """The decode workers and the render processes of this process, opened again after
    the test, for the tests that follow: a dashboard that the test serves to its end
    closes them, as ``run_server`` does as it returns.
    """
    yield
    decode_workers.reopen()
    chimerax_animation.reopen_render_workers()


@pytest.fixture
def temporary_folder_of_its_own(tmp_path, monkeypatch: pytest.MonkeyPatch) -> str:
    """The dashboard's temporary folder (``session_root``), made for the test in a
    temporary directory of its own, where the test may remove it: the folder this
    process had is only forgotten for the length of the test.
    """
    tmp = tmp_path / "tmp"
    tmp.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(tmp))
    monkeypatch.setattr(tempdirs, "_root", None)
    monkeypatch.setattr(tempdirs, "_root_pid", None)
    monkeypatch.setattr(tempdirs, "_removed_at_exit", False)

    return tempdirs.session_root()


def test_no_temporary_folder_is_made_once_the_dashboard_removed_its_own(
    temporary_folder_of_its_own,
):
    """As the dashboard exits it removes its folder; a request that still runs then (its
    decode was just ended) used to make a new one, which stayed: Ctrl-C while decoding
    left a ``cryodrgn_dashboard_*`` folder behind."""
    tmp = os.path.dirname(temporary_folder_of_its_own)
    tempdirs.make_tempdir("cryodrgn_trajectory_mrc_")
    tempdirs._remove_at_exit()
    with pytest.raises(tempdirs.DashboardStopping):
        tempdirs.make_tempdir("cryodrgn_trajectory_mrc_")
    assert os.listdir(tmp) == []


@pytest.fixture
def brake(tmp_path):
    """A ``Brake`` of the test's own, for the calls of ``worker_calls.held``."""
    held = Brake()
    held.attach(str(tmp_path / "brake"))
    yield held
    held.detach()


def post(app_client, url: str, **body):
    reply = app_client.post(url, json={"chimerax_cpus": 1, **body})

    return reply.status_code, reply.get_json()


def in_a_thread(fn, *args) -> tuple:
    """Run ``fn(*args)`` in a thread of its own: the thread, and a dict that gets the
    result (``"value"``) or the error (``"error"``).
    """
    out = {}

    def run():
        try:
            out["value"] = fn(*args)
        except BaseException as err:
            out["error"] = err

    thread = threading.Thread(target=run, daemon=True)
    thread.start()

    return thread, out


def until(condition, *, unless, seconds: float = 60.0):
    """``condition()`` once it holds, or once ``seconds`` have gone by, or once
    ``unless`` (a thread, or a process) has ended, which would mean that it never will.
    Between two looks it waits for that end, 50 ms at most.
    """
    ends = time.monotonic() + seconds
    while True:
        value = condition()

        if value or time.monotonic() > ends or _ended(unless, 0.05):
            return value or condition()


def _ended(actor, seconds: float) -> bool:
    if isinstance(actor, threading.Thread):
        actor.join(seconds)

        return not actor.is_alive()

    try:
        actor.wait(timeout=seconds)
    except subprocess.TimeoutExpired:
        return False

    return True


def held_in(folder: str) -> int:
    """How many decodes of the run in ``folder`` are held (``HOLD_DECODES``)."""
    return sum(name.startswith("held_") for name in os.listdir(folder))


# ---------------------------------------------------------------------------
# Server replies: every decode runs in a worker, and two pages share them
# ---------------------------------------------------------------------------


class TestEveryDecodeRunsInAWorker:
    """Each page that decodes, on one GPU and on two: the decode of analyze's point,
    from which the options of the run's decodes are worked out (afresh here), runs in
    the first GPU's worker, and each decode of volumes in the worker of a GPU it may
    use. None runs in the server, where the stand-in GPU refuses to decode.
    """

    @pytest.mark.parametrize("gpus", [1, 2], ids=["one GPU", "two GPUs"])
    @pytest.mark.parametrize("asked", list(REQUESTS))
    def test_no_decode_runs_in_the_server(
        self, run_folder, monkeypatch: pytest.MonkeyPatch, asked, gpus
    ):
        url, body = REQUESTS[asked]
        monkeypatch.setattr(particle_explorer, "_OPTIONS_OF_RUNS", {})
        with stand_in_gpu(run_folder, gpus=gpus) as gpu, fake_chimerax(gpu.zdim):
            with create_app(workdir=run_folder).test_client() as app_client:
                status, reply = post(app_client, url, **body)
            decoded = gpu.decodes()
        workers = decode_workers.pids()

        assert status == 200, reply
        assert {
            "the point's worker": [d["pid"] for d in decoded if d["what"] == "point"],
            "workers of the volumes": {
                d["pid"] for d in decoded if d["what"] == "volumes"
            }
            <= set(workers.values()),
            "GPUs of the volumes": {d["gpu"] for d in decoded if d["what"] == "volumes"}
            <= set(range(gpus)),
        } == {
            "the point's worker": [workers[0]],
            "workers of the volumes": True,
            "GPUs of the volumes": True,
        }


class TestWithoutAGpu:
    """A machine without CUDA, as every Mac: the pages that decode are refused, and no
    decode worker is started.
    """

    def test_every_decode_is_refused_and_no_worker_starts(
        self, run_folder, workers, monkeypatch: pytest.MonkeyPatch
    ):
        monkeypatch.setattr(particle_explorer, "torch_cuda_available", lambda: False)
        with create_app(workdir=run_folder).test_client() as app_client:
            statuses = [
                post(app_client, url, **body)[0] for url, body in REQUESTS.values()
            ]

        assert (statuses, workers.pids()) == ([400] * len(REQUESTS), {})


class TestTwoPagesAtOnce:
    """Two pages ask for decodes at once: each GPU's worker serves them one at a time,
    in the order they came.
    """

    def test_two_pages_decodes_on_one_gpu_are_served_in_the_order_they_came(
        self, dashboard_workdir, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """Page X decodes a run whose options are not known yet: the decode of
        analyze's point, on the GPU, is held. Page Y's run's options are known: its
        decode waits for the GPU, not for X's options. X's decode, asked for once X's
        point is decoded, comes after Y's.
        """
        runs = {
            "X": linked_run(dashboard_workdir, str(tmp_path / "x"), own=(ANALYZE,)),
            "Y": linked_run(dashboard_workdir, str(tmp_path / "y")),
        }
        apps = {name: create_app(workdir=folder) for name, folder in runs.items()}
        replies = {}

        def decode(name: str) -> None:
            with apps[name].test_client() as app_client:
                replies[name] = post(app_client, SLICES, row=3)[0]

        monkeypatch.setattr(particle_explorer, "_OPTIONS_OF_RUNS", {})
        with open(os.path.join(runs["X"], HOLD_DECODES), "w") as fh:
            fh.write("probe")
        with stand_in_gpu(runs["Y"]) as gpu:
            decode("Y")  # its options, worked out
            first = len(gpu.decodes())
            x = threading.Thread(target=decode, args=("X",))
            y = threading.Thread(target=decode, args=("Y",))
            x.start()
            try:
                until(lambda: held_in(runs["X"]), unless=x)
                y.start()
                queued = until(lambda: decode_workers.waiting()[0] == 1, unless=y)
            finally:
                os.remove(os.path.join(runs["X"], HOLD_DECODES))
                for thread in (x, y):
                    if thread.ident is not None:  # started
                        thread.join(60)
            decoded = [
                os.path.basename(d["run"]).upper()
                for d in gpu.decodes()[first:]
                if d["what"] == "volumes"
            ]

        assert {
            "replies": replies,
            "Y's decode waits for the GPU": queued,
            "decoded, in order": decoded,
        } == {
            "replies": {"X": 200, "Y": 200},
            "Y's decode waits for the GPU": True,
            "decoded, in order": ["Y", "X"],
        }


class TestAPageThatDecodesOpens:
    """The trajectory creator, and the explorer when it shows volumes, start the decode
    worker of each GPU as they open, in the background, and have it import what a
    decode imports: the page's first decode then waits for none. A page that cannot
    decode, or never does, starts none.
    """

    @pytest.mark.parametrize("gpus", [1, 2], ids=["one GPU", "two GPUs"])
    @pytest.mark.parametrize("page", ["/trajectory", "/explorer"])
    def test_it_is_answered_while_each_gpus_worker_gets_ready_for_its_first_decode(
        self, run_folder, workers, brake, monkeypatch: pytest.MonkeyPatch, page, gpus
    ):
        """Each worker is held as it gets ready: the page is answered meanwhile. Its
        first decode, a path shared out between the GPUs, runs in those workers.
        """
        gets_ready = partial(worker_calls.gets_ready_at, brake.path)
        monkeypatch.setattr(particle_explorer, "_ready_to_decode", gets_ready)
        with stand_in_gpu(run_folder, gpus=gpus) as gpu:
            with create_app(workdir=run_folder).test_client() as app_client:
                status = app_client.get(page).status_code
                getting_ready = len(starting_workers())
                brake.arrived(gpus)
                ready = workers.pids()
                brake.let_through(gpus)
                until_workers_ready()
                first = post(app_client, TRAJECTORY, **GENERATE)[0]
            decoders = {d["pid"] for d in gpu.decodes() if d["what"] == "volumes"}

        assert {
            "page": status,
            "workers getting ready as it is answered": getting_ready,
            "workers ready": sorted(ready),
            "its first decode": first,
            "decoded in those workers": decoders == set(ready.values()),
            "the same workers after": workers.pids() == ready,
        } == {
            "page": 200,
            "workers getting ready as it is answered": gpus,
            "workers ready": list(range(gpus)),
            "its first decode": 200,
            "decoded in those workers": True,
            "the same workers after": True,
        }

    @pytest.mark.parametrize("page", ["/trajectory", "/explorer"])
    def test_without_a_gpu_it_starts_no_worker(
        self, run_folder, workers, monkeypatch: pytest.MonkeyPatch, page
    ):
        monkeypatch.setattr(particle_explorer, "torch_cuda_available", lambda: False)
        with create_app(workdir=run_folder).test_client() as app_client:
            status = app_client.get(page).status_code
        until_workers_ready()

        assert (status, workers.pids()) == (200, {})

    @pytest.mark.parametrize("page", ["/", "/latent-3d", "/pairplot"])
    def test_a_page_that_never_decodes_starts_no_worker(
        self, run_folder, workers, page
    ):
        with stand_in_gpu(run_folder, gpus=2):
            with create_app(workdir=run_folder).test_client() as app_client:
                status = app_client.get(page).status_code
        until_workers_ready()

        assert (status, workers.pids()) == (200, {})


# ---------------------------------------------------------------------------
# Server replies: failures
# ---------------------------------------------------------------------------


class TestFailures:
    """A decode that fails, or a worker that dies, fails the request it was for and no
    other: the workers go on, or a new one takes over.
    """

    @pytest.mark.parametrize(
        "kind, args, failed",
        [
            ("ValueError", ("no such volume",), (400, {"error": "no such volume"})),
            (
                "Picky",
                ("decode", "a reason"),
                (500, {"error": "Picky: decode: a reason"}),
            ),
            ("SystemExit", (2,), (500, {"error": "SystemExit: 2"})),
        ],
        ids=["a ValueError", "an error that cannot be made again", "SystemExit"],
    )
    def test_a_decodes_error_fails_its_request_and_the_worker_goes_on(
        self, run_folder, kind, args, failed
    ):
        """A ValueError (the request's own mistake) answers 400 with its words. An error
        the server cannot raise as it is (one that cannot be made again from its pickle,
        or a SystemExit, which is no Exception) comes back as a RuntimeError that names
        its type, and answers 500.
        """
        with stand_in_gpu(run_folder):
            with create_app(workdir=run_folder).test_client() as app_client:
                worked = post(app_client, SLICES, row=3)[0]
                before = decode_workers.pids()
                with pytest.MonkeyPatch.context() as mp:
                    fails = partial(worker_calls.fails_with, kind, args)
                    mp.setattr(particle_explorer, "_decode_z_values_worker", fails)
                    reply = post(app_client, SLICES, row=3)
        after = decode_workers.pids()

        assert (worked, reply, after) == (200, failed, before)

    def test_a_worker_killed_while_it_decodes_fails_that_decode_only(
        self, dashboard_workdir, tmp_path
    ):
        """Page A's second share is held on GPU 1, and page B's second share waits for
        it there: the worker of GPU 1 is killed (as the system does when it runs out of
        memory). A fails, saying so; B is decoded, by a new worker of GPU 1.
        """
        runs = [linked_run(dashboard_workdir, str(tmp_path / n)) for n in "ab"]
        with open(os.path.join(runs[0], HOLD_DECODES), "w") as fh:
            fh.write("1")
        apps = [create_app(workdir=run) for run in runs]
        replies = {}

        def decode(i: int) -> None:
            with apps[i].test_client() as app_client:
                body = dict(GENERATE, decode_job_id=f"page-{i}")
                replies[i] = post(app_client, TRAJECTORY, **body)

        with stand_in_gpu(runs[1], gpus=2):
            first = threading.Thread(target=decode, args=(0,))
            second = threading.Thread(target=decode, args=(1,))
            first.start()
            try:
                until(lambda: held_in(runs[0]), unless=first)
                second.start()
                until(lambda: decode_workers.waiting()[1] == 1, unless=second)
                before = decode_workers.pids()
                os.kill(before[1], signal.SIGKILL)
                first.join(60)
                second.join(60)
            finally:
                os.remove(os.path.join(runs[0], HOLD_DECODES))
        after = decode_workers.pids()

        assert replies[0] == (
            500,
            {
                "error": "The decode worker of GPU 1 ended before it answered: it was "
                "killed (SIGKILL), most often as the machine ran out of memory; the "
                "next decode starts a new one."
            },
        )
        assert replies[1][0] == 200
        assert (after[0], after[1] != before[1]) == (before[0], True)

    def test_a_worker_that_died_between_decodes_is_replaced_without_a_failure(
        self, run_folder
    ):
        """Killed while it waits for work, and before anyone could notice: the next
        decode is handed to a new worker.
        """
        with stand_in_gpu(run_folder):
            with create_app(workdir=run_folder).test_client() as app_client:
                statuses = [post(app_client, SLICES, row=3)[0]]
                dead = decode_workers.pids()[0]
                os.kill(dead, signal.SIGKILL)
                statuses.append(post(app_client, SLICES, row=3)[0])
        new = decode_workers.pids().get(0)

        assert (statuses, new not in (dead, None)) == ([200, 200], True)

    def test_a_share_whose_request_failed_writes_nothing_and_leaves_no_folder(
        self, run_folder, dashboard_workdir, tmp_path
    ):
        """A path decoded and drawn at once on two GPUs: the second GPU's share is held,
        under way, when ChimeraX fails on the volumes of the first GPU, which wait until
        then. The request is answered at once, and its folder removed: the share, let
        go, stops at its next read of the folder and writes nothing.
        """
        run = linked_run(dashboard_workdir, str(tmp_path / "run"))
        with open(os.path.join(run, HOLD_DECODES), "w") as fh:
            fh.write("1")
        body = dict(PATH, n_points=1, render_backend="chimerax", chimerax_cpus=1)
        before = set(os.listdir(session_root()))
        with stand_in_gpu(run, gpus=2) as gpu, fake_chimerax(gpu.zdim, opengl=False):
            brake = gpu.hold = Brake()  # the first GPU's volumes wait at it
            app_client = create_app(workdir=run).test_client()
            asked = in_a_thread(lambda: post(app_client, TRAJECTORY, **body)[0])
            try:
                held = until(lambda: held_in(run), unless=asked[0])
                brake.let_through(100)  # ChimeraX then fails on them
                asked[0].join(60)
                answered_while_held = not asked[0].is_alive()
            finally:
                gpu.hold = None
                os.remove(os.path.join(run, HOLD_DECODES))
            # After the share: each GPU's calls are served in the order they came.
            decode_workers.call(1, os.getpid)
            decoded = [d["gpu"] for d in gpu.decodes() if d["what"] == "volumes"]
        left = set(os.listdir(session_root())) - before

        assert {
            "shares held": held,
            "answered while the share is held": answered_while_held,
            "status": asked[1].get("value"),
            "shares decoded": sorted(decoded),
            "folders left": left,
        } == {
            "shares held": 1,
            "answered while the share is held": True,
            "status": 500,
            "shares decoded": [0],
            "folders left": set(),
        }

    @pytest.mark.parametrize("shared", [False, True], ids=["whole", "share"])
    def test_a_decode_that_starts_after_its_folder_is_gone_does_nothing(
        self, run_folder, tmp_path, shared
    ):
        """A request that fails removes its folder: a decode of it that starts in its
        worker after that, whole or a share of one on several GPUs, decodes nothing and
        makes no folder again.
        """
        exp = load_experiment(run_folder)
        run = particle_explorer.DecodeRun(
            exp.workdir, int(exp.epoch), int(exp.z.shape[1]), exp.train_configs
        )
        gone = str(tmp_path / "removed with its request")
        with stand_in_gpu(run_folder) as gpu:
            done = decode_workers.call(
                0,
                particle_explorer._decode_in_a_worker,
                particle_explorer._decode_z_values_worker,  # the stand-in GPU's
                run,
                exp.z[[3, 7]],
                gone,
                1,
                shared,
            )
            decoded = gpu.decodes()

        assert (done, decoded, os.path.exists(gone)) == (None, [], False)


# ---------------------------------------------------------------------------
# The workers themselves
# ---------------------------------------------------------------------------


class TestWhatAWorkerIs:
    """A decode worker, as the dashboard starts it."""

    @pytest.mark.parametrize(
        "server_sees, worker_sees",
        [(None, "1"), ("", ""), ("7,3", "3")],
        ids=["all GPUs", "no GPU", "two GPUs named"],
    )
    def test_a_worker_sees_its_gpu_alone_and_runs_on_four_threads(
        self, workers, monkeypatch: pytest.MonkeyPatch, server_sees, worker_sees
    ):
        """The worker of GPU 1 sees the second of the GPUs the server sees, as its
        device 0, from the moment its Python starts; its thread pools have 4 threads
        (on a quota of 32 CPUs of 64); it runs none of the server's main script, and
        Ctrl-C in the server's terminal does not reach it.
        """
        if server_sees is None:
            monkeypatch.delenv("CUDA_VISIBLE_DEVICES", raising=False)
        else:
            monkeypatch.setenv("CUDA_VISIBLE_DEVICES", server_sees)

        names = ("CUDA_VISIBLE_DEVICES",) + THREAD_VARIABLES
        facts = workers.call(1, worker_calls.facts, names)
        set_at_start = {
            name: (facts["started with"] or facts["environment"]).get(name)
            for name in facts["environment"]
        }

        assert (
            set_at_start
            == facts["environment"]
            == {
                "CUDA_VISIBLE_DEVICES": worker_sees,
                **{name: "4" for name in THREAD_VARIABLES},
            }
        )
        assert (facts["gpu"], facts["torch threads"]) == (1, 4)
        assert (facts["main script"], facts["own session"]) == (None, True)
        assert workers.pids() == {1: facts["pid"]} and facts["pid"] != os.getpid()

    def test_a_worker_runs_no_file_of_the_folder_it_starts_in(
        self, workers, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """``python -c`` puts the folder it starts in first on its ``sys.path``, where a
        select.py (a usual name for a script that selects particles) would be imported
        in place of the standard library's before the worker takes the server's
        ``sys.path``. Here workers start in a folder of the test's that holds one
        (``decode_workers.FOLDER``; the dashboard's is the root of the file system,
        where no user writes): the worker uses the standard library's select, and never
        runs that file.
        """
        ran = tmp_path / "select.py ran"
        (tmp_path / "select.py").write_text(
            f"open({str(ran)!r}, 'w').close()\n"
            "raise ImportError('the select.py of the folder the worker starts in')\n"
        )
        monkeypatch.setattr(decode_workers, "FOLDER", str(tmp_path))
        facts = workers.call(0, worker_calls.facts)

        assert (facts["gpu"], ran.exists()) == (0, False)

    @pytest.mark.parametrize(
        "started_before", [False, True], ids=["started after", "started before"]
    )
    def test_a_worker_decodes_once_the_folder_the_dashboard_runs_in_is_gone(
        self, workers, tmp_path, monkeypatch: pytest.MonkeyPatch, started_before
    ):
        """The dashboard runs from a notebook (``''`` on its ``sys.path``) in a folder
        that is then removed. Its worker started before (a page that decodes starts it
        as it opens), or starts after (a torch built with Intel's MKL cannot be imported
        in a folder that is gone): either way it writes and reads the z file of a decode
        (numpy's text files look up the folder they are read in).
        """
        folder = tmp_path / "started here"
        folder.mkdir()
        monkeypatch.chdir(folder)
        monkeypatch.setattr(sys, "path", ["", *sys.path])

        if started_before:
            workers.call(0, worker_calls.facts)

        folder.rmdir()
        written = workers.call(0, worker_calls.writes_z_values, str(tmp_path / "z.txt"))

        assert written == {"gpu": 0, "read back": [[1.0, 2.0]]}

    def test_a_worker_alive_when_the_temporary_folder_is_removed_still_decodes(
        self, workers, temporary_folder_of_its_own, tmp_path
    ):
        """A cleaner of /tmp removes the dashboard's temporary folder while a worker
        lives (it removes folders left unused for days, and a worker that is called
        lives on): the worker still writes and reads the z file of a decode.
        """
        workers.call(0, worker_calls.facts)
        shutil.rmtree(temporary_folder_of_its_own)
        written = workers.call(0, worker_calls.writes_z_values, str(tmp_path / "z.txt"))

        assert written == {"gpu": 0, "read back": [[1.0, 2.0]]}

    def test_a_worker_imports_code_from_a_folder_on_sys_path_by_a_relative_name(
        self, workers, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """A notebook puts the folder of its code on ``sys.path`` by a name relative to
        the folder it runs in (``src``), and makes the dashboard there (``create_app``,
        which does not move): its worker, which starts in another folder, imports that
        code from that folder.
        """
        (tmp_path / "src").mkdir()
        (tmp_path / "src" / "code_of_the_notebook.py").write_text("")
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(sys, "path", ["src", *sys.path])
        imported = workers.call(0, worker_calls.module_file, "code_of_the_notebook")

        assert imported == os.path.join(os.getcwd(), "src", "code_of_the_notebook.py")

    def test_a_worker_runs_the_code_of_a_checkout_the_server_found_by_its_folder(
        self, workers, monkeypatch: pytest.MonkeyPatch
    ):
        """``python -c`` started in a checkout of cryodrgn finds it by the folder it
        runs in (``''`` first on its ``sys.path``), and runs the dashboard, which moves
        out of that folder as ``cryodrgn dashboard`` does: its worker still runs the
        checkout's cryodrgn, not one installed in the environment.
        """
        monkeypatch.chdir(REPOSITORY)
        checkout = os.path.realpath(REPOSITORY)
        others = [
            path for path in sys.path if path and os.path.realpath(path) != checkout
        ]
        monkeypatch.setattr(sys, "path", ["", *others])
        monkeypatch.setenv("PATH", os.environ["PATH"])
        monkeypatch.delenv("CHIMERAX_PATH", raising=False)
        dash_app._work_in_a_folder_that_stays(os.getcwd())
        imported = workers.call(0, worker_calls.module_file, "cryodrgn")

        assert os.path.realpath(imported) == os.path.realpath(cryodrgn.__file__)

    def test_a_namespace_package_of_an_editable_install_is_imported_after_the_move(
        self, workers, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """An editable install of a project of the user's puts on ``sys.path`` a name of
        no folder (``EDITABLE_ENTRY``), which the install's path hook answers as it is,
        for a namespace package of the project. The dashboard moves out of the folder
        it was started in, as ``cryodrgn dashboard`` does: it still imports that
        package, and so does its worker, in which the install's hook runs too.
        """
        project, folder = tmp_path / "project", tmp_path / "started here"
        (project / NAMESPACE).mkdir(parents=True)
        (project / NAMESPACE / "code_of_the_project.py").write_text("")
        folder.mkdir()
        monkeypatch.chdir(folder)
        monkeypatch.setattr(sys, "path", [*sys.path, EDITABLE_ENTRY])
        monkeypatch.setattr(sys, "path_hooks", list(sys.path_hooks))
        monkeypatch.setattr(sys, "path_importer_cache", dict(sys.path_importer_cache))
        monkeypatch.setenv("PATH", os.environ["PATH"])
        monkeypatch.delenv("CHIMERAX_PATH", raising=False)
        dash_app._work_in_a_folder_that_stays(os.getcwd())
        asked = (EDITABLE_ENTRY, str(project), f"{NAMESPACE}.code_of_the_project")
        try:
            imported = {
                "the dashboard": worker_calls.imported_through_a_path_hook(*asked),
                "its worker": workers.call(
                    0, worker_calls.imported_through_a_path_hook, *asked
                ),
            }
        finally:
            for name in [m for m in sys.modules if m.split(".")[0] == NAMESPACE]:
                del sys.modules[name]
        module = str(project / NAMESPACE / "code_of_the_project.py")

        assert imported == {"the dashboard": module, "its worker": module}

    def test_an_entry_of_a_folder_not_made_yet_names_none_of_the_roots_after_the_move(
        self, workers, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """A program put on ``sys.path`` a folder of its own that it has not made yet
        (``tmp``). Once the dashboard moved to the root of the file system (here a
        stand-in), that entry still names the program's folder, not the root's
        ``tmp``, where any user of the machine may write: a module there is imported
        neither by the dashboard nor by its worker.
        """
        root, folder = tmp_path / "root", tmp_path / "started here"
        (root / "tmp").mkdir(parents=True)
        (root / "tmp" / "planted_in_the_roots_tmp.py").write_text("")
        folder.mkdir()
        monkeypatch.setattr(decode_workers, "FOLDER", str(root))
        monkeypatch.chdir(folder)
        monkeypatch.setattr(sys, "path", [*sys.path, "tmp"])
        monkeypatch.setattr(sys, "path_importer_cache", dict(sys.path_importer_cache))
        monkeypatch.setenv("PATH", os.environ["PATH"])
        monkeypatch.delenv("CHIMERAX_PATH", raising=False)
        dash_app._work_in_a_folder_that_stays(os.getcwd())
        imported = {}
        for name, importing in (
            ("the dashboard", worker_calls.module_file),
            ("its worker", partial(workers.call, 0, worker_calls.module_file)),
        ):
            try:
                imported[name] = importing("planted_in_the_roots_tmp")
            except ModuleNotFoundError as err:
                imported[name] = str(err)
            finally:
                sys.modules.pop("planted_in_the_roots_tmp", None)
        missing = "No module named 'planted_in_the_roots_tmp'"

        assert imported == {"the dashboard": missing, "its worker": missing}


class TestWhatAWorkerAnswers:
    """What comes back of a call, and what becomes of the worker."""

    def test_an_error_comes_back_as_itself_and_the_worker_goes_on(self, workers):
        pid = workers.call(0, worker_calls.facts)["pid"]
        with pytest.raises(ValueError, match="^no such row$") as raised:
            workers.call(0, worker_calls.fails_with, "ValueError", ("no such row",))
        # Where it failed in the worker is the cause, for the server's log.
        assert isinstance(raised.value.__cause__, decode_workers.WorkerTraceback)
        assert "in fails_with" in str(raised.value.__cause__)
        with pytest.raises(RuntimeError, match="cannot pickle '_thread.lock'"):
            workers.call(0, worker_calls.gives_back_a_lock)
        cannot_send = (AttributeError, pickle.PicklingError)  # PicklingError from 3.14
        with pytest.raises(cannot_send, match="local object"):
            workers.call(0, lambda: None)  # cannot be sent: nothing reaches the worker
        assert workers.call(0, worker_calls.facts)["pid"] == pid

    def test_a_failed_call_lets_go_of_what_it_held_when_it_ends(self, workers):
        """What a call that fails held (a decode's tensors on its GPU, which would
        otherwise keep the GPU's memory) is freed as the call ends, not when the next
        call comes: its error goes back without its frames.
        """
        with pytest.raises(RuntimeError, match="out of memory"):
            workers.call(0, worker_calls.fails_holding)

        assert workers.call(0, worker_calls.what_the_last_failure_held_lives) is False

    def test_a_tensor_crosses_in_a_call_in_its_result_and_in_its_error(self, workers):
        """Calls and answers are pickled as files are, as the worker checks an error it
        sends back (``_portable``): a tensor crosses by value, whichever way it goes.
        """
        sent = torch.arange(4.0)
        back = workers.call(0, operator.neg, sent)
        with pytest.raises(ValueError) as raised:
            workers.call(0, worker_calls.fails_with, "ValueError", ("a reason", sent))

        assert (back.tolist(), raised.value.args[1].tolist()) == (
            [-0.0, -1.0, -2.0, -3.0],
            [0.0, 1.0, 2.0, 3.0],
        )

    def test_a_worker_whose_gpu_is_left_unusable_is_replaced(self, workers):
        """CUDA out of memory leaves the worker as it was: it goes on. An error after
        which CUDA no longer works (an illegal memory access) ends it once it has
        answered: the next call starts a new one.
        """
        pid = workers.call(0, worker_calls.facts)["pid"]
        with pytest.raises(RuntimeError, match="^CUDA out of memory$"):
            workers.call(
                0, worker_calls.fails_with, "RuntimeError", ("CUDA out of memory",)
            )
        kept = workers.call(0, worker_calls.facts)["pid"]
        said = "CUDA error: an illegal memory access was encountered"
        with pytest.raises(RuntimeError, match=f"^{said}$"):
            workers.call(0, worker_calls.leaves_cuda_unusable, said)
        replaced = workers.call(0, worker_calls.facts)["pid"]

        assert (kept, replaced != pid) == (pid, True)

    def test_a_worker_that_dies_fails_the_call_it_ran_and_no_other(
        self, workers, brake
    ):
        """Two GPUs decode at once; the worker of GPU 1 is killed (as the system does
        when it runs out of memory). Its call fails, saying so; the call of GPU 0 goes
        on; the next call of GPU 1 is answered by a new worker.
        """
        calls = [
            in_a_thread(workers.call, gpu, worker_calls.held, brake.path)
            for gpu in (0, 1)
        ]
        brake.arrived(2)
        first = workers.pids()
        os.kill(first[1], signal.SIGKILL)
        calls[1][0].join(30)
        brake.let_through(1)
        calls[0][0].join(30)
        error = calls[1][1]["error"]

        assert isinstance(error, DecodeWorkerError)
        assert str(error) == (
            "The decode worker of GPU 1 ended before it answered: it was killed "
            "(SIGKILL), most often as the machine ran out of memory; the next decode "
            "starts a new one."
        )
        assert calls[0][1]["value"][0] == first[0]
        assert workers.call(1, worker_calls.facts)["pid"] not in (first[1], None)
        with pytest.raises(DecodeWorkerError, match="it was ended by SIGTERM"):
            workers.call(0, worker_calls.dies_of, signal.SIGTERM)


class TestOneCallAtATime:
    """Each GPU's worker runs one call at a time, and those that wait for it are served
    in the order they came; two GPUs run theirs at once.
    """

    def test_a_gpu_takes_one_call_at_a_time_and_two_gpus_take_theirs_at_once(
        self, workers, brake
    ):
        a = in_a_thread(workers.call, 0, worker_calls.held, brake.path)
        brake.arrived(1)
        b = in_a_thread(workers.call, 0, worker_calls.held, brake.path)
        other = in_a_thread(workers.call, 1, worker_calls.held, brake.path)
        # GPU 1 starts its call while GPU 0 is busy with "a"; "b" waits for "a".
        brake.arrived(1)
        queued = until(lambda: workers.waiting() == {0: 1, 1: 0}, unless=b[0])
        brake.let_through(3)
        for thread, _ in (a, b, other):
            thread.join(30)
        (_, _, a_ended), (_, b_came, _) = a[1]["value"], b[1]["value"]
        other_came = other[1]["value"][1]

        assert (queued, other_came < a_ended <= b_came) == (True, True)

    def test_calls_for_a_busy_gpu_are_served_in_the_order_they_came(
        self, workers, brake
    ):
        """The caller of a call under way asks again as soon as it is answered: it is
        served after the call that came meanwhile, not before.
        """

        def twice() -> tuple:
            return (
                workers.call(0, worker_calls.held, brake.path),
                workers.call(0, worker_calls.now),
            )

        first = in_a_thread(twice)
        brake.arrived(1)
        meanwhile = in_a_thread(workers.call, 0, worker_calls.now)
        queued = until(lambda: workers.waiting()[0] == 1, unless=meanwhile[0])
        brake.let_through(1)
        first[0].join(30)
        meanwhile[0].join(30)
        (_, again_at), (_, meanwhile_at) = first[1]["value"][1], meanwhile[1]["value"]

        assert (queued, meanwhile_at < again_at) == (True, True)

    def test_a_caller_that_asks_again_at_once_waits_behind_one_already_waiting(self):
        """The turn of a GPU's worker is handed over as it is let go. The test above
        cannot tell that from a lock that lets the caller take it back at once: its
        caller goes back through several calls before it asks again, and the one
        waiting, on another CPU, mostly takes the lock first. Here the caller asks
        again with nothing in between.
        """
        turn = decode_workers._InTurn()
        order = []

        def wait_for_it() -> None:
            with turn:
                order.append("waiting")

        turn.__enter__()
        waiting, _ = in_a_thread(wait_for_it)
        queued = until(lambda: turn.waiting() == 1, unless=waiting)
        turn.__exit__(None, None, None)
        with turn:
            order.append("again")
        waiting.join(10)

        assert (queued, order) == (True, ["waiting", "again"])


class TestStartedAhead:
    """``start`` starts a GPU's worker before its first call, in the background, and
    has it run a call of its own first: a page that decodes has it import what a decode
    imports.
    """

    def test_a_call_that_comes_meanwhile_waits_for_the_first_in_the_same_worker(
        self, workers, brake
    ):
        """``start`` is answered while the worker runs its first call."""
        workers.start(0, worker_calls.held, brake.path)
        getting_ready = len(starting_workers())
        brake.arrived(1)
        worker = workers.pids()[0]
        meanwhile = in_a_thread(workers.call, 0, worker_calls.now)
        queued = until(lambda: workers.waiting()[0] == 1, unless=meanwhile[0])
        brake.let_through(1)
        meanwhile[0].join(30)

        assert (getting_ready, queued, meanwhile[1]["value"][0]) == (1, True, worker)

    def test_a_worker_that_runs_is_left_as_it_is(self, workers, tmp_path):
        """No other worker starts, and the call it would have run first is not sent."""
        worker = workers.call(0, worker_calls.now)[0]
        marks = str(tmp_path / "marks")
        workers.start(0, worker_calls.marks, marks)
        until_workers_ready()

        assert (workers.pids(), os.path.exists(marks)) == ({0: worker}, False)

    def test_starts_at_once_start_one_worker_which_runs_the_call_once(
        self, workers, tmp_path
    ):
        marks = str(tmp_path / "marks")
        for _ in range(3):
            workers.start(0, worker_calls.marks, marks)
        until_workers_ready()
        with open(marks) as fh:
            ran = fh.read()

        assert (len(workers.pids()), ran) == (1, ".")

    def test_a_first_call_that_fails_is_only_logged_and_the_next_call_is_answered(
        self, workers, caplog
    ):
        logger = decode_workers.__name__
        with caplog.at_level(logging.DEBUG, logger=logger):
            workers.start(0, worker_calls.fails_with, "ValueError", ("no module",))
            until_workers_ready()
        said = [r.getMessage() for r in caplog.records if r.name == logger]
        worker = workers.pids().get(0)
        failure = "The decode worker of GPU 0 could not get ready ahead"

        assert (said, workers.call(0, worker_calls.now)[0]) == (
            [f"{failure}: no module"],
            worker,
        )

    def test_a_dashboard_that_is_stopping_starts_none(self):
        closing = DecodeWorkers()
        closing.stop(close=True)
        closing.start(0, worker_calls.now)
        until_workers_ready()

        assert closing.pids() == {}

    @pytest.mark.parametrize("kind", ["cryoDRGN", "DRGN-AI"])
    def test_a_decode_after_a_page_started_its_worker_imports_nothing_more(
        self,
        run_folder,
        drgnai_folder,
        workers,
        monkeypatch: pytest.MonkeyPatch,
        kind,
        tmp_path,
    ):
        """What a page has a worker import as it opens is what a decode of its run
        imports, of a run of cryoDRGN's or of a DRGN-AI run: a decode after that imports
        nothing more of ``DECODE_PACKAGES``. It decodes for real, on the CPU.
        """
        exp = load_experiment(run_folder if kind == "cryoDRGN" else drgnai_folder)
        monkeypatch.setattr(particle_explorer, "cuda_gpu_count_for_decode", lambda: 1)
        particle_explorer.start_decode_workers(exp)
        until_workers_ready()
        before = set(workers.call(0, worker_calls.modules))
        run = particle_explorer.DecodeRun(
            exp.workdir, int(exp.epoch), int(exp.z.shape[1]), exp.train_configs
        )
        decode = (particle_explorer._decode_z_values_worker, run, exp.z[:1])
        decode += (str(tmp_path), 1, False)
        workers.call(0, particle_explorer._decode_in_a_worker, *decode)
        imported = set(workers.call(0, worker_calls.modules)) - before

        assert (
            "vol_001.mrc" in os.listdir(tmp_path),
            sorted(m for m in imported if m.split(".")[0] in DECODE_PACKAGES),
        ) == (True, [])


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="reads /proc")
class TestStopping:
    """Workers end when they are told to, when they have had no call for a while, and
    when their server ends, however it ends. A worker whose start is held is killed,
    and its call fails, saying so.
    """

    def test_stop_ends_every_call_under_way_at_once(self, workers, brake):
        calls = [
            in_a_thread(workers.call, gpu, worker_calls.held, brake.path)
            for gpu in (0, 1)
        ]
        brake.arrived(2)
        pids = workers.pids()
        processes = {pid: _started(pid) for pid in pids.values()}
        started = time.monotonic()
        workers.stop()
        took = time.monotonic() - started
        for thread, _ in calls:
            thread.join(5)

        assert (took < 2.0, workers.pids(), still_running(processes)) == (True, {}, [])
        assert {str(out["error"]) for _, out in calls} == {
            f"The decode worker of GPU {gpu} ended before it answered: it was stopped; "
            "the next decode starts a new one."
            for gpu in (0, 1)
        }
        # Workers stopped so are started again; closed, they are not.
        assert workers.call(0, worker_calls.facts)["pid"] not in pids.values()
        closing = DecodeWorkers()
        under_way = in_a_thread(closing.call, 0, worker_calls.held, brake.path)
        brake.arrived(1)
        closing.stop(close=True)
        under_way[0].join(5)
        assert str(under_way[1].get("error")) == (
            "The decode worker of GPU 0 ended before it answered: it was stopped, as "
            "the dashboard is stopping."
        )
        with pytest.raises(DecodeWorkerError, match="The dashboard is stopping"):
            closing.call(0, worker_calls.facts)

    def test_a_worker_with_no_call_for_its_idle_time_ends_and_gives_way(
        self, workers, monkeypatch: pytest.MonkeyPatch
    ):
        """After half a second without a call it ends, and the next call starts a new
        one. With no idle time at all a worker ends as soon as it has answered, unless
        a call already waits for it.
        """
        monkeypatch.setenv(decode_workers.IDLE_ENV, "0.5")
        first = workers.call(0, worker_calls.facts)["pid"]
        left = still_running({first: _started(first)}, timeout_s=30)
        second = workers.call(0, worker_calls.facts)["pid"]
        monkeypatch.setenv(decode_workers.IDLE_ENV, "0")
        workers.stop()
        pids, lingered = [], []
        for _ in range(3):  # no call waits for it: it ends once it has answered
            pid = workers.call(0, worker_calls.facts)["pid"]
            pids.append(pid)
            lingered += still_running({pid: _started(pid)}, timeout_s=30)

        assert (left, second != first, len(set(pids)), lingered) == ([], True, 3, [])

    def test_the_workers_end_with_their_server_even_in_the_middle_of_a_call(
        self, brake
    ):
        """A server killed outright (SIGKILL, the machine out of memory) cannot end its
        workers: each ends on its own within a second, also the one whose call goes on.
        """
        server = subprocess.Popen(
            [sys.executable, "-c", _A_SERVER_WITH_TWO_WORKERS, brake.path],
            env=dict(os.environ, PYTHONPATH=_python_path()),
            stdout=subprocess.PIPE,
        )
        try:
            idle = int(server.stdout.readline())
            brake.arrived(1)  # the other worker's call is under way
            workers = family(server.pid)
            killed = time.monotonic()
            server.kill()
            server.wait()
            left = still_running(workers, timeout_s=10)
            took = time.monotonic() - killed
        finally:
            server.kill()
            server.wait()
            server.stdout.close()

        assert (len(workers), idle in workers, left) == (2, True, [])
        assert took < 3.0, took

    def test_a_worker_held_before_it_serves_is_killed_and_fails_its_call(
        self, workers, monkeypatch: pytest.MonkeyPatch
    ):
        """A worker that never gets as far as serving (on della-rse a security agent
        held the opens of one's imports for good) fails its call ``WORKER_HELD_S``
        after its start, saying so, and is killed; the next call starts a new one.
        Workers stopped meanwhile, or closed, fail the call at once: none is started
        again for it.
        """
        boot = decode_workers._BOOT
        monkeypatch.setattr(decode_workers, "_BOOT", _HELD_BOOT + boot)
        monkeypatch.setattr(decode_workers, "WORKER_HELD_S", 3.0)
        started = time.monotonic()
        call = in_a_thread(workers.call, 0, worker_calls.now)
        held = until(lambda: workers.pids().get(0), unless=call[0])
        processes = {held: _started(held)}
        call[0].join(30)
        took = time.monotonic() - started
        monkeypatch.setattr(decode_workers, "_BOOT", boot)
        monkeypatch.setattr(decode_workers, "WORKER_HELD_S", 60.0)  # a start's time
        answered = workers.call(0, worker_calls.now)[0]

        assert (str(call[1].get("error")), still_running(processes)) == (
            "The decode worker of GPU 0 was not ready 3 s after it started, and was "
            "killed; the next decode starts a new one.",
            [],
        )
        assert 3.0 <= took < 10.0, took
        assert answered not in (None, held)
        monkeypatch.setattr(decode_workers, "_BOOT", _HELD_BOOT + boot)
        ended = {}
        for close in (False, True):
            pool = DecodeWorkers()
            under_way = in_a_thread(pool.call, 0, worker_calls.now)
            held = until(lambda: pool.pids().get(0), unless=under_way[0])
            processes = {held: _started(held)}
            stopping = time.monotonic()
            pool.stop(close=close)
            took = time.monotonic() - stopping
            under_way[0].join(10)
            ended[close] = (
                took < 2.0,
                under_way[0].is_alive(),
                str(under_way[1].get("error")),
                still_running(processes, timeout_s=5),
                pool.pids(),
            )

        assert ended == {
            close: (
                True,
                False,
                "The decode worker of GPU 0 ended before it took the call: it was "
                f"stopped{how}.",
                [],
                {},
            )
            for close, how in (
                (False, "; the next decode starts a new one"),
                (True, ", as the dashboard is stopping"),
            )
        }

    def test_a_worker_held_opening_a_file_in_a_call_is_killed_and_fails_it(
        self, workers, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """A call runs as long as it takes, but a thread of its worker that waits
        ``WORKER_HELD_S`` for the system to let it open a file (on della-rse a
        security agent held such opens for days) has its worker killed, and the call
        fails, saying so; the next call starts a new one. The stand-in: the open of a
        FIFO that no one writes to, taken for such a wait.
        """
        fifo = str(tmp_path / "fifo")
        os.mkfifo(fifo)
        monkeypatch.setattr(decode_workers, "_HELD_WAIT", "wait_for_partner")
        worker = workers.call(0, worker_calls.now)[0]  # started at its own pace
        processes = {worker: _started(worker)}
        monkeypatch.setattr(decode_workers, "WORKER_HELD_S", 2.0)
        started = time.monotonic()
        with pytest.raises(DecodeWorkerError) as raised:
            workers.call(0, worker_calls.opens, fifo)
        took = time.monotonic() - started
        monkeypatch.setattr(decode_workers, "WORKER_HELD_S", 60.0)
        answered = workers.call(0, worker_calls.now)[0]

        assert (str(raised.value), still_running(processes)) == (
            "The decode worker of GPU 0 waited 2 s for the system to let it open a "
            "file, and was killed; the next decode starts a new one.",
            [],
        )
        assert 2.0 <= took < 10.0, took
        assert answered != worker

    def test_a_worker_whose_exec_is_held_fails_its_call_and_is_killed(
        self, workers, held_exec, monkeypatch: pytest.MonkeyPatch
    ):
        """``Popen`` waits for a worker's exec, which a security agent can hold (on
        della-rse, for days): its call fails ``WORKER_HELD_S`` after the start, saying
        so, and the process is killed. Stopping meanwhile returns at once, and the call
        fails.
        """
        monkeypatch.setattr(decode_workers, "WORKER_HELD_S", 2.0)
        started = time.monotonic()
        with pytest.raises(DecodeWorkerError) as raised:
            workers.call(0, worker_calls.now)
        took = time.monotonic() - started
        left = _making_threads_left()

        assert (str(raised.value), left, [p.returncode for p in held_exec]) == (
            "The decode worker of GPU 0 could not be started within 2 s, as making "
            "its process was held up; the next decode starts a new one.",
            [],
            [-signal.SIGKILL],
        )
        assert 2.0 <= took < 10.0, took
        monkeypatch.setattr(decode_workers, "WORKER_HELD_S", 60.0)
        closing = DecodeWorkers()
        under_way = in_a_thread(closing.call, 0, worker_calls.now)
        until(lambda: len(held_exec) == 2, unless=under_way[0])
        stopping = time.monotonic()
        closing.stop(close=True)
        took = time.monotonic() - stopping
        under_way[0].join(5)
        left = _making_threads_left()

        assert (took < 2.0, left, [p.returncode for p in held_exec]) == (
            True,
            [],
            [-signal.SIGKILL] * 2,
        )
        assert str(under_way[1].get("error")) == (
            "The decode worker of GPU 0 did not start: it was stopped, as the "
            "dashboard is stopping."
        )


# What a held worker runs before its boot: it never serves.
_HELD_BOOT = "import time; time.sleep(10**6); "


@pytest.fixture
def held_exec(monkeypatch: pytest.MonkeyPatch) -> list:
    """``subprocess.Popen`` with the exec of each decode worker held, as a security
    agent that checks each program run can hold it: ``Popen`` waits until the process
    ends, as it waits for a held exec. Here that process sleeps until it is killed. The
    processes so made (``Popen``s), which the test kills or which are killed after it.
    """
    made = []

    class HeldExec(subprocess.Popen):
        def __init__(self, args, *more, **options):
            if not isinstance(args, list) or args[-1] != "cryodrgn-decode-worker":
                super().__init__(args, *more, **options)

                return

            super().__init__([sys.executable, "-c", "import time; time.sleep(10**6)"])
            made.append(self)
            self.wait()

    monkeypatch.setattr(subprocess, "Popen", HeldExec)
    yield made
    for process in made:
        process.kill()
    _making_threads_left()


def _making_threads_left(timeout_s: float = 5.0) -> list:
    """The threads that make decode workers (``decode_workers._Making``) still running
    once each has been waited for ``timeout_s`` at most.
    """
    making = [
        thread
        for thread in threading.enumerate()
        if thread.name.startswith("make-the-decode-worker-of-gpu-")
    ]
    for thread in making:
        thread.join(timeout_s)

    return [thread.name for thread in making if thread.is_alive()]


# A server of two decode workers: the first, idle, says its process; the second's call
# waits at the brake given.
_A_SERVER_WITH_TWO_WORKERS = """
import sys, threading
from cryodrgn.dashboard import decode_workers
from tests.dashboard import worker_calls

print(decode_workers.call(1, worker_calls.facts)["pid"], flush=True)
held = (0, worker_calls.held, sys.argv[1])
threading.Thread(target=decode_workers.call, args=held).start()
"""


def _python_path() -> str:
    return os.pathsep.join(p for p in (REPOSITORY, os.environ.get("PYTHONPATH")) if p)


def _started(pid: int):
    """When process ``pid``, a child of this one, started (``family``)."""
    return family(os.getpid()).get(pid)


# The folders removed while a dashboard serves, and how many of its render processes
# have drawn before: none, or each of them.
REMOVED = {"the folder it was started in": 0, "its temporary folder": RENDER_POOL_SIZE}


def drawn_by_each_render_process(
    dashboard: StandInDashboard, fake: FakeChimeraX
) -> tuple:
    """A drawing by ``dashboard`` of as many of analyze's volumes as it has render
    processes, their ChimeraX starts held (``fake``) until all of them are: its status,
    and how many render processes held one.
    """
    ids = [f"pc1:{n}" for n in range(RENDER_POOL_SIZE)]
    body = {"ids": ids, "chimerax_cpus": RENDER_POOL_SIZE}
    with fake.holding(starts=RENDER_POOL_SIZE) as held:
        drawing, out = in_a_thread(dashboard.ask, CATALOG, body)
        until(lambda: len(held.held()) == RENDER_POOL_SIZE, unless=drawing)
        drew = len({start["ppid"] for start in held.held()})
        held.release()
        drawing.join(120)

    return out.get("value", (None,))[0], drew


def ports_listened_on(pid: int) -> set:
    """The TCP ports process ``pid`` listens on, by the sockets it holds (``/proc``)."""
    held = set()
    for fd in os.listdir(f"/proc/{pid}/fd"):
        try:
            held.add(os.readlink(f"/proc/{pid}/fd/{fd}"))
        except OSError:  # closed meanwhile
            pass

    ports = set()
    for table in ("/proc/net/tcp", "/proc/net/tcp6"):
        with open(table) as fh:
            rows = [line.split() for line in fh.readlines()[1:]]
        for row in rows:  # its local address, its state (0A: LISTEN), its inode
            if row[3] == "0A" and f"socket:[{row[9]}]" in held:
                ports.add(int(row[1].rsplit(":", 1)[1], 16))

    return ports


# ---------------------------------------------------------------------------
# ``cryodrgn dashboard`` in a process of its own
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="reads /proc")
class TestTheDashboardProcess:
    """``cryodrgn dashboard`` on stand-in GPUs, as a user starts it in a terminal: what
    its decodes print there, how it ends when it is stopped while it decodes, and what
    it needs of the folder it was started in.
    """

    @pytest.mark.parametrize(
        "how, status",
        [(signal.SIGTERM, 128 + signal.SIGTERM), (signal.SIGINT, 0)],
        ids=["SIGTERM", "Ctrl-C"],
    )
    def test_stopped_while_it_decodes_it_ends_at_once_and_leaves_nothing(
        self, dashboard_workdir, tmp_path, how, status, record_property
    ):
        """Both shares of a path on two GPUs are held: the decode workers are ended,
        not waited for, so the dashboard ends while both are held, and neither ends
        before it. Ctrl-C in a terminal goes to its whole process group. How long the
        end took is recorded only: most of it is the end of a Python that has loaded
        torch, which a busy machine slows.
        """
        run = linked_run(dashboard_workdir, str(tmp_path / "run"))
        open(os.path.join(run, MARK_DECODES), "w").close()
        with open(os.path.join(run, HOLD_DECODES), "w") as fh:
            fh.write("0 1")  # each share waits, on either GPU
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        with StandInDashboard(run, gpus=2, tmp_dir=str(tmp)) as dashboard:
            dashboard.answering()
            in_a_thread(dashboard.ask, TRAJECTORY, GENERATE)
            until(lambda: held_in(run) == 2, unless=dashboard.process)
            processes = family(dashboard.process.pid)
            stopped = time.monotonic()

            if how == signal.SIGINT:  # as a terminal sends it, to the process group
                os.killpg(dashboard.process.pid, how)
            else:
                dashboard.process.send_signal(how)

            try:  # longer than a share is held (60 s): one waited for ends first
                ended = dashboard.process.wait(timeout=120)
            except subprocess.TimeoutExpired:
                ended = None
            took = time.monotonic() - stopped
            shares_ended = decode_marks(run)["decode_ended"]
            left = still_running(processes, timeout_s=5)
            all_ended = dashboard.all_ended(10)
        record_property("the dashboard's end after the signal (s)", round(took, 2))

        assert {
            "status": ended,
            "shares that ended before it": len(shares_ended),
            "its processes": len(processes),
            "left running": left,
            "all ended": all_ended,
            "its temporary folders": os.listdir(tmp),
        } == {
            "status": status,
            "shares that ended before it": 0,
            "its processes": 2,
            "left running": [],
            "all ended": True,
            "its temporary folders": [],
        }

    def test_it_is_asked_on_a_port_its_own_process_listens_on(
        self, dashboard_workdir, tmp_path
    ):
        """It is started with ``--port 0`` and asked on the port its link names, which
        its own process bound before printing it. A port found free before it started
        could be taken meanwhile by another program, which would answer instead (on
        Dec 21 a reply that was not HTTP: ``http.client.BadStatusLine``).
        """
        run = linked_run(dashboard_workdir, str(tmp_path / "run"))
        with StandInDashboard(run, gpus=1, tmp_dir=str(tmp_path)) as dashboard:
            dashboard.answering()
            with open(f"/proc/{dashboard.process.pid}/cmdline", "rb") as fh:
                argv = fh.read().split(b"\0")
            listened_on = ports_listened_on(dashboard.process.pid)

        assert {
            "the port it was given": argv[argv.index(b"--port") + 1],
            "the port it was asked on": listened_on == {dashboard.port},
        } == {"the port it was given": b"0", "the port it was asked on": True}

    @pytest.mark.parametrize("verbose", [False, True], ids=["without -v", "with -v"])
    def test_eval_vols_lines_reach_the_terminal_with_v_only(
        self, dashboard_workdir, tmp_path, verbose
    ):
        """eval_vol logs each latent vector of a decode, and prints its configuration,
        for the decode of analyze's point too: the terminal shows them as it shows the
        dashboard's own lines, with ``-v``. Its warnings it always shows.
        """
        run = linked_run(dashboard_workdir, str(tmp_path / "run"))
        options = ["-v"] if verbose else []
        with StandInDashboard(run, gpus=1, tmp_dir=str(tmp_path), options=options) as d:
            status, _ = d.answering().ask(SLICES, {"row": 3})
            d.process.send_signal(signal.SIGTERM)
            d.process.wait(timeout=60)
            said = d.printed()

        assert {
            "status": status,
            "the dashboard's own INFO lines": "follow analyze's" in said,
            "eval_vol's INFO lines": said.count("Loaded configuration:"),
            "eval_vol's configuration": said.count("'lattice_args'"),
            "eval_vol's warnings": said.count("No GPUs detected"),
        } == {
            "status": 200,
            "the dashboard's own INFO lines": verbose,
            "eval_vol's INFO lines": 2
            if verbose
            else 0,  # the point's and the decode's
            "eval_vol's configuration": 2 if verbose else 0,
            "eval_vol's warnings": 2,
        }

    @pytest.mark.parametrize("removed", REMOVED)
    def test_it_still_decodes_and_draws_once_this_folder_is_removed(
        self, dashboard_workdir, tmp_path, removed
    ):
        """The folder it was started in is removed once the dashboard answers: its
        decode worker and its render processes start after it is gone. Its temporary
        folder is removed after a decode and a drawing of which each render process drew
        a volume (their ChimeraX starts held until all are), as a cleaner of /tmp
        removes folders left unused for days: its decode worker started before, and goes
        on, and each of its render processes made temporary files in that folder. Either
        way, analyze's text files (the points of its volumes, the k-means centres) are
        read after the folder is gone, and the decodes follow the options analyze made
        its volumes with, not analyze's defaults.
        """
        run = run_with_landscape(dashboard_workdir, str(tmp_path / "run"))
        folder = tmp_path / "started here"
        folder.mkdir()
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        zdim = int(load_experiment(run).z.shape[1])
        with fake_chimerax(zdim) as fake, StandInDashboard(
            run, gpus=1, tmp_dir=str(tmp), options=["-v"], cwd=str(folder)
        ) as dashboard:
            dashboard.answering()
            replies = {}
            drew = 0

            if removed == "the folder it was started in":
                gone = [folder]
            else:
                replies["a decode before"] = dashboard.ask(*REQUESTS["one particle"])[0]
                drawing, drew = drawn_by_each_render_process(dashboard, fake)
                replies["a drawing before"] = drawing
                gone = list(tmp.glob("cryodrgn_dashboard_*"))

            for path in gone:
                shutil.rmtree(path)
            for name, asked in GONE.items():
                replies[name] = dashboard.ask(*asked)[0]
            dashboard.process.send_signal(signal.SIGTERM)
            dashboard.process.wait(timeout=60)
            said = dashboard.printed()

        assert {
            "folders removed": len(gone),
            "render processes that drew before": drew,
            "replies": replies,
            "decodes follow analyze's volumes": "follow analyze's" in said,
            "decodes follow analyze's defaults": "has no volume of analyze's" in said,
        } == {
            "folders removed": 1,
            "render processes that drew before": REMOVED[removed],
            "replies": dict.fromkeys(replies, 200),
            "decodes follow analyze's volumes": True,
            "decodes follow analyze's defaults": False,
        }

    def test_its_render_processes_run_no_file_of_the_folder_it_was_started_in(
        self, dashboard_workdir, tmp_path
    ):
        """The folder it is started in holds a select.py (a usual name for a script that
        selects particles). Its render processes start with ``python -m``, which puts
        the folder they start in first on their ``sys.path``: they use the standard
        library's select, and never run that file.
        """
        run = run_with_landscape(dashboard_workdir, str(tmp_path / "run"))
        folder = tmp_path / "started here"
        folder.mkdir()
        ran = tmp_path / "select.py ran"
        (folder / "select.py").write_text(
            f"open({str(ran)!r}, 'w').close()\n"
            "raise ImportError('the select.py of the folder the dashboard runs in')\n"
        )
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        zdim = int(load_experiment(run).z.shape[1])
        with fake_chimerax(zdim), StandInDashboard(
            run, gpus=1, tmp_dir=str(tmp), cwd=str(folder)
        ) as dashboard:
            status, _ = dashboard.answering().ask(*GONE["analyze's volumes, drawn"])

        assert (status, ran.exists()) == (200, False)

    def test_paths_given_relative_to_the_folder_it_was_started_in_are_that_folders(
        self, dashboard_workdir, tmp_path
    ):
        """A user names a folder or a program relative to the folder the dashboard was
        started in, as in its terminal: the trajectory creator's Save volumes asks for a
        folder in a prompt, and ``CHIMERAX_PATH`` may be relative. They are that
        folder's, while its process works in the root of the file system.
        """
        run = run_with_landscape(dashboard_workdir, str(tmp_path / "run"))
        folder = tmp_path / "started here"
        folder.mkdir()
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        zdim = int(load_experiment(run).z.shape[1])
        here = os.path.realpath(folder)
        with fake_chimerax(zdim) as fake, pytest.MonkeyPatch.context() as env:
            chimerax = os.path.relpath(os.path.realpath(fake.path), here)
            env.setenv("CHIMERAX_PATH", chimerax)
            with StandInDashboard(
                run, gpus=1, tmp_dir=str(tmp), cwd=str(folder)
            ) as dashboard:
                _, decoded = dashboard.answering().ask(TRAJECTORY, GENERATE)
                cache = decoded["volume_cache_id"]
                body = {"volume_cache_id": cache, "out_dir": "volumes"}
                saved, said = dashboard.ask("/api/trajectory_save_volumes", body)
                drawn, _ = dashboard.ask(*GONE["analyze's volumes, drawn"])

        assert {
            "saved": (saved, said.get("out_dir")),
            "volumes in that folder": len(list(folder.glob("volumes/*.mrc"))),
            "drawn": drawn,
        } == {
            "saved": (200, os.path.join(here, "volumes")),
            "volumes in that folder": 7,
            "drawn": 200,
        }

    @pytest.mark.parametrize("entry", ["bin", ""], ids=["a folder", "an empty entry"])
    def test_chimerax_on_a_path_entry_relative_to_the_folder_it_was_started_in_draws(
        self, dashboard_workdir, tmp_path, entry
    ):
        """``CHIMERAX_PATH`` may name ChimeraX alone, to be looked for on ``PATH``, and
        ``PATH`` may hold a folder relative to the folder the dashboard was started in,
        or an empty entry, which is that folder: as in its terminal, ChimeraX is found
        there, by its render processes too, while they work in the root of the file
        system.
        """
        run = run_with_landscape(dashboard_workdir, str(tmp_path / "run"))
        folder = tmp_path / "started here"
        (folder / entry).mkdir(parents=True, exist_ok=True)
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        zdim = int(load_experiment(run).z.shape[1])
        with fake_chimerax(zdim) as fake, pytest.MonkeyPatch.context() as env:
            program = folder / entry / "chimerax"
            # Not a link: the fake finds its own files from its path.
            program.write_text(f'#!/bin/sh\nexec {shlex.quote(fake.path)} "$@"\n')
            program.chmod(0o755)
            env.setenv("CHIMERAX_PATH", "chimerax")
            env.setenv("PATH", os.pathsep.join([entry, os.environ["PATH"]]))
            with StandInDashboard(
                run, gpus=1, tmp_dir=str(tmp), cwd=str(folder)
            ) as dashboard:
                drawn, _ = dashboard.answering().ask(*GONE["analyze's volumes, drawn"])
            started = [launch["status"] for launch in fake.launches()]

        assert (drawn, started) == (200, [0, 0])  # the fake, once for each volume


# ---------------------------------------------------------------------------
# The dashboard run by a program, in the program's own process
# ---------------------------------------------------------------------------


class TestTheDashboardRunAgain:
    """A program runs the dashboard in its own process, as a notebook does
    (``run_server``, with its serving, ``_serve``, replaced by a client of the app): it
    returns once it is interrupted, as Werkzeug's server takes Ctrl-C for the end of
    serving, and ends the decode workers and the render processes as it returns.
    """

    def test_run_again_it_decodes_and_draws_as_it_did_the_first_time(
        self,
        workers,
        opened_again_after,
        run_folder,
        tmp_path,
        monkeypatch: pytest.MonkeyPatch,
    ):
        token = "the-token-of-this-test"
        answered = []

        def instead_of_serving(app, sock, host, debug) -> None:
            client = app.test_client()
            client.set_cookie(app.config["DASHBOARD_ACCESS_COOKIE"], token)
            asked = {
                "a decode": GONE["the slice viewer"],
                "a drawing": GONE["analyze's volumes, drawn"],
            }
            answered.append(
                {
                    name: post(client, url, **body)[0]
                    for name, (url, body) in asked.items()
                }
            )

        folder = tmp_path / "started here"
        folder.mkdir()
        monkeypatch.chdir(folder)
        monkeypatch.setattr(sys, "path", list(sys.path))
        monkeypatch.setenv("PATH", os.environ["PATH"])
        for name in ("sweep_stale_tempdirs", "_exit_cleanly_on_termination_signals"):
            monkeypatch.setattr(dash_app, name, lambda: None)  # they outlast the test
        monkeypatch.setattr(dash_app, "_serve", instead_of_serving)
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(gpu.zdim):
            for _ in range(2):
                dash_app.run_server(run_folder, port=0, access_token=token)

        assert answered == [{"a decode": 200, "a drawing": 200}] * 2

    def test_a_dashboard_it_makes_once_it_returned_decodes_and_draws(
        self,
        workers,
        opened_again_after,
        run_folder,
        tmp_path,
        monkeypatch: pytest.MonkeyPatch,
    ):
        """Once the dashboard returned, the program makes one of its own
        (``create_app``) and serves it itself: it decodes and draws as the first did.
        """
        token = "the-token-of-this-test"
        answered = []

        def asked_of(app) -> dict:
            client = app.test_client()
            client.set_cookie(app.config["DASHBOARD_ACCESS_COOKIE"], token)
            asked = {
                "a decode": GONE["the slice viewer"],
                "a drawing": GONE["analyze's volumes, drawn"],
            }

            return {
                name: post(client, url, **body)[0]
                for name, (url, body) in asked.items()
            }

        folder = tmp_path / "started here"
        folder.mkdir()
        monkeypatch.chdir(folder)
        monkeypatch.setattr(sys, "path", list(sys.path))
        monkeypatch.setenv("PATH", os.environ["PATH"])
        for name in ("sweep_stale_tempdirs", "_exit_cleanly_on_termination_signals"):
            monkeypatch.setattr(dash_app, name, lambda: None)  # they outlast the test
        monkeypatch.setattr(
            dash_app,
            "_serve",
            lambda app, sock, host, debug: answered.append(asked_of(app)),
        )
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(gpu.zdim):
            dash_app.run_server(run_folder, port=0, access_token=token)
            its_own = create_app(workdir=run_folder, access_token=token)
            answered.append(asked_of(its_own))

        assert answered == [{"a decode": 200, "a drawing": 200}] * 2
