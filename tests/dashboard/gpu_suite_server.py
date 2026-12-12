"""The GPU suite's server on the GPUs as a user runs it: ``gpu_suite.py`` always
collects this file; CI never does (it collects ``test_*.py`` files only).

- ``cryodrgn dashboard`` stopped in its terminal while it decodes on the GPUs (SIGTERM,
  or Ctrl-C to its process group): it ends without waiting for the decode, with its
  status, and leaves no process, nothing on the GPUs and no temporary folder.
- A decode that runs out of GPU memory, as on a GPU another job has filled: the reply
  names it, nothing of it is kept, the other GPUs' decode workers go on as they were,
  and once the memory is free again the next decode is analyze's; also on a GPU too full
  for a decode worker to start on.
- The decodes as the server runs them: requests at once, each in a thread of its own,
  for a run whose options nobody has worked out yet; and ``cryodrgn dashboard`` started
  afresh, which works them out in the first GPU's decode worker and never holds a GPU
  itself (nvidia-smi lists its decode workers only).
"""

import os
import signal
import subprocess
import threading
import time

import pytest

from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import decode_workers, particle_explorer
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.tempdirs import session_root

from tests.dashboard.gpu_suite import (
    GPUS,
    TIMEOUT_MS,
    _gpus_id,
    analysed,
    analysed_files,
    as_analyze_made,
    centres,
    chimerax,
    client,
    decoded_files,
    decoding_on,
    exp,
    followed,
    header_of,
    options_worked_out_here,
    run,
    through,
    volume_of,
)
from tests.dashboard.gpu_suite_support import (
    Dashboard,
    GpuFiller,
    classic_run,
    in_a_thread,
    on_the_gpus,
    until_empty,
    wait_until,
)
from tests.dashboard.stand_ins import family, still_running
from tests.dashboard.volumes_support import EXPLORER, TRAJECTORY

# The fixtures of ``gpu_suite.py`` this file uses.
__all__ = ["analysed", "analysed_files", "centres", "chimerax", "client", "exp", "run"]

SLICES = "/api/volume_viewer/decode"

# A path through every other particle with ten points between each two: 540 volumes,
# which keep each GPU's decode worker busy for longer than a test waits for it.
LONG_PATH = {"anchors": range(0, 100, 2), "between": 10}

# The box of a decoder whose decodes take far more of a GPU than a filled GPU leaves:
# the fixture's model at a box of 128 takes up to 220 MiB, of 64 MiB left.
BIG_BOX = 128
LEFT_MIB = 64


def ask_from(server, route: str, body: dict) -> tuple:
    """A request of a page to an in-process server's Flask app: its status and reply."""
    reply = server.post(route, json=body)

    return reply.status_code, reply.get_json()


def volumes_decoded(folder: str) -> dict:
    """The volumes a dashboard's decode workers have written so far into the dashboard's
    temporary folder ``folder``, by the folder each is in (a share of a decode has a
    folder of its own), leaving out the decodes of analyze's points.
    """
    written = {}
    for here, _, names in os.walk(folder):
        if "cryodrgn_decode_probe_" in here:
            continue

        count = sum(n.startswith("vol_") and n.endswith(".mrc") for n in names)

        if count:
            written[here] = count

    return written


def ended(process: subprocess.Popen, timeout_s: float) -> int | None:
    """How ``process`` ended, once it has; ``None`` if it still runs after
    ``timeout_s``.
    """
    try:
        return process.wait(timeout=timeout_s)
    except subprocess.TimeoutExpired:
        return None


def ended_watching(process: subprocess.Popen, folder: str, timeout_s: float) -> tuple:
    """How a dashboard ended, once it has (``None`` if it still runs after
    ``timeout_s``), and the most volumes its decode workers had written into its
    temporary folder ``folder`` meanwhile (the folder goes as it ends).
    """
    most, ends = 0, time.monotonic() + timeout_s
    while True:
        most = max(most, sum(volumes_decoded(folder).values()))
        try:
            return process.wait(timeout=0.05), most
        except subprocess.TimeoutExpired:
            if time.monotonic() > ends:
                return None, most


# ---------------------------------------------------------------------------
# ``cryodrgn dashboard`` stopped while it decodes on the GPUs
# ---------------------------------------------------------------------------


class TestTheDashboardStoppedWhileItDecodes:
    """A user stops ``cryodrgn dashboard`` in its terminal while it decodes a long path
    on every GPU: it ends at once, with its status, and leaves none of its processes,
    nothing of them on the GPUs and no temporary folder. The time it took is recorded.
    """

    @pytest.mark.parametrize(
        "how, status",
        [
            pytest.param(
                signal.SIGTERM,
                128 + signal.SIGTERM,
                id="SIGTERM",
                marks=pytest.mark.gpu_tier("normal"),
            ),
            pytest.param(
                signal.SIGINT, 0, id="Ctrl-C", marks=pytest.mark.gpu_tier("long")
            ),
        ],
    )
    def test_it_ends_while_its_decode_runs_and_leaves_nothing(
        self, run, chimerax, tmp_path, how, status, record_property
    ):
        """Ctrl-C in a terminal goes to its process group, as here; the decode workers
        are in sessions of their own, and the dashboard ends them.
        """
        rows = list(LONG_PATH["anchors"])
        between = LONG_PATH["between"]
        points = len(rows) + (len(rows) - 1) * between
        shares = min(GPUS, points)
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        with Dashboard(run, tmp_dir=str(tmp)) as dashboard:
            dashboard.answering()
            body = through(rows, n_points=between, job="long")
            asking, reply = in_a_thread(dashboard.ask, TRAJECTORY, body)
            wait_until(
                lambda: len(volumes_decoded(str(tmp))) >= shares,
                TIMEOUT_MS / 1000,
                f"each of the {shares} GPUs' decode workers has written a volume",
            )
            processes = family(dashboard.process.pid)
            workers = dashboard.decode_workers()
            held = on_the_gpus(set(workers.values()))
            decoded = sum(volumes_decoded(str(tmp)).values())
            stopped = time.monotonic()

            if how == signal.SIGINT:
                os.killpg(dashboard.process.pid, how)
            else:
                dashboard.process.send_signal(how)

            ended_with, most = ended_watching(dashboard.process, str(tmp), 120)
            took = time.monotonic() - stopped
            left = still_running(processes, timeout_s=10)
            on_them = until_empty(
                lambda: on_the_gpus({dashboard.process.pid, *processes}), 60
            )
            asking.join(30)

        name = "Ctrl-C" if how == signal.SIGINT else "SIGTERM"
        record_property(
            f"stopped with {name} while it decoded on {_gpus_id(GPUS)}: ended "
            "after (s)",
            round(took, 2),
        )
        record_property(
            f"stopped with {name}: the path's volumes decoded at the signal, as it "
            "ended, and in all",
            (decoded, most, points),
        )
        said = reply.get("value") or reply.get("error")
        record_property(f"stopped with {name}: the path's reply", str(said)[:300])
        assert {
            "status": ended_with,
            "its decode under way as it ended": 0 < decoded <= most < points,
            "the path answered as decoded": reply.get("value", (None,))[0] == 200,
            "a decode worker of each GPU, on it": {
                gpu: sorted(held.get(pid, {})) for gpu, pid in workers.items()
            },
            "left running": left,
            "on the GPUs": on_them,
            "its temporary folders": os.listdir(tmp),
        } == {
            "status": status,
            "its decode under way as it ended": True,
            "the path answered as decoded": False,
            "a decode worker of each GPU, on it": {g: [g] for g in range(shares)},
            "left running": [],
            "on the GPUs": {},
            "its temporary folders": [],
        }


# ---------------------------------------------------------------------------
# A decode out of GPU memory, and the decodes after it
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def big(dashboard_workdir, tmp_path_factory) -> str:
    """The fixture run with a decoder of a box of ``BIG_BOX``, and analyze's k-means
    volumes made again of it on the first GPU.
    """
    folder = tmp_path_factory.mktemp("gpu_suite_big") / "run"

    return classic_run(dashboard_workdir, str(folder), box=BIG_BOX, device=0)


@pytest.fixture(scope="module")
def big_made(big, centres) -> list:
    """The volumes analyze made of the big run's k-means centres, in their order."""
    kmeans = load_experiment(big).kmeans_dir

    return [
        volume_of(os.path.join(kmeans, f"vol_{i:03d}.mrc"))
        for i in range(1, 1 + len(centres[0]))
    ]


# What a test asks for, and the GPU that is full: one volume, which the first GPU's
# decode worker decodes; a path shared out between all the GPUs, the last of them full.
OUT_OF_MEMORY = {
    "one volume, the first GPU full": ("volume", 0),
    "a path on every GPU, the last full": ("path", GPUS - 1),
}


@pytest.fixture(scope="class", params=list(OUT_OF_MEMORY))
def out_of_memory(request, big, centres, chimerax) -> dict:
    """What a decode of the big run is answered while its GPU is filled by another
    process, and what is left of it: the decode is asked first with the GPU free (the
    workers start, the options are worked out), then with it full, then again once it is
    free.
    """
    kind, gpu = OUT_OF_MEMORY[request.param]
    rows, _ = centres

    if kind == "volume":
        route, body = EXPLORER, {"rows": rows[:1], "mode": "static", "chimerax_cpus": 1}
    else:
        route, body = TRAJECTORY, through(rows, job="out-of-memory")

    seen = {"case": request.param, "kind": kind, "gpu": gpu}

    def state() -> dict:
        workers = decode_workers.pids()

        return {
            "workers": workers,
            "memory": on_the_gpus(workers.values()),
            "entries": set(particle_explorer._mrc_cache.entries),
            "folders": set(os.listdir(session_root())),
        }

    with dash_app.create_app(workdir=big).test_client() as server:
        seen["worked"] = ask_from(server, route, body)
        seen["before"] = state()
        with GpuFiller(gpu, leave_mib=LEFT_MIB) as filler:
            seen["left MiB"] = filler.left_mib
            seen["failed"] = ask_from(server, route, body)
            seen["after"] = state()
        seen["next"] = ask_from(server, route, body)

    return seen


class TestADecodeOutOfGpuMemory:
    """A user decodes on a GPU that another job has filled: the decode runs out of
    memory. The page is told so, the dashboard keeps nothing of the decode, the other
    GPUs' decode workers go on as they were, and once the other job has ended the next
    decode is analyze's volume. Each test fills a GPU with a process of its own, never
    one that someone else's process is on, and runs alone among pytest-xdist's workers:
    in --long, as a GPU that another user's process is on fails them.
    """

    @pytest.mark.whole_gpu
    @pytest.mark.gpu_tier("long")
    def test_it_fails_alone_and_the_next_decode_is_analyzes(
        self, out_of_memory, big_made, record_property
    ):
        seen = out_of_memory
        before, after, gpu = seen["before"], seen["after"], seen["gpu"]
        status, failed = seen["failed"][0], seen["failed"][1] or {}
        record_property(
            f"out of memory, {seen['case']}: MiB left free", seen["left MiB"]
        )
        record_property(
            f"out of memory, {seen['case']}: the reply", (status, failed.get("error"))
        )
        others = {g: p for g, p in before["workers"].items() if g != gpu}
        next_status, next_reply = seen["next"]
        volumes = (
            [volume_of(p) for p in decoded_files(next_reply)] if next_reply else []
        )
        made = big_made[:1] if seen["kind"] == "volume" else big_made
        anchors = volumes if seen["kind"] == "volume" else volumes[::2]
        assert {
            "the decode with the GPU free": seen["worked"][0],
            "status": status,
            "the reply names it": "out of memory" in str(failed.get("error")).lower(),
            "entries of the cache left": after["entries"] - before["entries"],
            "folders left": after["folders"] - before["folders"],
            "the other GPUs' workers": {
                g: (after["workers"].get(g), after["memory"].get(p))
                for g, p in others.items()
            },
            "the next decode": next_status,
            "as analyze made it": as_analyze_made(anchors, made),
        } == {
            "the decode with the GPU free": 200,
            "status": 500,
            "the reply names it": True,
            "entries of the cache left": set(),
            "folders left": set(),
            "the other GPUs' workers": {
                g: (p, before["memory"].get(p)) for g, p in others.items()
            },
            "the next decode": 200,
            "as analyze made it": [True] * len(made),
        }

    @pytest.mark.whole_gpu
    @pytest.mark.gpu_tier("long")
    def test_its_worker_gives_the_memory_back_at_once(
        self, out_of_memory, record_property
    ):
        """While the other job still holds its GPU: the worker that ran out of memory
        holds what it held before the decode, or it has made way for a new one.
        """
        seen = out_of_memory
        before, after, gpu = seen["before"], seen["after"], seen["gpu"]
        pid = before["workers"][gpu]
        was = before["memory"].get(pid, {}).get(gpu)
        now = after["memory"].get(pid, {}).get(gpu)
        record_property(
            f"out of memory, {seen['case']}: its worker's MiB before and after",
            (was, now),
        )
        assert after["workers"].get(gpu) != pid or now == was, (was, now)

    @pytest.mark.whole_gpu
    @pytest.mark.gpu_tier("long")
    def test_a_worker_that_cannot_start_on_a_full_gpu_fails_its_decode_only(
        self, big, big_made, centres, chimerax, record_property
    ):
        """No room on the first GPU even for a decode worker's CUDA: the decode fails,
        saying so, and once the GPU is free again the next decode works (the worker
        that failed is replaced).
        """
        rows, _ = centres
        body = {"rows": rows[:1], "mode": "static", "chimerax_cpus": 1}
        route = EXPLORER
        with dash_app.create_app(workdir=big).test_client() as server:
            worked, _ = ask_from(server, route, body)  # the options are known
            decode_workers.stop()
            entries = set(particle_explorer._mrc_cache.entries)
            folders = set(os.listdir(session_root()))
            with GpuFiller(0, leave_mib=0) as filler:
                status, failed = ask_from(server, route, body)
                failed = failed or {}
                left = {
                    "entries": set(particle_explorer._mrc_cache.entries) - entries,
                    "folders": set(os.listdir(session_root())) - folders,
                }
            next_status, next_reply = ask_from(server, route, body)

        record_property("a full first GPU: MiB left free", filler.left_mib)
        record_property("a full first GPU: the reply", (status, failed.get("error")))
        volumes = (
            [volume_of(p) for p in decoded_files(next_reply)] if next_reply else []
        )
        assert {
            "the decode with the GPU free": worked,
            "status": status,
            "the reply names it": "out of memory" in str(failed.get("error")).lower(),
            "left": left,
            "the next decode": next_status,
            "as analyze made it": as_analyze_made(volumes, big_made[:1]),
        } == {
            "the decode with the GPU free": 200,
            "status": 500,
            "the reply names it": True,
            "left": {"entries": set(), "folders": set()},
            "the next decode": 200,
            "as analyze made it": [True],
        }


# ---------------------------------------------------------------------------
# The decodes as the server runs them
# ---------------------------------------------------------------------------


class TestTheDecodesAsTheServerRunsThem:
    """The server answers each request in a thread of its own, and works out the options
    analyze made a run's volumes with for the first decode that needs them, in the first
    GPU's decode worker. The tests of ``gpu_suite.py`` ask from the test's own thread,
    of a server in the test's process, which holds a GPU of its own: here requests come
    from threads of their own, and from a dashboard started in a process of its own.
    """

    @pytest.mark.gpu_tier("fast")
    def test_requests_at_once_from_fresh_threads_follow_options_worked_out_once(
        self, client, centres, analysed, caplog
    ):
        """One volume, a path on every GPU and the slice viewer's volume, asked at once,
        the run's options not yet worked out: they are worked out once, and every
        decode follows them.
        """
        rows, made = centres
        asked = {
            "one volume": (EXPLORER, {"rows": rows[:1], "mode": "static"}),
            "a path on every GPU": (TRAJECTORY, through(rows, job="fresh-threads")),
            "the slice viewer": (SLICES, {"row": rows[1]}),
        }
        replies = {}

        def ask_for(name: str) -> None:
            route, body = asked[name]
            server = client.application.test_client()
            replies[name] = ask_from(server, route, dict(body, chimerax_cpus=1))

        decode_workers.stop()
        threads = [threading.Thread(target=ask_for, args=(name,)) for name in asked]
        with decoding_on(GPUS), options_worked_out_here(caplog) as said:
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join(TIMEOUT_MS / 1000)
        statuses = {name: reply[0] for name, reply in replies.items()}
        one, path = (
            [volume_of(p) for p in decoded_files(replies[name][1])]
            for name in ("one volume", "a path on every GPU")
        )
        assert {
            "statuses": statuses,
            "worked out": sum("follow analyze's" in m for _, m in said),
            "followed": followed(said),
            "the particle's volume as analyze made it": as_analyze_made(
                one, [analysed[made[0]]]
            ),
            "the path's anchors as analyze made them": as_analyze_made(
                path[::2], [analysed[m] for m in made]
            ),
            "the slice viewer's box": replies["the slice viewer"][1].get("D"),
            "decode workers": sorted(decode_workers.pids()),
        } == {
            "statuses": dict.fromkeys(asked, 200),
            "worked out": 1,
            "followed": True,
            "the particle's volume as analyze made it": [True],
            "the path's anchors as analyze made them": [True] * len(made),
            "the slice viewer's box": int(analysed[made[0]].shape[0]),
            "decode workers": list(range(min(GPUS, len(path)))),
        }

    @pytest.mark.gpu_tier("normal")
    def test_a_fresh_dashboard_works_out_options_in_a_worker_and_holds_no_gpu(
        self,
        run,
        chimerax,
        centres,
        analysed,
        analysed_files,
        tmp_path,
        record_property,
    ):
        """``cryodrgn dashboard`` as a user starts it: its first decode, of one
        particle, works the options out in the first GPU's decode worker, the only one
        then; a path on every GPU and three requests at once follow them, in the same
        workers. nvidia-smi never lists the server itself, only its decode workers.
        """
        rows, made = centres
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        listed = []
        with Dashboard(run, tmp_dir=str(tmp), options=["-v"]) as dashboard:
            server = dashboard.answering().process.pid

            def seen() -> dict:
                held = on_the_gpus({server, *family(server)})
                listed.append(held)
                workers = dashboard.decode_workers()

                return {g: sorted(held.get(p, {})) for g, p in workers.items()}

            one = {"rows": rows[:1], "mode": "static", "chimerax_cpus": 1}
            statuses = [dashboard.ask(EXPLORER, one)[0]]
            after_one = seen()
            path_status, path = dashboard.ask(TRAJECTORY, through(rows, job="all"))
            statuses.append(path_status)
            workers = dashboard.decode_workers()
            after_path = seen()
            at_once = [
                in_a_thread(dashboard.ask, route, body)
                for route, body in (
                    (EXPLORER, dict(one, rows=rows[1:2])),
                    (SLICES, {"row": rows[2]}),
                    (TRAJECTORY, through(rows[::-1], job="reversed")),
                )
            ]
            for thread, _ in at_once:
                thread.join(TIMEOUT_MS / 1000)
            statuses += [reply.get("value", (None,))[0] for _, reply in at_once]
            after_all = seen()
            same_workers = dashboard.decode_workers() == workers
            kept = dashboard.ask(
                "/api/trajectory_save_volumes",
                {"volume_cache_id": path["volume_cache_id"], "out_dir": str(tmp_path)},
            )[1]["files"][::2]
            dashboard.process.send_signal(signal.SIGTERM)
            ended(dashboard.process, 120)
            said = dashboard.printed()

        record_property("a fresh dashboard: what nvidia-smi listed of it", listed)
        assert {
            "statuses": statuses,
            "the server on a GPU": any(server in held for held in listed),
            "workers after one volume": after_one,
            "workers after a path": after_path,
            "after three at once": after_all,
            "the same workers": same_workers,
            "options worked out": said.count("follow analyze's"),
            "anchors as analyze made them": as_analyze_made(
                [volume_of(p) for p in kept], [analysed[m] for m in made]
            ),
            "their files as analyze's": [header_of(p) for p in kept],
        } == {
            "statuses": [200] * 5,
            "the server on a GPU": False,
            "workers after one volume": {0: [0]},
            "workers after a path": {g: [g] for g in range(min(GPUS, 9))},
            "after three at once": {g: [g] for g in range(min(GPUS, 9))},
            "the same workers": True,
            "options worked out": 1,
            "anchors as analyze made them": [True] * len(made),
            "their files as analyze's": [header_of(analysed_files[m]) for m in made],
        }
