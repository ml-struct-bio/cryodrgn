"""Decoding volumes and drawing them with ChimeraX: what the pages ask the server for, and
what cannot be seen in a page.

The requests of the particle explorer's volume panel, the trajectory creator (catalog
volumes, volumes decoded along a path) and the volume landscape page, as the pages send
them: what each reply holds, what is refused and with which message, who may decode, how
ChimeraX is started and found, and what the user is told when it fails. The stand-ins of
``tests/dashboard/stand_ins.py`` replace ``cryodrgn eval_vol`` and the ChimeraX program,
as in ``test_dashboard_volumes.py``, where the same pages are driven by a user.

Starting ChimeraX: the one named in the header as a drawing began draws all of its
volumes, while another browser names another. The virtual display it draws on is the
server's one, which its render processes are told, also once it starts after a failed
start; its failures and its time limit.

Pages that draw at once:

- A render process that cannot start, also as a process left draws the drawing's first
  volume; a drawing interrupted.
- A start refused in the render pool, of a process or of its manager thread, with the
  dashboard stopped right after or a program ending without stopping it.
- A start refused as the render pool starts, which fails only its own page while another
  page's drawing starts the pool, and the processes it half started, ended as another
  page draws.
- A render pool whose manager thread died while a drawing waited in it. A dashboard
  stopped after a drawing took back its volumes from a full render pool.
- A render process killed while it draws, whose ChimeraX ends with it, and volumes under
  way in a pool that broke, drawn again only once its processes have ended, also when
  one of those marked them as failed as it ended, the drawing failing after one wait
  when they do not end, or once those of the new pool have ended when it breaks too.
  A drawing that has failed answered only once its volume under way in a pool that
  broke has ended, leaving no mark of its failure, and a volume's own failure told when
  it comes back after a broken pool's and a skipped volume's.
- The next drawing once the dashboard's temporary folder is removed after each render
  process drew in it, or while another page's render runs in it.

The specks hidden of each volume, and the warning of volumes that show nothing at their
contour level. The images saved again with Matplotlib, on several threads: each from a
figure of its own, none of pyplot's.
"""

import base64
import io
import json
import os
import queue
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
from contextlib import ExitStack, contextmanager, nullcontext
from functools import partial
from itertools import combinations
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from matplotlib.figure import Figure

from cryodrgn.dashboard import chimerax_animation, decode_workers, particle_explorer
from cryodrgn.dashboard.app import create_app
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_catalog
from cryodrgn.mrcfile import parse_mrc, write_mrc
from tests.dashboard.browser_support import keep_for_the_report
from tests.dashboard.conftest import DASHBOARD_ANALYZE_EPOCH
from tests.dashboard.stand_ins import (
    HOLD_DECODES,
    MARK_DECODES,
    THREAD_VARIABLES,
    FakeChimeraX,
    StandInDashboard,
    catalog_identity,
    decode_marks,
    fails_while,
    fake_chimerax,
    images_read,
    read_render,
    read_render_frames,
    read_stand_in_volume,
    stand_in_gpu,
    stand_in_xvfb,
    write_fake_chimerax,
    writes_no_volume,
)
from tests.dashboard.volumes_support import (
    ANALYZE,
    ANIMATIONS,
    Brake,
    CATALOG,
    EXPLORER,
    JobClock,
    SKETCH_VOLUMES,
    TRAJECTORY,
    after_turns,
    camera_of,
    direction,
    drgnai_run,
    latents,
    linked_run,
    nothing_to_show,
    rgb_hex,
    run_with_landscape,
    same_camera,
    same_direction,
    shown,
    sketch_volume,
    turns_once_round,
    unreadable,
)


# A path through four particles, as the trajectory creator's direct tab asks for it.
PATH = {"x": "PC1", "y": "PC2", "mode": "direct", "n_points": 0}
PATH_ROWS = [5, 9, 20, 31]


# One request per place where a user asks for ChimeraX images.
REQUESTS = {
    "explorer": (EXPLORER, {"rows": [3], "mode": "static"}),
    "catalog": (CATALOG, {"ids": ["kmeans:0"]}),
    "path": (
        TRAJECTORY,
        dict(
            PATH,
            anchor_indices=PATH_ROWS,
            render_backend="chimerax",
            view_matrix="camera 1,0,0,32,0,1,0,32,0,0,1,120",
        ),
    ),
    "landscape": (ANIMATIONS, {"vol_indices": [1], "mode": "cycle"}),
}


# ---------------------------------------------------------------------------
# The run, the stand-ins, and reading what ChimeraX was asked to draw
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def run_folder(dashboard_workdir, tmp_path_factory) -> str:
    """The fixture run under a path with a space in it, with analyze volumes of its own
    (tests damage one) and a volume landscape."""
    root = tmp_path_factory.mktemp("volumes run")
    return run_with_landscape(dashboard_workdir, str(root / "cryo out"))


@pytest.fixture(scope="module")
def run(run_folder):
    """The run as the dashboard loads it."""
    return load_experiment(run_folder)


@pytest.fixture(scope="module")
def catalog(run) -> dict:
    """Catalog id -> the identity an image of that volume carries."""
    return {
        entry["id"]: catalog_identity(entry["path"])
        for entry in discover_analyze_volume_catalog(run)
    }


@pytest.fixture(scope="module", autouse=True)
def _no_chimerax_but_the_fake():
    """Outside ``fake_chimerax`` no ChimeraX is known at all to the tests of this file:
    the machine's own one must never be started."""
    with pytest.MonkeyPatch.context() as env:
        env.delenv("CHIMERAX_PATH", raising=False)
        yield


@pytest.fixture(scope="class")
def stand_ins(run_folder):
    """The stand-in GPU and the fake ChimeraX, for the tests of one class."""
    with stand_in_gpu(run_folder) as gpu, fake_chimerax(gpu.zdim) as chimerax:
        yield SimpleNamespace(gpu=gpu, chimerax=chimerax, run=run_folder)


@pytest.fixture
def client(stand_ins):
    """A browser's requests to the dashboard, with no ChimeraX start counted yet."""
    stand_ins.chimerax.forget()
    with create_app(workdir=stand_ins.run).test_client() as flask_client:
        yield flask_client


def post(flask_client, url: str, /, **body):
    """Status and JSON of a POST. One ChimeraX CPU unless the body says otherwise: the
    dashboard then renders in this process, one volume after the other. The last of
    each route are kept for the report, should the test fail on what they drew."""
    asked = {"chimerax_cpus": 1, **body}
    reply = flask_client.post(url, json=asked)
    answer = reply.status_code, reply.get_json()
    keep_for_the_report(
        f"last-{url.rsplit('/', 1)[-1]}.json", {"asked": asked, "reply": answer}
    )
    return answer


def ask(flask_client, url: str, /, **body) -> dict:
    """The JSON of a POST that must succeed."""
    status, reply = post(flask_client, url, **body)
    assert status == 200, reply
    return reply


def position(render: dict) -> np.ndarray:
    return np.asarray(render["camera"]).reshape(3, 4)[:, 3]


def images_of(reply: dict) -> list:
    return [read_render(b) for b in reply["images"] if b is not None]


def frames_of(item: dict) -> list:
    return read_render_frames(item["gif_b64"])


def shared_framing(images: list) -> bool:
    """Whether the images of a trajectory share one scale and position: one camera,
    none fitted to its own volume (``view pad``), and each left whole, the drawing at
    the same place in images of one size (the page crops them all to one box)."""
    cameras = [np.asarray(i["camera"]) for i in images]

    return (
        all(same_camera(cameras[0], c) for c in cameras[1:])
        and all(i["fit"] is None for i in images)
        and len({tuple(i["pixels"]) for i in images}) == 1
        # Where the fake ChimeraX draws in a whole image: its middle 80%.
        and all(
            i["box"] == pytest.approx([0.1, 0.1, 0.9, 0.9], abs=0.01) for i in images
        )
    )


def commands_of(launch: dict, start: str) -> list:
    return [c for c in launch["commands"] if c.startswith(start)]


def gif_loop_ms(src: str) -> int:
    """How long one loop of a GIF takes."""
    from PIL import Image, ImageSequence

    with Image.open(io.BytesIO(base64.b64decode(src))) as img:
        return sum(f.info.get("duration", 0) for f in ImageSequence.Iterator(img))


def put_together_wrong(src: str, order) -> bytes:
    """A GIF of the reply's frames in another order, blank where ``order`` has None:
    as one put together from the wrong pictures would be."""
    from PIL import Image, ImageSequence

    with Image.open(io.BytesIO(base64.b64decode(src))) as img:
        frames = [frame.convert("RGB") for frame in ImageSequence.Iterator(img)]

    blank = Image.new("RGB", frames[0].size, "white")
    frames = [blank if n is None else frames[n] for n in order]
    out = io.BytesIO()
    frames[0].save(out, "GIF", save_all=True, append_images=frames[1:])

    return out.getvalue()


def read_until(read, wanted, request: threading.Thread, seconds: float = 20.0):
    """Read until ``wanted`` holds. Between two reads, wait for the request to end
    (50 ms at most), which would mean that it never will."""
    deadline = time.monotonic() + seconds
    while True:
        value = read()
        if wanted(value):
            return value
        request.join(0.05)
        assert request.is_alive() and time.monotonic() < deadline, value


def soon(probe, seconds: float = 60.0):
    """What ``probe()`` says once it holds, or after ``seconds``: it is asked every
    50 ms, for what another process does.
    """
    deadline = time.monotonic() + seconds
    pause = threading.Event()
    while True:
        value = probe()

        if value or time.monotonic() > deadline:
            return value

        pause.wait(0.05)


# Why a test runs on Linux only.
LINUX_ONLY = "the signal a process is sent as its parent ends is Linux's"


# ---------------------------------------------------------------------------
# Server replies: what the pages ask the server for, and what cannot be seen in a page
# ---------------------------------------------------------------------------


def refusals(table: dict):
    """One case per entry of ``table``: its name -> (request body, the error it gets)."""
    return pytest.mark.parametrize("body, error", table.values(), ids=list(table))


EXPLORER_REFUSALS = {
    "no rows": ({}, "No montage rows supplied."),
    "rows not numbers": ({"rows": ["a"]}, "Invalid row indices."),
    "too many rows": (
        {"rows": list(range(65))},
        "At most 64 montage cells are supported.",
    ),
    "unknown mode": (
        {"rows": [0], "mode": "movie"},
        'mode must be "static" or "animate".',
    ),
    "CPUs not a number": (
        {"rows": [0], "chimerax_cpus": "many"},
        "chimerax_cpus must be an integer.",
    ),
    "row beyond the run": (
        {"rows": [-1, 10**6]},
        "Invalid plot row indices for volume generation.",
    ),
    "animate before generate": (
        {"rows": [0], "mode": "animate"},
        "Animate requires volume_cache_id from Generate volumes.",
    ),
    "animate no cell": (
        {"rows": [0], "mode": "animate", "volume_cache_id": "x"},
        "cell_index is required for animate.",
    ),
    "cell not a number": (
        {"rows": [0], "mode": "gif", "volume_cache_id": "x", "cell_index": "a"},
        "cell_index must be an integer.",
    ),
    "animate CPUs none": (
        {
            "rows": [0],
            "mode": "gif",
            "volume_cache_id": "x",
            "cell_index": 0,
            "chimerax_cpus": None,
        },
        "chimerax_cpus must be an integer.",
    ),
    "frames not a number": (
        {
            "rows": [0],
            "mode": "gif",
            "volume_cache_id": "x",
            "cell_index": 0,
            "gif_frames": "many",
        },
        "gif_frames must be an integer.",
    ),
    "unknown cache id": (
        {"rows": [0], "mode": "gif", "volume_cache_id": "x", "cell_index": 0},
        "Unknown or expired volume cache id.",
    ),
}


class TestExplorerVolumeRequests:
    """The explorer's volume panel decodes the particles of its image grid ("Generate
    volumes"), then asks for a rotating GIF of each ("Animate volumes")."""

    def test_generate_then_animate(self, client, stand_ins, run):
        rows = [3, 7, 11]
        made = ask(client, EXPLORER, rows=rows, mode="static")
        stills = images_of(made)
        assert shown(stills) == rows == made["rows"]
        assert latents(stills) == pytest.approx(np.asarray(run.z)[rows], abs=1e-5)
        # As ChimeraX is asked to draw: its default blue at two sigma, soft light,
        # specks of up to 3 A removed (``TestSpecksHidden``); 500 pixels square,
        # cropped to the drawing.
        looks = {
            (i["color"], str(i["level"]), i["dust"], i["soft_light"]) for i in stills
        }
        assert looks == {("#6495ed", "{'sd': 2.0}", 3.0, True)}
        assert {
            (*i["pixels"], i["box"][0] < 0.08 < 0.92 < i["box"][2]) for i in stills
        } == {(500, 500, True)}
        # One view for the whole grid: the first volume's, pinned for the others.
        assert [i["view"] for i in stills] == ["orient", "matrix", "matrix"]
        assert all(same_camera(i["camera"], stills[0]["camera"]) for i in stills), [
            i["camera"] for i in stills
        ]
        # The decoded files stay on the server, under the id the reply gives.
        kept = particle_explorer._mrc_cache.entries[made["volume_cache_id"]]
        assert kept["rows"] == tuple(rows) and all(
            map(os.path.isfile, kept["vol_files"])
        )
        starts = stand_ins.chimerax.launches()
        assert [(c["commands"][0][:5], c["commands"][-1]) for c in starts] == [
            ("open ", "exit")
        ] * 3

        stand_ins.chimerax.forget()
        cache = dict(rows=rows, mode="animate", volume_cache_id=made["volume_cache_id"])
        gif = ask(client, EXPLORER, cell_index=1, gif_frames=8, **cache)["image"]
        frames = read_render_frames(gif)
        assert shown(frames) == [7] * 8 and [f["frame"] for f in frames] == list(
            range(8)
        )
        # Drawn as the grid's stills are, at two sigma, not at the level ChimeraX opens
        # a map at.
        assert [f["level"] for f in frames] == [stills[1]["level"]] * 8
        assert same_direction(frames[:1], np.eye(3)) and turns_once_round(frames)
        # Frames stay as ChimeraX drew them (in the middle 80%): cropped each to its own
        # drawing, the volume would jump from frame to frame. One loop takes 4 s.
        assert {tuple(f["box"]) for f in frames} == {(0.104, 0.104, 0.896, 0.896)}
        assert gif_loop_ms(gif) == 4000
        # One ChimeraX session draws all the frames of a GIF.
        (session,) = stand_ins.chimerax.launches()
        assert (len(session["saved"]), len(commands_of(session, "open "))) == (8, 1)
        # Nothing shows the view of a turning cell, so ChimeraX is not asked for it.
        assert [c for c in session["commands"] if c.strip() == "view matrix"] == []
        # Without a frame count: two frames per ChimeraX CPU, four at least.
        for cpus, count in ((1, 4), (3, 6)):
            gif = ask(client, EXPLORER, cell_index=0, chimerax_cpus=cpus, **cache)
            assert len(read_render_frames(gif["image"])) == count
        # The id serves the grid it was made for, and no other.
        other = dict(cache, rows=[3, 8, 11])
        assert {
            "other rows": post(client, EXPLORER, cell_index=0, **other)[1],
            "no such cell": post(client, EXPLORER, cell_index=3, **cache)[1],
        } == {
            "other rows": {"error": "Montage rows do not match cached volumes."},
            "no such cell": {"error": "cell_index out of range for cached volumes."},
        }

    def test_a_cell_of_the_grid_turns_as_a_sketch_volume_of_the_landscape_does(
        self, client, stand_ins, tmp_path
    ):
        """A volume of the explorer's grid and a sketch volume of the landscape turn
        in GIFs drawn alike: ChimeraX is given the same commands for both, but for the
        files their frames are saved in. (The explorer's GIF had a script of its own,
        which opened the map before setting the background, and set its colour once
        rather than before each frame.)
        """
        made = ask(client, EXPLORER, rows=[3], mode="static")
        token = made["volume_cache_id"]
        (volume,) = particle_explorer._mrc_cache.entries[token]["vol_files"]
        stand_ins.chimerax.forget()
        cell = dict(rows=[3], mode="animate", volume_cache_id=token, cell_index=0)
        ask(client, EXPLORER, gif_frames=4, **cell)
        sketch = {"vol_key": 0, "mrc_path": volume, "out_gif": f"{tmp_path}/vol.gif"}
        chimerax_animation.render_landscape_rotate_gifs(
            [sketch], gif_frames=4, chimerax_cpus=1
        )

        cell_gif, sketch_gif = (
            [re.sub(r"^save \S+", "save", command) for command in start["commands"]]
            for start in stand_ins.chimerax.launches()
        )
        assert cell_gif == sketch_gif

    def test_the_server_keeps_a_limited_number_of_decodes(
        self, client, monkeypatch: pytest.MonkeyPatch
    ):
        """The oldest decode makes room for a new one: its files go, and its id is
        refused with a message that sends the panel back to "Generate volumes"."""
        cache = particle_explorer._mrc_cache
        with cache.lock:
            for token in list(cache.entries):
                cache.evict_unlocked(token)
        monkeypatch.setattr(cache, "_max_entries", 2)
        ids, folders = [], []
        for row in (1, 2, 3):
            ids.append(
                ask(client, EXPLORER, rows=[row], mode="static")["volume_cache_id"]
            )
            folders.append(os.path.dirname(cache.entries[ids[-1]]["vol_files"][0]))
        assert len(set(ids)) == 3 and list(cache.entries) == ids[1:]
        assert [os.path.isdir(f) for f in folders] == [False, True, True]

        def animate(n: int):
            body = dict(rows=[n + 1], mode="animate", volume_cache_id=ids[n])
            return post(client, EXPLORER, cell_index=0, gif_frames=4, **body)

        gone = (400, {"error": "Unknown or expired volume cache id."})
        assert animate(0) == gone and animate(2)[0] == 200
        # A decode older than the time limit goes the same way.
        monkeypatch.setattr(cache, "_ttl_s", 0.0)
        assert animate(2) == gone and not os.path.isdir(folders[2])

    @refusals(EXPLORER_REFUSALS)
    def test_a_request_the_panel_cannot_make_is_refused(
        self, client, stand_ins, body, error
    ):
        """Refused with the reason, before ChimeraX starts. (Counts of CPUs or of frames
        that were not integers were refused in Python's words, and a null count of CPUs
        got a 500.)
        """
        assert post(client, EXPLORER, **body) == (400, {"error": error})
        assert stand_ins.chimerax.launches() == []

    def test_a_decode_that_leaves_no_volume_is_an_error_and_leaves_no_folder(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        from cryodrgn.dashboard.tempdirs import session_root

        monkeypatch.setattr(
            particle_explorer, "_decode_z_values_worker", writes_no_volume
        )
        before = sorted(os.listdir(session_root()))
        status, reply = post(client, EXPLORER, rows=[3, 7], mode="static")
        assert status == 500
        assert reply["error"].startswith("Expected 2 volumes, found 0 under ")
        assert sorted(os.listdir(session_root())) == before
        assert stand_ins.chimerax.launches() == []


class TestWhoMayDecode:
    """Decoding needs a GPU and the weights of the epoch shown."""

    @pytest.mark.parametrize("missing", ["GPU", "weights"])
    def test_without_them_every_decode_is_refused(self, run_folder, tmp_path, missing):
        from cryodrgn.dashboard import route_helpers

        folder, gpu = run_folder, nullcontext()
        if missing == "weights":
            weights = f"weights.{DASHBOARD_ANALYZE_EPOCH}.pkl"
            folder = linked_run(run_folder, str(tmp_path / "run"), without=(weights,))
            gpu = stand_in_gpu(folder)

        with gpu, pytest.MonkeyPatch.context() as machine:
            if missing == "GPU":  # whatever GPUs this machine has
                machine.setattr(
                    particle_explorer, "torch_cuda_available", lambda: False
                )

            with create_app(workdir=folder).test_client() as flask_client:
                replies = [
                    post(flask_client, EXPLORER, rows=[3], mode="static"),
                    post(flask_client, "/api/volume_viewer/decode", row=3),
                    post(flask_client, TRAJECTORY, **PATH, anchor_indices=PATH_ROWS),
                ]
        panel = {"error": route_helpers._EXPLORER_VOLUMES_INELIGIBLE_MSG}
        path = {"error": route_helpers._TRAJECTORY_INELIGIBLE_MSG}
        assert replies == [(400, panel), (400, panel), (400, path)]


REDRAW_REFUSALS = {
    "no id": ({}, "Missing volume_cache_id. Generate volumes first."),
    "unknown id": ({"volume_cache_id": "x"}, "Unknown or expired volume cache id."),
    "view matrix not text": (
        {"volume_cache_id": "x", "view_matrix": 5},
        "view_matrix must be a string.",
    ),
    "short view matrix": (
        {"volume_cache_id": "x", "view_matrix": "camera 1,2,3"},
        "ChimeraX view matrix must contain 12 numbers "
        "(optionally prefixed with 'camera').",
    ),
    "turns not a list": (
        {"volume_cache_id": "x", "view_turns": "x"},
        "view_turns must be a list of {axis, degrees} objects.",
    ),
    "unknown axis": (
        {"volume_cache_id": "x", "view_turns": [{"axis": "w", "degrees": 5}]},
        "Invalid ChimeraX view rotation axis: 'w'.",
    ),
    "degrees not a number": (
        {"volume_cache_id": "x", "view_turns": [{"axis": "x", "degrees": [5]}]},
        "view_turns degrees must be numbers.",
    ),
    "level not a number": (
        {"volume_cache_id": "x", "iso_level": "high"},
        "iso_level must be a finite number.",
    ),
    "CPUs not a number": (
        {"volume_cache_id": "x", "chimerax_cpus": "many"},
        "chimerax_cpus must be an integer.",
    ),
}


class TestDecodedPathRequests:
    """The trajectory creator decodes the points of a path ("Generate"), has ChimeraX
    draw them from the decoded files, and draws them again for another view, level or
    colour. One request can also do both, the renders overlapping the decode; no page
    asks for that."""

    @staticmethod
    def decode(flask_client, **more) -> dict:
        body = dict(PATH, anchor_indices=PATH_ROWS, render_backend="chimerax", **more)
        return ask(flask_client, TRAJECTORY, **body)

    @staticmethod
    def again(flask_client, token: str, **more):
        """Draw the decoded volumes of ``token`` again: status and reply."""
        body = dict(chimerax_rerender_only=True, render_backend="chimerax", **more)
        return post(flask_client, TRAJECTORY, volume_cache_id=token, **body)

    @pytest.mark.parametrize(
        "pipeline",
        [
            pytest.param("1", id="overlapping"),
            pytest.param("0", id="one after the other"),
        ],
    )
    def test_decode_and_draw_in_one_request(
        self, client, monkeypatch: pytest.MonkeyPatch, pipeline
    ):
        """``CRYODRGN_DASHBOARD_VOLUME_PIPELINE=0`` renders after the decode."""
        monkeypatch.setenv("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", pipeline)
        reply = self.decode(client, color="labels", decode_job_id="job-1")
        images = images_of(reply)
        assert shown(images) == PATH_ROWS == reply["traj_rows"]
        assert latents(images) == pytest.approx(np.array(reply["z_traj"]), abs=1e-5)
        assert [i["color"] for i in images] == reply["traj_marker_colors"]
        assert same_direction(images, np.eye(3))
        assert shared_framing(images)
        kept = particle_explorer._mrc_cache.entries[reply["volume_cache_id"]]
        assert (reply["render_backend"], kept["rows"]) == ("chimerax", (0, 1, 2, 3))
        # The job is forgotten once it is answered.
        progress = client.get("/api/trajectory_volumes_decode_progress?job_id=job-1")
        assert progress.get_json() == {
            "ok": False,
            "error": "Unknown or expired decode job.",
        }

    def test_a_decode_under_way_reports_its_progress_and_the_images_so_far(
        self, client, stand_ins
    ):
        """Two of four volumes are let through: the progress says so, and their two
        images are there to show, before the request is answered."""
        brake = stand_ins.gpu.hold = Brake()
        answer: dict = {}

        def decode() -> None:
            with client.application.test_client() as other:
                answer["reply"] = self.decode(
                    other, chimerax_cpus=2, decode_job_id="j2"
                )

        def read(what: str) -> dict:
            return client.get(f"/api/trajectory_volumes_{what}?job_id=j2").get_json()

        def two_drawn(snapshot: dict) -> bool:
            return snapshot.get("render_done") == 2

        request = threading.Thread(target=decode)
        request.start()
        try:
            brake.let_through(2)
            partial = read_until(lambda: read("partial"), two_drawn, request)
            progress = read_until(lambda: read("decode_progress"), two_drawn, request)
        finally:
            brake.let_through(100)
            request.join(60)
            stand_ins.gpu.hold = None
        assert progress == {
            **dict(ok=True, phase="pipeline", total=4, decode_done=2, render_done=2),
            **dict(done=2, percent=50.0, n_gpus=1, n_cpus=2, workers=1, rerender=False),
        }
        so_far = partial.pop("images")
        assert partial == dict(
            ok=True,
            total=4,
            decode_done=2,
            render_done=2,
            complete=False,
            view_matrix=None,
        )
        assert [s["index"] for s in so_far] == [0, 1]
        assert shown([read_render(s["b64"]) for s in so_far]) == PATH_ROWS[:2]
        assert shown(images_of(answer["reply"])) == PATH_ROWS
        assert (read("partial")["ok"], read("decode_progress")["ok"]) == (False, False)

    @pytest.mark.parametrize(
        "how", ["decoded and drawn at once", "decoded, then drawn", "drawn again"]
    )
    def test_the_progress_of_a_drawing_counts_the_cpus_it_draws_on(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch, how
    ):
        """Four volumes asked for on sixteen CPUs are drawn four at once: so the
        progress says, asked for while the first is drawn (held).
        """
        at_once = "1" if how == "decoded and drawn at once" else "0"
        monkeypatch.setenv("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", at_once)
        token = self.decode(client)["volume_cache_id"] if how == "drawn again" else None
        answer: dict = {}

        def draw() -> None:
            body = dict(chimerax_cpus=16, decode_job_id="cpus")
            with client.application.test_client() as other:
                if token:
                    answer["reply"] = self.again(other, token, **body)
                else:
                    answer["reply"] = (200, self.decode(other, **body))

        with stand_ins.chimerax.holding() as held:
            request = threading.Thread(target=draw)
            request.start()
            read_until(held.held, bool, request)
            progress = client.get("/api/trajectory_volumes_decode_progress?job_id=cpus")
            held.release()
            request.join(60)

        assert (answer["reply"][0], progress.get_json()["n_cpus"]) == (200, 4)

    def test_a_decode_that_runs_for_minutes_reports_its_progress_all_along(
        self, client, stand_ins, monkeypatch
    ):
        """Eleven minutes into a decode for the viewers of which no volume is done yet:
        the progress says so. (The server forgot a job ten minutes after it began.)
        """
        clock = JobClock(monkeypatch)
        brake = stand_ins.gpu.hold = Brake()
        answer: dict = {}
        job = GENERATE["decode_job_id"]
        polled = f"/api/trajectory_volumes_decode_progress?job_id={job}"

        def decode() -> None:
            with client.application.test_client() as other:
                answer["status"] = post(other, TRAJECTORY, **GENERATE)[0]

        request = threading.Thread(target=decode)
        request.start()
        try:
            read_until(
                lambda: client.get(polled).get_json(), lambda s: s["ok"], request
            )
            clock.ahead = 11 * 60.0
            later = client.get(polled).get_json()
        finally:
            brake.let_through(100)
            request.join(60)
            stand_ins.gpu.hold = None
        assert (later, answer) == (
            {
                **dict(ok=True, phase="decode", total=7, done=0, percent=0.0),
                **dict(workers=1, n_gpus=1, rerender=False),
            },
            {"status": 200},
        )

    def test_another_view_level_or_colour_is_drawn_from_the_decoded_files(self, client):
        token = self.decode(client)["volume_cache_id"]
        files = particle_explorer._mrc_cache.entries[token]["vol_files"]
        made_at = [os.path.getmtime(f) for f in files]

        status, turned = self.again(
            client, token, view_turns=[{"axis": "x", "degrees": 180}]
        )
        images = images_of(turned)
        assert (status, shown(images)) == (200, PATH_ROWS)
        assert same_direction(images, after_turns(("x", 180)))
        assert same_camera(camera_of(turned["view_matrix"]), images[0]["camera"])
        assert turned["view_turns"] == [{"axis": "x", "degrees": 180.0}]
        assert (turned["slot_indices"], turned["volume_cache_id"]) == (
            [0, 1, 2, 3],
            token,
        )
        # As the first images, one frame for all: the first volume's camera, no
        # volume fitted in its frame by itself and no image cut to its own drawing.
        assert shared_framing(images)

        # The view of that reply, sent back by the page with its next request.
        pinned = images_of(
            self.again(client, token, view_matrix=turned["view_matrix"])[1]
        )
        assert {i["view"] for i in pinned} == {"matrix"}
        assert same_direction(pinned, after_turns(("x", 180)))
        # A drag in the 3-D viewer, as one ChimeraX turn about its axis.
        dragged = [{"axis": "0.4,0.8,0.4472", "degrees": 27}]
        about = images_of(self.again(client, token, view_turns=dragged)[1])
        assert same_direction(about, after_turns(((0.4, 0.8, 0.4472), 27.0)))
        # Seen askew, the grid's box is fitted from further away: the images are
        # drawn larger, all alike (``trajectory_frame_dpi``).
        assert {tuple(i["size"]) for i in images} == {(700, 700)}
        assert {tuple(i["size"]) for i in about} == {(895, 895)}

        levelled = self.again(client, token, iso_level=0.42)[1]
        assert [i["level"] for i in images_of(levelled)] == [{"level": 0.42}] * 4
        assert levelled["iso_level"] == 0.42
        colours = ["#ff0000", None, "#00ff00", "#0000ff"]
        coloured = images_of(self.again(client, token, volume_colors=colours)[1])
        assert [i["color"] for i in coloured] == ["#ff0000", "#6495ed", *colours[2:]]
        assert [os.path.getmtime(f) for f in files] == made_at

    def test_only_the_points_asked_for_are_decoded_and_keep_their_places(self, client):
        """A path of seven points, of which the page has five already."""
        reply = self.decode(client, n_points=1, decode_indices=[1, 3])
        again = self.again(client, reply["volume_cache_id"])[1]
        assert [b is not None for b in reply["images"]] == [
            k in (1, 3) for k in range(7)
        ]
        assert again["slot_indices"] == [1, 3]
        for images in (images_of(reply), images_of(again)):
            # Halfway between two particles: no particle's own volume.
            assert shown(images) == [-1, -1]
            halfway = np.array(reply["z_traj"])[[1, 3]]
            assert latents(images) == pytest.approx(halfway, abs=1e-5)

    def test_volumes_decoded_for_the_slice_viewer_are_sent_drawn_and_saved_as_they_are(
        self, client, tmp_path
    ):
        """As the page decodes: nothing is drawn and no volume is sent back. The slice
        and 3-D viewers, ChimeraX and "Save volumes" then all take the decoded files."""
        from cryodrgn.mrcfile import parse_mrc

        body = dict(PATH, anchor_indices=PATH_ROWS, render_backend="vtk")
        made = ask(client, TRAJECTORY, **body, omit_volume_transfer=True)
        token = made["volume_cache_id"]
        files = particle_explorer._mrc_cache.entries[token]["vol_files"]
        assert made["volumes"] == [{"index": k, "decoded": True} for k in range(4)]

        sent = ask(
            client, TRAJECTORY, volumes_from_cache=True, volume_cache_id=token, **body
        )
        assert (
            [v["index"] for v in sent["volumes"]]
            == sent["slot_indices"]
            == [0, 1, 2, 3]
        )
        for volume, path in zip(sent["volumes"], files):
            size = volume["D"]
            voxels = np.frombuffer(base64.b64decode(volume["volume_b64"]), np.float32)
            core = (slice(size // 2 - 8, size // 2 + 8),) * 3
            decoded = np.asarray(parse_mrc(path)[0])
            assert np.array_equal(voxels.reshape(decoded.shape)[core], decoded[core])
        assert shown(images_of(self.again(client, token)[1])) == PATH_ROWS

        os.remove(files[2])
        out_dir = str(tmp_path / "kept volumes")
        save = dict(volume_cache_id=token, out_dir=out_dir)
        gone = "Cached volume files are no longer available. Regenerate first."
        assert post(client, "/api/trajectory_save_volumes", **save) == (
            400,
            {"error": gone},
        )

    @refusals(REDRAW_REFUSALS)
    def test_a_redraw_the_page_cannot_ask_for_is_refused(
        self, client, stand_ins, body, error
    ):
        """Refused with the reason, before ChimeraX starts. (Degrees of a turn that were
        not numbers got a 500, and a count of CPUs that was not an integer was refused
        in Python's words.)
        """
        assert self.again(client, body.pop("volume_cache_id", ""), **body) == (
            400,
            {"error": error},
        )
        assert stand_ins.chimerax.launches() == []

    def test_volumes_decoded_together_are_drawn_in_the_paths_order(
        self, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """The volumes that one look at a decode's folder finds are taken in the order
        of the path, whatever order the file system lists them in (GPFS lists them in
        no order of their names).
        """
        for i in (1, 2, 3, 10):
            (tmp_path / f"vol_{i:03d}.mrc").write_bytes(b"")
        listed = os.scandir

        @contextmanager
        def backwards(path):
            with listed(path) as entries:
                yield iter(sorted(entries, key=lambda e: e.name, reverse=True))

        monkeypatch.setattr(particle_explorer.os, "scandir", backwards)
        found = particle_explorer._scan_decoded_mrc_paths(str(tmp_path))

        assert list(found) == [0, 1, 2, 9]  # the indices from 0, as the slots


# The points of a path decoded for the viewers, as the trajectory creator's Generate
# asks for them, and the explorer's grid of three particles, as the explorer asks.
GENERATE = dict(
    PATH,
    anchor_indices=PATH_ROWS,
    n_points=1,
    render_backend="vtk",
    omit_volume_transfer=True,
    decode_job_total=7,
    decode_job_id="generate",
)
GRID = {"rows": [3, 7, 11], "mode": "static", "chimerax_cpus": 16}

# Decodes on a machine with two GPUs, and the GPU of each volume: several volumes are
# shared out in runs of neighbours, a share a GPU, and one volume is decoded on the
# first GPU. No page asks for a path decoded and drawn at once
# (``TestDecodedPathRequests``).
SHARED_OUT = {
    "a path, for the viewers": (TRAJECTORY, GENERATE, [0, 0, 0, 0, 1, 1, 1]),
    "a path, decoded and drawn at once": (
        TRAJECTORY,
        dict(PATH, anchor_indices=PATH_ROWS, n_points=1, render_backend="chimerax"),
        [0, 0, 0, 0, 1, 1, 1],
    ),
    "the explorer's grid": (EXPLORER, GRID, [0, 0, 1]),
    "one particle": (EXPLORER, dict(GRID, rows=[3]), [0]),
}


@pytest.fixture(scope="class")
def two_stand_in_gpus(run_folder):
    """Two stand-in GPUs and the fake ChimeraX, for the tests of one class."""
    with stand_in_gpu(run_folder, gpus=2) as gpu, fake_chimerax(gpu.zdim):
        yield SimpleNamespace(gpu=gpu, run=run_folder)


class TestDecodesSharedOutBetweenGpus:
    """On a machine with two GPUs or more the server shares a decode of several volumes
    out between its decode workers, one share a GPU: what it sends them has to be
    picklable, and each share has to come back in its place. Two stand-in GPUs decode
    here.
    """

    @pytest.mark.parametrize("asked", list(SHARED_OUT))
    def test_each_share_is_decoded_on_a_gpu_of_its_own_and_comes_back_in_its_place(
        self, two_stand_in_gpus, run, monkeypatch: pytest.MonkeyPatch, asked
    ):
        """The path decoded and drawn at once is drawn as the shares come back."""
        url, body, gpus = SHARED_OUT[asked]
        monkeypatch.setenv("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", "1")
        with create_app(workdir=two_stand_in_gpus.run).test_client() as flask_client:
            reply = ask(flask_client, url, **body)

        if url == TRAJECTORY:
            points = np.array(reply["z_traj"])
        else:
            points = np.asarray(run.z)[body["rows"]]

        kept = particle_explorer._mrc_cache.entries[reply["volume_cache_id"]]
        zdim = two_stand_in_gpus.gpu.zdim
        decoded = [read_stand_in_volume(path, zdim) for path in kept["vol_files"]]
        assert [volume["gpu"] for volume in decoded] == gpus
        assert np.array([volume["z"] for volume in decoded]) == pytest.approx(
            points, abs=1e-5
        )

        if "images" in reply:  # what ChimeraX drew, slot by slot
            assert latents(images_of(reply)) == pytest.approx(points, abs=1e-5)

    def test_a_render_between_two_decodes_keeps_the_decode_workers(
        self, two_stand_in_gpus, monkeypatch: pytest.MonkeyPatch
    ):
        """A path decoded for the viewers, drawn again on four CPUs, then decoded
        reversed: the second decode is given the workers of the first. The drawing is
        done by processes of its own.
        """
        for variable in THREAD_VARIABLES:
            monkeypatch.delenv(variable, raising=False)
        decode_workers.stop()
        again = dict(GENERATE, anchor_indices=PATH_ROWS[::-1], decode_job_id="again")
        with create_app(workdir=two_stand_in_gpus.run).test_client() as flask_client:
            first = ask(flask_client, TRAJECTORY, **GENERATE)
            before = decode_workers.pids()
            ask(
                flask_client,
                TRAJECTORY,
                render_backend="chimerax",
                chimerax_rerender_only=True,
                volume_cache_id=first["volume_cache_id"],
                chimerax_cpus=4,
            )
            ask(flask_client, TRAJECTORY, **again)
            after = decode_workers.pids()
        assert len(before) == 2 and after == before

    def test_a_failed_share_of_one_decode_leaves_another_decode_alone(
        self, two_stand_in_gpus, run_folder, dashboard_workdir, tmp_path
    ):
        """Two pages decode at once on two GPUs, of two runs: while the first's second
        share is under way (held), a share of the second fails. The first is answered
        with its volumes, the second with the failure.
        """
        from tests.dashboard.stand_ins import FAIL_DECODES, HOLD_DECODES

        first = linked_run(dashboard_workdir, str(tmp_path / "first"))
        second = linked_run(dashboard_workdir, str(tmp_path / "second"))
        with open(os.path.join(first, HOLD_DECODES), "w") as fh:
            fh.write("1")
        open(os.path.join(second, FAIL_DECODES), "w").close()
        replies = {}

        def decode(name: str, folder: str) -> None:
            with create_app(workdir=folder).test_client() as flask_client:
                body = dict(GENERATE, decode_job_id=name)
                replies[name] = post(flask_client, TRAJECTORY, **body)[0]

        held = threading.Thread(target=decode, args=("first", first))
        held.start()
        try:
            ends = time.monotonic() + 60
            while time.monotonic() < ends and (
                not any(n.startswith("held_") for n in os.listdir(first))
            ):
                held.join(0.05)  # which would mean that it is never held
            decode("second", second)
            answered = dict(replies)  # while the first's second share is held
        finally:
            os.remove(os.path.join(first, HOLD_DECODES))
            held.join(60)
        assert answered == {"second": 500} and replies == {"second": 500, "first": 200}


@pytest.fixture(scope="module")
def drgnai_run_folder(dashboard_workdir, run, tmp_path_factory) -> str:
    """The fixture run as a ``cryodrgn abinit`` (DRGN-AI) run: a small DRGN-AI decoder
    of random weights in place of its own, and the configuration that marks such a run
    (``data_norm_mean``).
    """
    params = {
        "resolution": 17,
        "z_dim": int(np.asarray(run.z).shape[1]),
        "n_layers": 1,
        "hidden_dim": 8,
        "pe_type": "gaussian",
        "pe_dim": 4,
        "feat_sigma": 0.5,
        "domain": "hartley",
    }
    root = tmp_path_factory.mktemp("drgnai run")

    return drgnai_run(dashboard_workdir, str(root / "out"), params=params)


class TestADrgnaiRunOnTwoGpus:
    """The dashboard decodes a ``cryodrgn abinit`` (DRGN-AI) run with its own code, not
    with ``eval_vol``: here ``stand_in_gpu`` only says how many GPUs there are, and the
    decode runs for real, on the CPU. On two GPUs the path is shared out between two
    decode workers, and its volumes are those decoded on one GPU, each in its place.
    """

    def test_a_path_decoded_on_two_gpus_is_the_path_decoded_on_one(
        self, drgnai_run_folder, monkeypatch: pytest.MonkeyPatch
    ):
        import torch

        folder = drgnai_run_folder
        # No GPU here, nor in the decode workers, which are started anew.
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
        monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "")
        decoded = {}
        decode_workers.stop()
        try:
            for gpus in (1, 2):
                with stand_in_gpu(folder, gpus=gpus):
                    with create_app(workdir=folder).test_client() as flask_client:
                        reply = ask(flask_client, TRAJECTORY, **GENERATE)
                kept = particle_explorer._mrc_cache.entries[reply["volume_cache_id"]]
                volumes = [parse_mrc(path)[0] for path in kept["vol_files"]]
                decoded[gpus] = np.stack([np.asarray(v) for v in volumes])
        finally:
            decode_workers.stop()

        np.testing.assert_allclose(decoded[2], decoded[1], rtol=1e-5, atol=1e-6)
        # No two points share a volume, so one in another's place would show.
        apart = [np.abs(a - b).max() for a, b in combinations(decoded[1], 2)]
        assert min(apart) > 1e-4


# Runs small enough to decode on the CPU at once: a box of 32, layers of 16, random
# weights. Their CTF parameters are of images of 30 pixels of 1.25 A, for which analyze
# gives its volumes a pixel size of 1.171875 A when it is not given one.
SMALL_BOX = 32
SMALL_EPOCH = 0
CTF_APIX = round(1.25 * 30 / SMALL_BOX, 6)

# What ``cryodrgn analyze`` may be told about its volumes (it passes them on to
# ``cryodrgn eval_vol``), and the pixel size it then writes in their header.
ANALYZED_WITH = {
    "no option": {},
    "flipped": {"flip": True},
    "inverted": {"invert": True},
    "flipped and inverted": {"flip": True, "invert": True},
    "a pixel size": {"Apix": 2.5},
    "a smaller box": {"downsample": 16},
    "cropped": {"crop": 24},
    "a smaller box, cropped": {"downsample": 24, "crop": 16},
    "low-pass filtered": {"low_pass": 6.0},
    "low-pass filtered and cropped": {"low_pass": 6.0, "crop": 24},
    "all of them": {
        "Apix": 2.5,
        "flip": True,
        "invert": True,
        "downsample": 24,
        "low_pass": 9.0,
        "crop": 20,
    },
}


# What analyze may have made a run's volumes with, for the command that restores its PC1
# volumes: options that the volumes' headers show, and options only their values show.
RESTORED = {
    "a pixel size, numbered from 0": {"Apix": 2.5, "vol_start_index": 0},
    "a smaller box, cropped": {"downsample": 24, "crop": 16},
    "all of them": ANALYZED_WITH["all of them"],
}


def small_classic_run(dashboard_workdir, folder, *, seed: int = 0, ctf: bool = True):
    """What a decode needs of a classic run of ``SMALL_BOX`` (``DecodeRun``): the
    fixture run's configuration with smaller layers, and random weights.
    """
    import torch
    import yaml

    from cryodrgn import utils
    from cryodrgn.models import HetOnlyVAE

    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(dashboard_workdir, "config.yaml")) as fh:
        configs = yaml.safe_load(fh)
    configs["dataset_args"]["ctf"] = None

    if ctf:
        params = np.zeros((3, 9), dtype=np.float32)
        params[:, :2] = (30, 1.25)
        utils.save_pkl(params, os.path.join(folder, "ctf.pkl"))
        configs["dataset_args"]["ctf"] = os.path.join(folder, "ctf.pkl")

    configs["lattice_args"]["D"] = SMALL_BOX + 1
    configs["model_args"].update(
        qlayers=1, qdim=16, players=1, pdim=16, enc_mask=SMALL_BOX // 2
    )
    with open(os.path.join(folder, "config.yaml"), "w") as fh:
        yaml.safe_dump(configs, fh)
    torch.manual_seed(seed)
    model, _ = HetOnlyVAE.load(os.path.join(folder, "config.yaml"))
    weights = os.path.join(folder, f"weights.{SMALL_EPOCH}.pkl")
    torch.save({"model_state_dict": model.state_dict()}, weights)
    zdim = int(configs["model_args"]["zdim"])

    return particle_explorer.DecodeRun(str(folder), SMALL_EPOCH, zdim, configs)


def analyzed(run, analyze_dir: str, *, skip_vol: bool = False, **options):
    """The k-means folder of a run as ``cryodrgn analyze`` makes it, given ``options``
    of its volumes: two points of the latent space and, unless ``skip_vol``, their
    volumes, made with the real ``cryodrgn eval_vol`` on the CPU. ``exp`` stands for
    the loaded run (``volume_options_of`` reads where analyze's volumes are of it,
    and the folder a dashboard was started in: none here).
    """
    from cryodrgn import analysis

    folder = os.path.join(analyze_dir, "kmeans2")
    os.makedirs(folder)
    points = np.random.default_rng(3).normal(size=(2, run.zdim))
    np.savetxt(os.path.join(folder, "z_values.txt"), points)

    if not skip_vol:
        options.setdefault("Apix", CTF_APIX)
        analysis.gen_volumes(
            os.path.join(run.workdir, f"weights.{run.epoch}.pkl"),
            os.path.join(run.workdir, "config.yaml"),
            os.path.join(folder, "z_values.txt"),
            folder,
            **options,
        )

    exp = SimpleNamespace(analyze_dir=analyze_dir, kmeans_dir=folder, start_folder=None)

    return exp, points


def made_again(run, options, point, folder: str) -> str:
    """The volume at ``point`` decoded as the dashboard decodes it, with ``options``
    (on the CPU: ``eval_vol`` with no device).
    """
    from cryodrgn import analysis

    os.makedirs(folder)
    np.savetxt(os.path.join(folder, "z.txt"), np.reshape(point, (1, -1)))

    if particle_explorer._is_drgnai_config(run.train_configs):
        particle_explorer._decode_z_values_drgnai(
            replace(run, options=options), np.reshape(point, (1, -1)), folder
        )
    else:
        analysis.gen_volumes(
            os.path.join(run.workdir, f"weights.{run.epoch}.pkl"),
            os.path.join(run.workdir, "config.yaml"),
            os.path.join(folder, "z.txt"),
            folder,
            **options.gen_volumes_kwargs(),
        )

    return os.path.join(folder, "vol_001.mrc")


def same_volume(path: str, other: str) -> None:
    """Two volumes of the same values, pixel size, box and origin."""
    (data, header), (other_data, other_header) = parse_mrc(path), parse_mrc(other)
    assert (header.apix, header.fields["nx"], header.origin) == (
        other_header.apix,
        other_header.fields["nx"],
        other_header.origin,
    )
    scale = float(np.abs(other_data).max())
    np.testing.assert_allclose(data, other_data, rtol=1e-5, atol=1e-5 * scale)


@pytest.fixture
def few_torch_threads():
    """At most four threads for torch's operations: a small decode takes 0.1 s on the
    CPU so, and 15 s with a thread per CPU of a busy machine.
    """
    import torch

    before = torch.get_num_threads()
    torch.set_num_threads(min(before, 4))
    yield
    torch.set_num_threads(before)


@pytest.mark.usefixtures("few_torch_threads")
class TestDecodesFollowAnalyze:
    """A decoded volume comes out as analyze's own would: analyze keeps no record of the
    options it made its volumes with, so the dashboard reads them off one of its
    volumes (the pixel size, box and origin in its header) and reproduces it from a
    decode of its point (a flip, an inversion and a low-pass filter). Here the decodes
    run for real, on the CPU, of small runs.
    """

    def test_a_volume_of_analyzes_that_is_gone_is_passed_over(self, tmp_path):
        """The first volume of a k-means folder is a link to a file that is gone: the
        options are read off the second, at its own point.
        """
        from cryodrgn.dashboard.analyze_volume_options import analyze_volume_probe

        kmeans = tmp_path / "analyze.0" / "kmeans2"
        kmeans.mkdir(parents=True)
        np.savetxt(kmeans / "z_values.txt", [[0.0, 1.0], [2.0, 3.0]])
        (kmeans / "vol_000.mrc").symlink_to(tmp_path / "gone.mrc")
        write_mrc(str(kmeans / "vol_001.mrc"), np.zeros((4, 4, 4), np.float32))
        path, z = analyze_volume_probe(str(kmeans.parent), first=(str(kmeans),))

        assert (os.path.basename(path), z.tolist()) == ("vol_001.mrc", [2.0, 3.0])

    @pytest.mark.parametrize("given", list(ANALYZED_WITH))
    def test_the_options_analyze_was_given_are_found_and_followed(
        self, dashboard_workdir, tmp_path, given
    ):
        from cryodrgn.dashboard.analyze_volume_options import VolumeOptions

        options = dict(ANALYZED_WITH[given])
        run = small_classic_run(dashboard_workdir, tmp_path / "run")
        exp, points = analyzed(run, str(tmp_path / "analyze.0"), **options)
        found = particle_explorer.volume_options_of(exp, run)

        low_pass = options.pop("low_pass", None)
        wanted = VolumeOptions(apix=options.pop("Apix", CTF_APIX), **options)
        assert replace(found, low_pass=None) == wanted
        assert (found.low_pass is None) == (low_pass is None)
        # Analyze's volume of another point, decoded with them.
        again = made_again(run, found, points[1], str(tmp_path / "again"))
        same_volume(again, os.path.join(exp.kmeans_dir, "vol_002.mrc"))

    def test_a_drgnai_runs_volumes_follow_its_pixel_size_and_contrast(
        self, dashboard_workdir, tmp_path
    ):
        """analyze makes a DRGN-AI run's volumes with its own code, which takes only
        these two of its options.
        """
        import torch
        import yaml

        from cryodrgn import models_ai
        from cryodrgn.analysis_drgnai import VolumeGenerator
        from cryodrgn.dashboard.analyze_volume_options import VolumeOptions
        from cryodrgn.lattice import Lattice

        params = dict(
            resolution=17,
            z_dim=4,
            n_layers=1,
            hidden_dim=8,
            pe_type="gaussian",
            pe_dim=4,
            feat_sigma=0.5,
            domain="hartley",
        )
        torch.manual_seed(1)
        decoder = models_ai.HyperVolume(**params).eval()
        os.makedirs(tmp_path / "run")
        torch.save(
            {
                "hypervolume_params": params,
                "hypervolume_state_dict": decoder.state_dict(),
                "output_mask_radius": 8,
            },
            tmp_path / "run" / "weights.0.pkl",
        )
        with open(os.path.join(dashboard_workdir, "config.yaml")) as fh:
            configs = yaml.safe_load(fh)
        configs.update(data_norm_mean=0.0, data_norm_std=2.0)
        with open(tmp_path / "run" / "config.yaml", "w") as fh:
            yaml.safe_dump(configs, fh)
        run = particle_explorer.DecodeRun(str(tmp_path / "run"), 0, 4, configs)

        folder = tmp_path / "analyze.0" / "kmeans2"
        points = np.random.default_rng(3).normal(size=(2, 4))
        made = VolumeGenerator(
            decoder, Lattice(17, extent=0.5), 4, True, 8, data_norm=(0.0, 2.0), apix=1.7
        )
        made.gen_volumes(str(folder), points)
        exp = SimpleNamespace(
            analyze_dir=str(folder.parent), kmeans_dir=str(folder), start_folder=None
        )
        found = particle_explorer.volume_options_of(exp, run)

        assert found == VolumeOptions(apix=1.7, invert=True)
        again = made_again(run, found, points[1], str(tmp_path / "again"))
        same_volume(again, str(folder / "vol_002.mrc"))

    def test_a_run_analyze_made_no_volume_of_is_decoded_with_its_defaults(
        self, dashboard_workdir, tmp_path
    ):
        """``--skip-vol``: the CTF's pixel size, scaled to the training box; without CTF
        parameters, 1 A.
        """
        from cryodrgn.dashboard.analyze_volume_options import VolumeOptions

        found = {}
        for ctf in (True, False):
            run = small_classic_run(dashboard_workdir, tmp_path / f"{ctf}", ctf=ctf)
            exp, _ = analyzed(run, str(tmp_path / f"{ctf}" / "a"), skip_vol=True)
            found[ctf] = particle_explorer.volume_options_of(exp, run)

        assert found == {
            True: VolumeOptions(apix=CTF_APIX),
            False: VolumeOptions(apix=1.0),
        }

    def test_the_decode_of_analyzes_point_leaves_no_folder_behind(
        self, dashboard_workdir, tmp_path
    ):
        """It runs in the first GPU's decode worker, which may be stopped at any moment
        (``SIGKILL``), with none of its own exit hooks: it writes in a folder of the
        server's, which the server removes.
        """
        from cryodrgn.dashboard.analyze_volume_options import VolumeOptions

        run = small_classic_run(dashboard_workdir, tmp_path / "run")
        exp, _ = analyzed(run, str(tmp_path / "analyze.0"))
        decode_workers.stop()
        found = particle_explorer.volume_options_of(exp, run)
        worker = decode_workers.pids()[0]
        decode_workers.stop()
        left = [
            name
            for name in os.listdir(tempfile.gettempdir())
            if name.startswith("cryodrgn_dashboard_") and f"_{worker}_" in name
        ]

        assert (found, left) == (VolumeOptions(apix=CTF_APIX), [])

    @pytest.mark.parametrize(
        "decoded", [False, True], ids=["no decode yet", "after a decode"]
    )
    @pytest.mark.parametrize("given", list(RESTORED))
    def test_the_command_that_restores_pc1_volumes_remakes_analyzes(
        self,
        dashboard_workdir,
        tmp_path,
        monkeypatch: pytest.MonkeyPatch,
        given,
        decoded,
    ):
        """The trajectory creator's catalog offers it when the PC1 volumes are gone. It
        carries the options decodes follow: those a decode has worked out, else those
        analyze's headers show. The volumes it makes are analyze's, in their headers
        always, in their values unless analyze flipped, inverted or filtered them and
        no decode has said so yet.
        """
        import argparse
        import shlex

        from cryodrgn import analysis
        from cryodrgn.commands import eval_vol
        from cryodrgn.dashboard.volume_slice_viewer import analyze_pc1_volume_status

        options = {"Apix": CTF_APIX, **RESTORED[given]}
        run = small_classic_run(dashboard_workdir, tmp_path / "run")
        analyze_dir = os.path.join(run.workdir, f"analyze.{SMALL_EPOCH}")
        made, _ = analyzed(run, analyze_dir, **options)
        pc1, gone = os.path.join(analyze_dir, "pc1"), str(tmp_path / "gone")
        os.makedirs(pc1)
        points = np.random.default_rng(5).normal(size=(3, run.zdim))
        np.savetxt(os.path.join(pc1, "z_values.txt"), points)
        weights = os.path.join(run.workdir, f"weights.{SMALL_EPOCH}.pkl")
        config = os.path.join(run.workdir, "config.yaml")
        zfile = os.path.join(pc1, "z_values.txt")
        analysis.gen_volumes(weights, config, zfile, pc1, **options)
        shutil.copytree(pc1, gone, ignore=shutil.ignore_patterns("*.txt"))
        for name in os.listdir(gone):
            os.remove(os.path.join(pc1, name))
        exp = SimpleNamespace(
            workdir=run.workdir,
            epoch=SMALL_EPOCH,
            analyze_dir=analyze_dir,
            kmeans_dir=made.kmeans_dir,
            z=np.zeros((1, run.zdim)),
            train_configs=run.train_configs,
            start_folder=None,
        )

        if decoded:
            particle_explorer.volume_options_of(exp, run)

        command = analyze_pc1_volume_status(exp)["restore_command"]
        folder, _, restore = command.partition(" && ")
        monkeypatch.chdir(shlex.split(folder)[1])
        parser = argparse.ArgumentParser()
        eval_vol.add_args(parser)
        eval_vol.main(parser.parse_args(shlex.split(restore)[2:]))
        names = sorted(os.listdir(gone))
        remade = sorted(name for name in os.listdir(pc1) if name.endswith(".mrc"))
        pairs = [
            (parse_mrc(os.path.join(pc1, name)), parse_mrc(os.path.join(gone, name)))
            for name in names
            if name in remade
        ]

        def header(read) -> tuple:
            return read[1].apix, read[1].fields["nx"], read[1].origin

        def values(read, other) -> bool:
            scale = float(np.abs(other[0]).max())

            return read[0].shape == other[0].shape and np.allclose(
                read[0], other[0], rtol=1e-5, atol=1e-5 * scale
            )

        assert {
            "files": remade,
            "headers": [header(a) == header(b) for a, b in pairs],
            "values": [values(a, b) for a, b in pairs],
        } == {
            "files": names,
            "headers": [True] * 3,
            "values": [decoded or given != "all of them"] * 3,
        }

    def test_the_command_reads_the_ctf_parameters_until_the_options_are_known(
        self, dashboard_workdir, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """Every volume of analyze's deleted, the PC1 traversal kept: the command each
        catalog request offers carries analyze's defaults, read off the CTF parameters
        until a decode has worked them out, and not after.
        """
        from cryodrgn import utils
        from cryodrgn.dashboard.volume_slice_viewer import analyze_pc1_volume_status

        run = small_classic_run(dashboard_workdir, tmp_path / "run")
        analyze_dir = os.path.join(run.workdir, f"analyze.{SMALL_EPOCH}")
        made, points = analyzed(run, analyze_dir, skip_vol=True)
        os.makedirs(os.path.join(analyze_dir, "pc1"))
        np.savetxt(os.path.join(analyze_dir, "pc1", "z_values.txt"), points)
        exp = SimpleNamespace(
            workdir=run.workdir,
            epoch=SMALL_EPOCH,
            analyze_dir=analyze_dir,
            kmeans_dir=made.kmeans_dir,
            z=np.zeros((1, run.zdim)),
            train_configs=run.train_configs,
            start_folder=None,
        )
        read, load_pkl = [], utils.load_pkl
        monkeypatch.setattr(utils, "load_pkl", lambda f: read.append(f) or load_pkl(f))
        offered = [analyze_pc1_volume_status(exp)["restore_command"]]
        particle_explorer.volume_options_of(exp, run)  # as the first decode does
        offered += [analyze_pc1_volume_status(exp)["restore_command"] for _ in range(2)]

        assert offered[0].endswith(f" --Apix {CTF_APIX}")
        assert (offered, read) == (
            [offered[0]] * 3,
            [run.train_configs["dataset_args"]["ctf"]] * 2,
        )

    def test_a_volume_its_point_does_not_decode_to_gives_only_what_its_header_holds(
        self, dashboard_workdir, tmp_path, caplog
    ):
        """Volumes of other weights: their pixel size, box and crop are followed, and
        the log says why the rest is not.
        """
        from cryodrgn.dashboard.analyze_volume_options import VolumeOptions

        other = small_classic_run(dashboard_workdir, tmp_path / "other", seed=5)
        exp, _ = analyzed(
            other, str(tmp_path / "a"), flip=True, invert=True, downsample=24, crop=16
        )
        run = small_classic_run(dashboard_workdir, tmp_path / "run")
        with caplog.at_level("WARNING", logger=particle_explorer.__name__):
            found = particle_explorer.volume_options_of(exp, run)

        assert found == VolumeOptions(apix=CTF_APIX, downsample=24, crop=16)
        assert "does not reproduce it" in caplog.text

    def test_a_decode_whose_options_cannot_be_worked_out_fails_until_they_can(
        self, run_folder, run, monkeypatch: pytest.MonkeyPatch, tmp_path
    ):
        """The decode of analyze's point fails (the GPU is out of memory, say): the
        decode that asked fails too, saying why, rather than decode otherwise than
        analyze did. The next decode works the options out again.
        """
        monkeypatch.setattr(particle_explorer, "_OPTIONS_OF_RUNS", {})
        marker = tmp_path / "fails once"
        marker.touch()
        one = dict(GRID, rows=[3])
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(gpu.zdim):
            probe = particle_explorer._decode_raw_volume  # the stand-in GPU's
            failing_once = partial(fails_while, str(marker), probe)
            with pytest.MonkeyPatch.context() as mp:
                mp.setattr(particle_explorer, "_decode_raw_volume", failing_once)
                with create_app(workdir=run_folder).test_client() as flask_client:
                    status, failed = post(flask_client, EXPLORER, **one)
                    worked = ask(flask_client, EXPLORER, **one)
        kept = particle_explorer._mrc_cache.entries[worked["volume_cache_id"]]
        decoded = read_stand_in_volume(kept["vol_files"][0], gpu.zdim)
        probed = os.path.join(run.kmeans_dir, "vol_001.mrc")
        assert (status, failed["error"]) == (
            500,
            f"Could not work out the options analyze made {probed} with, which "
            "decodes follow: CUDA out of memory",
        )
        assert decoded["options"]["apix"] == 0.46875

    @pytest.mark.parametrize("gpus", [1, 2], ids=["one GPU", "two GPUs"])
    def test_the_fixture_runs_decodes_carry_analyzes_pixel_size(
        self, run_folder, run, gpus
    ):
        """analyze gave the fixture run's volumes the CTF's pixel size (0.46875 A), not
        1 A: so do the decodes of the explorer and of a path, on each GPU.
        """
        made = parse_mrc(os.path.join(run.kmeans_dir, "vol_001.mrc"))[1].apix
        with stand_in_gpu(run_folder, gpus=gpus) as gpu, fake_chimerax(gpu.zdim):
            with create_app(workdir=run_folder).test_client() as flask_client:
                replies = [
                    ask(flask_client, EXPLORER, **GRID),
                    ask(flask_client, TRAJECTORY, **GENERATE),
                ]
        kept = [
            particle_explorer._mrc_cache.entries[reply["volume_cache_id"]]
            for reply in replies
        ]
        apixs = {
            read_stand_in_volume(path, gpu.zdim)["options"]["apix"]
            for entry in kept
            for path in entry["vol_files"]
        }
        assert made == 0.46875 and apixs == {made}

    @pytest.mark.parametrize("gpus", [1, 2], ids=["one GPU", "two GPUs"])
    def test_the_options_found_reach_every_decode(
        self, run_folder, monkeypatch: pytest.MonkeyPatch, gpus
    ):
        from cryodrgn.dashboard.analyze_volume_options import VolumeOptions

        options = VolumeOptions(
            apix=2.5, flip=True, invert=True, downsample=32, low_pass=6.0, crop=24
        )
        monkeypatch.setattr(
            particle_explorer, "volume_options_of", lambda _exp, _run: options
        )
        with stand_in_gpu(run_folder, gpus=gpus) as gpu, fake_chimerax(gpu.zdim):
            with create_app(workdir=run_folder).test_client() as flask_client:
                replies = [
                    ask(flask_client, EXPLORER, **GRID),
                    ask(flask_client, TRAJECTORY, **GENERATE),
                ]
        decoded = [
            read_stand_in_volume(path, gpu.zdim)["options"]
            for reply in replies
            for path in particle_explorer._mrc_cache.entries[reply["volume_cache_id"]][
                "vol_files"
            ]
        ]
        assert len(decoded) == 3 + 7 and all(
            d
            == {
                "apix": 2.5,
                "box": 24,
                "origin": 4,
                "flip": True,
                "invert": True,
                "low_pass": 6.0,
            }
            for d in decoded
        )


CATALOG_REFUSALS = {
    "no ids": ({}, "ids must be a non-empty list of volume ids."),
    "unknown id": (
        {"ids": ["kmeans:0", "kmeans:77"]},
        "Unknown analyze volume id: kmeans:77",
    ),
    "view matrix not text": (
        {"ids": ["kmeans:0"], "view_matrix": ["camera"]},
        "view_matrix must be a string.",
    ),
    "no axis": (
        {"ids": ["kmeans:0"], "view_turns": [{"axis": "0,0,0", "degrees": 5}]},
        "ChimeraX view rotation axis must be non-zero.",
    ),
    "degrees not a number": (
        {"ids": ["kmeans:0"], "view_turns": [{"axis": "x", "degrees": [5]}]},
        "view_turns degrees must be numbers.",
    ),
    "level not a number": (
        {"ids": ["kmeans:0"], "iso_level": [1]},
        "iso_level must be a finite number.",
    ),
    "CPUs not a number": (
        {"ids": ["kmeans:0"], "chimerax_cpus": "many"},
        "chimerax_cpus must be an integer.",
    ),
    "CPUs none": (
        {"ids": ["kmeans:0"], "chimerax_cpus": None},
        "chimerax_cpus must be an integer.",
    ),
    "CPUs infinite": (
        {"ids": ["kmeans:0"], "chimerax_cpus": float("inf")},
        "chimerax_cpus must be an integer.",
    ),
}


# What a request may send as a colour, and the colour ChimeraX is given for it.
DEFAULT_BLUE = "#6495ed"
COLOURS_ASKED = {
    "#1f77b4": "#1f77b4",
    "1f77b4": "#1f77b4",
    "ff5500": "#ff5500",
    "#abc": "#aabbcc",
    "cornflowerblue": DEFAULT_BLUE,
    "rgb(31, 119, 180)": "#1f77b4",
    "rgba(31,119,180,0.5)": "#1f77b480",
    "": DEFAULT_BLUE,
    "red; open /etc/passwd": DEFAULT_BLUE,
    "#ff0000; close": DEFAULT_BLUE,
    "rgb(1,2,3); exit": DEFAULT_BLUE,
}


class TestCatalogVolumeRequests:
    """The trajectory creator's waypoint tab shows the volumes ``cryodrgn analyze`` left
    behind (k-means centres, PC traversals): files, drawn without decoding."""

    def test_each_volume_is_drawn_from_its_own_file_in_one_frame(
        self, client, stand_ins, catalog
    ):
        """One direction, and one scale and position: the frame of the maps' grid, the
        same in every request (the page asks for the volumes of a path a few at a time,
        and crops all their images to one box)."""
        ids = ["kmeans:0", "kmeans:3", "pc1:0", "pc2:9"]
        reply = ask(client, CATALOG, ids=ids)
        images = images_of(reply)
        assert shown(images) == [catalog[i] for i in ids] and reply["ids"] == ids
        assert same_direction(images, np.eye(3))
        assert shared_framing(images)
        assert same_camera(camera_of(reply["view_matrix"]), images[0]["camera"])
        assert (
            reply["iso_range"]["min"] < reply["iso_level"] < reply["iso_range"]["max"]
        )
        # The run's folder has a space in its name.
        starts = stand_ins.chimerax.launches()
        assert [c["commands"][0][:6] for c in starts] == ["open '"] * 4
        # The box's outline frames the view, and is hidden before the image is saved.
        for start in starts:
            outline = commands_of(start, "volume #1 showOutlineBox")
            assert outline == [
                "volume #1 showOutlineBox true",
                "volume #1 showOutlineBox false",
            ]
            (save,) = commands_of(start, "save ")
            assert start["commands"].index(outline[1]) < start["commands"].index(save)
        others = images_of(ask(client, CATALOG, ids=["kmeans:1", "pc1:5"]))
        assert shared_framing(images + others)

    def test_kmeans_volumes_take_their_clusters_colours_from_the_legend(self, client):
        ids = [f"kmeans:{k}" for k in range(5)]
        legend = ask(client, "/api/covariate_legend_context", column="labels")
        legend = {c["key"]: c["color"] for c in legend["categories"]}
        first, *others = legend.values()

        def colours(**more) -> list:
            body = {"ids": ids, "color": "labels", **more}
            return [i["color"] for i in images_of(ask(client, CATALOG, **body))]

        assert colours() == [first, *others]
        # A colour the user gave a cluster in the legend.
        mine = {next(iter(legend)): "#123456"}
        assert colours(discrete_label_colors=mine) == ["#123456", *others]
        # "Color volumes by covariate" switched off: ChimeraX's default blue.
        assert colours(color_volumes=False) == [DEFAULT_BLUE] * 5
        continuous = colours(color="znorm", palette="Cividis")
        assert len(set(continuous)) == 5 and DEFAULT_BLUE not in continuous

    def test_colours_in_a_request_cannot_add_chimerax_commands(
        self, client, stand_ins, catalog
    ):
        """A colour is written into the ChimeraX command script, where ``;`` starts
        another command. What is not a colour is drawn in the default colour."""
        ids = list(catalog)[: len(COLOURS_ASKED)]
        images = images_of(
            ask(client, CATALOG, ids=ids, volume_colors=list(COLOURS_ASKED))
        )
        assert dict(zip(COLOURS_ASKED, (i["color"] for i in images))) == COLOURS_ASKED
        assert shown(images) == [catalog[i] for i in ids]
        for start in stand_ins.chimerax.launches():
            assert (len(commands_of(start, "open ")), start["status"]) == (1, 0)

    def test_a_view_given_by_the_page_is_used_for_every_volume(self, client):
        ids = ["kmeans:0", "kmeans:1"]
        matrix = "camera 0,0,1,5, 0,1,0,6, -1,0,0,7"
        pinned = images_of(ask(client, CATALOG, ids=ids, view_matrix=matrix))
        assert {i["view"] for i in pinned} == {"matrix"}
        assert same_direction(pinned, direction({"camera": camera_of(matrix)}))
        # Moved back from that direction until the grid's box fits: the camera cannot
        # miss the maps, and they share it.
        assert shared_framing(pinned)
        # Turns start from the standard view: they are not added to a pinned camera.
        turns = [{"axis": "z", "degrees": 90}, {"axis": "x", "degrees": 0}]
        reply = ask(client, CATALOG, ids=ids, view_matrix=matrix, view_turns=turns)
        assert same_direction(images_of(reply), after_turns(("z", 90)))
        assert reply["view_turns"] == [{"axis": "z", "degrees": 90.0}]

    @refusals(CATALOG_REFUSALS)
    def test_a_request_the_page_cannot_make_is_refused(
        self, client, stand_ins, body, error
    ):
        """Refused with the reason, before ChimeraX starts. (Degrees of a turn that were
        not numbers, or a count of CPUs that was not an integer, got Flask's HTML error
        page.)
        """
        assert post(client, CATALOG, **body) == (400, {"error": error})
        assert stand_ins.chimerax.launches() == []


def colours_on_the_landscape_plot(flask_client, colour: str) -> list:
    """The colours of the sketch volumes' points on the landscape plot, as Plotly draws
    them: listed by the server, or taken from the palette over the plotted values."""
    from plotly.colors import sample_colorscale

    from tests.dashboard.conftest import decode_plotly_figure

    reply = flask_client.get(
        f"/api/landscape_volpca/scatter?axis_x=pc:0&axis_y=pc:1&color={colour}"
    )
    marker = decode_plotly_figure(reply.get_json())["data"][0]["marker"]
    values = marker["color"]
    if isinstance(values, str):
        return [values] * len(SKETCH_VOLUMES)
    if isinstance(values[0], str):
        return values
    low, high = marker.get("cmin", min(values)), marker.get("cmax", max(values))
    at = [(v - low) / (high - low) for v in values]
    return [
        rgb_hex(rgb)
        for rgb in sample_colorscale(marker["colorscale"], at, colortype="rgb")
    ]


def near_colour(a: str, b: str, by: int = 3) -> bool:
    return all(
        abs(int(a[k : k + 2], 16) - int(b[k : k + 2], 16)) <= by for k in (1, 3, 5)
    )


ANIMATION_REFUSALS = {
    "both modes": (
        {"mode": "both"},
        'mode "both" is no longer supported; use "cycle" or "rotate_each".',
    ),
    "unknown mode": ({"mode": "spin"}, 'mode must be "cycle" or "rotate_each".'),
    "no sketch volume": (
        {"vol_indices": [99]},
        "No valid k-means sketch volumes in the selection — indices must match "
        "vol_NNN.mrc files exported under the landscape k-means folder.",
    ),
    "turn not a number": (
        {"view_rotations": {"x": "a lot"}},
        "view_rotations.x must be a number.",
    ),
    "frames not a number": (
        {"gif_frames": "many"},
        "gif_frames must be an integer.",
    ),
    "CPUs none": ({"chimerax_cpus": None}, "chimerax_cpus must be an integer."),
    "frames of a volume infinite": (
        {"cycle_frames_per_vol": float("inf")},
        "cycle_frames_per_vol must be an integer.",
    ),
}


class TestLandscapeAnimationRequests:
    """The volume landscape page animates the sketch volumes a user picks: one GIF that
    cycles through them, or one rotating GIF for each."""

    @pytest.fixture(autouse=True)
    def _animations_forgotten(self):
        from cryodrgn.dashboard.landscape_volpca import clear_landscape_animation_cache

        yield
        clear_landscape_animation_cache()

    @staticmethod
    def animate(flask_client, **more) -> dict:
        return ask(flask_client, ANIMATIONS, **{"vol_indices": SKETCH_VOLUMES, **more})

    def test_a_cycle_shows_each_volume_fitted_in_its_frame_from_one_direction(
        self, client, stand_ins, run_folder
    ):
        """Maps of different sizes: each is zoomed to fit (``view pad``, before the
        image is saved), from the direction they all share, so that none is clipped."""
        reply = self.animate(client, mode="cycle", view_rotations={"y": 15})
        (item,) = reply["items"]
        frames = frames_of(item)
        files = [sketch_volume(run_folder, v) for v in SKETCH_VOLUMES]
        assert shown(frames) == [catalog_identity(f) for f in files]
        assert [f["fit"] for f in frames] == [0.05] * 3
        # One direction, set for each volume by the same turns from its own standard
        # view (no volume is given another one's camera), and a zoom of its own.
        assert {f["view"] for f in frames} == {"orient"}
        assert same_direction(frames, after_turns(("y", 15)))
        assert len({tuple(position(f).round(2)) for f in frames}) == 3
        starts = stand_ins.chimerax.launches()
        for start in starts:
            fit_then_save = commands_of(start, "view pad") + commands_of(start, "save ")
            assert [c.split()[0] for c in fit_then_save] == ["view", "save"]
            assert start["commands"].index(fit_then_save[0]) < start["commands"].index(
                fit_then_save[1]
            )
        # The view the page shows in its matrix field is the first volume's, the only
        # one that ChimeraX is asked to report.
        assert [c["commands"].count("view matrix") for c in starts] == [1, 0, 0]
        assert same_camera(camera_of(reply["view_matrix"]), frames[0]["camera"])
        assert (reply["batch_mode"], reply["rendered_vol_indices"]) == (
            "cycle",
            SKETCH_VOLUMES,
        )
        assert [item[k] for k in ("kind", "vol", "label", "filename")] == [
            *("cycle", None, "A, B, C"),
            "cycle_001_002_003.gif",
        ]
        # A cycle of one volume is named after it.
        (alone,) = self.animate(client, mode="cycle", vol_indices=[2])["items"]
        assert shown(frames_of(alone)) == [catalog_identity(files[1])]
        assert [alone[k] for k in ("vol", "label", "filename")] == [
            *(2, "A"),
            "vol_002_cycle.gif",
        ]

    @pytest.mark.parametrize(
        "colour",
        [
            "none",
            "state",
            "labels",
            "znorm",
        ],
    )
    def test_a_volume_has_the_colour_of_its_point_on_the_plot(self, client, colour):
        on_the_plot = colours_on_the_landscape_plot(client, colour)
        (item,) = self.animate(client, mode="cycle", color_mode=colour)["items"]
        volumes = [f["color"] for f in frames_of(item)]
        badges = item["preview_overlay"]["segment_backgrounds"]
        assert badges == ([""] * 3 if colour == "none" else volumes)
        assert [near_colour(v, p) for v, p in zip(volumes, on_the_plot)] == [True] * 3

    @pytest.mark.parametrize("colour", ["znorm", "landscape_vol_PC1"])
    def test_a_continuous_colour_differs_from_volume_to_volume(self, client, colour):
        """A covariate of the particles, or a volume principal component (whose name
        the page may spell in either case): lighter along the palette as it grows."""

        def cycle(color_mode: str):
            (item,) = self.animate(client, mode="cycle", color_mode=color_mode)["items"]
            return item["preview_overlay"], [f["color"] for f in frames_of(item)]

        overlay, volumes = cycle(colour)
        values = [float(text) for text in overlay["segment_covariate_texts"]]
        light = [sum(int(c[k : k + 2], 16) for k in (1, 3, 5)) for c in volumes]
        assert len(set(volumes)) == 3
        assert overlay["segment_covariate_backgrounds"] == volumes
        assert np.argsort(values).tolist() == np.argsort(light).tolist()
        assert cycle(colour.lower())[1] == volumes

    def test_with_a_full_landscape_a_turning_volume_runs_through_its_particles_colours(
        self, stand_ins, dashboard_workdir, tmp_path
    ):
        """With the outputs of ``analyze_landscape_full`` every particle has a nearest
        sketch volume: the frames of a volume's GIF take the colours of its particles,
        from the lowest value to the highest."""
        full = run_with_landscape(dashboard_workdir, str(tmp_path / "run"), full=True)
        with create_app(workdir=full).test_client() as flask_client:
            reply = self.animate(
                flask_client, mode="rotate_each", gif_frames=4, color_mode="znorm"
            )
        for item in reply["items"]:
            overlay = item["preview_overlay"]
            values = [float(text) for text in overlay["frame_covariate_texts"]]
            badges = overlay["frame_badge_backgrounds"]
            assert overlay["style"] == "rotate_frames" and values == sorted(values)
            assert [f["color"] for f in frames_of(item)] == badges
            assert len(set(badges)) == 4

    @pytest.mark.parametrize("cpus", [1, 3])
    def test_a_rotating_grid_turns_each_volume_once_round(
        self, client, stand_ins, run_folder, cpus
    ):
        grid = dict(mode="rotate_each", gif_frames=4, color_mode="znorm")
        reply = self.animate(client, chimerax_cpus=cpus, **grid)
        items = reply["items"]
        assert [(i["vol"], i["kind"], i["label"]) for i in items] == [
            (1, "rotate", "A"),
            (2, "rotate", "B"),
            (3, "rotate", "C"),
        ]
        for item, vol in zip(items, SKETCH_VOLUMES):
            frames = frames_of(item)
            assert (
                shown(frames) == [catalog_identity(sketch_volume(run_folder, vol))] * 4
            )
            assert same_direction(frames[:1], np.eye(3)) and turns_once_round(frames)
            badge = item["preview_overlay"]["badge_background"]
            assert {f["color"] for f in frames} == {badge}
        first = frames_of(items[0])[0]
        assert same_camera(camera_of(reply["view_matrix"]), first["camera"])
        # One ChimeraX session draws every volume, or one per CPU draws its share.
        starts = stand_ins.chimerax.launches()
        assert sorted(len(c["saved"]) for c in starts) == [12 // cpus] * cpus

    def test_a_gif_with_two_frames_in_each_others_place_fails_saying_what_it_shows(
        self, client, stand_ins, run_folder
    ):
        """The check the tests make of every rotating GIF (``turns_once_round``), given
        images as a render in CI may leave them: its failure says what each image the
        test read shows and what ChimeraX was started for, and the images wait for the
        test's report under the names it calls them by.
        """
        one = dict(mode="rotate_each", gif_frames=8, vol_indices=[2])
        (item,) = self.animate(client, **one)["items"]
        assert turns_once_round(frames_of(item))
        blank = put_together_wrong(item["gif_b64"], [0, 1, None, 3, 4, 5, 6, 7])
        with pytest.raises(ValueError) as unread:
            read_render_frames(blank)
        with pytest.raises(OSError):
            read_render_frames(b"no image at all")

        swapped = put_together_wrong(item["gif_b64"], [0, 1, 3, 2, 4, 5, 6, 7])
        with pytest.raises(AssertionError) as failure:
            turns_once_round(read_render_frames(swapped))

        said = str(failure.value).splitlines()
        volume = catalog_identity(sketch_volume(run_folder, 2))
        right, with_blank, no_image, out_of_turn = list(images_read())[-4:]
        assert str(unread.value) == (
            "no picture by the fake ChimeraX in this image (frame 2, counted from 0, "
            f"of the 8 of {with_blank} in the test's report)"
        )
        assert "the turn should be y 45." in said[0]
        assert said[4].startswith(f"  {no_image}: cannot be read (Unidentified")
        assert said[2:4] + said[5:6] == [
            f"  {right}: 8 frames, saved as 0 1 2 3 4 5 6 7, of volume {volume}, "
            "turns 7 times y 45",
            f"  {with_blank}: 8 frames, saved as 0 1 - 3 4 5 6 7 (-: a frame that "
            "shows nothing)",
            f"  {out_of_turn}: 8 frames, saved as 0 1 3 2 4 5 6 7, of volume {volume}, "
            "turns y 45 | y 90 | y -45 | y 90 | 3 times y 45, off: frames 1>2 2>3 3>4"
            "  <-- the one checked",
        ]
        assert said[6].startswith("The fake ChimeraX's starts since they were last ")
        # One session drew the eight pictures; how it names its files is its own.
        its_start = (
            r"  1: at 0\.00 s for \d+\.\d\d s, 8 pictures saved \(.+\), "
            r"told to turn .+, status 0"
        )
        assert len(said) == 8 and re.fullmatch(its_start, said[7]), said[6:]
        assert (images_read()[with_blank], images_read()[out_of_turn]) == (
            blank,
            swapped,
        )

    def test_frames_the_check_cannot_describe_still_fail_it_in_words(
        self, tmp_path, monkeypatch
    ):
        """Whatever ``turns_once_round`` is given, its failure has words of its own:
        frames that no image the test read holds, from cameras that are no rotation,
        and frames it cannot describe at all. Of a ChimeraX start that drew nothing
        it says so, and how the start ended.
        """
        flat = [
            {"camera": [0.0] * 12, "frame": n, "volume": {"row": 7}} for n in range(4)
        ]
        other = FakeChimeraX(write_fake_chimerax(str(tmp_path), 4))
        monkeypatch.setenv("CHIMERAX_PATH", other.path)
        for cmd in ("close", "no such command"):
            start = [other.path, "--offscreen", "--exit", "--cmd", cmd]
            subprocess.run(start, capture_output=True, timeout=60)

        with pytest.raises(AssertionError) as failure:
            turns_once_round(flat)

        said = str(failure.value).splitlines()
        assert said[2] == (
            "  the frames checked, of none of them: 4 frames, saved as 0 1 2 3, of "
            "volume 7, turns 3 times no turn at all: [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], "
            "[0.0, 0.0, 0.0]], off: frames 0>1 1>2 2>3"
        )
        assert said[3].startswith("The fake ChimeraX's starts since they were last ")
        when = r"at \d+\.\d\d s for \d+\.\d\d s"
        assert [re.sub(when, "when", line) for line in said[4:]] == [
            "  1: when, 0 pictures saved, told no turn, status 0",
            "  2: when, 0 pictures saved, told no turn, status 70 (Unknown command: no "
            "such command)",
        ]
        bare = [{"camera": frame["camera"]} for frame in flat]
        with pytest.raises(AssertionError, match=r"could not be said \(KeyError: "):
            turns_once_round(bare)

    def test_a_cycle_after_a_rotating_grid_keeps_the_grids_view(
        self, client, stand_ins
    ):
        """The page names the rotating grid it showed last; the cycle is then drawn
        from that grid's camera instead of each volume's standard view."""
        tilt = {"view_rotations": {"x": 30}}
        one_grid = dict(mode="rotate_each", gif_frames=4, vol_indices=[2])

        def cycle(token=None) -> dict:
            return self.animate(
                client, mode="cycle", reuse_rotate_keyframes_token=token, **tilt
            )

        grid = self.animate(client, **one_grid, **tilt)
        stand_ins.chimerax.forget()
        kept = cycle(grid["token"])
        frames = frames_of(kept["items"][0])
        starts = stand_ins.chimerax.launches()
        assert kept["view_matrix"] == grid["view_matrix"]
        assert {f["view"] for f in frames} == {"matrix"}
        assert same_direction(
            frames, direction({"camera": camera_of(grid["view_matrix"])})
        )
        assert [f["fit"] for f in frames] == [0.05] * 3
        assert [c["commands"].count("view matrix") for c in starts] == [0] * 3

        fresh = cycle()
        assert fresh["view_matrix"] != grid["view_matrix"]
        # A batch that was no rotating grid, or one drawn otherwise, is not followed.
        others = {
            "a cycle": fresh["token"],
            "another tilt": self.animate(client, **one_grid)["token"],
            "other colours": self.animate(
                client, color_mode="state", **one_grid, **tilt
            )["token"],
            "another palette": self.animate(
                client, palette="Cividis", **one_grid, **tilt
            )["token"],
            "nothing known": "no-such-batch",
        }
        views = {
            why: {f["view"] for f in frames_of(cycle(token)["items"][0])}
            for why, token in others.items()
        }
        assert views == {why: {"orient"} for why in others}

    def test_a_rotating_gif_starts_from_its_volumes_still(self, client):
        """Each volume's rotating GIF is drawn from the camera its still in the cycle is
        drawn from (both fitted alike, none turned yet): the view is set back after the
        centre of rotation is worked out, 100 times farther away. Every frame is drawn
        at the still's level.
        """
        stills = frames_of(self.animate(client, mode="cycle")["items"][0])
        grid = self.animate(client, mode="rotate_each", gif_frames=4)
        gifs = [frames_of(item) for item in grid["items"]]
        assert len(gifs) == len(stills) == len(SKETCH_VOLUMES)
        for still, frames in zip(stills, gifs):
            assert np.allclose(position(frames[0]), position(still), atol=1e-3)
            assert [f["level"] for f in frames] == [still["level"]] * 4
        assert {str(still["level"]) for still in stills} == {"{'sd': 2.0}"}

    def test_a_view_matrix_from_the_page_is_used_as_it_is(self, client):
        """A camera on the x axis, looking back along it at the volumes (a rotating GIF
        is not fitted again: from where the camera stood before, they were behind it).
        """
        matrix = "camera 0,0,1,200, 0,1,0,6, -1,0,0,7"
        side = direction({"camera": camera_of(matrix)})
        cycle = self.animate(
            client, mode="cycle", view_matrix=matrix, view_rotations={"x": 40}
        )
        frames = frames_of(cycle["items"][0])
        assert {f["view"] for f in frames} == {"matrix"} and same_direction(
            frames, side
        )
        assert cycle["view_matrix"] == "camera 0,0,1,200,0,1,0,6,-1,0,0,7"
        grid = self.animate(
            client, mode="rotate_each", gif_frames=4, view_matrix=matrix
        )
        assert np.allclose(direction(frames_of(grid["items"][1])[0]), side, atol=1e-6)

    def test_saved_gifs_are_the_ones_shown(self, client, run_folder, tmp_path):
        sketch = os.path.dirname(sketch_volume(run_folder, 1))
        before = set(os.listdir(sketch))

        def save(**body):
            return post(client, "/api/landscape_volpca/save_animations", **body)

        def saved(batch: dict, **more) -> list:
            status, reply = save(token=batch["token"], **more)
            assert status == 200, reply
            for path, item in zip(reply["paths"], batch["items"]):
                with open(path, "rb") as fh:
                    assert fh.read() == base64.b64decode(item["gif_b64"])
            return [os.path.relpath(path, sketch) for path in reply["paths"]]

        try:
            cycle = self.animate(client, mode="cycle")
            grid = self.animate(client, mode="rotate_each", gif_frames=4)
            # Into the landscape's k-means folder unless the user names another one;
            # a file that is there already is not written over.
            assert [saved(cycle), saved(cycle), saved(grid)] == [
                ["cycle.gif"],
                ["cycle_saved.gif"],
                ["rotate_01.gif", "rotate_02.gif", "rotate_03.gif"],
            ]
            assert saved(cycle, out_dir=str(tmp_path)) == [
                os.path.relpath(tmp_path / "cycle.gif", sketch)
            ]
            nowhere = str(tmp_path / "nowhere")
            assert [
                save(token=cycle["token"], out_dir=nowhere)[1],
                save(token="no-such-batch")[1],
            ] == [
                {"error": f"Output directory does not exist: {nowhere}"},
                {"error": "Unknown or expired animation batch id."},
            ]
        finally:
            for name in set(os.listdir(sketch)) - before:
                os.remove(os.path.join(sketch, name))

    @refusals(ANIMATION_REFUSALS)
    def test_a_request_the_page_cannot_make_is_refused(
        self, client, stand_ins, body, error
    ):
        """Refused with the reason, before ChimeraX starts. (Counts of frames or of CPUs
        that were not integers got Flask's HTML error page.)
        """
        body = {"vol_indices": SKETCH_VOLUMES, **body}
        assert post(client, ANIMATIONS, **body) == (400, {"error": error})
        assert stand_ins.chimerax.launches() == []


# Two volumes drawn at once, on two CPUs: where, the request, and how a test sees that
# one of them has failed (the request's stop is set by then), from ChimeraX's slots in
# the server's process (``ChimeraxSlots``).
TWO_AT_ONCE = {
    "in the render processes": (
        CATALOG,
        {"ids": ["kmeans:0", "kmeans:1"]},
        lambda _slots: chimerax_animation._RENDER_POOL._under_way == 1,
    ),
    "in the server's threads": (
        TRAJECTORY,
        dict(REQUESTS["path"][1], anchor_indices=PATH_ROWS[:2]),
        lambda slots: slots.failed == 1,
    ),
}


class TestStartingChimerax:
    """Which program is started, and how: with ``--offscreen`` where that can draw,
    otherwise on a virtual display (Xvfb)."""

    @pytest.fixture
    def machine(self, run_folder, tmp_path):
        """A machine with a display, whose ChimeraX cannot draw with ``--offscreen`` (no
        OSMesa), and a virtual display ":91" that takes no time to start."""
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(
            gpu.zdim, opengl=False
        ) as chimerax, pytest.MonkeyPatch.context() as env:
            env.delenv("CRYODRGN_CHIMERAX_XVFB")
            env.setenv("DISPLAY", ":0")
            env.setattr(
                chimerax_animation, "_ensure_shared_xvfb_display", lambda: ":91"
            )
            other = FakeChimeraX(write_fake_chimerax(str(tmp_path), gpu.zdim))
            other.set(opengl=False)
            with create_app(workdir=run_folder).test_client() as flask_client:
                yield SimpleNamespace(
                    chimerax=chimerax, other=other, env=env, client=flask_client
                )

    @staticmethod
    def starts(chimerax) -> list:
        """How ChimeraX was started since the last look, and how each start ended."""
        seen = [
            ("--offscreen" if c["offscreen"] else c["display"], c["status"])
            for c in chimerax.launches()
        ]
        chimerax.forget()
        return seen

    def test_a_failed_offscreen_start_is_paid_once_then_the_virtual_display_is_used(
        self, machine
    ):
        """Each failed ``--offscreen`` start costs a whole ChimeraX launch."""
        first = ask(machine.client, CATALOG, ids=["kmeans:0"])
        (image,) = images_of(first)
        assert self.starts(machine.chimerax) == [("--offscreen", 70), (":91", 0)]
        # In a window, ChimeraX reports its view in the log file only.
        assert image["offscreen"] is False
        assert same_camera(camera_of(first["view_matrix"]), image["camera"])
        ask(machine.client, CATALOG, ids=["kmeans:1"])
        ask(machine.client, EXPLORER, rows=[3], mode="static")
        assert self.starts(machine.chimerax) == [(":91", 0)] * 2
        # Renders in worker processes are told too: each task carries the environment.
        told = os.environ[chimerax_animation._OFFSCREEN_UNAVAILABLE_ENV]
        assert told == machine.chimerax.path
        # Another ChimeraX is tried with --offscreen again.
        machine.env.setenv("CHIMERAX_PATH", machine.other.path)
        ask(machine.client, CATALOG, ids=["kmeans:0"])
        assert self.starts(machine.other) == [("--offscreen", 70), (":91", 0)]
        assert self.starts(machine.chimerax) == []

    def test_offscreen_found_failing_in_a_render_process_is_not_tried_again(
        self, machine, tmp_path
    ):
        """Two volumes drawn on two CPUs, three times: the render processes that find
        that ``--offscreen`` cannot draw tell the server, and no later drawing tries it
        again, also once the render processes were let go and new ones drew. The
        virtual display is the stand-in's.
        """
        machine.env.undo()
        machine.env.delenv("CRYODRGN_CHIMERAX_XVFB")
        machine.env.setenv("DISPLAY", ":0")
        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        drawn, started = [], []
        with stand_in_xvfb(str(tmp_path)):
            for let_go in (False, False, True):
                if let_go:
                    chimerax_animation.stop_render_workers()

                drawn.append(len(images_of(ask(machine.client, CATALOG, **body))))
                started.append([how for how, _ in self.starts(machine.chimerax)])

        later = [how.count("--offscreen") for how in started[1:]]
        assert {
            "drawn": drawn,
            "the first drawing tried --offscreen": "--offscreen" in started[0],
            "--offscreen tried by the two after it": later,
        } == {
            "drawn": [2, 2, 2],
            "the first drawing tried --offscreen": True,
            "--offscreen tried by the two after it": [0, 0],
        }

    def test_a_drawing_tries_offscreen_only_for_the_volumes_sent_before_it_failed(
        self, machine
    ):
        """Eight volumes on two CPUs, drawn by render processes that know nothing yet:
        the first two are sent at once, and each tries ``--offscreen``. Once one of them
        has come back saying that it cannot draw, the six sent after go straight to the
        virtual display, in whichever of the eight processes they land.
        """
        machine.env.setattr(chimerax_animation, "_XVFB_FAILED_UNNEEDED", False)
        chimerax_animation.stop_render_workers()  # new processes
        ids = [f"pc2:{n}" for n in range(7)] + ["kmeans:0"]
        images = images_of(ask(machine.client, CATALOG, ids=ids, chimerax_cpus=2))
        sent_first = [os.path.join(ANALYZE, "pc2", f"vol_00{n}.mrc") for n in (1, 2)]
        tried = [
            next((v for v in sent_first if v in " ".join(c["commands"])), "later")
            for c in machine.chimerax.launches()
            if c["offscreen"]
        ]
        assert {
            "images": len(images),
            "--offscreen tried": bool(tried),
            "--offscreen tried for a volume sent later": "later" in tried,
        } == {
            "images": 8,
            "--offscreen tried": True,
            "--offscreen tried for a volume sent later": False,
        }

    @pytest.mark.parametrize("place", TWO_AT_ONCE)
    def test_once_its_request_failed_a_render_is_not_started_again_on_the_display(
        self, machine, tmp_path, monkeypatch: pytest.MonkeyPatch, place
    ):
        """Two volumes drawn at once: the first ChimeraX start of one is held, and that
        of the other hangs and is stopped, which fails the request. Let go, the held
        start fails for OpenGL, and ChimeraX is not started again on the virtual
        display. A stand-in Xvfb stands in for the machine's, should a render process
        start one of its own.
        """
        url, body, has_failed = TWO_AT_ONCE[place]
        slots = ChimeraxSlots(4)
        monkeypatch.setattr(chimerax_animation, "_CHIMERAX_SLOT_SEM", slots)
        fake = machine.chimerax
        answer: dict = {}

        def draw() -> None:
            with machine.client.application.test_client() as flask_client:
                answer["reply"] = post(flask_client, url, **body, chimerax_cpus=2)

        processes = "render processes" in place
        with stand_in_xvfb(str(tmp_path)) if processes else nullcontext():
            with fake.hanging(cap_s=60.0), fake.holding() as held:
                request = threading.Thread(target=draw)
                request.start()
                read_until(
                    lambda: (len(hung(machine)), len(held.held())),
                    lambda seen: seen == (1, 1),
                    request,
                    60,
                )
                (stopped,) = hung(machine)
                for pid in [stopped["pid"], *stopped["helpers"]]:
                    os.kill(pid, signal.SIGKILL)

                read_until(lambda: has_failed(slots), bool, request, 60)
                self.starts(fake)
                held.release()
                request.join(60)

        status, reply = answer["reply"]
        assert {
            "reply": (status, reply["error"].startswith("ChimeraX exited with -9.")),
            "starts once it failed": self.starts(fake),
        } == {"reply": (500, True), "starts once it failed": [("--offscreen", 70)]}

    def test_offscreen_asked_for_by_the_user_is_not_replaced(self, machine):
        """``CRYODRGN_CHIMERAX_XVFB=0`` holds even after a failed ``--offscreen`` start
        was remembered: the error says what to do instead."""
        ask(machine.client, CATALOG, ids=["kmeans:0"])
        assert self.starts(machine.chimerax) == [("--offscreen", 70), (":91", 0)]
        machine.env.setenv("CRYODRGN_CHIMERAX_XVFB", "0")
        status, reply = post(machine.client, CATALOG, ids=["kmeans:0"])
        hint = "ChimeraX could not create an OpenGL context for image saves."
        assert status == 500 and hint in reply["error"], reply
        assert "export CRYODRGN_CHIMERAX_XVFB=1" in reply["error"]
        assert self.starts(machine.chimerax) == [("--offscreen", 70)]

    @pytest.mark.parametrize(
        "display, xvfb, start",
        [
            pytest.param("", None, ":91", id="no display"),
            pytest.param(":0", "1", ":91", id="virtual display asked for"),
            pytest.param(":0", None, "--offscreen", id="a display"),
            pytest.param("", "0", "--offscreen", id="offscreen asked for"),
        ],
    )
    def test_where_chimerax_draws_follows_the_display_and_the_users_choice(
        self, machine, display, xvfb, start
    ):
        machine.chimerax.set(opengl=True)
        machine.env.setenv("DISPLAY", display)
        if xvfb is not None:
            machine.env.setenv("CRYODRGN_CHIMERAX_XVFB", xvfb)
        ask(machine.client, CATALOG, ids=["kmeans:0"])
        assert self.starts(machine.chimerax) == [(start, 0)]

    def test_without_xvfb_on_a_machine_with_no_display_the_user_is_told(self, machine):
        """What helps is named: Xvfb, or ``--offscreen``. A display of the user's is
        not, as ChimeraX never draws on one.
        """
        machine.env.undo()
        machine.env.delenv("CRYODRGN_CHIMERAX_XVFB")
        machine.env.setenv("DISPLAY", "")
        machine.env.setattr(chimerax_animation.shutil, "which", lambda _name: None)
        status, reply = post(machine.client, CATALOG, ids=["kmeans:0"])
        assert (status, reply["need_chimerax"]) == (503, True)
        assert "Xvfb was not found on PATH" in reply["error"]
        assert "CRYODRGN_CHIMERAX_XVFB=0" in reply["error"]
        assert "DISPLAY" not in reply["error"]
        assert self.starts(machine.chimerax) == []

    @pytest.mark.parametrize("place", REQUESTS)
    def test_without_chimerax_the_user_is_asked_for_it(self, run_folder, place):
        """HTTP 503 with ``need_chimerax``: the pages then ask for the executable."""
        url, body = REQUESTS[place]
        with stand_in_gpu(run_folder):
            with create_app(workdir=run_folder).test_client() as flask_client:
                status, reply = post(flask_client, url, **body)
        assert (status, reply["need_chimerax"]) == (503, True)
        assert reply["error"].startswith("CHIMERAX_PATH is not set.")

    @pytest.mark.parametrize(
        "gpus, asked, drawn",
        [
            pytest.param(1, (CATALOG, {"ids": ["kmeans:0"]}), 1, id="one GPU"),
            pytest.param(2, (EXPLORER, GRID), 3, id="two GPUs"),
        ],
    )
    def test_the_executable_named_in_the_header_is_the_one_started(
        self, run_folder, tmp_path, gpus, asked, drawn
    ):
        """A dashboard started without ``CHIMERAX_PATH`` takes the path from the user.
        On two GPUs the explorer's grid is decoded in the decode workers before it is
        refused; once the path is named, two of its three images are drawn in the render
        processes.
        """
        url, body = asked
        with stand_in_gpu(run_folder, gpus=gpus) as gpu, fake_chimerax(
            gpu.zdim
        ), pytest.MonkeyPatch.context() as env:
            env.delenv("CHIMERAX_PATH")
            named = FakeChimeraX(write_fake_chimerax(str(tmp_path), gpu.zdim))
            with create_app(workdir=run_folder).test_client() as flask_client:
                assert post(flask_client, url, **body)[0] == 503
                chosen = ask(flask_client, "/api/set_chimerax_path", path=named.path)
                ask(flask_client, url, **body)
                assert chosen == {"ok": True, "path": os.path.realpath(named.path)}
                assert len(named.launches()) == drawn
                cleared = ask(flask_client, "/api/set_chimerax_path", path="")
                assert cleared == {"ok": True, "cleared": True}
                assert post(flask_client, url, **body)[0] == 503

    def test_another_executable_named_in_the_header_replaces_the_first(
        self, run_folder, tmp_path
    ):
        """The explorer's grid is drawn by the ChimeraX named in the header, then, once
        another one is named, drawn again: each time all three images by the one named
        last.
        """
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(
            gpu.zdim
        ), pytest.MonkeyPatch.context() as env:
            env.delenv("CHIMERAX_PATH")
            named = []
            for name in ("first", "second"):
                os.makedirs(tmp_path / name)
                path = write_fake_chimerax(str(tmp_path / name), gpu.zdim)
                named.append(FakeChimeraX(path))
            with create_app(workdir=run_folder).test_client() as flask_client:
                for fake in named:
                    ask(flask_client, "/api/set_chimerax_path", path=fake.path)
                    ask(flask_client, EXPLORER, **GRID)

        assert [len(fake.launches()) for fake in named] == [3, 3]

    def test_a_drawing_is_drawn_by_the_executable_named_as_it_began_to_the_end(
        self, run_folder, tmp_path
    ):
        """A dashboard started without ``CHIMERAX_PATH`` is open in two browsers, each
        of which named a ChimeraX of its own in the header: each request takes on the
        path of its browser. The first draws four catalog volumes on two CPUs, the
        first two ChimeraX starts held while the second browser asks for a decode's
        progress: the four are drawn by the first browser's ChimeraX.
        """
        reply: dict = {}
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(
            gpu.zdim
        ), pytest.MonkeyPatch.context() as env:
            env.delenv("CHIMERAX_PATH")
            named = []
            for name in ("first", "second"):
                os.makedirs(tmp_path / name)
                path = write_fake_chimerax(str(tmp_path / name), gpu.zdim)
                named.append(FakeChimeraX(path))

            app = create_app(workdir=run_folder)
            # Two browsers: each keeps its cookie, and so its session, of its own.
            first, second = app.test_client(), app.test_client()
            for browser, fake in zip((first, second), named):
                ask(browser, "/api/set_chimerax_path", path=fake.path)

            def draw() -> None:
                ids = ["kmeans:0", "kmeans:1", "kmeans:2", "kmeans:3"]
                reply["drawing"] = post(first, CATALOG, ids=ids, chimerax_cpus=2)

            with named[0].holding(starts=2) as held:
                page = threading.Thread(target=draw)
                page.start()
                read_until(held.held, lambda h: len(h) == 2, page, 60)
                asked = second.get("/api/trajectory_volumes_decode_progress?job_id=no")
                held.release()
                page.join(60)

        status, drawn = reply["drawing"]
        assert {
            "the drawing": (status, len(drawn.get("images") or [])),
            "the other browser's request": asked.status_code,
            "volumes drawn by each ChimeraX": [len(f.launches()) for f in named],
        } == {
            "the drawing": (200, 4),
            "the other browser's request": 200,
            "volumes drawn by each ChimeraX": [4, 0],
        }


# The drawing that the server's virtual display starts for, once the renders need it:
# two volumes in its render processes, or one in its own thread.
STARTED_FOR = {
    "in the render processes": {"ids": ["kmeans:0", "kmeans:1"], "chimerax_cpus": 2},
    "in the server's thread": {"ids": ["kmeans:0"]},
}


class TestVirtualDisplays:
    """Without ``--offscreen`` ChimeraX draws in a window on a virtual display: the
    server starts one Xvfb (here the stand-in of ``stand_in_xvfb``) as it draws, or
    before it sends renders to its render processes, which draw on it too. It takes
    the first display of the user's own block, far above those that people ask for by
    number, that no other X server holds, and it ends with the server.
    """

    @staticmethod
    def drawing(flask_client) -> list:
        """Two catalog volumes on two CPUs, in two processes: the images."""
        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)

        return images_of(ask(flask_client, CATALOG, **body))

    def test_the_processes_that_draw_share_the_servers_one_display(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            images = self.drawing(client)
            launches = stand_ins.chimerax.launches()

        servers = xvfb.ready().values()
        assert {
            "images": len(images),
            "Xvfb started by": [s["ppid"] for s in servers],
            "drawn on": {c["display"] for c in launches},
            "processes that drew": len({c["ppid"] for c in launches}),
        } == {
            "images": 2,
            "Xvfb started by": [os.getpid()],
            "drawn on": {f":{s['display']}" for s in servers},
            "processes that drew": 2,
        }

    def test_someone_elses_xvfb_on_display_0_or_1_starts_while_the_dashboard_draws(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """People on a login node start ``Xvfb :0``, ``Xvfb :1`` and the like by number:
        theirs start while the dashboard's virtual display runs, which is far above
        those.
        """
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            images = images_of(ask(client, CATALOG, ids=["kmeans:0"]))
            (display,) = {c["display"] for c in stand_ins.chimerax.launches()}
            theirs = {n: xvfb.start(n) for n in (0, 1)}

        assert {
            "images": len(images),
            "the dashboard's display": int(display.lstrip(":")) >= 1000,
            "Xvfb :0 and :1 of someone else": theirs,
        } == {
            "images": 1,
            "the dashboard's display": True,
            "Xvfb :0 and :1 of someone else": {0: "ready", 1: "ready"},
        }

    def test_a_display_that_another_server_holds_is_passed_over(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """Another dashboard of the user's, or a server of someone whose block is the
        same, holds the first display of the block: the dashboard takes the next.
        """
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        first = chimerax_animation.xvfb_displays()[0]
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            theirs = xvfb.start(first)
            images = images_of(ask(client, CATALOG, ids=["kmeans:0"]))
            launches = stand_ins.chimerax.launches()

        assert {
            "theirs": theirs,
            "images": len(images),
            "drawn on": [c["display"] for c in launches],
            "displays refused": xvfb.refused(),
        } == {
            "theirs": "ready",
            "images": 1,
            "drawn on": [f":{first + 1}"],
            "displays refused": [first],
        }

    @pytest.mark.skipif(not sys.platform.startswith("linux"), reason=LINUX_ONLY)
    def test_a_killed_render_process_leaves_the_display_to_the_others(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """The render processes start no Xvfb of their own: one that is killed (and the
        others, which loky then kills) takes nothing with it that a drawing needs, and
        leaves no socket. The next drawing starts render processes anew.
        """
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            self.drawing(client)
            before = {c["display"] for c in stand_ins.chimerax.launches()}
            os.kill(chimerax_animation.render_worker_pids()[0], signal.SIGKILL)
            stand_ins.chimerax.forget()
            again = self.drawing(client)
            after = {c["display"] for c in stand_ins.chimerax.launches()}
            left = xvfb.left()

        assert {
            "drawn again": len(again),
            "displays drawn on, before and after": (len(before), after == before),
            "servers": len(xvfb.ready()),
            "left": left,
        } == {
            "drawn again": 2,
            "displays drawn on, before and after": (1, True),
            "servers": 1,
            "left": {"locks": [], "sockets": []},
        }

    def test_a_virtual_display_killed_between_two_drawings_is_started_again(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """Someone kills the dashboard's Xvfb (SIGKILL: its socket is left): once the
        server has seen it end, the next drawing starts another, on the display it
        left.
        """
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        display = chimerax_animation.xvfb_displays()[0]
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            first = self.drawing(client)
            (server,) = xvfb.ready()
            os.kill(server, signal.SIGKILL)
            # The server learns that its Xvfb has ended from the thread that waits
            # for it: until that thread has taken the exit status, poll() says that
            # it runs, and a drawing that begins meanwhile is sent to the display
            # that is gone, where ChimeraX cannot connect.
            gone = chimerax_animation._SHARED_XVFB_PROC.wait(10) == -signal.SIGKILL
            stand_ins.chimerax.forget()
            again = self.drawing(client)
            drawn = {c["display"] for c in stand_ins.chimerax.launches()}
            servers = [(s["display"], pid == server) for pid, s in xvfb.ready().items()]

        assert {
            "drawn": (len(first), len(again)),
            "gone": gone,
            "servers (display, the killed one)": servers,
            "drawn on": drawn,
        } == {
            "drawn": (2, 2),
            "gone": True,
            "servers (display, the killed one)": [(display, True), (display, False)],
            "drawn on": {f":{display}"},
        }

    @pytest.mark.skipif(not sys.platform.startswith("linux"), reason=LINUX_ONLY)
    def test_a_dashboard_killed_with_sigkill_takes_its_virtual_display_with_it(
        self, run_folder, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """The kernel tells its Xvfb to end (SIGTERM) as the dashboard dies, and Xvfb
        removes its socket.
        """
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            with StandInDashboard(run_folder, gpus=1, tmp_dir=str(tmp)) as dashboard:
                dashboard.answering()
                status, _ = dashboard.ask(CATALOG, {"ids": ["kmeans:0"]})
                (server,) = xvfb.ready()
                dashboard.process.kill()
                ended = xvfb.ends_within(server, 10.0)
                left = xvfb.left()

        assert {
            "drawn": status,
            "its server ended": ended,
            "by": xvfb.ended().get(server),
            "left": left,
        } == {
            "drawn": 200,
            "its server ended": True,
            "by": signal.SIGTERM,
            "left": {"locks": [], "sockets": []},
        }

    def test_an_xvfb_without_displayfd_is_named_in_the_reply(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """An Xvfb older than X.Org 1.13 (2012): the page asks for ChimeraX (HTTP 503),
        as when there is no Xvfb, and the error says what to do: a newer Xvfb, or
        ``--offscreen``, not a display of the user's, which ChimeraX never draws on.
        """
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        with stand_in_xvfb(str(tmp_path), displayfd=False) as xvfb:
            status, reply = post(client, CATALOG, ids=["kmeans:0"])

        named = "cannot say when it is ready (-displayfd, an option of X.Org's"
        assert (status, reply.get("need_chimerax")) == (503, True)
        assert named in reply["error"] and "install a newer Xvfb" in reply["error"]
        assert "CRYODRGN_CHIMERAX_XVFB=0" in reply["error"]
        assert "DISPLAY" not in reply["error"]
        assert (stand_ins.chimerax.launches(), xvfb.ready()) == ([], {})

    def test_an_xvfb_that_cannot_start_where_offscreen_draws_is_tried_once(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """On a machine with a display, where ``--offscreen`` draws, the renders do not
        need the server's virtual display yet: one that cannot start (an Xvfb older than
        X.Org 1.13 here) fails no drawing, and is not tried again for each drawing.
        """
        monkeypatch.delenv("CRYODRGN_CHIMERAX_XVFB")
        monkeypatch.setenv("DISPLAY", ":0")
        monkeypatch.setattr(chimerax_animation, "_XVFB_FAILED_UNNEEDED", False)
        start = chimerax_animation._start_xvfb
        tried = []

        def counted(xvfb_bin: str):
            tried.append(xvfb_bin)

            return start(xvfb_bin)

        monkeypatch.setattr(chimerax_animation, "_start_xvfb", counted)
        with stand_in_xvfb(str(tmp_path), displayfd=False):
            drawn = [len(self.drawing(client)) for _ in range(2)]
            launches = stand_ins.chimerax.launches()

        assert {
            "drawn": drawn,
            "with --offscreen": [c["offscreen"] for c in launches],
            "Xvfb tried": len(tried),
        } == {"drawn": [2, 2], "with --offscreen": [True] * 4, "Xvfb tried": 1}

    @pytest.mark.parametrize("started_for", STARTED_FOR)
    def test_the_servers_display_serves_every_drawing_once_it_starts_after_failing(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch, started_for
    ):
        """On a machine with a display, where ``--offscreen`` draws, the server's
        virtual display fails to start once (it was not ready in time, say), and the
        drawing goes on without it. Then ``--offscreen`` is found failing, and the
        virtual display starts for the next drawing. Another ChimeraX is named in the
        header, whose ``--offscreen`` fails too: its renders draw on that display, and
        no render process starts one of its own.
        """
        monkeypatch.delenv("CRYODRGN_CHIMERAX_XVFB")
        monkeypatch.setenv("DISPLAY", ":0")
        monkeypatch.setenv(chimerax_animation._OFFSCREEN_UNAVAILABLE_ENV, "")
        monkeypatch.setattr(chimerax_animation, "_OFFSCREEN_UNAVAILABLE", set())
        monkeypatch.setattr(chimerax_animation, "_XVFB_FAILED_UNNEEDED", False)
        start = chimerax_animation._start_xvfb
        tried = []

        def failing_once(xvfb_bin: str):
            tried.append(xvfb_bin)

            if len(tried) == 1:
                raise chimerax_animation.ChimeraxUnavailableError(
                    "Could not start Xvfb for ChimeraX rendering: it was not ready "
                    "within 10 s"
                )

            return start(xvfb_bin)

        monkeypatch.setattr(chimerax_animation, "_start_xvfb", failing_once)
        os.makedirs(tmp_path / "other")
        zdim = stand_ins.gpu.zdim
        other = FakeChimeraX(write_fake_chimerax(str(tmp_path / "other"), zdim))
        other.set(opengl=False)
        with stand_in_xvfb(str(tmp_path)) as xvfb:
            drawn = [len(self.drawing(client))]
            chimerax_animation._remember_offscreen_unavailable(stand_ins.chimerax.path)
            stand_ins.chimerax.forget()
            body = STARTED_FOR[started_for]
            drawn.append(len(images_of(ask(client, CATALOG, **body))))
            on = [{c["display"] for c in stand_ins.chimerax.launches()}]
            monkeypatch.setenv("CHIMERAX_PATH", other.path)
            drawn.append(len(self.drawing(client)))
            on.append({c["display"] for c in other.launches() if not c["offscreen"]})
            servers = [(s["ppid"], s["display"]) for s in xvfb.ready().values()]

        display = chimerax_animation.xvfb_displays()[0]
        assert {
            "drawn": drawn,
            "virtual displays (started by, display)": servers,
            "drawn on once it started, and by the other ChimeraX": on,
        } == {
            "drawn": [2, len(body["ids"]), 2],
            "virtual displays (started by, display)": [(os.getpid(), display)],
            "drawn on once it started, and by the other ChimeraX": [{f":{display}"}]
            * 2,
        }


def animations_with_a_bad_file(mode: str):
    def request(flask_client, run_folder):
        with unreadable(sketch_volume(run_folder, 2)):
            body = dict(vol_indices=SKETCH_VOLUMES, mode=mode, gif_frames=4)
            return post(flask_client, ANIMATIONS, **body)

    return request


def catalog_with_a_bad_file(*ids: str):
    """The catalog volumes ``ids`` drawn, PC1·2's file unreadable."""

    def request(flask_client, run_folder):
        with unreadable(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")):
            return post(flask_client, CATALOG, ids=list(ids))

    return request


def path_with_a_bad_colour(flask_client, _run_folder):
    url, body = REQUESTS["path"]
    colours = ["#ff0000", "nosuchcolour", "#00ff00", "#0000ff"]
    return post(flask_client, url, **body, volume_colors=colours)


def redraw_after_a_decoded_file_went(gone: int):
    """The decoded path of ``REQUESTS`` drawn again, its file ``gone`` removed."""

    def request(flask_client, _run_folder):
        url, body = REQUESTS["path"]
        token = ask(flask_client, url, **body)["volume_cache_id"]
        os.remove(particle_explorer._mrc_cache.entries[token]["vol_files"][gone])

        return TestDecodedPathRequests.again(flask_client, token)

    return request


# What fails, what ChimeraX says about it, and how often ChimeraX is started in all: a
# failure on the second of three volumes must not start a third, nor, of a path
# decoded and drawn at once, of four. The catalog volumes and the decoded files are
# drawn with no level: a first file that cannot be read is left to ChimeraX, whose
# words are clearer than those of the server's own reader.
FAILURES = {
    "landscape cycle": (animations_with_a_bad_file("cycle"), "MRC file is trunc", 2),
    "rotating grid": (animations_with_a_bad_file("rotate_each"), "MRC file is tr", 1),
    "catalog volume": (
        catalog_with_a_bad_file("pc1:0", "pc1:1", "pc1:2"),
        "MRC file is truncated.",
        2,
    ),
    "first catalog volume": (
        catalog_with_a_bad_file("pc1:1", "pc1:0"),
        "MRC file is truncated.",
        1,
    ),
    "decoded path": (path_with_a_bad_colour, "Invalid color name or specifier", 2),
    "decoded file gone": (redraw_after_a_decoded_file_went(1), "No such file/path", 6),
    "first decoded file gone": (
        redraw_after_a_decoded_file_went(0),
        "No such file/path",
        5,
    ),
}

# Where ChimeraX draws: how the dashboard's error begins when ChimeraX failed there, and
# the exit status ChimeraX 1.9 ends with. In a window it runs on after a failure, ends
# with 0 and says why in its log only: the image that failed is missing.
WHERE = {
    "offscreen": ("ChimeraX exited with 70.", 70),
    "in a window": ("ChimeraX drew no image (", 0),
}


@pytest.fixture(params=WHERE)
def where(request, monkeypatch: pytest.MonkeyPatch) -> str:
    """ChimeraX started with ``--offscreen``, or in a window on a virtual display that
    takes no time to start.
    """
    if request.param == "in a window":
        monkeypatch.setenv("CRYODRGN_CHIMERAX_XVFB", "1")
        monkeypatch.setattr(
            chimerax_animation, "_ensure_shared_xvfb_display", lambda: ":91"
        )

    return request.param


def hung(stand_ins) -> list:
    return [c for c in stand_ins.chimerax.launches() if c["hung"]]


class ChimeraxSlots:
    """ChimeraX's slots in the server's process (``_CHIMERAX_SLOT_SEM``), as many as
    ``slots``, which count the renders that wait for one (``waiting``) and those that
    left theirs failing (``failed``: by then the request's ``stop`` is set). A render
    that took its slot at once and fails in it hands the slot to one that waits, and
    goes on only once that one has left the slot again: whether that one starts
    ChimeraX depends only on what the failing render did before it gave the slot back.
    """

    def __init__(self, slots: int) -> None:
        self._free = threading.Semaphore(slots)
        self._lock = threading.Condition()
        self._waited = threading.local()
        self._left_after_waiting = 0
        self.waiting = 0
        self.failed = 0

    def __enter__(self) -> None:
        with self._lock:
            self.waiting += 1

        self._waited.value = not self._free.acquire(blocking=False)

        if self._waited.value:
            self._free.acquire()

        with self._lock:
            self.waiting -= 1

    def __exit__(self, failed, *exc) -> None:
        with self._lock:
            self.failed += failed is not None
            hands_over = failed is not None and not self._waited.value
            hands_over = hands_over and self.waiting > 0
            seen = self._left_after_waiting

        self._free.release()

        with self._lock:
            if self._waited.value:
                self._left_after_waiting += 1
                self._lock.notify_all()
            elif hands_over:
                self._lock.wait_for(lambda: self._left_after_waiting > seen, 60)


# A dashboard of a few lines that waits for ChimeraX ``wait``s way, stopped by Ctrl-C.
CTRL_C_SCRIPT = """
import time
from concurrent.futures import ThreadPoolExecutor
from cryodrgn.dashboard.chimerax_animation import render_in_pool, run_chimerax_cmds


def draw(_=None):
    run_chimerax_cmds(["open volume.mrc"])


{wait}
"""
CTRL_C_WHILE = {
    "in the server's thread": "draw()",
    "in a thread pool": "ThreadPoolExecutor(1).submit(draw)\ntime.sleep(600)",
    "in the render processes": "render_in_pool(draw, [(0,), (1,)], n_jobs=2)",
}


class TestWhenChimeraxFails:
    """ChimeraX refuses a command (a volume file it cannot read, a colour that is none),
    or never ends: the request is answered as soon as ChimeraX has ended, or has been
    stopped, with ChimeraX's own words or with its time limit.

    ChimeraX is started with ``--exit``, so that it ends in a window too (under Xvfb):
    there it ran on after a failure, and the request never returned.
    """

    @pytest.mark.parametrize("what", FAILURES)
    def test_the_request_is_answered_with_what_chimerax_said(
        self, client, stand_ins, run_folder, where, what
    ):
        request, said, starts = FAILURES[what]
        status, reply = request(client, run_folder)
        launches = stand_ins.chimerax.launches()
        failed = [c for c in launches if c["errors"]]
        beginning, ended_with = WHERE[where]
        assert status == 500 and set(reply) == {"error"}, reply
        assert reply["error"].startswith(beginning)
        assert said in reply["error"] and said in failed[0]["error"]
        assert failed[0]["status"] == ended_with
        assert (len(failed), len(launches)) == (1, starts)

    @pytest.mark.parametrize("place", REQUESTS)
    def test_a_chimerax_that_never_ends_is_stopped_at_its_time_limit(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch, place
    ):
        """A ChimeraX left open (a test waited on one for three and a half days): each
        start has a time limit, here 1 s (``CRYODRGN_CHIMERAX_TIMEOUT_S``). Past it,
        ChimeraX is stopped with the helpers it started, and the request is answered
        long before the start would have ended by itself (after a minute here).
        """
        monkeypatch.setenv(chimerax_animation.CHIMERAX_TIMEOUT_ENV, "1")
        url, body = REQUESTS[place]
        with stand_ins.chimerax.hanging(cap_s=60.0):
            asked = time.monotonic()
            status, reply = post(client, url, **body)
            took = time.monotonic() - asked
            left = stand_ins.chimerax.left_running()

        hung = [c for c in stand_ins.chimerax.launches() if c["hung"]]
        stopped = "ChimeraX did not finish within 1 s and was stopped."
        assert (status, reply) == (500, {"error": stopped})
        assert (len(hung), left) == (1, [])
        assert took < 30.0

    @pytest.mark.parametrize("where", CTRL_C_WHILE)
    def test_ctrl_c_stops_the_chimerax_still_running(self, stand_ins, tmp_path, where):
        """ChimeraX starts in a session of its own, which the terminal's Ctrl-C does not
        reach: a dashboard stopped with Ctrl-C stops the ChimeraX it waits for, whether
        it waits in the server's thread, in a thread pool, or in the render processes.
        """
        script = tmp_path / "dashboard.py"
        script.write_text(CTRL_C_SCRIPT.format(wait=CTRL_C_WHILE[where]))
        package = os.path.dirname(os.path.dirname(chimerax_animation.__file__))
        starts = 2 if "render processes" in where else 1
        stand_ins.chimerax.forget()
        with stand_ins.chimerax.hanging(starts, cap_s=60.0):
            dashboard = subprocess.Popen(
                [sys.executable, str(script)],
                env=dict(os.environ, PYTHONPATH=os.path.dirname(package)),
                start_new_session=True,
            )
            try:
                deadline = time.monotonic() + 60
                while len(hung(stand_ins)) < starts:
                    assert time.monotonic() < deadline, "ChimeraX was not started"
                    try:
                        dashboard.wait(timeout=0.1)
                    except subprocess.TimeoutExpired:
                        continue

                    pytest.fail("the dashboard ended before ChimeraX was started")

                os.killpg(dashboard.pid, signal.SIGINT)
                dashboard.wait(timeout=30)
            finally:
                if dashboard.poll() is None:
                    os.killpg(dashboard.pid, signal.SIGKILL)

            left = stand_ins.chimerax.left_running()

        assert left == []

    @pytest.mark.parametrize(
        "told, saves, limit",
        [
            pytest.param(None, 1, 600.0, id="a still"),
            pytest.param(None, 40, 1320.0, id="forty frames"),
            pytest.param("2.5", 40, 2.5, id="told"),
            pytest.param("0.2", 1, 1.0, id="told less than a second"),
            pytest.param("inf", 1, 7 * 24 * 3600.0, id="told no limit"),
            pytest.param("1e12", 1, 7 * 24 * 3600.0, id="told more than a week"),
            pytest.param("soon", 1, 600.0, id="told no number"),
        ],
    )
    def test_the_time_limit_grows_with_the_images_saved(
        self, monkeypatch: pytest.MonkeyPatch, told, saves, limit
    ):
        """2 minutes, and 30 s more per image saved, 10 minutes at the least, so that a
        slow start is not cut short; ``CRYODRGN_CHIMERAX_TIMEOUT_S`` instead when it is
        a number (1 s at the least, a week at the most).
        """
        if told is None:
            monkeypatch.delenv(chimerax_animation.CHIMERAX_TIMEOUT_ENV, raising=False)
        else:
            monkeypatch.setenv(chimerax_animation.CHIMERAX_TIMEOUT_ENV, told)

        cmds = [
            "open map.mrc",
            *(f"save f{i}.png width 8 height 8" for i in range(saves)),
        ]
        assert chimerax_animation.chimerax_time_limit(cmds) == limit

    def test_a_failure_on_the_first_volume_of_a_path_is_answered_at_once(
        self, client, monkeypatch: pytest.MonkeyPatch
    ):
        """The waits are cut to a second here, and counted."""
        in_vain = []

        class Event(threading.Event):
            def wait(self, timeout=None):
                came = super().wait(timeout if timeout is None else min(timeout, 1.0))
                if not came and timeout is not None and timeout > 1.0:
                    in_vain.append(timeout)
                return came

        names = {name: getattr(threading, name) for name in ("Thread", "Lock")}
        monkeypatch.setattr(
            particle_explorer, "threading", SimpleNamespace(Event=Event, **names)
        )
        url, body = REQUESTS["path"]
        body = dict(body, view_matrix=None, anchor_indices=[5, 9])
        answer: dict = {}

        def decode() -> None:
            with client.application.test_client() as other:
                answer["reply"] = post(other, url, **body, volume_colors=["none"] * 2)

        request = threading.Thread(target=decode, daemon=True)
        request.start()
        request.join(30)
        assert answer["reply"][0] == 500
        assert "Invalid color name or specifier" in answer["reply"][1]["error"]
        assert in_vain == []

    def test_a_failure_on_a_path_drawn_as_it_is_decoded_is_answered_at_once(
        self, run_folder, tmp_path
    ):
        """The first image fails (a colour that is none) while the decode waits after
        its first volume: the reply comes at once, and the request's folder is removed.
        The decode, let go, stops at its next volume, which it cannot write, and makes
        no folder again. (A share on another GPU, under way or not started when its
        request fails, writes nothing either; a decode that starts once its request's
        folder is gone does nothing at all: ``test_dashboard_decode_workers.py``,
        ``test_a_decode_that_starts_after_its_folder_is_gone_does_nothing``.)
        """
        from cryodrgn.dashboard.tempdirs import session_root

        run = linked_run(run_folder, str(tmp_path / "run"))
        open(os.path.join(run, MARK_DECODES), "w").close()
        url, body = REQUESTS["path"]
        body = dict(body, view_matrix=None, n_points=0, volume_colors=["none"])
        before = set(os.listdir(session_root()))
        answer: dict = {}

        def decode() -> None:
            with create_app(workdir=run).test_client() as flask_client:
                answer["reply"] = post(flask_client, url, **body)

        with stand_in_gpu(run) as gpu, fake_chimerax(gpu.zdim) as chimerax:
            brake = gpu.hold = Brake()
            request = threading.Thread(target=decode)
            request.start()
            try:
                brake.let_through(1)
                request.join(60)
                answered_while_it_waits = not decode_marks(run)["decode_ended"]
            finally:
                brake.let_through(100)
                gpu.hold = None

            starts = len(chimerax.launches())
            soon(lambda: decode_marks(run)["decode_ended"])
            marks = decode_marks(run)

        status, reply = answer["reply"]
        assert {
            "reply": (status, "Invalid color name or specifier" in reply["error"]),
            "ChimeraX starts": starts,
            "answered while the decode waits": answered_while_it_waits,
            "decodes ended": len(marks["decode_ended"]),
            "its next volume failed": len(marks["failed_in_a_removed_folder"]),
            "folders left": set(os.listdir(session_root())) - before,
        } == {
            "reply": (500, True),
            "ChimeraX starts": 1,
            "answered while the decode waits": True,
            "decodes ended": 1,
            "its next volume failed": 1,
            "folders left": set(),
        }

    def test_a_failed_paths_folder_goes_even_as_its_decode_writes_its_next_volume(
        self, run_folder, tmp_path
    ):
        """The first image of a path drawn as it decodes fails, and the decode goes on
        to its next volume while the request's folder is removed: once the folder's
        files are gone, before the folder itself. The folder goes all the same, and the
        decode stops at that volume, which it cannot write: it does not fill a folder
        that volume would keep with the rest of the path.
        """
        from cryodrgn.dashboard.tempdirs import session_root

        run = linked_run(run_folder, str(tmp_path / "run"))
        open(os.path.join(run, MARK_DECODES), "w").close()
        url, body = REQUESTS["path"]
        body = dict(body, view_matrix=None, n_points=0, volume_colors=["none"])
        before = set(os.listdir(session_root()))
        rmdir = os.rmdir
        raced: list = []
        answer: dict = {}

        def removing(path, *args, **kwargs):
            """Before the request's folder itself goes, its decode writes its next
            volume (in the folder) or fails to.
            """
            name = os.path.basename(path)
            ours = name.startswith("cryodrgn_trajectory_mrc_") and name not in before

            if ours and not raced:
                raced.append(name)
                brake.let_through(1)
                soon(lambda: os.listdir(path) or decode_marks(run)["decode_ended"])

            return rmdir(path, *args, **kwargs)

        def decode() -> None:
            with create_app(workdir=run).test_client() as flask_client:
                answer["reply"] = post(flask_client, url, **body)

        with stand_in_gpu(run) as gpu, fake_chimerax(gpu.zdim):
            brake = gpu.hold = Brake()
            request = threading.Thread(target=decode)
            try:
                with pytest.MonkeyPatch.context() as mp:
                    mp.setattr(os, "rmdir", removing)
                    request.start()
                    brake.let_through(1)
                    request.join(60)
            finally:
                brake.let_through(100)
                gpu.hold = None

            soon(lambda: decode_marks(run)["decode_ended"])
            marks = decode_marks(run)

        status, reply = answer["reply"]
        assert {
            "reply": (status, "Invalid color name or specifier" in reply["error"]),
            "the folder removed as the decode went on": len(raced),
            "decodes ended": len(marks["decode_ended"]),
            "its next volume failed": len(marks["failed_in_a_removed_folder"]),
            "folders left": set(os.listdir(session_root())) - before,
        } == {
            "reply": (500, True),
            "the folder removed as the decode went on": 1,
            "decodes ended": 1,
            "its next volume failed": 1,
            "folders left": set(),
        }

    def test_after_a_failure_the_renders_that_wait_for_a_chimerax_slot_start_none(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """A path of eight points drawn as it decodes, on eight CPUs, renders in the
        server's process, where ChimeraX has four slots: four renders hold them, their
        starts held, and four wait for one. Every colour is refused: the four held fail,
        each handing its slot straight to one that waits, and the four that waited
        start no ChimeraX.
        """
        slots = ChimeraxSlots(4)
        monkeypatch.setattr(chimerax_animation, "_CHIMERAX_SLOT_SEM", slots)
        url, body = REQUESTS["path"]
        rows = [5, 9, 20, 31, 3, 7, 11, 13]
        colours = ["nosuchcolour"] * len(rows)
        body = dict(body, anchor_indices=rows, chimerax_cpus=8, volume_colors=colours)
        answer: dict = {}

        def draw() -> None:
            with client.application.test_client() as flask_client:
                answer["reply"] = post(flask_client, url, **body)

        with stand_ins.chimerax.holding(starts=4) as held:
            request = threading.Thread(target=draw)
            request.start()
            read_until(
                lambda: (len(held.held()), slots.waiting),
                lambda seen: seen == (4, 4),
                request,
                60,
            )
            held.release()
            request.join(60)

        status, reply = answer["reply"]
        launches = stand_ins.chimerax.launches()
        assert {
            "reply": (status, "Invalid color name or specifier" in reply["error"]),
            "ChimeraX starts": len(launches),
            "failed": len([c for c in launches if c["errors"]]),
        } == {"reply": (500, True), "ChimeraX starts": 4, "failed": 4}

    def test_after_the_decode_fails_the_renders_that_wait_for_a_slot_start_none(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """A path of twelve points drawn as it decodes, on eight CPUs: four renders hold
        ChimeraX's four slots, their starts held, and four wait for one, when the decode
        worker dies at the ninth volume. The four that wait start no ChimeraX, and the
        request fails with the decode.
        """
        slots = ChimeraxSlots(4)
        monkeypatch.setattr(chimerax_animation, "_CHIMERAX_SLOT_SEM", slots)
        url, body = REQUESTS["path"]
        rows = [5, 9, 20, 31, 3, 7, 11, 13, 15, 17, 19, 21]
        body = dict(body, anchor_indices=rows, chimerax_cpus=8)
        answer: dict = {}

        def draw() -> None:
            with client.application.test_client() as flask_client:
                answer["reply"] = post(flask_client, url, **body)

        def decoding() -> bool:
            named = particle_explorer.PIPELINE_DECODE_THREAD

            return any(thread.name == named for thread in threading.enumerate())

        brake = stand_ins.gpu.hold = Brake()
        try:
            with stand_ins.chimerax.holding(starts=4) as held:
                request = threading.Thread(target=draw)
                request.start()
                brake.let_through(8)
                read_until(
                    lambda: (len(held.held()), slots.waiting),
                    lambda seen: seen == (4, 4),
                    request,
                    60,
                )
                os.kill(decode_workers.pids()[0], signal.SIGKILL)
                read_until(decoding, lambda alive: not alive, request, 60)
                held.release()
                request.join(60)
        finally:
            stand_ins.gpu.hold = None

        status, reply = answer["reply"]
        assert {
            "reply": (status, "decode worker of GPU 0" in reply["error"]),
            "ChimeraX starts": len(stand_ins.chimerax.launches()),
        } == {"reply": (500, True), "ChimeraX starts": 4}


# A dashboard of a few lines, in a process of its own: two drawings that wait for each
# other do so for ever, and the test would with them. Each line on its standard input is
# a page's drawing of catalog volumes (its name and its request), which it starts in a
# thread of its own; it prints each reply as it comes: the name, the status and the
# number of images.
TWO_PAGES = """
import json
import sys
import threading

from cryodrgn.dashboard.app import create_app

app = create_app(workdir=sys.argv[1])


def draw(name, body):
    with app.test_client() as client:
        reply = client.post(
            "/api/volume_viewer/analyze_volumes_chimerax_batch", json=body
        )

    images = (reply.get_json() or {}).get("images") or []
    print(json.dumps([name, reply.status_code, len(images)]), flush=True)


for line in sys.stdin:
    threading.Thread(target=draw, args=json.loads(line), daemon=True).start()
"""

# How it prints a reply.
REPLY = r'^\["\w+", \d+, \d+\]$'

# The dashboard as ``cryodrgn dashboard`` serves it (``run_server``), on a port it
# chooses and prints, with the access token it is given.
SERVER = """
import sys

from cryodrgn.dashboard.app import run_server

run_server(sys.argv[1], port=0, access_token=sys.argv[2])
"""

# A dashboard of a few lines, in a process of its own, whose next drawing cannot start a
# render process (the user's limit of processes reached, say), or loky's manager thread,
# which hands them their renders (the limit counts threads too), in the case its first
# argument names (``REFUSED_WHILE``). It draws once more, the limit still reached, then
# it is stopped as ``cryodrgn dashboard`` stops (``close_render_workers``), or it ends
# without that, as a program that serves ``create_app`` itself may. It prints the
# drawing's error, the next drawing's values or error (none when it is not answered
# within 20 s), what became of another page's render under way (two minutes long), and
# the render processes started. Render processes that idled out are refused only once
# loky's manager thread has dealt with their ends: it starts processes again for tasks
# that came meanwhile. In the pool whose processes are left (or none), that thread then
# takes up none of the renders sent until the pool is killed, as when the dashboard is
# stopped before the thread ran.
REFUSED_START = """
import json
import sys
import threading
import time

from joblib.externals.loky import process_executor
from joblib.externals.loky.backend.process import LokyProcess

from cryodrgn.dashboard import chimerax_animation as cx

case = sys.argv[1]
start = LokyProcess._Popen
started = []
allowed = [None]  # how many render processes may start in all: None, any number
manager = process_executor._ExecutorManagerThread
handle = manager.process_result_item
take_up = manager.add_call_item_to_queue
start_manager = manager.start
ended = []
managers_refused = []
held_back = []


def counted(process):
    if allowed[0] is not None and len(started) >= allowed[0]:
        raise OSError(11, "Resource temporarily unavailable")  # EAGAIN

    popen = start(process)
    started.append(popen.pid)

    return popen


def handled(self, result_item):
    handle(self, result_item)

    if isinstance(result_item, int):  # a render process that ended
        ended.append(result_item)


def taken_up_once_killed(self):
    failed_all = self.executor_flags.kill_workers and not self.pending_work_items

    if held_back and not failed_all:
        return

    take_up(self)


def refused_once(thread):
    if not managers_refused:
        managers_refused.append(thread)
        raise RuntimeError("can't start new thread")

    return start_manager(thread)


def until(probe):
    deadline = time.monotonic() + 60
    pause = threading.Event()
    while not probe():
        if time.monotonic() > deadline:
            sys.exit("the render processes did not come to the case asked for")

        pause.wait(0.05)


def another_page():
    try:
        cx.render_in_pool(time.sleep, [(120,)], n_jobs=1)
        print("under way: drawn", flush=True)
    except RuntimeError as err:
        print("under way:", err, flush=True)


def draw(name, value):
    try:
        said = json.dumps(cx.render_in_pool(abs, [(value,)], n_jobs=1))
    except RuntimeError as err:
        said = str(err)

    print(f"{name}: {said}", flush=True)


LokyProcess._Popen = staticmethod(counted)
manager.process_result_item = handled
manager.add_call_item_to_queue = taken_up_once_killed
pages = []
if case == "no render process left":
    cx.RENDER_POOL_IDLE_S = 1.0
    cx.render_in_pool(abs, [(-1,)], n_jobs=1)
    until(lambda: len(ended) == len(started))
    allowed[0] = len(started)
    held_back.append(True)
elif case == "a render under way in the last one":
    cx.RENDER_POOL_IDLE_S = 1.0
    pages.append(threading.Thread(target=another_page, daemon=True))
    pages[0].start()
    until(lambda: cx._RENDER_POOL._under_way and len(ended) == len(started) - 1)
    allowed[0] = len(started)
    held_back.append(True)
elif case == "a new pool's manager thread":
    manager.start = refused_once
else:  # a new pool, three of whose processes start
    allowed[0] = 3

draw("refused", -2)
following = threading.Thread(target=draw, args=("next", -3), daemon=True)
following.start()
following.join(20)
print("render processes:", json.dumps(started), flush=True)
if case != "a new pool's first processes half started, in a program that just ends":
    cx.close_render_workers()

for page in pages:
    page.join(60)
"""

# The error of a drawing whose render process could not start.
REFUSED = "Could not draw: [Errno 11] Resource temporarily unavailable"

# What ChimeraX says of an image it cannot save with --offscreen, without OpenGL.
OPENGL_MISSING = "Unable to save images because OpenGL rendering is not available"

# The cases of ``REFUSED_START``, and what becomes of its drawing, of the next one, and
# of another page's render under way once the dashboard is stopped (none, or it fails at
# once). A refused process start is refused again; a manager thread's, once only.
REFUSED_WHILE = {
    "no render process left": (REFUSED, REFUSED, None),
    "a render under way in the last one": (
        REFUSED,
        REFUSED,
        "The render did not run (ShutdownExecutorError)",
    ),
    "a new pool's first processes half started": (REFUSED, REFUSED, None),
    "a new pool's first processes half started, in a program that just ends": (
        REFUSED,
        REFUSED,
        None,
    ),
    "a new pool's manager thread": (
        "Could not draw: can't start new thread",
        "[3]",
        None,
    ),
}

# A dashboard of a few lines, in a process of its own, where two pages draw at once as
# its render pool starts. The first page's first render process cannot start (the
# user's limit of processes reached for a moment) once the second page sends its volume,
# which waits on loky's lock meanwhile: the second then starts the pool's processes and
# its manager thread, slowly, as on a loaded machine, so that the first page's failure
# is dealt with while it does (they start once the first page asks for that lock). It
# prints each page's values or error, and the render processes started.
TWO_PAGES_AS_THE_POOL_STARTS = """
import json
import threading
import time

from joblib.externals.loky import process_executor
from joblib.externals.loky.backend.process import LokyProcess

from cryodrgn.dashboard import chimerax_animation as cx

executor = process_executor.ProcessPoolExecutor
submit, adjust = executor.submit, executor._adjust_process_count
start = LokyProcess._Popen
started = []
refused = []
second_sends = threading.Event()
second_starts = threading.Event()
first_asks = threading.Event()


class Asked:
    # loky's lock of an executor, which tells when the first page asks for it once its
    # start was refused.

    def __init__(self, lock):
        self.lock = lock

    def __enter__(self):
        if threading.current_thread().name == "first" and refused:
            first_asks.set()

        return self.lock.__enter__()

    def __exit__(self, *exc):
        return self.lock.__exit__(*exc)


def sent(self, *args, **kwargs):
    if not isinstance(self._shutdown_lock, Asked):
        self._shutdown_lock = self._flags.shutdown_lock = Asked(self._shutdown_lock)

    if threading.current_thread().name == "second":
        second_sends.set()

    try:
        return submit(self, *args, **kwargs)
    except OSError:
        second_starts.wait(20)  # the second page has taken loky's lock meanwhile
        raise


def adjusted(self):
    if threading.current_thread().name == "second" and not second_starts.is_set():
        second_starts.set()
        first_asks.wait(20)

    adjust(self)


def counted(process):
    if threading.current_thread().name == "first" and not refused:
        refused.append(process)
        second_sends.wait(20)
        raise OSError(11, "Resource temporarily unavailable")  # EAGAIN

    popen = start(process)
    started.append(popen.pid)

    return popen


def until(probe):
    deadline = time.monotonic() + 20
    pause = threading.Event()
    while not probe() and time.monotonic() < deadline:
        pause.wait(0.01)


def draw(value):
    try:
        said = json.dumps(cx.render_in_pool(abs, [(value,)], n_jobs=1))
    except RuntimeError as err:
        said = str(err)

    print(f"{threading.current_thread().name}: {said}", flush=True)


executor.submit, executor._adjust_process_count = sent, adjusted
LokyProcess._Popen = staticmethod(counted)
first = threading.Thread(target=draw, args=(-2,), name="first")
second = threading.Thread(target=draw, args=(-3,), name="second")
first.start()
until(lambda: refused)
second.start()
first.join(30)
second.join(30)
print("render processes:", json.dumps(started), flush=True)
cx.close_render_workers()
"""

# A dashboard of a few lines, in a process of its own, whose first drawing starts three
# render processes of a new pool, and the fourth cannot start (the user's limit of
# processes reached for a moment). A second page draws once that pool is shut down: if
# it is before the first page's failure has taken the pool away, the first page waits
# for the second page's drawing to go to a new pool. It prints each page's values or
# error, then, once the dashboard is stopped, the render processes started.
HALF_STARTED_AS_ANOTHER_PAGE_DRAWS = """
import json
import threading
import time

from joblib.externals.loky import process_executor
from joblib.externals.loky.backend.process import LokyProcess

from cryodrgn.dashboard import chimerax_animation as cx

pool = cx._RENDER_POOL
submit = process_executor.ProcessPoolExecutor.submit
start = LokyProcess._Popen
started = []
tried = []  # the pool that the first page sent its volume to


class Gate:
    # The pool's lock. The first page, when it finds its pool shut down as it comes to
    # take it, takes it only once the second page's drawing went to a new pool.

    def __init__(self, lock):
        self.lock = lock

    def __enter__(self):
        if threading.current_thread().name == "first" and shut_down():
            until(lambda: pool._executor is not tried[0])

        return self.lock.__enter__()

    def __exit__(self, *exc):
        return self.lock.__exit__(*exc)


def shut_down():
    return bool(tried) and tried[0]._flags.shutdown


def sent(self, *args, **kwargs):
    if threading.current_thread().name == "first":
        tried.append(self)

    return submit(self, *args, **kwargs)


def counted(process):
    if threading.current_thread().name == "first" and len(started) >= 3:
        raise OSError(11, "Resource temporarily unavailable")  # EAGAIN

    popen = start(process)
    started.append(popen.pid)

    return popen


def until(probe):
    deadline = time.monotonic() + 20
    pause = threading.Event()
    while not probe() and time.monotonic() < deadline:
        pause.wait(0.01)


def draw(value):
    try:
        said = json.dumps(cx.render_in_pool(abs, [(value,)], n_jobs=1))
    except RuntimeError as err:
        said = str(err)

    print(f"{threading.current_thread().name}: {said}", flush=True)


process_executor.ProcessPoolExecutor.submit = sent
LokyProcess._Popen = staticmethod(counted)
pool._lock = Gate(pool._lock)
first = threading.Thread(target=draw, args=(-2,), name="first")
second = threading.Thread(target=draw, args=(-3,), name="second")
first.start()
until(shut_down)
second.start()
first.join(30)
second.join(30)
cx.close_render_workers()
print("render processes:", json.dumps(started), flush=True)
"""

# A dashboard of a few lines, in a process of its own: four pages draw eight volumes
# each (half a minute each) on eight CPUs, more than the render processes and loky's
# queue for them hold (eight drawn and seventeen queued at most): the rest wait for
# loky's manager thread to put them there. A fifth page's drawing, sent once all of
# theirs were, is interrupted as it waits: its two volumes, which loky has not queued,
# are taken back. Then the dashboard is stopped, as ``cryodrgn dashboard`` stops. It
# prints what the first page is told, and the render processes of the pool.
TAKEN_BACK_IN_A_FULL_POOL = """
import json
import sys
import threading
import time

from joblib.externals import loky

from cryodrgn.dashboard import chimerax_animation as cx

pool = cx._RENDER_POOL
told = {}


def draw(name, values, n_jobs):
    try:
        told[name] = json.dumps(cx.render_in_pool(time.sleep, values, n_jobs=n_jobs))
    except BaseException as err:
        told[name] = str(err) or type(err).__name__


def until(probe):
    deadline = time.monotonic() + 60
    pause = threading.Event()
    while not probe():
        if time.monotonic() > deadline:
            sys.exit("the pages' volumes were not all sent")

        pause.wait(0.05)


pages = [
    threading.Thread(target=draw, args=(f"page {n}", [(30,)] * 8, 8), daemon=True)
    for n in range(4)
]
for page in pages:
    page.start()

until(lambda: pool._under_way == 32)
wait = loky.wait


def interrupted(*args, **kwargs):
    if threading.current_thread().name == "interrupted":
        raise KeyboardInterrupt

    return wait(*args, **kwargs)


loky.wait = interrupted
fifth = threading.Thread(target=draw, args=("fifth", [(1,), (1,)], 2))
fifth.name = "interrupted"
fifth.start()
fifth.join(10)
processes = cx.render_worker_pids()
cx.close_render_workers()
pages[0].join(20)
print("first page:", told.get("page 0"), flush=True)
print("render processes:", json.dumps(processes), flush=True)
"""

# A dashboard of a few lines, in a process of its own, whose render pool loses loky's
# manager thread while a drawing's two catalog volumes wait in it: the thread comes to a
# render process that idled out, is held there until the volumes are sent, then starts
# another process for them, and that start is refused (the user's limit of processes
# reached, say). It prints whether the thread ended so, with the pool's render
# processes of that moment, then each reply as it comes (the page's name, the status,
# the number of images and the error); each line on its standard input is another
# page's drawing (its name and its catalog ids). With "at once", its second argument,
# the drawing left in the pool does not look whether the pool can still answer it
# (``RENDER_POOL_CHECK_S``): only the next drawing can find the pool without its
# manager.
MANAGER_DIES = """
import json
import sys
import threading
import time

from joblib.externals.loky import process_executor
from joblib.externals.loky.backend.process import LokyProcess

from cryodrgn.dashboard import chimerax_animation as cx
from cryodrgn.dashboard.app import create_app

app = create_app(workdir=sys.argv[1])
manager = process_executor._ExecutorManagerThread
handle = manager.process_result_item
start = LokyProcess._Popen
holding = []  # the manager thread, once it holds a render process's end
let_go = threading.Event()
refused = []


def held(self, result_item):
    if isinstance(result_item, int) and not holding and not self.pending_work_items:
        holding.append(self)  # a render process idled out, nothing to draw
        let_go.wait(120)

    handle(self, result_item)


def refused_in_manager(process):
    if holding and not refused and isinstance(threading.current_thread(), manager):
        refused.append(process)
        raise OSError(11, "Resource temporarily unavailable")  # EAGAIN

    return start(process)


def draw(name, ids):
    with app.test_client() as client:
        reply = client.post(
            "/api/volume_viewer/analyze_volumes_chimerax_batch",
            json={"ids": ids, "chimerax_cpus": 2},
        )

    said = reply.get_json() or {}
    told = [name, reply.status_code, len(said.get("images") or []), said.get("error")]
    print(json.dumps(told), flush=True)


def until(probe):
    deadline = time.monotonic() + 60
    pause = threading.Event()
    while not probe():
        if time.monotonic() > deadline:
            sys.exit("the render pool did not come to the case asked for")

        pause.wait(0.05)


manager.process_result_item = held
LokyProcess._Popen = staticmethod(refused_in_manager)
if sys.argv[2] == "at once":
    cx.RENDER_POOL_CHECK_S = 3600.0

cx.RENDER_POOL_IDLE_S = 1.0
cx.render_in_pool(abs, [(-1,), (-2,)], n_jobs=2)  # the render processes start
until(lambda: holding)
cx.RENDER_POOL_IDLE_S = 300.0  # those of the next pool stay
first = ("first", ["pc1:0", "pc1:1"])
threading.Thread(target=draw, args=first, daemon=True).start()
until(lambda: cx._RENDER_POOL._under_way == 2)
pids = cx.render_worker_pids()
let_go.set()
holding[0].join(60)
ended = bool(refused) and not holding[0].is_alive()
print("manager ended:", json.dumps([ended, pids]), flush=True)
for line in sys.stdin:
    threading.Thread(target=draw, args=json.loads(line), daemon=True).start()
"""

# How it prints a reply.
REPLY_SAYING_WHY = r'^\["\w+", \d+, \d+, (null|".*")\]$'

# When the next drawing comes in ``MANAGER_DIES``: at once, while the drawing left in
# the pool does not look whether the pool can answer it, or once that drawing has found
# the pool without its manager and was answered.
NEXT_DRAWING = ("at once", "once the first is answered")

# What the drawing left in that pool is told.
NO_MANAGER = (
    "The render did not run (ShutdownExecutorError): The render processes were ended, "
    "as the thread that hands them their renders had stopped (the dashboard's terminal "
    "says why); the next drawing starts new ones."
)

# A dashboard of a few lines, in a process of its own, that draws two volumes on two
# CPUs. The first fails once the second has begun; the second waits to be let go, then
# starts ChimeraX unless the drawing's failure is marked, and fails (the reply removed
# its folder). Once the drawing has taken the first's failure, another render process
# dies (killed by the out-of-memory killer, say), and the pool breaks: loky comes to the
# second's process only once the drawing waits for loky's manager thread to end, or once
# the second, let go after the reply, has gone on, as on a loaded machine. It prints
# what the drawing was told, whether the second's process still ran then, and the files
# that the drawing left in the server's folder once that process has ended.
BROKEN_AFTER_A_FAILURE = """
import json
import os
import signal
import subprocess
import sys
import threading
import time

from joblib.externals.loky import process_executor

from cryodrgn.dashboard import chimerax_animation as cx
from cryodrgn.dashboard.tempdirs import session_root

marks = sys.argv[1]
manager = process_executor._ExecutorManagerThread
kill = process_executor.kill_process_tree
outcome_of = cx._outcome_of
failed = threading.Event()  # the drawing has taken the first volume's failure
waits = threading.Event()  # the drawing waits for loky's manager thread to end
loky_comes = threading.Event()  # loky may come to the second volume's process
told = {}


def volume(n, marks):
    import os
    import threading
    import time

    from cryodrgn.dashboard import chimerax_animation as cx

    def until(probe):
        deadline = time.monotonic() + 60
        pause = threading.Event()
        while not probe() and time.monotonic() < deadline:
            pause.wait(0.01)

    began = os.path.join(marks, f"began_{n}")
    with open(began + ".part", "w") as fh:
        fh.write(str(os.getpid()))

    os.replace(began + ".part", began)

    if n == 0:
        until(lambda: os.path.exists(os.path.join(marks, "began_1")))
        raise ValueError("The first volume's file is not a map.")

    until(lambda: os.path.exists(os.path.join(marks, "go")))

    if cx._TASK_STOP.get().is_set():  # what a ChimeraX start looks at first
        raise cx.RenderSkipped("Another render of the request failed.")

    raise RuntimeError("ChimeraX found no folder to draw into.")


def pid_of(n):
    with open(os.path.join(marks, f"began_{n}")) as fh:
        return int(fh.read())


def running(pid):
    state = subprocess.run(
        ["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True
    ).stdout.strip()

    return bool(state) and not state.startswith("Z")


def left():
    paths = [os.path.join(root, name) for name in os.listdir(root)]

    return sorted(os.path.basename(path) for path in paths if os.path.isfile(path))


def until(probe):
    deadline = time.monotonic() + 60
    pause = threading.Event()
    while not probe() and time.monotonic() < deadline:
        pause.wait(0.01)


def taken(future):
    ok, value = outcome_of(future)

    if not ok and value[0] == "value":
        failed.set()

    return ok, value


def joined(thread, timeout=None):
    if timeout:  # not 0, a look whether it ended: the drawing waits for it to end
        waits.set()

    threading.Thread.join(thread, timeout)


def reached_late(process):
    if process.pid == pid_of(1):
        until(lambda: waits.is_set() or loky_comes.is_set())

    kill(process)


def draw():
    volumes = [(0, marks), (1, marks)]
    try:
        said = cx.render_in_pool(volume, volumes, n_jobs=2)
    except Exception as err:
        said = f"{type(err).__name__}: {err}"

    told["ran as it was answered"] = running(pid_of(1))  # before loky comes to it
    told["reply"] = said


manager.join = joined
process_executor.kill_process_tree = reached_late
cx._outcome_of = taken
root = session_root()
page = threading.Thread(target=draw)
page.start()
until(failed.is_set)
busy = (pid_of(0), pid_of(1))
idle = [pid for pid in cx.render_worker_pids() if pid not in busy]
os.kill(idle[0], signal.SIGKILL)  # the pool breaks
page.join(120)
open(os.path.join(marks, "go"), "w").close()  # the second volume is let go
until(lambda: not running(pid_of(1)) or left())  # it ended, or went on and failed
loky_comes.set()
until(lambda: not running(pid_of(1)))
ran = told.get("ran as it was answered")
print("the drawing:", told.get("reply"), flush=True)
print("its second volume ran as it was answered:", json.dumps(ran), flush=True)
print("left in the server's folder:", json.dumps(left()), flush=True)
cx.close_render_workers()
"""


def code_under_test() -> dict:
    """The environment of a Python process that imports the code under test."""
    package = os.path.dirname(os.path.dirname(chimerax_animation.__file__))

    return dict(os.environ, PYTHONPATH=os.path.dirname(package))


def lines_of(process: subprocess.Popen) -> queue.Queue:
    """What ``process`` prints, line by line, as it comes (``None`` at its end)."""
    lines: queue.Queue = queue.Queue()

    def read() -> None:
        for line in process.stdout:
            lines.put(line.rstrip("\n"))

        lines.put(None)

    threading.Thread(target=read, daemon=True).start()

    return lines


def next_line(lines: queue.Queue, seconds: float, pattern: str = "") -> str | None:
    """The next line that matches ``pattern`` within ``seconds``: else ``None``."""
    ends = time.monotonic() + seconds
    while True:
        try:
            line = lines.get(timeout=max(0.0, ends - time.monotonic()))
        except queue.Empty:
            return None

        if line is None or re.search(pattern, line):
            return line


def lines_until(lines: queue.Queue, seconds: float, pattern: str | None = None) -> list:
    """The lines that come within ``seconds``, up to the first that matches ``pattern``
    and with it; without one, all of them to the end.
    """
    ends = time.monotonic() + seconds
    seen: list = []
    while True:
        line = next_line(lines, max(0.0, ends - time.monotonic()))

        if line is None:
            return seen

        seen.append(line)

        if pattern is not None and re.search(pattern, line):
            return seen


def running(pids) -> list:
    """Those of ``pids`` that still run (a zombie has ended), as ``ps`` tells."""
    alive = []
    for pid in pids:
        state = subprocess.run(
            ["ps", "-o", "stat=", "-p", str(pid)], capture_output=True, text=True
        ).stdout.strip()

        if state and not state.startswith("Z"):
            alive.append(pid)

    return alive


class TestPagesThatDrawAtOnce:
    """Several pages draw at once, each on as many CPUs as it asks for, while others
    decode: the drawings share the dashboard's render processes, which no decode uses.
    """

    def test_a_failed_drawing_leaves_another_pages_decode_alone(
        self, two_stand_in_gpus, run_folder
    ):
        """The first page decodes a path on two GPUs, the share of the second held;
        meanwhile the second draws two catalog volumes on two CPUs, one unreadable.
        """
        hold = os.path.join(run_folder, HOLD_DECODES)
        held_before = set(os.listdir(run_folder))
        replies = {}

        def held() -> list:
            return [n for n in os.listdir(run_folder) if n.startswith("held_")]

        def decode() -> None:
            with create_app(workdir=run_folder).test_client() as flask_client:
                replies["decode"] = post(flask_client, TRAJECTORY, **GENERATE)[0]

        with open(hold, "w") as fh:
            fh.write("1")

        decode_workers.stop()
        page = threading.Thread(target=decode)
        page.start()
        try:
            read_until(lambda: set(held()) - held_before, bool, page, 60)
            workers = decode_workers.pids()
            failing = os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")
            with unreadable(failing), create_app(workdir=run_folder).test_client() as c:
                status, reply = post(
                    c, CATALOG, ids=["pc1:0", "pc1:1"], chimerax_cpus=2
                )
                replies["drawing"] = status
        finally:
            os.remove(hold)
            page.join(60)
            for name in set(held()) - held_before:
                os.remove(os.path.join(run_folder, name))

        assert {
            "replies": replies,
            "ChimeraX's words": "MRC file is truncated" in reply["error"],
            "decode workers kept": (len(workers), decode_workers.pids() == workers),
        } == {
            "replies": {"drawing": 500, "decode": 200},
            "ChimeraX's words": True,
            "decode workers kept": (2, True),
        }

    def test_a_failed_drawing_leaves_another_pages_drawing_alone(
        self, client, stand_ins, run_folder
    ):
        """The first page draws four catalog volumes on two CPUs, its first ChimeraX
        start held; meanwhile the second draws two on two CPUs, one of them unreadable.
        """
        first = {}

        def draw() -> None:
            body = dict(ids=["pc1:0", "pc1:2", "pc1:3", "pc1:4"], chimerax_cpus=2)
            with client.application.test_client() as flask_client:
                first["reply"] = post(flask_client, CATALOG, **body)

        with stand_ins.chimerax.holding() as held:
            page = threading.Thread(target=draw)
            page.start()
            read_until(held.held, bool, page)
            with unreadable(os.path.join(run_folder, ANALYZE, "pc2", "vol_002.mrc")):
                second = post(client, CATALOG, ids=["pc2:0", "pc2:1"], chimerax_cpus=2)

            held.release()
            page.join(60)

        status, reply = first["reply"]
        assert {
            "first": (status, len(reply.get("images", []))),
            "second": (second[0], "MRC file is truncated" in second[1]["error"]),
        } == {"first": (200, 4), "second": (500, True)}

    def test_after_a_failure_the_renders_that_wait_for_a_render_process_start_none(
        self, client, stand_ins, run_folder, catalog
    ):
        """The first page draws seven catalog volumes on seven CPUs, their ChimeraX
        starts held: seven of the eight render processes are busy. Meanwhile the second
        draws four on four CPUs, which wait for the eighth and take their turns there:
        the second of them fails (its file is unreadable), and the two after it start
        no ChimeraX.
        """
        busy = chimerax_animation.RENDER_POOL_SIZE - 1
        others = [i for i in catalog if not i.startswith("pc1:")][:busy]
        pc1 = os.path.join(run_folder, ANALYZE, "pc1")
        unread = [os.path.join(pc1, f"vol_00{n}.mrc") for n in (2, 3, 4)]
        first: dict = {}

        def draw() -> None:
            body = dict(ids=others, chimerax_cpus=busy)
            with client.application.test_client() as flask_client:
                first["reply"] = post(flask_client, CATALOG, **body)

        chimerax_animation.stop_render_workers()  # eight new processes, none busy
        with stand_ins.chimerax.holding(starts=busy) as held:
            page = threading.Thread(target=draw)
            page.start()
            read_until(held.held, lambda h: len(h) == busy, page, 60)
            with ExitStack() as files:
                for path in unread:
                    files.enter_context(unreadable(path))
                body = dict(ids=["pc1:0", "pc1:1", "pc1:2", "pc1:3"], chimerax_cpus=4)
                second = post(client, CATALOG, **body)

            drawn = stand_ins.chimerax.launches()  # the held starts have not ended
            held.release()
            page.join(60)

        status, reply = first["reply"]
        assert {
            "first": (status, len(reply.get("images", []))),
            "second": (second[0], "MRC file is truncated" in second[1]["error"]),
            "its ChimeraX starts": len(drawn),
            "failed": len([c for c in drawn if c["errors"]]),
        } == {
            "first": (200, busy),
            "second": (500, True),
            "its ChimeraX starts": 2,
            "failed": 1,
        }

    def test_a_failed_drawing_is_answered_while_its_volumes_wait_behind_another_pages(
        self, client, stand_ins
    ):
        """The first page keeps seven of the eight render processes busy, its ChimeraX
        starts hanging. The second draws three catalog volumes on two CPUs: its first,
        held in the eighth process, is let go once a third page's two volumes wait for a
        process, so that its third is sent behind them; its second hangs, and is
        stopped. The second page is answered at once, not once the other pages free a
        process for its third volume, which starts no ChimeraX then.
        """
        pool = chimerax_animation._RENDER_POOL
        busy = chimerax_animation.RENDER_POOL_SIZE - 1
        fake = stand_ins.chimerax
        replies: dict = {}
        pages: dict = {}

        def draw(name: str, ids: list, cpus: int) -> threading.Thread:
            def ask_for_them() -> None:
                with client.application.test_client() as flask_client:
                    replies[name] = post(
                        flask_client, CATALOG, ids=ids, chimerax_cpus=cpus
                    )

            pages[name] = threading.Thread(target=ask_for_them)
            pages[name].start()

            return pages[name]

        chimerax_animation.stop_render_workers()  # eight new processes, none busy
        with ExitStack() as starts:
            starts.enter_context(fake.hanging(busy, cap_s=60.0))
            first = draw("first", [f"pc2:{n}" for n in range(busy)], busy)
            read_until(lambda: len(hung(stand_ins)), lambda n: n == busy, first, 60)
            held = starts.enter_context(fake.holding())
            second = draw("second", ["pc1:0", "pc1:1", "pc1:2"], 2)
            read_until(
                lambda: (len(held.held()), pool._under_way),
                lambda seen: seen == (1, busy + 2),
                second,
                60,
            )
            third = draw("third", ["kmeans:0", "kmeans:1"], 2)
            read_until(lambda: pool._under_way, lambda n: n == busy + 4, third, 60)
            # For the second page's second volume, then the third page's first.
            starts.enter_context(fake.hanging(2, cap_s=60.0))
            held.release()
            read_until(
                lambda: (len(hung(stand_ins)), pool._under_way),
                lambda seen: seen == (busy + 1, busy + 4),
                second,
                60,
            )
            stopped = hung(stand_ins)[-1]
            for pid in [stopped["pid"], *stopped["helpers"]]:
                os.kill(pid, signal.SIGKILL)

            second.join(10)
            answered = not second.is_alive()
            # The third page's first volume took the eighth process.
            read_until(lambda: len(hung(stand_ins)), lambda n: n == busy + 2, third, 60)
            fake.stop_what_is_left()  # the other pages' starts end
            for page in pages.values():
                page.join(60)

        third_volume = os.path.join(ANALYZE, "pc1", "vol_003.mrc")
        status, reply = replies["second"]
        assert {
            "answered at once": answered,
            "second": (status, reply["error"].startswith("ChimeraX exited with -9.")),
            "its third volume's starts": [
                c for c in fake.launches() if third_volume in " ".join(c["commands"])
            ],
            "a later drawing": post(
                client, CATALOG, ids=["kmeans:2", "kmeans:3"], chimerax_cpus=2
            )[0],
        } == {
            "answered at once": True,
            "second": (500, True),
            "its third volume's starts": [],
            "a later drawing": 200,
        }

    def test_a_drawing_failed_by_a_process_that_could_not_start_draws_nothing_later(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """The first render process to start cannot (the user's limit of processes is
        reached, say): that drawing fails, saying why. loky queued its first volume
        before it started its processes, in a pool whose manager thread never started:
        the volume fails with that pool, and the next drawing gets a new one. Nothing
        starts ChimeraX for the failed drawing, which would draw for nothing (its folder
        is gone).
        """
        from joblib.externals.loky.backend.process import LokyProcess

        start = LokyProcess._Popen
        refused: list = []

        def refused_once(process):
            if not refused:
                refused.append(process)
                raise OSError(11, "Resource temporarily unavailable")  # EAGAIN

            return start(process)

        chimerax_animation.stop_render_workers()  # the next drawing starts them
        monkeypatch.setattr(LokyProcess, "_Popen", staticmethod(refused_once))
        failed = post(client, CATALOG, ids=["pc1:0", "pc1:1"], chimerax_cpus=2)
        later = post(client, CATALOG, ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        chimerax_animation.stop_render_workers()  # once all that was sent has run
        pc1 = os.path.join(ANALYZE, "pc1", "")
        refusal = "Could not draw: [Errno 11] Resource temporarily unavailable"
        assert {
            "failed": failed,
            "later": (later[0], len(images_of(later[1]))),
            "starts for the failed drawing": [
                c for c in stand_ins.chimerax.launches() if pc1 in " ".join(c["argv"])
            ],
        } == {
            "failed": (500, {"error": refusal}),
            "later": (200, 2),
            "starts for the failed drawing": [],
        }

    def test_a_drawing_refused_a_process_is_answered_while_its_volume_under_way_runs(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """Two render processes are left (the others idled out) when the next drawing
        has to start more, and the first start fails (the user's limit of processes
        reached, say), as loky has handed the drawing's first volume to a process left,
        whose ``--offscreen`` start runs. The drawing is answered at once, while that
        start runs. Let go, the start fails for OpenGL, and the volume is not started
        again on the virtual display, into the drawing's folder, which the reply
        removed. The drawing leaves none of its volumes' leaves to begin in the server's
        folder.
        """
        from joblib.externals.loky.backend.process import LokyProcess

        from cryodrgn.dashboard.tempdirs import session_root

        fake = stand_ins.chimerax
        replies: dict = {}

        def draw(name: str, ids: list) -> threading.Thread:
            def ask_for_them() -> None:
                with client.application.test_client() as flask_client:
                    replies[name] = post(
                        flask_client, CATALOG, ids=ids, chimerax_cpus=2
                    )

            page = threading.Thread(target=ask_for_them)
            page.start()

            return page

        # A machine with a display, as in ``TestStartingChimerax``: ChimeraX draws with
        # --offscreen until the second drawing, else on the virtual display ":91".
        monkeypatch.delenv("CRYODRGN_CHIMERAX_XVFB")
        monkeypatch.setenv("DISPLAY", ":0")
        monkeypatch.setattr(
            chimerax_animation, "_ensure_shared_xvfb_display", lambda: ":91"
        )
        monkeypatch.setattr(chimerax_animation, "_XVFB_FAILED_UNNEEDED", False)
        monkeypatch.setattr(chimerax_animation, "RENDER_POOL_IDLE_S", 6.0)
        chimerax_animation.stop_render_workers()  # processes that idle out after 6 s
        try:
            with fake.holding(2) as held:
                page = draw("first", ["kmeans:0", "kmeans:1"])
                read_until(lambda: len(held.held()), lambda n: n == 2, page, 60)
                pids = chimerax_animation.render_worker_pids
                left = read_until(pids, lambda running: len(running) == 2, page, 60)
                held.release()
                page.join(60)

            start = LokyProcess._Popen
            first_volume = os.path.join(ANALYZE, "pc1", "vol_001.mrc")
            refused: list = []

            def first_volume_held() -> list:
                return [
                    h for h in fake.held() if first_volume in " ".join(h["commands"])
                ]

            def refused_once_drawing(process):
                """The first start fails once a process left holds a ChimeraX start of
                the drawing's first volume (five seconds at most).
                """
                if not refused:
                    refused.append(soon(first_volume_held, 5.0))
                    raise OSError(11, "Resource temporarily unavailable")  # EAGAIN

                return start(process)

            monkeypatch.setattr(
                LokyProcess, "_Popen", staticmethod(refused_once_drawing)
            )
            fake.set(opengl=False)
            before = set(os.listdir(session_root()))
            # A second start would be on the virtual display: it is listed as it starts,
            # before it fails in the drawing's folder, which the reply removed.
            with fake.holding(starts=2) as held:
                page = draw("second", ["pc1:0", "pc1:1"])
                soon(lambda: refused, 60)
                page.join(10)  # ten seconds to answer, while the start is held
                answered_while_it_ran = not page.is_alive()
                held.release()
                page.join(60)
                chimerax_animation.stop_render_workers()  # once that start has ended
                starts = [
                    h for h in held.held() if first_volume in " ".join(h["commands"])
                ]
        finally:
            chimerax_animation.stop_render_workers()  # none keeps this environment
            fake.set(opengl=True)

        files = sorted(set(os.listdir(session_root())) - before)
        assert {
            "its first volume held in a process left": [
                h["ppid"] in left for h in (refused[0] if refused else [])
            ],
            "answered while that start ran": answered_while_it_ran,
            "reply": replies["second"],
            "starts of its first volume": len(starts),
            "how that start ended": [
                (c["offscreen"], c["status"], c["error"])
                for c in fake.launches()
                if first_volume in " ".join(c["commands"])
            ],
            "leaves to begin left": [name for name in files if "_task_" in name],
        } == {
            "its first volume held in a process left": [True],
            "answered while that start ran": True,
            "reply": (500, {"error": REFUSED}),
            "starts of its first volume": 1,
            "how that start ended": [(True, 70, OPENGL_MISSING)],
            "leaves to begin left": [],
        }

    def test_an_interrupted_drawing_leaves_none_of_its_volumes_free_to_begin(
        self, monkeypatch: pytest.MonkeyPatch
    ):
        """Interrupted (Ctrl-C, in a script that draws from its main thread) while the
        volumes it sent wait for render processes: it takes their leave to begin back,
        so that none of them draws once a process takes it, and leaves nothing in the
        server's folder.
        """
        from concurrent.futures import Future

        from joblib.externals import loky

        from cryodrgn.dashboard.tempdirs import session_root

        def interrupted(*_args, **_kwargs):
            raise KeyboardInterrupt

        def never_begins(*_args) -> tuple:
            return Future(), None  # no executor

        pool = chimerax_animation._RENDER_POOL
        monkeypatch.setattr(pool, "_submit", never_begins)
        monkeypatch.setattr(loky, "wait", interrupted)
        before = set(os.listdir(session_root()))
        with pytest.raises(KeyboardInterrupt):
            chimerax_animation.render_in_pool(abs, [(-1,), (-2,), (-3,)], n_jobs=2)

        assert sorted(set(os.listdir(session_root())) - before) == []

    def test_a_drawing_whose_render_processes_die_twice_leaves_no_file_behind(
        self, monkeypatch: pytest.MonkeyPatch
    ):
        """A render process dies (killed, or out of memory) while a volume is in the
        pool, and again once the volume was sent once more: the drawing fails, saying
        so, and leaves nothing in the server's folder.
        """
        from concurrent.futures import Future

        from joblib.externals.loky import BrokenProcessPool

        from cryodrgn.dashboard.tempdirs import session_root

        killed = "A render process was killed."

        def broken(*_args) -> tuple:
            future: Future = Future()
            future.set_exception(BrokenProcessPool(killed))

            return future, None  # no executor

        monkeypatch.setattr(chimerax_animation._RENDER_POOL, "_submit", broken)
        before = set(os.listdir(session_root()))
        with pytest.raises(RuntimeError) as failed:
            chimerax_animation.render_in_pool(abs, [(-1,)], n_jobs=1)

        assert {
            "error": str(failed.value),
            "files left": sorted(set(os.listdir(session_root())) - before),
        } == {
            "error": f"A render process ended while it drew: {killed}",
            "files left": [],
        }

    def test_a_render_that_never_ends_is_ended_once_the_render_processes_are_stopped(
        self, monkeypatch: pytest.MonkeyPatch
    ):
        """A volume whose render never ends while a drawing waits for it, as in two
        full ``-n 24`` runs under load on della-rse (Dec 21), where the
        ``TestTrajectoryCatalogVolumes`` dashboard then never stopped. Told to stop, the
        render processes are let go once the renders under way are done, but they are
        waited for ``RENDER_POOL_STOP_S`` at most: then the render is ended with the
        processes, and the drawing fails, saying so.
        """
        from cryodrgn.dashboard.tempdirs import session_root

        def alive(pid: int) -> bool:
            try:
                os.kill(pid, 0)
            except ProcessLookupError:
                return False

            return True

        pool = chimerax_animation._RENDER_POOL
        monkeypatch.setattr(chimerax_animation, "RENDER_POOL_STOP_S", 2.0)
        chimerax_animation.stop_render_workers()  # new processes
        drawing: dict = {}

        def draw() -> None:
            try:
                chimerax_animation.render_in_pool(time.sleep, [(10**6,)], n_jobs=1)
            except RuntimeError as err:
                drawing["error"] = str(err)

        page = threading.Thread(target=draw, daemon=True)
        page.start()
        # Under way once a render process has taken the volume's leave to begin.
        begun = soon(
            lambda: pool._under_way == 1
            and not [f for f in os.listdir(session_root()) if "_task_" in f]
        )
        pids = chimerax_animation.render_worker_pids()
        stopping = threading.Thread(
            target=chimerax_animation.stop_render_workers, daemon=True
        )
        stopping.start()
        stopping.join(60)
        page.join(10)
        assert {
            "under way": begun,
            "stopped": not stopping.is_alive(),
            "error": drawing.get("error"),
            "render processes left": [pid for pid in pids if alive(pid)],
        } == {
            "under way": True,
            "stopped": True,
            "error": chimerax_animation._STOPPED_UNDER_WAY.format(2.0),
            "render processes left": [],
        }

    @pytest.mark.skipif(not sys.platform.startswith("linux"), reason=LINUX_ONLY)
    def test_a_render_process_killed_while_it_draws_takes_its_chimerax_with_it(
        self, client, stand_ins
    ):
        """A render process is killed while it draws one of two catalog volumes, both
        ChimeraX starts held: by the kernel, out of memory, or by loky as the pool
        breaks, which lists what a process started before it kills the process. That
        ChimeraX, in a session of its own, ends with the process: it would otherwise
        draw into the files of the volume sent again. The other start loky kills with
        its process. The drawing gets its images.
        """
        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        replies: dict = {}

        def draw() -> None:
            with client.application.test_client() as flask_client:
                replies["drawing"] = post(flask_client, CATALOG, **body)

        with stand_ins.chimerax.holding(starts=2) as held:
            page = threading.Thread(target=draw)
            page.start()
            starts = read_until(held.held, lambda h: len(h) == 2, page, 60)
            os.kill(starts[0]["ppid"], signal.SIGKILL)
            page.join(60)  # the starts of the volumes sent again are not held
            left = running([start["pid"] for start in starts])

        status, reply = replies["drawing"]
        assert {
            "drawing": (status, reply.get("error"), len(reply.get("images") or [])),
            "ChimeraX starts left running": left,
        } == {"drawing": (200, None, 2), "ChimeraX starts left running": []}

    def test_volumes_under_way_in_a_pool_that_broke_are_drawn_again_once_it_ended(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """Another render process dies while two catalog volumes draw, their ChimeraX
        starts held. loky fails the volumes at once, then kills the pool's processes
        one after the other, with what they started: here it comes to the two that draw
        the volumes only once those were started again, or once the drawing waits for
        it, as on a loaded machine. They are started again only once those processes
        have ended: two drawings of a volume at once write the same files, and one may
        read an image as the other writes it ("cannot identify image file").
        """
        from joblib.externals.loky import process_executor

        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        kill = process_executor.kill_process_tree
        drawing: set = set()  # the render processes that draw the volumes first
        started_again: list = []  # as loky came to each of those processes
        waits = threading.Event()  # the drawing waits for loky's thread to end
        replies: dict = {}

        def draw() -> None:
            with client.application.test_client() as flask_client:
                replies["drawing"] = post(flask_client, CATALOG, **body)

        def reached_late(process) -> None:
            if process.pid in drawing:
                soon(lambda: len(held.held()) > 2 or waits.is_set(), 60)
                started_again.append(len(held.held()) - 2)

            kill(process)

        def joined(timeout=None) -> None:
            """loky's thread joined: by the drawing, unless only to look whether it
            ended (no time).
            """
            if timeout != 0:
                waits.set()

            threading.Thread.join(manager, timeout)

        with stand_ins.chimerax.holding(starts=4) as held:
            page = threading.Thread(target=draw)
            page.start()
            first = read_until(held.held, lambda h: len(h) == 2, page, 60)
            drawing.update(start["ppid"] for start in first)
            manager = chimerax_animation._RENDER_POOL._executor._executor_manager_thread
            monkeypatch.setattr(manager, "join", joined)
            monkeypatch.setattr(process_executor, "kill_process_tree", reached_late)
            pids = chimerax_animation.render_worker_pids()
            os.kill([pid for pid in pids if pid not in drawing][0], signal.SIGKILL)
            read_until(lambda: started_again, lambda came: len(came) == 2, page, 60)
            held.release()
            page.join(60)

        status, reply = replies["drawing"]
        assert {
            "drawing": (status, reply.get("error"), len(reply.get("images") or [])),
            "volumes started again before loky came to each process": started_again,
        } == {
            "drawing": (200, None, 2),
            "volumes started again before loky came to each process": [0, 0],
        }

    def test_volumes_marked_failed_by_a_process_of_a_pool_that_broke_are_drawn_again(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """Another render process dies while two catalog volumes draw, their ChimeraX
        starts held. loky kills each process of the pool after what it started: here a
        process that draws is left to see its ChimeraX killed before loky kills it, as
        when loky's thread waits for a CPU between the two kills. It takes that for a
        failure of its volume and marks the drawing as failed, with a file in the
        server's folder. The volumes are drawn again all the same: the pool has ended
        by then, and they have not failed.
        """
        from joblib.externals.loky import process_executor

        from cryodrgn.dashboard.tempdirs import session_root

        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        kill = process_executor.kill_process_tree
        root = session_root()
        before = set(os.listdir(root))
        starts: dict = {}  # the render processes that draw -> their ChimeraX starts
        marked: list = []  # whether the drawing was marked as loky killed each
        replies: dict = {}

        def draw() -> None:
            with client.application.test_client() as flask_client:
                replies["drawing"] = post(flask_client, CATALOG, **body)

        def marks() -> list:
            """The files new in the server's folder, but a volume's leave to begin."""
            new = sorted(set(os.listdir(root)) - before)
            files = [name for name in new if os.path.isfile(os.path.join(root, name))]

            return [name for name in files if "_task_" not in name]

        def chimerax_first(process) -> None:
            if process.pid in starts:
                os.kill(starts[process.pid], signal.SIGKILL)
                marked.append(bool(soon(marks, 60)))

            kill(process)

        with stand_ins.chimerax.holding(starts=2) as held:
            page = threading.Thread(target=draw)
            page.start()
            first = read_until(held.held, lambda h: len(h) == 2, page, 60)
            starts.update((start["ppid"], start["pid"]) for start in first)
            monkeypatch.setattr(process_executor, "kill_process_tree", chimerax_first)
            pids = chimerax_animation.render_worker_pids()
            os.kill([pid for pid in pids if pid not in starts][0], signal.SIGKILL)
            page.join(60)  # the starts of the volumes sent again are not held

        status, reply = replies["drawing"]
        assert {
            "drawing": (status, reply.get("error"), len(reply.get("images") or [])),
            "marked as failed as loky killed each process that drew": marked,
        } == {
            "drawing": (200, None, 2),
            "marked as failed as loky killed each process that drew": [True, True],
        }

    def test_volumes_sent_again_to_a_pool_that_breaks_too_fail_once_its_processes_ended(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """Another render process dies while two catalog volumes draw, their ChimeraX
        starts held, and again in the new pool once the volumes sent again are held
        there: the drawing fails. loky kills the processes that drew first before what
        they started, and comes to those of the new pool only once the drawing has
        been answered, or once it waits for loky's thread, as on a loaded machine: it
        kills their ChimeraX, which each process takes for a failure of its volume,
        marking the drawing failed with a file in the server's folder, then kills the
        process. The drawing is answered only once those processes have ended: nothing
        of it runs then, and it leaves no mark in the server's folder.
        """
        from joblib.externals.loky import process_executor

        from cryodrgn.dashboard.tempdirs import session_root

        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        kill = process_executor.kill_process_tree
        root = session_root()
        before = set(os.listdir(root))
        first: dict = {}  # the render processes that draw first -> their ChimeraX
        again: dict = {}  # those that draw the volumes sent again -> their ChimeraX
        waits = threading.Event()  # the drawing waits for the new pool's loky thread
        marked: list = []  # whether the drawing was marked as loky came to each
        replies: dict = {}

        def draw() -> None:
            with client.application.test_client() as flask_client:
                answer = post(flask_client, CATALOG, **body)

            replies["running"] = running([*again, *again.values()])
            replies["drawing"] = answer

        def marks() -> list:
            """The files new in the server's folder, but a volume's leave to begin."""
            new = sorted(set(os.listdir(root)) - before)
            files = [name for name in new if os.path.isfile(os.path.join(root, name))]

            return [name for name in files if "_task_" not in name]

        def joined(timeout=None) -> None:
            """loky's thread joined: by the drawing, unless only to look whether it
            ended (no time).
            """
            if timeout != 0:
                waits.set()

            threading.Thread.join(manager, timeout)

        def reached_late(process) -> None:
            if process.pid in first:  # the process before its ChimeraX: no mark
                os.kill(process.pid, signal.SIGKILL)
                try:
                    os.kill(first[process.pid], signal.SIGKILL)
                except ProcessLookupError:
                    pass  # it ended with the process
            elif process.pid in again:
                soon(lambda: "drawing" in replies or waits.is_set(), 60)
                os.kill(again[process.pid], signal.SIGKILL)
                marked.append(bool(soon(marks, 10)))

            kill(process)

        with stand_ins.chimerax.holding(starts=4) as held:
            page = threading.Thread(target=draw)
            page.start()
            starts = read_until(held.held, lambda h: len(h) == 2, page, 60)
            first.update((start["ppid"], start["pid"]) for start in starts)
            monkeypatch.setattr(process_executor, "kill_process_tree", reached_late)
            pids = chimerax_animation.render_worker_pids()
            os.kill([pid for pid in pids if pid not in first][0], signal.SIGKILL)
            starts = read_until(held.held, lambda h: len(h) == 4, page, 60)[2:]
            again.update((start["ppid"], start["pid"]) for start in starts)
            manager = chimerax_animation._RENDER_POOL._executor._executor_manager_thread
            monkeypatch.setattr(manager, "join", joined)
            pids = chimerax_animation.render_worker_pids()
            os.kill([pid for pid in pids if pid not in again][0], signal.SIGKILL)
            page.join(60)
            threading.Thread.join(manager, 60)  # what it killed has ended

        status, reply = replies["drawing"]
        assert {
            "drawing": (status, reply["error"].split(":")[0]),
            "marked as loky came to each process of the new pool": marked,
            "running as it was answered": replies["running"],
            "left in the server's folder": marks(),
        } == {
            "drawing": (500, "A render process ended while it drew"),
            "marked as loky came to each process of the new pool": [True, True],
            "running as it was answered": [],
            "left in the server's folder": [],
        }

    def test_a_drawing_waits_once_for_a_pool_that_broke_and_does_not_end(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        """Another render process dies while two catalog volumes draw, their ChimeraX
        starts held, and loky's manager thread does not end (a process it killed hangs
        in the file system, say). The drawing fails once ``RENDER_POOL_END_S`` has
        passed, not once that time has passed for each of its volumes.
        """
        from joblib.externals.loky import process_executor

        manager = process_executor._ExecutorManagerThread
        clean_up = manager.join_executor_internals
        let_go = threading.Event()
        replies: dict = {}

        def draw() -> None:
            body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
            with client.application.test_client() as flask_client:
                replies["drawing"] = post(flask_client, CATALOG, **body)

        def slow_to_end(thread) -> None:
            if thread.executor_flags.broken is not None:
                let_go.wait(60)

            clean_up(thread)

        monkeypatch.setattr(chimerax_animation, "RENDER_POOL_END_S", 4.0)
        monkeypatch.setattr(manager, "join_executor_internals", slow_to_end)
        try:
            with stand_ins.chimerax.holding(starts=2) as held:
                page = threading.Thread(target=draw)
                page.start()
                first = read_until(held.held, lambda h: len(h) == 2, page, 60)
                drawing = {start["ppid"] for start in first}
                pids = chimerax_animation.render_worker_pids()
                killed = time.monotonic()
                os.kill([pid for pid in pids if pid not in drawing][0], signal.SIGKILL)
                page.join(60)
                took = time.monotonic() - killed
        finally:
            let_go.set()
            chimerax_animation.stop_render_workers()

        status, reply = replies["drawing"]
        assert {
            "drawing": (status, reply["error"].split(":")[0]),
            "answered within 1.5 times RENDER_POOL_END_S": took < 6.0,
        } == {
            "drawing": (500, "A render process ended while it drew"),
            "answered within 1.5 times RENDER_POOL_END_S": True,
        }

    def test_a_failed_drawing_is_answered_once_its_volume_in_a_broken_pool_has_ended(
        self, tmp_path
    ):
        """Two volumes draw on two CPUs. The first fails once the second has begun, and
        the drawing has taken that failure when another render process dies (killed by
        the out-of-memory killer, say): the pool breaks, and loky comes to the second's
        process late, as on a loaded machine. The drawing is answered once that process
        has ended, not while the second can still start ChimeraX into folders that the
        reply removes, and it leaves no mark of its failure in the server's folder.
        """
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        marks = tmp_path / "marks"
        marks.mkdir()
        env = dict(code_under_test(), TMPDIR=str(tmp))
        env.pop("CHIMERAX_PATH", None)
        dashboard = subprocess.Popen(
            [sys.executable, "-c", BROKEN_AFTER_A_FAILURE, str(marks)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
            start_new_session=True,
        )
        said = lines_of(dashboard)
        try:
            printed = lines_until(said, 180, "^left in the server's folder: ")
        finally:
            try:
                dashboard.wait(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(dashboard.pid, signal.SIGKILL)
                dashboard.wait()

        told: dict = {}
        for line in printed:
            name, _, words = line.partition(": ")
            told.setdefault(name, words)

        assert {
            "the drawing": told.get("the drawing"),
            "its second volume ran as it was answered": told.get(
                "its second volume ran as it was answered"
            ),
            "left in the server's folder": told.get("left in the server's folder"),
        } == {
            "the drawing": "ValueError: The first volume's file is not a map.",
            "its second volume ran as it was answered": "false",
            "left in the server's folder": "[]",
        }

    def test_a_failure_coming_back_after_a_broken_pool_still_replaces_a_skipped_one(
        self, monkeypatch: pytest.MonkeyPatch
    ):
        """Three volumes have begun when the first fails. The second comes back
        skipped (it saw that failure), then the third, as its render process ended and
        broke the pool, then the first, with its own failure, a ValueError. The drawing
        raises that, which the routes answer with 400, rather than that a render process
        ended, with 500.
        """
        from concurrent.futures import Future

        from joblib.externals import loky
        from joblib.externals.loky import BrokenProcessPool

        words = "The volume's file is not a map."
        skipped = ("skipped", "Another render of the request failed.")
        wait = loky.wait
        sent: list = []

        class Ended:
            """A pool that broke, shut down once its processes ended."""

            _executor_manager_thread = None

        pool = Ended()

        def begun(_task, _args, _stop, token) -> tuple:
            future: Future = Future()
            future.set_running_or_notify_cancel()  # a render process took it
            token.take()  # and it began there
            sent.append(future)

            return future, pool

        coming_back = [
            lambda: sent[1].set_result((False, skipped, ())),
            lambda: sent[2].set_exception(BrokenProcessPool("A process was killed.")),
            lambda: sent[0].set_result((False, ("value", words), ())),
        ]

        def one_at_a_time(futures, **kwargs) -> tuple:
            """As the drawing waits, the next of its volumes comes back."""
            coming_back.pop(0)()

            return wait(futures, **kwargs)

        monkeypatch.setattr(chimerax_animation._RENDER_POOL, "_submit", begun)
        monkeypatch.setattr(loky, "wait", one_at_a_time)
        with pytest.raises(ValueError) as failed:
            chimerax_animation.render_in_pool(abs, [(-1,), (-2,), (-3,)], n_jobs=3)

        assert str(failed.value) == words

    def test_two_pages_drawing_on_other_numbers_of_cpus_at_once_are_both_answered(
        self, stand_ins, run_folder, catalog
    ):
        """The first draws the run's 25 catalog volumes on three CPUs, its first three
        ChimeraX starts held; meanwhile the second draws four on two.
        """
        ids = list(catalog)
        env = {k: v for k, v in code_under_test().items() if k not in THREAD_VARIABLES}
        with stand_ins.chimerax.holding(starts=3) as held:
            dashboard = subprocess.Popen(
                [sys.executable, "-c", TWO_PAGES, run_folder],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                text=True,
                env=env,
                start_new_session=True,
            )
            replies = lines_of(dashboard)
            try:
                first = {"ids": ids, "chimerax_cpus": 3}
                dashboard.stdin.write(json.dumps(["first", first]) + "\n")
                dashboard.stdin.flush()
                deadline = time.monotonic() + 120
                while len(held.held()) < 3:
                    assert time.monotonic() < deadline, "the first page did not draw"
                    try:
                        dashboard.wait(timeout=0.05)
                    except subprocess.TimeoutExpired:
                        continue

                    pytest.fail("the dashboard ended before it drew")

                second = {"ids": ids[:4], "chimerax_cpus": 2}
                dashboard.stdin.write(json.dumps(["second", second]) + "\n")
                dashboard.stdin.flush()
                answered = [next_line(replies, 60, REPLY)]
                held.release()
                answered.append(next_line(replies, 60, REPLY))
            finally:
                dashboard.stdin.close()
                try:
                    dashboard.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    os.killpg(dashboard.pid, signal.SIGKILL)
                    dashboard.wait()

        assert [a and json.loads(a) for a in answered] == [
            ["second", 200, 4],
            ["first", 200, 25],
        ]

    def test_a_dashboard_stopped_while_it_draws_ends_at_once_and_so_do_its_renders(
        self, stand_ins, run_folder, tmp_path
    ):
        """It is stopped (SIGTERM) while it draws two catalog volumes on two CPUs,
        their ChimeraX starts held (a minute at most): it ends within 10 s, and so do
        they and the processes that started them. None of them leaves a temporary
        folder.
        """
        body = json.dumps({"ids": ["kmeans:0", "kmeans:1"], "chimerax_cpus": 2})
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        sent: dict = {}
        with stand_ins.chimerax.holding(starts=2) as held:
            dashboard = subprocess.Popen(
                [sys.executable, "-c", SERVER, run_folder, "a-token"],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                env=dict(code_under_test(), TMPDIR=str(tmp)),
                start_new_session=True,
            )
            said = lines_of(dashboard)
            try:
                running_on = next_line(said, 120, r"Running on http://127\.0\.0\.1:\d+")
                assert running_on, "the dashboard did not start"
                port = re.search(r"127\.0\.0\.1:(\d+)", running_on).group(1)
                url = f"http://127.0.0.1:{port}{CATALOG}"
                headers = {"Content-Type": "application/json"}
                headers["X-Cryodrgn-Token"] = "a-token"
                asked = urllib.request.Request(url, body.encode(), headers=headers)

                def draw() -> None:
                    try:
                        urllib.request.urlopen(asked, timeout=120).read()
                    except OSError as err:  # the dashboard ended under it
                        sent["error"] = err

                request = threading.Thread(target=draw, daemon=True)
                request.start()
                read_until(held.held, lambda h: len(h) == 2, request, 60)
                drawing = {pid for h in held.held() for pid in (h["pid"], h["ppid"])}
                dashboard.send_signal(signal.SIGTERM)
                try:
                    status = dashboard.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    status = None

                left = running(drawing)
                folders = os.listdir(tmp)
            finally:
                held.release()

                if dashboard.poll() is None:
                    os.killpg(dashboard.pid, signal.SIGKILL)
                    dashboard.wait()

        assert {
            "status": status,
            "left running": left,
            "its temporary folders": folders,
        } == {
            "status": 128 + signal.SIGTERM,
            "left running": [],
            "its temporary folders": [],
        }

    @pytest.mark.parametrize("case", REFUSED_WHILE)
    def test_a_dashboard_refused_a_start_in_its_render_pool_answers_and_ends_at_once(
        self, tmp_path, case
    ):
        """Its next drawing cannot start a render process (the user's limit of
        processes reached, say) when none is left (they idled out), while another
        page's render runs in the last one, or as a new pool starts its first ones; or,
        as a new pool starts, loky's manager thread, which hands them their renders (the
        limit counts threads too). The drawing after it is answered: refused again while
        the limit holds, drawn by a new pool where the thread's start was refused, once.
        Stopped right after, or ending without that (a program that serves
        ``create_app`` itself), the dashboard ends within 20 s, a render under way with
        it (its page is told), and it leaves nothing running, nothing in its temporary
        folder and no traceback in its terminal.
        """
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        env = dict(code_under_test(), TMPDIR=str(tmp))
        env.pop("CHIMERAX_PATH", None)
        dashboard = subprocess.Popen(
            [sys.executable, "-c", REFUSED_START, case],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
            start_new_session=True,
        )
        said = lines_of(dashboard)
        try:
            printed = lines_until(said, 120, "^render processes: ")
            try:
                status = dashboard.wait(timeout=20)
            except subprocess.TimeoutExpired:
                status = None
        finally:
            if dashboard.poll() is None:
                os.killpg(dashboard.pid, signal.SIGKILL)
                dashboard.wait()

        printed += lines_until(said, 10)
        told: dict = {}
        for line in printed:
            name, _, words = line.partition(": ")
            told.setdefault(name, words)

        under_way = told.get("under way", "").split(":")[0] or None
        started = json.loads(told.get("render processes", "[]"))
        drawing, next_drawing, render_under_way = REFUSED_WHILE[case]
        assert {
            "the drawing": told.get("refused"),
            "the next drawing": told.get("next"),
            "ended within 20 s, with": status,
            "the render under way": under_way,
            "tracebacks": [line for line in printed if "Traceback (most" in line],
            "left running": running(started),
            "its temporary folder": os.listdir(tmp),
        } == {
            "the drawing": drawing,
            "the next drawing": next_drawing,
            "ended within 20 s, with": 0,
            "the render under way": render_under_way,
            "tracebacks": [],
            "left running": [],
            "its temporary folder": [],
        }

    def test_a_start_refused_as_the_pool_starts_fails_only_the_page_it_was_for(
        self, tmp_path
    ):
        """Two pages draw at once as the render pool starts. The first page's first
        render process cannot start (the user's limit of processes reached for a
        moment), while the second page's volume waits to be sent; the second then
        starts the pool's processes and its manager thread, as the first page's failure
        is dealt with. The first page is told why, and the second page's volume is
        drawn: the pool it started is not ended for the first page's failure. Stopped
        then, the dashboard ends within 20 s, with no traceback in its terminal, and
        leaves nothing running.
        """
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        env = dict(code_under_test(), TMPDIR=str(tmp))
        env.pop("CHIMERAX_PATH", None)
        dashboard = subprocess.Popen(
            [sys.executable, "-c", TWO_PAGES_AS_THE_POOL_STARTS],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
            start_new_session=True,
        )
        said = lines_of(dashboard)
        try:
            printed = lines_until(said, 120, "^render processes: ")
            try:
                status = dashboard.wait(timeout=20)
            except subprocess.TimeoutExpired:
                status = None
        finally:
            if dashboard.poll() is None:
                os.killpg(dashboard.pid, signal.SIGKILL)
                dashboard.wait()

        printed += lines_until(said, 10)
        told: dict = {}
        for line in printed:
            name, _, words = line.partition(": ")
            told.setdefault(name, words)

        started = json.loads(told.get("render processes", "[]"))
        assert {
            "the first page": told.get("first"),
            "the second page": told.get("second"),
            "ended within 20 s, with": status,
            "tracebacks": [line for line in printed if "Traceback (most" in line],
            "left running": running(started),
        } == {
            "the first page": REFUSED,
            "the second page": "[3]",
            "ended within 20 s, with": 0,
            "tracebacks": [],
            "left running": [],
        }

    def test_a_pool_half_started_for_a_refused_page_is_ended_as_another_page_draws(
        self, tmp_path
    ):
        """The first drawing of a new render pool starts three of its processes, and
        the fourth cannot start (the user's limit of processes reached for a moment). A
        second page draws as that failure is dealt with: it finds the pool shut down,
        and goes to a new one. The first page is told why, the second page's volume is
        drawn, and the three processes are ended: once the dashboard is stopped, none
        is left running, and it ends within 20 s, with no traceback in its terminal.
        """
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        env = dict(code_under_test(), TMPDIR=str(tmp))
        env.pop("CHIMERAX_PATH", None)
        dashboard = subprocess.Popen(
            [sys.executable, "-c", HALF_STARTED_AS_ANOTHER_PAGE_DRAWS],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
            start_new_session=True,
        )
        said = lines_of(dashboard)
        told: dict = {}
        try:
            printed = lines_until(said, 120, "^render processes: ")
            for line in printed:
                name, _, words = line.partition(": ")
                told.setdefault(name, words)

            left = running(json.loads(told.get("render processes", "[]")))
            try:
                status = dashboard.wait(timeout=20)
            except subprocess.TimeoutExpired:
                status = None
        finally:
            if dashboard.poll() is None:
                os.killpg(dashboard.pid, signal.SIGKILL)
                dashboard.wait()

        printed += lines_until(said, 10)
        assert {
            "the first page": told.get("first"),
            "the second page": told.get("second"),
            "left running once it was stopped": left,
            "ended within 20 s, with": status,
            "tracebacks": [line for line in printed if "Traceback (most" in line],
        } == {
            "the first page": REFUSED,
            "the second page": "[3]",
            "left running once it was stopped": [],
            "ended within 20 s, with": 0,
            "tracebacks": [],
        }

    def test_a_dashboard_stopped_after_a_drawing_was_taken_back_from_a_full_pool(
        self, tmp_path
    ):
        """Four pages draw eight volumes each on eight CPUs, more than the render
        processes and loky's queue for them hold; a fifth page's drawing, interrupted,
        takes back its two volumes, which loky has not queued yet. Stopped then, the
        dashboard ends within 20 s, with no traceback in its terminal (loky's manager
        thread does not die on the volumes taken back), the first page is told that its
        drawing was ended with the render processes, and nothing is left running.
        """
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        env = dict(code_under_test(), TMPDIR=str(tmp))
        env.pop("CHIMERAX_PATH", None)
        dashboard = subprocess.Popen(
            [sys.executable, "-c", TAKEN_BACK_IN_A_FULL_POOL],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=env,
            start_new_session=True,
        )
        said = lines_of(dashboard)
        try:
            printed = lines_until(said, 120, "^render processes: ")
            try:
                status = dashboard.wait(timeout=20)
            except subprocess.TimeoutExpired:
                status = None
        finally:
            if dashboard.poll() is None:
                os.killpg(dashboard.pid, signal.SIGKILL)
                dashboard.wait()

        printed += lines_until(said, 10)
        told: dict = {}
        for line in printed:
            name, _, words = line.partition(": ")
            told.setdefault(name, words)

        started = json.loads(told.get("render processes", "[]"))
        assert {
            "the first page": told.get("first page", "").split(" before ")[0],
            "ended within 20 s, with": status,
            "tracebacks": [line for line in printed if "Traceback (most" in line],
            "left running": running(started),
        } == {
            "the first page": "The render did not run (ShutdownExecutorError): The "
            "Executor was shutdown with `kill_workers=True`",
            "ended within 20 s, with": 0,
            "tracebacks": [],
            "left running": [],
        }

    @pytest.mark.parametrize("next_drawing", NEXT_DRAWING)
    def test_a_drawing_whose_pool_lost_its_manager_is_answered_and_the_next_draws(
        self, stand_ins, run_folder, next_drawing
    ):
        """loky's manager thread of the render processes dies while a drawing's volumes
        wait in the pool: a render process idled out, and the start of another for them
        is refused (the user's limit of processes reached, say). loky never starts the
        thread again. The drawing is answered all the same, saying why, the pool's
        processes are ended, and the next drawing draws in a new pool, whether it comes
        at once or once the first is answered.
        """
        later = json.dumps(["later", ["kmeans:0", "kmeans:1"]]) + "\n"
        dashboard = subprocess.Popen(
            [sys.executable, "-c", MANAGER_DIES, run_folder, next_drawing],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            env=code_under_test(),
            start_new_session=True,
        )
        said = lines_of(dashboard)
        try:
            line = next_line(said, 120, "^manager ended: ")
            ended, pids = json.loads(line.partition(": ")[2]) if line else (None, [])

            if next_drawing == "at once":
                dashboard.stdin.write(later)
                dashboard.stdin.flush()

            replies = [next_line(said, 30, REPLY_SAYING_WHY)]
            left = running(pids)

            if next_drawing != "at once":
                dashboard.stdin.write(later)
                dashboard.stdin.flush()

            replies.append(next_line(said, 60, REPLY_SAYING_WHY))
        finally:
            dashboard.stdin.close()
            try:
                dashboard.wait(timeout=30)
            except subprocess.TimeoutExpired:
                os.killpg(dashboard.pid, signal.SIGKILL)
                dashboard.wait()

        answered = [json.loads(reply) for reply in replies if reply]
        assert {
            "its manager thread ended": ended,
            "replies": {name: rest for name, *rest in answered},
            "its render processes left running": left,
        } == {
            "its manager thread ended": True,
            "replies": {"first": [500, 0, NO_MANAGER], "later": [200, 2, None]},
            "its render processes left running": [],
        }

    def test_once_the_temporary_folder_is_removed_the_next_drawing_gets_its_images(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """The dashboard's temporary folder is removed while it serves, as a cleaner of
        /tmp removes folders left unused for days, once each render process has drawn a
        volume of the first drawing (their ChimeraX starts held until all are): they
        keep their temporary files in that folder. The next drawing gets its images all
        the same, and the processes that drew before are ended.
        """
        from cryodrgn.dashboard import tempdirs

        each = chimerax_animation.RENDER_POOL_SIZE
        first: dict = {}

        def draw() -> None:
            body = dict(ids=[f"pc1:{n}" for n in range(each)], chimerax_cpus=each)
            with client.application.test_client() as flask_client:
                first["reply"] = post(flask_client, CATALOG, **body)

        # A temporary folder of the test's own, where the render processes start next.
        monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
        monkeypatch.setattr(tempdirs, "_root", None)
        monkeypatch.setattr(tempdirs, "_root_pid", None)
        chimerax_animation.stop_render_workers()
        try:
            with stand_ins.chimerax.holding(starts=each) as held:
                page = threading.Thread(target=draw)
                page.start()
                read_until(held.held, lambda h: len(h) == each, page, 60)
                drew = len({start["ppid"] for start in held.held()})
                held.release()
                page.join(60)

            pids = chimerax_animation.render_worker_pids()
            shutil.rmtree(tempdirs.session_root())
            status, reply = post(
                client, CATALOG, ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2
            )
            ended = soon(lambda: not running(pids), 10)
        finally:
            chimerax_animation.stop_render_workers()  # none keeps the test's folder

        before_status, before = first["reply"]
        assert {
            "render processes that drew before": drew,
            "before": (before_status, len(before.get("images") or [])),
            "after": (status, reply.get("error"), len(reply.get("images") or [])),
            "the render processes that drew before ended": ended,
        } == {
            "render processes that drew before": each,
            "before": (200, each),
            "after": (200, None, 2),
            "the render processes that drew before ended": True,
        }

    def test_a_drawing_under_way_as_the_temporary_folder_goes_does_not_hold_the_next(
        self, client, stand_ins, tmp_path, monkeypatch: pytest.MonkeyPatch
    ):
        """Another page draws two catalog volumes on two CPUs, both ChimeraX starts
        held, when the dashboard's temporary folder is removed. The next drawing is
        answered while those starts are still held, in a new pool: the old pool's
        processes are killed with what they run, and the other page is told so.
        """
        from cryodrgn.dashboard import tempdirs

        body = dict(ids=["kmeans:0", "kmeans:1"], chimerax_cpus=2)
        replies: dict = {}

        def draw(name: str) -> threading.Thread:
            def ask_for_them() -> None:
                with client.application.test_client() as flask_client:
                    replies[name] = post(flask_client, CATALOG, **body)

            page = threading.Thread(target=ask_for_them)
            page.start()

            return page

        # A temporary folder of the test's own, where the render processes start next.
        monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
        monkeypatch.setattr(tempdirs, "_root", None)
        monkeypatch.setattr(tempdirs, "_root_pid", None)
        chimerax_animation.stop_render_workers()
        try:
            with stand_ins.chimerax.holding(starts=2) as held:
                other = draw("other page")
                read_until(held.held, lambda h: len(h) == 2, other, 60)
                shutil.rmtree(tempdirs.session_root())
                page = draw("next")
                page.join(30)
                answered_while_held = not page.is_alive()
                held.release()
                page.join(60)
                other.join(60)
        finally:
            chimerax_animation.stop_render_workers()  # none keeps the test's folder

        status, reply = replies["next"]
        other_status, other_reply = replies["other page"]
        assert {
            "answered while the other page's start was held": answered_while_held,
            "next": (status, reply.get("error"), len(reply.get("images") or [])),
            "the other page": (other_status, other_reply["error"].split(":")[0]),
        } == {
            "answered while the other page's start was held": True,
            "next": (200, None, 2),
            "the other page": (500, "The render did not run (ShutdownExecutorError)"),
        }


def white(images) -> list:
    """Which frames of the images of a reply (PNG or GIF) are white: a run of frames
    alike in one image counts once.
    """
    runs = []
    for src in images:
        frames = [frame is None for frame in read_render_frames(src, empty=True)]
        runs += [w for i, w in enumerate(frames) if i == 0 or w != frames[i - 1]]

    return runs


def catalog_showing_nothing(*ids: str, **more):
    """The catalog volumes ``ids`` drawn, the map of PC1·2 all zeros."""

    def request(flask_client, run_folder, _gpu):
        with nothing_to_show(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")):
            status, reply = post(flask_client, CATALOG, ids=list(ids), **more)

        return status, reply, reply.get("images", [])

    return request


def animations_showing_nothing(mode: str):
    """The sketch volumes animated, the map of the second all zeros."""

    def request(flask_client, run_folder, _gpu):
        with nothing_to_show(sketch_volume(run_folder, 2)):
            body = dict(vol_indices=SKETCH_VOLUMES, mode=mode, gif_frames=4)
            status, reply = post(flask_client, ANIMATIONS, **body)

        return status, reply, [item["gif_b64"] for item in reply.get("items", [])]

    return request


def decoded_showing_nothing(url: str, body: dict, empty: set, *, again=None):
    """``body`` asked for, the particle rows ``empty`` decoded to maps of zeros (-1: the
    points between particles); with ``again``, the decoded volumes then drawn again.
    """

    def request(flask_client, _run_folder, gpu):
        gpu.empty = set(empty)
        try:
            status, reply = post(flask_client, url, **body)
        finally:
            gpu.empty = set()

        if again is not None and status == 200:
            token = reply["volume_cache_id"]
            status, reply = TestDecodedPathRequests.again(flask_client, token, **again)

        return status, reply, [b for b in reply.get("images", []) if b is not None]

    return request


def explorer_gif_showing_nothing(flask_client, _run_folder, _gpu):
    """The rotating GIF of the grid's second volume, its map all zeros by then."""
    token = ask(flask_client, EXPLORER, **GRID)["volume_cache_id"]
    files = particle_explorer._mrc_cache.entries[token]["vol_files"]
    cell = dict(rows=GRID["rows"], volume_cache_id=token, cell_index=1, gif_frames=4)
    with nothing_to_show(files[1]):
        status, reply = post(flask_client, EXPLORER, mode="animate", **cell)

    return status, reply, [reply["image"]] if "image" in reply else []


def redraw_showing_nothing(*gone: int, **more):
    """The decoded path drawn again, the maps of its volumes ``gone`` zeros by then."""

    def request(flask_client, _run_folder, _gpu):
        url, body = REQUESTS["path"]
        token = ask(flask_client, url, **body)["volume_cache_id"]
        files = particle_explorer._mrc_cache.entries[token]["vol_files"]
        with ExitStack() as zeros:
            for at in gone:
                zeros.enter_context(nothing_to_show(files[at]))

            status, reply = TestDecodedPathRequests.again(flask_client, token, **more)

        return status, reply, reply.get("images", [])

    return request


ONE = "{} shows nothing at this contour level: its frame is white."
SOME = "{} show nothing at this contour level: their frames are white."

# The path with a point between each two of its particles; only the two first points
# between are decoded.
BETWEEN = dict(PATH, anchor_indices=PATH_ROWS, render_backend="chimerax", n_points=1)
BETWEEN["decode_indices"] = [1, 3]

# Where volumes show nothing at their contour level, which frames of the reply's images
# are white (``white``), and what its warning says. The pages name a catalog volume by
# its title, a sketch volume or a cell of the explorer's grid by the label it shows
# (``labels``, letters below 27 cells), a decoded volume by its place on the path.
NOTHING_SHOWN = {
    "catalog volume": (
        catalog_showing_nothing("pc1:0", "pc1:1", "pc1:2"),
        [False, True, False],
        ONE.format("PC1 sample 2/10"),
    ),
    "first catalog volume": (
        catalog_showing_nothing("pc1:1", "pc1:0"),
        [True, False],
        ONE.format("PC1 sample 2/10"),
    ),
    "level above every volume": (
        catalog_showing_nothing("pc1:0", "pc1:2", iso_level=1e9),
        [True, True],
        SOME.format("PC1 sample 1/10 and PC1 sample 3/10"),
    ),
    "landscape cycle": (
        animations_showing_nothing("cycle"),
        [False, True, False],
        ONE.format("Volume B"),
    ),
    "rotating grid": (
        animations_showing_nothing("rotate_each"),
        [False, True, False],
        ONE.format("Volume B"),
    ),
    "explorer grid": (
        decoded_showing_nothing(EXPLORER, GRID, {GRID["rows"][1]}),
        [False, True, False],
        ONE.format("Volume B"),
    ),
    "first cell of the explorer's grid": (
        decoded_showing_nothing(EXPLORER, GRID, {GRID["rows"][0]}),
        [True, False, False],
        ONE.format("Volume A"),
    ),
    "explorer grid, the page's labels": (
        decoded_showing_nothing(
            EXPLORER, dict(GRID, labels=["A1", "A2", "A3"]), {GRID["rows"][1]}
        ),
        [False, True, False],
        ONE.format("Volume A2"),
    ),
    "explorer GIF": (explorer_gif_showing_nothing, [True], ONE.format("Volume B")),
    "decoded path": (
        decoded_showing_nothing(*REQUESTS["path"], {PATH_ROWS[1]}),
        [False, True, False, False],
        ONE.format("Volume 2"),
    ),
    "first point of a decoded path": (
        decoded_showing_nothing(
            TRAJECTORY, dict(REQUESTS["path"][1], view_matrix=None), {PATH_ROWS[0]}
        ),
        [True, False, False, False],
        ONE.format("Volume 1"),
    ),
    "points between decoded": (
        decoded_showing_nothing(TRAJECTORY, BETWEEN, {-1}),
        [True, True],
        SOME.format("Volumes 2 and 4"),
    ),
    "points between drawn again": (
        decoded_showing_nothing(TRAJECTORY, BETWEEN, {-1}, again={}),
        [True, True],
        SOME.format("Volumes 2 and 4"),
    ),
    "decoded path drawn again": (
        redraw_showing_nothing(1, 3),
        [False, True, False, True],
        SOME.format("Volumes 2 and 4"),
    ),
}


def asked(place: str):
    """The request of ``REQUESTS`` at ``place``: its reply."""

    def request(flask_client) -> dict:
        url, body = REQUESTS[place]

        return ask(flask_client, url, **body)

    return request


def drawn_again(flask_client) -> dict:
    """The decoded path of ``REQUESTS`` drawn again: the reply."""
    url, body = REQUESTS["path"]
    token = ask(flask_client, url, **body)["volume_cache_id"]
    status, reply = TestDecodedPathRequests.again(flask_client, token)
    assert status == 200, reply

    return reply


# Requests whose volumes all show something.
ALL_SHOWN = {**{place: asked(place) for place in REQUESTS}, "path again": drawn_again}


class TestVolumesThatShowNothing:
    """A volume that shows nothing at its contour level (none of it above the level):
    ChimeraX draws its frame white, and ends as when all goes well. The reply brings
    every image, and a ``warning`` that names the volumes whose frames are white, as
    the page names them.
    """

    @pytest.mark.parametrize("place", NOTHING_SHOWN)
    def test_their_frames_are_white_and_the_warning_names_them(
        self, client, stand_ins, run_folder, place
    ):
        request, frames, warning = NOTHING_SHOWN[place]
        status, reply, images = request(client, run_folder, stand_ins.gpu)
        launches = stand_ins.chimerax.launches()
        assert status == 200, reply
        assert white(images) == frames
        assert reply["warning"] == warning
        assert {(c["status"], len(c["errors"])) for c in launches} == {(0, 0)}

    @pytest.mark.parametrize("place", ALL_SHOWN)
    def test_a_reply_whose_volumes_all_show_has_no_warning(self, client, place):
        assert "warning" not in ALL_SHOWN[place](client)


@contextmanager
def drawn_at(path: str, apix: float):
    """The map at ``path`` at a pixel size of ``apix`` for a while: the same values."""
    data, _ = parse_mrc(path)
    kept = path + ".kept"
    os.replace(path, kept)
    try:
        write_mrc(path, np.asarray(data), Apix=apix)
        yield
    finally:
        os.replace(kept, path)


def explorer_gif(flask_client) -> list:
    """The frames of a rotating GIF of the explorer's grid."""
    grid = ask(flask_client, EXPLORER, rows=[3], mode="static")
    cell = dict(rows=[3], mode="animate", volume_cache_id=grid["volume_cache_id"])
    gif = ask(flask_client, EXPLORER, cell_index=0, gif_frames=4, **cell)["image"]

    return read_render_frames(gif)


def landscape(mode: str):
    """The frames of the volume landscape's sketch volumes, drawn in ``mode``."""

    def request(flask_client) -> list:
        body = dict(vol_indices=SKETCH_VOLUMES, mode=mode, gif_frames=4)
        items = ask(flask_client, ANIMATIONS, **body)["items"]

        return [frame for item in items for frame in frames_of(item)]

    return request


# Each kind of drawing (stills, the GIF of one volume, a session of several volumes),
# where a page asks for it: the frames of its images.
DRAWINGS = {
    "explorer grid": lambda c: images_of(ask(c, EXPLORER, rows=[3, 7], mode="static")),
    "explorer GIF": explorer_gif,
    "catalog": lambda c: images_of(ask(c, CATALOG, ids=["kmeans:0", "pc1:1"])),
    "decoded path": lambda c: images_of(asked("path")(c)),
    "landscape cycle": landscape("cycle"),
    "rotating grid": landscape("rotate_each"),
}


class TestSpecksHidden:
    """ChimeraX hides the specks of each volume it draws (``surface dust``): the pieces
    of its surface no longer than a tenth of the map's longest side, and 10 A at the
    most. The run's maps are 30 A across (64 voxels of 0.47 A): at 2 SDs their main
    piece is 9 to 10 A long, which a fixed 10 A hides.
    """

    @pytest.mark.parametrize("place", DRAWINGS)
    def test_each_drawing_hides_the_specks_of_a_tenth_of_its_map(self, client, place):
        assert {frame["dust"] for frame in DRAWINGS[place](client)} == {3.0}

    def test_maps_100_A_across_or_more_hide_the_specks_of_10_A(
        self, client, stand_ins, run_folder
    ):
        """PC1·2 at 3 A a voxel (192 A across) in a catalog drawing beside PC1·1, and
        the second sketch volume so in a rotating grid, whose volumes are drawn in one
        ChimeraX session.
        """
        with drawn_at(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc"), 3.0):
            stills = images_of(ask(client, CATALOG, ids=["pc1:0", "pc1:1"]))

        stand_ins.chimerax.forget()
        with drawn_at(sketch_volume(run_folder, 2), 3.0):
            body = dict(vol_indices=SKETCH_VOLUMES, mode="rotate_each", gif_frames=4)
            items = ask(client, ANIMATIONS, **body)["items"]

        assert {
            "stills": [image["dust"] for image in stills],
            "rotating grid": [{frame["dust"] for frame in frames_of(i)} for i in items],
            "its sessions": len(stand_ins.chimerax.launches()),
        } == {
            "stills": [3.0, 10.0],
            "rotating grid": [{3.0}, {10.0}, {3.0}],
            "its sessions": 1,
        }

    def test_a_map_whose_header_cannot_be_read_is_left_to_chimerax_with_10_A(
        self, client, stand_ins, run_folder
    ):
        with unreadable(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")):
            status, reply = post(client, CATALOG, ids=["pc1:1"])

        (start,) = stand_ins.chimerax.launches()
        assert {
            "status": status,
            "specks hidden": commands_of(start, "surface dust"),
            "ChimeraX's words": "MRC file is truncated" in reply["error"],
        } == {
            "status": 500,
            "specks hidden": ["surface dust all size 10"],
            "ChimeraX's words": True,
        }


class TestFramesSavedAgainOnThreads:
    """Each image ChimeraX saves is saved again with Matplotlib, at one square size:
    the frames of a rotating GIF on up to eight threads at once, the stills of a path
    on the server's threads, and all of them beside the plots other pages ask for.
    """

    @pytest.mark.parametrize("place", DRAWINGS)
    def test_each_image_is_saved_from_a_figure_of_its_own_not_one_of_pyplots(
        self, client, monkeypatch: pytest.MonkeyPatch, place
    ):
        """pyplot keeps one list of figures for the whole process, and of two threads
        that ask it for a new figure at the same moment one can be handed the other's.
        Both frames were then drawn on that figure, and a frame was saved white or with
        the other's picture. So each image is drawn on a figure made for it alone, which
        pyplot does not hold. Only what a thread saves while it saves an image again is
        looked at: a plot another thread draws meanwhile is pyplot's, under the lock.
        """
        save_again, savefig = chimerax_animation._mpl_retrim_png, Figure.savefig
        this_thread = threading.local()
        saved = []

        def marked(*args, **kwargs):
            this_thread.saves_again = True
            try:
                return save_again(*args, **kwargs)
            finally:
                this_thread.saves_again = False

        def noted(figure, *args, **kwargs):
            if getattr(this_thread, "saves_again", False):
                saved.append((figure, figure.canvas.manager))

            return savefig(figure, *args, **kwargs)

        monkeypatch.setattr(chimerax_animation, "_mpl_retrim_png", marked)
        monkeypatch.setattr(Figure, "savefig", noted)
        assert DRAWINGS[place](client)
        assert {
            "images saved again": bool(saved),
            "from a figure of pyplot's": sum(m is not None for _, m in saved),
            "from a figure saved before": len(saved) - len({id(f) for f, _ in saved}),
        } == {
            "images saved again": True,
            "from a figure of pyplot's": 0,
            "from a figure saved before": 0,
        }
