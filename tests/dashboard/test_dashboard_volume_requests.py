"""Decoding volumes and drawing them with ChimeraX: what the pages ask the server for, and
what cannot be seen in a page.

The requests of the particle explorer's volume panel, the trajectory creator (catalog
volumes, volumes decoded along a path) and the volume landscape page, as the pages send
them: what each reply holds, what is refused and with which message, who may decode, how
ChimeraX is started and found, and what the user is told when it fails. The stand-ins of
``tests/dashboard/stand_ins.py`` replace ``cryodrgn eval_vol`` and the ChimeraX program,
as in ``test_dashboard_volumes.py``, where the same pages are driven by a user.
"""

import base64
import io
import os
import threading
import time
from contextlib import nullcontext
from itertools import combinations
from types import SimpleNamespace

import numpy as np
import pytest

from cryodrgn.dashboard import chimerax_animation, particle_explorer
from cryodrgn.dashboard.app import create_app
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_catalog
from cryodrgn.mrcfile import parse_mrc
from tests.dashboard.conftest import DASHBOARD_ANALYZE_EPOCH
from tests.dashboard.stand_ins import (
    FakeChimeraX,
    _stop_joblib_workers,
    catalog_identity,
    fake_chimerax,
    read_render,
    read_render_frames,
    read_stand_in_volume,
    stand_in_gpu,
    write_fake_chimerax,
)
from tests.dashboard.volumes_support import (
    ANALYZE,
    ANIMATIONS,
    Brake,
    CATALOG,
    EXPLORER,
    SKETCH_VOLUMES,
    TRAJECTORY,
    after_turns,
    camera_of,
    direction,
    latents,
    linked_run,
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
    dashboard then renders in this process, one volume after the other."""
    reply = flask_client.post(url, json={"chimerax_cpus": 1, **body})
    return reply.status_code, reply.get_json()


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


def commands_of(launch: dict, start: str) -> list:
    return [c for c in launch["commands"] if c.startswith(start)]


def gif_loop_ms(src: str) -> int:
    """How long one loop of a GIF takes."""
    from PIL import Image, ImageSequence

    with Image.open(io.BytesIO(base64.b64decode(src))) as img:
        return sum(f.info.get("duration", 0) for f in ImageSequence.Iterator(img))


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
        # As ChimeraX is asked to draw: its default blue at two sigma, soft light, small
        # specks removed; 500 pixels square, cropped to the drawing.
        looks = {
            (i["color"], str(i["level"]), i["dust"], i["soft_light"]) for i in stills
        }
        assert looks == {("#6495ed", "{'sd': 2.0}", True, True)}
        assert {
            (*i["pixels"], i["box"][0] < 0.08 < 0.92 < i["box"][2]) for i in stills
        } == {(500, 500, True)}
        # One view for the whole grid: the first volume's, pinned for the others.
        assert [i["view"] for i in stills] == ["orient", "matrix", "matrix"]
        assert all(same_camera(i["camera"], stills[0]["camera"]) for i in stills)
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
        assert post(client, EXPLORER, **body) == (400, {"error": error})
        assert stand_ins.chimerax.launches() == []

    def test_a_decode_that_leaves_no_volume_is_an_error_and_leaves_no_folder(
        self, client, stand_ins, monkeypatch: pytest.MonkeyPatch
    ):
        from cryodrgn import analysis
        from cryodrgn.dashboard.tempdirs import session_root

        monkeypatch.setattr(analysis, "gen_volumes", lambda *_a, **_k: None)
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
    "level not a number": (
        {"volume_cache_id": "x", "iso_level": "high"},
        "iso_level must be a finite number.",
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
        # Unlike the first images, each volume is now fitted in its frame by itself.
        assert [i["fit"] for i in images] == [0.05] * 4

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
        assert self.again(client, body.pop("volume_cache_id", ""), **body) == (
            400,
            {"error": error},
        )
        assert stand_ins.chimerax.launches() == []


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
    out between joblib's worker processes, one share a GPU: what it sends them has to
    be picklable, and each share has to come back in its place. Two stand-in GPUs
    decode here.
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


@pytest.fixture(scope="module")
def drgnai_run_folder(dashboard_workdir, run, tmp_path_factory) -> str:
    """The fixture run as a ``cryodrgn abinit`` (DRGN-AI) run: a small DRGN-AI decoder
    of random weights in place of its own, and the configuration that marks such a run
    (``data_norm_mean``).
    """
    import torch
    import yaml

    from cryodrgn import models_ai

    weights = f"weights.{DASHBOARD_ANALYZE_EPOCH}.pkl"
    root = tmp_path_factory.mktemp("drgnai run")
    folder = linked_run(
        dashboard_workdir, str(root / "out"), without=(weights, "config.yaml")
    )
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
    torch.manual_seed(0)
    decoder = models_ai.HyperVolume(**params)
    checkpoint = {
        "hypervolume_params": params,
        "hypervolume_state_dict": decoder.state_dict(),
        "output_mask_radius": 8,
    }
    torch.save(checkpoint, os.path.join(folder, weights))
    with open(os.path.join(dashboard_workdir, "config.yaml")) as fh:
        configs = yaml.safe_load(fh)
    configs.update(data_norm_mean=0.0, data_norm_std=2.0)
    with open(os.path.join(folder, "config.yaml"), "w") as fh:
        yaml.safe_dump(configs, fh)

    return folder


class TestADrgnaiRunOnTwoGpus:
    """The dashboard decodes a ``cryodrgn abinit`` (DRGN-AI) run with its own code, not
    with ``eval_vol``: here ``stand_in_gpu`` only says how many GPUs there are, and the
    decode runs for real, on the CPU. On two GPUs the path is shared out between
    joblib's worker processes, and its volumes are those decoded on one GPU, each in
    its place.
    """

    def test_a_path_decoded_on_two_gpus_is_the_path_decoded_on_one(
        self, drgnai_run_folder, monkeypatch: pytest.MonkeyPatch
    ):
        import torch

        folder = drgnai_run_folder
        # No GPU here, nor in joblib's worker processes, which are started anew.
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
        monkeypatch.setenv("CUDA_VISIBLE_DEVICES", "")
        decoded = {}
        _stop_joblib_workers()
        try:
            for gpus in (1, 2):
                with stand_in_gpu(folder, gpus=gpus):
                    with create_app(workdir=folder).test_client() as flask_client:
                        reply = ask(flask_client, TRAJECTORY, **GENERATE)
                kept = particle_explorer._mrc_cache.entries[reply["volume_cache_id"]]
                volumes = [parse_mrc(path)[0] for path in kept["vol_files"]]
                decoded[gpus] = np.stack([np.asarray(v) for v in volumes])
        finally:
            _stop_joblib_workers()

        np.testing.assert_allclose(decoded[2], decoded[1], rtol=1e-5, atol=1e-6)
        # No two points share a volume, so one in another's place would show.
        apart = [np.abs(a - b).max() for a, b in combinations(decoded[1], 2)]
        assert min(apart) > 1e-4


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
    "level not a number": (
        {"ids": ["kmeans:0"], "iso_level": [1]},
        "iso_level must be a finite number.",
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

    def test_each_volume_is_drawn_from_its_own_file_fitted_from_one_direction(
        self, client, stand_ins, catalog
    ):
        ids = ["kmeans:0", "kmeans:3", "pc1:0", "pc2:9"]
        reply = ask(client, CATALOG, ids=ids)
        images = images_of(reply)
        assert shown(images) == [catalog[i] for i in ids] and reply["ids"] == ids
        assert [i["fit"] for i in images] == [0.05] * 4
        assert same_direction(images, np.eye(3))
        assert len({tuple(position(i).round(2)) for i in images}) == 4
        assert same_camera(camera_of(reply["view_matrix"]), images[0]["camera"])
        assert (
            reply["iso_range"]["min"] < reply["iso_level"] < reply["iso_range"]["max"]
        )
        # The run's folder has a space in its name.
        starts = stand_ins.chimerax.launches()
        assert [c["commands"][0][:6] for c in starts] == ["open '"] * 4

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
        # Turns start from the standard view: they are not added to a pinned camera.
        turns = [{"axis": "z", "degrees": 90}, {"axis": "x", "degrees": 0}]
        reply = ask(client, CATALOG, ids=ids, view_matrix=matrix, view_turns=turns)
        assert same_direction(images_of(reply), after_turns(("z", 90)))
        assert reply["view_turns"] == [{"axis": "z", "degrees": 90.0}]

    @refusals(CATALOG_REFUSALS)
    def test_a_request_the_page_cannot_make_is_refused(
        self, client, stand_ins, body, error
    ):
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
        """Maps of different sizes: each is zoomed to fit (``view #1 pad``, before the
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
            fit_then_save = commands_of(start, "view #1 pad") + commands_of(
                start, "save "
            )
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
            pytest.param(
                "znorm",
                marks=pytest.mark.xfail(
                    strict=True,
                    reason="Volume landscape page, continuous colour: the plot colours "
                    "the sketch points over their own range (no cmin/cmax in the "
                    "scatter), the volumes and their badges over the range of all "
                    "particles. The point of the volume with the largest value is "
                    "yellow, its volume green.",
                ),
            ),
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

    def test_a_view_matrix_from_the_page_is_used_as_it_is(self, client):
        matrix = "camera 0,0,1,5, 0,1,0,6, -1,0,0,7"
        side = direction({"camera": camera_of(matrix)})
        cycle = self.animate(
            client, mode="cycle", view_matrix=matrix, view_rotations={"x": 40}
        )
        frames = frames_of(cycle["items"][0])
        assert {f["view"] for f in frames} == {"matrix"} and same_direction(
            frames, side
        )
        assert cycle["view_matrix"] == "camera 0,0,1,5,0,1,0,6,-1,0,0,7"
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
        body = {"vol_indices": SKETCH_VOLUMES, **body}
        assert post(client, ANIMATIONS, **body) == (400, {"error": error})
        assert stand_ins.chimerax.launches() == []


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
        # Worker processes started from now on are told through the environment.
        told = os.environ[chimerax_animation._OFFSCREEN_UNAVAILABLE_ENV]
        assert told == machine.chimerax.path
        # Another ChimeraX is tried with --offscreen again.
        machine.env.setenv("CHIMERAX_PATH", machine.other.path)
        ask(machine.client, CATALOG, ids=["kmeans:0"])
        assert self.starts(machine.other) == [("--offscreen", 70), (":91", 0)]
        assert self.starts(machine.chimerax) == []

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
        machine.env.undo()
        machine.env.delenv("CRYODRGN_CHIMERAX_XVFB")
        machine.env.setenv("DISPLAY", "")
        machine.env.setattr(chimerax_animation.shutil, "which", lambda _name: None)
        status, reply = post(machine.client, CATALOG, ids=["kmeans:0"])
        assert (status, reply["need_chimerax"]) == (503, True)
        assert "Xvfb was not found on PATH" in reply["error"]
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
            pytest.param(
                2,
                (EXPLORER, GRID),
                3,
                id="two GPUs",
                marks=pytest.mark.xfail(
                    strict=True,
                    raises=AssertionError,
                    reason="ChimeraX named in the header after a decode shared out "
                    "between GPUs: the next render the server runs in the joblib "
                    "worker processes that decoded is refused again for want of "
                    "ChimeraX (503), as they keep the environment they started with. "
                    "The render after it works.",
                ),
            ),
        ],
    )
    def test_the_executable_named_in_the_header_is_the_one_started(
        self, run_folder, tmp_path, gpus, asked, drawn
    ):
        """A dashboard started without ``CHIMERAX_PATH`` takes the path from the user.
        On two GPUs the explorer's grid is decoded in joblib's worker processes before
        it is refused; once the path is named, two of its three images are drawn there.
        """
        url, body = asked
        with stand_in_gpu(run_folder, gpus=gpus) as gpu, fake_chimerax(
            gpu.zdim
        ), pytest.MonkeyPatch.context() as env:
            env.delenv("CHIMERAX_PATH")
            named = FakeChimeraX(write_fake_chimerax(str(tmp_path), gpu.zdim))
            with create_app(workdir=run_folder).test_client() as flask_client:
                refused = post(flask_client, url, **body)[0]
                chosen = post(flask_client, "/api/set_chimerax_path", path=named.path)
                # Not an AssertionError, which the two-GPU case takes for its defect.
                if (refused, chosen[0]) != (503, 200):
                    pytest.fail(f"Not refused (503) and named: {refused}, {chosen}")

                ask(flask_client, url, **body)
                assert chosen[1] == {"ok": True, "path": os.path.realpath(named.path)}
                assert len(named.launches()) == drawn
                cleared = ask(flask_client, "/api/set_chimerax_path", path="")
                assert cleared == {"ok": True, "cleared": True}
                assert post(flask_client, url, **body)[0] == 503

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="Another ChimeraX named in the header: the joblib worker processes that "
        "drew with the first one keep the environment they started with, so the "
        "renders the server runs there still start the first ChimeraX. Only the image "
        "drawn in the server's own process comes from the one named last.",
    )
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
                    replies = [
                        post(flask_client, "/api/set_chimerax_path", path=fake.path),
                        post(flask_client, EXPLORER, **GRID),
                    ]

                    if [status for status, _ in replies] != [200, 200]:
                        pytest.fail(f"Not named, or the grid not drawn: {replies}")

        assert [len(fake.launches()) for fake in named] == [3, 3]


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
# failure on the second of three volumes must not start a third. The catalog volumes and
# the decoded files are drawn with no level: a first file that cannot be read is left to
# ChimeraX, whose words are clearer than those of the server's own reader.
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
    "decoded path": (path_with_a_bad_colour, "Invalid color name or specifier", 4),
    "decoded file gone": (redraw_after_a_decoded_file_went(1), "No such file/path", 6),
    "first decoded file gone": (
        redraw_after_a_decoded_file_went(0),
        "No such file/path",
        5,
    ),
}


class TestWhenChimeraxFails:
    """ChimeraX refuses a command (a volume file it cannot read, a colour that is none):
    the request is answered with ChimeraX's own words, as soon as ChimeraX has ended.

    The stand-in ends as ChimeraX 1.9 ends with ``--offscreen``: exit status 70 and no
    image. In a window (under Xvfb) the real program stays open instead and the request
    never returns; no test can wait for that.
    """

    @pytest.mark.parametrize("what", FAILURES)
    def test_the_request_is_answered_with_what_chimerax_said(
        self, client, stand_ins, run_folder, what
    ):
        request, said, starts = FAILURES[what]
        status, reply = request(client, run_folder)
        launches = stand_ins.chimerax.launches()
        failed = [c for c in launches if c["status"]]
        assert status == 500 and set(reply) == {"error"}, reply
        assert reply["error"].startswith("ChimeraX exited with 70.")
        assert said in reply["error"] and said in failed[0]["error"]
        assert (len(failed), len(launches)) == (1, starts)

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
