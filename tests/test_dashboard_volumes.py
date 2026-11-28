"""Decoding volumes and drawing them with ChimeraX, from the request to the image shown.

A user asks for volumes in three places: the particle explorer's volume panel (decode the
particles of the image grid, then rotate them), the trajectory creator (the catalog volumes
of ``cryodrgn analyze``, and volumes decoded along a path) and the volume landscape page
(animations of the sketch volumes). Each time the dashboard decodes on a GPU or takes
volume files, writes a ChimeraX command script, starts ChimeraX, and crops, pads and
assembles what ChimeraX saved.

Neither a GPU nor ChimeraX is needed here, and no more than those two is replaced
(``tests/dashboard_stand_ins.py``): ``cryodrgn eval_vol`` by a stand-in that writes each
volume with the latent vector it was asked for, and the ChimeraX program by an executable
that runs the dashboard's command scripts and saves real images spelling out what it was
asked to draw. The tests read those images where the user sees them, and compare the
volume, the colour and the view with what was asked for.
"""

import base64
import io
import os
import re
import shutil
import threading
import time
from contextlib import contextmanager, nullcontext
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from cryodrgn import utils
from cryodrgn.dashboard import chimerax_animation, particle_explorer, routes_analysis
from cryodrgn.dashboard.app import create_app
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_catalog
from tests.conftest import (
    DASHBOARD_ANALYZE_EPOCH,
    _dashboard_write_minimal_landscape_full,
    _dashboard_write_minimal_landscape_volpca,
)
from tests.dashboard_browser_support import RequestActivity
from tests.dashboard_stand_ins import (
    FakeChimeraX,
    catalog_identity,
    chimerax_stand_in_dashboard,
    fake_chimerax,
    read_render,
    read_render_frames,
    stand_in_gpu,
    write_fake_chimerax,
)

ANALYZE = f"analyze.{DASHBOARD_ANALYZE_EPOCH}"
LANDSCAPE = f"landscape.{DASHBOARD_ANALYZE_EPOCH}"
SKETCH_VOLUMES = [1, 2, 3]
SKETCH_STATES = [0, 1, 1]

# A path through four particles, as the trajectory creator's direct tab asks for it.
PATH = {"x": "PC1", "y": "PC2", "mode": "direct", "n_points": 0}
PATH_ROWS = [5, 9, 20, 31]

EXPLORER = "/api/explorer_volume_media"
CATALOG = "/api/volume_viewer/analyze_volumes_chimerax_batch"
TRAJECTORY = "/api/trajectory_volumes"
ANIMATIONS = "/api/landscape_volpca/generate_animations"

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


def linked_run(src: str, dst: str, *, own=(), without=()) -> str:
    """``src`` as a folder of links: quick to make. ``own`` entries are copied, to be
    changed by a test; ``without`` are left out."""
    os.makedirs(dst)
    for name in os.listdir(src):
        if name.startswith("landscape.") or name in without:
            continue
        there, here = os.path.join(src, name), os.path.join(dst, name)
        if name not in own:
            os.symlink(there, here)
        elif os.path.isdir(there):
            shutil.copytree(there, here)
        else:
            shutil.copy2(there, here)
    return dst


def run_with_landscape(src: str, dst: str, *, full: bool = False) -> str:
    """A linked copy of the run with a volume landscape of three real maps in two
    states (and, with ``full``, the per-particle outputs of ``analyze_landscape_full``)."""
    run = linked_run(src, dst, own=(ANALYZE,))
    sketch = os.path.join(_dashboard_write_minimal_landscape_volpca(run), "kmeans3")
    for vol in SKETCH_VOLUMES:
        shutil.copy2(
            os.path.join(run, ANALYZE, "kmeans5", f"vol_{vol:03d}.mrc"),
            os.path.join(sketch, f"vol_{vol:03d}.mrc"),
        )
    states = os.path.join(run, LANDSCAPE, "sketch_clustering_0.5")
    os.makedirs(states)
    utils.save_pkl(np.array(SKETCH_STATES), os.path.join(states, "state_labels.pkl"))
    if full:
        _dashboard_write_minimal_landscape_full(run)
    return run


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


def sketch_volume(run_folder: str, vol: int) -> str:
    return os.path.join(run_folder, LANDSCAPE, "kmeans3", f"vol_{vol:03d}.mrc")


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


AXES = {"x": (1.0, 0.0, 0.0), "y": (0.0, 1.0, 0.0), "z": (0.0, 0.0, 1.0)}


def after_turns(*turns) -> np.ndarray:
    """The rotation of ChimeraX's camera after ``turn <axis> <degrees>`` commands from
    its standard view: ChimeraX turns the scene by moving the camera the other way."""
    out = np.eye(3)
    for axis, degrees in turns:
        vec = np.asarray(AXES.get(axis, axis), dtype=float)
        step = Rotation.from_rotvec(-np.radians(degrees) * vec / np.linalg.norm(vec))
        out = out @ step.as_matrix()
    return out


def direction(render: dict) -> np.ndarray:
    """The rotation part of the camera an image was drawn from."""
    return np.asarray(render["camera"]).reshape(3, 4)[:, :3]


def position(render: dict) -> np.ndarray:
    return np.asarray(render["camera"]).reshape(3, 4)[:, 3]


def camera_of(view_matrix: str) -> np.ndarray:
    """The twelve numbers of a ``view_matrix`` reply ("camera 1,0,0,...")."""
    return np.asarray([float(v) for v in view_matrix.replace("camera", "").split(",")])


def same_camera(a, b) -> bool:
    """Equal to the five digits ChimeraX prints a camera with."""
    return np.allclose(np.asarray(a), np.asarray(b), rtol=1e-4, atol=1e-4)


def same_direction(renders, expected=None) -> bool:
    first = direction(renders[0]) if expected is None else expected
    return all(np.allclose(direction(r), first, atol=1e-4) for r in renders)


def shown(renders) -> list:
    """Which volume each image shows: a particle row, or a catalog identity."""
    return [r["volume"].get("row", r["volume"].get("catalog")) for r in renders]


def latents(renders) -> np.ndarray:
    """The latent vector each image's volume was decoded at, one row per image."""
    return np.array([r["volume"]["z"] for r in renders])


def turns_once_round(frames) -> bool:
    """Do the frames of a rotating GIF turn about y in equal steps, a full turn in all?"""
    steps = [direction(a).T @ direction(b) for a, b in zip(frames, frames[1:])]
    return np.allclose(steps, after_turns(("y", 360 / len(frames))), atol=1e-5)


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


@contextmanager
def unreadable(path: str):
    """The volume file at ``path`` is empty for a while, as after a failed copy."""
    kept = path + ".kept"
    os.replace(path, kept)
    try:
        with open(path, "wb"):
            pass
        yield
    finally:
        os.replace(kept, path)


class Brake:
    """Holds the stand-in decode until the test lets volumes through (never for ever)."""

    def __init__(self) -> None:
        self._free = threading.Semaphore(0)

    def __call__(self, _position: int) -> None:
        if not self._free.acquire(timeout=30):
            raise RuntimeError("the test did not let the decode go on")

    def let_through(self, count: int) -> None:
        for _ in range(count):
            self._free.release()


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
# Journeys: the pages a user asks for volumes on
# ---------------------------------------------------------------------------

BROWSER_TIMEOUT_MS = 30_000

_PLOT_DRAWN_JS = """(id) => {
  var gd = document.getElementById(id), P = window.CryoPlotlyArrays;
  return !!(gd && P && gd.data && gd.data[0] && P.length(gd.data[0].x) > 0);
}"""


@pytest.fixture(scope="class")
def dashboard(run_folder):
    """A live dashboard on the run, with the stand-in GPU and the fake ChimeraX."""
    with chimerax_stand_in_dashboard(run_folder) as server:
        yield server


def open_page(page, dashboard: dict, path: str, plot: str) -> None:
    """Go to a page and wait until its plot is drawn and its requests are at rest."""
    page.set_default_timeout(BROWSER_TIMEOUT_MS)
    page.requests = RequestActivity(page)
    page.goto(dashboard["url"] + path, wait_until="domcontentloaded")
    page.wait_for_function(_PLOT_DRAWN_JS, arg=plot)
    page.requests.wait_until_quiet()
    dashboard["chimerax"].forget()


def answered(page, url: str, action):
    """Do ``action`` and return the body and the reply of the request it makes."""
    with page.expect_response(lambda r: r.url.endswith(url)) as waiting:
        action()
    return waiting.value.request.post_data_json, waiting.value.json()


def open_panel(page, toggle: str) -> None:
    """Unfold one of the explorer's panels, unless it is open already."""
    if page.get_attribute(f"#{toggle}", "aria-expanded") != "true":
        page.click(f"#{toggle}")


def rgb_hex(css: str) -> str:
    """``rgb(0, 37, 255)`` or ``rgba(...)`` as ``#0025ff``."""
    return "#%02x%02x%02x" % tuple(int(v) for v in re.findall(r"\d+", css)[:3])


_LANDSCAPE_JS = """() => {
  var $ = function (id) { return document.getElementById(id); };
  var gd = $('volsketch');
  var mode = document.querySelector('input[name="volsketch-gif-mode"]:checked');
  var colour = gd.data[0].marker.color;
  return {
    selection: $('volsketch-sel-summary').textContent.trim(),
    mode: mode.value,
    status: $('volsketch-animate-status').textContent.trim(),
    rendering: !$('volsketch-animate-progress').hidden,
    previews: Array.from(document.querySelectorAll('#volsketch-preview-grid img'))
      .map(function (img) { return img.src; }),
    view_matrix: $('volsketch-view-matrix-input').value,
    can_save: !$('volsketch-save-gif').disabled,
    plot_colours: typeof colour === 'string' ? [colour] : Array.from(colour)
  };
}"""


class TestVolumeLandscapeAnimations:
    """On the volume landscape page a user picks sketch volumes and watches them: one
    GIF that cycles through them, or a grid of GIFs that each turn one volume."""

    @staticmethod
    def animations(page, action):
        """Do ``action``; the request it makes, its reply, and the page showing them."""
        body, reply = answered(page, ANIMATIONS, action)
        if "items" in reply:
            page.wait_for_function(
                """([n, tail]) => {
                  var imgs = document.querySelectorAll('#volsketch-preview-grid img');
                  var status = document.getElementById('volsketch-animate-status');
                  return imgs.length === n && imgs[0].src.endsWith(tail)
                    && /^Finished animating/.test(status.textContent.trim());
                }""",
                arg=[len(reply["items"]), reply["items"][0]["gif_b64"][-80:]],
            )
        return body, reply, page.evaluate(_LANDSCAPE_JS)

    def test_a_cycle_a_rotating_grid_another_view_and_colour_and_saving(
        self, browser_page, dashboard, run_folder, browser_problems
    ):
        page, chimerax = browser_page, dashboard["chimerax"]
        sketch = [
            catalog_identity(sketch_volume(run_folder, v)) for v in SKETCH_VOLUMES
        ]
        open_page(page, dashboard, "/landscape-volpca", "volsketch")
        page.click("#volsketch-random-sel")
        page.wait_for_function(
            "() => /^3\\/3 /.test("
            "document.getElementById('volsketch-sel-summary').textContent.trim())"
        )

        # A cycle: each volume in turn, fitted in the frame, all from one direction.
        body, reply, state = self.animations(
            page, lambda: page.click('label[for="volsketch-mode-cycle"]')
        )
        (preview,) = state["previews"]
        frames = read_render_frames(preview)
        assert (body["vol_indices"], body["mode"]) == (SKETCH_VOLUMES, "cycle")
        assert shown(frames) == sketch
        assert [f["fit"] for f in frames] == [0.05] * 3 and same_direction(frames)
        assert same_camera(camera_of(state["view_matrix"]), frames[0]["camera"])
        assert state["can_save"] and not state["rendering"]

        # A rotating grid: twenty frames a volume unless the user asks for fewer; with
        # several CPUs, each volume has a ChimeraX session of its own.
        chimerax.forget()
        _, _, state = self.animations(
            page, lambda: page.click('label[for="volsketch-mode-rotate"]')
        )
        grids = [read_render_frames(src) for src in state["previews"]]
        assert [shown(g) for g in grids] == [[v] * 20 for v in sketch]
        assert sorted(len(c["saved"]) for c in chimerax.launches()) == [20] * 3
        page.fill("#volsketch-gif-frames", "4")
        _, _, state = self.animations(
            page, lambda: page.press("#volsketch-gif-frames", "Tab")
        )
        assert [len(read_render_frames(src)) for src in state["previews"]] == [4] * 3

        # "Rotate X" by the 15 degrees of the field beside it.
        body, grid, state = self.animations(
            page, lambda: page.click('[data-volsketch-view-axis="x"]')
        )
        grids = [read_render_frames(src) for src in state["previews"]]
        assert body["view_rotations"] == {"x": 15, "y": 0, "z": 0}
        assert [shown(g) for g in grids] == [[v] * 4 for v in sketch]
        assert same_direction([g[0] for g in grids], after_turns(("x", 15)))
        assert all(turns_once_round(g) for g in grids)
        assert same_camera(camera_of(state["view_matrix"]), grids[0][0]["camera"])

        # Back to the cycle: it keeps the view of the grid it follows.
        body, _, state = self.animations(
            page, lambda: page.click('label[for="volsketch-mode-cycle"]')
        )
        frames = read_render_frames(state["previews"][0])
        assert body["reuse_rotate_keyframes_token"] == grid["token"]
        assert shown(frames) == sketch and {f["view"] for f in frames} == {"matrix"}
        assert same_direction(frames, after_turns(("x", 15)))
        assert state["view_matrix"] == grid["view_matrix"]

        # Coloured by state: each volume in the colour of its point on the plot.
        _, _, state = self.animations(
            page, lambda: page.select_option("#volsketch-color", "state")
        )
        frames = read_render_frames(state["previews"][0])
        assert [f["color"] for f in frames] == state["plot_colours"]
        assert len(set(state["plot_colours"])) == len(set(SKETCH_STATES))

        # Saved to the landscape's k-means folder: the GIF that is shown.
        saved = os.path.join(os.path.dirname(sketch_volume(run_folder, 1)), "cycle.gif")
        page.once("dialog", lambda dialog: dialog.accept(""))
        try:
            answered(
                page,
                "/api/landscape_volpca/save_animations",
                lambda: page.click("#volsketch-save-gif"),
            )
            page.wait_for_function(
                "() => /^Saved: /.test(document.getElementById("
                "'volsketch-animate-status').textContent)"
            )
            assert page.evaluate(_LANDSCAPE_JS)["status"] == f"Saved: {saved}"
            with open(saved, "rb") as fh:
                assert fh.read() == base64.b64decode(state["previews"][0].split(",")[1])
        finally:
            if os.path.exists(saved):
                os.remove(saved)

        # A volume file that ChimeraX cannot read: its words, where the status was.
        browser_problems.allow(
            r"HTTP 500 POST /api/landscape_volpca/generate_animations"
        )
        with unreadable(sketch_volume(run_folder, 2)):
            _, reply, state = self.animations(
                page, lambda: page.click('[data-volsketch-view-axis="y"]')
            )
            page.wait_for_function(
                "() => /ChimeraX exited/.test(document.getElementById("
                "'volsketch-animate-status').textContent)"
            )
            state = page.evaluate(_LANDSCAPE_JS)
        assert "MRC file is truncated." in reply["error"]
        assert state["status"].startswith("Error: ChimeraX exited with 70.")
        assert "MRC file is truncated." in state["status"] and not state["rendering"]


_EXPLORER_JS = """() => {
  var $ = function (id) { return document.getElementById(id); };
  var cells = Array.from(document.querySelectorAll('#montage-grid .cryo-montage-cell'));
  return {
    cells: cells.map(function (cell) {
      var index = /idx\\s*(\\d+)/.exec(cell.textContent);
      return { particle: index ? Number(index[1]) : null,
               image: cell.querySelector('img').src };
    }),
    status: $('volume-status').textContent.trim(),
    working: !$('volume-status-progress').hidden,
    can_generate: !$('btn-volume-generate').disabled,
    can_animate: !$('btn-volume-animate').disabled,
    animate_hint: $('btn-volume-animate').title
  };
}"""

_CELLS_SHOW_JS = """([kind, n]) => {
  var imgs = Array.from(document.querySelectorAll('#montage-grid img'));
  var of_kind = imgs.filter(function (i) { return i.src.indexOf('data:image/' + kind) === 0; });
  return imgs.length === n && of_kind.length === n
    && !document.getElementById('btn-volume-generate').disabled
    && document.getElementById('volume-status').textContent.trim() === '';
}"""


class TestExplorerVolumePanel:
    """In the particle explorer a user looks at the volumes behind the particles of the
    image grid: "Generate volumes", then "Animate volumes"."""

    def test_the_grids_particles_are_decoded_drawn_and_set_turning(
        self, browser_page, dashboard, run
    ):
        page = browser_page
        open_page(page, dashboard, "/explorer", "scatter")
        open_panel(page, "cache-panel-toggle")
        page.fill("#montage-cache-size-input", "25")
        page.click("#btn-expand-cache")
        page.wait_for_function(
            "() => /cached/i.test(document.getElementById('preload-status').textContent)"
        )
        open_panel(page, "image-grid-menu-toggle")
        page.click("#btn-view-images")
        page.wait_for_selector("#montage-grid img[src^='data:image/jpeg']")
        page.select_option("#grid-size", "2")
        page.wait_for_function(_CELLS_SHOW_JS, arg=["jpeg", 4])
        page.requests.wait_until_quiet()
        open_panel(page, "volumes-panel-toggle")
        before = page.evaluate(_EXPLORER_JS)
        locked = "Generate volumes for the current image grid before animating."
        assert (before["can_animate"], before["animate_hint"]) == (False, locked)

        # Generate volumes: each cell shows its own particle's volume, all from one view.
        body, reply = answered(
            page, EXPLORER, lambda: page.click("#btn-volume-generate")
        )
        page.wait_for_function(_CELLS_SHOW_JS, arg=["png", 4])
        state = page.evaluate(_EXPLORER_JS)
        stills = [read_render(cell["image"]) for cell in state["cells"]]
        particles = [cell["particle"] for cell in state["cells"]]
        assert particles == [int(run.all_indices[row]) for row in body["rows"]]
        assert shown(stills) == body["rows"]
        assert latents(stills) == pytest.approx(
            np.asarray(run.z)[body["rows"]], abs=1e-5
        )
        assert all(same_camera(s["camera"], stills[0]["camera"]) for s in stills)
        assert (state["can_animate"], state["animate_hint"]) == (True, "")

        # Animate volumes: one request a cell, in turn; each cell's volume turns once
        # round in thirty-two frames (two per ChimeraX CPU).
        asked = []
        page.on(
            "request",
            lambda r: asked.append(r.post_data_json)
            if r.url.endswith(EXPLORER)
            else None,
        )
        page.click("#btn-volume-animate")
        page.wait_for_function(_CELLS_SHOW_JS, arg=["gif", 4], timeout=90_000)
        page.requests.wait_until_quiet()
        state = page.evaluate(_EXPLORER_JS)
        assert [(a["mode"], a["cell_index"], a["volume_cache_id"]) for a in asked] == [
            ("animate", cell, reply["volume_cache_id"]) for cell in range(4)
        ]
        for cell, row in zip(state["cells"], body["rows"]):
            frames = read_render_frames(cell["image"])
            assert shown(frames) == [row] * 32 and turns_once_round(frames)
        assert (state["can_animate"], state["working"]) == (True, False)

        # Another grid: the particle images are back, and its volumes are yet to make.
        page.select_option("#grid-size", "1")
        page.wait_for_function(_CELLS_SHOW_JS, arg=["jpeg", 1])
        after = page.evaluate(_EXPLORER_JS)
        assert (after["can_animate"], after["animate_hint"]) == (False, locked)


_TRAJECTORY_JS = """() => {
  var $ = function (id) { return document.getElementById(id); };
  var decode = $('btn-generate-volumes');
  var overlay = $('vslice-rendering-overlay');
  var error = $('traj-error-status');
  var one_line = function (el) { return el.textContent.replace(/\\s+/g, ' ').trim(); };
  return {
    slots: document.querySelectorAll('.cryo-vslice-volume-slider-tick').length,
    decode_button: one_line(decode),
    can_decode: !decode.disabled,
    progress: overlay && !overlay.hidden ? one_line(overlay) : '',
    view_matrix: $('traj-chimerax-view-matrix-input').value,
    status: $('traj-status') ? one_line($('traj-status')) : '',
    error: error.hidden ? '' : one_line(error),
    markers: Array.from(document.querySelectorAll(
      '#traj-glyph-overlay .cryo-traj-glyph-marker'))
      .map(function (marker) { return marker.style.backgroundColor; }),
    level_slider: Number($('vslice-iso-level').value)
  };
}"""

# No slot is waiting for its image.
_TRAJECTORY_AT_REST_JS = (
    "() => !document.querySelector('.cryo-vslice-volume-slider-tick--pending')"
)

# The image of slider position ``at``, once it has been the same for two frames.
_SLOT_IMAGE_JS = """(at) => {
  var tick = document.querySelectorAll('.cryo-vslice-volume-slider-tick')[at];
  var img = document.getElementById('vslice-chimerax-preview');
  var there = tick && tick.classList.contains('cryo-vslice-volume-slider-tick--active')
    && img && !img.hidden && img.src.indexOf('data:image/png') === 0;
  var seen = there ? at + ':' + img.src.length + ':' + img.src.slice(-48) : null;
  var steady = there && window.__volumesSlotSeen === seen;
  window.__volumesSlotSeen = seen;
  return steady ? img.src : false;
}"""


def at_rest(page) -> dict:
    """The trajectory creator once its requests are answered and nothing is pending."""
    page.requests.wait_until_quiet()
    page.wait_for_function(_TRAJECTORY_AT_REST_JS)
    page.requests.wait_until_quiet(300)
    return page.evaluate(_TRAJECTORY_JS)


def slot_images(page) -> list:
    """Step through the volume slider with the arrow keys: what ChimeraX drew for each
    position, as the user sees it there."""
    slots = page.evaluate(_TRAJECTORY_JS)["slots"]
    page.focus("#traj-vol-volume-slider")
    page.keyboard.press("Home")
    renders = []
    for at in range(slots):
        if at:
            page.keyboard.press("ArrowRight")
        renders.append(
            read_render(page.wait_for_function(_SLOT_IMAGE_JS, arg=at).json_value())
        )
    return renders


def marker_colours_on_the_plot(page) -> list:
    """The colour of each path marker. The marker of the slot shown is highlighted in
    another colour, so look with the first slot shown and with the last."""
    page.focus("#traj-vol-volume-slider")
    seen = []
    for key, at in (("End", -1), ("Home", 0)):
        page.keyboard.press(key)
        slots = page.evaluate(_TRAJECTORY_JS)["slots"]
        page.wait_for_function(_SLOT_IMAGE_JS, arg=at % slots)
        seen.append([rgb_hex(c) for c in page.evaluate(_TRAJECTORY_JS)["markers"]])
    return seen[0][:1] + seen[1][1:]


@pytest.fixture
def trajectory_page(playwright_browser, dashboard):
    """The trajectory creator as it opens, on a page of the test's own."""
    context = playwright_browser.new_context(viewport={"width": 1400, "height": 900})
    try:
        page = context.new_page()
        open_page(page, dashboard, "/trajectory", "scatter")
        yield page
    finally:
        context.close()


def rendered(page) -> dict:
    """ "Render 10 volumes": ChimeraX draws the catalog volumes the page opens on."""
    page.click("#btn-generate-volumes")
    return at_rest(page)


def typed_path(page, rows) -> dict:
    """The direct tab, with the particles of a path typed in."""
    page.click('label[for="traj-mode-direct"]')
    at_rest(page)
    page.click("#btn-anchor-manual-open")
    page.fill("#anchor-indices-manual", ", ".join(str(row) for row in rows))
    page.click("#btn-anchor-manual-load")
    return at_rest(page)


def rendered_then_reversed(page, points_between: int) -> None:
    """The waypoint tab's ten PC1 volumes, with ``points_between`` points added along
    the line between each two (decoded), rendered and then reversed.
    """
    if points_between:
        page.select_option("#manual-snap-n-points", str(points_between))
        page.click("#btn-traj-manual-volume")
        at_rest(page)

    rendered(page)
    page.click("#btn-reverse-traj")
    at_rest(page)


def is_chimerax_render(request) -> bool:
    """A request that has ChimeraX draw volumes: catalog volumes, or decoded ones again."""
    if CATALOG in request.url:
        return True

    body = request.post_data_json if request.url.endswith(TRAJECTORY) else None

    return bool(body and body.get("chimerax_rerender_only"))


REVERSED_PATHS = pytest.mark.parametrize(
    "points_between", [0, 1], ids=["waypoints", "a point between each two"]
)


def drawing_replies(page) -> list:
    """The replies to the page's requests that have ChimeraX draw volumes, from now on."""
    replies = []
    page.on(
        "response",
        lambda r: replies.append(r) if is_chimerax_render(r.request) else None,
    )

    return replies


def levels_seen(page, state: dict) -> dict:
    """The levels the images of the slider's positions were drawn at, and the position of
    the level slider.
    """
    return {
        "levels drawn": {str(image["level"]) for image in slot_images(page)},
        "level slider": state["level_slider"],
    }


def all_at_the_level_of(reply: dict) -> dict:
    """``levels_seen`` when every image is drawn at the level of a ChimeraX reply: the
    slider then stands for it in the reply's range, rounded as the page rounds it.
    """
    level, scale = reply["iso_level"], reply["iso_range"]
    share = (level - scale["min"]) / (scale["max"] - scale["min"])
    share = min(1.0, max(0.0, share))

    return {
        "levels drawn": {str({"level": float(f"{level:.6g}")})},
        "level slider": int(100 * share + 0.5),
    }


# The presses of drawings that ask the server for the level of the path's first volume
# (their first request carries none): the page's first drawing, and the first after a
# change of the volume at the path's first point.
RENDER, REVERSE = "#btn-generate-volumes", "#btn-reverse-traj"
TURN = 'button[data-traj-chimerax-view-axis="{}"]'
PARTICLE_SET = '#traj-vol-picker-compact-btns [data-vol-group="{}"]'
DRAWINGS_THAT_ASK_FOR_THE_LEVEL = {
    "the first drawing": [RENDER],
    "a turn after a Reverse": [RENDER, REVERSE, TURN.format("x")],
    "a turn after a Reverse back": [
        RENDER,
        REVERSE,
        TURN.format("x"),
        REVERSE,
        TURN.format("y"),
    ],
    "another particle set": [RENDER, PARTICLE_SET.format("pc2"), RENDER],
    "a set chosen again": [
        RENDER,
        PARTICLE_SET.format("pc2"),
        RENDER,
        PARTICLE_SET.format("pc1"),
        TURN.format("y"),
    ],
}


class TestTrajectoryCatalogVolumes:
    """The trajectory creator's waypoint tab opens on the ten PC1 volumes of ``cryodrgn
    analyze``. "Render" has ChimeraX draw them; a turn of the view, another level or
    colour draws them again."""

    def test_the_volumes_are_drawn_coloured_turned_and_levelled(
        self, trajectory_page, catalog
    ):
        page = trajectory_page
        pc1 = [catalog[f"pc1:{k}"] for k in range(10)]
        assert page.evaluate(_TRAJECTORY_JS)["decode_button"] == "Render 10 volumes"

        state = rendered(page)
        images = slot_images(page)
        assert shown(images) == pc1
        assert [i["fit"] for i in images] == [0.05] * 10
        assert same_direction(images, np.eye(3))
        assert {i["color"] for i in images} == {"#6495ed"}
        assert (state["can_decode"], state["error"]) == (False, "")

        # Coloured by k-means cluster: each volume like its marker on the plot.
        page.select_option("#sc", "labels")
        at_rest(page)
        images = slot_images(page)
        assert [i["color"] for i in images] == marker_colours_on_the_plot(page)
        assert shown(images) == pc1 and len({i["color"] for i in images}) > 1

        # "Rotate X" by the 180 degrees of the field beside it.
        body, _ = answered(
            page,
            CATALOG,
            lambda: page.click('button[data-traj-chimerax-view-axis="x"]'),
        )
        at_rest(page)
        images = slot_images(page)
        assert body["view_turns"] == [{"axis": "x", "degrees": 180}]
        assert shown(images) == pc1
        assert same_direction(images, after_turns(("x", 180)))

        # A lower contour level, with the slider.
        page.focus("#vslice-iso-level")
        body, _ = answered(page, CATALOG, lambda: page.keyboard.press("PageDown"))
        at_rest(page)
        images = slot_images(page)
        assert {str(i["level"]) for i in images} == {
            str({"level": float(f"{body['iso_level']:.6g}")})
        }
        assert shown(images) == pc1

    @pytest.mark.parametrize(
        "points_between", [0, 1], ids=["waypoints", "a point between each two"]
    )
    def test_the_view_matrix_field_shows_the_camera_of_the_first_volume(
        self, trajectory_page, points_between
    ):
        """The ten volumes are drawn in several requests, each volume fitted in its
        frame, and each request reports the camera of its own first volume. The field
        used to keep the camera of the last request's first volume, and then that of a
        volume added to the path and drawn alone. A point added along the line between
        each two waypoints is decoded, and drawn from the decode's files after the
        waypoints' requests (and again with the volume added); that reply reports the
        camera of the first decoded point, and the field used to show it.
        """
        page = trajectory_page

        if points_between:
            page.select_option("#manual-snap-n-points", str(points_between))
            page.click("#btn-traj-manual-volume")
            at_rest(page)

        state = rendered(page)
        first = slot_images(page)[0]
        assert same_camera(camera_of(state["view_matrix"]), first["camera"])

        # PC2·1 added at the end of the path: "Render 1 volume" draws it alone (and the
        # decoded points again, from the decode's files); the first volume stays as drawn.
        page.click("#btn-traj-vol-picker-expand")
        page.click('#vslice-volume-picker-rows button:text-is("PC2·1")')
        at_rest(page)
        state = rendered(page)
        first = slot_images(page)[0]
        assert same_camera(camera_of(state["view_matrix"]), first["camera"])

    @REVERSED_PATHS
    def test_after_a_reverse_a_turn_of_the_view_reaches_the_view_matrix_field(
        self, trajectory_page, points_between
    ):
        """After Reverse the path begins with PC1·10. With points between the waypoints,
        a redraw asked for the volumes in the order they were chosen, PC1·1 first: no
        request began with PC1·10, and the field took the turned camera of the first
        decoded point. (Without points between, the selection turns with the path, so
        the requests begin with PC1·10: that case guards the turn of the selection.)
        """
        page = trajectory_page
        rendered_then_reversed(page, points_between)
        page.click('button[data-traj-chimerax-view-axis="x"]')
        state = at_rest(page)
        first = slot_images(page)[0]
        assert same_direction([first], after_turns(("x", 180)))
        assert same_camera(camera_of(state["view_matrix"]), first["camera"])

    @REVERSED_PATHS
    def test_after_a_reverse_an_applied_view_matrix_stays_in_its_field(
        self, trajectory_page, points_between
    ):
        """With points between the waypoints, the field was left empty, and coming back
        from the slice viewer to ChimeraX drew every image again. (As above, the case
        without points between guards the turn of the selection.)
        """
        page = trajectory_page
        rendered_then_reversed(page, points_between)
        matrix = "camera 0,0,1,5,0,1,0,6,-1,0,0,7"
        page.fill("#traj-chimerax-view-matrix-input", matrix)
        page.click("#traj-chimerax-view-matrix-apply")
        state = at_rest(page)
        redrawn = []
        page.on(
            "request",
            lambda r: redrawn.append(r.url) if is_chimerax_render(r) else None,
        )
        page.click('label[for="traj-vol-backend-slice"]')
        at_rest(page)
        page.click('label[for="traj-vol-backend-chimerax"]')
        at_rest(page)
        assert (state["view_matrix"], redrawn) == (matrix, [])

    def test_the_rendering_badge_goes_once_the_images_are_redrawn(
        self, trajectory_page
    ):
        from playwright.sync_api import TimeoutError as StillShown

        page = trajectory_page
        rendered(page)
        page.click('button[data-traj-chimerax-view-axis="z"]')
        at_rest(page)
        badge = "#vslice-rendering-overlay"
        try:
            page.wait_for_selector(badge, state="hidden", timeout=3000)
        except StillShown:
            raise AssertionError('"Rendering…" is still on the viewer') from None

    def test_a_file_chimerax_cannot_read_puts_its_words_in_the_error_line(
        self, trajectory_page, run_folder, browser_problems
    ):
        page = trajectory_page
        rendered(page)
        browser_problems.allow(
            r"HTTP 500 POST /api/volume_viewer/analyze_volumes_chimerax_batch"
        )
        with unreadable(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")):
            page.click('button[data-traj-chimerax-view-axis="y"]')
            state = at_rest(page)
        assert state["error"].startswith("ChimeraX exited with 70.")
        assert "MRC file is truncated." in state["error"]

    @pytest.mark.parametrize(
        "press",
        [
            "turn",
            "reset view",
            "view matrix",
            "turn, then a colour",
            "reset view, then a colour",
            "view matrix, then a colour",
        ],
    )
    def test_a_view_drawn_only_in_part_leaves_the_images_and_their_camera(
        self, trajectory_page, browser_problems, press
    ):
        """Another view draws the ten volumes again in several requests, and the second
        one fails. The images drawn before are shown, and the field keeps their camera:
        it used to take the camera of the first request's reply, a view no image shown
        was drawn from. A colour chosen while the new view is drawn draws them in its
        stead, from that view, and its second request fails (the view's reply, held
        until then, is dropped). The colour knows no view from before: the press keeps
        it with the images it takes off, and the failure gives both back.
        """
        page = trajectory_page
        before = rendered(page)
        turned = np.eye(3)

        if press.startswith("reset view"):
            page.click('button[data-traj-chimerax-view-axis="y"]')
            before, turned = at_rest(page), after_turns(("y", 180))

        browser_problems.allow(r"HTTP 500 POST " + CATALOG)
        asked = []
        failing = 3 if press.endswith("then a colour") else 2

        def second_fails(route):
            asked.append(route)

            if len(asked) == 1 and failing == 3:
                return

            if len(asked) == failing:
                route.fulfill(
                    status=500,
                    content_type="application/json",
                    body='{"ok": false, "error": "ChimeraX crashed."}',
                )
                if failing == 3:
                    asked[0].continue_()
            else:
                route.continue_()

        page.route("**" + CATALOG, second_fails)

        if press.startswith("turn"):
            page.click('button[data-traj-chimerax-view-axis="x"]')
        elif press.startswith("reset view"):
            page.click("#btn-vslice-reset-view")
        else:
            page.fill(
                "#traj-chimerax-view-matrix-input", "camera 0,0,1,5,0,1,0,6,-1,0,0,7"
            )
            page.click("#traj-chimerax-view-matrix-apply")

        if failing == 3:
            page.select_option("#sc", "labels")

        state = at_rest(page)
        assert (state["error"], state["view_matrix"]) == (
            "ChimeraX crashed.",
            before["view_matrix"],
        )
        assert len(asked) >= 2 and same_direction(slot_images(page), turned)

    def test_a_typed_path_can_then_be_decoded(self, trajectory_page):
        page = trajectory_page
        rendered(page)
        state = typed_path(page, [52, 14, 0, 89])
        assert (state["decode_button"], state["can_decode"]) == (
            "Decode and render 4 volumes",
            True,
        )

    @pytest.mark.parametrize(
        "presses",
        DRAWINGS_THAT_ASK_FOR_THE_LEVEL.values(),
        ids=DRAWINGS_THAT_ASK_FOR_THE_LEVEL,
    )
    def test_a_drawing_that_asks_for_the_level_draws_the_volumes_at_it(
        self, trajectory_page, presses
    ):
        """The drawing's first request carries no level: the server draws its volumes at
        the level it suggests for the first of them, which its reply brings and the
        drawing's other requests carry. Every image is drawn at one level, the one the
        slider shows. (On a page's first drawing ChimeraX drew the first request's
        volumes each at a level of its own, its sdLevel 2.)
        """
        page = trajectory_page
        replies = drawing_replies(page)
        for press in presses:
            page.click(press)
            state = at_rest(page)

        assert levels_seen(page, state) == all_at_the_level_of(replies[-1].json())


class TestTrajectoryDecodedPath:
    """The trajectory creator's direct tab: the particles a user types are decoded,
    drawn by ChimeraX, and drawn again from the decoded files."""

    def test_a_typed_path_is_decoded_drawn_redrawn_and_saved(
        self, trajectory_page, dashboard, run, tmp_path
    ):
        page, gpu = trajectory_page, dashboard["gpu"]
        rows = [52, 14, 0, 89]
        typed = typed_path(page, rows)
        assert typed["decode_button"] == "Decode and render 4 volumes"

        # While two of the four volumes are decoded, the page says how far it is.
        brake = gpu.hold = Brake()
        try:
            with page.expect_response(
                lambda r: r.url.endswith(TRAJECTORY)
                and "omit_volume_transfer" in (r.request.post_data or "")
            ) as decoding:
                page.click("#btn-generate-volumes")
                brake.let_through(2)
                page.wait_for_function(
                    "(js) => /50% complete/.test(eval(js)().progress)",
                    arg=_TRAJECTORY_JS,
                )
                held = page.evaluate(_TRAJECTORY_JS)
                brake.let_through(2)
        finally:
            brake.let_through(100)
            gpu.hold = None
        decoded = decoding.value.json()
        assert held["progress"] == "Decoding 4 volumes with 1 GPU, 50% complete"
        assert (held["decode_button"], held["can_decode"]) == (
            "Decoding and rendering…",
            False,
        )
        state = at_rest(page)
        images = slot_images(page)
        assert shown(images) == rows
        assert latents(images) == pytest.approx(np.asarray(run.z)[rows], abs=1e-5)
        assert same_direction(images, np.eye(3))
        assert (state["can_decode"], state["error"]) == (False, "")

        # Coloured by k-means cluster: each volume like its marker on the plot.
        page.select_option("#sc", "labels")
        at_rest(page)
        images = slot_images(page)
        assert [i["color"] for i in images] == marker_colours_on_the_plot(page)
        assert shown(images) == rows and len({i["color"] for i in images}) > 1

        # "Rotate Y": drawn again from the decoded files, nothing is decoded.
        body, _ = answered(
            page,
            TRAJECTORY,
            lambda: page.click('button[data-traj-chimerax-view-axis="y"]'),
        )
        at_rest(page)
        images = slot_images(page)
        assert body["chimerax_rerender_only"] is True
        assert body["volume_cache_id"] == decoded["volume_cache_id"]
        assert shown(images) == rows
        assert same_direction(images, after_turns(("y", 180)))

        # "Save volumes" writes the decoded files where the user says.
        out_dir = str(tmp_path / "kept volumes")
        page.once("dialog", lambda dialog: dialog.accept(out_dir))
        answered(
            page,
            "/api/trajectory_save_volumes",
            lambda: page.click("#btn-save-volumes"),
        )
        page.wait_for_function(
            "(js) => /^Saved 4 volumes to /.test(eval(js)().status)", arg=_TRAJECTORY_JS
        )
        kept = particle_explorer._mrc_cache.entries[decoded["volume_cache_id"]]
        for n, path in enumerate(kept["vol_files"], start=1):
            with open(path, "rb") as a, open(
                os.path.join(out_dir, f"trajectory_volume_{n:03d}.mrc"), "rb"
            ) as b:
                assert a.read() == b.read()

    def test_the_first_drawing_is_at_one_level_the_one_the_slider_shows(
        self, trajectory_page
    ):
        """The page decodes the path into files, then has ChimeraX draw them with no
        level (it has none yet): the server draws them all at the level it suggests for
        the first, which its reply brings. (ChimeraX drew each at a level of its own,
        its sdLevel 2.)
        """
        page = trajectory_page
        replies = drawing_replies(page)
        typed_path(page, [52, 14, 0, 89])
        state = rendered(page)
        assert levels_seen(page, state) == all_at_the_level_of(replies[-1].json())

    def test_an_applied_view_matrix_stays_in_its_field(self, trajectory_page):
        page = trajectory_page
        typed_path(page, [52, 14, 0, 89])
        page.click("#btn-generate-volumes")
        at_rest(page)
        matrix = "camera 0,0,1,5,0,1,0,6,-1,0,0,7"
        page.fill("#traj-chimerax-view-matrix-input", matrix)
        page.click("#traj-chimerax-view-matrix-apply")
        state = at_rest(page)
        assert same_direction(
            slot_images(page), direction({"camera": camera_of(matrix)})
        )
        assert state["view_matrix"] == matrix

    def test_the_view_matrix_field_keeps_the_first_volumes_camera(
        self, trajectory_page, monkeypatch
    ):
        """Each volume is fitted in its frame; a reply reports the camera of the first
        volume it drew. A particle added at the end of a decoded path is decoded and
        drawn alone: the field used to take its camera, while the first volume stayed as
        drawn. (Typed again, the path is a new one and decoded whole: the particle is
        added with "Add 10 random indices", whose server here picks one row, 5.)
        """
        page = trajectory_page
        typed_path(page, [52, 14, 0, 89])
        page.click("#btn-generate-volumes")
        state = at_rest(page)
        first = slot_images(page)[0]
        assert same_camera(camera_of(state["view_matrix"]), first["camera"])

        monkeypatch.setattr(
            routes_analysis, "random_dataset_indices", lambda *_a, **_k: [5]
        )
        page.click("#btn-anchor-random")
        assert at_rest(page)["decode_button"] == "Decode and render 1 volume"
        page.click("#btn-generate-volumes")
        state = at_rest(page)
        images = slot_images(page)
        assert shown(images) == [52, 14, 0, 89, 5]
        assert same_camera(camera_of(state["view_matrix"]), images[0]["camera"])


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
        with gpu, create_app(workdir=folder).test_client() as flask_client:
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

    from tests.conftest import decode_plotly_figure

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

    def test_the_executable_named_in_the_header_is_the_one_started(
        self, run_folder, tmp_path
    ):
        """A dashboard started without ``CHIMERAX_PATH`` takes the path from the user."""
        with stand_in_gpu(run_folder) as gpu, fake_chimerax(
            gpu.zdim
        ), pytest.MonkeyPatch.context() as env:
            env.delenv("CHIMERAX_PATH")
            named = FakeChimeraX(write_fake_chimerax(str(tmp_path), gpu.zdim))
            with create_app(workdir=run_folder).test_client() as flask_client:
                assert post(flask_client, CATALOG, ids=["kmeans:0"])[0] == 503
                chosen = ask(flask_client, "/api/set_chimerax_path", path=named.path)
                ask(flask_client, CATALOG, ids=["kmeans:0"])
                assert chosen == {"ok": True, "path": os.path.realpath(named.path)}
                assert len(named.launches()) == 1
                cleared = ask(flask_client, "/api/set_chimerax_path", path="")
                assert cleared == {"ok": True, "cleared": True}
                assert post(flask_client, CATALOG, ids=["kmeans:0"])[0] == 503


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
