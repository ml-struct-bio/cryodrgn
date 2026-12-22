"""Decoding volumes and drawing them with ChimeraX, from the request to the image shown.

A user asks for volumes in three places: the particle explorer's volume panel (decode the
particles of the image grid, then rotate them), the trajectory creator (the catalog volumes
of ``cryodrgn analyze``, and volumes decoded along a path) and the volume landscape page
(animations of the sketch volumes). Each time the dashboard decodes on a GPU or takes
volume files, writes a ChimeraX command script, starts ChimeraX, and crops, pads and
assembles what ChimeraX saved.

Neither a GPU nor ChimeraX is needed here, and no more than those two is replaced
(``tests/dashboard/stand_ins.py``): ``cryodrgn eval_vol`` by a stand-in that writes each
volume with the latent vector it was asked for, and the ChimeraX program by an executable
that runs the dashboard's command scripts and saves real images spelling out what it was
asked to draw. The tests read those images where the user sees them, and compare the
volume, the colour and the view with what was asked for.

What the pages ask the server for, and what cannot be seen in a page (refusals, who may
decode, how ChimeraX is started and what happens when it fails), is tested in
``test_dashboard_volume_requests.py``.
"""

import base64
import os

import numpy as np
import pytest

from cryodrgn.dashboard import particle_explorer, routes_analysis
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_catalog
from tests.dashboard.browser_support import (
    HeldReplies,
    RequestActivity,
    keep_for_the_report,
)
from tests.dashboard.interface_pages.explorer import ExplorerPage
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import (
    catalog_identity,
    chimerax_stand_in_dashboard,
    read_render,
    read_render_frames,
)
from tests.dashboard.volumes_support import (
    ANALYZE,
    ANIMATIONS,
    Brake,
    CATALOG,
    JobClock,
    SKETCH_STATES,
    SKETCH_VOLUMES,
    TRAJECTORY,
    after_turns,
    camera_of,
    direction,
    latents,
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


# ---------------------------------------------------------------------------
# The run, its catalog, and no ChimeraX but the fake one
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
    """Do ``action`` and return the body and the reply of the request it makes. The
    last of each route are kept for the report, should the test fail on what they drew.
    """
    with page.expect_response(lambda r: r.url.endswith(url)) as waiting:
        action()
    asked, reply = waiting.value.request.post_data_json, waiting.value.json()
    keep_for_the_report(
        f"last-{url.rsplit('/', 1)[-1]}.json", {"asked": asked, "reply": reply}
    )
    return asked, reply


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

    # Never run again when it fails (``Reruns`` in ``tests/dashboard/run_records.py``):
    # what failed it at 4.3.2-b6 is not known. Until it is, a failure of it fails its
    # job, and a second attempt does not pass it.
    @pytest.mark.flaky(reruns=0)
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

        # A volume that shows nothing at its level: its frames are white, and the status
        # names it.
        with nothing_to_show(sketch_volume(run_folder, 2)):
            _, _, state = self.animations(
                page, lambda: page.click('[data-volsketch-view-axis="z"]')
            )
        frames = read_render_frames(state["previews"][0], empty=True)
        assert [f is None for f in frames] == [False, True, False]
        assert state["status"].endswith(
            " s. Volume B shows nothing at this contour level: its frame is white."
        )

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


class TestExplorerVolumePanel:
    """In the particle explorer a user looks at the volumes behind the particles of the
    image grid: "Generate volumes", then "Animate volumes"."""

    def test_the_grids_particles_are_decoded_drawn_and_set_turning(
        self, browser_page, dashboard, run
    ):
        explorer = ExplorerPage(browser_page, dashboard["url"]).open()
        explorer.build_cache(25)
        explorer.set_grid_size(2)
        explorer.open_volumes_panel()
        locked = "Generate volumes for the current image grid before animating."
        before = explorer.state()["volumes"]
        assert (before["animate"]["enabled"], before["animate_hint"]) == (False, locked)

        # Generate volumes: each cell shows its own particle's volume, all from one view.
        generated = explorer.generate_volumes()
        rows = generated["asked"]["rows"]
        cells = explorer.grid_images()
        stills = [read_render(src) for src in cells.values()]
        assert list(cells) == [int(run.all_indices[row]) for row in rows]
        assert shown(stills) == rows
        assert latents(stills) == pytest.approx(np.asarray(run.z)[rows], abs=1e-5)
        assert all(same_camera(s["camera"], stills[0]["camera"]) for s in stills), [
            s["camera"] for s in stills
        ]
        after = explorer.state()["volumes"]
        assert (after["animate"]["enabled"], after["animate_hint"]) == (True, "")

        # Animate volumes: one request a cell, in turn; each cell's volume turns once
        # round in thirty-two frames (two per ChimeraX CPU).
        animated = explorer.animate_volumes(timeout_ms=90_000)
        keep_for_the_report("explorer_volume_media.json", [generated, *animated])
        cache = generated["reply"]["volume_cache_id"]
        assert [
            (
                a["asked"]["mode"],
                a["asked"]["cell_index"],
                a["asked"]["volume_cache_id"],
            )
            for a in animated
        ] == [("animate", cell, cache) for cell in range(4)]
        for src, row in zip(explorer.grid_images().values(), rows):
            frames = read_render_frames(src)
            assert shown(frames) == [row] * 32 and turns_once_round(frames)
        turning = explorer.state()["volumes"]
        assert (turning["animate"]["enabled"], turning["working"]) == (True, False)

        # Another grid: the particle images are back, and its volumes are yet to make.
        explorer.set_grid_size(1)
        explorer.wait_state(
            "s.grid.cells.every(function (c) { return c.kind === 'jpeg'; })"
        )
        again = explorer.state()["volumes"]
        assert (again["animate"]["enabled"], again["animate_hint"]) == (False, locked)

    def test_a_volume_that_shows_nothing_is_named_under_the_grid(
        self, browser_page, dashboard, run
    ):
        """The particle of the grid's second cell decodes to a map of zeros: its still
        and its animation are white, and the line under the grid says so.
        """
        explorer = ExplorerPage(browser_page, dashboard["url"]).open()
        explorer.build_cache(25)
        explorer.set_grid_size(2)
        explorer.open_volumes_panel()
        indices = np.asarray(run.all_indices)
        rows = [int(np.flatnonzero(indices == i)[0]) for i in explorer.grid_images()]
        dashboard["gpu"].empty = {rows[1]}
        try:
            asked = explorer.generate_volumes()["asked"]
            stills = list(explorer.grid_images().values())
            said = explorer.state()["volumes"]["status"]
            animated = explorer.animate_volumes(timeout_ms=90_000)
            gifs = list(explorer.grid_images().values())
            said_after = explorer.state()["volumes"]["status"]
        finally:
            dashboard["gpu"].empty = set()

        white = [False, True, False, False]
        warning = "Volume B shows nothing at this contour level: its frame is white."
        frames = [read_render_frames(src, empty=True) for src in gifs]
        assert [read_render(src, empty=True) is None for src in stills] == white
        # The cells' labels go with the requests: the replies name the cells by them.
        labels = ["A", "B", "C", "D"]
        assert [asked["labels"]] + [a["asked"]["labels"] for a in animated] == [
            labels
        ] * 5
        assert len(animated) == 4
        assert all(src.startswith("data:image/gif") for src in gifs), [
            src[:40] for src in gifs
        ]
        # A GIF keeps one of its frames that are all alike.
        assert [len(f) == 32 for f in frames] == [not w for w in white]
        assert [all(frame is None for frame in f) for f in frames] == white
        assert (said, said_after) == (warning, warning)

    def test_a_reply_for_a_grid_left_says_nothing_under_the_next(
        self, browser_page, dashboard, run
    ):
        """Generate volumes, then another grid before the reply has come: the line
        under the new grid names no volume of the grid left.
        """
        explorer = ExplorerPage(browser_page, dashboard["url"]).open()
        explorer.build_cache(25)
        explorer.set_grid_size(2)
        explorer.open_volumes_panel()
        indices = np.asarray(run.all_indices)
        rows = [int(np.flatnonzero(indices == i)[0]) for i in explorer.grid_images()]
        dashboard["gpu"].empty = {rows[1]}
        try:
            with HeldReplies(browser_page, "**/api/explorer_volume_media") as held:
                explorer.click("#btn-volume-generate")
                held.wait_for(1)
                explorer.set_grid_size(1)
                with browser_page.expect_response(lambda r: "volume_media" in r.url):
                    held.release()

            explorer.settle(500)
            said = explorer.state()["volumes"]["status"]
        finally:
            dashboard["gpu"].empty = set()

        assert "nothing at this contour level" not in said, said


_TRAJECTORY_JS = """() => {
  var $ = function (id) { return document.getElementById(id); };
  var decode = $('btn-generate-volumes');
  var overlay = $('vslice-rendering-overlay');
  var error = $('traj-error-status');
  var one_line = function (el) { return el.textContent.replace(/\\s+/g, ' ').trim(); };
  return {
    slots: document.querySelectorAll('.cryo-vslice-volume-slider-tick').length,
    ticks: Array.from(document.querySelectorAll(
      '.cryo-vslice-volume-slider-tick .cryo-vslice-volume-slider-tick-label'))
      .map(one_line),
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
# No slot is waiting for its image, the plot is drawn, and the page has no work
# scheduled (cryo_page_pending.js): a colour change, say, draws the volumes again
# 180 ms after the plot shows its new colours.
_TRAJECTORY_AT_REST_JS = """() => {
  var overlay = document.getElementById('scatter-rendering-overlay');
  var pending = window.CryoPagePending;
  return !document.querySelector('.cryo-vslice-volume-slider-tick--pending')
    && !(overlay && overlay.classList.contains('cryo-plot-rendering-overlay--show'))
    && !(pending && pending.count());
}"""

# The image of slider position ``at``, once it has been the same for two frames.
_SLOT_IMAGE_JS = """(at) => {
  var tick = document.querySelectorAll('.cryo-vslice-volume-slider-tick')[at];
  var img = document.getElementById('vslice-chimerax-preview');
  var there = tick && tick.classList.contains('cryo-vslice-volume-slider-tick--active')
    && img && !img.hidden && !img.dataset.cropOwed
    && img.src.indexOf('data:image/png') === 0;
  var seen = there ? at + ':' + img.src.length + ':' + img.src.slice(-48) : null;
  var steady = there && window.__volumesSlotSeen === seen;
  window.__volumesSlotSeen = seen;
  return steady ? img.src : false;
}"""


def at_rest(page) -> dict:
    """The trajectory creator once its requests are answered and nothing is pending."""
    for _ in range(20):
        page.requests.wait_until_quiet()
        page.wait_for_function(_TRAJECTORY_AT_REST_JS)
        page.requests.wait_until_quiet(300)
        # Work scheduled during the quiet (a request it sends, say) starts over.
        if page.evaluate(_TRAJECTORY_AT_REST_JS):
            return page.evaluate(_TRAJECTORY_JS)

    raise AssertionError("the trajectory creator never came to rest")


def white_frame_warning(state: dict, slot: int) -> str:
    """The trajectory creator's warning of one white frame, at ``slot``: named as the
    slider's tick names it ("PC1 vol2"; a tick that shows only a number, by place).
    """
    tick = state["ticks"][slot]
    name = f"Volume {tick}" if tick.isdigit() else tick[:1].upper() + tick[1:]

    return f"{name} shows nothing at this contour level: its frame is white."


def slot_images(page, *, empty: bool = False) -> list:
    """Step through the volume slider with the arrow keys: what ChimeraX drew for each
    position, as the user sees it there (``None`` for a white frame, with ``empty``).
    """
    slots = page.evaluate(_TRAJECTORY_JS)["slots"]
    page.focus("#traj-vol-volume-slider")
    page.keyboard.press("Home")
    renders = []
    for at in range(slots):
        if at:
            page.keyboard.press("ArrowRight")

        src = page.wait_for_function(_SLOT_IMAGE_JS, arg=at).json_value()
        renders.append(read_render(src, empty=empty))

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
    """The trajectory creator as it opens, on a page of the test's own, once its driver
    finds it ready. The page asks for its catalog only after the plot's first paint, and
    "Render" counts its volumes only once the catalog is in: the plot's points and half
    a second of quiet requests (``open_page``) can come before that on a busy machine.
    """
    context = playwright_browser.new_context(viewport={"width": 1400, "height": 900})
    try:
        page = context.new_page()
        page.set_default_timeout(BROWSER_TIMEOUT_MS)
        page.requests = TrajectoryPage(page, dashboard["url"]).open().requests
        dashboard["chimerax"].forget()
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
        # One scale and position, that of the maps' grid: the volumes were drawn in
        # several requests, and the viewer shows them all cut to one box.
        assert len({tuple(np.round(i["camera"], 2)) for i in images}) == 1
        assert [i["fit"] for i in images] == [None] * 10
        # Drawn whole (700 px square), each is shown cut to the one box of them all:
        # the drawing and a margin of 3% of the frame, one size for all.
        ((side, high),) = {tuple(i["pixels"]) for i in images}
        assert side == high < 700
        assert {tuple(i["box"]) for i in images} == {(0.035, 0.035, 0.965, 0.965)}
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
        """The ten volumes are drawn in several requests, each volume framed on the
        maps' grid, and each request reports the camera of its own first volume. The field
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

    def test_a_volume_that_shows_nothing_is_named_in_the_error_line(
        self, trajectory_page, run_folder
    ):
        """PC1·2 shows nothing at the level: its frame is white, and the error line
        names it as its tick does ("PC1 vol2"). A drawing in which every volume shows
        takes the words away.
        """
        page = trajectory_page
        rendered(page)
        saved = os.path.join(run_folder, "z-path.txt")
        with nothing_to_show(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")):
            page.click(TURN.format("y"))
            state = at_rest(page)
            images = slot_images(page, empty=True)
            # A message that reports no failure clears the line: the warning comes back.
            # ("Save z-path.txt to output folder", under the folded list of latent z.)
            page.click("#traj-z-panel summary")
            try:
                answered(
                    page,
                    "/api/trajectory_save_zpath",
                    lambda: page.click("#btn-save-zpath-workdir"),
                )
                after_saving = at_rest(page)
            finally:
                if os.path.exists(saved):
                    os.remove(saved)

        assert state["error"] == white_frame_warning(state, 1)
        assert after_saving["error"] == state["error"]
        assert [i is None for i in images] == [k == 1 for k in range(10)]
        page.click(TURN.format("y"))
        assert at_rest(page)["error"] == ""

    def test_a_failure_stays_on_the_error_line_beside_a_white_frame(
        self, trajectory_page, run_folder, browser_problems
    ):
        """PC1·2 shows nothing: the error line names it. A turn's second request then
        fails: the line says why, and the frames given back, the white one among them,
        do not put the warning in its place.
        """
        page = trajectory_page
        browser_problems.allow(r"HTTP 500 POST " + CATALOG)
        asked = []

        def second_fails(route):
            asked.append(route)
            if len(asked) == 2:
                route.fulfill(
                    status=500,
                    content_type="application/json",
                    body='{"ok": false, "error": "ChimeraX crashed."}',
                )
            else:
                route.continue_()

        with nothing_to_show(os.path.join(run_folder, ANALYZE, "pc1", "vol_002.mrc")):
            warned = rendered(page)
            page.route("**" + CATALOG, second_fails)
            page.click(TURN.format("x"))
            failed = at_rest(page)
            images = slot_images(page, empty=True)

        said = white_frame_warning(warned, 1)
        assert (warned["error"], failed["error"]) == (said, "ChimeraX crashed.")
        assert len(asked) >= 2 and [i is None for i in images][1]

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
        slider shows on the range of that first volume, which the reply brings too. (On
        a page's first drawing ChimeraX drew the first request's volumes each at a level
        of its own, its sdLevel 2. The slider stood on the range of the first volume of
        the drawing's last request.)
        """
        page = trajectory_page
        replies = drawing_replies(page)
        for press in presses:
            page.click(press)
            state = at_rest(page)

        asked = [
            r for r in replies if r.request.post_data_json.get("iso_level") is None
        ]

        assert levels_seen(page, state) == all_at_the_level_of(asked[-1].json())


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

    @pytest.mark.parametrize("change", ["a turn", "a lower level"])
    def test_a_decoded_drawn_line_is_drawn_again_whole_its_ends_too(
        self, trajectory_page, catalog, change
    ):
        """The direct tab's straight line, decoded and drawn, then turned about Y or
        given a lower contour level: every position is drawn again, the PC1 volumes at
        its ends with the decoded volumes between them, and shows the volume it showed.
        (The decoded volumes alone were drawn again: the ends kept the pictures of the
        view or level before. At a lower level the page also came to rest before the
        level was drawn, with some decoded volumes still at the level before.)
        """
        page = trajectory_page
        page.click('label[for="traj-mode-direct"]')
        at_rest(page)
        rendered(page)
        drawn = slot_images(page)

        if change == "a turn":
            page.click('button[data-traj-chimerax-view-axis="y"]')
        else:
            page.focus("#vslice-iso-level")
            page.keyboard.press("PageDown")

        at_rest(page)
        again = slot_images(page)

        if change == "a turn":
            turned = after_turns(("y", 180))
            anew = [bool(np.allclose(direction(i), turned, atol=1e-4)) for i in again]
        else:
            anew = [i["level"] != j["level"] for i, j in zip(again, drawn)]

        assert {
            "ends": [shown(again)[0], shown(again)[-1]],
            "shown": shown(again),
            "drawn again": anew,
            "levels": len({str(i["level"]) for i in again}),
        } == {
            "ends": [catalog["pc1:0"], catalog["pc1:9"]],
            "shown": shown(drawn),
            "drawn again": [True] * len(drawn),
            "levels": 1,
        }

    @pytest.mark.parametrize(
        "later", ["eleven minutes", "a day, as another job begins"]
    )
    def test_a_decode_that_takes_long_is_not_said_to_be_complete(
        self, trajectory_page, dashboard, monkeypatch, later
    ):
        """None of four volumes is decoded yet: the stand-in GPU holds them. Eleven
        minutes in, the server forgot the job, and the page said "100% complete —
        assembling response…". A day in, the server lets the job go when another job
        begins (in case it was never ended): the page keeps its line until the reply.
        """
        from cryodrgn.dashboard import volume_caches

        page, gpu = trajectory_page, dashboard["gpu"]
        traj = TrajectoryPage(page, dashboard["url"], zdim=dashboard["zdim"])
        clock = JobClock(monkeypatch)
        rows = [52, 14, 0, 89]
        typed_path(page, rows)
        brake = gpu.hold = Brake()
        try:
            page.click("#btn-generate-volumes")
            traj.wait_state("/ 0% complete$/.test(s.viewer_message)")

            if later == "eleven minutes":
                clock.ahead = 11 * 60.0
            else:
                clock.ahead = volume_caches.STALE_JOB_S + 60.0
                particle_explorer.volume_job_progress_register(
                    "another", 1, 1, "decode"
                )
                particle_explorer.volume_job_progress_unregister("another")

            for _ in range(2):  # two answers, so the page has read the first
                with page.expect_response(
                    lambda r: "/api/trajectory_volumes_decode_progress" in r.url
                ):
                    pass
            held = traj.state("viewer_message")["viewer_message"]
        finally:
            brake.let_through(100)
            gpu.hold = None
        at_rest(page)
        assert {"held": held, "shown": shown(slot_images(page))} == {
            "held": "Decoding 4 volumes with 1 GPU, 0% complete",
            "shown": rows,
        }

    def test_a_decoded_volume_that_shows_nothing_is_named_where_it_is_shown(
        self, trajectory_page, dashboard
    ):
        """The path's second particle decodes to a map that shows nothing: the error
        line names it as its tick does, and after Reverse at its new place, before any
        drawing.
        """
        page, gpu = trajectory_page, dashboard["gpu"]
        rows = [52, 14, 0, 89]
        typed_path(page, rows)
        gpu.empty = {rows[1]}
        try:
            page.click("#btn-generate-volumes")
            drawn = at_rest(page)
            images = slot_images(page, empty=True)
        finally:
            gpu.empty = set()

        page.click("#btn-reverse-traj")
        reversed_ = at_rest(page)
        images_reversed = slot_images(page, empty=True)
        page.click(TURN.format("y"))
        turned = at_rest(page)

        assert [i is None for i in images] == [False, True, False, False]
        assert [i is None for i in images_reversed] == [False, False, True, False]
        assert drawn["error"] == white_frame_warning(drawn, 1)
        assert reversed_["error"] == white_frame_warning(reversed_, 2)
        assert turned["error"] == white_frame_warning(turned, 2)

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
        """Each volume is framed on the maps' grid; a reply reports the camera of the
        first volume it drew. A particle added to a decoded path is decoded and drawn
        alone: the field used to take its camera, while the first volume stayed as
        drawn. (Typed again, the path is a new one and decoded whole: the particle is
        added with "Add 10 random indices", whose server here picks one row, 5, which
        goes where a double click on it would.)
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
        seen = shown(images)
        typed = [row for row in seen if row != 5]
        assert (typed, seen.count(5)) == ([52, 14, 0, 89], 1)
        assert same_camera(camera_of(state["view_matrix"]), images[0]["camera"])
