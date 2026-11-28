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
from tests.dashboard.browser_support import RequestActivity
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
    EXPLORER,
    SKETCH_STATES,
    SKETCH_VOLUMES,
    TRAJECTORY,
    after_turns,
    camera_of,
    direction,
    latents,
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
    """Do ``action`` and return the body and the reply of the request it makes."""
    with page.expect_response(lambda r: r.url.endswith(url)) as waiting:
        action()
    return waiting.value.request.post_data_json, waiting.value.json()


def open_panel(page, toggle: str) -> None:
    """Unfold one of the explorer's panels, unless it is open already."""
    if page.get_attribute(f"#{toggle}", "aria-expanded") != "true":
        page.click(f"#{toggle}")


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
