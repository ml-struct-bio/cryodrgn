"""The 3-D latent page and the 3-D landscape page.

Journeys come first: a user colours, filters, turns and animates the plot, and the page is
compared with what the server holds. Each plot is a WebGL scene. What the page gives the
plot (``points()``) is checked in any browser; the view on screen (camera, limits) is
checked where the scene can redraw (``open_with_webgl()``), which the tests' software
renderer cannot: run with a GPU-backed browser for those (see ``tests/dashboard/README.md``).

Then the replies of the routes behind the two pages, and last two tables: the rules of
``plotly_scatter3d_scene.js`` for keeping a view, and two computations.

The landscape's points are made again when a file they come from is written again or
the sketch writes its last volume, the run is loaded again or a covariate is loaded.
"""

from __future__ import annotations

import base64
import json
import re
import shutil
from collections import Counter
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from PIL import Image
from plotly.colors import sample_colorscale

from cryodrgn import utils
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard.column_names import VOL_LANDSCAPE_IS_SKETCH_CENTROID
from cryodrgn.dashboard.plots_color_covariate import (
    numeric_array_to_plotly_hex,
    plotly_color_to_hex,
)
from cryodrgn.dashboard.plots_figure_utils import (
    _subsample_preserving_sketch_centroids,
)
from tests.dashboard.conftest import (
    DASHBOARD_ANALYZE_EPOCH,
    _dashboard_write_minimal_landscape_full,
    _dashboard_write_minimal_landscape_volpca,
    dashboard_linked_run,
    decode_plotly_figure,
    png_b64_rgb,
)
from tests.dashboard.browser_support import HeldReplies
from tests.dashboard.interface_pages.controls import LOAD_FROM_FILE
from tests.dashboard.interface_pages.landscape import circled, uncircled
from tests.dashboard.interface_pages.latent3d import (
    Landscape3dPage,
    Latent3dPage,
    autorange_of,
    same_view,
)

pytestmark = pytest.mark.dashboard


@pytest.fixture
def latent(browser_page, dashboard_live_url) -> Latent3dPage:
    """The 3-D latent page, open on the fixture run."""
    return Latent3dPage(browser_page, dashboard_live_url).open()


@pytest.fixture
def landscape(browser_page, dashboard_landscape_full_live_url) -> Landscape3dPage:
    """The 3-D landscape page of a run with landscape outputs, open."""
    return Landscape3dPage(browser_page, dashboard_landscape_full_live_url).open()


def _matches(plotted: dict, sent: dict) -> None:
    """The plot holds, point for point, what the server sent (numbers to rounding)."""
    for key, values in sent.items():
        if values and all(isinstance(v, float) for v in values):
            assert plotted[key] == pytest.approx(values, rel=1e-6), key
        else:
            assert plotted[key] == values, key


def _fits_the_data(scene: dict, when: str = "") -> None:
    """Every axis shows, and is fixed to, the limits of the column plotted on it."""
    for axis, limits in zip("xyz", scene["limits"]):
        wanted = autorange_of(limits["data"])
        tolerance = 1e-4 * (limits["data"][1] - limits["data"][0])
        for kind in ("shown", "fixed"):
            assert limits[kind] == pytest.approx(wanted, abs=tolerance), (
                f"{when}: the {axis} axis has {kind} limits {limits[kind]} for data "
                f"spanning {limits['data']}"
            )


def _shown_limits(scene: dict) -> list:
    return [edge for limits in scene["limits"] for edge in limits["shown"]]


def _plots_all_it_offers(page: Latent3dPage) -> None:
    """Every axis and every colour of the menus is plotted by the page's scatter route.

    The page fills the menus and the route checks them again; on the landscape page the
    two lists had drifted apart, which left entries that only produced an error.
    """
    state = page.state()
    axes = state["axes_offered"]
    assert len(axes) >= 3
    for axis in axes:
        y, z = [other for other in axes if other != axis][:2]
        page.server_points(x=axis, y=y, z=z, color="none")
    colours = [c for c in state["colours_offered"] if c not in ("none", LOAD_FROM_FILE)]
    assert colours
    for colour in colours:
        values = page.server_points(color=colour)["value"]
        assert None not in values, f"{colour} was accepted and left the points grey"


# ---------------------------------------------------------------------------
# Journeys: the 3-D latent page
# ---------------------------------------------------------------------------


class TestLatent3dPlot:
    """A user colours and filters the 3-D latent plot.

    What the page gives the plot is compared with what the server holds; that is the same
    whether or not the browser can redraw the scene.
    """

    def test_each_choice_of_colour_and_axis_plots_what_the_server_sends(self, latent):
        page = latent
        assert page.state()["legend"] is None
        _matches(page.points(), page.server_points())
        _plots_all_it_offers(page)

        page.choose_colour("labels")
        state, points = page.state(), page.points()
        _matches(points, page.server_points())
        counted = {c["key"]: int(c["count"].split()[0]) for c in state["categories"]}
        assert (state["legend"], counted) == ("discrete", Counter(points["value"]))
        assert len(set(zip(points["value"], points["colour"]))) == len(counted)

        key = state["categories"][0]["key"]
        page.recolour_category(key, "#123456")
        points = page.points()
        _matches(points, page.server_points(recoloured={key: "#123456"}))
        colours = set(zip(points["value"], points["colour"]))
        assert (key, "#123456") in colours and len(colours) == len(counted)

        page.choose_colour("znorm")
        state, viridis = page.state(), page.points()
        _matches(viridis, page.server_points())
        assert (state["legend"], state["histogram"], state["palette_offered"]) == (
            "continuous",
            True,
            True,
        )

        page.choose_palette("Magma")
        magma = page.points()
        _matches(magma, page.server_points())
        assert magma["colour"] != viridis["colour"]
        assert magma["value"] == viridis["value"]

        page.choose_axis("x", "z3")
        moved = page.points()
        _matches(moved, page.server_points())
        assert page.state()["plot"]["titles"] == ["z3", "z1", "z2"]
        assert moved["x"] != magma["x"] and moved["y"] == magma["y"]

        page.choose_axis("y", "z3")
        state = page.state()
        assert state["status"] == "Choose three different latent axes."
        assert page.points() == moved, "a refused choice must leave the plot as it was"
        refusal = "Choose three different axes before exporting a GIF."
        assert page.refused_orbit_animation() == refusal

    def test_legend_filters_hide_particles_and_leave_the_rest_in_place(self, latent):
        """The filters hide points instead of removing them, so that the axes of the
        scene do not move while a user switches categories on and off."""
        page = latent
        page.choose_colour("labels")
        everything = page.points()
        keys = [c["key"] for c in page.state()["categories"]]
        labels = everything["value"]

        def shown_after(act, *args) -> list:
            act(*args)
            points = page.points()
            on = [c["key"] for c in page.state()["categories"] if c["on"]]
            sent = page.server_points(filter={"kind": "discrete", "keys": on})
            _matches(points, sent if len(on) < len(keys) else page.server_points())
            for kept in ("row", "x", "y", "z", "colour"):
                assert points[kept] == everything[kept], kept
            return points["shown"]

        off = shown_after(page.toggle_category, keys[1])
        assert off == [label != keys[1] for label in labels]
        only = shown_after(page.keep_only_category, keys[0])
        assert only == [label == keys[0] for label in labels]
        inverted = shown_after(page.invert_categories)
        assert inverted == [label != keys[0] for label in labels]
        assert all(shown_after(page.toggle_category, keys[0]))

        page.choose_colour("znorm")
        unfiltered = page.points()
        page.click_histogram(0.5)
        says, at_least = page.state()["threshold"], page.points()
        level = float(says.split()[-1])
        kept = [v for v, shown in zip(at_least["value"], at_least["shown"]) if shown]
        hidden = [
            v for v, shown in zip(at_least["value"], at_least["shown"]) if not shown
        ]
        assert says.startswith("Threshold: ≥") and kept and hidden
        assert max(hidden) < level + 6e-4 and min(kept) > level - 6e-4
        assert max(hidden) < min(kept)
        for kept_as_it_was in ("row", "x", "y", "z", "colour"):
            assert at_least[kept_as_it_was] == unfiltered[kept_as_it_was]

        page.tick_histogram_box()
        at_most = page.points()
        assert page.state()["threshold"] == says.replace("≥", "≤")
        assert at_most["shown"] == [not shown for shown in at_least["shown"]]

    def test_a_second_colour_choice_wins_over_a_late_first_reply(self, latent):
        page = latent

        def for_labels(request) -> bool:
            return json.loads(request.post_data or "{}").get("color") == "labels"

        with HeldReplies(page.page, "**" + page.scatter_api, for_labels) as held:
            page.choose_colour("labels", wait=False)
            held.wait_for(1)
            page.choose_colour("znorm", wait=False)
            page.wait_state("s.legend === 'continuous' && s.histogram && !s.drawing")
            held.release()
            page.settle()
        state = page.state()
        assert (state["colour"], state["legend"]) == ("znorm", "continuous")
        _matches(page.points(), page.server_points())

    def test_a_covariate_loaded_from_a_file_colours_the_plot(
        self,
        browser_page,
        browser_problems,
        dashboard_plain_live_url,
        dashboard_workdir_plain_copy,
        dashboard_experiment,
    ):
        """A run of its own: a loaded covariate stays with the run on the server."""
        browser_problems.allow(r"HTTP 400 POST /api/load_covariate_pkl")
        folder = (
            Path(dashboard_workdir_plain_copy) / f"analyze.{DASHBOARD_ANALYZE_EPOCH}"
        )
        n = len(dashboard_experiment.plot_df)
        dose = np.linspace(0.0, 1.0, n)
        utils.save_pkl(dose, str(folder / "dose.pkl"))
        grid = np.array(["a", "b"] * (n // 2), dtype=object)
        utils.save_pkl(grid, str(folder / "grid.pkl"))
        utils.save_pkl(np.arange(7.0), str(folder / "too_short.pkl"))
        page = Latent3dPage(browser_page, dashboard_plain_live_url).open()

        page.open_covariate_dialog()
        dialog = page.state()["file_dialog"]
        assert dialog["folder"] == str(folder)
        assert {"dose.pkl", "grid.pkl", "too_short.pkl"} <= set(dialog["entries"])

        page.pick_file("too_short.pkl")
        state = page.state()
        refusal = f"Covariate length 7 does not match particle count {n}"
        assert refusal in state["file_dialog"]["says"] and refusal in state["status"]
        assert state["colour"] == "none" and state["legend"] is None

        page.pick_file("dose.pkl")
        state, points = page.state(), page.points()
        assert (state["file_dialog"], state["colour"], state["legend"]) == (
            None,
            "dose",
            "continuous",
        )
        assert state["status"] == "" and "dose" in state["colours_offered"]
        assert points["value"] == pytest.approx([dose[row] for row in points["row"]])
        _matches(points, page.server_points())

        page.open_covariate_dialog()
        page.pick_file("grid.pkl")
        state = page.state()
        assert (state["colour"], state["legend"]) == ("grid", "discrete")
        assert [(c["key"], c["count"]) for c in state["categories"]] == [
            ("a", f"{n // 2} pts"),
            ("b", f"{n // 2} pts"),
        ]
        _matches(page.points(), page.server_points())

        page.open_covariate_dialog()
        page.close_dialog()
        state = page.state()
        assert (state["file_dialog"], state["colour"]) == (None, "grid")


class TestLatent3dView:
    """The view of the 3-D latent plot: where the camera is, which limits the axes show.

    Losing the view on a redraw has been fixed several times: a selection reset orbit and
    zoom, the limits pinned on new axes were those of the columns just replaced, the scene
    was rebuilt twenty times per change, and the page snapped a scene back that the user
    had begun to turn. These need a scene that redraws.
    """

    def test_a_turned_scene_stays_turned_through_every_redraw(
        self, browser_page, dashboard_live_url
    ):
        page = Latent3dPage(browser_page, dashboard_live_url).open_with_webgl()
        opened = page.state()["scene"]
        _fits_the_data(opened, "as the page opens")
        turned = page.orbit()
        assert not same_view(turned, opened["camera"]), "the drag turned nothing"

        def still_turned(after: str) -> dict:
            scene = page.state()["scene"]
            assert same_view(scene["camera"], turned), f"the view moved after {after}"
            assert scene["rebuilds"] == 1, f"scene rebuilds after {after}"
            return scene

        def same_limits(after: str) -> None:
            scene = still_turned(after)
            assert _shown_limits(scene) == pytest.approx(_shown_limits(opened)), after

        page.choose_colour("labels")
        same_limits("a discrete colour")
        page.toggle_category(page.state()["categories"][0]["key"])
        same_limits("a category switched off")
        page.invert_categories()
        same_limits("the categories inverted")
        page.choose_colour("znorm")
        same_limits("a continuous colour")
        page.choose_palette("Magma")
        same_limits("another palette")
        page.click_histogram(0.5)
        same_limits("a threshold")
        page.choose_colour("none")
        same_limits("no colour")

        page.choose_axis("x", "z3")
        scene = still_turned("another column on x")
        _fits_the_data(scene, "with another column on x")
        assert scene["limits"][0]["data"] != opened["limits"][0]["data"]
        assert _shown_limits(scene)[2:] == pytest.approx(_shown_limits(opened)[2:])

    def test_a_scene_turned_as_soon_as_it_appears_stays_turned(
        self, browser_page, dashboard_live_url
    ):
        """The page is still settling the view then, and used to snap the scene back."""
        page = Latent3dPage(browser_page, dashboard_live_url)
        before = page.open_and_orbit_at_once()
        page.settle()
        turned = page.state()["scene"]["camera"]
        assert not same_view(turned, before), "the view went back to where it was"
        page.settle()
        assert same_view(page.state()["scene"]["camera"], turned)

    def test_a_double_click_on_a_point_changes_nothing(
        self, browser_page, dashboard_live_url
    ):
        """This page shares its script with the 3-D landscape, where a double click
        chooses a sketch volume. Here there are no volumes to choose: the view stays as
        the user turned it, and the page asks for nothing and shows nothing new."""
        page = Latent3dPage(browser_page, dashboard_live_url)
        turned = page.open_with_webgl().orbit()
        before = page.state()
        asked = []  # of the dashboard (a label may load its web font the first time)
        browser_page.on(
            "request",
            lambda request: request.url.startswith(dashboard_live_url)
            and asked.append(request.url),
        )
        page.double_click_marker(0)
        after = page.state()
        assert same_view(after["scene"]["camera"], turned)
        assert asked == []
        assert {k: after[k] for k in after if k != "scene"} == {
            k: before[k] for k in before if k != "scene"
        }


# ---------------------------------------------------------------------------
# Journeys: the 3-D landscape page
# ---------------------------------------------------------------------------


class TestLandscape3dVolumes:
    """A user of the 3-D landscape picks sketched volumes by their particles."""

    def test_volumes_chosen_at_random_letter_their_particles_until_cleared(
        self, landscape
    ):
        page = landscape
        panel, points = page.state()["volumes"], page.points()
        _matches(points, page.server_points())
        volumes = sorted(set(points["volume"]))
        selected = "{}/{} k-means volumes selected".format
        assert panel["summary"] == selected(0, len(volumes))
        assert set(points["letter"]) == {None}
        assert sum(points["centroid"]) == len(volumes), "one own particle per volume"
        _plots_all_it_offers(page)

        page.choose_random_volumes()
        panel = page.state()["volumes"]
        chosen = {v["volume"]: v["letter"] for v in panel["selected"]}
        offered = int(re.search(r"\d+", panel["random"]["label"]).group())
        assert len(chosen) == min(offered, len(volumes)) and set(chosen) <= set(volumes)
        assert panel["summary"] == selected(len(chosen), len(volumes))
        lettered = page.points()
        assert lettered["letter"] == [
            circled(chosen[volume]) if own and volume in chosen else chosen.get(volume)
            for volume, own in zip(lettered["volume"], lettered["centroid"])
        ], "every particle carries its volume's letter, circled on the volume's own"

        page.choose_colour("labels")
        coloured = page.points()
        _matches(coloured, page.server_points())
        assert coloured["letter"] == lettered["letter"]
        assert coloured["letter_colour"] == [
            colour if letter else None
            for colour, letter in zip(coloured["colour"], coloured["letter"])
        ], "each letter takes the colour of its particle"

        page.clear_volumes()
        panel = page.state()["volumes"]
        assert (panel["selected"], set(page.points()["letter"])) == ([], {None})
        assert panel["summary"] == selected(0, len(volumes))

    def test_double_clicking_particles_adds_their_nearest_volumes(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        """Plotly answers a double click by resetting the camera; the page puts it back."""
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        view = page.open_with_webgl().orbit()
        volumes = page.points()["volume"]

        first = page.double_click_point(0)
        state = page.state()
        a = {"volume": first["volume"], "letter": "A"}
        assert state["volumes"]["selected"] == [a]
        assert same_view(state["scene"]["camera"], view)

        other = next(
            i
            for i, volume in enumerate(volumes)
            if volume != first["volume"]
            and page.point_under_pointer(i)["volume"] != first["volume"]
        )
        second = page.double_click_point(other)
        state = page.state()
        b = {"volume": second["volume"], "letter": "B"}
        assert sorted(state["volumes"]["selected"], key=lambda v: v["letter"]) == [a, b]
        assert same_view(state["scene"]["camera"], view)
        points = page.points()
        letter_of = {first["volume"]: "A", second["volume"]: "B"}
        assert [letter and uncircled(letter) for letter in points["letter"]] == [
            letter_of.get(volume) for volume in points["volume"]
        ]

    def test_a_second_double_click_takes_the_volume_out_again(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        page.open_with_webgl().double_click_point(0)
        page.double_click_point(0)
        assert page.state()["volumes"]["selected"] == []
        assert not any(page.points()["letter"])

    def test_a_double_click_on_another_particle_of_a_chosen_volume_takes_it_out(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        """Any particle of the volume, not only the one that put it in (which used to
        move the volume's bold letter there instead)."""
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        first = page.open_with_webgl().double_click_point(0)
        assert page.state()["volumes"]["selected"] == [
            {"volume": first["volume"], "letter": "A"}
        ]
        volumes = page.points()["volume"]
        same = next(
            (
                i
                for i, volume in enumerate(volumes)
                if i
                and volume == first["volume"]
                and page.point_under_pointer(i)["volume"] == first["volume"]
            ),
            None,
        )
        if same is None:
            pytest.skip("no other particle of that volume can be pointed at")
        page.double_click_point(same)
        assert page.state()["volumes"]["selected"] == []
        assert not any(page.points()["letter"])

    def test_a_double_click_shorter_than_a_frame_still_chooses_the_volume(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        """The scene sees a click only if it draws a frame while the button is down.
        On a slow renderer (SwiftShader, as on the macOS runners at 4.3.2-b3) a quick
        double click gave it one click or none, and chose nothing; the page now acts
        on the browser's own double click."""
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        named = page.open_with_webgl().double_click_point(0, hold_ms=0)
        assert page.state()["volumes"]["selected"] == [
            {"volume": named["volume"], "letter": "A"}
        ]


class TestLandscape3dView:
    """The view of the 3-D landscape plot. Needs a scene that redraws."""

    def test_the_scene_shows_all_its_data_on_every_visit(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        """The layout of this page resizes the plot before the page pins the view. The
        pin was read from a layout that Plotly had by then reset to its placeholder
        limits, so on every load but a server's first the scene opened zoomed into
        ``[-1, 6]``."""
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        for visit in ("first visit", "second visit"):
            _fits_the_data(page.open_with_webgl().state()["scene"], visit)


class TestPlotAnimations:
    """The quick actions that save the plot as an animated GIF."""

    def test_an_orbit_animation_is_captured_assembled_and_saved(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        """Forty-eight views of the scene, a full turn, each captured by the browser.
        Plotly waits half a second per capture of a 3-D scene, so this takes a while."""
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        page.save_by_download()
        view = page.open_with_webgl().orbit()

        made = page.create_orbit_animation()
        frames = [Image.open(BytesIO(base64.b64decode(f))) for f in made["frames"]]
        assert (len(frames), made["durations_ms"]) == (48, [144] * 48)
        assert len({frame.size for frame in frames}) == 1
        assert len({frame.tobytes() for frame in frames}) == 48, "the scene must turn"
        gif = Image.open(BytesIO(made["gif"]))
        assert (gif.format, gif.n_frames, gif.size) == ("GIF", 48, frames[0].size)

        state = page.state()
        assert state["animations"]["preview_open"] and state["status"] == ""
        assert page.preview_gif() == made["gif"]
        assert page.save_preview() == ("cryodrgn_landscape_3d_orbit.gif", made["gif"])

        page.close_preview(with_escape=True)
        state = page.state()
        assert not state["animations"]["preview_open"]
        assert state["animations"]["orbit_offered"]
        assert same_view(state["scene"]["camera"], view), "the scene ends as it began"

    def test_an_animation_of_a_discrete_colour_shows_one_category_per_frame(
        self, browser_page, dashboard_landscape_full_live_url
    ):
        """The server draws these frames, so no scene is needed. The axis is changed
        after the colour because of the defect recorded in the test below."""
        page = Landscape3dPage(browser_page, dashboard_landscape_full_live_url)
        page.save_by_download()
        page.open()
        assert not page.state()["animations"]["by_colour_offered"]
        page.choose_colour("labels")
        page.choose_axis("z", "landscape_vol_PC4")
        state = page.state()
        keys = [c["key"] for c in state["categories"]]
        offered = state["animations"]
        assert offered["by_colour_offered"]
        assert offered["by_colour_label"] == "Create k-means labels animation"

        made = page.create_colour_animation()
        assert made["asked"] == {
            "x": "landscape_vol_PC1",
            "y": "landscape_vol_PC2",
            "z": "landscape_vol_PC4",
            "color": "labels",
            "palette": "Viridis",
            "color_filter": None,
            "discrete_keys": keys,
            "frame_duration_ms": 960,
        }
        gif = Image.open(BytesIO(made["gif"]))
        assert (gif.format, gif.n_frames) == ("GIF", len(keys))
        assert gif.info["duration"] == 960

        state = page.state()["animations"]
        assert state["preview_open"] and not state["building"]
        assert page.preview_gif() == made["gif"]
        assert page.save_preview() == (
            "cryodrgn_landscape_3d_discrete_levels.gif",
            made["gif"],
        )
        page.close_preview()
        assert not page.state()["animations"]["preview_open"]

    def test_the_colour_animation_is_offered_once_a_discrete_colour_is_chosen(
        self, latent
    ):
        latent.choose_colour("labels")
        assert latent.state()["animations"]["by_colour_offered"]

    def test_a_covariate_loaded_from_a_file_colours_the_3d_landscape(
        self, landscape, dashboard_workdir_with_landscape_full, dashboard_experiment
    ):
        page = landscape
        folder = Path(dashboard_workdir_with_landscape_full)
        name = folder / f"analyze.{DASHBOARD_ANALYZE_EPOCH}" / "tilt.pkl"
        utils.save_pkl(
            np.linspace(0.0, 1.0, len(dashboard_experiment.plot_df)), str(name)
        )
        offered = page.state()["colours_offered"]
        page.open_covariate_dialog()
        page.pick_file("tilt.pkl")
        state = page.state()
        assert (state["colour"], state["status"]) == ("tilt", "")
        assert set(offered) <= set(state["colours_offered"])
        _matches(page.points(), page.server_points())


# ---------------------------------------------------------------------------
# Server replies: the routes behind the two pages
# ---------------------------------------------------------------------------


class _Scatter:
    """The scatter route of one of the two pages, asked the way the page asks it."""

    def __init__(self, client, route: str, row_at: int) -> None:
        self.client, self.route, self.row_at = client, route, row_at

    def __call__(self, **asked) -> dict:
        reply = self.client.post(self.route, json=asked)
        assert reply.status_code == 200, reply.get_data(as_text=True)[:300]
        return decode_plotly_figure(reply.get_json())

    def rows(self, figure: dict) -> list[int]:
        return [int(row[self.row_at]) for row in figure["data"][0]["customdata"]]


@pytest.fixture(params=["3-D latent", "3-D landscape"])
def scatter(request) -> _Scatter:
    if request.param == "3-D latent":
        return _Scatter(request.getfixturevalue("flask_client"), "/api/scatter3d_z", 1)
    client = request.getfixturevalue("flask_client_landscape_full")
    return _Scatter(client, "/api/scatter3d_z_landscape_full", 0)


def _legend_filter(name: str, table: pd.DataFrame) -> tuple[str, dict]:
    """A colour column and a filter of its legend, as the page sends it."""
    low, middle, high = (float(q) for q in table["znorm"].quantile([0.25, 0.5, 0.75]))
    return {
        "a range": ("znorm", {"kind": "range", "range_min": low, "range_max": high}),
        "outside a range": (
            "znorm",
            {
                "kind": "range",
                "range_min": low,
                "range_max": high,
                "invert_range": True,
            },
        ),
        "at least": ("znorm", {"kind": "threshold", "level": middle}),
        "at most": ("znorm", {"kind": "threshold", "level": middle, "use_max": True}),
    }[name]


def _passes(values: np.ndarray, legend_filter: dict) -> list[bool]:
    """Which values a legend filter keeps."""
    if legend_filter["kind"] == "threshold":
        level = legend_filter["level"]
        return list(
            values <= level if legend_filter.get("use_max") else values >= level
        )
    inside = (values >= legend_filter["range_min"]) & (
        values <= legend_filter["range_max"]
    )
    return list(~inside if legend_filter.get("invert_range") else inside)


_LATENT, _LANDSCAPE = "flask_client", "flask_client_landscape_full"
_DATA_URL = "data:image/png;base64,"

# Who is asked: the client of a run, a method and a route.
_ROUTES = {
    "points": (_LATENT, "POST", "/api/scatter3d_z"),
    "points by link": (_LATENT, "GET", "/api/scatter3d_z"),
    "landscape points": (_LANDSCAPE, "POST", "/api/scatter3d_z_landscape_full"),
    "landscape points by link": (_LANDSCAPE, "GET", "/api/scatter3d_z_landscape_full"),
    "landscape points, no outputs": (_LATENT, "GET", "/api/scatter3d_z_landscape_full"),
    "picture": (_LATENT, "GET", "/api/latent3d_preview.png"),
    "frames": (_LATENT, "POST", "/api/latent3d_plot_gif_from_png_frames"),
    "categories": (_LATENT, "POST", "/api/latent3d_discrete_gif"),
    "landscape categories": (
        _LANDSCAPE,
        "POST",
        "/api/latent3d_landscape_full_discrete_gif",
    ),
    "landscape categories, no outputs": (
        _LATENT,
        "POST",
        "/api/latent3d_landscape_full_discrete_gif",
    ),
}

# An animation of a category with a colour that is no hex colour.
_RED_CATEGORY = {
    "color": "labels",
    "discrete_keys": ["1"],
    "discrete_label_colors": {"1": "red"},
}

# Who is asked, what for, and the reason the reply gives for refusing.
_REFUSED = [
    ("points", {"color": "nope"}, "bad color"),
    ("points", {"x": "z0", "y": "z0"}, "three distinct"),
    ("points", {"color": "labels", "color_filter": [1]}, "must be an object"),
    ("points", {"color": "labels", "color_filter": {"kind": "some"}}, "or discrete"),
    ("points", {"color": "znorm", "color_filter": {"kind": "threshold"}}, "level"),
    ("points", {"color": "znorm", "color_filter": {"kind": "range"}}, "range bounds"),
    ("points", {"color": "labels", "color_filter": {"kind": "discrete"}}, "keys array"),
    (
        "points",
        {"color": "labels", "color_filter": {"kind": "discrete", "keys": ["x"]}},
        "No particles match",
    ),
    ("points", {"color": "labels", "discrete_label_colors": {"1": "red"}}, "Bad hex"),
    ("points by link", {"color": "nope"}, "bad color"),
    ("points by link", {"x": "UMAP1"}, "not a latent dimension"),
    ("landscape points", {"color": "nope"}, "bad color"),
    ("landscape points", {"x": "z0"}, "not allowed"),
    ("landscape points by link", {"color": "nope"}, "bad color"),
    ("landscape points by link", {"x": "landscape_vol_PC2"}, "three distinct"),
    ("landscape points, no outputs", {}, "landscape_full"),
    ("picture", {"elev": "up"}, "elev/azim"),
    ("picture", {"color": "nope"}, "bad color"),
    ("picture", {"x": "UMAP1"}, "not a latent dimension"),
    ("frames", {"frames": "one"}, "must be a list"),
    ("frames", {"frames": [1, 2]}, "must be a string"),
    ("frames", {"frames": [png_b64_rgb()]}, "At least two"),
    ("frames", {"frames": [png_b64_rgb()] * 2, "durations_ms": [40]}, "must match"),
    ("frames", {"frames": [png_b64_rgb()] * 121}, "Too many frames"),
    ("categories", {"color": "labels"}, "discrete_keys"),
    ("categories", {"color": "labels", "discrete_keys": ["1"] * 121}, "Too many"),
    ("categories", {"color": "znorm", "discrete_keys": ["1"]}, "must be discrete"),
    ("categories", {"discrete_keys": ["1"]}, "colour covariate is required"),
    (
        "categories",
        {"x": "nope", "color": "labels", "discrete_keys": ["1"]},
        "bad axis",
    ),
    ("categories", {"color": "labels", "discrete_keys": ["no"]}, "No particles match"),
    ("categories", _RED_CATEGORY, "Bad hex"),
    ("landscape categories", {"color": "labels"}, "discrete_keys"),
    ("landscape categories", {"color": "labels", "discrete_keys": ["1"] * 121}, "Too"),
    ("landscape categories", {"color": "znorm", "discrete_keys": ["1"]}, "be discrete"),
    ("landscape categories", {"discrete_keys": ["1"]}, "colour covariate is required"),
    ("landscape categories", _RED_CATEGORY, "Bad hex"),
    ("landscape categories, no outputs", {"discrete_keys": ["1"]}, "landscape_full"),
]


def _ask(request, who: str, sent: dict):
    """Ask one of ``_ROUTES``, with ``sent`` as its query or its JSON body."""
    client, method, route = _ROUTES[who]
    client = request.getfixturevalue(client)
    if method == "GET":
        return client.get(route, query_string=sent)
    return client.post(route, json=sent)


class TestScatter3dReplies:
    """What the routes behind the 3-D pages return for the requests the pages make."""

    @pytest.mark.parametrize(
        "name", ["a range", "outside a range", "at least", "at most"]
    )
    def test_a_filter_on_values_hides_points_without_moving_them(
        self, scatter, name, dashboard_experiment
    ):
        """Hidden points keep their place with a marker of size 0, the others grow."""
        table = dashboard_experiment.plot_df
        colour, legend_filter = _legend_filter(name, table)
        plain = scatter(color=colour)["data"][0]
        filtered = scatter(color=colour, color_filter=legend_filter)["data"][0]
        rows = scatter.rows({"data": [filtered]})
        keeps = _passes(table[colour].to_numpy(dtype=float)[rows], legend_filter)
        sizes = filtered["marker"].pop("size")
        assert (
            [size > 0 for size in sizes] == keeps and True in keeps and False in keeps
        )
        assert {size for size in sizes if size > 0} == {max(sizes)}
        assert max(sizes) > plain["marker"]["size"]
        assert filtered["marker"]["opacity"] >= plain["marker"]["opacity"]
        for moved in ("x", "y", "z", "customdata"):
            assert filtered[moved] == plain[moved], moved
        assert filtered["marker"]["color"] == plain["marker"]["color"]

    @pytest.mark.parametrize("as_animation_frame", [False, True])
    def test_a_filter_on_categories_hides_the_others(self, scatter, as_animation_frame):
        plain = scatter(color="labels")["data"][0]
        category = [row[scatter.row_at + 1] for row in plain["customdata"]]
        filtered = scatter(
            color="labels",
            color_filter={"kind": "discrete", "keys": [category[0]]},
            discrete_level_gif_frame=as_animation_frame,
        )["data"][0]
        sizes = filtered["marker"]["size"]
        assert [size > 0 for size in sizes] == [c == category[0] for c in category]
        for moved in ("x", "y", "z", "customdata"):
            assert filtered[moved] == plain[moved], moved

    @pytest.mark.parametrize(
        "colour, legend_filter",
        [
            ("labels", "every category"),
            ("znorm", {"kind": "discrete", "keys": ["1"]}),
        ],
        ids=[
            "every category switched on",
            "category switches left from another colour",
        ],
    )
    def test_a_filter_that_hides_nothing_changes_nothing(
        self, scatter, colour, legend_filter
    ):
        plain = scatter(color=colour)
        if legend_filter == "every category":
            keys = {row[scatter.row_at + 1] for row in plain["data"][0]["customdata"]}
            legend_filter = {"kind": "discrete", "keys": sorted(keys)}
        assert scatter(color=colour, color_filter=legend_filter) == plain

    @pytest.mark.parametrize("colour", ["none", "znorm", "labels"])
    def test_points_carry_what_the_pages_read_from_them(
        self, scatter, colour, dashboard_experiment
    ):
        """A point's ``customdata`` ends with its volume and, before that, whether it is
        the volume's own particle; the colour covariate once sat in between, and which
        letters the page circled then depended on the colour."""
        table = dashboard_experiment.plot_df
        figure = scatter(color=colour, palette="Magma")
        trace, meta = figure["data"][0], figure["layout"]["meta"]
        rows = scatter.rows(figure)
        coloured = isinstance(trace["marker"]["color"], list)
        assert coloured == (colour != "none") and "colorscale" not in trace["marker"]
        if colour == "znorm":
            carried = [row[scatter.row_at + 1] for row in trace["customdata"]]
            assert carried == pytest.approx(list(table[colour].to_numpy()[rows]))
            assert all(c.startswith("#") for c in trace["marker"]["color"])
            assert meta["cdrgn_color_legend"]["type"] == "continuous"
            assert meta["cdrgn_continuous_palette"] == "Magma"
        if colour == "labels":
            counted = Counter(row[scatter.row_at + 1] for row in trace["customdata"])
            legend = meta["cdrgn_color_legend"]
            assert legend["type"] == "discrete"
            assert {item["label"] for item in legend["items"]} >= set(counted)
        if scatter.row_at == 1:
            assert (trace["mode"], "text" in trace) == ("markers", False)
            assert "cdrgn_landscape_vol_animation" not in meta
            return
        plain = scatter(color="none")["data"][0]
        assert trace["mode"] == "markers+text" and set(trace["text"]) == {""}
        assert meta["cdrgn_landscape_vol_animation"] is True
        assert meta["cdrgn_landscape_sketch_centroid_cd"] is True
        tails = [row[-2:] for row in trace["customdata"]]
        assert tails == [row[-2:] for row in plain["customdata"]]
        assert sorted(flag for flag, _ in tails)[-4:] == [0, 1, 1, 1], "three volumes"
        assert {volume for _, volume in tails} <= {1, 2, 3}

    @pytest.mark.parametrize(
        "by_link, by_page",
        [
            ("points by link", "points"),
            ("landscape points by link", "landscape points"),
        ],
    )
    @pytest.mark.parametrize(
        "axes", [{}, {"x": ""}], ids=["the plot's axes", "an axis left empty"]
    )
    def test_a_plot_asked_for_by_link_is_the_plot_the_page_gets(
        self, by_link, by_page, axes, request
    ):
        """An axis left empty is the plot's own, in a link as in a page's request. (A
        link that left an axis empty was refused.)
        """
        asked = {"color": "znorm", "palette": "Magma", **axes}
        linked = _ask(request, by_link, asked)
        assert linked.status_code == 200
        assert linked.get_json() == _ask(request, by_page, asked).get_json()

    def test_a_landscape_without_sketched_volumes_is_plotted_without_them(
        self, dashboard_workdir_plain_copy, dashboard_experiment
    ):
        """``analyze_landscape_full`` outputs alone: the same plot, with no volumes to
        choose and so nothing for the letters of volumes."""
        run = Path(dashboard_workdir_plain_copy)
        folder = run / f"landscape.{DASHBOARD_ANALYZE_EPOCH}" / "landscape_full"
        folder.mkdir(parents=True)
        n = len(dashboard_experiment.plot_df)
        rows = np.arange(0, n, 4)
        utils.save_pkl(rows, str(folder / "ind.sampled.pkl"))
        utils.save_pkl(dashboard_experiment.z[rows], str(folder / "z.sampled.pkl"))
        columns = np.random.default_rng(0).standard_normal((n, 3))
        utils.save_pkl(columns, str(folder / "vol_pca_all.pkl"))
        try:
            client = dash_app.create_app(workdir=str(run)).test_client()
            reply = client.get("/api/scatter3d_z_landscape_full")
            trace = decode_plotly_figure(reply.get_json())["data"][0]
            assert client.get("/landscape-full-3d").status_code == 200
        finally:
            shutil.rmtree(folder.parent)
        assert (trace["mode"], "text" in trace) == ("markers", False)
        assert [row[0] for row in trace["customdata"]] == list(rows)
        assert trace["x"] == pytest.approx(list(columns[rows, 0]))

    @pytest.mark.parametrize(
        "who, sent, refusal",
        [pytest.param(*row, id=f"{row[0]}: {row[2]}") for row in _REFUSED],
    )
    def test_a_request_the_pages_do_not_make_is_refused_with_its_reason(
        self, who, sent, refusal, request
    ):
        """A page's script reads the reason. (An animation of categories with a colour
        that was no hex colour got Flask's HTML error page.)
        """
        reply = _ask(request, who, sent)
        assert reply.status_code == 400, reply.get_data(as_text=True)[:300]
        assert refusal in reply.get_json()["error"]

    @pytest.mark.parametrize("colour", ["none", "znorm", "labels"])
    def test_the_picture_route_draws_the_plot_for_each_kind_of_colour(
        self, colour, request
    ):
        reply = _ask(request, "picture", {"color": colour})
        assert reply.status_code == 200 and reply.mimetype == "image/png"
        assert Image.open(BytesIO(reply.data)).format == "PNG"

    @pytest.mark.parametrize(
        "timing, shown_for",
        [
            ({"durations_ms": [40, 80]}, [40, 80]),
            ({"duration_ms": 50}, [50, 50]),
            ({}, [100, 100]),
        ],
        ids=["a time per frame", "one time for all", "no time given"],
    )
    def test_captured_frames_are_assembled_into_an_animation(
        self, timing, shown_for, request
    ):
        """Frames arrive as base64 PNG, with or without the prefix of a data URL."""
        frames = [png_b64_rgb(rgb=(10, 20, 30)), _DATA_URL + png_b64_rgb(rgb=(9, 9, 9))]
        reply = _ask(request, "frames", {"frames": frames, **timing})
        assert reply.status_code == 200, reply.get_data(as_text=True)
        gif = Image.open(BytesIO(base64.b64decode(reply.get_json()["gif_b64"])))
        played = []
        for frame in range(gif.n_frames):
            gif.seek(frame)
            played.append(gif.info["duration"])
        assert (gif.format, gif.size, played) == ("GIF", (8, 8), shown_for)

    @pytest.mark.parametrize(
        "who, categories",
        [
            ("categories", ["1", "2", "3"]),
            ("categories", ["2"]),
            ("landscape categories", ["1", "2"]),
        ],
    )
    def test_an_animation_of_categories_has_one_picture_for_each(
        self, who, categories, request
    ):
        sent = {
            "color": "labels",
            "discrete_keys": categories,
            "discrete_label_colors": {categories[0]: "#123456"},
            "frame_duration_ms": 500,
        }
        reply = _ask(request, who, sent)
        assert reply.status_code == 200, reply.get_data(as_text=True)[:300]
        gif = Image.open(BytesIO(base64.b64decode(reply.get_json()["gif_b64"])))
        assert (gif.format, gif.n_frames) == ("GIF", len(categories))


def _landscape_run(dashboard_workdir: str, folder: Path, *, sketched=True) -> Path:
    """The fixture run as a folder of links, with a latent file of its own, a second
    analysed epoch to choose, and a landscape of its own: the outputs of
    ``analyze_landscape_full`` (each file the 3-D landscape reads of them) and, when
    ``sketched``, the sketch of ``analyze_landscape``, three volumes whose own
    particles are rows 0, 1 and 2.
    """
    epoch = DASHBOARD_ANALYZE_EPOCH
    run = dashboard_linked_run(
        dashboard_workdir,
        folder,
        own=[f"z.{epoch}.pkl"],
        without=[f"landscape.{epoch}"],
    )
    Path(run, "analyze.1").symlink_to(f"analyze.{epoch}")
    full = Path(_dashboard_write_minimal_landscape_full(run))
    particles = len(utils.load_pkl(str(full / "vol_pca_all.pkl")))
    umap = np.random.default_rng(1).standard_normal((particles, 2))
    utils.save_pkl(umap, str(full / "umap_vol_pca.pkl"))
    (full / "full_clustering").mkdir()
    clusters = np.arange(particles) % 3
    utils.save_pkl(clusters, str(full / "full_clustering" / "cluster_labels.pkl"))

    if sketched:
        _dashboard_write_minimal_landscape_volpca(run)

    return Path(run)


def _landscape_points(client, colour: str) -> dict:
    """The points of the 3-D landscape as its page asks for them, or why it refuses."""
    reply = client.post("/api/scatter3d_z_landscape_full", json={"color": colour})

    if reply.status_code != 200:
        return {"refused": reply.get_json()["error"]}

    return decode_plotly_figure(reply.get_json())["data"][0]


def _written_again(path: str, change):
    """``analyze_landscape`` or ``analyze_landscape_full`` run again: one file of the
    landscape written again in place, its content changed by ``change``.
    """

    def write_again(run: Path, client) -> None:
        file = run / f"landscape.{DASHBOARD_ANALYZE_EPOCH}" / path

        if file.suffix == ".txt":
            np.savetxt(file, change(np.loadtxt(file, dtype=int)), fmt="%d")
        else:
            utils.save_pkl(change(utils.load_pkl(str(file))), str(file))

    return write_again


def _trained_and_loaded_again(run: Path, client) -> None:
    """The run trained again into its folder, which writes ``z.N.pkl`` again in place,
    then loaded again: another epoch chosen, and this one again.
    """
    latents = run / f"z.{DASHBOARD_ANALYZE_EPOCH}.pkl"
    utils.save_pkl(utils.load_pkl(str(latents))[::-1], str(latents))
    for epoch in (1, DASHBOARD_ANALYZE_EPOCH):
        assert client.post("/api/set_epoch", json={"epoch": epoch}).status_code == 200


# What the points of the 3-D landscape are made from, made again while the dashboard
# shows them: the colour that shows it, and how it is made again.
MADE_AGAIN = {
    "ind.sampled.pkl": (
        "none",
        _written_again("landscape_full/ind.sampled.pkl", lambda rows: rows // 2),
    ),
    "z.sampled.pkl, of another width": (
        "none",
        _written_again("landscape_full/z.sampled.pkl", lambda z: z[:, 1:]),
    ),
    "vol_pca_all.pkl": (
        "none",
        _written_again("landscape_full/vol_pca_all.pkl", lambda pcs: -pcs),
    ),
    "umap_vol_pca.pkl": (
        "landscape_vol_UMAP1",
        _written_again("landscape_full/umap_vol_pca.pkl", lambda umap: -umap),
    ),
    "full_clustering/cluster_labels.pkl": (
        "landscape_vol_cluster",
        _written_again(
            "landscape_full/full_clustering/cluster_labels.pkl", lambda c: c + 1
        ),
    ),
    "the sketch's vol_pca_3.pkl": (
        "none",
        _written_again("vol_pca_3.pkl", lambda pcs: pcs[::-1]),
    ),
    "the sketch's centers_ind.txt": (
        "none",
        _written_again("kmeans3/centers_ind.txt", lambda rows: rows + 5),
    ),
    "the run, trained and loaded again": ("znorm", _trained_and_loaded_again),
}


class TestLandscapePointsFollowTheirFiles:
    """``cryodrgn analyze_landscape`` or ``analyze_landscape_full`` runs again on the
    run the 3-D landscape shows, the run is trained again, or a covariate is loaded
    from a file, while the dashboard runs: the next points are made from what there is
    now.
    """

    @pytest.mark.parametrize(
        "colour, make_again", MADE_AGAIN.values(), ids=list(MADE_AGAIN)
    )
    def test_the_points_follow_each_file_they_are_made_from(
        self, dashboard_workdir, tmp_path, colour, make_again
    ):
        run = _landscape_run(dashboard_workdir, tmp_path / "run")
        with dash_app.create_app(workdir=str(run)).test_client() as client:
            before = _landscape_points(client, colour)
            make_again(run, client)
            after = _landscape_points(client, colour)

        afresh = dashboard_linked_run(str(run), tmp_path / "afresh")
        with dash_app.create_app(workdir=afresh).test_client() as client:
            expected = _landscape_points(client, colour)

        if expected == before:
            pytest.fail("A dashboard started afresh plots the same points as before.")

        assert after == expected

    def test_a_sketch_made_after_the_points_has_its_volumes_own_particles_in_the_next(
        self, dashboard_workdir, tmp_path
    ):
        run = _landscape_run(dashboard_workdir, tmp_path / "run", sketched=False)

        def sketched(client) -> dict:
            # The points of a sketched landscape end with whether each is the own
            # particle of a volume, and its nearest volume.
            points = _landscape_points(client, "none")["customdata"]
            rows = {int(point[0]) for point in points}

            return {
                "rows 0 to 2 plotted": sorted(rows & {0, 1, 2}),
                "own particles of volumes": sorted(
                    int(point[0]) for point in points if point[1:2] == [1]
                ),
            }

        with dash_app.create_app(workdir=str(run)).test_client() as client:
            before = sketched(client)
            _dashboard_write_minimal_landscape_volpca(str(run))
            after = sketched(client)

        assert {"before": before, "after": after} == {
            "before": {"rows 0 to 2 plotted": [0], "own particles of volumes": []},
            "after": {
                "rows 0 to 2 plotted": [0, 1, 2],
                "own particles of volumes": [0, 1, 2],
            },
        }

    def test_a_sketch_volume_written_after_the_points_is_named_in_the_next(
        self, dashboard_workdir, tmp_path
    ):
        """``analyze_landscape`` writes the sketch's volumes one by one, and only the
        time of their folder tells which are there: points made before the last one is
        written name no nearest volume.
        """
        run = _landscape_run(dashboard_workdir, tmp_path / "run")
        sketch = run / f"landscape.{DASHBOARD_ANALYZE_EPOCH}" / "kmeans3"
        shutil.move(sketch / "vol_003.mrc", tmp_path / "vol_003.mrc")
        with dash_app.create_app(workdir=str(run)).test_client() as client:
            before = _landscape_points(client, "none")
            shutil.move(tmp_path / "vol_003.mrc", sketch / "vol_003.mrc")
            after = _landscape_points(client, "none")

        afresh = dashboard_linked_run(str(run), tmp_path / "afresh")
        with dash_app.create_app(workdir=afresh).test_client() as client:
            expected = _landscape_points(client, "none")

        if expected == before:
            pytest.fail("A dashboard started afresh plots the same points as before.")

        assert after == expected

    def test_a_covariate_loaded_from_a_file_colours_the_next_points(
        self, dashboard_workdir, tmp_path
    ):
        run = _landscape_run(dashboard_workdir, tmp_path / "run")
        particles = len(utils.load_pkl(str(run / f"z.{DASHBOARD_ANALYZE_EPOCH}.pkl")))
        values = np.linspace(0.0, 1.0, particles)
        utils.save_pkl(values, str(run / "tilt.pkl"))
        with dash_app.create_app(workdir=str(run)).test_client() as client:
            _landscape_points(client, "none")
            loaded = client.post(
                "/api/load_covariate_pkl", json={"path": str(run / "tilt.pkl")}
            )
            coloured = _landscape_points(client, "tilt")

        assert (loaded.status_code, "refused" in coloured) == (200, False), coloured
        points = coloured["customdata"]  # each a row, its value, and its volume's
        rows = [int(point[0]) for point in points]
        assert [point[1] for point in points] == pytest.approx(list(values[rows]))


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("palette", ["Viridis", "Magma"])
def test_each_value_gets_the_colour_plotly_gives_it(palette):
    """Markers are coloured point by point on the server, so that the letters the page
    lays over the plot can match them. A value beyond the limits takes the colour of
    the limit; a missing one is grey."""
    values = np.array([0.0, 0.5, 1.0, np.nan, -0.2, 1.2])
    at = [0.0, 0.5, 1.0, None, 0.0, 1.0]
    assert numeric_array_to_plotly_hex(values, palette, vmin=0.0, vmax=1.0) == [
        "#9ca3af"
        if t is None
        else plotly_color_to_hex(sample_colorscale(palette, [t])[0])
        for t in at
    ]


def test_a_thinned_landscape_keeps_the_own_particle_of_every_volume():
    """A table beyond the point limit is thinned at random; a volume's letter is drawn
    on its own particle, which must therefore stay."""
    own = np.zeros(200, dtype=np.int64)
    own[[5, 42]] = 1
    table = pd.DataFrame({VOL_LANDSCAPE_IS_SKETCH_CENTROID: own})
    thinned, rows = _subsample_preserving_sketch_centroids(table, 20, seed=1)
    assert len(thinned) == 20 and {5, 42} <= set(rows)
    assert int(thinned[VOL_LANDSCAPE_IS_SKETCH_CENTROID].sum()) == 2


# A stand-in for a Plotly graph div holding one scatter3d scene, and a ``Plotly`` whose
# ``relayout`` / ``update`` record what they are asked to change and apply it to the
# stand-in. The scene keeps its limits the way Plotly's does: in scaled units next to
# the scale, independently of what the layout says.
_FAKE_SCENE_JS = r"""
window.fakeCamera = function (eyeX) {
  return { eye: { x: eyeX, y: 1.25, z: 1.25 }, up: { x: 0, y: 0, z: 1 }, center: { x: 0, y: 0, z: 0 } };
};
window.makeFakeScene = function (opts) {
  opts = opts || {};
  var gd = document.createElement("div");
  document.body.appendChild(gd);
  var shown = [[-2, 2], [-3, 3], [-4, 4]];
  var scale = [0.25, 0.5, 0.125];
  var glCamera = window.fakeCamera(1.25);
  var scene = {
    getCamera: function () { return JSON.parse(JSON.stringify(glCamera)); },
    glplot: {
      contextLost: !!opts.contextLost,
      bounds: [
        shown.map(function (r, i) { return r[0] * scale[i]; }),
        shown.map(function (r, i) { return r[1] * scale[i]; })
      ]
    },
    dataScale: scale
  };
  function axis(i) {
    return opts.autoranged
      ? { range: [-1, 6], autorange: true }
      : { range: shown[i].slice(), autorange: false };
  }
  gd._fullLayout = {
    scene: {
      camera: window.fakeCamera(1.25), dragmode: "orbit",
      xaxis: axis(0), yaxis: axis(1), zaxis: axis(2), _scene: scene
    }
  };
  gd.layout = {
    scene: opts.autoranged
      ? { xaxis: {}, yaxis: {}, zaxis: {} }
      : { xaxis: axis(0), yaxis: axis(1), zaxis: axis(2) }
  };
  gd.shown = shown;
  /* What a drag (or Plotly resetting the view) does: the camera on screen moves. */
  gd.moveCameraOnScreen = function (eyeX) { glCamera = window.fakeCamera(eyeX); };
  gd.setCameraEverywhere = function (camera) {
    glCamera = JSON.parse(JSON.stringify(camera));
    gd._fullLayout.scene.camera = JSON.parse(JSON.stringify(camera));
    gd.layout.scene.camera = JSON.parse(JSON.stringify(camera));
  };
  return gd;
};
window.plotlyCalls = [];
window.Plotly = {
  relayout: function (gd, patch) {
    window.plotlyCalls.push({ fn: "relayout", keys: Object.keys(patch).sort() });
    if (patch["scene.camera"]) gd.setCameraEverywhere(patch["scene.camera"]);
    ["xaxis", "yaxis", "zaxis"].forEach(function (ax) {
      var r = patch["scene." + ax + ".range"];
      if (!r) return;
      gd._fullLayout.scene[ax] = { range: r.slice(), autorange: false };
      gd.layout.scene[ax] = { range: r.slice(), autorange: false };
    });
    if (patch["scene.dragmode"]) gd._fullLayout.scene.dragmode = patch["scene.dragmode"];
    return Promise.resolve(gd);
  },
  update: function (gd, data, layout) {
    window.plotlyCalls.push({ fn: "update", keys: Object.keys(layout).sort() });
    return Promise.resolve(gd);
  }
};
window.press = function (gd) { gd.dispatchEvent(new PointerEvent("pointerdown", { bubbles: true })); };
window.release = function (gd) { gd.dispatchEvent(new PointerEvent("pointerup", { bubbles: true })); };
window.eyeOnScreen = function (gd) { return gd._fullLayout.scene._scene.getCamera().eye.x; };
"""

_CAMERA_ONLY = [{"fn": "relayout", "keys": ["scene.camera"]}]
_ALL_LIMITS = [
    {
        "fn": "relayout",
        "keys": sorted(
            f"scene.{axis}axis.{part}"
            for axis in "xyz"
            for part in ("autorange", "range")
        ),
    }
]

# One row per rule: what happens in the scene, and what the module must then do. ``P`` is
# ``CryoPlotlyScatter3dScene``; the Plotly calls it made are in ``plotlyCalls``.
_VIEW_PINNING_RULES = [
    pytest.param(
        """async () => {
          var gd = makeFakeScene(), snap = P.snapshot(gd);
          await P.restore(gd, snap);
          await P.restoreCameraOnly(gd, snap);
          await P.relayoutSceneIfNeeded(gd, P.disableSceneSelectionRelayoutPatch());
          return plotlyCalls;
        }""",
        [],
        id="restoring the view that is on screen asks nothing of Plotly",
    ),
    pytest.param(
        """async () => {
          var gd = makeFakeScene(), snap = P.snapshot(gd);
          gd.setCameraEverywhere(fakeCamera(2.5));
          await P.restore(gd, snap);
          return { calls: plotlyCalls, eye: eyeOnScreen(gd) };
        }""",
        {"calls": _CAMERA_ONLY, "eye": 1.25},
        id="a camera Plotly reset is put back without touching the limits",
    ),
    pytest.param(
        """async () => {
          var gd = makeFakeScene();
          gd._fullLayout.scene.dragmode = "turntable";
          await P.relayoutSceneIfNeeded(gd, P.disableSceneSelectionRelayoutPatch());
          return plotlyCalls;
        }""",
        [{"fn": "relayout", "keys": ["scene.dragmode", "selections"]}],
        id="a drag mode other than orbit is reset",
    ),
    pytest.param(
        """() => {
          var s = P.snapshot(makeFakeScene({ autoranged: true }));
          return { x: s.xrange, y: s.yrange, z: s.zrange };
        }""",
        {"x": [-2, 2], "y": [-3, 3], "z": [-4, 4]},
        id="a snapshot reads autoranged limits from the scene, not the placeholder",
    ),
    pytest.param(
        """() => {
          var gd = makeFakeScene({ autoranged: true });
          var first = P.pinAutorangedSceneAxes(gd), again = P.pinAutorangedSceneAxes(gd);
          return { first: first, again: again, calls: plotlyCalls.length,
                   page: gd.layout.scene.yaxis, computed: gd._fullLayout.scene.yaxis };
        }""",
        {
            "first": ["xaxis", "yaxis", "zaxis"],
            "again": [],
            "calls": 0,
            "page": {"range": [-3, 3], "autorange": False},
            "computed": {"range": [-3, 3], "autorange": False},
        },
        id="autoranged axes are fixed to the shown limits once, without a Plotly call",
    ),
    pytest.param(
        """async () => {
          var gd = makeFakeScene({ autoranged: true });
          await P.restore(gd, P.snapshot(gd));
          return plotlyCalls;
        }""",
        _ALL_LIMITS,
        id="a restore still fixes axes that only autoranged to the pinned limits",
    ),
    pytest.param(
        """async () => {
          var gd = makeFakeScene();
          P.trackUserInput(gd);
          var snap = P.snapshot(gd);
          press(gd);
          gd.moveCameraOnScreen(2.0);
          await P.restore(gd, snap);
          await P.restoreCameraOnly(gd, snap);
          return { calls: plotlyCalls, dragging: P.userIsDragging(gd) };
        }""",
        {"calls": [], "dragging": True},
        id="nothing is restored while the user is dragging",
    ),
    pytest.param(
        """async () => {
          var gd = makeFakeScene();
          P.trackUserInput(gd);
          var before = P.snapshot(gd);
          press(gd);
          gd.moveCameraOnScreen(2.0);
          release(gd);
          await P.restore(gd, before);
          await P.restoreCameraOnly(gd, before);
          var after = P.snapshot(gd);
          return { calls: plotlyCalls, stale_before: P.snapIsStale(gd, before),
                   stale_after: P.snapIsStale(gd, after), eye: after.camera.eye.x };
        }""",
        {"calls": [], "stale_before": True, "stale_after": False, "eye": 2.0},
        id="a view pinned before an orbit is not applied after it",
    ),
    pytest.param(
        """async () => {
          var gd = makeFakeScene();
          P.trackUserInput(gd);
          var snap = P.snapshot(gd);
          press(gd); release(gd);
          press(gd); release(gd);
          gd.setCameraEverywhere(fakeCamera(3.0));
          await P.restoreCameraOnly(gd, snap);
          return { stale: P.snapIsStale(gd, snap), calls: plotlyCalls, eye: eyeOnScreen(gd) };
        }""",
        {"stale": False, "calls": _CAMERA_ONLY, "eye": 1.25},
        id="a double click is no orbit: the camera Plotly resets for it is put back",
    ),
    pytest.param(
        """() => new Promise(function (resolve) {
          var gd = makeFakeScene();
          P.trackUserInput(gd);
          P.scheduleEnforceCamera(gd, P.snapshot(gd), function () {
            resolve({ calls: plotlyCalls, eye: eyeOnScreen(gd) });
          });
          press(gd);
          gd.moveCameraOnScreen(2.0);
          release(gd);
        })""",
        {"calls": [], "eye": 2.0},
        id="a sequence of restores gives up once the user orbits",
    ),
    pytest.param(
        """() => {
          var gd = makeFakeScene({ autoranged: true, contextLost: true });
          var snap = P.snapshot(gd);
          return { pinned: P.pinAutorangedSceneAxes(gd), x: snap.xrange || null,
                   camera: P.snapHasCamera(snap), page: gd.layout.scene.xaxis };
        }""",
        {"pinned": [], "x": None, "camera": True, "page": {}},
        id="a scene that lost its WebGL context is neither read nor pinned",
    ),
    pytest.param(
        """() => {
          var only = P.cameraOnlySnap(P.snapshot(makeFakeScene()));
          return { keys: Object.keys(only).sort(), limits: P.snapHasAxisRanges(only) };
        }""",
        {"keys": ["_orbitGen", "camera"], "limits": False},
        id="a view carried over to other axes brings no limits along",
    ),
]


@pytest.mark.jsunit
@pytest.mark.parametrize("scenario, expected", _VIEW_PINNING_RULES)
def test_view_pinning_rule(dashboard_js, scenario, expected):
    """``plotly_scatter3d_scene.js``: re-applying a pinned view costs nothing when the
    scene already shows it, and never fights the user's own orbit.

    A relayout of ``scene.*axis.range`` or ``scene.dragmode`` makes Plotly rebuild the
    whole scene, and the pages re-apply the same view a dozen times after each redraw.
    """
    js = dashboard_js.load("plotly_array_utils.js", "plotly_scatter3d_scene.js")
    js.define(_FAKE_SCENE_JS + "window.P = window.CryoPlotlyScatter3dScene;")
    assert js.evaluate(scenario) == expected
