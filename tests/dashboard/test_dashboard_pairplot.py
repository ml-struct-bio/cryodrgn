"""The pair plot: every pair of latent dimensions in one grid, drawn by the server as a PNG.

The journeys run on a private copy of the fixture run (they save files and load covariates
into it) and compare the grid on screen with the grid the server renders for the controls
on screen. What the server draws into a grid is pinned by the tables at the end.
"""

from __future__ import annotations

import os
import uuid
from pathlib import Path

import matplotlib
import numpy as np
import pytest

from cryodrgn import utils
from cryodrgn.dashboard import plots_pair_grid
from cryodrgn.dashboard.experiment_store import EXPERIMENT_STORE
from cryodrgn.dashboard.plots_pair_grid import (
    _add_points_image,
    _composite_points,
    _marker_footprint,
    _panel_pixels,
    pair_grid_png,
    pair_grid_skeleton_placeholder_layout,
)
from cryodrgn.dashboard.route_helpers import discrete_color_columns_for_exp
from tests.dashboard.browser_support import HeldReplies
from tests.dashboard.interface_pages.pairplot import PairPlotPage, png_digest

pytestmark = pytest.mark.dashboard

PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


@pytest.fixture
def pair(browser_page, dashboard_plain_live_url) -> PairPlotPage:
    """The pair plot of the private run, open and drawn, on a page of its own."""
    return PairPlotPage(browser_page, dashboard_plain_live_url).open()


@pytest.fixture
def private_run(dashboard_workdir_plain_copy):
    """The run as the journeys' server holds it, with the covariates loaded so far: it
    keeps a run for the folder it was started in, the tests' own.
    """
    folder, store = dashboard_workdir_plain_copy, EXPERIMENT_STORE
    epoch = max(store.epochs_for_workdir(folder))

    return store.get_experiment(folder, epoch, -1, start_folder=os.getcwd())


def colour_menu(run) -> list[str]:
    """What the page offers as colours: the latent dimensions are the grid's own axes."""
    latent = {f"z{i}" for i in range(run.z.shape[1])}
    return [column for column in run.color_covariate_columns if column not in latent]


@pytest.fixture
def analysis_folder(private_run) -> Path:
    """Where the private run keeps its analysis: saved grids go there."""
    return Path(private_run.workdir) / f"analyze.{private_run.epoch}"


@pytest.fixture
def covariates(analysis_folder, private_run) -> dict[str, str]:
    """Three files a user might offer as covariates, named for this test alone."""
    particles = len(private_run.plot_df)
    tag = uuid.uuid4().hex[:6]
    files = {
        "depth": np.linspace(0.0, 1.0, particles),
        "too_short": np.arange(3.0),
        "groups": np.array([f"g{i % 12:02d}" for i in range(particles)], dtype=object),
    }
    for name, values in files.items():
        utils.save_pkl(values, str(analysis_folder / f"{name}_{tag}.pkl"))
    return {name: f"{name}_{tag}" for name in files}


# ---------------------------------------------------------------------------
# Journeys
# ---------------------------------------------------------------------------


class TestPairPlotChoices:
    """A user changes what the grid shows, one control at a time."""

    def test_every_choice_redraws_the_grid_as_the_server_draws_it(
        self, pair, private_run
    ):
        steps = [
            pair.state(),
            pair.after(pair.choose_upper, "hex"),
            pair.after(pair.choose_colour, "znorm"),
            pair.after(pair.choose_palette, "Oranges"),
            pair.after(pair.choose_diagonal, "pc"),
        ]
        shown = [(s["colour"], s["diagonal"], s["upper"], s["palette"]) for s in steps]
        assert shown == [
            ("labels", "umap", "scatter", "Viridis"),
            ("labels", "umap", "hex", "Viridis"),
            ("znorm", "umap", "hex", "Viridis"),
            ("znorm", "umap", "hex", "Oranges"),
            ("znorm", "pc", "hex", "Oranges"),
        ]
        assert [s["legend"] for s in steps] == ["discrete"] * 2 + ["continuous"] * 3
        assert [s["image"] for s in steps] == [pair.server_image(s) for s in steps]
        assert len({s["image"] for s in steps}) == len(
            steps
        ), "a choice changed nothing"
        sizes = private_run.plot_df["labels"].value_counts().sort_index()
        assert [c["count"] for c in steps[0]["categories"]] == [
            f"{n} pts" for n in sizes
        ]
        assert steps[0]["colours"] == ["none", *colour_menu(private_run)]

        nothing = pair.after(pair.choose_colour, "none")
        assert (nothing["image"], nothing["status"], nothing["legend"]) == (
            None,
            "Pick a color covariate.",
            "heading only",
        )

    def test_legend_switches_keep_and_drop_categories_in_every_panel(
        self, pair, browser_problems
    ):
        browser_problems.allow(r"HTTP 400 POST /api/pairplot")  # nothing left to draw
        keys = [category["key"] for category in pair.state()["categories"]]
        steps = {
            "all": pair.state(),
            "one off": pair.after(pair.toggle_category, keys[1]),
            "one alone": pair.after(pair.keep_only_category, keys[2]),
            "none": pair.after(pair.toggle_category, keys[2]),
            "another alone": pair.after(pair.keep_only_category, keys[0]),
            "all but that one": pair.after(pair.invert_categories),
            "all again": pair.after(pair.toggle_category, keys[0]),
            "one in red": pair.after(pair.recolour_category, keys[0], "#ff0000"),
        }
        switched_on = {
            step: [
                category["key"] for category in state["categories"] if category["on"]
            ]
            for step, state in steps.items()
        }
        assert switched_on == {
            "all": keys,
            "one off": keys[:1] + keys[2:],
            "one alone": [keys[2]],
            "none": [],
            "another alone": [keys[0]],
            "all but that one": keys[1:],
            "all again": keys,
            "one in red": keys,
        }
        nothing = steps.pop("none")  # refused: the grid stays, and the page says why
        assert (nothing["image"], nothing["status"]) == (
            steps["one alone"]["image"],
            "No particles match the current colour covariate filter.",
        )
        red = {"discrete_label_colors": {keys[0]: "#ff0000"}}
        assert {step: state["image"] for step, state in steps.items()} == {
            step: pair.server_image(state, **(red if step == "one in red" else {}))
            for step, state in steps.items()
        }
        assert steps["all again"]["image"] == steps["all"]["image"]
        assert len({state["image"] for state in steps.values()}) == len(steps) - 1
        assert {state["status"] for state in steps.values()} == {""}

    def test_a_click_or_a_drag_on_the_histogram_keeps_a_range_of_values(self, pair):
        """``kept`` is what the legend says is kept; the filter is what the page asked
        the server to draw with."""
        pair.choose_colour("znorm")
        steps = {
            "all": pair.state(),
            "above the value clicked": pair.after(pair.click_histogram, 0.5),
            "below it": pair.after(pair.tick_histogram_box, True),
            "above it again": pair.after(pair.tick_histogram_box, False),
            "between two values": pair.after(pair.drag_histogram, 0.3, 0.6),
            # the box now reads "Invert range selection"
            "outside them": pair.after(pair.tick_histogram_box, True),
        }
        # one request for a grid per step after the first
        filters = dict(
            zip(steps, [None] + [a["color_filter"] for a in pair.asked[-5:]])
        )
        level = filters["below it"]["level"]
        low, high = (
            filters["between two values"][k] for k in ("range_min", "range_max")
        )
        between = {"kind": "range", "range_min": low, "range_max": high}

        def said(value: float) -> str:
            return f"{round(value, 3):g}"

        assert {
            step: (state["kept"], filters[step]) for step, state in steps.items()
        } == {
            "all": ("", None),
            "above the value clicked": (
                f"Threshold: ≥ {said(level)}",
                {"kind": "threshold", "level": level, "use_max": False},
            ),
            "below it": (
                f"Threshold: ≤ {said(level)}",
                {"kind": "threshold", "level": level, "use_max": True},
            ),
            "above it again": (
                f"Threshold: ≥ {said(level)}",
                {"kind": "threshold", "level": level, "use_max": False},
            ),
            "between two values": (
                f"Range: {said(low)} <= znorm <= {said(high)}",
                {**between, "invert_range": False},
            ),
            "outside them": (
                f"Outside {said(low)} <= znorm <= {said(high)}",
                {**between, "invert_range": True},
            ),
        }
        legend = pair.server_reply("/api/covariate_legend_context", {"column": "znorm"})
        assert min(legend["values"]) < low < level < high < max(legend["values"])
        assert {step: state["image"] for step, state in steps.items()} == {
            step: pair.server_image(state, color_filter=filters[step])
            for step, state in steps.items()
        }
        assert (
            steps["above it again"]["image"]
            == steps["above the value clicked"]["image"]
        )
        assert len({state["image"] for state in steps.values()}) == len(steps) - 1


class TestPairPlotFiles:
    """A user saves the grid, and loads a covariate from a file on the server."""

    def test_save_writes_the_grid_on_screen_under_the_name_typed(
        self, pair, analysis_folder
    ):
        pair.choose_upper("hex")
        asked = pair.save_png("my grid")
        saved = pair.state()
        written = analysis_folder / "my grid.png"
        files = sorted(os.listdir(analysis_folder))
        cancelled = pair.save_png(None)
        pair.choose_colour("none")
        unasked = pair.save_png("never written")
        assert (asked, cancelled, unasked) == (
            f"PNG filename (saved under: {analysis_folder})",
            asked,
            "",
        )
        assert saved["status"] == f"Saved PNG to {written}"
        assert png_digest(written.read_bytes()) == saved["image"]
        assert sorted(os.listdir(analysis_folder)) == files
        assert pair.state()["status"] == "Pick a color covariate before saving."

    def test_a_covariate_file_becomes_the_colour_of_the_grid(
        self, pair, analysis_folder, covariates, browser_problems
    ):
        browser_problems.allow(r"HTTP 400 POST /api/load_covariate_pkl")
        before = pair.state()
        pair.open_covariate_dialog()
        listed = pair.state()["file_dialog"]
        pair.close_dialog()
        closed = pair.state()["file_dialog"]
        pair.open_covariate_dialog()
        pair.go_up()
        above = pair.state()["file_dialog"]["folder"]
        pair.open_folder(analysis_folder.name)
        pair.pick_file(f"{covariates['too_short']}.pkl")
        refused = pair.state()
        pair.pick_file(f"{covariates['depth']}.pkl")
        loaded = pair.state()
        pair.choose_colour("labels")
        pair.choose_colour(covariates["depth"])
        chosen_again = pair.state()
        mismatch = (
            "Covariate length 3 does not match particle count 100 (plot_df row count)."
        )
        assert (listed["folder"], closed, above) == (
            str(analysis_folder),
            None,
            str(analysis_folder.parent),
        )
        assert {f"{name}.pkl" for name in covariates.values()} <= set(listed["entries"])
        assert (refused["file_dialog"]["says"], refused["status"]) == (
            mismatch,
            mismatch,
        )
        assert (refused["colour"], refused["image"]) == (
            before["colour"],
            before["image"],
        )
        assert (loaded["file_dialog"], loaded["colour"], loaded["legend"]) == (
            None,
            covariates["depth"],
            "continuous",
        )
        assert loaded["colours"] == before["colours"] + [covariates["depth"]]
        assert loaded["image"] == pair.server_image(loaded) != before["image"]
        assert chosen_again == loaded


class TestPairPlotRepliesOutOfOrder:
    """A reply for settings the user has left behind must not reach the screen."""

    def test_going_back_to_the_grid_on_screen_drops_the_request_in_flight(self, pair):
        """Hex, then straight back to Scatter: the hex grid used to land under the Scatter
        button, because going back to the grid on screen sent no request."""
        before = pair.state()
        with HeldReplies(pair.page, "**/api/pairplot") as held:
            pair.choose_upper("hex", wait=False)
            held.wait_for(1)
            pair.choose_upper("scatter", wait=False)
            held.release()
            pair.wait_at_rest()
        assert pair.state() == before

    def test_the_last_of_two_choices_is_drawn_when_its_reply_comes_first(self, pair):
        with HeldReplies(pair.page, "**/api/pairplot") as held:
            pair.choose_upper("hex", wait=False)
            held.wait_for(1)
            pair.choose_diagonal("pc", wait=False)
            held.wait_for(2)
            held.release(1)
            pair.wait_for_grid()
            held.release(0)
            pair.wait_at_rest()
        state = pair.state()
        assert (state["upper"], state["diagonal"]) == ("hex", "pc")
        assert state["image"] == pair.server_image(state)

    def test_a_late_legend_for_the_previous_colour_is_not_shown(self, pair):
        pair.choose_colour("UMAP1")
        with HeldReplies(
            pair.page,
            "**/api/covariate_legend_context",
            lambda request: '"labels"' in (request.post_data or ""),
        ) as held:
            pair.choose_colour("labels", wait=False)
            held.wait_for(1)
            pair.choose_colour("znorm")
            held.release()
            pair.wait_at_rest()
        state = pair.state()
        assert (state["colour"], state["legend"]) == ("znorm", "continuous")
        assert state["image"] == pair.server_image({**state, "categories": []})


_FIRST_MENU_SECTION_ONLY_JS = """() => {
  var card = document.getElementById('pair-controls-card');
  Array.from(card.children).filter(function (k) { return k.tagName === 'FIELDSET'; })
    .slice(1).forEach(function (k) { k.style.display = 'none'; });
  window.dispatchEvent(new Event('resize'));
}"""
_TEXT_ABOVE_THE_MENU_SHORTER_JS = """() => {
  var text = document.getElementById('pair-controls-card').previousElementSibling;
  text.style.height = (text.getBoundingClientRect().height - 9) + 'px';
  text.style.overflow = 'hidden';
}"""
_HEADER_SHORTER_JS = """() => {
  var header = document.querySelector('header.nav');
  header.style.height = (header.getBoundingClientRect().height - 9) + 'px';
  header.style.overflow = 'hidden';
}"""
_A_WEB_FONT_ASKED_FOR_AND_A_NOTICE_ABOVE_THE_PAGE_JS = """() => {
  var font = new FontFace('Late', 'url(/a-late-web-font.ttf)');
  document.fonts.add(font);
  font.load();
  var notice = document.createElement('div');
  notice.style.height = '9px';
  document.querySelector('main').before(notice);
}"""


# A window high enough for the legend's share of it (what is left with the same gap under
# the legend as above it) to hold five categories whatever font the machine has in the
# place of the web fonts. In a wider one the text above the menu takes more lines (47 px
# more in DejaVu Sans than in Barlow), and at the usual height the legend then needs more
# than its share and grows below it, as it is meant to.
HIGH_WINDOW = (1400, 1100)


def _answer_with_a_font(route) -> bool:
    """Answer a request with a font file: one that matplotlib brings along."""
    font = Path(matplotlib.get_data_path(), "fonts", "ttf", "DejaVuSans.ttf")
    route.fulfill(content_type="font/ttf", body=font.read_bytes())

    return True


class TestPairPlotLegendLayout:
    """The legend beside the grid is as tall as the screen allows."""

    def test_a_discrete_legend_lines_up_with_the_menu_and_shows_every_category(
        self, pair, covariates
    ):
        """Five k-means classes, then twelve groups from a file: more than the legend's
        first height holds, so it grows until all are on screen."""
        five = pair.legend_box()
        pair.open_covariate_dialog()
        pair.pick_file(f"{covariates['groups']}.pkl")
        twelve = pair.legend_box()
        assert five["page_scrolled"] == 0
        assert abs(five["top"] - five["menu_top"]) <= 2
        assert abs(five["gap_below"] - five["menu_top"]) <= 2
        assert [
            (box["cells"], box["cells_outside"], box["cells_scroll"])
            for box in (five, twelve)
        ] == [(5, 0, False), (12, 0, False)]

    def test_the_legend_moves_with_the_menu_when_the_text_above_it_rewraps(self, pair):
        """A side column no taller than the grid's, so its row keeps its height: the
        text above the menu re-wraps shorter (as when the web font arrives) and the
        menu moves up, and the discrete legend beside it with it."""
        pair.page.evaluate(_FIRST_MENU_SECTION_ONLY_JS)
        pair.wait_at_rest()
        before = pair.legend_box()
        pair.page.evaluate(_TEXT_ABOVE_THE_MENU_SHORTER_JS)
        pair.wait_at_rest()
        after = pair.legend_box()
        assert abs(before["top"] - before["menu_top"]) <= 2
        assert before["menu_top"] - after["menu_top"] > 5
        assert abs(after["top"] - after["menu_top"]) <= 2

    def test_the_legend_moves_with_the_menu_when_the_header_changes_height(self, pair):
        """The header is above the whole row. When its text re-wraps shorter (as when
        the bold web font arrives) the row moves up and nothing in it changes size."""
        before = pair.legend_box()
        pair.page.evaluate(_HEADER_SHORTER_JS)
        pair.wait_at_rest()
        after = pair.legend_box()
        assert before["menu_top"] - after["menu_top"] > 5
        assert abs(after["top"] - after["menu_top"]) <= 2
        assert abs(after["gap_below"] - after["menu_top"]) <= 2

    def test_the_legend_is_beside_the_menu_again_once_a_late_web_font_is_in(
        self, browser_page, dashboard_plain_live_url
    ):
        """A web font that arrives late re-wraps text wherever it is used, also where
        the page watches nothing: a notice above the page's content stands for that
        here, and has moved the menu down. A font's arrival is the page's cue to put
        the legend where the menu now is. The page's own fonts are refused, so that
        the late one is the only font on its way: the page is then in a font of the
        machine's, so it is opened in a window that is high enough in any of those."""
        browser_page.route("https://fonts.g*.com/**", lambda route: route.abort())
        pair = PairPlotPage(browser_page, dashboard_plain_live_url)
        pair.resize_window(*HIGH_WINDOW)
        pair.open()
        before = pair.legend_box()
        with HeldReplies(
            pair.page, "**/a-late-web-font.ttf", answer=_answer_with_a_font
        ) as held:
            pair.page.evaluate(_A_WEB_FONT_ASKED_FOR_AND_A_NOTICE_ABOVE_THE_PAGE_JS)
            held.wait_for(1)
        after = pair.legend_box()
        assert after["menu_top"] - before["menu_top"] > 5
        assert abs(after["top"] - after["menu_top"]) <= 2
        assert abs(after["gap_below"] - after["menu_top"]) <= 2

    def test_a_continuous_legend_fills_the_screen_above_its_controls(self, pair):
        pair.choose_colour("znorm")
        box = pair.legend_box()
        assert abs(box["top"] - box["row_top"]) <= 2
        assert box["menu_top"] - box["top"] > 24
        assert box["gap_below"] <= 16
        assert box["histogram_height"] > 160
        assert 0 <= box["histogram_to_controls"] <= 24

    def test_the_open_palette_menu_is_not_covered_by_the_histogram(self, pair):
        pair.choose_colour("znorm")
        pair.open_palette_menu()
        assert pair.state()["covered_palettes"] == []


# ---------------------------------------------------------------------------
# Server replies
# ---------------------------------------------------------------------------


class TestPairPlotReplies:
    """What the grid routes answer to requests a page does not normally make."""

    @pytest.mark.parametrize(
        "request_body, refusal",
        [
            ({}, "Choose a color covariate."),
            ({"color_col": "no such column"}, "Invalid color column."),
            (
                {"color_col": "z0"},
                "Latent z columns cannot be used as the color covariate.",
            ),
            (
                {"color_col": "znorm", "diagonal_emb": "tsne"},
                "diagonal_emb must be pc or umap.",
            ),
            (
                {"color_col": "znorm", "upper_style": "kde"},
                "upper_style must be scatter or hex.",
            ),
            (
                {"color_col": "znorm", "color_filter": "znorm > 3"},
                "color_filter must be an object.",
            ),
            (
                {"color_col": "znorm", "color_filter": {"kind": "top ten"}},
                "color_filter kind must be threshold, range, or discrete.",
            ),
            (
                {"color_col": "znorm", "color_filter": {"kind": "threshold"}},
                "Invalid colour threshold level.",
            ),
            (
                {
                    "color_col": "znorm",
                    "color_filter": {"kind": "range", "range_min": 1},
                },
                "Invalid colour range bounds.",
            ),
            (
                {
                    "color_col": "labels",
                    "color_filter": {"kind": "discrete", "keys": "1"},
                },
                "Discrete colour filter requires a keys array.",
            ),
            (
                {
                    "color_col": "labels",
                    "color_filter": {"kind": "discrete", "keys": []},
                },
                "No particles match the current colour covariate filter.",
            ),
        ],
    )
    @pytest.mark.parametrize("route", ["/api/pairplot", "/api/save_pairplot_png"])
    def test_a_request_that_cannot_be_drawn_is_refused_with_the_reason(
        self, flask_client, route, request_body, refusal
    ):
        reply = flask_client.post(route, json=request_body)
        assert (reply.status_code, reply.get_json()) == (400, {"error": refusal})

    def test_every_colour_of_the_menu_draws_a_grid_and_has_a_legend_of_its_kind(
        self, flask_client_no_landscape, private_run
    ):
        client, menu = flask_client_no_landscape, colour_menu(private_run)
        discrete = discrete_color_columns_for_exp(private_run)
        legends = {
            colour: client.post(
                "/api/covariate_legend_context", json={"column": colour}
            ).get_json()["mode"]
            for colour in menu
        }
        grids = {
            colour: client.post("/api/pairplot", json={"color_col": colour}).status_code
            for colour in menu
        }
        assert len(menu) > 10
        assert legends == {
            c: "discrete" if c in discrete else "continuous" for c in menu
        }
        assert grids == dict.fromkeys(menu, 200)

    @pytest.mark.parametrize(
        "typed, written",
        [
            ("../../outside the run", "outside the run.png"),
            ("/tmp/elsewhere.png", "elsewhere.png"),
            ("grid.PNG", "grid.PNG"),
        ],
    )
    def test_a_grid_is_only_ever_saved_into_the_analysis_folder(
        self, flask_client_no_landscape, analysis_folder, typed, written
    ):
        reply = flask_client_no_landscape.post(
            "/api/save_pairplot_png", json={"color_col": "labels", "filename": typed}
        )
        assert (reply.status_code, reply.get_json()) == (
            200,
            {"ok": True, "path": str(analysis_folder / written), "filename": written},
        )
        assert (analysis_folder / written).read_bytes().startswith(PNG_SIGNATURE)

    def test_a_covariate_with_one_value_for_every_particle_is_drawn(
        self, flask_client_no_landscape, private_run, analysis_folder
    ):
        name = f"flat_{uuid.uuid4().hex[:6]}"
        utils.save_pkl(
            np.full(len(private_run.plot_df), 2.5), str(analysis_folder / f"{name}.pkl")
        )
        client = flask_client_no_landscape
        loaded = client.post(
            "/api/load_covariate_pkl",
            json={"path": str(analysis_folder / f"{name}.pkl")},
        )
        grid = client.post("/api/pairplot", json={"color_col": name})
        assert (loaded.status_code, loaded.get_json()["columns"]) == (200, [name])
        assert (grid.status_code, len(grid.get_json()["cells"])) == (
            200,
            private_run.z.shape[1] ** 2,
        )

    def test_switching_back_and_saving_reuse_the_grid(
        self, flask_client_no_landscape, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        renders = []
        real = plots_pair_grid.pair_grid_png
        monkeypatch.setattr(
            plots_pair_grid,
            "pair_grid_png",
            lambda *a, **k: renders.append(k.get("upper_style")) or real(*a, **k),
        )
        monkeypatch.setattr(
            plots_pair_grid,
            "_PAIR_GRID_CACHE",
            type(plots_pair_grid._PAIR_GRID_CACHE)(),
        )
        client = flask_client_no_landscape
        body = {"color_col": "znorm", "diagonal_emb": "pc", "upper_style": "scatter"}
        first = client.post("/api/pairplot", json=body).get_json()
        client.post("/api/pairplot", json={**body, "upper_style": "hex"})
        again = client.post("/api/pairplot", json=body).get_json()
        assert again["png_b64"] == first["png_b64"]
        saved = client.post(
            "/api/save_pairplot_png", json={**body, "filename": "reused.png"}
        )
        assert saved.status_code == 200
        assert renders == ["scatter", "hex"], "the scatter grid was rendered once"


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------


class TestPairGridPointRaster:
    """Pair-grid points are composited into images instead of drawn as 64 scatters.

    That took a grid of 84k points from 10.6 s to 3.4 s (1.6 s on 4 threads). The
    images must look like Matplotlib's scatter: same marker size and opacity, drawn in
    the same order.
    """

    @staticmethod
    def _render(mode: str, x, y, rgb, size: float, alpha: float) -> np.ndarray:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        # No pyplot and an explicit facecolor: this module's live server may still be
        # drawing a pair grid on its own thread, and rcParams are process-wide.
        fig = Figure(figsize=(2.5, 2.5), dpi=100, facecolor="white")
        FigureCanvasAgg(fig)
        ax = fig.add_axes((0, 0, 1, 1))
        ax.set_xlim(-3, 3)
        ax.set_ylim(-3, 3)
        ax.set_axis_off()
        px = _panel_pixels(ax)
        if mode == "raster":
            img = _composite_points(px, x, y, ("rgb", rgb), alpha, size, 100)
            _add_points_image(ax, px, img)
        else:
            # Matplotlib with every point moved to the centre of its pixel, as the
            # raster places them.
            s = px["bw"] / 6.0
            x = (np.floor(px["bx0"] + (x + 3) * s) + 0.5 - px["bx0"]) / s - 3
            y = (np.floor(px["by0"] + (y + 3) * s) + 0.5 - px["by0"]) / s - 3
            ax.scatter(x, y, c=rgb, s=size, alpha=alpha, linewidths=0)
        fig.canvas.draw()
        image = np.asarray(fig.canvas.buffer_rgba())[..., :3].astype(int)
        return image

    @pytest.mark.parametrize(
        "points, size, alpha", [(3000, 6.0, 0.3), (20000, 2.5, 0.2)]
    )
    def test_composites_like_matplotlib(self, points: int, size: float, alpha: float):
        """Same marker area, rim and stacking as ``scatter``; only the snapping of
        points to pixel centres differs (2-4 levels on average against unsnapped
        Matplotlib, the same as unsnapped against snapped Matplotlib)."""
        rng = np.random.default_rng(3)
        x, y = rng.normal(size=points), rng.normal(size=points)
        rgb = rng.random((points, 3))
        mpl = self._render("matplotlib", x, y, rgb, size, alpha)
        raster = self._render("raster", x, y, rgb, size, alpha)
        diff = np.abs(mpl - raster)
        assert diff.mean() < 1.0
        assert np.percentile(diff, 99) <= 6

    def test_points_drawn_later_are_on_top(self) -> None:
        px = {
            "x0": 0.0, "x1": 10.0, "y0": 0.0, "y1": 10.0,
            "bx0": 0.0, "by0": 0.0, "bw": 10.0, "bh": 10.0,
            "c0": 0, "c1": 10, "r0": 0, "r1": 10,
        }  # fmt: skip
        red, blue = [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]
        x = y = np.array([5.5, 5.5])
        size = 0.36  # at 72 dpi: 0.6 px across, 28% of one pixel
        img = _composite_points(px, x, y, ("rgb", np.array([red, blue])), 0.5, size, 72)
        top = _composite_points(px, x, y, ("rgb", np.array([blue, red])), 0.5, size, 72)
        pixel = img[4, 5]
        assert pixel[3] > 0
        assert pixel[2] > pixel[0], "blue was drawn last"
        assert top[4, 5][0] > top[4, 5][2], "red was drawn last"
        # The palette-index path composites exactly like per-point colours.
        lut = np.array([red, blue])
        indexed = _composite_points(
            px, x, y, ("lut", np.array([0, 1]), lut), 0.5, size, 72
        )
        assert np.allclose(indexed, img)

    @pytest.mark.parametrize("diameter", [0.8, 2.36, 2.64, 6.3])
    def test_marker_footprint_covers_the_marker_area(self, diameter: float) -> None:
        _, _, frac = _marker_footprint(diameter)
        assert frac.sum() == pytest.approx(np.pi * diameter**2 / 4, rel=0.05)

    @pytest.mark.parametrize("colour, upper", [("labels", "scatter"), ("znorm", "hex")])
    def test_threads_do_not_change_the_image(
        self, dashboard_experiment, colour: str, upper: str
    ) -> None:
        """Two renders of one request, on one thread and on four, are the same file,
        and its panels are where the page draws the placeholders before it arrives."""
        kw = dict(lower_color_col=colour, diagonal_emb="pc", upper_style=upper)
        one, cells = pair_grid_png(dashboard_experiment, **kw, workers=1)
        four, _ = pair_grid_png(dashboard_experiment, **kw, workers=4)
        placeholders = pair_grid_skeleton_placeholder_layout(
            dashboard_experiment.z.shape[1]
        )

        def boxes(layout: list[dict]) -> np.ndarray:
            return np.array(
                [[cell[k] for k in ("x0", "y0", "x1", "y1")] for cell in layout]
            )

        assert one.startswith(PNG_SIGNATURE)
        assert one == four
        assert boxes(cells) == pytest.approx(boxes(placeholders), abs=1e-9)
