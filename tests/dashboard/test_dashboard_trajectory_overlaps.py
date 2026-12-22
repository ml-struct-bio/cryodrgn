"""The trajectory creator as a user drives it when requests overlap or are answered late.

When requests overlap and replies come late, in another order, or when a button is pressed
twice (``HeldReplies`` holds chosen requests back until the page has moved on), the page ends
where the user's last action put it. The markers of the analyze volumes are among
those requests: asked for axes the plot no longer has, asked twice for the same axes
with one of the two failing, in either order, or with the earlier one answered last,
answered or failing after the plot was drawn again in another colour, or after their x
axis was left and chosen again (the path then waits for the markers asked for last),
and asked again by the catalog when they fail for axes chosen while it loads. The iso
level of the ChimeraX images, which a drawing can ask the server for, is the path's
first point's unless the user set one.

The server decodes and renders with the stand-ins of ``tests/dashboard/stand_ins.py`` (every
image and every saved volume names what it stands for). The page as it opens, its tabs and
its path are driven in ``test_dashboard_trajectory_page.py``, its viewers, files and failures
in ``test_dashboard_trajectory_viewers.py``, the visit order in
``test_dashboard_trajectory_order.py``, and a run without its PC1 volume files in
``test_dashboard_trajectory_no_pc1_volumes.py``.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from cryodrgn.dashboard.volume_slice_viewer import analyze_volume_markers_payload
from tests.dashboard.browser_support import HeldReplies
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import stand_in_dashboard
from tests.dashboard.trajectory_page_support import (
    PC1,
    SIX,
    VISITED,
    _CATALOG_RENDER,
    _CATALOG_VOLUME,
    _PATH,
    _VOLUMES,
    _asks_for,
    _body,
    _first,
    requests_to,
)

pytestmark = pytest.mark.dashboard

# The page's requests for the markers of the analyze volumes on the plot's axes.
_MARKERS = "**/api/volume_viewer/analyze_markers?**"

# The catalog requested before the initial markers, and retried after failure.
_CATALOG = "**/api/volume_viewer/analyze_volumes?**"

# The page's requests for the points of the plot, on the axes and colour chosen.
_PLOT = "**/api/scatter?**"


@pytest.fixture(scope="module")
def stand_in_server(dashboard_workdir):
    with stand_in_dashboard(dashboard_workdir) as server:
        yield server


@pytest.fixture
def traj(browser_page, stand_in_server) -> TrajectoryPage:
    """The trajectory creator as it opens: waypoint tab, ten PC1 volumes, ChimeraX viewer."""
    return TrajectoryPage(
        browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
    ).open()


@pytest.fixture
def failing_decode(browser_problems):
    """The test answers a decode with an error; the page logs it."""
    browser_problems.allow(
        r"HTTP 500 POST /api/trajectory_volumes",
        r"console error: .*(simulated failure|trajectory volume)",
    )


def _decodes_of(traj: TrajectoryPage) -> list:
    """The decode requests the page makes from now on (a list that fills up)."""
    decodes = []

    def note(request) -> None:
        if request.url.endswith("/api/trajectory_volumes") and _body(request).get(
            "decode_job_id"
        ):
            decodes.append(request)

    traj.page.on("request", note)
    return decodes


def _a_decode(request) -> bool:
    """A request for volumes that decodes them (not one for the path's places alone)."""
    return bool(_body(request).get("decode_job_id"))


# Nothing under way but a decode held back: the change made meanwhile is laid.
_ONLY_THE_DECODE = "s.busy.every(function (b) { return b === 'volumes'; })"


def _markers_asked(traj: TrajectoryPage) -> list:
    """The axes the page asks for the markers of the analyze volumes for from now on,
    as the queries of its requests (``"x=PC1&y=PC2"``): a list that fills up.
    """
    asked = []

    def note(request) -> None:
        if "/api/volume_viewer/analyze_markers?" in request.url:
            asked.append(request.url.split("?", 1)[1])

    traj.page.on("request", note)

    return asked


def pc1_places(experiment, x: str, y: str) -> np.ndarray:
    """Where the server puts the PC1 volumes on the axes ``x``, ``y``, in PC1 order."""
    markers = analyze_volume_markers_payload(experiment, xcol=x, ycol=y)["markers"]
    place = {marker["label"]: marker["xy"] for marker in markers}

    return np.array([place[name] for name in PC1])


def pc1_particles(experiment, x: str, y: str) -> np.ndarray:
    """Where the particles nearest the PC1 volumes are on the axes ``x``, ``y``, in PC1
    order: where the page draws those volumes when it cannot have their places.
    """
    markers = analyze_volume_markers_payload(experiment, xcol=x, ycol=y)["markers"]
    row = {marker["label"]: int(marker["plot_row"]) for marker in markers}

    return experiment.plot_df[[x, y]].values[[row[name] for name in PC1]]


def drawn_at(traj: TrajectoryPage, **points) -> str:
    """Which of the named ``points`` the path drawn goes through, to three decimals."""
    path = traj.path_xy()
    for name, xy in points.items():
        if path.shape == xy.shape and np.abs(path - xy).max() < 1e-3:
            return name

    return "elsewhere"


# ---------------------------------------------------------------------------
# Journeys: overlapping requests and late replies
# ---------------------------------------------------------------------------


class TestTrajectoryPageKeepsTheLastChoice:
    """Two overlapping actions: the page ends where the second one put it."""

    def test_volume_1_stays_highlighted_when_it_arrives_last(self, traj):
        """The 2-D slice viewer loads each waypoint volume with its own request, four at a
        time. The focused volume used to become whichever arrived first, while the slider
        stayed on volume 1."""
        n = traj.state("ticks")["ticks"]
        with HeldReplies(traj.page, _CATALOG_VOLUME, _asks_for("pc1:0")) as held:
            with traj.overlapping():
                traj.choose_viewer("slice")
            held.wait_for(1)
            traj.wait_state(f"s.viewer_message.indexOf('Loading {n - 1}/{n} ') === 0")
        traj.settle()
        assert traj.state("highlighted", "active_tick") == {
            "highlighted": ["1"],
            "active_tick": 0,
        }

    def test_a_late_legend_for_the_previous_colour_is_not_shown(self, traj):
        """Colour by k-means labels, then by ``znorm``: the labels legend, arriving after the
        change, must not appear beside a plot coloured by ``znorm``."""
        labels_legend = lambda r: _body(r).get("column") == "labels"  # noqa: E731
        with HeldReplies(
            traj.page, "**/api/covariate_legend_context", labels_legend
        ) as held:
            with traj.overlapping():
                traj.choose_colour("labels")
                held.wait_for(1)
                traj.choose_colour("znorm")
            traj.wait_state("s.plot_colour === 'znorm'")
        traj.settle()
        assert traj.state("colour", "plot_colour", "discrete_legend_shown") == {
            "colour": "znorm",
            "plot_colour": "znorm",
            "discrete_legend_shown": False,
        }

    def test_two_quick_changes_of_the_point_count_leave_menu_and_path_agreeing(
        self, traj
    ):
        """Direct tab, the point-count menu focused and changed, then Arrow Up before the
        first path has come back. Whichever count the page settles on, the menu must show
        it. (The first change is chosen in the menu: on macOS, Arrow Up on a menu opens
        it instead of changing it.)"""
        traj.choose_tab("direct")
        count = int(traj.state("points_menu")["points_menu"])
        with HeldReplies(traj.page, _PATH) as held:
            traj.page.focus("#n-points")
            traj.page.select_option("#n-points", str(count + 1))
            held.wait_for(1)
            traj.page.keyboard.press("ArrowUp")
        traj.settle()
        state = traj.state("points_menu", "path_points")
        assert state["path_points"] == int(state["points_menu"]), state

    def test_volumes_arriving_after_a_tab_switch_leave_the_new_tab_alone(self, traj):
        """Switch to the slice viewer, then to the direct tab before any volume has arrived."""
        with HeldReplies(traj.page, _CATALOG_VOLUME) as held, traj.overlapping():
            traj.choose_viewer("slice")
            held.wait_for(1)
            traj.choose_tab("direct")
            traj.wait_state("s.tab === 'direct' && s.path_points >= 2")
            before = traj.state("tab", "path_points", "points_menu", "error_line")
        traj.settle()  # the held volumes, and those queued behind them
        assert before["tab"] == "direct" and before["error_line"] == "", before
        assert traj.state(*before) == before

    def test_the_viewer_chosen_last_wins_over_volumes_still_arriving(self, traj):
        """Slice viewer, then back to ChimeraX before the volumes are there: the late volumes
        must not bring the slice viewer back. Going back to slices then loads them all."""
        with HeldReplies(traj.page, _CATALOG_VOLUME) as held, traj.overlapping():
            traj.choose_viewer("slice")
            held.wait_for(1)
            traj.choose_viewer("chimerax")
            traj.wait_state("s.viewer === 'chimerax'")
        traj.settle()  # the held volumes, and those queued behind them
        assert traj.state("viewer", "panel", "error_line") == {
            "viewer": "chimerax",
            "panel": "chimerax",
            "error_line": "",
        }
        traj.choose_viewer("slice")
        assert traj.state("viewer", "panel", "pending_ticks", "error_line") == {
            "viewer": "slice",
            "panel": "slice",
            "pending_ticks": 0,
            "error_line": "",
        }
        assert sum(card is not None for card in traj.slice_cards()) == 10

    def test_the_point_count_changed_during_a_decode_stays(self, traj, failing_decode):
        """While a decode runs the Points menu can be used: the path takes the new
        count, and the decode's end, here a failure, leaves menu and path on it. (The
        menu was out of reach until the decode ended.)
        """
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        options = traj.options("n-points")
        before = traj.state("points_menu")["points_menu"]
        other = options[(options.index(before) + 2) % len(options)]
        with HeldReplies(traj.page, _VOLUMES, _a_decode) as held:
            with traj.overlapping():
                traj.decode()
                held.wait_for(1)
                traj.choose_points(other)
                traj.wait_state(f"{_ONLY_THE_DECODE} && s.path_points === {int(other)}")
            held.fail(0)
        traj.wait_state("s.enabled.decode")
        traj.settle()
        assert traj.state("points_menu", "path_points") == {
            "points_menu": other,
            "path_points": int(other),
        }

    def test_changes_to_the_path_can_be_made_during_a_decode(
        self, traj, failing_decode
    ):
        """Direct tab, six typed particles. While their decode runs, what changes the
        path's points or their order can be used: Reverse, the visit order, Add random
        indices, Import, each particle's button and the particle sets; and so after the
        decode. (Reverse, the visit order, Random, Import and the particles' buttons
        were locked until the decode ended, whose reply filled the slots by their
        numbers.)
        """
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        traj.show_individual_volumes()
        with HeldReplies(traj.page, _VOLUMES, _a_decode) as held:
            with traj.overlapping():
                traj.decode()
            held.wait_for(1)
            during = self._what_can_change_the_path(traj)
            held.fail(0)
        traj.wait_state("s.enabled.decode")
        traj.settle()
        usable = {
            "reverse": True,
            "visit_order": True,
            "random": True,
            "import": True,
            "particles": {True},
            "locked sets": [],
        }
        assert {
            "during the decode": during,
            "after it": self._what_can_change_the_path(traj),
        } == {"during the decode": usable, "after it": usable}

    @staticmethod
    def _what_can_change_the_path(traj: TrajectoryPage) -> dict:
        """Which controls that change the path's points or their order can be used,
        whether each particle's button can, and the particle sets locked.
        """
        state = traj.state("enabled", "picker", "locked_sets")
        return {
            **{
                name: state["enabled"][name]
                for name in ("reverse", "visit_order", "random", "import")
            },
            "particles": {button["enabled"] for button in state["picker"]},
            "locked sets": state["locked_sets"],
        }

    @pytest.mark.parametrize("path", ["the snapped line", "random particles"])
    def test_a_decode_under_way_lands_on_its_path_drawn_on_other_axes(self, traj, path):
        """A path's decode asked for, and other axes chosen before it comes: the path
        keeps its points, and the decode lands on them, every position ready and
        nothing owed, on those axes and back. (The decode of the direct tab's snapped
        line was dropped: Decode offered all ten volumes again.)
        """
        if path == "the snapped line":
            traj.choose_tab("direct")
            traj.choose_interpolation("nearest")
        else:
            traj.add_random_indices()

        kept = ("list_ids", "ready", "decode")
        listed = traj.state("list_ids")["list_ids"]
        with HeldReplies(traj.page, _VOLUMES, _first(lambda request: True)) as held:
            with traj.overlapping():
                traj.decode()
                held.wait_for(1)
                traj.choose("sy", "PC3")
                traj.wait_state("s.axes[1] === 'PC3' && !s.busy.includes('plot')")
            held.release()

        traj.settle()
        there = traj.state(*kept)
        traj.choose("sy", "PC2")
        traj.settle()
        as_decoded = {
            "list_ids": listed,
            "ready": [True] * len(listed),
            "decode": "Decode and render volumes",
        }
        assert {"there": there, "back": traj.state(*kept)} == {
            "there": as_decoded,
            "back": as_decoded,
        }

    @pytest.mark.parametrize("path", ["the line", "typed particles"])
    def test_a_scatter_point_chosen_during_a_decode_is_added_at_once(
        self, traj, failing_decode, path
    ):
        """Direct tab, its line or six typed particles. A double click on the scatter
        while a decode runs adds the particle at once, and Add random indices can be
        used; the decode's end, here a failure, keeps it. (The double click waited for
        the decode to end, and Random was locked until then; earlier still, it did
        nothing during a decode, and on typed particles nothing at any time.)
        """
        traj.choose_tab("direct")
        traj.choose_viewer("slice")

        if path == "typed particles":
            traj.type_anchors(SIX)

        before = traj.state("path_points")["path_points"]
        with HeldReplies(traj.page, _VOLUMES, _a_decode) as held:
            with traj.overlapping():
                traj.decode()
                held.wait_for(1)
                assert traj.double_click_free_particle() is not None
                traj.wait_state(f"{_ONLY_THE_DECODE} && s.path_points === {before + 1}")
            during = traj.state("path_points", "plot_note", "enabled")
            held.fail(0)
        traj.wait_state("s.enabled.decode")
        traj.settle()
        after = traj.state("path_points", "plot_note", "enabled")
        assert [
            (state["path_points"], state["plot_note"], state["enabled"]["random"])
            for state in (during, after)
        ] == [(before + 1, "", True)] * 2

    @pytest.mark.parametrize("viewer", ["chimerax", "slice"])
    @pytest.mark.parametrize(
        "change",
        [
            "Reverse",
            "a particle taken off",
            "a particle taken off and put back",
            "a particle double-clicked",
            "the visit order",
            "the Points menu",
            "a point dragged",
        ],
    )
    def test_a_change_made_during_a_decode_ends_as_one_made_after_it(
        self, traj, change, viewer
    ):
        """Six typed particles or the direct tab's line. A change to the path made while
        its decode runs (and then the render, in ChimeraX; the load from the cache, in
        the slice viewer) ends where the same change made after them does: the same
        points, each showing the volume decoded for it, and the same owed. A point put
        on owes its volume, and a point dragged owes it again. (The change had to wait
        for the decode, whose reply filled the slots by the numbers they had when it
        was asked for.)
        """
        make = self._set_up(traj, change, viewer)
        traj.decode()
        make()
        traj.settle()
        after = self._where_it_ends(traj, viewer)

        traj.open()
        make = self._set_up(traj, change, viewer)
        with HeldReplies(traj.page, _VOLUMES, _a_decode) as held:
            with traj.overlapping():
                traj.decode()
                held.wait_for(1)
                make()
            held.release()
        traj.settle()
        assert self._where_it_ends(traj, viewer) == after

    @staticmethod
    def _set_up(traj: TrajectoryPage, change: str, viewer: str):
        """The path ``change`` is made to, laid on the page in ``viewer``; returns the
        change, which ends once it is laid (with the page's decode still on its way, if
        one is): the direct tab's line, the six particles typed there, or, for a
        particle's button, the six typed on the waypoint tab after its ten PC1 volumes.
        """
        if viewer != "chimerax":
            traj.choose_viewer(viewer)

        def laid(condition: str) -> None:
            traj.wait_state(f"{_ONLY_THE_DECODE} && {condition}")

        if change in ("a particle taken off", "a particle taken off and put back"):
            traj.type_anchors(SIX)
            traj.show_individual_volumes()
            n = traj.state("path_points")["path_points"]

            def take_off() -> None:
                traj.toggle_volume(f"p{SIX[1]}")
                laid(f"s.list_ids.length === {n - 1}")

            def take_off_and_put_back() -> None:
                take_off()
                traj.toggle_volume(f"p{SIX[1]}")
                laid(f"s.list_ids.length === {n}")

            return (
                take_off if change == "a particle taken off" else take_off_and_put_back
            )

        traj.choose_tab("direct")
        if change in ("the Points menu", "a point dragged"):
            options = traj.options("n-points")
            count = options[
                (options.index(traj.state("points_menu")["points_menu"]) + 2)
                % len(options)
            ]

            def points() -> None:
                traj.choose_points(count)
                laid(f"s.path_points === {count}")

            def drag() -> None:
                with traj.page.expect_response(_PATH, timeout=traj.timeout_ms):
                    traj.drag_path_point(3, 25, -15)
                laid("true")

            return points if change == "the Points menu" else drag

        traj.type_anchors(SIX)

        def reverse() -> None:
            traj.reverse()
            laid(f"s.list_ids.join() === '{','.join(f'#{r}' for r in SIX[::-1])}'")

        def double_click() -> None:
            traj.double_click_free_particle()
            laid("s.list_ids.length === 7")

        def visit_order() -> None:
            traj.choose_visit_order("heuristic")
            visited = ",".join(f"#{r}" for r in VISITED["heuristic"])
            laid(f"s.list_ids.join() === '{visited}'")

        return {
            "Reverse": reverse,
            "a particle double-clicked": double_click,
            "the visit order": visit_order,
        }[change]

    @staticmethod
    def _where_it_ends(traj: TrajectoryPage, viewer: str) -> dict:
        """The path's points, which are ready, what Decode offers, and the volume each
        position shows: in ChimeraX, as its image names it (``"owed"`` where it cannot
        show one); in the slice viewer, as a print of the slice drawn on its card."""

        def shown(volume: dict):
            if volume.get("not_ready") or volume.get("missing"):
                return "owed"
            if "row" in volume:
                return (volume["row"], tuple(round(v, 4) for v in volume["z"]))

            return volume.get("catalog")

        if viewer == "slice":
            drawn = traj.slice_cards()
        else:
            drawn = [shown(volume) for volume in traj.clicked_volumes()]

        return {**traj.state("list_ids", "ready", "decode"), "shown": drawn}

    def test_a_waypoint_chosen_while_the_path_updates_is_added_afterwards(self, traj):
        """Waypoint tab. While points are being added along the direct line, a scatter
        double-click must not be dropped, and the path cannot change: every volume and
        particle set, on the path or not, and the neighbor count are locked, and the
        particle is added when the calculation finishes. (A volume or set on the path
        could be taken off meanwhile, which dropped the points being added.)
        """
        traj.show_individual_volumes()
        sets = [
            name.split(" (")[0]
            for name in traj.state("particle_sets")["particle_sets"]
            if name != "Other"
        ]
        with HeldReplies(traj.page, _PATH) as held:
            with traj.overlapping():
                traj.add_points("line")
            held.wait_for(1)
            row = traj.double_click_free_particle()
            during = traj.state("enabled", "locked_sets", "picker", "plot_note")
        traj.settle()
        assert not during["enabled"]["random"] and not during["enabled"]["neighbours"]
        assert during["locked_sets"] == sets, during["locked_sets"]
        assert not any(button["enabled"] for button in during["picker"])
        assert f"particle #{row}" in during["plot_note"], during["plot_note"]
        assert row not in [button["row"] for button in during["picker"]]

        after = traj.state("enabled", "locked_sets", "picker", "plot_note")
        assert after["enabled"]["random"] and after["enabled"]["neighbours"]
        assert (after["locked_sets"], after["plot_note"]) == ([], "")
        assert row in [button["row"] for button in after["picker"]]

    @pytest.mark.parametrize("late", ["answered", "failed"])
    def test_a_late_reply_for_earlier_axes_leaves_the_volumes_at_their_places(
        self, traj, dashboard_experiment, browser_problems, late
    ):
        """Another x axis, then another y axis before the markers of the analyze
        volumes for the first pair of axes have come; those come last. The PC1 volumes
        stay at their places on the axes chosen last, also through Reset, and no failure
        is named. (The late reply was taken: its places replaced those of the axes on
        the plot, or, when it failed, it took them away and named its failure.)
        """
        browser_problems.allow(r"HTTP 500 GET /api/volume_viewer/analyze_markers")
        places = pc1_places(dashboard_experiment, "z0", "z1")
        with HeldReplies(traj.page, _MARKERS, _first(lambda request: True)) as held:
            traj.choose("sx", "z0")
            held.wait_for(1)
            traj.choose("sy", "z1")
            traj.wait_for_path(places)

            if late == "answered":
                held.release(0)
            else:
                held.fail(0)

        traj.settle()
        assert traj.state("axes", "list_ids", "error_line") == {
            "axes": ["z0", "z1"],
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

        traj.reset()
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

    def test_a_failure_for_axes_the_plot_has_left_is_not_named(
        self, traj, dashboard_experiment, browser_problems
    ):
        """Another x axis, then another y axis while the markers of the analyze volumes
        for the first pair of axes are on their way; they fail while the plot is drawn
        for the new pair, before that pair's own markers are asked for. The failure is
        not named (it is of the last refresh asked for, but for axes the plot no longer
        has), nor logged, and the PC1 volumes are then drawn at their places on the new
        axes.
        """
        browser_problems.allow(r"HTTP 500 GET /api/volume_viewer/analyze_markers")
        places = pc1_places(dashboard_experiment, "z0", "z1")
        with HeldReplies(traj.page, _MARKERS, _first(lambda request: True)) as held:
            traj.choose("sx", "z0")
            held.wait_for(1)
            with HeldReplies(traj.page, _PLOT, lambda r: "y=z1" in r.url) as plot:
                traj.choose("sy", "z1")
                plot.wait_for(1)
                held.fail(0)
                held.requests[0].response()
                traj.wait_drawn()  # and the steps the page takes on the reply
                meanwhile = traj.state("error_line")

        traj.wait_for_path(places)
        traj.settle()
        assert meanwhile == {"error_line": ""}
        assert traj.state("axes", "list_ids", "error_line") == {
            "axes": ["z0", "z1"],
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

    def test_markers_coming_after_a_failed_refresh_for_their_axes_are_taken(
        self, traj, dashboard_experiment, browser_problems
    ):
        """Another x axis, whose markers of the analyze volumes are slow to come; the
        direct tab and back meanwhile, whose refresh of the markers, for the same axes,
        fails first. When the slow markers come, the PC1 volumes are drawn at their
        places on these axes and the failure is gone, also through Reset. (Only the
        last refresh's reply was taken: the volumes stayed at their particles, and the
        failure stayed named.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_markers",
            r"analyze volume markers request failed",
        )
        places = pc1_places(dashboard_experiment, "z0", "PC2")
        asked = _markers_asked(traj)
        with HeldReplies(traj.page, _MARKERS) as held:
            with traj.overlapping():
                traj.choose("sx", "z0")
                held.wait_for(1)
                traj.wait_drawn()  # and the steps the page takes once it is drawn
                traj.choose_tab("direct")
                traj.wait_state("s.tab === 'direct'")
                traj.wait_drawn()
                traj.choose_tab("waypoint")
                held.wait_for(2)

            held.fail(1)
            traj.wait_state("s.error_line !== ''")
            held.release(0)

        traj.settle()
        assert traj.comes_to("s.error_line === ''"), traj.state("error_line")
        assert asked == ["x=z0&y=PC2", "x=z0&y=PC2"]
        assert traj.state("axes", "list_ids", "error_line") == {
            "axes": ["z0", "PC2"],
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

        traj.reset()
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

    @pytest.mark.parametrize("failing", ["the later, first", "the earlier, last"])
    def test_two_returns_to_the_waypoint_tab_end_at_the_places_if_a_refresh_fails(
        self, traj, dashboard_experiment, browser_problems, failing
    ):
        """The direct tab, then the waypoint tab twice in a row: each return asks for
        the markers of the analyze volumes again, for the axes on the plot. One of the
        two refreshes fails, and the other one's reply comes after it, or before it.
        The PC1 volumes end at their places with no failure named, also through Reset:
        markers for these axes are taken whenever they come, and a failure is neither
        named nor logged once a later refresh has been asked for. (When the later
        refresh failed first, the earlier one's markers were left alone, and the
        failure stayed named.)
        """
        browser_problems.allow(r"HTTP 500 GET /api/volume_viewer/analyze_markers")

        if failing == "the later, first":
            browser_problems.allow(r"analyze volume markers request failed")

        places = pc1_places(dashboard_experiment, "PC1", "PC2")
        traj.choose_tab("direct")
        asked = _markers_asked(traj)
        with HeldReplies(traj.page, _MARKERS) as held:
            with traj.overlapping():
                traj.choose_tab("waypoint")
                held.wait_for(1)
                traj.choose_tab("direct")
                traj.wait_state("s.tab === 'direct'")
                traj.choose_tab("waypoint")
                held.wait_for(2)

            if failing == "the later, first":
                held.fail(1)
                traj.wait_state("s.error_line !== ''")
                held.release(0)
            else:
                held.release(1)
                traj.wait_for_path(places)  # the later refresh's markers are taken
                held.fail(0)

        traj.settle()
        assert traj.comes_to("s.error_line === ''"), traj.state("error_line")
        assert asked == ["x=PC1&y=PC2", "x=PC1&y=PC2"]
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

        traj.reset()
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

    def test_an_earlier_refresh_answered_last_leaves_the_places_of_the_later_one(
        self, traj, dashboard_experiment
    ):
        """The direct tab, then the waypoint tab twice in a row: each return asks for
        the markers of the analyze volumes again. The later refresh is answered first;
        the earlier one comes last, with other places (as if analyze had written its
        files again in between). The PC1 volumes stay at the later refresh's places:
        an earlier reply never replaces the markers of a later one.
        """
        places = pc1_places(dashboard_experiment, "PC1", "PC2")

        def moved(body) -> None:
            for marker in body["markers"]:
                if marker.get("xy") is not None:
                    marker["xy"] = [marker["xy"][0] + 0.5, marker["xy"][1] + 0.5]

        traj.choose_tab("direct")
        with HeldReplies(traj.page, _MARKERS) as held:
            with traj.overlapping():
                traj.choose_tab("waypoint")
                held.wait_for(1)
                traj.choose_tab("direct")
                traj.wait_state("s.tab === 'direct'")
                traj.choose_tab("waypoint")
                held.wait_for(2)

            held.release(1)
            traj.wait_for_path(places)
            held.release_changed(0, moved)
            held.requests[0].response()

        traj.settle()
        assert {
            **traj.state("list_ids", "error_line"),
            "drawn at": drawn_at(traj, places=places, moved=places + 0.5),
        } == {"list_ids": PC1, "error_line": "", "drawn at": "places"}

    @pytest.mark.parametrize("late", ["answered", "failed", "after a failed refresh"])
    def test_markers_coming_after_a_colour_change_put_the_path_where_they_say(
        self, traj, dashboard_experiment, browser_problems, late
    ):
        """Another x axis, whose markers of the analyze volumes are slow to come, then
        the plot coloured by k-means labels, which asks for none. When the markers
        come, the PC1 volumes are drawn at their places on the new axes; when they
        fail, at their particles there, and the failure is named. Also so when the
        direct tab and back asked for the markers again meanwhile and that refresh
        failed first: the slow markers then take its failure away. (The path stayed
        where the plot's drawing for the colour had put it: at the places of the axes
        before, or at the particles of the failed refresh, whose failure the markers
        took away.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_markers",
            r"analyze volume markers request failed",
        )
        told = "Could not load analyze volume positions for these axes"
        with HeldReplies(traj.page, _MARKERS) as held:
            with traj.overlapping():
                traj.choose("sx", "z0")
                held.wait_for(1)
                traj.wait_drawn()  # and the steps the page takes once it is drawn

                if late == "after a failed refresh":
                    traj.choose_tab("direct")
                    traj.wait_state("s.tab === 'direct'")
                    traj.wait_drawn()
                    traj.choose_tab("waypoint")
                    held.wait_for(2)
                    held.fail(1)
                    traj.wait_state("s.error_line !== ''")

                with traj.page.expect_response(
                    lambda r: "/api/scatter?" in r.url and "color=labels" in r.url
                ):
                    traj.choose("sc", "labels")
                traj.wait_state(
                    "s.plot_colour === 'k-means labels' && s.busy.indexOf('plot') < 0"
                )
                traj.wait_drawn()  # and the steps the page takes once it is drawn

            if late == "failed":
                held.fail(0)
            else:
                held.release(0)

        traj.settle()
        failed = late == "failed"
        error_line = f"{told}: simulated failure" if failed else ""
        assert traj.comes_to(f"s.error_line === {json.dumps(error_line)}"), traj.state(
            "error_line"
        )
        assert {
            **traj.state("axes", "list_ids", "error_line"),
            "drawn at": drawn_at(
                traj,
                places=pc1_places(dashboard_experiment, "z0", "PC2"),
                particles=pc1_particles(dashboard_experiment, "z0", "PC2"),
                places_before=pc1_places(dashboard_experiment, "PC1", "PC2"),
            ),
        } == {
            "axes": ["z0", "PC2"],
            "list_ids": PC1,
            "error_line": error_line,
            "drawn at": "particles" if failed else "places",
        }

    @pytest.mark.parametrize("earlier", ["answered", "failed"])
    def test_an_earlier_reply_for_axes_chosen_again_draws_no_path_at_other_places(
        self, traj, dashboard_experiment, browser_problems, earlier
    ):
        """Another x axis, whose markers of the analyze volumes are slow to come, then
        the x axis the page opened on, whose markers come, then the other x axis again.
        The markers asked for first come, or fail, while those asked for last are on
        their way: the PC1 volumes are not drawn until those come, and then at their
        places on the axes chosen. (The reply asked for first, not taken, laid the path
        from the markers taken meanwhile: the PC1 volumes were drawn at their places on
        the axes the page opened on.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_markers",
            r"analyze volume markers request failed",
        )
        places = pc1_places(dashboard_experiment, "z0", "PC2")
        with HeldReplies(traj.page, _MARKERS, lambda r: "x=z0" in r.url) as held:
            with traj.overlapping():
                traj.choose("sx", "z0")
                held.wait_for(1)
                traj.wait_state(
                    "s.axes.join() === 'z0,PC2' && s.busy.indexOf('plot') < 0"
                )
                with traj.page.expect_response(
                    lambda r: "/analyze_markers?" in r.url and "x=PC1" in r.url
                ):
                    traj.choose("sx", "PC1")
                traj.wait_for_path(pc1_places(dashboard_experiment, "PC1", "PC2"))
                traj.choose("sx", "z0")
                held.wait_for(2)
                traj.wait_state(
                    "s.axes.join() === 'z0,PC2' && s.busy.indexOf('plot') < 0"
                    " && s.path_points === 0"
                )  # the path waits for the markers of these axes

                if earlier == "answered":
                    held.release(0)
                else:
                    held.fail(0)

                held.requests[0].response()
                drawn_early = traj.comes_to("s.path_points > 0")

            held.release(1)

        traj.settle()
        assert {
            "drawn before the last markers": drawn_early,
            **traj.state("axes", "list_ids", "error_line"),
            "drawn at": drawn_at(traj, places=places),
        } == {
            "drawn before the last markers": False,
            "axes": ["z0", "PC2"],
            "list_ids": PC1,
            "error_line": "",
            "drawn at": "places",
        }

    @pytest.mark.parametrize("markers", ["answered", "failed"])
    def test_axes_chosen_while_the_catalog_loads_show_its_volumes_at_their_places(
        self,
        browser_page,
        stand_in_server,
        dashboard_experiment,
        browser_problems,
        markers,
    ):
        """Other axes chosen as the page opens, while the markers of the analyze
        volumes, asked for the axes it opened with, are on their way; the plot is drawn
        on the new axes before they come, or fail. The markers are asked for again, for
        the new axes, and the PC1 traversal is drawn at its places there, with no
        failure named, also through Reset. (The markers for the first axes were taken,
        and the axes chosen ask for none of their own while the catalog loads: the
        traversal stayed at the places of the first axes; when they failed, the catalog
        was refused and the failure named.)
        """
        browser_problems.allow(r"HTTP 500 GET /api/volume_viewer/analyze_markers")
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        places = pc1_places(dashboard_experiment, "z0", "z1")
        asked = _markers_asked(traj)
        with HeldReplies(browser_page, _MARKERS, _first(lambda request: True)) as held:
            with traj.overlapping():
                traj.open_until("s.axes.join() === 'PC1,PC2'")
                held.wait_for(1)
                traj.choose_axes("z0", "z1")
            traj.wait_state("s.axes.join() === 'z0,z1' && s.busy.indexOf('plot') < 0")
            traj.wait_drawn()  # and the steps the page takes once it is drawn

            # The page asks again as soon as the reply is in. Wait for that request
            # here, before the block ends and takes the page's last route away:
            # Playwright may never report a request that starts while it does that.
            with browser_page.expect_request(
                lambda r: "/analyze_markers?" in r.url and "x=z0" in r.url
            ):
                if markers == "answered":
                    held.release(0)
                else:
                    held.fail(0)

        traj.wait_state("s.viewer_message === ''")  # the catalog is in, or refused
        traj.settle()
        assert asked == ["x=PC1&y=PC2", "x=z0&y=z1"]
        assert traj.state("axes", "list_ids", "error_line") == {
            "axes": ["z0", "z1"],
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

        traj.reset()
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)


class TestTrajectoryPlotAndCatalogOverlaps:
    """Redraws and tab choices before the plot or its catalog has finished loading."""

    def test_a_colour_change_during_an_axis_change_draws_the_new_axes_markers(
        self, traj, dashboard_experiment
    ):
        """The color is chosen before the first scatter for the new axis can draw."""
        asked = _markers_asked(traj)
        with HeldReplies(
            traj.page, _PLOT, lambda r: "x=z0" in r.url and "color=labels" not in r.url
        ) as plot, traj.overlapping():
            traj.choose("sx", "z0")
            plot.wait_for(1)
            traj.choose_colour("labels")
            traj.wait_state(
                "s.plot_colour === 'k-means labels' && s.busy.indexOf('plot') < 0"
            )
        traj.settle()

        assert {
            "marker queries": asked,
            **traj.state("axes", "list_ids", "error_line"),
            "drawn at": drawn_at(
                traj,
                places=pc1_places(dashboard_experiment, "z0", "PC2"),
                particles=pc1_particles(dashboard_experiment, "z0", "PC2"),
                old_places=pc1_places(dashboard_experiment, "PC1", "PC2"),
            ),
        } == {
            "marker queries": ["x=z0&y=PC2"],
            "axes": ["z0", "PC2"],
            "list_ids": PC1,
            "error_line": "",
            "drawn at": "places",
        }

    @pytest.mark.parametrize("held_reply", ["scatter", "markers"])
    def test_a_snapped_line_keeps_its_particles_when_colour_changes_before_markers(
        self, traj, dashboard_experiment, held_reply
    ):
        """The direct tab's line snapped to particles, then z0 chosen for x and the
        colour changed while the plot or its markers are still coming: the line keeps
        its particles, drawn where they are on z0/PC2. (The line was asked for again
        from its ends, and with the colour changed before the markers came, from where
        they were on PC1/PC2.)
        """
        traj.choose_tab("direct")
        traj.choose_interpolation("nearest")
        listed = traj.state("list_ids")
        old_ends = traj.path_xy()[[0, -1]]
        old_scatter = dashboard_experiment.plot_df[["PC1", "PC2"]].to_numpy()
        rows = np.linalg.norm(old_ends[:, None] - old_scatter, axis=2).argmin(axis=1)
        np.testing.assert_allclose(old_ends, old_scatter[rows], atol=1e-3)
        new_ends = dashboard_experiment.plot_df[["z0", "PC2"]].to_numpy()[rows]
        with HeldReplies(
            traj.page,
            _PLOT if held_reply == "scatter" else _MARKERS,
            lambda r: "x=z0" in r.url and "color=labels" not in r.url,
        ) as held, traj.overlapping():
            traj.choose("sx", "z0")
            held.wait_for(1)
            if held_reply == "markers":
                traj.wait_drawn()
            traj.choose_colour("labels")
            traj.wait_state(
                "s.plot_colour === 'k-means labels' && s.busy.indexOf('plot') < 0"
            )
            traj.wait_drawn()
        traj.settle()

        assert traj.state("list_ids") == listed
        np.testing.assert_allclose(traj.path_xy()[[0, -1]], new_ends, atol=1e-3)

    def test_pc1_ends_match_the_path_when_direct_is_chosen_before_initial_markers(
        self, browser_page, stand_in_server, dashboard_experiment
    ):
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        with HeldReplies(browser_page, _MARKERS, _first(lambda request: True)) as held:
            with traj.overlapping():
                traj.open_until("s.axes.join() === 'PC1,PC2'")
                held.wait_for(1)
                traj.choose_tab("direct")
                traj.wait_state("s.tab === 'direct'")
                traj.wait_drawn()
        traj.settle()

        ends = pc1_places(dashboard_experiment, "PC1", "PC2")[[0, -1]]
        state = traj.state("tab", "positions", "error_line")
        path = traj.path_xy()
        assert {
            "tab": state["tab"],
            "error_line": state["error_line"],
            "end volumes": state["positions"][:1] + state["positions"][-1:],
            "path ends at the samples": len(path) >= 2
            and bool(np.allclose(path[[0, -1]], ends, atol=1e-3)),
        } == {
            "tab": "direct",
            "error_line": "",
            "end volumes": ["PC1 vol1", "PC1 vol10"],
            "path ends at the samples": True,
        }, path

    def test_reset_after_a_failed_catalog_and_tab_walk_leaves_no_waypoints(
        self, browser_page, stand_in_server, browser_problems
    ):
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_volumes",
            r"analyze volume catalog request failed",
        )
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        with HeldReplies(browser_page, _CATALOG) as held:
            with traj.overlapping():
                traj.open_until("s.axes.join() === 'PC1,PC2'")
                held.wait_for(1)
                held.fail(0)
            traj.settle()
            traj.choose_colour("labels")
            traj.choose_axes("UMAP1", "UMAP2")
            traj.choose_tab("direct")
            with traj.overlapping():
                traj.choose_tab("waypoint")
                held.wait_for(2)
                held.fail(1)
            traj.settle()
            with traj.overlapping():
                traj.reset()
                held.wait_for(3)
                held.fail(2)
        traj.settle()

        assert traj.state("tab", "path_points", "ticks", "list_ids", "error_line") == {
            "tab": "waypoint",
            "path_points": 0,
            "ticks": 0,
            "list_ids": [],
            "error_line": (
                "Could not load analyze volumes for manual selection: simulated failure"
            ),
        }


class TestTrajectoryPageWithDecodedVolumes:
    """Direct tab, with volumes decoded for the path."""

    def test_the_viewer_chosen_last_wins_over_volumes_loading_from_the_cache(
        self, traj
    ):
        """Choosing the slice viewer decodes the typed path and loads the decoded volumes
        from the server's cache; ChimeraX is chosen while that load is on its way.
        """
        self._choose_chimerax_while_the_cache_loads(traj)
        assert traj.state("viewer", "error_line") == {
            "viewer": "chimerax",
            "error_line": "",
        }

    def test_the_panel_shows_the_viewer_chosen_last_after_a_load_from_the_cache(
        self, traj
    ):
        self._choose_chimerax_while_the_cache_loads(traj)
        assert traj.comes_to(
            "s.viewer === 'chimerax' && s.panel === 'chimerax' && s.showing === 'image'"
        ), traj.state("viewer", "panel", "showing")

    def _choose_chimerax_while_the_cache_loads(self, traj) -> None:
        from_cache = lambda r: bool(_body(r).get("volumes_from_cache"))  # noqa: E731
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        with HeldReplies(traj.page, _VOLUMES, from_cache) as held, traj.overlapping():
            traj.choose_viewer("slice")
            held.wait_for(1)
            traj.choose_viewer("chimerax")
            traj.wait_state("s.viewer === 'chimerax'")
        traj.settle()

    @pytest.mark.parametrize("viewer", ["chimerax", "slice"])
    def test_the_point_count_works_again_after_a_decode(self, traj, viewer):
        """The Points menu is locked while volumes decode and render, and unlocked when
        they are done.
        """
        decodes = _decodes_of(traj)
        traj.choose_tab("direct")
        traj.choose_viewer(viewer)
        traj.decode()
        assert decodes, "no decode was made"
        state = traj.state("pending_ticks", "enabled")
        assert state["pending_ticks"] == 0 and state["enabled"]["points"], state
        options = traj.options("n-points")
        now = traj.state("points_menu")["points_menu"]
        traj.choose_points(options[(options.index(now) + 2) % len(options)])


class TestTrajectoryPageDoesNotRepeatARequest:
    """A user who presses twice gets one request, not two that race each other."""

    def test_a_double_click_on_decode_starts_one_decode(self, traj, failing_decode):
        """And when that decode fails, the button works again."""
        decodes = _decodes_of(traj)
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        with HeldReplies(traj.page, _VOLUMES) as held:
            traj.page.dblclick("#btn-generate-volumes")
            held.wait_for(1)
            traj.wait_state("!s.enabled.decode && /^Decoding/.test(s.decode)")
            held.fail(0)
        traj.wait_state("s.enabled.decode")
        traj.settle()  # a second decode, had the page queued one, has been asked for
        assert len(decodes) == 1, [_body(r) for r in decodes]


class TestTheIsoLevelIsTheFirstVolumes:
    """Waypoint tab, ten PC1 volumes loaded for the slice viewer, then rendered with
    ChimeraX. The contour level the page asks ChimeraX for is suggested by one volume's
    values; the ten volumes suggest ten different levels (0.137 for the first, 0.126 for
    the last).
    """

    CHANGES = ["reverse", "the first waypoint taken off", "another particle set"]

    def _level_sent(
        self, traj: TrajectoryPage, *, first_volume_arrives: str, change: str = ""
    ) -> float:
        """Load the volumes with the first one arriving first, last or never (its reply
        fails), render, and return the ``iso_level`` of the page's render request. With
        ``change``, another volume is put at the path's first point once all are in, or
        while the first one is still out.
        """
        renders = []
        traj.page.on(
            "request",
            lambda r: renders.append(_body(r)) if "chimerax_batch" in r.url else None,
        )
        n = traj.state("ticks")["ticks"]
        first, others = _asks_for("pc1:0"), lambda r: not _asks_for("pc1:0")(r)
        late = first_volume_arrives != "first"
        with HeldReplies(traj.page, _CATALOG_VOLUME, first if late else others) as held:
            with traj.overlapping():
                traj.choose_viewer("slice")
            held.wait_for(1)
            loaded = n - 1 if late else 1
            traj.wait_state(f"s.viewer_message.indexOf('Loading {loaded}/{n} ') === 0")
            if change and late:
                with traj.overlapping():
                    self._put_another_volume_first(traj, change)

            if first_volume_arrives == "never":
                held.fail(0)
        traj.settle()

        if change and not late:
            self._put_another_volume_first(traj, change)

        traj.choose_viewer("chimerax")
        traj.decode()

        return renders[0]["iso_level"]

    @staticmethod
    def _put_another_volume_first(traj: TrajectoryPage, change: str) -> None:
        listed = traj.state("list_ids")["list_ids"]

        if change == "reverse":
            traj.reverse()
            now_first = listed[-1]
        elif change == "the first waypoint taken off":
            traj.show_individual_volumes()
            traj.toggle_volume(listed[0])
            now_first = listed[1]
        else:
            traj.toggle_particle_set("pc2")
            now_first = "PC2·1"

        traj.wait_state(f"s.list_ids[0] === {json.dumps(now_first)}")

    @staticmethod
    def _draw_again(traj: TrajectoryPage, change: str) -> None:
        """Every image drawn after the change: Rotate X, or Render for another set."""
        if change == "another particle set":
            traj.decode()
        else:
            traj.rotate_view()

    @staticmethod
    def _slider_place(level: float, iso_range: dict) -> int:
        """The place (0 to 100) of the level slider that shows ``level`` on
        ``iso_range``, rounded as the page rounds it (``isoDataValueToSlider``).
        """
        low = iso_range["min"]
        share = max(0.0, min(1.0, (level - low) / (iso_range["max"] - low)))

        return int(np.floor(100 * share + 0.5))

    def _level_redrawn(
        self, traj: TrajectoryPage, change: str, *, during: bool
    ) -> tuple:
        """All volumes loaded for the slice viewer, rendered with ChimeraX and drawn again
        with Rotate X; the change comes once that redraw is drawn, or while its images are
        still out; then every image is drawn again. Returns the levels of the render and
        of that last drawing.
        """
        renders = requests_to(traj, "chimerax_batch")
        traj.choose_viewer("slice")
        traj.settle()
        traj.choose_viewer("chimerax")
        traj.decode()
        rendered_at = renders[0]["iso_level"]

        if during:
            with HeldReplies(traj.page, _CATALOG_RENDER) as held:
                with traj.overlapping():
                    traj.rotate_view()
                held.wait_for(1)
                with traj.overlapping():
                    self._put_another_volume_first(traj, change)
            traj.settle()
        else:
            traj.rotate_view()
            self._put_another_volume_first(traj, change)

        self._draw_again(traj, change)

        return rendered_at, renders[-1]["iso_level"]

    def _level_drawn(
        self,
        traj: TrajectoryPage,
        change: str,
        *,
        loaded: bool,
        drawn_before: bool,
        taken_off=(),
    ) -> tuple:
        """With ChimeraX, the change before anything is drawn, or once the images are
        drawn; then the path is drawn. ``loaded``: the volumes were loaded for the slice
        viewer first; ``taken_off``: volumes taken off the path before. Returns the level
        of the drawing before the change (None without one) and that of the last request
        of the drawing after it (a render's first request carries no level when the page
        has none to send).
        """
        if taken_off:
            traj.show_individual_volumes()
            for label in taken_off:
                traj.toggle_volume(label)

        renders = requests_to(traj, "chimerax_batch")

        if loaded:
            traj.choose_viewer("slice")
            traj.settle()
            traj.choose_viewer("chimerax")

        rendered_at = None

        if drawn_before:
            traj.decode()
            rendered_at = renders[-1]["iso_level"]

        self._put_another_volume_first(traj, change)

        if drawn_before:
            self._draw_again(traj, change)
        else:
            traj.decode()

        return rendered_at, renders[-1]["iso_level"]

    @staticmethod
    def _drawings(traj: TrajectoryPage) -> list:
        """The bodies of the requests that have ChimeraX draw volumes, from now on: the
        catalog's volumes, and decoded ones.
        """
        bodies = []

        def note(request) -> None:
            body = _body(request)

            if "chimerax_batch" in request.url or (
                request.url.endswith("/api/trajectory_volumes")
                and body.get("render_backend") == "chimerax"
            ):
                bodies.append(body)

        traj.page.on("request", note)

        return bodies

    def _level_on_the_direct_line(
        self, traj: TrajectoryPage, *, first_end_late: bool
    ) -> tuple:
        """Direct tab, slice viewer: the line's ends PC1·1 and PC1·10 load and the path
        is reversed once both are in, or while PC1·1 is still out; then Decode and render
        with ChimeraX. Returns the slider's first position after the Reverse and the level
        of the first drawing.
        """
        traj.choose_tab("direct")
        drawings = self._drawings(traj)
        late, first = _asks_for("pc1:0"), _asks_for("pc1:9")
        with HeldReplies(traj.page, _CATALOG_VOLUME, late if first_end_late else first):
            with traj.overlapping():
                traj.choose_viewer("slice")
            traj.wait_state("s.viewer_message.indexOf('Loading 1/2 ') === 0")
            if first_end_late:
                with traj.overlapping():
                    traj.reverse()
                traj.wait_state("s.positions[0] === 'PC1 vol10'")

        traj.settle()

        if not first_end_late:
            traj.reverse()

        positions = traj.state("positions")["positions"]
        traj.choose_viewer("chimerax")
        traj.decode_all()

        return positions[0], drawings[0]["iso_level"]

    def _level_on_the_direct_tab(
        self, traj: TrajectoryPage, *, reverse_first: bool
    ) -> float:
        """Direct tab, ChimeraX viewer alone: the line from PC1·1 to PC1·10 reversed
        before Decode and render, or after; then Rotate X. Returns the level of the turn's
        drawing.
        """
        traj.choose_tab("direct")

        if reverse_first:
            traj.reverse()

        traj.decode_all()

        if not reverse_first:
            traj.reverse()

        drawings = self._drawings(traj)
        traj.rotate_view()

        return drawings[-1].get("iso_level")

    def _levels_on_the_waypoint_tab(
        self, traj: TrajectoryPage, *, after_a_typed_path: bool, viewer_first: str
    ) -> list:
        """ChimeraX viewer: the waypoint tab's ten PC1 volumes rendered, then turned with
        Rotate X. Before, on the direct tab, a typed path decoded and drawn with ChimeraX
        alone (``after_a_typed_path``), or nothing; ``viewer_first``: the viewer the ten
        volumes were loaded for before the render ("slice" or "vtk"), or none (""). The
        slice and 3-D viewers bring their values into the page. Returns the levels the
        render and the turn sent.
        """
        if after_a_typed_path:
            traj.choose_tab("direct")
            traj.type_anchors(SIX)
            traj.decode_all()
            traj.choose_tab("waypoint")

        if viewer_first:
            traj.choose_viewer(viewer_first)
            traj.choose_viewer("chimerax")

        drawings = self._drawings(traj)
        traj.decode()
        traj.rotate_view()

        return [body.get("iso_level") for body in drawings]

    def _levels_of_a_typed_path(
        self, traj: TrajectoryPage, *, after_the_waypoint_tab: bool
    ) -> list:
        """Direct tab, ChimeraX viewer alone: a typed path decoded and drawn, then turned
        with Rotate X; before, the waypoint tab's ten PC1 volumes rendered, or nothing.
        Returns the levels the drawing and the turn sent.
        """
        if after_the_waypoint_tab:
            traj.decode()

        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        drawings = self._drawings(traj)
        traj.decode_all()
        traj.rotate_view()

        return [body.get("iso_level") for body in drawings]

    def _level_of_a_reversed_typed_path(
        self, traj: TrajectoryPage, *, slice_viewer_first: bool
    ) -> float:
        """Direct tab: a typed path decoded and drawn with ChimeraX, reversed, and turned
        with Rotate X. The slice viewer, which brings the values of the decoded volumes
        into the page, is chosen before the drawing, or after the Reverse. Returns the
        level of the turn.
        """
        traj.choose_tab("direct")
        traj.type_anchors(SIX)

        if slice_viewer_first:
            traj.choose_viewer("slice")
            traj.decode_all()
            traj.choose_viewer("chimerax")

        traj.decode_all()
        traj.reverse()

        if not slice_viewer_first:
            traj.choose_viewer("slice")
            traj.choose_viewer("chimerax")

        drawings = self._drawings(traj)
        traj.rotate_view()

        return drawings[-1].get("iso_level")

    def _levels_of_the_direct_line(
        self, traj: TrajectoryPage, *, after_a_typed_path: bool
    ) -> list:
        """Direct tab, ChimeraX viewer alone: the line from PC1·1 to PC1·10 decoded and
        drawn, then turned with Rotate X; before, a typed path decoded and drawn and its
        indices removed, or nothing. Returns the levels the drawing and the turn sent.
        """
        traj.choose_tab("direct")

        if after_a_typed_path:
            traj.type_anchors(SIX)
            traj.decode_all()
            traj.remove_indices()

        drawings = self._drawings(traj)
        traj.decode_all()
        traj.rotate_view()

        return [body.get("iso_level") for body in drawings]

    @staticmethod
    def _levels_drawn_at(bodies: list, first: str, its_level: float) -> dict:
        """The level ChimeraX draws each volume of these catalog requests at: the
        request's, or, for a request that carries none, the level the server suggests
        for the request's first volume (for ``first``, ``its_level``).
        """
        levels = {}
        for body in bodies:
            level = body.get("iso_level")
            if level is None:
                begins = body["ids"][0]
                level = its_level if begins == first else f"{begins}'s"

            for volume in body["ids"]:
                levels[volume] = level

        return levels

    def test_the_level_does_not_depend_on_which_volume_arrives_first(self, traj):
        in_order = self._level_sent(traj, first_volume_arrives="first")
        traj.open()  # the page again, from the start
        assert self._level_sent(traj, first_volume_arrives="last") == in_order

    @pytest.mark.parametrize("change", CHANGES)
    def test_the_level_follows_the_volume_at_the_first_point(
        self, traj, browser_problems, change
    ):
        """The level is the one of the volume the path now begins with, whether the
        change came once the first volume was in, while it was still loading or before
        its reply failed, and the next redraw keeps it. (It stayed the level of PC1·1
        wherever the path put it, or of the volume first in when PC1·1 was taken off while
        loading; a late reply put the path from before the change back in the viewer, and
        a failed one left another set unloaded.)
        """
        browser_problems.allow(
            r"HTTP 500 POST /api/volume_viewer/analyze_volumes_batch"
        )
        before = self._level_sent(traj, first_volume_arrives="first")
        traj.open()
        after = self._level_sent(traj, first_volume_arrives="first", change=change)
        redraws = requests_to(traj, "chimerax_batch")
        traj.rotate_view()  # every image is drawn again
        traj.open()
        late = self._level_sent(traj, first_volume_arrives="last", change=change)
        traj.open()
        failed = self._level_sent(traj, first_volume_arrives="never", change=change)
        assert {
            "changed": after != before,
            "redrawn at": redraws[0]["iso_level"],
            "first volume late": late,
            "first volume failed": failed,
        } == {
            "changed": True,
            "redrawn at": after,
            "first volume late": after,
            "first volume failed": after,
        }

    @pytest.mark.parametrize("change", CHANGES)
    def test_a_change_while_a_redraw_is_out_gives_the_level_of_one_after_it(
        self, traj, change
    ):
        """The level did not follow the change: the drawing after it kept the level from
        before, whether a redraw was out or not, and another set was drawn at the level
        of the set before.
        """
        rendered_at, after = self._level_redrawn(traj, change, during=False)
        traj.open()
        _, during = self._level_redrawn(traj, change, during=True)
        assert {
            "changed": after != rendered_at,
            "change during the redraw": during,
        } == {
            "changed": True,
            "change during the redraw": after,
        }

    def test_the_image_of_a_volume_drawn_alone_does_not_name_the_level_for_it(
        self, traj
    ):
        """A render of five volumes asks for PC1·1 to PC1·4, then for PC1·5 alone, both
        at PC1·1's level. After a Reverse the level stayed the one drawn before.
        """
        five = [f"PC1·{k}" for k in range(6, 11)]
        _, anew = self._level_drawn(
            traj, "reverse", loaded=True, drawn_before=False, taken_off=five
        )
        traj.open()
        rendered_at, after = self._level_drawn(
            traj, "reverse", loaded=True, drawn_before=True, taken_off=five
        )
        assert {"changed": after != rendered_at, "drawn after a render": after} == {
            "changed": True,
            "drawn after a render": anew,
        }

    @pytest.mark.parametrize(
        "loaded", [False, True], ids=["no volume in the page", "volumes loaded"]
    )
    @pytest.mark.parametrize("change", CHANGES)
    def test_a_change_in_the_chimerax_viewer_gives_the_level_of_the_path_drawn_anew(
        self, traj, change, loaded
    ):
        """The change made once the images are drawn gives the level the changed path
        gets when nothing was drawn before. With no values of its first volume in the page
        that is the level the server suggests for it. (The level stayed the one of the
        drawing before the change.)
        """
        _, anew = self._level_drawn(traj, change, loaded=loaded, drawn_before=False)
        traj.open()
        rendered_at, after = self._level_drawn(
            traj, change, loaded=loaded, drawn_before=True
        )
        assert {"changed": after != rendered_at, "drawn after a render": after} == {
            "changed": True,
            "drawn after a render": anew,
        }

    @pytest.mark.parametrize("viewer", ["chimerax", "slice"])
    @pytest.mark.parametrize("change", CHANGES[:2])
    def test_the_level_slider_stays_with_the_images_until_they_are_drawn_again(
        self, traj, change, viewer
    ):
        """In the ChimeraX viewer the level slider shows the level of the images on
        screen. After the change it keeps its place until the next drawing, whose first
        reply brings the changed path's level, shown on the range of the path's first
        volume; then it keeps that place while the rest of the drawing comes. A new level
        may leave it in place: the slider has 101 places. (A Reverse or a waypoint taken
        off, in that viewer or in the slice viewer, moved it at once, over images still
        drawn at the level before; each reply of a drawing put it on the range of its own
        first volume, which could move it within a drawing at one level. Another set hides
        the slider until it is drawn.)
        """
        renders = requests_to(traj, "chimerax_batch")
        replies = []
        traj.page.on(
            "response",
            lambda r: replies.append(r) if "chimerax_batch" in r.url else None,
        )
        traj.choose_viewer("slice")
        traj.settle()
        traj.choose_viewer("chimerax")
        traj.decode()
        drawn, drawn_at = traj.state("level_slider")["level_slider"], renders[-1]
        traj.choose_viewer(viewer)
        self._put_another_volume_first(traj, change)
        traj.choose_viewer("chimerax")
        changed = traj.state("level_slider")["level_slider"]
        before = len(replies)
        asked = []

        def second(request) -> bool:
            asked.append(request)

            return len(asked) == 2

        # The drawing asks for a few volumes at a time, one request after the other:
        # while its second request is held, the reply for the first is in.
        with HeldReplies(traj.page, _CATALOG_RENDER, second) as held:
            with traj.overlapping():
                self._draw_again(traj, change)
            held.wait_for(1)
            first_in = traj.state("level_slider")["level_slider"]
        traj.settle()
        level = renders[-1]["iso_level"]
        assert {
            "after the change": changed,
            "drawn at another level": level != drawn_at["iso_level"],
            "once the first images are in": first_in,
            "once all are in": traj.state("level_slider")["level_slider"],
        } == {
            "after the change": drawn,
            "drawn at another level": True,
            "once the first images are in": self._slider_place(
                level, replies[before].json()["iso_range"]
            ),
            "once all are in": first_in,
        }

    def test_a_level_set_while_the_first_volume_loads_is_kept(self, traj):
        """The first volume, when it arrives, does not take back the user's level. The
        ChimeraX viewer stops the slice viewer's load: the level is set there, and the
        first volume comes when the slice viewer is chosen again.
        """
        renders = requests_to(traj, "chimerax_batch")
        n = traj.state("ticks")["ticks"]
        with HeldReplies(traj.page, _CATALOG_VOLUME, _asks_for("pc1:0")) as held:
            with traj.overlapping():
                traj.choose_viewer("slice")
            held.wait_for(1)
            traj.wait_state(f"s.viewer_message.indexOf('Loading {n - 1}/{n} ') === 0")
            with traj.overlapping():
                traj.choose_viewer("chimerax")
                traj.decode()
            traj.wait_state("s.showing === 'image' && !s.pending_ticks")
            with HeldReplies(traj.page, _CATALOG_RENDER) as render:
                traj.move_slider("#vslice-iso-level", -10)
                render.wait_for(1)
                level = _body(render.requests[0])["iso_level"]
        traj.settle()
        traj.choose_viewer("slice")
        assert traj.state("ready")["ready"] == [True] * n  # the first volume is in
        traj.choose_viewer("chimerax")
        traj.rotate_view()  # every image is drawn again
        assert renders[-1]["iso_level"] == level

    @pytest.mark.parametrize(
        "drawing", ["a volume added", "a volume added after a turn failed"]
    )
    def test_a_drawing_that_leaves_out_the_first_point_sends_the_level_on_screen(
        self, traj, browser_problems, drawing
    ):
        """ChimeraX viewer alone, the path drawn and then reversed. A drawing whose
        request does not begin with the path's first point (a volume put back at the
        end, drawn alone: PC1·1, taken off before the path was drawn) is drawn at the
        level of the images on screen, also after a turn that asked for the first
        point's level failed.
        """
        browser_problems.allow(
            r"HTTP 500 POST /api/volume_viewer/analyze_volumes_chimerax_batch"
        )
        traj.show_individual_volumes()
        traj.toggle_volume("PC1·1")
        drawings = self._drawings(traj)
        traj.decode_all()
        on_screen = drawings[-1]["iso_level"]
        traj.reverse()

        if drawing == "a volume added after a turn failed":
            with HeldReplies(traj.page, _CATALOG_RENDER) as held:
                with traj.overlapping():
                    traj.rotate_view()
                held.wait_for(1)
                held.fail(0)
            traj.settle()

        before = len(drawings)
        # A reversed path is its Original order turned. A volume new to the path goes
        # last in that order, first on screen; PC1·1, put back beside its set in index
        # order, goes before PC1·2: at the end.
        listed = traj.state("list_ids")["list_ids"]

        if not traj.state("picker")["picker"]:
            traj.show_individual_volumes()

        traj.toggle_volume("PC1·1")
        assert traj.state("list_ids")["list_ids"] == [*listed, "PC1·1"]
        traj.decode()
        sent = {body.get("iso_level") for body in drawings[before:]}
        assert {"level on screen": on_screen is not None, "levels sent": sent} == {
            "level on screen": True,
            "levels sent": {on_screen},
        }

    def test_a_reverse_while_an_end_of_the_direct_line_loads_turns_its_ends(self, traj):
        """Direct tab, slice viewer: Reverse while the line's first end, PC1·1, is still
        loading. (Its late reply put the path from before back in the viewer, PC1·1
        first, and the level, the first point's, depended on which end came first.)
        """
        in_order = self._level_on_the_direct_line(traj, first_end_late=False)
        traj.open()
        late = self._level_on_the_direct_line(traj, first_end_late=True)
        assert {"in order": in_order, "first end late": late} == {
            "in order": ("PC1 vol10", in_order[1]),
            "first end late": ("PC1 vol10", in_order[1]),
        }

    def test_on_the_direct_tab_a_turn_after_a_reverse_has_the_new_first_points_level(
        self, traj
    ):
        """Direct tab, ChimeraX viewer alone: the line, whose ends' levels differ
        clearly (PC1·1's 0.143, PC1·10's 0.127), reversed after its decode and turned.
        The turn draws the ends with the decoded volumes, at the new first point's
        level, as when the line was reversed before its decode. A typed path, drawn
        again from its decode alone, may still keep the old first point's level, but
        its levels, those of two decoded stand-in volumes, are too close to show that
        for sure (rows 52 and 84: 57.537434 and 57.537448). (The turn drew the decode's
        volumes alone, at the level the page had: nothing asked for the new first
        point's level.)
        """
        reversed_first = self._level_on_the_direct_tab(traj, reverse_first=True)
        traj.open()
        reversed_after = self._level_on_the_direct_tab(traj, reverse_first=False)
        assert reversed_after == reversed_first

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "ChimeraX viewer alone: PC1·1, taken off the path before anything was drawn "
            "and put back, is rendered alone ('Render 1 volume') with no level. The render "
            "asks for PC1·1's level, its reply's becomes the path's, and the nine others "
            "stay drawn at PC1·2's under it."
        ),
    )
    def test_the_first_volume_drawn_alone_is_drawn_at_the_level_on_screen(self, traj):
        """ChimeraX viewer alone. PC1·1 taken off the path before anything is drawn and
        the nine others rendered, then put back and rendered alone ("Render 1 volume"):
        it is drawn at the level of the nine on screen. The next drawing of every image
        draws the ten at PC1·1's level, the one they get on a page that drew nothing
        before.
        """
        drawings = self._drawings(traj)
        traj.decode()
        whole = drawings[-1]["iso_level"]
        traj.open()
        drawings = self._drawings(traj)
        traj.show_individual_volumes()
        traj.toggle_volume("PC1·1")
        traj.decode()
        on_screen = drawings[-1]["iso_level"]
        traj.toggle_volume("PC1·1")
        traj.decode()
        alone = drawings[-1]
        turned = len(drawings)
        traj.rotate_view()
        assert {
            "drawn alone": (alone["ids"], alone.get("iso_level")),
            "every image drawn again": self._levels_drawn_at(
                drawings[turned:], "pc1:0", whole
            ),
        } == {
            "drawn alone": (["pc1:0"], on_screen),
            "every image drawn again": {f"pc1:{i}": whole for i in range(10)},
        }

    def test_a_turn_reversed_back_while_it_asks_for_the_level_is_drawn_at_one_level(
        self, traj
    ):
        """ChimeraX viewer alone, the path drawn and reversed; Rotate X, and Reverse
        again while the turn's first request, which asks for PC1·10's level, is out:
        every image ends drawn at PC1·1's level, the level of the path's first point
        again.
        """
        drawings = self._drawings(traj)
        traj.decode()
        whole = drawings[-1]["iso_level"]
        traj.reverse()
        turned = len(drawings)
        with HeldReplies(traj.page, _CATALOG_RENDER) as held:
            with traj.overlapping():
                traj.rotate_view()
            held.wait_for(1)
            with traj.overlapping():
                traj.reverse()
            held.release()
        traj.settle()

        assert self._levels_drawn_at(drawings[turned:], "pc1:0", whole) == {
            f"pc1:{i}": whole for i in range(10)
        }

    @pytest.mark.parametrize(
        "viewer_first",
        ["", "slice", "vtk"],
        ids=["ChimeraX viewer alone", "slice viewer first", "3-D viewer first"],
    )
    def test_after_a_typed_path_the_waypoint_tab_is_drawn_at_its_first_volumes_level(
        self, traj, viewer_first
    ):
        """A typed path decoded and drawn on the direct tab with ChimeraX alone, then the
        waypoint tab's volumes rendered and turned: at the levels they get on a page that
        drew nothing before. (They were drawn at the typed path's level.)
        """
        fresh = self._levels_on_the_waypoint_tab(
            traj, after_a_typed_path=False, viewer_first=viewer_first
        )
        traj.open()
        after = self._levels_on_the_waypoint_tab(
            traj, after_a_typed_path=True, viewer_first=viewer_first
        )
        assert after == fresh

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "Direct tab, ChimeraX viewer alone: a typed path decoded and drawn after the "
            "waypoint tab's volumes were rendered is drawn, and turned, at their level "
            "(PC1·1's), not at the one the server suggests for its first point. The page "
            "asks the server for the level of a catalog first point only: the drawing "
            "of a decoded path sends the level the page has, and is drawn at it."
        ),
    )
    def test_after_the_waypoint_tab_a_typed_path_is_drawn_at_its_first_points_level(
        self, traj
    ):
        fresh = self._levels_of_a_typed_path(traj, after_the_waypoint_tab=False)
        traj.open()
        assert self._levels_of_a_typed_path(traj, after_the_waypoint_tab=True) == fresh

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "Direct tab, a typed path drawn with ChimeraX alone and reversed, then shown "
            "in the slice viewer: the next drawing keeps the old first point's level. A "
            "decoded path's reply names no volume (the server suggests the level of the "
            "first volume it decoded), and the page takes that level for the first "
            "point's once that point's values come into the page: after the Reverse, "
            "for the new first point's."
        ),
    )
    def test_a_reversed_typed_path_seen_in_the_slice_viewer_has_its_first_points_level(
        self, traj
    ):
        """As when the slice viewer was chosen before the path was drawn. (In the
        stand-in the values of every decoded volume suggest the same level, so this tells
        the old first point's level, the server's, from a level the page suggests, but
        not which point's values the page took it from.)
        """
        before = self._level_of_a_reversed_typed_path(traj, slice_viewer_first=True)
        traj.open()
        after = self._level_of_a_reversed_typed_path(traj, slice_viewer_first=False)
        assert after == before

    def test_after_a_typed_path_the_direct_line_is_drawn_at_its_first_volumes_level(
        self, traj
    ):
        """A typed path decoded and drawn on the direct tab with ChimeraX alone and its
        indices removed, then the line from PC1·1 to PC1·10 decoded, drawn and turned: at
        the levels it gets on a page that drew nothing before. (It was drawn at the
        typed path's level.)
        """
        fresh = self._levels_of_the_direct_line(traj, after_a_typed_path=False)
        traj.open()
        after = self._levels_of_the_direct_line(traj, after_a_typed_path=True)
        assert after == fresh
