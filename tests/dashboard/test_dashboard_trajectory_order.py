"""The trajectory creator as a user drives it: the anchor visit order.

After the visit order is changed (Original order, Inexact, Exact, Reverse), at each slider
position the volume of the path point marked there: for the PC1 set, typed waypoints and the
points added between them, and for the direct tab's line; decoded volumes follow the order,
and an order that cannot be exact says so.

The server decodes and renders with the stand-ins of ``tests/dashboard/stand_ins.py`` (every
image and every saved volume names what it stands for). The page as it opens, its tabs and
its path are driven in ``test_dashboard_trajectory_page.py``, its viewers, files and failures
in ``test_dashboard_trajectory_viewers.py``, overlapping requests and late replies in
``test_dashboard_trajectory_overlaps.py``, and a run without its PC1 volume files in
``test_dashboard_trajectory_no_pc1_volumes.py``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from cryodrgn.dashboard.volume_slice_viewer import (
    discover_analyze_volume_catalog,
    discover_analyze_volume_markers,
)
from tests.dashboard.browser_support import HeldReplies
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import catalog_identity, stand_in_dashboard
from tests.dashboard.trajectory_page_support import (
    AT_REST,
    FIVE,
    PC1,
    SIX,
    VISITED,
    _CATALOG_RENDER,
    _VOLUMES,
    _body,
    _first,
    a_set_chosen_while_the_decode_loads,
    decode_button,
    disagreements,
    linked_run,
    named,
    particles_passed,
    path_particles,
    plain_particles,
    requests_to,
)

pytestmark = pytest.mark.dashboard


# Eleven anchors: the exact order of 10 to 20 anchors comes from another solver (Held-Karp).
ELEVEN = [60, 23, 28, 24, 50, 69, 93, 41, 52, 63, 55]
ORDERS = pytest.mark.parametrize("order", ["heuristic", "exact"])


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
def own_run(dashboard_workdir, dashboard_experiment, tmp_path) -> str:
    """The fixture run as a folder that is this test's own (see ``linked_run``)."""
    return linked_run(dashboard_workdir, tmp_path / "run", dashboard_experiment.epoch)


@pytest.fixture
def traj_on_own_run(browser_page, own_run):
    """The trajectory creator on ``own_run``, for the journeys that save files."""
    with stand_in_dashboard(own_run) as server:
        yield TrajectoryPage(browser_page, server["url"], zdim=server["zdim"]).open()


@pytest.fixture(scope="module")
def pc1_volumes(dashboard_experiment) -> list:
    """The identity each PC1 catalog volume's stand-in image carries, in catalog order."""
    return [
        catalog_identity(entry["path"])
        for entry in discover_analyze_volume_catalog(dashboard_experiment)
        if entry["id"].startswith("pc1:")
    ]


@pytest.fixture(scope="module")
def pc2_volumes(dashboard_experiment) -> list:
    """The same for the PC2 catalog volumes."""
    return [
        catalog_identity(entry["path"])
        for entry in discover_analyze_volume_catalog(dashboard_experiment)
        if entry["id"].startswith("pc2:")
    ]


@pytest.fixture(scope="module")
def plot_xy(dashboard_experiment):
    """Each particle's position on the trajectory plot (PC1, PC2)."""
    return np.asarray(
        dashboard_experiment.plot_df[["PC1", "PC2"]].values, dtype=np.float64
    )


@pytest.fixture(scope="module")
def catalog(stand_in_server, dashboard_experiment):
    """The analyze catalog: per volume, its marker on the plot, its nearest particle, its
    label and the identity its stand-in render carries."""
    from cryodrgn.dashboard.app import create_app
    from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_catalog

    paths = {
        c["id"]: c["path"]
        for c in discover_analyze_volume_catalog(dashboard_experiment)
    }
    with create_app(workdir=stand_in_server["workdir"]).test_client() as client:
        markers = client.get(
            "/api/volume_viewer/analyze_markers?x=PC1&y=PC2"
        ).get_json()["markers"]
    return [
        {
            "xy": np.asarray(m["xy"], dtype=np.float64),
            "plot_row": int(m["plot_row"]),
            "label": m["label"],
            "hash": catalog_identity(paths[m["vol_id"]]),
        }
        for m in markers
    ]


def typed_particles_in_path_order(traj: TrajectoryPage, xy, anchors) -> list:
    return [row for row in path_particles(traj, xy, anchors) if row is not None]


def waypoint_disagreements(traj: TrajectoryPage, xy, anchors, catalog) -> list:
    """Waypoint tab: like ``disagreements``, for paths through catalog volumes and typed
    particles. The path may mark a catalog volume at its marker or at its nearest particle;
    both count as that volume."""
    names = [f"#{r}" for r in anchors] + [c["label"] for c in catalog] * 2
    keys = [("row", int(r)) for r in anchors] + [
        ("catalog", c["hash"]) for c in catalog
    ] * 2
    places = np.vstack(
        [xy[list(anchors)]]
        + [c["xy"][None] for c in catalog]
        + [xy[c["plot_row"]][None] for c in catalog]
    )
    by_hash = {c["hash"]: c["label"] for c in catalog}
    points = traj.path_xy()
    shown = traj.shown_volumes()
    problems = []
    if len(shown) != len(points):
        problems.append(
            f"{len(shown)} slider positions for a path of {len(points)} points"
        )
    for j, (point, ident) in enumerate(zip(points, shown)):
        # Several catalog volumes can share a nearest particle (K4 and PC1·2 do when
        # the fixture is trained on a GPU): any volume at the point counts.
        near = np.flatnonzero(np.linalg.norm(places - point, axis=1) < 5e-3)
        wants = {keys[k] for k in near}
        at = "/".join(dict.fromkeys(names[k] for k in near))
        where = f"position {j + 1}: path at {at or point.round(3).tolist()}"
        if ident.get("missing"):
            problems.append(f"{where}, shows no volume of its own")
            continue
        got = ("row", ident["row"]) if "row" in ident else ("catalog", ident["catalog"])
        if got not in wants:
            what = (
                f"#{got[1]}"
                if got[0] == "row"
                else by_hash.get(got[1], "an unknown catalog volume")
            )
            problems.append(f"{where}, shows {what}")
    return problems


# ---------------------------------------------------------------------------
# Journeys: the anchor visit order
# ---------------------------------------------------------------------------


class TestDecodedVolumesFollowTheVisitOrder:
    """Direct tab, typed anchors or the line, ChimeraX viewer: at every slider position
    the volume shown is the one decoded for the path point marked there, and the list of
    latent vectors agrees.
    """

    def agree(self, traj, plot_xy, anchors, visited=None) -> None:
        if visited is not None:
            assert path_particles(traj, plot_xy, anchors) == visited

        problems = disagreements(traj, plot_xy, anchors)
        assert not problems, "\n".join(problems)

    @ORDERS
    def test_volumes_decoded_first_are_reordered_with_the_anchors(
        self, traj, plot_xy, order
    ):
        """One press decodes every anchor. The rendered volumes then follow each visit
        order in the page, without decoding again, and a re-render (rotating the ChimeraX
        view renders every volume from the server's cache) keeps them in place.
        """
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        assert traj.decode_all() == 1
        self.agree(traj, plot_xy, SIX, visited=SIX)
        traj.choose_visit_order(order)
        self.agree(traj, plot_xy, SIX, visited=VISITED[order])
        traj.rotate_view("x")
        self.agree(traj, plot_xy, SIX, visited=VISITED[order])
        traj.choose_visit_order("preserve")
        self.agree(traj, plot_xy, SIX, visited=SIX)

    @pytest.mark.parametrize("change", ["reverse", "heuristic"])
    def test_chimerax_chosen_again_after_a_reordering_shows_each_points_volume(
        self, traj, plot_xy, change
    ):
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.decode_all()

        if change == "reverse":
            traj.reverse()
        else:
            traj.choose_visit_order(change)

        self.agree(traj, plot_xy, SIX)
        traj.choose_viewer("slice")
        traj.choose_viewer("chimerax")
        self.agree(traj, plot_xy, SIX)

    @ORDERS
    def test_volumes_decoded_after_a_reordering_follow_it(self, traj, plot_xy, order):
        """Original order brings back the typed order; the order chosen last is the one
        the decode uses.
        """
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.choose_visit_order(order)
        assert path_particles(traj, plot_xy, SIX) == VISITED[order]
        traj.choose_visit_order("preserve")
        assert path_particles(traj, plot_xy, SIX) == SIX
        traj.choose_visit_order(order)
        traj.decode_all()
        self.agree(traj, plot_xy, SIX, visited=VISITED[order])

    def test_volumes_decoded_after_a_reverse_and_through_eleven_anchors(
        self, traj, plot_xy, catalog
    ):
        """Reverse turns the path around; volumes decoded afterwards follow it. Then a new
        path of eleven anchors, in its exact shortest order.
        """
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.choose_visit_order("heuristic")
        traj.reverse()
        assert path_particles(traj, plot_xy, SIX) == VISITED["heuristic"][::-1]
        traj.decode_all()
        self.agree(traj, plot_xy, SIX)

        eleven = plain_particles(ELEVEN, catalog, len(plot_xy))
        traj.type_anchors(eleven)
        traj.choose_visit_order("exact")
        traj.decode_all()
        self.agree(traj, plot_xy, eleven)

    @pytest.mark.parametrize("given", ["typed", "imported"])
    def test_a_second_path_is_offered_whole(
        self, traj_on_own_run, own_run, dashboard_experiment, plot_xy, given
    ):
        """Anchors typed or read from a file after another path was decoded: none of
        their volumes is there yet. (The new points read the old path's volumes by
        position: five of the six looked ready, and the button offered one volume.)
        """
        traj = traj_on_own_run
        traj.choose_tab("direct")
        traj.type_anchors(FIVE)
        traj.decode_all()

        if given == "typed":
            traj.type_anchors(SIX)
        else:
            paths = Path(own_run, f"analyze.{dashboard_experiment.epoch}", "paths")
            paths.mkdir()
            (paths / "anchors.txt").write_text("\n".join(str(row) for row in SIX))
            traj.import_anchors("paths/anchors.txt")

        assert traj.state("decode", "ready") == {
            "decode": "Decode and render 6 volumes",
            "ready": [False] * 6,
        }
        assert traj.decode_all() == 1
        self.agree(traj, plot_xy, SIX, visited=SIX)

    @pytest.mark.parametrize("given", ["typed", "imported"])
    @pytest.mark.parametrize("centre", ["first", "last"])
    @pytest.mark.parametrize("decoded", ["the line", "six particles"])
    def test_a_kmeans_centre_among_new_anchors_shows_its_own_volume(
        self,
        traj_on_own_run,
        own_run,
        dashboard_experiment,
        decoded,
        centre,
        given,
    ):
        """The line, or six typed particles, decoded and rendered; then anchors typed or
        read from a file, one of them the particle of a k-means volume. Decoded, every
        position shows its own volume, the centre's too: put on as itself, it is decoded
        at its latent vector like the others. (No position showed an image, with every
        tick ready and nothing owed. Later the centre's position showed its k-means
        volume, which nothing decoded.)
        """
        traj = traj_on_own_run
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        rows = {"first": [centres[0], 7, 33], "last": [7, 33, 61, centres[1]]}[centre]
        traj.choose_tab("direct")

        if decoded == "six particles":
            traj.type_anchors(SIX)

        traj.decode_all()

        if given == "typed":
            traj.type_anchors(rows)
        else:
            paths = Path(own_run, f"analyze.{dashboard_experiment.epoch}", "paths")
            paths.mkdir()
            (paths / "anchors.txt").write_text("\n".join(str(row) for row in rows))
            traj.import_anchors("paths/anchors.txt")

        traj.decode_all()
        assert traj.state("ready", "decode") == {
            "ready": [True] * len(rows),
            "decode": "Decode and render volumes",
        }
        assert named(traj.shown_volumes()) == rows

    @pytest.mark.parametrize("how", ["reset", "remove indices"])
    def test_the_line_back_after_a_decoded_path_shows_its_own_volumes(
        self, traj, pc1_volumes, how
    ):
        """Reset or Remove indices after typed anchors were decoded: the line comes back
        as the tab opened with it, and decoded it shows PC1·1 and PC1·10 at its ends and
        its own points between. (It read the old path's volumes by position: three of
        its ten looked ready, and its ends showed #7 and #95.)
        """
        traj.choose_tab("direct")
        opened = traj.state("decode", "ready", "positions", "list_ids")
        traj.type_anchors(FIVE)
        traj.decode_all()

        if how == "reset":
            traj.reset()
        else:
            traj.remove_indices()

        assert traj.state("decode", "ready", "positions", "list_ids") == opened
        traj.decode_all()
        shown = traj.shown_volumes()
        assert named([shown[0], shown[-1]]) == [pc1_volumes[0], pc1_volumes[-1]]
        decoded_at = [volume.get("z") for volume in shown[1:-1]]
        assert None not in decoded_at, named(shown)
        listed = traj.state("list_z")["list_z"]
        np.testing.assert_allclose(decoded_at, listed[1:-1], atol=2e-3)

    @staticmethod
    def along_the_line(traj: TrajectoryPage, pc1_volumes) -> dict:
        """Whether the positions are ready, what the button offers, and at each position
        the volume shown there when it is clicked (``"nothing"`` at one not ready): a
        PC1 volume by its name, a decoded one by the positions of the list whose latent
        vector it was decoded at (``[k]`` at position k: its own).
        """
        state = traj.state("ready", "decode", "list_z")
        pc1 = dict(zip(pc1_volumes, PC1))
        shown = []
        for volume in traj.clicked_volumes():
            if "catalog" in volume:
                shown.append(pc1.get(volume["catalog"], "another catalog volume"))
            elif "z" in volume:
                gaps = np.abs(np.subtract(state["list_z"], volume["z"])).max(axis=1)
                shown.append([int(k) + 1 for k in np.flatnonzero(gaps < 2e-3)])
            else:
                shown.append("nothing")

        return {"ready": state["ready"], "decode": state["decode"], "shown": shown}

    @pytest.mark.parametrize(
        "snapped", [False, True], ids=["the line", "six points snapped to particles"]
    )
    def test_a_decoded_line_reversed_and_turned_shows_each_points_volume(
        self, traj, pc1_volumes, snapped
    ):
        """The line the tab opens with, or six points on it snapped to the nearest
        particles, decoded; then Reverse and a turn of the view, twice. After each turn
        every position is ready and shows the volume of the point listed there: PC1·10
        and PC1·1 at the ends of the reversed line, elsewhere the volume decoded at the
        listed latent vector. (A turn after the Reverse drew the decoded volumes in the
        order of the decode, the points between the ends having no id of their own.)
        """
        traj.choose_tab("direct")

        if snapped:
            traj.choose_points(6)
            traj.choose_interpolation("nearest")

        traj.decode_all()
        n = traj.state("ticks")["ticks"]

        def as_listed(reversed_path: bool) -> dict:
            shown = [[k] for k in range(1, n + 1)]

            if not snapped:
                ends = (PC1[-1], PC1[0]) if reversed_path else (PC1[0], PC1[-1])
                shown[0], shown[-1] = ends

            return {
                "ready": [True] * n,
                "decode": "Decode and render volumes",
                "shown": shown,
            }

        seen = {"decoded": self.along_the_line(traj, pc1_volumes)}
        for step, axis in [("reversed, turned", "x"), ("reversed back, turned", "y")]:
            traj.reverse()
            traj.rotate_view(axis)
            seen[step] = self.along_the_line(traj, pc1_volumes)

        assert seen == {
            "decoded": as_listed(False),
            "reversed, turned": as_listed(True),
            "reversed back, turned": as_listed(False),
        }

    def test_the_snapped_line_keeps_its_images_through_a_reverse(
        self, traj, pc1_volumes
    ):
        """Direct tab, six points of the line snapped to particles and decoded, then
        Reverse: every position is ready with its own point's volume, and nothing is
        owed. (Positions 2 to 5 lost their images, the slider skipped them, and the
        button offered 'Decode and render 4 volumes' for volumes the decode held.)
        """
        traj.choose_tab("direct")
        traj.choose_points(6)
        traj.choose_interpolation("nearest")
        traj.decode_all()
        traj.reverse()
        assert self.along_the_line(traj, pc1_volumes) == {
            "ready": [True] * 6,
            "decode": "Decode and render volumes",
            "shown": [[k] for k in range(1, 7)],
        }

    def test_a_particle_set_reversed_before_its_render_shows_each_points_volume(
        self, traj, catalog
    ):
        """The k-means set on the direct tab, reversed, then rendered: each position
        shows the k-means volume its label names, K5's first. (Each showed the volume
        of its mirror place on the path, K1's at K5's, as the render followed the set's
        own order.)
        """
        volumes = {c["label"]: c["hash"] for c in catalog}
        turned = [f"K{k}" for k in range(5, 0, -1)]
        traj.choose_tab("direct")
        traj.toggle_particle_set("kmeans")
        traj.reverse()
        traj.decode_all()
        assert {
            "positions": traj.state("positions")["positions"],
            "shown": named(traj.clicked_volumes()),
        } == {
            "positions": [f"Kmeans vol{name[1:]}" for name in turned],
            "shown": [volumes[name] for name in turned],
        }

    @pytest.mark.parametrize(
        "decoded, one_at_a_time",
        [
            pytest.param("typed anchors", False, id="typed anchors"),
            pytest.param("the line", False, id="the line"),
            pytest.param("typed anchors", True, id="typed anchors, one at a time"),
            pytest.param("the line", True, id="the line, one at a time"),
        ],
    )
    def test_the_pc1_set_after_a_decoded_path_shows_its_own_volumes(
        self, traj, pc1_volumes, decoded, one_at_a_time
    ):
        """The PC1 set chosen after a path was decoded, with its button or one volume at
        a time: its ten volumes are rendered, and nothing of the old path is shown.
        (After the set's render the old path's cache was rendered again onto the set's
        points by position: #7 to #95 at PC1·1 to PC1·5, or the line's points at PC1·2
        to PC1·9.)
        """
        traj.choose_tab("direct")

        if decoded == "typed anchors":
            traj.type_anchors(FIVE)

        traj.decode_all()

        if one_at_a_time:
            traj.show_individual_volumes()
            for label in PC1:
                traj.toggle_volume(label)
        else:
            traj.toggle_particle_set("pc1")

        traj.decode_all()
        assert named(traj.shown_volumes()) == pc1_volumes

    def test_a_set_chosen_while_the_lines_decode_loads_from_the_cache_shows_its_own(
        self, traj, pc2_volumes
    ):
        """The line decoded in the slice viewer, and the PC2 set chosen while the
        decoded volumes load from the cache. (The load, come back, put the line's points
        under PC2·2 to PC2·9, ready, and ChimeraX drew them there.)
        """
        traj.choose_tab("direct")
        assert a_set_chosen_while_the_decode_loads(traj, "pc2") == {
            "decode": "Decode and render volumes",
            "ready": [True] * 10,
            "error_line": "",
            "shown": pc2_volumes,
        }

    def test_the_waypoint_tab_chosen_while_the_lines_decode_loads_shows_its_own(
        self, traj, pc1_volumes
    ):
        """The line decoded in the slice viewer, and the waypoint tab chosen while the
        decoded volumes load from the cache: the slice viewer draws the PC1 volumes, as
        on the page opened in it, and ChimeraX shows them.
        """
        from_cache = lambda r: bool(_body(r).get("volumes_from_cache"))  # noqa: E731
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        with HeldReplies(traj.page, _VOLUMES, from_cache) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.choose_tab("waypoint")

        traj.settle()
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        back = {**traj.state("decode", "ready"), "cards": traj.slice_cards()}
        traj.choose_viewer("chimerax")
        traj.decode_all()
        shown = named(traj.shown_volumes())
        traj.open()  # the page again, from the start, in the slice viewer
        traj.choose_viewer("slice")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        assert {"back": back, "shown": shown} == {
            "back": {**traj.state("decode", "ready"), "cards": traj.slice_cards()},
            "shown": pc1_volumes,
        }

    @pytest.mark.parametrize(
        "decoded, pc1_off",
        [
            pytest.param("the line", False, id="the line"),
            pytest.param("the line", True, id="the line, PC1 taken off first"),
            pytest.param(
                "typed anchors", True, id="typed anchors, PC1 taken off first"
            ),
        ],
    )
    def test_the_waypoint_tab_after_a_decoded_path_shows_its_own_volumes(
        self, traj, pc1_volumes, decoded, pc1_off
    ):
        """A path decoded here, then the waypoint tab again: its PC1 set shows its own
        ten volumes, nothing of that path. (The path's volumes were shown there by
        position: the line's points at PC1·2 to PC1·9; or, once PC1 had been taken off
        in the waypoint tab, the line's two inner points at PC1·2 and PC1·3, or #7 to
        #95 at PC1·1 to PC1·5.)
        """
        if pc1_off:
            traj.toggle_particle_set("pc1")

        traj.choose_tab("direct")

        if decoded == "typed anchors":
            traj.type_anchors(FIVE)

        traj.decode_all()
        traj.choose_tab("waypoint")
        traj.decode_all()
        assert named(traj.shown_volumes()) == pc1_volumes

    @pytest.mark.parametrize(
        "pc1_off", [False, True], ids=["its session kept", "PC1 taken off first"]
    )
    def test_the_waypoint_tab_after_a_point_of_the_decoded_line_moved(
        self, traj, pc1_volumes, pc1_off
    ):
        """The line decoded, its middle point dragged, then the waypoint tab: its PC1
        set owes no decode, none of its inner volumes looks ready, and it shows its own
        ten. (The drag took the decode's cache id but left the line's other volumes, and
        the set took them by position: it offered to decode one volume and showed the
        line's points at PC1·2 to PC1·9 but the moved one's; or, once PC1 had been taken
        off, the line's #67 at PC1·4.)
        """
        if pc1_off:
            traj.toggle_particle_set("pc1")

        traj.choose_tab("direct")
        traj.decode_all()
        traj.drag_path_point(traj.state("path_points")["path_points"] // 2, 25, 15)
        traj.choose_tab("waypoint")
        offered = traj.state("decode", "ready")
        traj.decode_all()
        assert {
            "decodes": offered["decode"].startswith("Decode"),
            "inner ready": offered["ready"][1:-1],
            "shown": named(traj.shown_volumes()),
        } == {"decodes": False, "inner ready": [False] * 8, "shown": pc1_volumes}

    @pytest.mark.parametrize("answered_late", ["decode", "render"])
    def test_the_waypoint_tab_chosen_during_the_lines_decode_shows_its_own_volumes(
        self, traj, pc1_volumes, answered_late
    ):
        """The late reply is dropped, not reported: no 'Volume decode failed.'"""
        late = {
            "decode": lambda r: not _body(r).get("chimerax_rerender_only"),
            "render": lambda r: bool(_body(r).get("chimerax_rerender_only")),
        }[answered_late]
        traj.choose_tab("direct")
        with HeldReplies(traj.page, _VOLUMES, _first(late)) as held:
            with traj.overlapping():
                traj.decode()
                held.wait_for(1)
                traj.choose_tab("waypoint")

        traj.settle()
        traj.decode_all()
        assert {
            "shown": named(traj.shown_volumes()),
            **traj.state("error_line"),
        } == {"shown": pc1_volumes, "error_line": ""}

    @pytest.mark.parametrize("label", ["K1", "PC1·3"])
    @pytest.mark.parametrize("viewer", ["chimerax", "slice"])
    def test_one_volume_picked_on_the_decoded_line_leaves_it_decoded(
        self, traj, viewer, label
    ):
        """The line decoded, then one volume picked with its own button: the line stays
        on the plot (a path needs two volumes), and so does all that was decoded for it.
        """
        seen = {
            "chimerax": lambda: named(traj.shown_volumes()),
            "slice": traj.slice_cards,
        }[viewer]

        if viewer == "slice":
            traj.choose_viewer("slice")

        traj.choose_tab("direct")
        traj.decode_all()
        decoded = traj.state("decode", "ready", "positions", "path_points")
        shown = seen()
        traj.show_individual_volumes()
        traj.toggle_volume(label)
        assert traj.state("decode", "ready", "positions", "path_points") == decoded
        assert seen() == shown

    def test_anchors_typed_at_catalog_volumes_are_their_particles(
        self, traj, dashboard_experiment, plot_xy, catalog
    ):
        """A first anchor that is K1's particle is decoded on the first press with the
        other anchors, at its own latent vector: typed, it is the particle. So is a
        first anchor at which a PC volume is drawn (and no k-means centre): the list
        names it, with its own latent vector. (The first anchor at K1's particle showed
        K1's catalog volume.)
        """
        plain = plain_particles([52, 14, 0], catalog, len(plot_xy))
        k1_row = next(c["plot_row"] for c in catalog if c["label"] == "K1")
        traj.choose_tab("direct")
        traj.type_anchors([k1_row] + plain)
        traj.decode()
        shown = traj.shown_volumes()
        assert [volume.get("row") for volume in shown] == [k1_row] + plain

        kmeans_rows = {c["plot_row"] for c in catalog if c["label"].startswith("K")}
        pc_row = next(
            c["plot_row"]
            for c in catalog
            if c["label"].startswith("PC") and c["plot_row"] not in kmeans_rows
        )
        traj.type_anchors([pc_row] + plain)
        listed = traj.state("list_ids", "list_z")
        assert listed["list_ids"][0] == f"#{pc_row}", listed["list_ids"]
        own_z = [float(v) for v in dashboard_experiment.z[pc_row]]
        assert max(abs(a - b) for a, b in zip(listed["list_z"][0], own_z)) < 2e-3

    def test_a_particle_typed_again_is_on_the_path_once(self, traj, plot_xy, catalog):
        """Anchors typed with one of them again: a path visits each particle once, so
        it is on the path where it was typed first, with one volume to decode. (It was
        on the path twice, with a volume to decode at each.)
        """
        typed = plain_particles([52, 14, 0], catalog, len(plot_xy))
        traj.choose_tab("direct")
        traj.type_anchors([typed[0], typed[1], typed[0], typed[2]])
        assert traj.state("list_ids", "path_points", "decode") == {
            "list_ids": [f"#{row}" for row in typed],
            "path_points": 3,
            "decode": decode_button(3, 3),
        }

    def test_random_indices_and_inexact_keep_what_is_decoded(
        self, traj, catalog, plot_xy
    ):
        """The path the tab opens with, a Direct line, decoded; random indices added;
        then Inexact. The line's points are particles now, the ones nearest them, which
        the line decoded at its points between its ends: those show their volumes, and
        no other position at a particle without a volume of its own (a k-means centre
        has its k-means volume) is ready. (The line's particles owed their volumes
        again.) From a path of two points snapped to particles, decoded there, the two
        stay decoded, and the visit order, which used to stay pending, is applied.
        """

        def ready(now) -> int:
            return sum(now["ready"])

        def ready_at(now) -> set:
            return {
                int(i.lstrip("#")) for i, r in zip(now["list_ids"], now["ready"]) if r
            }

        centres = {c["plot_row"] for c in catalog if c["label"].startswith("K")}
        traj.choose_tab("direct")
        traj.decode_all()
        before = traj.state("ready")
        assert len(before["ready"]) >= 2 and all(before["ready"]), before
        decoded = set(particles_passed(traj, plot_xy)[1:-1]) - centres
        traj.add_random_indices()
        added = traj.state("ready", "list_ids")
        assert len(added["ready"]) == len(before["ready"]) + 10, (before, added)
        assert ready_at(added) - centres == decoded, added
        traj.choose_visit_order("heuristic")
        ordered = traj.state("ready", "list_ids")
        assert ready_at(ordered) - centres == decoded, ordered

        traj.reset()
        traj.choose_points(2)
        traj.choose_interpolation("nearest")
        traj.decode_all()
        before = traj.state("ready")
        assert before == {"ready": [True, True]}
        traj.add_random_indices()
        traj.choose_visit_order("heuristic")
        after = traj.state("ready", "visit_order", "busy")
        assert ready(after) >= 2, after
        assert (after["visit_order"], after["busy"]) == ("heuristic", [])

    @pytest.mark.parametrize("first", ["random indices", "visit order"])
    @ORDERS
    def test_random_indices_on_the_kmeans_set_in_the_direct_tab_keep_its_volumes(
        self, traj, plot_xy, catalog, order, first
    ):
        """The k-means set chosen in the direct tab and rendered; random indices added
        and a visit order chosen (one or the other first), then Decode: each position
        shows the volume of its point, a k-means volume or a random particle's decode.
        """
        traj.choose_tab("direct")
        traj.toggle_particle_set("kmeans")
        traj.decode_all()

        if first == "visit order":
            traj.choose_visit_order(order)
            traj.add_random_indices()
        else:
            traj.add_random_indices()
            traj.choose_visit_order(order)

        traj.decode_all()
        listed = traj.state("list_ids")["list_ids"]
        drawn = [int(i.lstrip("#")) for i in listed if i.startswith("#")]
        problems = waypoint_disagreements(traj, plot_xy, drawn, catalog)
        assert not problems, "\n".join(problems)


class TestWaypointVolumesFollowTheVisitOrder:
    """Waypoint tab: the ten PC1 catalog volumes the page opens with, plus six typed
    particles, rendered with ChimeraX, then reordered."""

    def agree(self, traj, plot_xy, catalog) -> None:
        problems = waypoint_disagreements(traj, plot_xy, SIX, catalog)
        assert not problems, "\n".join(problems)

    @ORDERS
    def test_volumes_rendered_first_are_reordered_with_the_waypoints(
        self, traj, plot_xy, catalog, order
    ):
        """Rendered, reordered, rendered again after a rotation, reversed: the volumes stay
        with their waypoints, and Reverse turns the list with the path. Changing the viewer
        then does not pack the slider back into catalog order."""
        traj.type_anchors(SIX)
        traj.decode_all()
        self.agree(traj, plot_xy, catalog)
        traj.choose_visit_order(order)
        self.agree(traj, plot_xy, catalog)
        traj.rotate_view("x")
        self.agree(traj, plot_xy, catalog)

        listed = traj.state("list_ids")["list_ids"]
        traj.reverse()
        assert traj.state("list_ids")["list_ids"] == listed[::-1]
        self.agree(traj, plot_xy, catalog)

        traj.choose_viewer("vtk")
        positions = traj.state("positions")["positions"]
        assert any(label.startswith("PC1") for label in positions), positions
        traj.choose_viewer("slice")
        assert traj.state("positions")["positions"] == positions

    @pytest.mark.parametrize("drawing", ["render", "turn"], ids=["Render", "Rotate X"])
    def test_a_reverse_while_the_volumes_are_drawn_shows_each_points_volume(
        self, traj, catalog, drawing
    ):
        """A point added along the line between each two PC1 volumes, then Reverse while
        the volumes are drawn: by the first Render, or by Rotate X after it. Once what is
        owed is drawn, each position shows the volume of the point the list names there
        (read by clicking each position): a PC1 volume's file, or the volume decoded at
        a particle added, a k-means centre's too (added along the line it is a particle
        like the others, and showed its k-means volume).
        """
        labels = {c["hash"]: c["label"] for c in catalog}
        volumes = {c["label"]: c["hash"] for c in catalog}

        def own(name: str):
            if name in volumes:
                return volumes[name]

            return int(name.lstrip("#"))

        def label(volume) -> str:
            return labels.get(
                volume, f"#{volume}" if isinstance(volume, int) else volume
            )

        traj.add_points("line", 1)

        if drawing == "turn":
            traj.decode_all()

        with HeldReplies(traj.page, _CATALOG_RENDER) as held, traj.overlapping():
            if drawing == "turn":
                traj.rotate_view("x")
            else:
                traj.decode()

            held.wait_for(1)
            traj.reverse()
            traj.wait_state("s.positions[0] === 'PC1 vol10'")

        traj.settle()
        traj.decode_all()
        listed = traj.state("list_ids")["list_ids"]
        shown = named(traj.clicked_volumes())
        assert {
            "first": listed[0],
            "positions": len(shown),
            "showing another volume": [
                f"position {j + 1}: {name}, shows {label(volume)}"
                for j, (name, volume) in enumerate(zip(listed, shown))
                if volume != own(name)
            ],
        } == {"first": "PC1·10", "positions": len(listed), "showing another volume": []}

    @pytest.mark.parametrize("typed", [FIVE, SIX], ids=["others", "the_same"])
    @pytest.mark.parametrize("order", ["preserve", "heuristic"])
    def test_waypoints_typed_after_a_reset_show_their_own_volumes(
        self, traj, pc1_volumes, order, typed
    ):
        """Rendered, then Reset and particles typed. The first ones' decode stayed, and
        the particles typed read it by position: other ones looked decoded, then showed
        the first ones' volumes, or none; the same ones looked decoded too, all or in
        part ('Render 6 volumes', or 'Decode 3 volumes and render 6 volumes' in the
        Inexact order).
        """
        traj.type_anchors(SIX)
        traj.choose_visit_order(order)
        traj.decode()
        traj.reset()
        traj.type_anchors(typed)
        assert traj.state("decode", "ready") == {
            "decode": f"Decode and render {len(typed)} volumes",
            "ready": [True] * 10 + [False] * len(typed),
        }
        traj.decode()
        assert named(traj.shown_volumes()) == pc1_volumes + typed

    def test_particles_typed_after_the_other_set_is_taken_off_show_their_own_volumes(
        self, traj, pc1_volumes
    ):
        """Six particles typed and decoded, the Other set taken off, then five others
        typed: the five are owed, and decoded they show their own volumes. (The decode
        of the six stayed at their positions, and the five read it as theirs: 'Render 5
        volumes', then the first ones' volumes shown.)
        """
        traj.type_anchors(SIX)
        traj.decode()
        traj.toggle_particle_set("custom")
        traj.type_anchors(FIVE)
        assert traj.state("decode", "ready") == {
            "decode": "Decode and render 5 volumes",
            "ready": [True] * 10 + [False] * 5,
        }
        traj.decode()
        assert named(traj.shown_volumes()) == pc1_volumes + FIVE

    def test_a_reset_after_the_other_set_is_taken_off_shows_the_pc1_volumes(
        self, traj, pc1_volumes
    ):
        """Two particles visited among the PC1 volumes and decoded, the Other set taken
        off, then Reset. Taking the set off had moved the decode's slots to PC1
        positions; Reset kept it, and Rotate drew the two particles there.
        """
        traj.type_anchors([52, 14])
        traj.choose_visit_order("heuristic")
        traj.decode()
        traj.toggle_particle_set("custom")
        traj.reset()
        traj.decode_all()
        traj.rotate_view("x")
        assert named(traj.shown_volumes()) == pc1_volumes

    @ORDERS
    def test_volumes_decoded_after_a_reordering_follow_it(
        self, traj, plot_xy, catalog, order
    ):
        """Typed indices stay in the typed order under Original order, including after
        another order has rearranged the path.
        """
        traj.type_anchors(SIX)
        assert typed_particles_in_path_order(traj, plot_xy, SIX) == SIX
        traj.choose_visit_order(order)
        assert typed_particles_in_path_order(traj, plot_xy, SIX) != SIX
        traj.choose_visit_order("preserve")
        assert typed_particles_in_path_order(traj, plot_xy, SIX) == SIX
        traj.choose_visit_order(order)
        traj.decode_all()
        self.agree(traj, plot_xy, catalog)

    def test_another_particle_set_after_the_decode_shows_its_own_volumes(
        self, traj, plot_xy, catalog
    ):
        """The k-means set instead of PC1 once all was decoded: the typed particles follow
        its five volumes, each position showing its own. One press renders the five.
        """
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.toggle_particle_set("kmeans")
        traj.decode()
        self.agree(traj, plot_xy, catalog)

    def test_particles_typed_again_after_another_set_are_turned_too(self, traj):
        """All decoded, Other taken off, the k-means set rendered, then the six typed
        again and what they owe decoded: Rotate turns them with the k-means volumes.
        (Rotate asked to turn the decode only: no k-means volume was turned.)
        """
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.toggle_particle_set("custom")
        traj.toggle_particle_set("kmeans")
        traj.decode_all()
        traj.type_anchors(SIX)
        traj.decode_all()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turned = [body for body in asked if body.get("view_turns")]
        assert {
            "all turned": len(turned) == len([body for body in asked if body]),
            "catalog": sorted(i for body in turned for i in body.get("ids", [])),
            "decoded": any(body.get("chimerax_rerender_only") for body in turned),
        } == {
            "all turned": True,
            "catalog": [f"kmeans:{k}" for k in range(5)],
            "decoded": True,
        }
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    def test_particles_typed_again_after_a_visit_to_the_direct_tab_are_turned(
        self, traj
    ):
        """PC1 taken off, the six typed and decoded, the Other set taken off, the direct
        tab and back (the page brings PC1 back), PC1 taken off, the six typed again and
        what they owe decoded: Rotate turns them.
        """
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.toggle_particle_set("custom")
        traj.choose_tab("direct")
        traj.choose_tab("waypoint")
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turned = [body for body in asked if body.get("view_turns")]
        assert {
            "all turned": len(turned) == len([body for body in asked if body]),
            "decoded": any(body.get("chimerax_rerender_only") for body in turned),
        } == {"all turned": True, "decoded": True}
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.parametrize(
        "again",
        [SIX, SIX[::-1], SIX[:2]],
        ids=["the same", "in another order", "some of them"],
    )
    @pytest.mark.parametrize(
        "before", ["typed once", "typed alone, one visit", "typed alone, two visits"]
    )
    def test_particles_typed_again_beside_the_pc1_set_keep_it_on_the_path(
        self, traj, plot_xy, catalog, before, again
    ):
        """The six typed again beside the PC1 set (the same, in another order, or only
        some of them): after typing them there once, or after typing them alone (PC1
        taken off) and decoding them, a visit to the direct tab with its line decoded
        (on that visit, or on a second one), and PC1 chosen again back here. The
        path keeps the set, the error line says why, and with what is owed decoded,
        each position shows its own volume. (Typed again, the six became the path alone
        while the slider kept the set's positions: a decode asked for positions the path
        did not have, or the volumes were shown at other positions.)
        """
        if before == "typed once":
            traj.type_anchors(SIX)
        else:
            traj.toggle_particle_set("pc1")
            traj.type_anchors(SIX)
            traj.decode_all()
            if before.endswith("two visits"):
                traj.choose_tab("direct")
                traj.choose_tab("waypoint")

            traj.choose_tab("direct")
            traj.decode_all()
            traj.choose_tab("waypoint")
            traj.toggle_particle_set("pc1")

        notice = (
            "These particles are already on the path: typing them again cannot "
            "reorder or remove them; use the visit order or the Other row."
        )
        traj.type_anchors(again)
        assert traj.state("error_line") == {"error_line": notice}
        traj.decode_all()
        state = traj.state("decode", "ready", "error_line")

        if state["error_line"] == notice:  # it stays until the path changes
            state["error_line"] = ""

        assert state == {
            "decode": "Decode and render volumes",
            "ready": [True] * 16,
            "error_line": "",
        }
        self.agree(traj, plot_xy, catalog)

    @pytest.mark.parametrize(
        "there",
        [
            "nothing done",
            "the k-means set chosen",
            "its line decoded",
            "its line decoded, a point then dragged",
            "particles typed and decoded",
            "a Reset",
            "its line decoded, then a Reset",
        ],
    )
    def test_particles_typed_alone_come_back_as_left_after_the_direct_tab(
        self, traj, there
    ):
        """PC1 taken off, the six typed and decoded, the direct tab (nothing done there,
        the k-means set chosen, a decode of its own, also with a point of its line
        dragged after it, or a Reset) and back: the six come back as they were left,
        decoded, and Rotate turns them. (The page chose PC1 again, or the k-means set
        chosen there, beside the six or, after a Reset there, in their place, and owed a
        render or a decode.)
        """
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        shown = ("particle_sets", "path_xy", "positions", "ready", "decode")
        left = traj.state(*shown)
        traj.choose_tab("direct")

        if there == "the k-means set chosen":
            traj.toggle_particle_set("kmeans")

        if there.startswith("particles typed"):
            traj.type_anchors([3, 7, 11])

        if "decoded" in there:
            traj.decode_all()

        if there.endswith("dragged"):
            traj.drag_path_point(traj.state("path_points")["path_points"] // 2, 25, 15)

        if there.endswith("Reset"):
            traj.reset()

        traj.choose_tab("waypoint")
        assert traj.state(*shown) == left
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turned = [body for body in asked if body.get("view_turns")]
        assert {
            "all turned": len(turned) == len([body for body in asked if body]),
            "decoded": any(body.get("chimerax_rerender_only") for body in turned),
        } == {"all turned": True, "decoded": True}
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.parametrize("decoded", [False, True], ids=["owed", "decoded"])
    @pytest.mark.parametrize(
        "row, other",
        [(14, "Other (some)"), (52, "Other (some)"), (None, "Other")],
        ids=["a particle off the line", "the line's first end", "the Other set"],
    )
    def test_particles_kept_from_the_waypoint_tab_leave_the_direct_line_as_it_was(
        self, traj, decoded, row, other
    ):
        """PC1 taken off, the six typed and decoded, the direct tab (its line decoded
        there, or owing its inner points), then in Particle Sets one of the six taken
        off and put back (14, which the line does not pass, or 52, its first end), or
        the Other set: the button goes off and on, and the line keeps its positions and
        its volumes. (A particle taken off left the slider a position short of the line,
        and most of these clicks dropped volumes of the line, the Other set all of
        them.)
        """
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.choose_tab("direct")
        traj.show_individual_volumes()

        if decoded:
            traj.decode_all()

        shown = ("path_xy", "positions", "ready", "decode")
        line, menu = traj.state(*shown), traj.state("particle_sets")
        buttons = traj.state("picker")["picker"]
        labels = {b["row"]: b["label"] for b in buttons if b["row"] is not None}
        states = []
        for _ in ("off", "on"):
            if row is None:
                traj.toggle_particle_set("custom")
            else:
                traj.toggle_volume(labels[row])

            states.append(traj.state(*shown, "particle_sets"))

        assert states == [
            {**line, "particle_sets": menu["particle_sets"][:-1] + [other]},
            {**line, **menu},
        ]

    def test_a_catalog_volume_taken_off_after_the_decode_keeps_each_volume_in_place(
        self, traj, plot_xy, catalog
    ):
        """PC1·5 taken off once PC1 and the typed particles were decoded, then Rotate:
        each position still shows its own volume. (The decode's cache kept the positions
        it was decoded at, so Rotate drew each typed particle one position late: #14's
        position showed #52, #0's showed #14, and so on.)
        """
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.show_individual_volumes()
        traj.toggle_volume("PC1·5")
        traj.rotate_view("x")
        self.agree(traj, plot_xy, catalog)

    def test_points_added_along_the_line_after_a_reverse_are_all_decoded(self, traj):
        """Six typed particles decoded and rendered, the path reversed, then points
        added along the line and Decode pressed until it owes nothing: every position
        is ready. (Three of the new points counted as decoded, so the decode left them
        out and each later press rendered the decode again: "Render 3 volumes" stayed
        owed and their ticks never became ready.)
        """
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.reverse()
        traj.add_points("line", 1)
        traj.decode_all()
        state = traj.state("ready", "decode")
        assert state == {
            "ready": [True] * len(state["ready"]),
            "decode": "Decode and render volumes",
        }

    @pytest.mark.parametrize("added", ["PC2·1", "points along the line"])
    def test_an_addition_after_a_reverse_keeps_it(self, traj, added):
        """The PC1 set alone, reversed, then one volume more or points between the
        waypoints: the PC1 volumes stay in the reversed order, as they do through a
        graph traversal run again, and a volume more takes its place in the Original
        order turned, first. (Both put the waypoints back in Original order, PC1·1
        first.)
        """
        traj.reverse()
        assert traj.state("list_ids")["list_ids"] == PC1[::-1]

        if added == "PC2·1":
            traj.show_individual_volumes()
            traj.toggle_volume("PC2·1")
            assert traj.state("list_ids")["list_ids"] == ["PC2·1", *PC1[::-1]]
        else:
            traj.add_points("line", 1)
            listed = traj.state("list_ids")["list_ids"]
            assert [name for name in listed if name in PC1] == PC1[::-1], listed

    @pytest.mark.parametrize(
        "change", ["PC2·1 picked", "a particle typed", "PC1·3 taken off"]
    )
    def test_a_change_after_a_reverse_is_the_original_order_turned(
        self, traj, catalog, plot_xy, change
    ):
        """Two typed particles beside the PC1 set, reversed, then a volume picked, a
        particle typed or a volume taken off: the waypoints are in the order the same
        change gives without the Reverse, turned, the typed particles in their places.
        """
        typed = plain_particles([50, 60, 70], catalog, len(plot_xy))

        def changed(reversed_first: bool) -> list:
            traj.type_anchors(typed[:2])
            if reversed_first:
                traj.reverse()
            if change == "a particle typed":
                traj.type_anchors(typed)
            else:
                if not traj.state("picker")["picker"]:
                    traj.show_individual_volumes()
                traj.toggle_volume(change.split()[0])
            return traj.state("list_ids")["list_ids"]

        turned = changed(True)
        traj.reset()
        assert changed(False)[::-1] == turned

    @pytest.mark.parametrize("change", ["K2 taken off", "a particle put on"])
    def test_a_change_after_a_reverse_of_a_set_on_the_direct_tab_is_that_change_turned(
        self, traj, catalog, plot_xy, change
    ):
        """The k-means set on the direct tab, reversed, then K2 taken off in Particle
        Sets or a particle double-clicked on: the path is the one the same change gives
        without the Reverse, turned, the particle where the path passes nearest it.
        (Taken off, K2 left the path forwards again.)
        """
        row = plain_particles([88], catalog, len(plot_xy))[0]

        def changed(reversed_first: bool) -> list:
            traj.choose_tab("direct")
            traj.toggle_particle_set("kmeans")

            if reversed_first:
                traj.reverse()

            if change == "K2 taken off":
                if not traj.state("picker")["picker"]:
                    traj.show_individual_volumes()

                traj.toggle_volume("K2")
            else:
                traj.double_click_particle(row)
                traj.settle()

            return traj.state("list_ids")["list_ids"]

        turned = changed(True)
        traj.reset()
        assert changed(False)[::-1] == turned

    @pytest.mark.parametrize("tab", ["waypoint", "direct"])
    @pytest.mark.parametrize("how", ["Particle Sets", "double clicks"])
    @pytest.mark.parametrize("turned", [False, True], ids=["forwards", "reversed"])
    def test_a_volume_taken_off_and_put_back_leaves_the_path_as_it_was(
        self, traj, catalog, plot_xy, tab, how, turned
    ):
        """The k-means set with two particles double-clicked on beside it, one between
        K1 and K2 (and Reverse), then K2 taken off and put back, by its button in
        Particle Sets or by two double clicks on its particle: the path is as it was,
        K2 and the particles each in its place, and turned if it was. (On the direct
        tab K2 put back moved the particles after the k-means volumes, by its button K2
        came after them all, and the path went forwards again; then K2 went back before
        the particle between K1 and K2. The second double click put K2's particle on as
        an Other particle.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        xy = np.asarray(plot_xy, dtype=float)
        middle = (xy[particle["K1"]] + xy[particle["K2"]]) / 2
        taken = {c["plot_row"] for c in catalog}
        next_to_k2 = min(
            (r for r in range(len(xy)) if r not in taken),
            key=lambda r: float(np.sum((xy[r] - middle) ** 2)),
        )
        beside = [next_to_k2] + plain_particles([88], catalog, len(plot_xy))

        if tab == "direct":
            traj.choose_tab("direct")

        traj.toggle_particle_set("kmeans")
        for row in beside:
            traj.double_click_particle(row)
            traj.settle()

        if turned:
            traj.reverse()

        before = traj.state("particle_sets", "positions", "list_ids")
        if tab == "direct":
            k2 = before["positions"].index("Kmeans vol2")
            at = before["list_ids"].index(f"#{next_to_k2}")
            side = 1 if turned else -1
            assert at == k2 + side, "no particle beside K2: this shows nothing"

        if how == "Particle Sets":
            traj.show_individual_volumes()
            traj.toggle_volume("K2")
            traj.toggle_volume("K2")
        else:
            for _ in range(2):
                traj.double_click_particle(particle["K2"])
                traj.settle()

        assert traj.state("particle_sets", "positions", "list_ids") == before

    def test_an_edit_after_an_axis_change_leaves_the_rest_of_a_set_path_in_place(
        self, traj, catalog, plot_xy
    ):
        """The k-means set on the direct tab with five particles double-clicked on, the
        plot's axes changed, then another particle double-clicked on: the waypoints that
        were on the path keep their order. A particle's place comes from the axes shown
        when it is put on; laid anew at each edit, the path would follow the axes.
        """
        *beside, last = plain_particles([15, 85, 67, 16, 41, 88], catalog, len(plot_xy))
        traj.choose_tab("direct")
        traj.toggle_particle_set("kmeans")
        for row in beside:
            traj.double_click_particle(row)
            traj.settle()

        before = traj.state("list_ids")["list_ids"]
        traj.choose_axes("UMAP1", "UMAP2")
        traj.double_click_particle(last)
        traj.settle()
        after = traj.state("list_ids")["list_ids"]
        assert f"#{last}" in after
        assert [name for name in after if name != f"#{last}"] == before

    def test_original_order_after_a_tour_puts_a_particle_beside_a_set_back_in_its_place(
        self, traj, catalog, plot_xy
    ):
        """The k-means set on the direct tab, a particle double-clicked on beside it,
        then Inexact order and Original order again: the path is as it was, the particle
        where the path passes nearest it. (Original order put the particle after the
        k-means volumes.)
        """
        row = plain_particles([88], catalog, len(plot_xy))[0]
        traj.choose_tab("direct")
        traj.toggle_particle_set("kmeans")
        traj.double_click_particle(row)
        traj.settle()
        before = traj.state("list_ids")["list_ids"]
        assert before[-1] != f"#{row}", "the particle went last: this shows nothing"
        traj.choose_visit_order("heuristic")
        assert traj.state("list_ids")["list_ids"] != before, "the tour changed nothing"
        traj.choose_visit_order("preserve")
        assert traj.state("list_ids")["list_ids"] == before

    @pytest.mark.parametrize("tab", ["waypoint", "direct", "direct, the line alone"])
    def test_a_set_chosen_beside_particles_goes_where_double_clicks_put_its_volumes(
        self, traj, catalog, plot_xy, tab
    ):
        """Particles beside the PC1 set (typed on the waypoint tab; on the direct tab,
        the line snapped to particles), or the line alone, then the k-means set chosen
        (in place of PC1), or the particles of the k-means volumes not on the path
        double-clicked on in index order (PC1 taken off): the same path, the particles
        in their order, those of the line at other volumes' markers too. Particle Sets
        puts a set's volumes on one by one, each where a double click on it would. (The
        set went in front of the particles, where double clicks put its volumes after
        them or among them, and beside the line alone it took off the particles the
        line passes at other volumes' markers.)
        """
        kmeans = [c for c in catalog if c["label"].startswith("K")]
        kmeans.sort(key=lambda c: int(c["label"][1:]))
        centres = [c["plot_row"] for c in kmeans]
        assert len(centres) > 1, f"k-means volumes: {centres}"
        # The list names a k-means volume, as it does a particle, by its particle.
        on_centres = {f"#{row}" for row in centres}

        def particles() -> list:
            listed = traj.state("list_ids")["list_ids"]

            return [n for n in listed if n[0] == "#" and n not in on_centres]

        def places() -> list:
            # The list gives a path of waypoints its places to three decimals, and the
            # line those of its particles: alike to 0.001.
            return [v for xy in traj.state("list_xy")["list_xy"] for v in xy]

        def put_particles_on() -> None:
            if tab == "waypoint":
                traj.type_anchors(plain_particles([50, 60, 70], catalog, len(plot_xy)))
            else:
                traj.choose_tab("direct")
                traj.choose_interpolation("nearest")
                if tab == "direct":
                    traj.toggle_particle_set("pc1")

        put_particles_on()
        beside = particles()
        assert len(beside) > 1, f"particles beside the set: {beside}"
        traj.toggle_particle_set("kmeans")
        chosen = {"places": places(), "particles": particles()}
        traj.open()
        put_particles_on()
        assert particles() == beside, "another start: this shows nothing"
        if tab != "direct, the line alone":
            traj.toggle_particle_set("pc1")

        for row in centres:
            if f"#{row}" in traj.state("list_ids")["list_ids"]:
                continue  # a double click would take it off
            traj.double_click_particle(row)
            traj.settle()

        assert chosen == {
            "places": pytest.approx(places(), abs=1e-3),
            "particles": beside,
        }

    def test_points_added_keep_an_inexact_order(self, traj, catalog, plot_xy):
        """Typed particles beside the PC1 set in Inexact order, then a point added along
        the line between each two waypoints, then two: the waypoints stay in the Inexact
        order, Inexact ticked. (Add points, and a new count of points, put them back in
        Original order.)
        """
        typed = plain_particles([50, 60, 70], catalog, len(plot_xy))
        traj.type_anchors(typed)
        traj.choose_visit_order("heuristic")
        toured = traj.state("list_ids")["list_ids"]
        assert toured != [*PC1, *[f"#{row}" for row in typed]]

        def kept() -> tuple:
            now = traj.state("list_ids", "visit_order")
            rest = iter(now["list_ids"])
            return all(name in rest for name in toured), now["visit_order"]

        traj.add_points("line", 1)
        assert kept() == (True, "heuristic")
        traj.choose("manual-snap-n-points", "2")
        assert kept() == (True, "heuristic")

    def test_a_particle_put_back_goes_last_as_on_a_path_typed_without_it(
        self, traj, catalog, plot_xy
    ):
        """Three particles typed beside the PC1 set and the first double-clicked off
        and on again, or the last two typed and the first double-clicked on: one path,
        the PC1 volumes, the last two as typed and then the first, as the waypoints are
        in the order they were put on. (The particle put back took the place it had
        been typed at, so that the same path answered the same double click in two
        ways.)
        """
        typed = plain_particles([52, 89, 88], catalog, len(plot_xy))

        def put_on(first_typed: list, clicks: int) -> list:
            traj.type_anchors(first_typed)

            for _ in range(clicks):
                traj.double_click_particle(typed[0])
                traj.settle()

            return traj.state("list_ids")["list_ids"]

        seen = {"put back": put_on(typed, 2)}
        traj.reset()
        seen["put on"] = put_on(typed[1:], 1)
        last = [*PC1, *(f"#{row}" for row in typed[1:] + typed[:1])]
        assert seen == {"put back": last, "put on": last}

    def test_a_particle_put_on_between_waypoints_added_along_the_line_goes_last(
        self, traj, catalog
    ):
        """The PC1 path with a point added along the line between each two waypoints,
        then a particle off it double-clicked: the waypoints keep their places, the
        particles added between the PC1 volumes among them, and the particle goes
        last. (The particles added along the line all moved after the PC1 volumes.)
        """
        traj.add_points("line", 1)
        listed = traj.state("list_ids")["list_ids"]
        assert listed[:2] != PC1[:2], "no particle was added between PC1·1 and PC1·2"
        row = traj.double_click_free_particle()
        traj.settle()
        assert traj.state("list_ids")["list_ids"] == [*listed, f"#{row}"]

    @pytest.mark.parametrize(
        "tab, order",
        [
            ("waypoint", "heuristic"),
            ("waypoint", "exact"),
            ("direct", "heuristic"),
            ("direct", "exact"),
        ],
    )
    @pytest.mark.parametrize("turned", [False, True], ids=["forwards", "reversed"])
    def test_a_particle_put_on_a_path_in_a_visit_order_gives_that_order_of_them_all(
        self, traj, catalog, plot_xy, tab, order, turned
    ):
        """Particles typed, then Inexact or Exact order chosen (and Reverse), then a
        particle off the path double-clicked on; or the particle double-clicked on
        first: one path, in that visit order (and turned). (Every edit put the path back
        in Original order, Original order ticked; and a turned tour went forwards.)
        """
        typed = plain_particles(SIX[:4], catalog, len(plot_xy))
        taken = {c["plot_row"] for c in catalog} | set(typed)
        row = next(r for r in range(len(plot_xy)) if r not in taken)

        def toured(edit_first: bool) -> dict:
            if tab == "direct":
                traj.choose_tab("direct")

            traj.type_anchors(typed)

            if edit_first:
                traj.double_click_free_particle(row)
                traj.settle()

            traj.choose_visit_order(order)

            if turned:
                traj.reverse()

            if not edit_first:
                traj.double_click_free_particle(row)
                traj.settle()

            return traj.state("list_ids", "visit_order")

        seen = {"edit last": toured(False)}
        traj.reset()
        seen["edit first"] = toured(True)
        assert seen["edit last"]["visit_order"] == order
        assert seen["edit last"] == seen["edit first"]

    @pytest.mark.parametrize("order", ["heuristic", "exact"])
    @pytest.mark.parametrize(
        "beside", [False, True], ids=["the set alone", "a particle beside it"]
    )
    def test_another_set_chosen_keeps_the_tour_while_a_waypoint_stays(
        self, traj, catalog, plot_xy, order, beside
    ):
        """The PC1 set (and a particle put beside it) toured in Inexact or Exact order,
        then the k-means set chosen in its place. Beside the particle, which stays, the
        path is the one the set chosen first and the order then give. Alone, the k-means
        set is a new path, in Original order as when chosen first, as a reversed path
        that keeps none of its waypoints goes forwards. (Choosing a set put the path
        back in Original order, a particle beside it or not.)
        """
        taken = {c["plot_row"] for c in catalog}
        row = next(r for r in range(len(plot_xy)) if r not in taken)

        def chosen(toured_first: bool) -> dict:
            if beside:
                traj.double_click_free_particle(row)
                traj.settle()

            if toured_first:
                traj.choose_visit_order(order)

            traj.toggle_particle_set("kmeans")
            traj.settle()

            if beside and not toured_first:
                traj.choose_visit_order(order)

            return traj.state("list_ids", "visit_order")

        seen = {"toured first": chosen(True)}
        traj.reset()
        seen["chosen first"] = chosen(False)
        assert seen["toured first"]["visit_order"] == (order if beside else "preserve")
        assert seen["toured first"] == seen["chosen first"]


class TestExactOrderOfManyWaypoints:
    """Exact shortest path chosen for more waypoints than it is computed for (twenty):
    the page applies the Inexact order, ticks it and says why, until the path or its
    visit order changes.
    """

    MANY = list(range(0, 100, 4))[:22]

    @pytest.mark.parametrize("tab", ["waypoint", "direct"])
    def test_inexact_is_applied_ticked_and_the_user_told_why(self, traj, tab):
        """The path is the one Inexact gives when chosen after Original order."""
        if tab == "direct":
            traj.choose_tab("direct")

        traj.type_anchors(self.MANY)
        traj.choose_visit_order("exact")
        after_exact = traj.state("visit_order", "error_line", "list_ids")
        traj.choose_visit_order("preserve")
        after_original = traj.state("visit_order", "error_line")
        traj.choose_visit_order("heuristic")
        waypoints = len(after_exact["list_ids"])
        assert (after_exact, after_original) == (
            {
                "visit_order": "heuristic",
                "error_line": f"Exact order cannot be computed for {waypoints} "
                "waypoints (too many): Inexact order applied.",
                "list_ids": traj.state("list_ids")["list_ids"],
            },
            {"visit_order": "preserve", "error_line": ""},
        )

    def test_on_a_slow_computer_the_list_at_rest_is_in_the_order_applied(self, traj):
        """Waypoint tab, a computer ten times slower. The page asks for the list of
        latent vectors only once it has drawn the Inexact path, after the visit order
        and its notice show: the page is at rest only when that list has come too.
        """
        with traj.slowed_down(10):
            traj.type_anchors(self.MANY)
            traj.choose_visit_order("exact")
            after_exact = traj.state("visit_order", "list_ids")
            traj.choose_visit_order("preserve")
            traj.choose_visit_order("heuristic")
            inexact = traj.state("list_ids")["list_ids"]

        assert after_exact == {"visit_order": "heuristic", "list_ids": inexact}

    @pytest.mark.parametrize("change", ["reset", "reverse", "pc1 off"])
    def test_the_message_goes_when_the_path_changes(self, traj, change):
        """Waypoint tab, where these changes say nothing that would replace it."""
        traj.type_anchors(self.MANY)
        traj.choose_visit_order("exact")
        assert traj.state("error_line")["error_line"].startswith("Exact order cannot")
        {
            "reset": traj.reset,
            "reverse": traj.reverse,
            "pc1 off": lambda: traj.toggle_particle_set("pc1"),
        }[change]()
        assert traj.state("error_line") == {"error_line": ""}
