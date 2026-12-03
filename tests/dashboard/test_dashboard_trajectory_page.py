"""The trajectory creator as a user drives it: the page as it opens, its two tabs and
its path.

The particle sets, typed and random waypoints, points added between them, the axes and the
list of latent vectors.

The server decodes and renders with the stand-ins of ``tests/dashboard/stand_ins.py``, which
keep the one property these journeys need, identity: every image and every saved volume
names the particle (or the catalog volume) it stands for. Everything between them is the real
code: the page, the server's path computation, the decode cache and the routes.

The page's viewers, the files it writes and its failures are driven in
``test_dashboard_trajectory_viewers.py``, the visit order in
``test_dashboard_trajectory_order.py``, overlapping requests and late replies in
``test_dashboard_trajectory_overlaps.py``, and a run without its PC1 volume files in
``test_dashboard_trajectory_no_pc1_volumes.py``. The trajectory creator's routes are tested in
``test_dashboard_trajectory.py`` (paths, anchors, visit orders, the z-path and GIF files) and
``test_dashboard_trajectory_decode.py`` (decoding, drawing and saving volumes), its
bookkeeping of which slider slot holds which volume in ``test_dashboard_trajectory_slots.py``.
"""

from __future__ import annotations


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
    _CATALOG_RENDER,
    _PATH,
    _VOLUMES,
    _body,
    _first,
    controls,
    named,
    plain_particles,
)

pytestmark = pytest.mark.dashboard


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


@pytest.fixture(scope="module")
def pc1_volumes(dashboard_experiment) -> list:
    """The identity each PC1 catalog volume's stand-in image carries, in catalog order."""
    return [
        catalog_identity(entry["path"])
        for entry in discover_analyze_volume_catalog(dashboard_experiment)
        if entry["id"].startswith("pc1:")
    ]


@pytest.fixture(scope="module")
def as_shown(dashboard_experiment):
    """What the viewer shows for a particle: its decoded volume, or, for the particle a
    k-means volume was made from, that catalog volume."""
    catalog = discover_analyze_volume_catalog(dashboard_experiment)
    paths = {entry["id"]: entry["path"] for entry in catalog}
    centres = {
        int(marker["plot_row"]): catalog_identity(paths[marker["vol_id"]])
        for marker in discover_analyze_volume_markers(dashboard_experiment)
        if marker["kind"] == "kmeans"
    }
    return lambda rows: [centres.get(row, row) for row in rows]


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


def shown_in(traj: TrajectoryPage, viewer: str):
    """What ``viewer`` shows along the path: the volume at each position (ChimeraX),
    the slice drawn in each card (2-D slices). The 3-D viewer needs WebGL to draw:
    ``None``, its state tells the rest.
    """
    if viewer == "chimerax":
        return named(traj.shown_volumes())

    if viewer == "slice":
        return traj.slice_cards()

    return None


def rows_of(list_ids) -> list:
    """``["#52", "#14"]`` -> ``[52, 14]``."""
    return [int(name.lstrip("#")) for name in list_ids]


def _asks_for_the_list(request) -> bool:
    """A request for the list of latent vectors of the path as it is (no points to add,
    no visit order to compute).
    """
    body = _body(request)

    return (
        body.get("n_points") == 0
        and body.get("anchor_path_order") == "preserve"
        and "max_neighbors" not in body
    )


def _adds_points(request) -> bool:
    """A request for points between the waypoints (along the line, or by the graph)."""
    body = _body(request)

    return "max_neighbors" in body and bool(body.get("n_points"))


def listed_as_drawn(traj: TrajectoryPage, xy) -> list:
    """The name the list of latent vectors should give each point of the path: the PC1
    volume the slider has at its position, or else the particle at that point of the
    plot (``xy``), or nearest to it (a point added along a line is drawn on the line).
    """
    positions = traj.state("positions")["positions"]
    names = []
    for j, point in enumerate(traj.path_xy()):
        volume = positions[j] if j < len(positions) else ""
        nearest = np.argmin(np.linalg.norm(xy - point, axis=1))
        names.append(
            volume.replace(" vol", "·") if volume.startswith("PC1 ") else f"#{nearest}"
        )

    return names


# What the page shows when it opens.
OPENED = {
    "tab": "waypoint",
    "viewer": "chimerax",
    "panel": "chimerax",
    "viewers": ["chimerax", "slice", "vtk"],
    "axes": ["PC1", "PC2"],
    "colour": "none",
    "visit_order": "preserve",
    "path_points": 10,
    "markers": [str(i) for i in range(1, 11)],
    "highlighted": ["1"],
    "list_shown": True,
    "list_heading": "pt volume (PC1, PC2)",
    "list_ids": PC1,
    "positions": [f"PC1 vol{i}" for i in range(1, 11)],
    "ready": [False] * 10,
    "slider_stops": 10,  # one more and the slider could stop where no volume is
    "showing": "",
    "viewer_message": "",
    "decode": "Render 10 volumes",
    "save_volumes": "Save volumes",
    "particle_sets": ["Kmeans5", "PC1 (all)", "PC2", "Other"],
    "legend": None,
    "busy": [],
    "dialogs": [],
    "error_line": "",
    "note": "",
}
# Nothing is rendered yet: what needs images or decoded volumes is out of reach.
OPENED_CONTROLS = {
    "decode": True,
    "reverse": True,
    "random": True,
    "save_volumes": False,
    "gif": False,
    "gallery": False,
    "rotate": False,
    "slider": False,
}


# No particle set and no particle is chosen: there is no path.
NOTHING_CHOSEN = {
    "list_shown": False,
    "list_ids": [],
    "path_points": 0,
    "markers": [],
    "ticks": 0,
    "slider_shown": False,
    "showing": "",
    "particle_sets": ["Kmeans5", "PC1", "PC2", "Other"],
    "error_line": "",
}
WAYPOINT_TAB_TEXTS = (
    "Choosing trajectory waypoints using particles and particle sets",
    "Tracing trajectory path directly in PC1/PC2 space",
    "Add trajectory points through interpolation",
    "Add points along direct line",
    "Add points using graph traversal",
    "Latent z for each trajectory point",
    "Reset trajectory points",
    "Reverse trajectory",
    "Record trajectory GIF movie",
    "Enter anchors manually",
    "Import anchor .txt",
    "Add 10 random indices",
    "Original order",
    "Inexact",
    "Exact shortest path",
    "VTK 3D",
    "ChimeraX",
    "2D slice",
)
DIRECT_TAB_TEXTS = (
    "Snap to nearest particle points",
    "Use direct interpolation in PC1/PC2 space",
    "Tracing trajectory path directly in PC1/PC2 space",
)
PANELS = (
    "#traj-anchor-wrap",
    "#traj-z-panel",
    "#traj-volume-actions",
    "#traj-vol-panel-root",
)


# ---------------------------------------------------------------------------
# Journeys: the page as it opens, its tabs and its path
# ---------------------------------------------------------------------------


class TestTrajectoryCreatorJourneys:
    """A user opens the trajectory creator and works through it."""

    def test_the_page_as_it_opens_then_slices_and_colours(
        self, browser_page, stand_in_server, dashboard_experiment
    ):
        """From the landing page's card to the waypoint tab on the ten PC1 volumes of
        ``cryodrgn analyze``; the 2-D slice viewer; the plot coloured by k-means labels
        and by ``znorm``, with its legend."""
        traj = TrajectoryPage(browser_page, stand_in_server["url"]).open_from_landing()
        opened = traj.state()
        assert {key: opened[key] for key in OPENED} == OPENED
        assert controls(opened, OPENED_CONTROLS) == OPENED_CONTROLS
        assert len(traj.trace()["x"]) == len(dashboard_experiment.plot_df)
        # PC volumes are samples of the latent space, not particles: the list names them
        # as volumes, with the latent vectors `cryodrgn analyze` wrote for PC1.
        markers = discover_analyze_volume_markers(dashboard_experiment)
        pc1_z = [m["z"] for m in markers if m["vol_id"].startswith("pc1:")]
        assert np.allclose(opened["list_z"], pc1_z, atol=2e-3)
        assert traj.page.title().startswith("Trajectory creator")
        shown = traj.control_text("legend, button, label, summary")
        assert [text for text in WAYPOINT_TAB_TEXTS if text not in shown] == []
        # The panels follow the order of the work: particle sets, the list of latent
        # vectors, Decode and render, the viewer.
        tops = [traj.page.locator(panel).bounding_box()["y"] for panel in PANELS]
        assert tops == sorted(tops), dict(zip(PANELS, tops))
        traj.unfold_list()
        assert traj.is_shown("#traj-z-pre")

        traj.choose_viewer("slice")
        slices = traj.state("viewer", "panel", "showing", "slider_shown", "decode")
        assert slices == {
            "viewer": "slice",
            "panel": "slice",
            "showing": "slices",
            "slider_shown": False,
            "decode": "Decode and render volumes",
        }
        cards = traj.slice_cards()
        assert len(cards) == 16 and None not in cards[:10], cards
        assert len(set(cards[:10])) == 10 and cards[10:] == [None] * 6, cards

        traj.choose_colour("labels")
        labels = sorted(set(dashboard_experiment.plot_df["labels"]))
        assert traj.state("plot_colour", "legend", "discrete_legend_shown") == {
            "plot_colour": "k-means labels",
            "legend": {
                "title": "k-means labels",
                "labels": [str(int(label) + 1) for label in labels],
                "range": [],
            },
            "discrete_legend_shown": True,
        }
        assert traj.slice_cards() == cards  # a colour of the plot, not of the slices

        # The legend on the plot: a new title, two sizes larger, somewhere else.
        box = traj.legend_box()
        traj.rename_legend("Classes")
        traj.resize_legend(+2)
        larger = traj.legend_box()
        traj.drag_legend(-200, 150)
        moved = traj.legend_box()
        assert traj.state("legend")["legend"]["title"] == "Classes"
        assert larger["height"] > box["height"]
        assert (moved["x"], moved["y"]) == pytest.approx(
            (larger["x"] - 200, larger["y"] + 150), abs=1.5
        )

        traj.choose_colour("znorm")
        znorm = dashboard_experiment.plot_df["znorm"]
        state = traj.state("plot_colour", "legend", "discrete_legend_shown")
        low_high = sorted(float(v) for v in state["legend"].pop("range"))
        assert state == {
            "plot_colour": "znorm",
            "legend": {"title": "znorm", "labels": []},
            "discrete_legend_shown": False,
        }
        assert low_high == pytest.approx([znorm.min(), znorm.max()], abs=1e-3)
        traj.choose_colour("none")
        assert traj.state("legend", "error_line") == {"legend": None, "error_line": ""}

    def test_typed_waypoints_particle_sets_and_reset(self, traj):
        """Typed particles join the path in the order typed, a second list after the
        first. The particle sets are one choice among them; Reset brings back the page
        as it opened."""
        opened = traj.state(*OPENED)
        traj.type_anchors(FIVE)
        traj.type_anchors(SIX)  # unsorted: not to be visited by particle number
        typed = [f"#{row}" for row in FIVE + SIX]
        state = traj.state(
            "list_heading", "list_ids", "path_points", "markers", "particle_sets"
        )
        assert state == {
            "list_heading": "pt id (PC1, PC2)",
            "list_ids": PC1 + typed,
            "path_points": 21,
            "markers": [str(i) for i in range(1, 22)],
            "particle_sets": ["Kmeans5", "PC1 (all)", "PC2", "Other (all)"],
        }
        traj.add_random_indices()  # ten more, drawn by the server
        traj.show_individual_volumes()
        state = traj.state("path_points", "markers", "ticks", "slider_stops", "picker")
        others = [b["row"] for b in state["picker"] if b["row"] is not None]
        assert state["path_points"] == 31 and others[:11] == FIVE + SIX
        assert state["markers"] == [str(i) for i in range(1, 32)]
        assert (state["ticks"], state["slider_stops"]) == (31, 31)
        assert len(set(others)) == 21 and all(b["on"] for b in state["picker"][-21:])
        assert [b["label"] for b in state["picker"] if b["on"]][:10] == PC1

        traj.toggle_particle_set("custom")  # "Other" off: the typed particles leave
        assert traj.state("list_ids")["list_ids"] == PC1
        traj.toggle_particle_set("pc2")
        pc2 = [f"PC2·{i}" for i in range(1, 11)]
        state = traj.state("list_ids", "particle_sets")
        assert state["list_ids"] == pc2
        assert state["particle_sets"][:3] == ["Kmeans5", "PC1", "PC2 (all)"]
        traj.toggle_volume("PC2·4")
        state = traj.state("list_ids", "particle_sets")
        assert state["list_ids"] == [name for name in pc2 if name != "PC2·4"]
        assert state["particle_sets"][:3] == ["Kmeans5", "PC1", "PC2 (some)"]
        traj.reset()
        assert traj.state(*OPENED) == opened

    def test_the_kmeans_set_and_no_set_at_all(
        self, traj, dashboard_experiment, as_shown
    ):
        """The k-means set instead of PC1: its volumes are those of particles, which the
        list names, with their latent vectors. With the set taken off again nothing is
        left of the path; PC1 chosen again is the page as it opened."""
        opened = traj.state(*OPENED)
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        traj.toggle_particle_set("kmeans")
        chosen = traj.state(
            "list_heading", "list_ids", "list_z", "positions", "decode", "particle_sets"
        )
        own_z = dashboard_experiment.z[centres]
        assert np.allclose(chosen.pop("list_z"), own_z, atol=2e-3)
        assert chosen == {
            "list_heading": "pt particle (PC1, PC2)",
            "list_ids": [f"#{row}" for row in centres],
            "positions": [f"Kmeans vol{i + 1}" for i in range(len(centres))],
            "decode": f"Render {len(centres)} volumes",
            "particle_sets": ["Kmeans5 (all)", "PC1", "PC2", "Other"],
        }
        traj.decode()
        shown = named(traj.shown_volumes())
        assert shown == as_shown(centres) and set(shown).isdisjoint(centres)

        traj.toggle_particle_set("kmeans")  # the whole set off the path
        nothing = traj.state(*NOTHING_CHOSEN, "enabled")
        assert controls(nothing, ("decode", "reverse", "rotate", "slider")) == {
            "decode": False,
            "reverse": False,
            "rotate": False,
            "slider": False,
        }
        assert {key: nothing[key] for key in NOTHING_CHOSEN} == NOTHING_CHOSEN
        traj.toggle_particle_set("pc1")
        assert traj.state(*OPENED) == opened

    def test_the_kmeans_set_after_the_pc1_render_shows_its_own_volumes(
        self, traj, dashboard_experiment, as_shown
    ):
        """The PC1 volumes rendered, then the k-means set: its five volumes are owed,
        and once rendered they are shown, also after PC2 and the k-means set again.
        (Each PC1 image went to the k-means position nearest its marker: PC1·10, PC1·8,
        PC1·1, PC1·5 and PC1·3 were shown as the five, ready, with nothing owed, and
        came back with the set.)
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        own = {
            "decode": "Decode and render volumes",
            "ready": [True] * 5,
            "shown": as_shown(centres),
        }
        traj.decode()
        traj.toggle_particle_set("kmeans")
        assert traj.state("decode", "ready") == {
            "decode": "Render 5 volumes",
            "ready": [False] * 5,
        }
        traj.decode()
        rendered = {
            **traj.state("decode", "ready"),
            "shown": named(traj.shown_volumes()),
        }
        traj.toggle_particle_set("pc2")
        traj.toggle_particle_set("kmeans")
        again = {**traj.state("decode", "ready"), "shown": named(traj.shown_volumes())}
        assert {"rendered": rendered, "again": again} == {"rendered": own, "again": own}

    def test_the_kmeans_set_in_the_slice_viewer_shows_its_own_volumes(self, traj):
        """The slice viewer chosen, which loads the PC1 volumes from their files, then
        the k-means set: its cards are those of its own volumes, as when it is chosen
        before the slice viewer.
        """
        traj.choose_viewer("slice")
        traj.toggle_particle_set("kmeans")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        after_pc1 = {**traj.state("ready", "decode"), "cards": traj.slice_cards()}
        traj.open()  # the page again, from the start
        traj.toggle_particle_set("kmeans")
        traj.choose_viewer("slice")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        assert after_pc1 == {
            **traj.state("ready", "decode"),
            "cards": traj.slice_cards(),
        }

    def test_the_kmeans_set_chosen_during_a_rotation_shows_its_own_volumes(
        self, traj, dashboard_experiment, as_shown
    ):
        """The PC1 volumes rendered, Rotate X, and the k-means set chosen before the turn
        is drawn: the slider has the set's five positions, owed, and its render shows
        them. (The turn, drawn late, put the ten PC1 positions back under the five-point
        list, all ready and showing the PC1 volumes.)
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        traj.decode()
        with HeldReplies(traj.page, _CATALOG_RENDER) as held, traj.overlapping():
            traj.rotate_view("x")
            held.wait_for(1)
            traj.toggle_particle_set("kmeans")
            traj.wait_state("s.list_ids.length === 5")

        traj.settle()
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        assert traj.state("positions", "ready", "decode") == {
            "positions": [f"Kmeans vol{i + 1}" for i in range(5)],
            "ready": [False] * 5,
            "decode": "Render 5 volumes",
        }
        traj.decode()
        assert named(traj.shown_volumes()) == as_shown(centres)

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="no particle set chosen: typed k-means centre particles are drawn at "
        "their k-means volumes, which nothing renders. Typed alone they get no slider "
        "positions and nothing to press; beside other particles their positions stay "
        "not ready, and 'Render 1 volume' is offered again after every press.",
    )
    @pytest.mark.parametrize(
        "beside", [False, True], ids=["centres alone", "a centre and two particles"]
    )
    def test_kmeans_centres_typed_with_no_set_chosen_show_their_volumes(
        self, traj, dashboard_experiment, catalog, plot_xy, as_shown, beside
    ):
        """The PC1 set taken off, then k-means centre particles typed (two of them, or
        the first one beside two other particles), and what is owed decoded and
        rendered: each position shows its own volume, a centre's its k-means volume.
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        rows = centres[:2]

        if beside:
            rows = centres[:1] + plain_particles([7, 33], catalog, len(plot_xy))

        traj.toggle_particle_set("pc1")
        traj.type_anchors(rows)
        traj.decode_all()
        assert traj.state("decode", "ready") == {
            "decode": "Decode and render volumes",
            "ready": [True] * len(rows),
        }
        assert named(traj.shown_volumes()) == as_shown(rows)

    @pytest.mark.parametrize("between", ["1", "3"])
    def test_with_nothing_chosen_the_decode_button_names_no_volume(self, traj, between):
        """Without a path there is nothing to decode. The button named as many volumes
        as the menu of points to add between two waypoints held ("Decode and render 3
        volumes" with 3 chosen there).
        """
        traj.choose("manual-snap-n-points", between)
        traj.toggle_particle_set("pc1")
        nothing = traj.state("path_points", "decode", "enabled")
        assert (nothing["path_points"], nothing["decode"]) == (
            0,
            "Decode and render volumes",
        )
        assert not nothing["enabled"]["decode"]

    def test_the_direct_tab(self, traj, dashboard_experiment, as_shown):
        """A straight path between two points of the plot: fewer points, snapped to
        particles, reversed, decoded; random indices added, reordered, decoded; reset."""
        traj.choose_tab("direct")
        state = traj.state("tab", "path_points", "points_menu", "interpolation")
        assert state == {
            "tab": "direct",
            "path_points": 10,
            "points_menu": "10",
            "interpolation": "direct",
        }
        shown = traj.control_text(
            "#traj-controls-fieldset label, #traj-mode-direct-label"
        )
        assert [text for text in DIRECT_TAB_TEXTS if text not in shown] == []

        traj.choose_points(6)
        traj.choose_interpolation("nearest")
        snapped = traj.state("list_heading", "list_ids", "list_z", "decode")
        rows = rows_of(snapped["list_ids"])
        assert snapped["list_heading"] == "pt particle (PC1, PC2)"
        assert snapped["decode"] == "Decode and render 6 volumes"
        assert np.allclose(snapped["list_z"], dashboard_experiment.z[rows], atol=2e-3)

        traj.reverse()
        assert rows_of(traj.state("list_ids")["list_ids"]) == rows[::-1]
        traj.decode()
        assert named(traj.shown_volumes()) == as_shown(rows[::-1])
        state = traj.state("viewer", "panel", "save_volumes", "viewer_message")
        assert state == {
            "viewer": "chimerax",
            "panel": "chimerax",
            "save_volumes": "Save 6 volumes",
            "viewer_message": "",
        }

        traj.add_random_indices()
        partly = traj.state("path_points", "ready", "slider_stops", "enabled")
        # Six positions have their volume, ten do not: Decode is offered for those.
        assert controls(partly, ("decode",)) == {"decode": True}
        del partly["enabled"]
        assert partly == {
            "path_points": 16,
            "ready": [True] * 6 + [False] * 10,
            "slider_stops": 16,
        }
        traj.choose_visit_order("heuristic")
        state = traj.state("list_ids", "ready")
        # What was decoded stays decoded, wherever the new order puts it.
        assert state["ready"] == [row in rows for row in rows_of(state["list_ids"])]
        traj.decode()
        assert named(traj.shown_volumes()) == as_shown(rows_of(state["list_ids"]))

        traj.reset()
        state = traj.state("path_points", "visit_order", "ready", "showing")
        assert state == {
            "path_points": 6,
            "visit_order": "preserve",
            "ready": [False] * 6,
            "showing": "",
        }
        traj.choose_tab("waypoint")
        assert traj.state("tab", "list_ids", "path_points", "error_line") == {
            "tab": "waypoint",
            "list_ids": PC1,
            "path_points": 10,
            "error_line": "",
        }

    def test_other_axes_keep_the_direct_tab(self, traj, as_shown):
        """On axes the latent space cannot be interpolated along (UMAP), the direct tab is
        still there: its path snaps to particles, which is all such axes allow."""
        traj.choose_axes("UMAP1", "UMAP2")
        traj.choose_tab("direct")
        state = traj.state("tab", "axes", "interpolation", "list_heading", "error_line")
        assert state == {
            "tab": "direct",
            "axes": ["UMAP1", "UMAP2"],
            "interpolation": "nearest",
            "list_heading": "pt particle (UMAP1, UMAP2)",
            "error_line": "",
        }
        rows = rows_of(traj.state("list_ids")["list_ids"])
        traj.decode()
        assert named(traj.shown_volumes()) == as_shown(rows)

    def test_points_added_between_the_waypoints(self, traj, browser_problems):
        """ "Add points using graph traversal" walks the neighbour graph between the
        waypoints. With too few neighbours it cannot join them, and says so; with enough,
        the particles on the way join the path, and their volumes are decoded."""
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        traj.add_points("graph", 2)
        assert traj.state("error_line", "path_points") == {
            "error_line": "Could not find graph path between anchors 49 and 53.",
            "path_points": 10,
        }

        traj.choose_neighbours(20, 20)
        traj.add_points("graph", 2)
        state = traj.state("error_line", "list_ids", "path_points", "particle_sets")
        between = [name for name in state["list_ids"] if name.startswith("#")]
        assert state["error_line"] == "" and state["path_points"] == 10 + len(between)
        assert [name for name in state["list_ids"] if name not in between] == PC1
        assert between and state["particle_sets"][-1] == "Other (all)"
        traj.decode_all()
        shown = traj.shown_volumes()
        assert len(shown) == state["path_points"] and "nothing" not in named(shown)
        decoded = [volume["row"] for volume in shown if "row" in volume]
        assert set(decoded) <= set(rows_of(between))

    def test_points_added_along_the_direct_line(self, traj, pc1_volumes):
        """ "Add points along direct line": the particles nearest the midpoints join the
        path between the waypoints, and are decoded with them."""
        traj.add_points("line", 1)
        traj.decode_all()
        state = traj.state("list_ids", "path_points", "ticks", "error_line")
        between = [name for name in state["list_ids"] if name.startswith("#")]
        assert [name for name in state["list_ids"] if name not in between] == PC1
        assert between and state == {
            "list_ids": state["list_ids"],
            "path_points": 10 + len(between),
            "ticks": 10 + len(between),
            "error_line": "",
        }
        shown = traj.shown_volumes()
        assert [v["catalog"] for v in shown if "catalog" in v][:1] == pc1_volumes[:1]
        assert len(shown) == state["ticks"] and "nothing" not in named(shown)
        assert {v["row"] for v in shown if "row" in v} <= set(rows_of(between))

    @pytest.mark.parametrize("add", ["points along the line", "random indices"])
    def test_points_added_to_the_waypoints_are_listed_at_once(self, traj, add):
        if add == "random indices":
            traj.add_random_indices()
        else:
            traj.add_points("line", 1)
        assert traj.comes_to(
            "s.list_ids.length === s.path_points && s.path_points === s.ticks"
        ), traj.state("list_ids", "path_points", "ticks")

    @pytest.mark.parametrize("tab", ["waypoint", "direct"])
    def test_a_particle_double_clicked_on_a_zoomed_plot_is_added_and_the_zoom_stays(
        self, traj, dashboard_experiment, tab
    ):
        """A double click on a particle puts a point of the path at it. Plotly's own
        double click, which took the plot back to its whole view as well, is off.
        """
        traj.choose_tab(tab)
        traj.zoom_in()
        zoomed = traj.plot_view()
        before = traj.state("path_points")["path_points"]
        row = traj.double_click_with_the_pointer()
        # The direct tab keeps the points of its path to three decimals.
        gaps = traj.path_xy() - dashboard_experiment.plot_df[["PC1", "PC2"]].values[row]
        assert {
            "points added": traj.state("path_points")["path_points"] - before,
            "one at the particle": bool(np.abs(gaps).max(axis=1).min() < 1e-3),
            "view": traj.plot_view(),
        } == {"points added": 1, "one at the particle": True, "view": zoomed}

    @pytest.mark.parametrize(
        "kept, add",
        [((1, 2, 3, 4, 5, 6), "random indices"), ((1, 5, 10), "points along the line")],
        ids=["random indices after six volumes", "points between three volumes"],
    )
    def test_the_particles_added_are_listed_with_their_own_vectors(
        self, traj, dashboard_experiment, kept, add
    ):
        """Points added to some of the PC1 volumes are particles of the run, and the list
        names each one with its own latent vector. It used to leave random particles off
        the list (six volumes and ten random particles listed the six only), and to list
        the particles of a line as points interpolated between the volumes ("—").
        """
        traj.show_individual_volumes()
        for i in range(1, 11):
            if i not in kept:
                traj.toggle_volume(f"PC1·{i}")

        if add == "random indices":
            traj.add_random_indices()
        else:
            traj.add_points("line", 1)

        assert traj.comes_to("s.list_ids.length === s.path_points"), traj.state(
            "list_ids", "path_points"
        )
        state = traj.state("list_ids", "list_z", "path_points")
        ids = state["list_ids"]
        added = [i for i, name in enumerate(ids) if not name.startswith("PC1·")]
        assert [name for name in ids if name.startswith("PC1·")] == [
            f"PC1·{i}" for i in kept
        ]
        assert added and len(ids) == state["path_points"], ids
        assert all(ids[i].startswith("#") for i in added), ids
        listed = np.asarray(state["list_z"])[added]
        own = dashboard_experiment.z[rows_of([ids[i] for i in added])]
        assert np.allclose(listed, own, atol=2e-3)

    def test_a_traversal_that_fails_leaves_the_path_on_the_plot(
        self, traj, browser_problems
    ):
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        traj.add_points("graph", 2)
        assert traj.comes_to("s.markers.length === s.path_points"), traj.state(
            "markers", "path_points"
        )

    @pytest.mark.parametrize("how", ["graph", "line"])
    def test_points_that_cannot_be_added_leave_the_page_as_it_was(
        self, traj, browser_problems, how
    ):
        """Points along the line added (particles to decode), then more points asked for
        and the request fails. The plot, the list, the slider and Decode must be as
        before. The line's points used to stay on the plot over a slider and a list
        without them, and a failed traversal made Decode count fewer particles.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.add_points("line", 1)
        shown = ("markers", "path_points", "ticks", "list_ids", "decode")
        before = traj.state(*shown)
        with HeldReplies(traj.page, _PATH) as held:
            with traj.overlapping():
                traj.add_points(how, 1)
            held.wait_for(1)
            held.fail(0)
        traj.settle()
        assert traj.state(*shown) == before

    @pytest.mark.parametrize("how", ["graph", "line"])
    def test_points_that_cannot_be_added_leave_the_other_set_as_changed_meanwhile(
        self, traj, browser_problems, how
    ):
        """Random particles added, more points asked for, and the Other set taken off
        while that request runs; then it fails. The page must be as taking Other off
        leaves it. The failed line used to leave its points on the plot and in the list.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.add_random_indices()
        shown = (
            "markers",
            "path_points",
            "ticks",
            "list_ids",
            "decode",
            "particle_sets",
        )
        traj.toggle_particle_set("custom")
        other_off = traj.state(*shown)
        traj.toggle_particle_set("custom")
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points(how, 1)
                held.wait_for(1)
                traj.toggle_particle_set("custom")
            traj.wait_state("!s.particle_sets.includes('Other (all)')")
            held.fail(0)
        traj.settle()
        assert traj.state(*shown) == other_off

    @pytest.mark.parametrize("how", ["graph", "line"])
    @pytest.mark.parametrize(
        "taken_off, reply",
        [("custom", "succeeds"), ("pc1", "succeeds"), ("pc1", "fails")],
        ids=["Other, it succeeds", "PC1, it succeeds", "PC1, it fails"],
    )
    def test_a_particle_set_taken_off_while_points_are_added_stays_off(
        self, traj, browser_problems, taken_off, reply, how
    ):
        """More points asked for, and a particle set taken off before the reply: the
        page must be as taking that set off leaves it. A reply that succeeded joined
        the waypoints there were and put them back on the path: the random particles,
        or the PC1 particles as Other waypoints of 13 or 16 points. With no waypoint
        left, a failed line left its 19 stops on the slider, to decode. A failed
        traversal with no waypoint left, which has no stops to leave, is the control.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")

        if taken_off == "custom":
            traj.add_random_indices()

        if how == "graph":
            traj.choose_neighbours(20, 20)

        shown = (
            "markers",
            "path_points",
            "ticks",
            "list_ids",
            "decode",
            "particle_sets",
            "add_pressed",
        )
        traj.toggle_particle_set(taken_off)
        alone = traj.state(*shown)
        traj.toggle_particle_set(taken_off)
        on = "Other (all)" if taken_off == "custom" else "PC1 (all)"
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points(how, 1)
                held.wait_for(1)
                traj.toggle_particle_set(taken_off)
            traj.wait_state(f"!s.particle_sets.includes('{on}')")
            if reply == "succeeds":
                held.release()
            else:
                held.fail(0)

        traj.settle()
        assert traj.state(*shown) == alone

    @pytest.mark.parametrize("reply", ["succeeds", "fails"])
    @pytest.mark.parametrize("how", ["graph", "line"])
    def test_other_axes_chosen_while_points_are_added_show_the_waypoints_on_them(
        self, traj, browser_problems, how, reply
    ):
        """More points asked for, and other axes chosen before the reply: the reply,
        for the old axes, is not used, so nothing is added and the waypoints are drawn
        on the new axes, as the axes change alone leaves them. The traversal's path
        used to stay off the plot with its button pressed, and the line's 19 points
        stayed on the plot and the slider over a list of the 10 waypoints.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")

        if how == "graph":
            traj.choose_neighbours(20, 20)

        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points(how, 1)
                held.wait_for(1)
                traj.choose_axes("UMAP1", "UMAP2")
                traj.wait_state("s.axes[1] === 'UMAP2' && !s.busy.includes('plot')")
            if reply == "succeeds":
                held.release()
            else:
                held.fail(0)

        traj.settle()
        shown = ("axes", "markers", "path_points", "ticks", "list_ids", "add_pressed")
        assert traj.state(*shown) == {
            "axes": ["UMAP1", "UMAP2"],
            "markers": OPENED["markers"],
            "path_points": 10,
            "ticks": 10,
            "list_ids": PC1,
            "add_pressed": [],
        }

    @pytest.mark.parametrize("viewer", ["chimerax", "slice", "vtk"])
    @pytest.mark.parametrize(
        "how, change",
        [("graph", "axes"), ("line", "axes"), ("line", "colour")],
        ids=["graph, other axes", "line, other axes", "line, another colour"],
    )
    def test_the_plot_drawn_again_while_points_are_added_keeps_the_volumes_in_place(
        self, traj, browser_problems, how, change, viewer
    ):
        """The path's volumes decoded and a viewer chosen; more points asked for, and
        the plot drawn again before the reply, which fails. Each volume stays at its
        point, in the viewer chosen. (A failed graph traversal left no path on the plot,
        a failed line add the line's 39 points on the plot and the slider; in the slice
        and 3-D viewers the PC1 positions lost their volumes.)
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.add_random_indices()
        traj.decode_all()
        traj.choose_viewer(viewer)
        shown = (
            "viewer",
            "panel",
            "showing",
            "markers",
            "path_points",
            "ticks",
            "list_ids",
            "ready",
            "decode",
        )
        before = (traj.state(*shown), shown_in(traj, viewer))
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points(how, 1)
                held.wait_for(1)
                if change == "axes":
                    traj.choose_axes("UMAP1", "UMAP2")
                    drawn = "s.axes[1] === 'UMAP2'"
                else:
                    traj.choose_colour("labels")
                    drawn = "s.plot_colour === 'k-means labels'"

                traj.wait_state(f"{drawn} && !s.busy.includes('plot')")
            held.fail(0)
        traj.settle()
        assert (traj.state(*shown), shown_in(traj, viewer)) == before

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="volumes drawn again while points are added along the line: until the "
        "reply the volumes follow the line's 39 points, so a ChimeraX render (Rotate X) "
        "or the ChimeraX viewer chosen meanwhile lays them onto those points, and once "
        "the add fails PC1 positions show other points' volumes (after Rotate X the "
        "slider can also keep 39 stops, 19 of them owed).",
    )
    @pytest.mark.parametrize(
        "change", ["rotate", "viewer"], ids=["Rotate X", "ChimeraX chosen"]
    )
    def test_the_volumes_drawn_again_while_points_are_added_stay_in_place(
        self, traj, browser_problems, pc1_volumes, as_shown, change
    ):
        """The path's volumes decoded; more points asked for along the line, and the
        volumes drawn again before the reply, which fails: Rotate X in the ChimeraX
        viewer, or ChimeraX chosen instead of the 2-D slices. Each volume stays at its
        point, as that change alone leaves it.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.add_random_indices()
        traj.decode_all()

        if change == "viewer":
            traj.choose_viewer("slice")

        listed = traj.state("list_ids")["list_ids"]
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points("line", 1)
                held.wait_for(1)
                if change == "rotate":
                    # The decoded particles' images are rendered again last.
                    with traj.page.expect_response(_VOLUMES):
                        traj.rotate_view("x")
                else:
                    traj.choose_viewer("chimerax")  # its images were kept: no request

                traj.wait_state(f"s.viewer === 'chimerax' && {AT_REST}")
            held.fail(0)
        traj.settle()
        shown = ("viewer", "markers", "path_points", "ticks", "ready", "decode")
        seen = (traj.state(*shown, "list_ids"), named(traj.shown_volumes()))
        assert seen == (
            {
                "viewer": "chimerax",
                "markers": [str(i) for i in range(1, 21)],
                "path_points": 20,
                "ticks": 20,
                "ready": [True] * 20,
                "decode": "Decode and render volumes",
                "list_ids": listed,
            },
            pc1_volumes + as_shown(rows_of(listed[10:])),
        )

    @pytest.mark.parametrize(
        "then",
        ["nothing", "reverse", "custom"],
        ids=["as it was", "reversed", "Other taken off"],
    )
    def test_more_neighbours_after_a_failed_traversal_run_it_again(
        self, traj, browser_problems, then
    ):
        """ "Could not find graph path": raising the neighbour counts runs the traversal
        again, without a second press of its button, on the path as it is shown; a
        reversed path has the same waypoints to join, and keeps its direction, and a
        particle set taken off stays off.
        """
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")

        if then == "custom":
            traj.add_random_indices()

        traj.add_points("graph", 2)
        assert traj.state("error_line")["error_line"].startswith("Could not find")

        if then == "reverse":
            traj.reverse()
        elif then == "custom":
            traj.toggle_particle_set("custom")
            assert traj.state("error_line")["error_line"].startswith("Could not find")

        traj.choose_neighbours(20, 20)
        state = traj.state("error_line", "list_ids", "path_points", "ticks")
        between = [name for name in state["list_ids"] if name.startswith("#")]
        waypoints = [name for name in state["list_ids"] if name not in between]
        assert waypoints == (PC1[::-1] if then == "reverse" else PC1)
        assert between and state == {
            "error_line": "",
            "list_ids": state["list_ids"],
            "path_points": 10 + len(between),
            "ticks": 10 + len(between),
        }

    @pytest.mark.parametrize("again", ["more neighbours", "its button"])
    def test_a_traversal_tried_again_while_other_axes_are_chosen_can_be_retried(
        self, traj, browser_problems, again
    ):
        """ "Could not find graph path"; the traversal tried again, and other axes chosen
        before its reply. Nothing is added, the failure stays shown, and raising the
        neighbour counts still runs the traversal. They did nothing while that failure
        stayed on the screen.
        """
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        traj.add_points("graph", 2)
        failure = traj.state("error_line")["error_line"]
        assert failure.startswith("Could not find")
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                if again == "more neighbours":
                    traj.choose("max-neighbors", "20")
                else:
                    traj.press("#btn-traj-manual-graph")

                held.wait_for(1)
                traj.choose_axes("UMAP1", "UMAP2")
                traj.wait_state("s.axes[1] === 'UMAP2' && !s.busy.includes('plot')")
            held.release()
        traj.settle()
        shown = ("markers", "path_points", "ticks", "list_ids", "error_line")
        assert traj.state(*shown) == {
            "markers": OPENED["markers"],
            "path_points": 10,
            "ticks": 10,
            "list_ids": PC1,
            "error_line": failure,
        }
        traj.choose_neighbours(20, 20)
        state = traj.state("error_line", "list_ids")
        added = [name for name in state["list_ids"] if name.startswith("#")]
        assert added and state["error_line"] == "", state

    @pytest.mark.parametrize(
        "then",
        ["retried", "line", "reset", "orders"],
        ids=[
            "tried again, its points taken off",
            "points added along the line, taken off",
            "Reset",
            "Inexact, then Original order",
        ],
    )
    def test_a_traversal_whose_failure_is_gone_is_not_run_by_the_neighbour_counts(
        self, traj, browser_problems, then
    ):
        """ "Could not find graph path", and then the failure is gone from the screen:
        the traversal tried again with more neighbours, or points added along the line,
        and what they added taken off with the Other set; or Reset; or another visit
        order and back. A change of the neighbour counts then changes nothing. After
        Reset the failure used to stay on the screen while the counts did nothing.
        """
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        traj.add_points("graph", 2)
        assert traj.state("error_line")["error_line"].startswith("Could not find")

        if then == "retried":
            traj.choose_neighbours(20, 20)
        elif then == "line":
            traj.add_points("line", 1)
        elif then == "reset":
            traj.reset()
        else:
            traj.choose_visit_order("heuristic")
            traj.choose_visit_order("preserve")

        if then in ("retried", "line"):
            listed = traj.state("list_ids")["list_ids"]
            assert any(name.startswith("#") for name in listed), listed
            traj.toggle_particle_set("custom")

        shown = (
            "error_line",
            "markers",
            "path_points",
            "ticks",
            "list_ids",
            "decode",
            "add_pressed",
        )
        gone = traj.state(*shown)
        assert gone["error_line"] == "" and gone["list_ids"] == PC1, gone
        traj.choose_neighbours(12, 6)
        assert traj.state(*shown) == gone

    def test_a_failed_traversal_with_no_waypoints_left_is_not_tried_again(
        self, traj, browser_problems
    ):
        """Every waypoint taken off while a traversal runs, and then it fails: a change
        of the neighbour counts has nothing to join.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.type_anchors(SIX)
        traj.toggle_particle_set("pc1")
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points("graph", 1)
                held.wait_for(1)
                traj.toggle_particle_set("custom")
            traj.wait_state("!s.particle_sets.includes('Other (all)')")
            held.fail(0)
        traj.settle()
        traj.choose_neighbours(12, 6)
        assert traj.state("add_pressed", "path_points", "markers") == {
            "add_pressed": [],
            "path_points": 0,
            "markers": [],
        }

    @pytest.mark.parametrize(
        "tab, add, then",
        [
            ("waypoint", "random indices", "reverse"),
            ("waypoint", "points along the line", "reverse"),
            ("direct", "random indices", "heuristic"),
        ],
        ids=[
            "random indices, Reverse",
            "points along the line, Reverse",
            "direct tab, random indices, Inexact",
        ],
    )
    def test_a_list_that_arrives_after_the_path_changed_is_not_shown(
        self, traj, plot_xy, tab, add, then
    ):
        """Points added, and the list of the longer path still on its way when the user
        reverses the path or chooses another visit order. The list shown at the end is
        that of the path on the plot.
        """
        if tab == "direct":
            traj.choose_tab("direct")
            traj.type_anchors(SIX)

        with HeldReplies(traj.page, _PATH, _first(_asks_for_the_list)) as held:
            with traj.overlapping():
                if add == "random indices":
                    traj.add_random_indices()
                else:
                    traj.add_points("line", 1)
                held.wait_for(1)
                traj.wait_state("!s.busy.length")
                if then == "reverse":
                    traj.reverse()
                else:
                    traj.choose_visit_order(then)
                    traj.wait_state(f"s.visit_order === '{then}'")
                traj.wait_state("!s.busy.length")
            held.release()
        traj.settle()
        assert traj.state("list_ids")["list_ids"] == listed_as_drawn(traj, plot_xy)

    def test_a_list_whose_request_fails_is_asked_for_again(
        self, traj, plot_xy, browser_problems
    ):
        """The particles of the points along the line are listed by a request of their
        own, asked for again when it fails. (The list used to show the line's midpoints
        in their place, "—": 19 lines for 16 points.)
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        with HeldReplies(traj.page, _PATH, _first(_asks_for_the_list)) as held:
            with traj.overlapping():
                traj.add_points("line", 1)
            held.wait_for(1)
            held.fail(0)
        traj.settle()
        assert traj.state("list_ids")["list_ids"] == listed_as_drawn(traj, plot_xy)

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="typed anchors the server refuses (a particle past the last one) take the "
        "path off the plot: no markers, a slider position for each typed particle, the "
        "typed particles left on in the Other set and offered to Decode.",
    )
    def test_typed_anchors_that_are_refused_leave_the_path_as_it_was(
        self, traj, browser_problems, catalog, dashboard_experiment
    ):
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        n = len(dashboard_experiment.plot_df)
        shown = (
            "markers",
            "path_points",
            "ticks",
            "list_ids",
            "decode",
            "particle_sets",
        )
        before = traj.state(*shown)
        traj.type_anchors(plain_particles([3, 5], catalog, n) + [n])  # n: past the last
        assert traj.state(*shown) == before
