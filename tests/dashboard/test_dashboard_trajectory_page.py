"""The trajectory creator as a user drives it: the page as it opens, its two tabs and
its path.

The particle sets, typed and random waypoints, points added between them, the axes and the
list of latent vectors. Waypoints at one particle among them: a PC sample's and the
particle's own, two PC samples', or a PC sample's and a k-means volume's picked with the
particle it was made from typed (one waypoint), through a Reverse. PC samples in their
own order again by Original order after Inexact and a Reverse. Points added along the
direct line after Inexact and a Reverse (as many as the PC samples chosen). Each
position with its own label and volume after Decode, the point each is drawn at, and the
particle taken off and put back. The PC1 points once particles are typed beside them. A
k-means volume picked, which stays chosen when an Other particle at its centre goes,
also after random indices in the direct tab. A particle taken off the direct tab's line
once it is snapped to particles and decoded, and put back: the others keep their places
and their volumes.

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


import re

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
    decode_button,
    decoded_rows,
    named,
    particles_passed,
    plain_particles,
    put_on,
    requests_to,
    run_with_pc1_particles_as_kmeans_centres,
)

pytestmark = pytest.mark.dashboard

# The runs a journey can be parametrized over (``stand_in_server``, indirectly): the
# fixture run, and the same run with the particles nearest two PC1 samples as k-means
# centres, as a run trained on a GPU can have them.
RUNS = ["the fixture run", "PC1 particles as k-means centres"]


@pytest.fixture(scope="module")
def fixture_run_server(dashboard_workdir):
    """The stand-in dashboard on the fixture run, the first of ``RUNS``."""
    with stand_in_dashboard(dashboard_workdir) as server:
        yield server


@pytest.fixture(scope="module")
def derived_run_server(dashboard_workdir, tmp_path_factory):
    """The stand-in dashboard on the second of ``RUNS``, whose particles nearest two
    PC1 samples are k-means centres.
    """
    run = run_with_pc1_particles_as_kmeans_centres(
        dashboard_workdir, tmp_path_factory.mktemp("shared_particles") / "run"
    )
    with stand_in_dashboard(run) as server:
        yield server


@pytest.fixture
def stand_in_server(request, fixture_run_server):
    """The stand-in dashboard on the fixture run, or on the other of ``RUNS`` for a
    journey parametrized over them (indirectly). Each run's server starts once for the
    file, in whatever order its journeys run.
    """
    if getattr(request, "param", RUNS[0]) == RUNS[1]:
        return request.getfixturevalue("derived_run_server")

    return fixture_run_server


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


@pytest.fixture
def as_shown(catalog):
    """What the viewer shows for a particle of the run served: its decoded volume, or,
    for the particle a k-means volume was made from, that catalog volume where the path
    takes it as that volume: the direct tab's line passed it, or the k-means set is
    chosen. A particle put on as itself (typed, drawn by Random, double-clicked) is
    decoded like any other: given ``line``, the particles the line passed, only those
    show their k-means volumes.
    """
    centres = {c["plot_row"]: c["hash"] for c in catalog if c["kind"] == "kmeans"}

    def shown(rows, line=None) -> list:
        return [
            centres.get(row, row) if line is None or row in line else row
            for row in rows
        ]

    return shown


@pytest.fixture(scope="module")
def plot_xy(dashboard_experiment):
    """Each particle's position on the trajectory plot (PC1, PC2)."""
    return np.asarray(
        dashboard_experiment.plot_df[["PC1", "PC2"]].values, dtype=np.float64
    )


@pytest.fixture(scope="module")
def catalogs() -> dict:
    """The analyze catalog of each run served (``catalog``), by its folder."""
    return {}


@pytest.fixture
def catalog(stand_in_server, catalogs, dashboard_experiment):
    """The analyze catalog of the run served, asked of it once: per volume, its marker
    on the plot, its nearest particle, its kind, its label and the identity its
    stand-in render carries.
    """
    from cryodrgn.dashboard.app import create_app
    from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_catalog

    run = stand_in_server["workdir"]

    if run in catalogs:
        return catalogs[run]

    paths = {
        c["id"]: c["path"]
        for c in discover_analyze_volume_catalog(dashboard_experiment)
    }
    with create_app(workdir=run).test_client() as client:
        markers = client.get(
            "/api/volume_viewer/analyze_markers?x=PC1&y=PC2"
        ).get_json()["markers"]
    catalogs[run] = [
        {
            "xy": np.asarray(m["xy"], dtype=np.float64),
            "plot_row": int(m["plot_row"]),
            "kind": m["kind"],
            "label": m["label"],
            "hash": catalog_identity(paths[m["vol_id"]]),
        }
        for m in markers
    ]

    return catalogs[run]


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

    def test_particles_typed_on_the_waypoint_tab_each_get_a_slider_position(self, traj):
        """Six particles typed on the waypoint tab join its ten PC1 volumes: the list, the
        volume slider and the button all count sixteen positions, none of them ready
        yet.
        """
        traj.type_anchors(SIX)
        state = traj.state("path_points", "slider_shown", "ticks", "ready", "decode")
        assert state == {
            "path_points": 16,
            "slider_shown": True,
            "ticks": 16,
            "ready": [False] * 16,
            "decode": "Decode 6 volumes and render 16 volumes",
        }

    @pytest.mark.parametrize("taken_off", ["its button", "the Other set", "PC1"])
    def test_the_particle_nearest_a_pc1_sample_typed_is_a_waypoint_of_its_own(
        self, traj, catalog, plot_xy, pc1_volumes, taken_off
    ):
        """The particle nearest PC1·1 typed beside another particle: a position of its
        own, at the particle, with its own volume, which its button, the Other set or
        PC1 taken off leaves as it should; its button or the Other set put back gives it
        a position again, after PC1·10's: the waypoints are in the order they were put
        on, so its button puts it after the other particle, and the Other set puts both
        back as typed. PC1·1's position used to stand for it (11 positions for 12
        waypoints), its button stayed on and changed nothing, and the Other set taken
        off read "Other (some)". (Its button put it back where it had been typed, before
        the other particle, which a path typed without it then answered otherwise.)
        """
        nearest = next(c["plot_row"] for c in catalog if c["label"] == "PC1·1")
        also_there = [
            c["label"]
            for c in catalog
            if c["plot_row"] == nearest and c["label"] != "PC1·1"
        ]
        if also_there:
            # (as on CI with Python 3.13 at 4.3.2-b3, where it carried Kmeans vol2, which
            # the page then shows there, as it should)
            pytest.skip(
                f"The particle nearest PC1·1 carries {also_there[0]} too in this "
                "fixture; this journey is of a particle with no catalog volume."
            )
        typed = [nearest] + plain_particles([50], catalog, len(plot_xy))
        traj.type_anchors(typed)
        traj.show_individual_volumes()
        traj.decode_all()
        own = traj.path_xy()[10]
        assert {
            **traj.state("list_ids", "positions", "particle_sets", "decode"),
            "at the particle": bool(np.abs(own - plot_xy[nearest]).max() < 1e-3),
            "volumes": named(traj.shown_volumes()),
        } == {
            "list_ids": PC1 + [f"#{row}" for row in typed],
            "positions": [f"PC1 vol{i}" for i in range(1, 11)]
            + ["traj vol11", "traj vol12"],
            "particle_sets": ["Kmeans5", "PC1 (all)", "PC2", "Other (all)"],
            "decode": "Decode and render volumes",
            "at the particle": True,
            "volumes": pc1_volumes + typed,
        }

        if taken_off == "its button":
            traj.toggle_volume(f"p{nearest}")
            left, sets = typed[1:], ["PC1 (all)", "PC2", "Other (some)"]
        elif taken_off == "the Other set":
            traj.toggle_particle_set("custom")
            left, sets = [], ["PC1 (all)", "PC2", "Other"]
        else:
            traj.toggle_particle_set("pc1")
            left, sets = typed, ["PC1", "PC2", "Other (all)"]

        pc1_stays = taken_off != "PC1"
        state = traj.state("list_ids", "particle_sets", "picker")
        others = [b for b in state["picker"] if b["row"] is not None]
        assert {
            "list_ids": state["list_ids"],
            "particle_sets": state["particle_sets"][1:],
            "others on": [b["row"] for b in others if b["on"]],
            "volumes": named(traj.shown_volumes()),
        } == {
            "list_ids": (PC1 if pc1_stays else []) + [f"#{row}" for row in left],
            "particle_sets": sets,
            "others on": left,
            "volumes": (pc1_volumes if pc1_stays else []) + left,
        }

        if not pc1_stays:
            return

        # Put back. The list is not compared: it leaves out a particle put back.
        if taken_off == "its button":
            traj.toggle_volume(f"p{nearest}")
            back = typed[1:] + typed[:1]
        else:
            traj.toggle_particle_set("custom")
            back = typed

        state = traj.state("positions", "path_points", "particle_sets", "picker")
        assert {
            "positions": state["positions"],
            "path_points": state["path_points"],
            "particle_sets": state["particle_sets"][1:],
            "on": f"p{nearest}" in [b["label"] for b in state["picker"] if b["on"]],
            "volumes": named(traj.shown_volumes()),
        } == {
            "positions": [f"PC1 vol{i}" for i in range(1, 11)]
            + ["traj vol11", "traj vol12"],
            "path_points": 12,
            "particle_sets": ["PC1 (all)", "PC2", "Other (all)"],
            "on": True,
            "volumes": pc1_volumes + back,
        }

    @pytest.mark.parametrize("stand_in_server", RUNS, indirect=True)
    @pytest.mark.parametrize(
        "order, then",
        [
            ("preserve", "Decode"),
            ("heuristic", "Decode"),
            ("preserve", "the direct tab and back"),
            ("heuristic", "the direct tab and back"),
            ("heuristic", "Original order"),
        ],
    )
    def test_two_waypoints_at_one_particle_keep_their_places_through_a_reverse(
        self, traj, catalog, plot_xy, order, then
    ):
        """The particle nearest PC1·2 typed beside another: PC1·2's position and the
        particle's own are at one particle (on the other run a k-means centre, decoded
        as itself like any typed particle). Original order or Inexact, then Reverse,
        which puts the particle's position first there. Then Decode what is owed, or
        (decoded first) the direct tab and back: each position keeps the waypoint the
        Reverse put there, and its slider label, the list, the path (PC1 samples at
        their markers) and the volume shown agree; in Original order with Decode after
        the Reverse the path is compared at the typed particles only. Or Original
        order: the waypoints in the order they were put on, the PC1 volumes and then
        the typed particles as typed, whatever order showed them before. (Taken in
        path order, PC1·2 came first there again. After the Reverse the button offered
        to render only; the decode then moved PC1·2 to the particle's position, or on
        the other run swapped the two labels and volumes under the list. Back from the
        direct tab the labels, the list and the path swapped them while the volumes
        stayed. Original order gave the other typed particle another place, and then
        left the typed particles where the Inexact order and the Reverse had put them.
        A typed k-means centre showed its k-means volume.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        marker = {c["label"]: c["xy"] for c in catalog}
        hashes = {c["label"]: c["hash"] for c in catalog}
        typed = [particle["PC1·2"]] + plain_particles([50], catalog, len(plot_xy))
        traj.type_anchors(typed)

        if then != "Decode":
            traj.decode_all()

        if order != "preserve":
            traj.choose_visit_order(order)

        listed = traj.state("list_ids")["list_ids"][::-1]
        traj.reverse()

        if then == "Decode":
            traj.decode_all()
        elif then == "Original order":
            traj.choose_visit_order("preserve")
            listed = [*PC1, *(f"#{row}" for row in typed)]
        else:
            traj.choose_tab("direct")
            traj.choose_tab("waypoint")

        def label(j: int, name: str) -> str:
            if name in particle:
                return name.replace("·", " vol")

            return f"traj vol{j + 1}"

        def volume(name: str):
            if name in hashes:
                return hashes[name]

            return int(name.lstrip("#"))

        def drawn_there(point, name: str) -> bool:
            if name in marker:
                return bool(np.abs(point - marker[name]).max() < 5e-3)

            return bool(np.abs(point - plot_xy[int(name.lstrip("#"))]).max() < 5e-3)

        # Typed particles leave each PC1 point at the particle nearest its sample
        # until a choice draws the path again, and in Original order neither Reverse
        # nor Decode draws it: there the PC1 points are left out (None), and
        # test_particles_typed_beside_pc1_leave_the_pc1_points_at_their_samples
        # records the defect.
        left_out = PC1 if (order, then) == ("preserve", "Decode") else []
        state = traj.state("list_ids", "positions")
        path = traj.path_xy()
        assert {
            "listed": state["list_ids"],
            "labels": state["positions"],
            "drawn there": [
                None if name in left_out else drawn_there(point, name)
                for point, name in zip(path, listed)
            ],
            "shown": named(traj.shown_volumes()),
        } == {
            "listed": listed,
            "labels": [label(j, name) for j, name in enumerate(listed)],
            "drawn there": [None if name in left_out else True for name in listed],
            "shown": [volume(name) for name in listed],
        }

    @pytest.mark.parametrize("stand_in_server", RUNS[1:], indirect=True)
    @pytest.mark.parametrize("then", ["Decode", "the direct tab and back"])
    def test_a_kmeans_volume_picked_and_its_particle_typed_are_one_waypoint(
        self, traj, catalog, plot_xy, then
    ):
        """The particle nearest PC1·2, a k-means centre on this run, typed beside
        another particle, and that k-means volume picked: the volume and the particle it
        was made from are one waypoint, which shares the particle with PC1·2. Reverse,
        then Decode what is owed (the other particle's volume), or (decoded first) the
        direct tab and back: each position keeps the waypoint the Reverse put there,
        and its slider label, the list, the point drawn and the volume shown agree.
        (Were they two waypoints, the particle would hold three for its two positions,
        and path order would swap PC1·2 and the k-means volume there.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        marker = {c["label"]: c["xy"] for c in catalog}
        hashes = {c["label"]: c["hash"] for c in catalog}
        centres = {c["plot_row"]: c["label"] for c in catalog if c["label"][0] == "K"}
        typed = [particle["PC1·2"]] + plain_particles([50], catalog, len(plot_xy))
        traj.type_anchors(typed)
        traj.show_individual_volumes()
        traj.toggle_volume(centres[typed[0]])

        if then != "Decode":
            traj.decode_all()

        listed = traj.state("list_ids")["list_ids"][::-1]
        traj.reverse()
        owed = traj.state("decode")["decode"]

        if then == "Decode":
            traj.decode_all()
        else:
            traj.choose_tab("direct")
            traj.choose_tab("waypoint")

        def label(j: int, name: str) -> str:
            if name in particle:
                return name.replace("·", " vol")

            row = int(name[1:])

            return (
                f"Kmeans vol{centres[row][1:]}"
                if row in centres
                else f"traj vol{j + 1}"
            )

        def volume(name: str):
            if name in hashes:
                return hashes[name]

            row = int(name[1:])

            return hashes[centres[row]] if row in centres else row

        def drawn_there(point, name: str) -> bool:
            there = marker[name] if name in marker else plot_xy[int(name[1:])]

            return bool(np.abs(point - there).max() < 5e-3)

        state = traj.state("list_ids", "positions")
        assert {
            "owed after the Reverse": owed,
            "listed": state["list_ids"],
            "labels": state["positions"],
            "drawn there": [
                drawn_there(point, name) for point, name in zip(traj.path_xy(), listed)
            ],
            "shown": named(traj.shown_volumes()),
        } == {
            "owed after the Reverse": "Decode 1 volume and render 12 volumes"
            if then == "Decode"
            else "Decode and render volumes",
            "listed": listed,
            "labels": [label(j, name) for j, name in enumerate(listed)],
            "drawn there": [True] * len(listed),
            "shown": [volume(name) for name in listed],
        }

    @pytest.mark.parametrize("then", ["Decode", "the direct tab and back"])
    def test_pc_samples_at_one_particle_keep_their_places_through_a_reverse(
        self, traj, catalog, plot_xy, then
    ):
        """PC2 beside two typed particles, where PC2·3 to PC2·6 have one nearest
        particle and PC2·7 and PC2·8 another; Reverse, then Decode what is owed, or
        (decoded first) the direct tab and back. Each position keeps the PC sample the
        Reverse put there: its slider label, the list and the volume shown agree.
        (Taken in path order at those particles, after the Reverse the button offered
        to render only; back from the direct tab the positions listed and labelled
        PC2·7 and PC2·8 showed each other's volume, those of PC2·3 to PC2·6 those of
        PC2·6 to PC2·3.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        hashes = {c["label"]: c["hash"] for c in catalog}
        pc2 = [f"PC2·{i}" for i in range(10, 0, -1)]
        shared = len({particle[name] for name in pc2}) < len(pc2)
        assert shared, "no two PC2 samples of the run have one nearest particle"
        typed = plain_particles([50, 60], catalog, len(plot_xy))
        traj.toggle_particle_set("pc2")
        traj.type_anchors(typed)

        if then != "Decode":
            traj.decode_all()

        traj.reverse()

        if then == "Decode":
            owed = traj.state("decode")["decode"]
            assert owed == "Decode 2 volumes and render 12 volumes"
            traj.decode_all()
        else:
            traj.choose_tab("direct")
            traj.choose_tab("waypoint")

        state = traj.state("list_ids", "positions")
        assert {
            "listed": state["list_ids"],
            "labels": state["positions"],
            "shown": named(traj.shown_volumes()),
        } == {
            "listed": [f"#{row}" for row in typed[::-1]] + pc2,
            "labels": ["traj vol1", "traj vol2"]
            + [name.replace("·", " vol") for name in pc2],
            "shown": typed[::-1] + [hashes[name] for name in pc2],
        }

    @pytest.mark.parametrize("decoded", [False, True], ids=["owed", "decoded first"])
    def test_pc_samples_at_one_particle_take_their_own_order_again_in_original_order(
        self, traj, catalog, plot_xy, decoded
    ):
        """PC2 beside two typed particles, where PC2·3 to PC2·6 have one nearest
        particle and PC2·7 and PC2·8 another; Inexact, Reverse and Original order, then
        Decode what is owed (or, decoded first, nothing). The waypoints are in the
        order they were put on, whatever order showed them before: the PC2 samples in
        their own order, then the typed particles as typed; and at each position the
        list, the slider label, the point drawn and the volume shown agree. (Original
        order kept the reversed order at those particles: PC2·6 to PC2·3, then PC2·8
        and PC2·7, listed, labelled, drawn and shown so; and then it left the typed
        particles where the Inexact order and the Reverse had put them.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        marker = {c["label"]: c["xy"] for c in catalog}
        hashes = {c["label"]: c["hash"] for c in catalog}
        pc2 = [f"PC2·{i}" for i in range(1, 11)]
        shared = len({particle[name] for name in pc2}) < len(pc2)
        assert shared, "no two PC2 samples of the run have one nearest particle"
        typed = plain_particles([50, 60], catalog, len(plot_xy))
        traj.toggle_particle_set("pc2")
        traj.type_anchors(typed)

        if decoded:
            traj.decode_all()

        traj.choose_visit_order("heuristic")
        traj.reverse()
        traj.choose_visit_order("preserve")
        traj.decode_all()
        listed = [*pc2, *(f"#{row}" for row in typed)]

        def label(j: int, name: str) -> str:
            return name.replace("·", " vol") if name in particle else f"traj vol{j + 1}"

        def drawn_there(point, name: str) -> bool:
            there = marker[name] if name in marker else plot_xy[int(name[1:])]

            return bool(np.abs(point - there).max() < 5e-3)

        state = traj.state("list_ids", "positions")
        assert {
            "listed": state["list_ids"],
            "labels": state["positions"],
            "drawn there": [
                drawn_there(point, name) for point, name in zip(traj.path_xy(), listed)
            ],
            "shown": named(traj.shown_volumes()),
        } == {
            "listed": listed,
            "labels": [label(j, name) for j, name in enumerate(listed)],
            "drawn there": [True] * len(listed),
            "shown": [hashes[n] if n in hashes else int(n[1:]) for n in listed],
        }

    def test_inexact_does_not_double_back_through_pc_samples_at_one_particle(
        self, traj, catalog, plot_xy
    ):
        typed = plain_particles([50, 60], catalog, len(plot_xy))
        markers = {entry["label"]: entry for entry in catalog}
        shared = [markers[f"PC2·{i}"]["plot_row"] for i in range(3, 9)]
        if shared != [45, 45, 45, 45, 72, 72]:
            pytest.skip(
                "This reproduction needs the original PC2 shared-particle layout."
            )
        traj.toggle_particle_set("pc2")
        traj.type_anchors(typed)
        traj.choose_visit_order("heuristic")
        listed = traj.state("list_ids")["list_ids"]
        rows = [
            markers[name]["plot_row"] if name in markers else int(name[1:])
            for name in listed
        ]
        points = np.asarray(traj.path_xy())
        assert len(points) == len(rows)

        def distance(xy):
            return np.linalg.norm(np.diff(xy, axis=0), axis=1).sum()

        shorter = []
        start = 0
        while start < len(rows):
            stop = start + 1
            while stop < len(rows) and rows[stop] == rows[start]:
                stop += 1
            if stop - start > 1:
                # Compare the same neighbours and the same samples; only the
                # direction through this group changes.
                left, right = max(0, start - 1), min(len(rows), stop + 1)
                current = points[left:right]
                reversed_group = current.copy()
                reversed_group[start - left : stop - left] = points[start:stop][::-1]
                if distance(current) > distance(reversed_group) + 1e-3:
                    shorter.append(listed[start:stop])
            start = stop
        assert not shorter, shorter

    def test_an_other_particle_put_back_is_listed_at_its_restored_position(
        self, traj, catalog, plot_xy
    ):
        nearest = next(
            entry["plot_row"] for entry in catalog if entry["label"] == "PC1·1"
        )
        other = plain_particles([50], catalog, len(plot_xy))[0]
        traj.type_anchors([nearest, other])
        traj.decode_all()
        before = traj.state("positions", "list_ids")
        assert before["list_ids"].count(f"#{nearest}") == 1
        traj.show_individual_volumes()
        traj.toggle_volume(f"p{nearest}")
        traj.toggle_volume(f"p{nearest}")
        assert traj.state("positions") == {"positions": before["positions"]}
        assert traj.state("list_ids")["list_ids"].count(f"#{nearest}") == 1

    def test_a_latent_list_that_cannot_be_refreshed_does_not_show_removed_points(
        self, traj, browser_problems
    ):
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.type_anchors(SIX)
        traj.show_individual_volumes()
        name = f"#{SIX[0]}"
        assert name in traj.state("list_ids")["list_ids"]

        def lists_latents(req):
            return bool(_body(req).get("traj_xy"))

        with HeldReplies(traj.page, _PATH, lists_latents) as held:
            with traj.overlapping():
                traj.toggle_volume(f"p{SIX[0]}")
                held.wait_for(1)
            held.fail(0)
            held.wait_for(2)
            held.fail(1)
        traj.settle()
        assert name not in traj.state("list_ids")["list_ids"]

    def test_the_latent_list_places_each_pc1_point_where_the_path_draws_it(self, traj):
        """The PC1 set alone, as the page opens: beside each point, the list gives its
        place on the plot, the point of the path line drawn for it (to the list's
        precision)."""
        state = traj.state("list_ids", "list_xy", "path_xy")
        assert state["list_ids"] == [f"PC1·{k}" for k in range(1, 11)]
        assert None not in state["list_xy"], state["list_xy"]
        assert np.allclose(state["list_xy"], state["path_xy"], rtol=0.01, atol=0.051)

    @pytest.mark.parametrize("decoded", [False, True], ids=["owed", "decoded first"])
    def test_original_order_keeps_waypoint_slots_when_points_are_added(
        self, traj, catalog, plot_xy, decoded
    ):
        typed = plain_particles([50, 60], catalog, len(plot_xy))
        traj.toggle_particle_set("pc2")
        traj.type_anchors(typed)
        if decoded:
            traj.decode_all()
        traj.choose_visit_order("heuristic")
        traj.reverse()
        traj.choose_visit_order("preserve")
        traj.add_points("line", 1)
        seen = self.along_the_path(traj, catalog)
        assert seen["labels"] == seen["expected labels"]
        assert len(seen["shown"]) == len(seen["expected shown"])
        misplaced = [
            (name, shown, expected)
            for name, shown, expected in zip(
                seen["listed"], seen["shown"], seen["expected shown"]
            )
            if shown != "nothing" and shown != expected
        ]
        assert not misplaced, misplaced

    @staticmethod
    def along_the_path(traj, catalog) -> dict:
        """The list, the slider labels and the volumes shown along the path (each
        position clicked), with what each should be: a PC2 sample's own label and
        volume, any particle's decoded one, a k-means centre's too (typed or added
        along the line, it is a particle like the others).
        """
        hashes = {c["label"]: c["hash"] for c in catalog}
        state = traj.state("list_ids", "positions")
        listed = state["list_ids"]

        def label(j: int, name: str) -> str:
            if name in hashes:
                return name.replace("·", " vol")

            return f"traj vol{j + 1}"

        def volume(name: str):
            if name in hashes:
                return hashes[name]

            return int(name[1:])

        return {
            "listed": listed,
            "labels": state["positions"],
            "shown": named(traj.clicked_volumes()),
            "expected labels": [label(j, name) for j, name in enumerate(listed)],
            "expected shown": [volume(name) for name in listed],
        }

    @staticmethod
    def waypoints_kept(listed, catalog, typed) -> dict:
        """Each PC2 sample listed once and each typed particle listed; points added;
        and two neighbouring positions at one particle only where both are PC2 samples.
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        pc2 = [name for name in listed if name.startswith("PC2·")]
        at = [particle[name] if name in particle else int(name[1:]) for name in listed]
        added = [n for n in listed if n[0] == "#" and int(n[1:]) not in typed]

        return {
            "PC2 samples": sorted(pc2, key=lambda name: int(name.split("·")[1])),
            "typed": [f"#{row}" in listed for row in typed],
            "points added": bool(added),
            "an added point beside its particle": [
                (left, right)
                for (left, right), (a, b) in zip(
                    zip(listed, listed[1:]), zip(at, at[1:])
                )
                if a == b and not (left in pc2 and right in pc2)
            ],
        }

    @pytest.mark.parametrize(
        "original", [False, True], ids=["reversed", "Original order again"]
    )
    def test_points_added_along_a_line_after_a_reversed_tour_show_their_own_volumes(
        self, traj, catalog, plot_xy, original
    ):
        """PC2 beside two typed particles, Inexact and Reverse (and Original order),
        then one point added along the direct line between each two waypoints: every
        waypoint keeps a position of its own, PC2 samples that share a nearest particle
        too, and a point added at the particle of a point beside it is not one. After
        Decode, the list, the slider labels and the volumes shown agree at each
        position. (Samples that shared a particle with the waypoint before them were
        left out, and where a point added there came first, the particle stood in for
        them. Before that, every position took a PC2 sample's id: the labels read PC2
        vol1 to PC2 vol10, and the PC2 positions showed other samples' volumes, in
        Original order the particles' positions too.)
        """
        typed = plain_particles([50, 60], catalog, len(plot_xy))
        traj.toggle_particle_set("pc2")
        traj.type_anchors(typed)
        traj.choose_visit_order("heuristic")
        traj.reverse()

        if original:
            traj.choose_visit_order("preserve")

        traj.add_points("line", 1)
        traj.decode_all()
        seen = self.along_the_path(traj, catalog)
        assert self.waypoints_kept(seen["listed"], catalog, typed) == {
            "PC2 samples": [f"PC2·{i}" for i in range(1, 11)],
            "typed": [True, True],
            "points added": True,
            "an added point beside its particle": [],
        }
        assert {"labels": seen["labels"], "shown": seen["shown"]} == {
            "labels": seen["expected labels"],
            "shown": seen["expected shown"],
        }

    @pytest.mark.parametrize(
        "typed", [[50, 60], []], ids=["two typed particles", "PC2 alone"]
    )
    def test_points_added_along_a_line_after_a_decode_are_decoded(
        self, traj, catalog, plot_xy, typed
    ):
        """PC2 (beside two typed particles) decoded, then one point added along the
        direct line between each two waypoints, and Decode pressed until it owes
        nothing: every position is ready, every waypoint kept, and the list, the slider
        labels and the volumes shown agree. (A particle added at a position a PC2
        sample had held counted as that sample's catalog volume, decoded: Decode left
        it out, Render could not draw it, and the button stayed at "Render 3 volumes".
        With PC2 alone the slider kept positions past the end of the path, and the
        samples showed the volumes of those that had held their positions.)
        """
        typed = plain_particles(typed, catalog, len(plot_xy)) if typed else []
        traj.toggle_particle_set("pc2")

        if typed:
            traj.type_anchors(typed)

        traj.decode_all()
        traj.add_points("line", 1)
        traj.decode_all()
        owed = traj.state("decode", "ready", "path_points")
        seen = self.along_the_path(traj, catalog)
        assert owed == {
            "decode": "Decode and render volumes",
            "ready": [True] * len(seen["listed"]),
            "path_points": len(seen["listed"]),
        }
        assert self.waypoints_kept(seen["listed"], catalog, typed) == {
            "PC2 samples": [f"PC2·{i}" for i in range(1, 11)],
            "typed": [True] * len(typed),
            "points added": True,
            "an added point beside its particle": [],
        }
        assert {"labels": seen["labels"], "shown": seen["shown"]} == {
            "labels": seen["expected labels"],
            "shown": seen["expected shown"],
        }

    def test_particles_typed_after_a_decode_and_reversed_to_the_front_are_decoded(
        self, traj, catalog, plot_xy
    ):
        """PC2 beside two typed particles decoded, then two more typed and the path
        reversed, which puts them first, and Decode pressed until it owes nothing:
        every position is ready, and the list, the slider labels and the volumes shown
        agree. (The new particles counted as the catalog volumes of the PC2 samples that
        had held their positions, decoded: Decode left them out, Render could not draw
        them, and the button stayed at "Render 2 volumes".)
        """
        typed = plain_particles([50, 60, 70, 80], catalog, len(plot_xy))
        traj.toggle_particle_set("pc2")
        traj.type_anchors(typed[:2])
        traj.decode_all()
        traj.type_anchors(typed)
        traj.reverse()
        traj.decode_all()
        owed = traj.state("decode", "ready")
        seen = self.along_the_path(traj, catalog)
        assert seen["listed"][:2] == [f"#{row}" for row in typed[:1:-1]]
        assert owed == {
            "decode": "Decode and render volumes",
            "ready": [True] * len(seen["listed"]),
        }
        assert {"labels": seen["labels"], "shown": seen["shown"]} == {
            "labels": seen["expected labels"],
            "shown": seen["expected shown"],
        }

    def test_a_pc_sample_beside_the_particle_nearest_it_is_drawn_at_its_sample(
        self, traj, catalog, plot_xy
    ):
        """The particle nearest PC1·2 typed beside another, and its button pressed off
        and on: PC1·2's point is at its sample and the particle's at the particle. Both
        were drawn at the particle.
        """
        sample = next(c for c in catalog if c["label"] == "PC1·2")
        typed = [sample["plot_row"]] + plain_particles([50], catalog, len(plot_xy))
        traj.type_anchors(typed)
        traj.show_individual_volumes()
        traj.toggle_volume(f"p{typed[0]}")
        traj.toggle_volume(f"p{typed[0]}")
        path = traj.path_xy()
        own = traj.state("list_ids")["list_ids"].index(f"#{typed[0]}")
        assert {
            "PC1·2": bool(np.abs(path[1] - sample["xy"]).max() < 5e-3),
            "the particle": bool(np.abs(path[own] - plot_xy[typed[0]]).max() < 5e-3),
        } == {"PC1·2": True, "the particle": True}

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="particles typed beside PC1 move each PC1 point to the particle nearest "
        "its sample: the path takes the traj_xy of the /api/trajectory_coords reply to "
        "the typed anchors, which has every anchor at its particle "
        "(applyTrajectoryCoordsPayload in trajectory_page.js, then applyCoordsPayload "
        "and setAnchorPathXY in trajectory_path.js), and keeps it until a choice draws "
        "the path again.",
    )
    def test_particles_typed_beside_pc1_leave_the_pc1_points_at_their_samples(
        self, traj, catalog, plot_xy
    ):
        """The page opens with each PC1 point at its sample; particles typed in the
        waypoint tab join the path after them and move none of them.
        """
        sample = {c["label"]: c["xy"] for c in catalog}
        nearest = {c["label"]: plot_xy[c["plot_row"]] for c in catalog}

        def drawn_at(point, name: str) -> str:
            if np.abs(point - sample[name]).max() < 5e-3:
                return "its sample"

            if np.abs(point - nearest[name]).max() < 5e-3:
                return "its nearest particle"

            return "elsewhere"

        typed = plain_particles([50, 60], catalog, len(plot_xy))
        traj.type_anchors(typed)
        # They join the path; a page that never shows them is stuck, not this defect.
        traj.wait_state(f"s.path_points === {len(PC1) + len(typed)}")
        path = traj.path_xy()
        assert {
            name: drawn_at(point, name) for point, name in zip(path, PC1)
        } == dict.fromkeys(PC1, "its sample")

    @pytest.mark.parametrize(
        "tab, volume", [("waypoint", "K2"), ("direct", "K2"), ("direct", "PC2·3")]
    )
    def test_a_double_click_on_a_particle_takes_the_volumes_standing_on_it_off(
        self, traj, catalog, tab, volume
    ):
        """A particle set chosen, then a double click on a particle a volume of it
        stands on: K2's, which K2 was made from, or on the direct tab, whose path goes
        through each volume's particle, the particle nearest PC2·3. Every volume chosen
        there goes, and the set reads "(some)". (The double click changed nothing there,
        and on the direct tab gave the particle an Other button.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        group, prefix, label = (
            ("kmeans", "K", "Kmeans vol")
            if volume[0] == "K"
            else ("pc2", "PC2·", "PC2 vol")
        )

        if tab == "direct":
            traj.choose_tab("direct")

        traj.toggle_particle_set(group)
        traj.double_click_particle(particle[volume])
        traj.settle()
        left = [
            c["label"]
            for c in catalog
            if c["label"].startswith(prefix) and c["plot_row"] != particle[volume]
        ]
        assert traj.state("particle_sets", "positions") == {
            "particle_sets": [
                "Kmeans5 (some)" if group == "kmeans" else "Kmeans5",
                "PC1",
                "PC2 (some)" if group == "pc2" else "PC2",
                "Other",
            ],
            "positions": [label + name[len(prefix) :] for name in left],
        }

    @pytest.mark.parametrize(
        "tab, volume", [("waypoint", "K2"), ("direct", "K2"), ("direct", "PC2·3")]
    )
    def test_a_second_double_click_puts_the_volumes_standing_there_back_as_they_were(
        self, traj, catalog, tab, volume
    ):
        """A particle set chosen, then two double clicks on the particle a volume of it
        stands on: the volumes the first took off come back as themselves, each at its
        place in its set, K2 as K2 and PC2·3 to PC2·6 as those four, and the set reads
        "(all)" again. (The second double click put the particle on as an Other
        particle, last on the waypoint tab, and the set stayed "(some)".)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}

        if tab == "direct":
            traj.choose_tab("direct")

        traj.toggle_particle_set("kmeans" if volume[0] == "K" else "pc2")
        chosen = traj.state("particle_sets", "positions", "list_ids")

        for _ in range(2):
            traj.double_click_particle(particle[volume])
            traj.settle()

        assert traj.state("particle_sets", "positions", "list_ids") == chosen

    @pytest.mark.parametrize(
        "taken_off", ["the Other set", "one of them", "a particle beside one"]
    )
    def test_other_particles_at_kmeans_centres_taken_off_leave_the_kmeans_set_chosen(
        self, traj, catalog, plot_xy, taken_off
    ):
        """K2's and K5's particles typed on the PC1 path, then the k-means set chosen
        beside them: one position for each k-means volume. Taking the Other set or
        K2's particle off leaves the set chosen, with its five positions. Each took the
        k-means volumes at those particles off with it: the Other set left
        "Kmeans5 (some)" and three positions, K2's particle K5's position twice and
        K2's none. K5's particle typed beside another particle, which is then taken
        off, is the same: K5's position came twice.
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        typed = [particle["K2"], particle["K5"]]
        kmeans = [f"Kmeans vol{i}" for i in range(1, 6)]
        on_path = kmeans

        if taken_off == "a particle beside one":
            typed = [particle["K5"]] + plain_particles([50], catalog, len(plot_xy))
            on_path = kmeans + ["traj vol6"]

        traj.type_anchors(typed)
        traj.toggle_particle_set("kmeans")
        shown = ("particle_sets", "positions")
        assert traj.state(*shown) == {
            "particle_sets": ["Kmeans5 (all)", "PC1", "PC2", "Other (all)"],
            "positions": on_path,
        }

        if taken_off == "the Other set":
            traj.toggle_particle_set("custom")
            other = "Other"
        else:
            off = typed[0] if taken_off == "one of them" else typed[1]
            traj.show_individual_volumes()
            traj.toggle_volume(f"p{off}")
            other = "Other (some)"

        assert traj.state(*shown) == {
            "particle_sets": ["Kmeans5 (all)", "PC1", "PC2", other],
            "positions": kmeans,
        }

    @pytest.mark.parametrize("stand_in_server", RUNS[1:], indirect=True)
    def test_a_pc1_volume_taken_off_leaves_the_kmeans_volume_picked_at_its_particle(
        self, traj, catalog
    ):
        """The k-means volume whose centre is the particle nearest a PC1 sample, picked
        beside the PC1 volumes, then that PC1 volume taken off: the k-means volume stays
        chosen. It was taken off too, as the volume at the same particle.
        """
        centres = {c["plot_row"]: c["label"] for c in catalog if c["label"][0] == "K"}
        sample, centre = next(
            (c["label"], centres[c["plot_row"]])
            for c in catalog
            if c["label"].startswith("PC1·") and c["plot_row"] in centres
        )
        traj.show_individual_volumes()
        traj.toggle_volume(centre)
        traj.toggle_volume(sample)
        state = traj.state("particle_sets", "picker", "path_points")
        assert {
            "particle_sets": state["particle_sets"][:2],
            "chosen": [b["label"] for b in state["picker"] if b["on"]],
            "path_points": state["path_points"],
        } == {
            "particle_sets": ["Kmeans5 (some)", "PC1 (some)"],
            "chosen": [centre] + [name for name in PC1 if name != sample],
            "path_points": 10,
        }

    @pytest.mark.parametrize("stand_in_server", RUNS[1:], indirect=True)
    @pytest.mark.parametrize("interpolation", ["direct", "nearest"])
    def test_random_indices_on_a_decoded_line_through_centres_decode_what_is_owed(
        self, traj, catalog, plot_xy, as_shown, interpolation
    ):
        """The direct tab's line, which passes the particles nearest PC1·2 and PC1·5
        (k-means centres on this run), decoded; random indices added, Inexact, and
        decoded again. The line's points are particles now, the centres too: each
        position shows its particle's volume (a centre the line passed, its k-means
        volume; a random particle, its own), and only particles without one are
        decoded: the random ones, and on a Direct line its ends, which were PC1·1's and
        PC1·10's volumes (its other points decoded the particles nearest them). The
        centres join no selection: the path is one of particles, with Remove indices
        and no "Points" menu, and its interpolation radios, locked, show the line's.
        (The centres joined the selection with the random indices, which made the path
        a particle set's, and each centre took the image of another point. A Direct
        line's particles were decoded again. The radios of a snapped line read Direct.)
        """
        centres = {c["plot_row"] for c in catalog if c["kind"] == "kmeans"}
        traj.choose_tab("direct")
        traj.choose_interpolation(interpolation)
        traj.decode_all()
        snapped = interpolation == "nearest"
        passed = particles_passed(traj, plot_xy)
        line = passed if snapped else passed[1:-1]
        traj.add_random_indices()
        added = rows_of(traj.state("list_ids")["list_ids"])
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.choose_visit_order("heuristic")
        traj.decode_all()
        state = traj.state("list_ids", "list_z", "ready", "enabled", "interpolation")
        rows = rows_of(state["list_ids"])
        shown = traj.clicked_volumes()
        # The random particles, wherever double clicks on them would put them, and a
        # Direct line's own points.
        owed = [row for row in added if row not in line]
        assert {
            "ready": state["ready"],
            "remove indices": state["enabled"]["remove_indices"],
            "points menu": state["enabled"]["points"],
            "interpolation": [state["interpolation"], state["enabled"]["snap"]],
            "shown": named(shown),
            "decoded": sorted(decoded_rows(asked)),
        } == {
            "ready": [True] * len(rows),
            "remove indices": True,
            "points menu": False,
            "interpolation": [interpolation, False],
            "shown": as_shown(rows, line=passed),
            "decoded": sorted(
                row for row in owed if row not in centres or row not in passed
            ),
        }
        for row, volume, z in zip(rows, shown, state["list_z"]):
            if "z" in volume:
                np.testing.assert_allclose(volume["z"], z, atol=2e-3, err_msg=f"#{row}")

    @pytest.mark.parametrize("stand_in_server", RUNS[1:], indirect=True)
    def test_the_first_decode_accepts_typed_and_random_points_on_a_line_through_centres(
        self, traj, catalog, as_shown
    ):
        traj.choose_tab("direct")
        traj.add_random_indices()
        existing = rows_of(traj.state("list_ids")["list_ids"])
        centres = {entry["plot_row"] for entry in catalog if entry["kind"] == "kmeans"}
        typed = [
            row for row in range(100) if row not in existing and row not in centres
        ][:2]
        traj.type_anchors(typed)
        traj.decode_all()
        state = traj.state("list_ids", "ready", "enabled")
        rows = rows_of(state["list_ids"])
        assert set(typed) <= set(rows)
        assert {
            "remove indices": state["enabled"]["remove_indices"],
            "points menu": state["enabled"]["points"],
            "ready": state["ready"],
            "shown": named(traj.clicked_volumes()),
        } == {
            "remove indices": True,
            "points menu": False,
            "ready": [True] * len(rows),
            "shown": as_shown(rows),
        }

    @pytest.mark.parametrize("stand_in_server", RUNS[1:], indirect=True)
    def test_reset_after_random_indices_on_a_line_through_centres_gives_points_back(
        self, traj
    ):
        """The direct tab, whose line passes the particles nearest PC1·2 and PC1·5
        (k-means centres on this run); random indices added and Inexact chosen: the
        centres stay particles of the path, a path of particles with Remove indices and
        no "Points" menu. Then Reset: the tab is as it opened, the menu there to use.
        (The centres joined the selection with the random indices, which made the path
        a particle set's, and Reset left the menu hidden.)
        """
        traj.choose_tab("direct")
        shown = ("tab", "points_menu", "interpolation", "visit_order", "path_points")
        opened = {**traj.state(*shown), **traj.state("enabled")}
        traj.add_random_indices()
        traj.choose_visit_order("heuristic")
        enabled = traj.state("enabled")["enabled"]
        assert {"remove indices": True, "points menu": False} == {
            "remove indices": enabled["remove_indices"],
            "points menu": enabled["points"],
        }
        traj.reset()
        assert {**traj.state(*shown), **traj.state("enabled")} == opened
        traj.choose_points(2)
        assert traj.state("path_points") == {"path_points": 2}

    def test_reset_after_the_kmeans_set_chosen_in_the_direct_tab_gives_points_back(
        self, traj
    ):
        """The k-means set chosen in the direct tab makes the path the set's, without a
        "Points" menu; Reset gives the tab as it opened, the menu there to use. (Reset
        emptied the selection and left the menu hidden.)
        """
        traj.choose_tab("direct")
        shown = ("tab", "points_menu", "interpolation", "visit_order", "path_points")
        opened = {**traj.state(*shown), **traj.state("enabled")}
        traj.toggle_particle_set("kmeans")
        traj.reset()
        assert {**traj.state(*shown), **traj.state("enabled")} == opened
        traj.choose_points(2)
        assert traj.state("path_points") == {"path_points": 2}

    def test_a_kmeans_volume_picked_stays_chosen_after_random_indices_in_the_direct_tab(
        self, traj, catalog, plot_xy
    ):
        """K2 picked beside PC1; the direct tab, whose line starts at K2's particle, and
        random indices added there; back in the waypoint tab, K2's particle typed beside
        another particle and taken off again. K2 stays chosen, as without the visit to
        the direct tab. (The random indices marked K2 as a volume that joined the
        selection for a particle of the line, the mark outlived the visit, and the
        particle taken off took K2 with it.)
        """
        particle = {c["label"]: c["plot_row"] for c in catalog}
        typed = [particle["K2"]] + plain_particles([50], catalog, len(plot_xy))
        traj.show_individual_volumes()
        traj.toggle_volume("K2")
        traj.choose_tab("direct")
        traj.add_random_indices()
        traj.choose_tab("waypoint")
        traj.type_anchors(typed)
        traj.toggle_volume(f"p{typed[0]}")
        state = traj.state("particle_sets", "picker", "positions")
        assert {
            "particle_sets": state["particle_sets"],
            "chosen": [b["label"] for b in state["picker"] if b["on"]],
            "positions": state["positions"],
        } == {
            "particle_sets": ["Kmeans5 (some)", "PC1 (all)", "PC2", "Other (some)"],
            "chosen": ["K2"] + PC1 + [f"p{typed[1]}"],
            # K2, picked beside PC1, goes last, where a double click on it puts it.
            "positions": [f"PC1 vol{i}" for i in range(1, 11)]
            + ["Kmeans vol2", "traj vol12"],
        }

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

    @pytest.mark.parametrize("tab", ["waypoint", "direct"])
    @pytest.mark.parametrize(
        "beside", [False, True], ids=["centres alone", "a centre and two particles"]
    )
    def test_kmeans_centres_typed_with_no_set_chosen_show_their_decoded_volumes(
        self, traj, dashboard_experiment, catalog, plot_xy, beside, tab
    ):
        """K-means centre particles typed (two of them, or the first one beside two
        other particles), with the PC1 set taken off on the waypoint tab, and what is
        owed decoded and rendered: each position shows the volume decoded at its
        particle's latent vector, a centre's like any other particle's. A typed particle
        is itself; a centre is its k-means volume only where that volume is chosen or
        a line of the direct tab passes it (on the waypoint tab typed centres were drawn
        at their k-means volumes, which nothing rendered: alone they got no slider
        positions and nothing to press, beside other particles their positions stayed
        not ready; the direct tab showed a typed centre's k-means volume, not decoded).
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        rows = centres[:2]

        if beside:
            rows = centres[:1] + plain_particles([7, 33], catalog, len(plot_xy))

        if tab == "direct":
            traj.choose_tab("direct")
        else:
            traj.toggle_particle_set("pc1")
        traj.type_anchors(rows)
        traj.decode_all()
        assert traj.state("decode", "ready") == {
            "decode": "Decode and render volumes",
            "ready": [True] * len(rows),
        }
        assert named(traj.shown_volumes()) == rows

    @pytest.mark.parametrize("stand_in_server", RUNS, indirect=True)
    @pytest.mark.parametrize("between", ["1", "3"])
    def test_with_nothing_chosen_the_decode_button_names_no_volume(self, traj, between):
        """Without a path there is nothing to decode. The button named as many volumes
        as the menu of points to add between two waypoints held ("Decode and render 3
        volumes" with 3 chosen there). Where the particles nearest two PC1 samples are
        k-means centres, it offered those two k-means volumes ("Render 2 volumes").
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
        partly = traj.state(
            "path_points", "list_ids", "ready", "slider_stops", "enabled"
        )
        # Six positions have their volume, ten do not: Decode is offered for those. The
        # random particles go where double clicks on them would, between the line's
        # ends, which stay. (They went after its last point.)
        assert controls(partly, ("decode",)) == {"decode": True}
        del partly["enabled"]
        listed = rows_of(partly.pop("list_ids"))
        assert {**partly, "ends": [listed[0], listed[-1]]} == {
            "path_points": 16,
            "ready": [row in rows for row in listed],
            "slider_stops": 16,
            "ends": [rows[-1], rows[0]],
        }
        traj.choose_visit_order("heuristic")
        state = traj.state("list_ids", "ready")
        # What was decoded stays decoded, wherever the new order puts it.
        assert state["ready"] == [row in rows for row in rows_of(state["list_ids"])]
        traj.decode()
        assert named(traj.shown_volumes()) == as_shown(
            rows_of(state["list_ids"]), line=rows
        )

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

    @pytest.mark.parametrize(
        "axes", [("PC1", "PC3"), ("UMAP1", "UMAP2")], ids=["PC1 and PC3", "UMAP"]
    )
    def test_a_decoded_drawn_line_keeps_its_points_on_other_axes_and_back(
        self, traj, dashboard_experiment, plot_xy, axes
    ):
        """Direct tab, its straight line decoded. On other axes, PC1 and PC3 or UMAP
        (where a line cannot be drawn), and back on PC1 and PC2, it stays the line: its
        list and its volumes stay, its inner points stand at the particles they decode,
        and back there the line is where it was drawn. (On PC1 and PC3 the line was
        drawn anew through the particles nearest its old points there: the list went
        empty while the straight line's volumes stayed ready, and Save wrote those. On
        UMAP it became a line snapped to particles, whose volumes were all owed again.)
        """
        traj.choose_tab("direct")
        traj.decode()
        drawn = traj.path_xy()
        passed = particles_passed(traj, plot_xy)[1:-1]
        kept = ("path_points", "list_ids", "list_z", "ready", "decode", "interpolation")
        before = {**traj.state(*kept), "shown": named(traj.shown_volumes())}
        traj.choose_axes(*axes)
        there = {**traj.state(*kept), "shown": named(traj.shown_volumes())}
        inner = traj.path_xy()[1:-1]
        traj.choose_axes("PC1", "PC2")
        back = {**traj.state(*kept), "shown": named(traj.shown_volumes())}
        assert {"there": there, "back": back} == {"there": before, "back": before}
        assert np.allclose(traj.path_xy(), drawn, atol=1e-3)
        particles = dashboard_experiment.plot_df[list(axes)].values[passed]
        assert np.allclose(inner, particles, atol=1e-3)

    def test_a_drawn_line_decoded_on_umap_shows_the_volumes_it_has_where_drawn(
        self, traj, pc1_volumes, plot_xy
    ):
        """Direct tab, then UMAP before its straight line is decoded: decoded there,
        each inner point shows the volume of the particle it decodes on PC1 and PC2,
        and back there nothing is owed. (On UMAP the line became one snapped to
        particles, its ends particles instead of the PC1 volumes, and back on PC1 and
        PC2 it stayed that line, its eight inner volumes owed again.)
        """
        traj.choose_tab("direct")
        passed = particles_passed(traj, plot_xy)[1:-1]
        listed = traj.state("list_ids", "list_z")
        traj.choose_axes("UMAP1", "UMAP2")
        traj.decode()
        traj.choose_axes("PC1", "PC2")
        state = traj.state("list_ids", "list_z", "ready", "decode")
        assert {**state, "shown": named(traj.shown_volumes())} == {
            **listed,
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
            "shown": [pc1_volumes[0]] + passed + [pc1_volumes[-1]],
        }

    def test_a_drawn_line_kept_on_umap_stays_at_its_particles_when_dragged(self, traj):
        """Direct tab, its straight line decoded, then UMAP, where the line stands at
        the particles its points decode: a point dragged there does not move, and its
        volume stays. (The line became one snapped to particles, its ten volumes owed
        again, and a point dragged there moved off its particle.)
        """
        traj.choose_tab("direct")
        traj.decode()
        traj.choose_axes("UMAP1", "UMAP2")
        kept = ("path_xy", "list_ids", "list_z", "ready", "decode", "interpolation")
        before = traj.state(*kept)

        with traj.overlapping():
            traj.drag_path_point(4, 30, 20)

        traj.settle()
        assert traj.state(*kept) == before

    @pytest.mark.parametrize(
        "axes",
        [None, ("PC1", "PC3"), ("UMAP1", "UMAP2")],
        ids=["where drawn", "PC1 and PC3", "UMAP"],
    )
    def test_a_particle_double_clicked_onto_a_decoded_drawn_line_owes_its_volume_only(
        self, traj, dashboard_experiment, catalog, pc1_volumes, axes
    ):
        """Direct tab, its straight line decoded, then other axes or not, and a particle
        the line does not pass double-clicked onto it: that particle owes its volume,
        and only it; every other point shows the volume of the particle it decodes, as
        the new one does once decoded. (On PC1 and PC3, where the line was drawn anew,
        four of its other points owed their volumes again; on UMAP, where it had become
        a line snapped to particles, every volume was owed again.)
        """
        traj.choose_tab("direct")
        traj.decode()

        if axes:
            traj.choose_axes(*axes)

        xy = dashboard_experiment.plot_df[list(axes or ("PC1", "PC2"))].values
        taken = set(particles_passed(traj, xy)) | {c["plot_row"] for c in catalog}
        row = next(row for row in range(len(xy)) if row not in taken)
        traj.double_click_free_particle(row)
        traj.settle()
        line = [pc1_volumes[0]] + particles_passed(traj, xy)[1:-1] + [pc1_volumes[-1]]
        new = line.index(row)
        seen = {**traj.state("ready", "decode"), "shown": named(traj.clicked_volumes())}
        traj.decode()
        assert {"double-clicked": seen, "decoded": named(traj.shown_volumes())} == {
            "double-clicked": {
                "ready": [j != new for j in range(len(line))],
                "decode": decode_button(1, 1),
                "shown": ["nothing" if j == new else v for j, v in enumerate(line)],
            },
            "decoded": line,
        }

    @pytest.mark.parametrize(
        "axes", [None, ("UMAP1", "UMAP2")], ids=["where drawn", "UMAP"]
    )
    def test_fewer_points_on_a_decoded_drawn_line_keep_the_volumes_of_their_particles(
        self, traj, dashboard_experiment, plot_xy, pc1_volumes, axes
    ):
        """Direct tab, its straight line decoded, then UMAP or not, and six points
        chosen in the "Points" menu: the line is laid again through six points, each of
        which decodes the particle nearest it. A point that decodes a particle the line
        decoded shows that volume; any other owes its own, and shows it once decoded.
        (A point between two old ones showed the volume of the old point nearest it,
        another particle's, and owed nothing. On UMAP, where the line had become one
        snapped to particles, all six were owed.)
        """
        traj.choose_tab("direct")
        traj.decode()
        decoded = particles_passed(traj, plot_xy)[1:-1]

        if axes:
            traj.choose_axes(*axes)

        traj.choose_points(6)
        xy = dashboard_experiment.plot_df[list(axes or ("PC1", "PC2"))].values
        inner = particles_passed(traj, xy)[1:-1]
        line = [pc1_volumes[0]] + inner + [pc1_volumes[-1]]
        kept = [True] + [row in decoded for row in inner] + [True]
        seen = {**traj.state("ready", "decode"), "shown": named(traj.clicked_volumes())}
        traj.decode_all()
        owed = kept.count(False)
        assert {"six points": seen, "decoded": named(traj.shown_volumes())} == {
            "six points": {
                "ready": kept,
                "decode": decode_button(owed, owed),
                "shown": [v if has else "nothing" for v, has in zip(line, kept)],
            },
            "decoded": line,
        }

    @pytest.mark.parametrize("redrawn", ["turn", "level"])
    def test_points_back_on_a_drawn_line_after_a_redraw_owe_their_pictures(
        self, traj, pc1_volumes, plot_xy, redrawn
    ):
        """Direct tab, its straight line decoded, six points chosen in the "Points" menu
        and the line drawn again for a turn of the view or another level, then ten
        points again: each point decodes the particle it decoded before. One that was
        not on the shorter line has its volume still and owes its picture only, as the
        one it kept is of the view or level before, and one press renders them. (After
        a turn the line at ten points again owed four decodes, and once decoded its
        positions showed the volumes of other points, PC1·1's at the third. After
        another level it owed nothing.)
        """
        traj.choose_tab("direct")
        traj.decode_all()
        line = [pc1_volumes[0], *particles_passed(traj, plot_xy)[1:-1], pc1_volumes[-1]]
        traj.choose_points(6)
        shorter = particles_passed(traj, plot_xy)[1:-1]

        if redrawn == "turn":
            traj.rotate_view("y")
        else:
            traj.change_level()

        traj.choose_points(10)
        kept = [True, *(row in shorter for row in line[1:-1]), True]
        seen = {
            "passed": particles_passed(traj, plot_xy)[1:-1],
            **traj.state("ready", "decode"),
            "shown": named(traj.clicked_volumes()),
        }
        traj.decode()
        seen["rendered"] = named(traj.shown_volumes())
        assert seen == {
            "passed": line[1:-1],
            "ready": kept,
            "decode": decode_button(0, kept.count(False)),
            "shown": [v if has else "nothing" for v, has in zip(line, kept)],
            "rendered": line,
        }

    def test_points_added_between_the_waypoints(self, traj, browser_problems, catalog):
        """ "Add points using graph traversal" walks the neighbour graph between the
        waypoints. With too few neighbours it cannot join them, and says so, naming the
        particles of two waypoints next to each other (which two depends on the trained
        model); with enough, the particles on the way join the path, and their volumes
        are decoded."""
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        traj.add_points("graph", 2)
        state = traj.state("error_line", "path_points")
        failed = re.fullmatch(
            r"Could not find graph path between anchors (\d+) and (\d+)\.",
            state["error_line"],
        )
        assert failed and state["path_points"] == 10, state
        row = {c["label"]: c["plot_row"] for c in catalog}
        path = [row[name] for name in PC1]
        assert tuple(map(int, failed.groups())) in zip(path, path[1:]), (state, path)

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

    @pytest.mark.parametrize("how", ["line", "graph"])
    @pytest.mark.parametrize("waypoints", ["random particles", "PC1", "k-means"])
    def test_each_point_added_between_the_waypoints_is_a_particle_not_on_the_path(
        self, traj, catalog, how, waypoints
    ):
        """Five points added between each two waypoints, along the direct line or by
        graph traversal: a place whose particle is on the path already, a waypoint's (a
        catalog volume's is that of its marker) or one added before it, adds no point. A
        path does not pass a particle twice. The waypoints stay as they were. (Such a
        particle was on the path two or three times.)
        """
        if waypoints != "PC1":
            traj.toggle_particle_set("pc1")
        if waypoints == "random particles":
            traj.add_random_indices()
        elif waypoints == "k-means":
            traj.toggle_particle_set("kmeans")
        before = traj.state("list_ids")["list_ids"]
        if how == "graph":
            traj.choose_neighbours(20, 20)
        traj.add_points(how, 5)
        listed = traj.state("list_ids")["list_ids"]
        row = {c["label"]: c["plot_row"] for c in catalog}

        def particle(name: str) -> int:
            return row[name] if name in row else int(name.lstrip("#"))

        on_the_path = {particle(name) for name in before}
        again = []
        for name in listed:
            if name in before:
                continue
            if particle(name) in on_the_path:
                again.append(name)
            on_the_path.add(particle(name))
        assert {
            "waypoints": [name for name in listed if name in before],
            "added": len(listed) > len(before),
            "again": again,
        } == {"waypoints": before, "added": True, "again": []}

    @pytest.mark.parametrize("order", ["preserve", "heuristic"])
    def test_a_random_particle_taken_off_and_put_back_is_listed_again(
        self, traj, order
    ):
        """Direct tab, random indices in a visit order, then one of them taken off in
        the particle sets and put back. The path, its slider and the button took it
        back, but the list kept the path without it: a removal asked for the list
        again, an addition did not.
        """
        traj.choose_tab("direct")
        traj.add_random_indices()
        traj.choose_visit_order(order)
        traj.show_individual_volumes()
        other = [b["label"] for b in traj.state("picker")["picker"] if b["on"]][5]
        traj.toggle_volume(other)
        traj.toggle_volume(other)
        state = traj.state("path_points", "ticks", "decode", "list_ids", "picker")
        on = [b["label"].lstrip("p") for b in state["picker"] if b["on"]]
        assert {
            "points": state["path_points"],
            "ticks": state["ticks"],
            "decode": state["decode"],
            "listed": sorted(i.lstrip("#") for i in state["list_ids"]),
        } == {
            "points": 20,
            "ticks": 20,
            "decode": "Decode and render 20 volumes",
            "listed": sorted(on),
        }

    @staticmethod
    def as_drawn(traj) -> dict:
        """The path as the page shows it: its points on the plot and their markers, the
        particles listed, the slider positions that are ready, the volume shown at each
        (clicked; ``"nothing"`` at one that is not ready) and what the button owes.
        """
        state = traj.state("path_points", "markers", "list_ids", "ready", "decode")

        return {
            "points": state["path_points"],
            "markers": state["markers"],
            "listed": rows_of(state["list_ids"]),
            "ready": state["ready"],
            "shown": named(traj.clicked_volumes()),
            "decode": state["decode"],
        }

    @staticmethod
    def without(drawn: dict, *rows) -> dict:
        """``drawn`` (see ``as_drawn``) once the particles ``rows`` are taken off: a
        point, a marker and a slider position fewer for each, and every particle left
        with the volume it had.
        """
        left = [j for j, row in enumerate(drawn["listed"]) if row not in rows]
        per_position = ("listed", "ready", "shown")

        return {
            **drawn,
            **{key: [drawn[key][j] for j in left] for key in per_position},
            "points": len(left),
            "markers": drawn["markers"][: len(left)],
        }

    @pytest.mark.parametrize("stand_in_server", RUNS, indirect=True)
    @pytest.mark.parametrize("count", [10, 20])
    def test_each_point_of_the_line_snapped_to_particles_is_at_a_particle_of_its_own(
        self, traj, count
    ):
        """Direct tab: the line snapped to particles at 10 points, and at 20. A line
        passes each particle once: where two of its points are nearest one particle,
        the later one is at the nearest particle that the line is not at yet, and the
        line keeps the count the "Points" menu shows. (At 20 points the line was twice
        at each of two particles, on both runs.)
        """
        traj.choose_tab("direct")
        traj.choose_interpolation("nearest")
        traj.choose_points(count)
        listed = rows_of(traj.state("list_ids")["list_ids"])
        again = sorted({row for row in listed if listed.count(row) > 1})
        assert {"points": len(listed), "again": again} == {"points": count, "again": []}

    def a_snapped_line_decoded(self, traj, as_shown, *, random: bool = False) -> dict:
        """Direct tab: the line snapped to particles (with ``random``, and ten random
        particles on it, where double clicks on them would put them), decoded and
        rendered, the particle sets unfolded. The path as drawn (``as_drawn``), every
        position ready with its particle's volume; the line's own particles (``line``);
        and those of its particles that the Other set has a button for, in path order.
        The particle nearest a catalog volume has none, and which those are depends on
        how the fixture was trained: these journeys take up to two particles off, and
        the line is a path of particles while two are still chosen.
        """
        traj.choose_tab("direct")
        traj.choose_interpolation("nearest")
        line = rows_of(traj.state("list_ids")["list_ids"])

        if random:
            traj.add_random_indices()

        traj.decode_all()
        traj.show_individual_volumes()
        drawn = self.as_drawn(traj)
        n = 20 if random else 10
        assert drawn == {
            "points": n,
            "markers": drawn["markers"],
            "listed": drawn["listed"],
            "ready": [True] * n,
            "shown": as_shown(drawn["listed"], line=line),
            "decode": "Decode and render volumes",
        }
        on = {b["label"] for b in traj.state("picker")["picker"] if b["on"]}
        others = [row for row in drawn["listed"] if f"p{row}" in on]
        assert len(others) >= 4, f"too few plain particles on the path: {others}"

        return {"drawn": drawn, "line": line, "others": others}

    def a_path_of_particles_decoded(self, traj, as_shown, plot_xy, path: str) -> list:
        """Direct tab, decoded and rendered, one of the paths that go through the
        particles chosen only: ``"random particles"`` (the line and ten random ones),
        ``"typed particles"`` (``SIX``; ``"typed particles, Inexact"``: in that visit
        order) or ``"a snapped line less a particle"`` (its second plain one off).
        Returns the particles the line passed (``as_shown``'s ``line``).
        """
        line = []

        if path == "a snapped line less a particle":
            snapped = self.a_snapped_line_decoded(traj, as_shown)
            traj.toggle_volume(f"p{snapped['others'][1]}")
            line = snapped["line"]
        else:
            traj.choose_tab("direct")

            if path == "random particles":
                line = particles_passed(traj, plot_xy)
                traj.add_random_indices()
            else:
                traj.type_anchors(SIX)

                if path == "typed particles, Inexact":
                    traj.choose_visit_order("heuristic")

            traj.decode_all()

        return line

    @pytest.mark.parametrize("by", ["its button", "a double click"])
    @pytest.mark.parametrize(
        "which", ["the first of them", "one in the middle", "the last of them"]
    )
    def test_a_particle_taken_off_a_decoded_snapped_line_leaves_the_others_in_place(
        self, traj, as_shown, which, by
    ):
        """Direct tab, the line snapped to particles, decoded and rendered, then one of
        its particles taken off by its button in the particle sets or by a double click
        on it: the particles left are the path, a point, a marker and a slider position
        fewer, each with the volume it had and nothing owed. (The line kept its ten
        points for the nine volumes left: ten markers on a path of nine points, two
        positions without their volume, 'Decode and render 2 volumes', and the
        positions after the particle showing the volume of the one before. A double
        click put the particle on the line a second time.)
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        others = line["others"]
        row = {
            "the first of them": others[0],
            "one in the middle": others[len(others) // 2],
            "the last of them": others[-1],
        }[which]

        if by == "its button":
            traj.toggle_volume(f"p{row}")
        else:
            traj.double_click_particle(row)
            traj.settle()

        assert self.as_drawn(traj) == self.without(line["drawn"], row)

    def test_a_snapped_line_without_two_of_its_particles_is_turned_and_reversed(
        self, traj, as_shown
    ):
        """Two particles of the decoded line taken off one after the other, then Rotate,
        Reverse and Rotate again: every position left shows its own volume each time.
        (The decode's cache kept the positions it was decoded at: Rotate drew each
        volume after a particle taken off one position late, and the first and last
        were dropped by the Reverse that followed a Rotate.)
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        others = line["others"]
        gone = [others[len(others) // 2], others[-1]]
        left = self.without(line["drawn"], *gone)
        seen = {}
        traj.toggle_volume(f"p{gone[0]}")
        traj.toggle_volume(f"p{gone[1]}")
        seen["taken off"] = self.as_drawn(traj)
        traj.rotate_view("x")
        seen["turned"] = self.as_drawn(traj)
        traj.reverse()
        seen["reversed"] = self.as_drawn(traj)
        traj.rotate_view("y")
        seen["reversed, turned"] = self.as_drawn(traj)
        back = {**left, "listed": left["listed"][::-1], "shown": left["shown"][::-1]}
        assert seen == {
            "taken off": left,
            "turned": left,
            "reversed": back,
            "reversed, turned": back,
        }

    @pytest.mark.parametrize("meanwhile", ["nothing", "the view turned"])
    def test_a_particle_put_back_on_a_decoded_snapped_line_takes_its_place_again(
        self, traj, as_shown, meanwhile
    ):
        """One particle of the decoded line taken off and put back: the path, its list,
        its slider and its volumes are as before. With the view turned in between, its
        volume is still decoded and owes its picture only: one press renders it.
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        before = line["drawn"]
        row = line["others"][len(line["others"]) // 2]
        at = before["listed"].index(row)
        traj.toggle_volume(f"p{row}")

        if meanwhile == "the view turned":
            traj.rotate_view("x")

        traj.toggle_volume(f"p{row}")
        seen = {"put back": self.as_drawn(traj)}
        expected = {"put back": before}

        if meanwhile == "the view turned":
            expected["put back"] = {
                **before,
                "ready": [j != at for j in range(len(before["ready"]))],
                "shown": [*before["shown"][:at], "nothing", *before["shown"][at + 1 :]],
                "decode": "Render 1 volume",
            }
            traj.decode()
            seen["rendered"] = self.as_drawn(traj)
            expected["rendered"] = before

        assert seen == expected

    def test_a_decoded_random_particle_put_back_is_shown_where_it_is_listed(
        self, traj, as_shown
    ):
        """The snapped line and ten random particles decoded, one of the random ones
        taken off and put back: it has one place on the path, in the list and on the
        slider alike, every particle shows its own volume and nothing is owed. (The
        list had it second, the slider last.)
        """
        path = self.a_snapped_line_decoded(traj, as_shown, random=True)
        before = path["drawn"]
        added = [row for row in path["others"] if row not in path["line"]]
        row = added[len(added) // 2]
        traj.toggle_volume(f"p{row}")
        traj.toggle_volume(f"p{row}")
        seen = self.as_drawn(traj)
        assert sorted(seen["listed"]) == sorted(before["listed"])
        assert seen == {
            **before,
            "listed": seen["listed"],
            "shown": as_shown(seen["listed"], line=path["line"]),
        }

    @pytest.mark.parametrize("meanwhile", ["nothing", "the view turned"])
    def test_the_other_set_taken_off_a_decoded_snapped_line_comes_back_as_it_was(
        self, traj, as_shown, meanwhile
    ):
        """The particles of the decoded line that are the Other set's, taken off with
        the set's button: the particles left are the path, each with the volume it had
        and nothing owed. The button pressed again puts them back where they were, with
        the volumes decoded for them; after a turn of the view in between they owe
        their pictures only, and one press renders them. (The line kept its ten points
        and was drawn through other particles, only its two ends ready: 'Decode and
        render 8 volumes'. A second press left three positions ready and owed 'Decode 6
        volumes and render 7 volumes'.)
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        before, others = line["drawn"], line["others"]
        assert len(before["listed"]) - len(others) >= 2, "the set is most of the line"
        traj.toggle_particle_set("custom")
        seen = {"taken off": self.as_drawn(traj)}
        expected = {"taken off": self.without(before, *others)}

        if meanwhile == "the view turned":
            traj.rotate_view("x")

        traj.toggle_particle_set("custom")
        seen["chosen again"] = self.as_drawn(traj)
        expected["chosen again"] = before

        if meanwhile == "the view turned":
            back = [row in others for row in before["listed"]]
            expected["chosen again"] = {
                **before,
                "ready": [not b for b in back],
                "shown": ["nothing" if b else v for b, v in zip(back, before["shown"])],
                "decode": f"Render {len(others)} volumes",
            }
            traj.decode()
            seen["rendered"] = self.as_drawn(traj)
            expected["rendered"] = before

        assert seen == expected

    @pytest.mark.parametrize("button", ["the set's", "the particle's own"])
    def test_a_snapped_line_keeps_a_particle_it_needs_for_its_two_points(
        self, traj, button
    ):
        """A line of two points snapped to particles and decoded: without a particle of
        it no path would be left, so a button that takes one off leaves the line, its
        volumes and its particle sets as they are, and the page says why. (The press
        took both volumes, 'Decode and render 2 volumes', and nothing was said.)
        """
        traj.choose_tab("direct")
        traj.choose_points(2)
        traj.choose_interpolation("nearest")
        traj.decode_all()
        traj.show_individual_volumes()
        shown = ("picker", "particle_sets", "save_volumes")
        before = {**self.as_drawn(traj), **traj.state(*shown)}
        on = {b["label"] for b in before["picker"] if b["on"]}
        others = [row for row in before["listed"] if f"p{row}" in on]
        assert others, "neither particle of the line is a plain one"

        if button == "the set's":
            traj.toggle_particle_set("custom")
        else:
            traj.toggle_volume(f"p{others[0]}")

        assert {**self.as_drawn(traj), **traj.state(*shown, "error_line")} == {
            **before,
            "ready": [True, True],
            "error_line": "A path needs at least two points: the line keeps its "
            "particles.",
        }

    @pytest.mark.parametrize(
        "path",
        [
            "random particles",
            "typed particles, Inexact",
            "a snapped line less a particle",
        ],
    )
    def test_a_path_of_particles_has_no_points_menu(
        self, traj, as_shown, plot_xy, path
    ):
        """A path of particles in the direct tab, decoded and rendered: it has one point
        for each particle, so the "Points" menu, which counts the points of the tab's
        line, is hidden. Reset brings the line back with the menu's count, and the menu
        with it. (The menu stayed, read "Interpolation points between anchors" and
        changed nothing on screen.)
        """
        self.a_path_of_particles_decoded(traj, as_shown, plot_xy, path)
        on_the_path = traj.state("enabled")["enabled"]["points"]
        traj.reset()
        after = traj.state("path_points", "points_menu", "enabled")
        assert {
            "on the path": on_the_path,
            "after reset": after["enabled"]["points"],
            "line": after["path_points"],
        } == {
            "on the path": False,
            "after reset": True,
            "line": int(after["points_menu"]),
        }

    def test_a_point_dragged_onto_the_next_one_lands_on_a_particle_of_its_own(
        self, traj, as_shown, plot_xy
    ):
        """A point of the decoded line snapped to particles, dragged onto the particle
        of the point after it: a line passes each particle once, so the point lands on
        the nearest particle that no other point is at, which owes its decode, and the
        other points keep their volumes. (It was at that particle too, and every point
        between the line's ends lost its volume: 'Decode and render 8 volumes'.)
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        before = line["drawn"]
        listed = list(before["listed"])
        at = len(listed) // 2
        onto = traj.path_xy()[at + 1]
        far = np.linalg.norm(plot_xy - onto, axis=1)
        far[listed[:at] + listed[at + 1 :]] = np.inf
        listed[at] = int(np.argmin(far))
        assert listed[at] != before["listed"][at], "the point's own particle is nearest"
        traj.drag_path_point(at, to=onto)
        assert self.as_drawn(traj) == {
            **before,
            "listed": listed,
            "ready": [j != at for j in range(len(listed))],
            "shown": [*before["shown"][:at], "nothing", *before["shown"][at + 1 :]],
            "decode": "Decode and render 1 volume",
        }

    @pytest.mark.parametrize(
        "meanwhile",
        ["a little", "away", "away and decoded", "away while the view turned"],
    )
    def test_a_point_dragged_back_onto_its_particle_has_its_volume_again(
        self, traj, as_shown, catalog, plot_xy, meanwhile
    ):
        """A point of the decoded line snapped to particles, dragged a little and let go
        on its own particle, or dragged to a plain particle off the line first (and
        a decode there): back on its particle it has the volume and the picture it had,
        and nothing is owed. After a turn of the view while it was away, its picture
        is of the old view: it owes that picture only, and one press renders it. (The
        point's particle lost its decoded volume, and the point owed its decode again.)
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        before = line["drawn"]
        at = len(before["listed"]) // 2
        own = before["listed"][at]

        if meanwhile == "a little":
            traj.drag_path_point(at, 2, 1)
        else:
            taken = {c["plot_row"] for c in catalog} | set(before["listed"])
            away = next(r for r in range(len(plot_xy)) if r not in taken)
            traj.drag_path_point(at, to=plot_xy[away])

            if meanwhile == "away and decoded":
                traj.decode()
            elif meanwhile == "away while the view turned":
                traj.rotate_view("x")

            traj.drag_path_point(at, to=plot_xy[own])

        seen = {"back": self.as_drawn(traj)}
        expected = {"back": before}

        if meanwhile == "away while the view turned":
            expected["back"] = {
                **before,
                "ready": [j != at for j in range(len(before["ready"]))],
                "shown": [*before["shown"][:at], "nothing", *before["shown"][at + 1 :]],
                "decode": "Render 1 volume",
            }
            traj.decode()
            seen["rendered"] = self.as_drawn(traj)
            expected["rendered"] = before

        assert seen == expected

    @pytest.mark.parametrize(
        ("decoded_there", "redrawn"),
        [(False, None), (False, "turn"), (True, "turn"), (False, "level")],
        ids=[
            "at once",
            "after a turn of the view",
            "after a decode and a turn",
            "after another level",
        ],
    )
    def test_particles_back_on_a_snapped_line_keep_the_volumes_decoded_for_them(
        self, traj, as_shown, decoded_there, redrawn
    ):
        """The decoded line snapped to particles, six points chosen in the "Points"
        menu, then ten again. At six the line passes through particles decoded before
        and through new ones, and only a new one owes a decode; at ten it passes through
        its own particles again, each ready at once. After a turn of the view or another
        level while it was off the line, a particle has its volume still and owes its
        picture, as the shorter line alone was drawn again, and one press makes every
        position ready with its own volume. (Another count left only the line's two ends
        decoded, whatever particles the new line shared with the old: 'Decode and render
        4 volumes' at six points, 'Decode and render 8 volumes' at ten again. A turn on
        the shorter line gave its slider ten positions. At ten again the line passed
        other particles than at first.)
        """
        line = self.a_snapped_line_decoded(traj, as_shown)
        decoded = set(line["drawn"]["listed"])
        pictured = set(decoded)
        traj.choose_points(6)
        shorter = self.as_drawn(traj)

        def as_owed(drawn: dict) -> dict:
            """``drawn`` as the page owes it: each particle with a picture ready."""
            listed = drawn["listed"]
            ready = [row in pictured for row in listed]
            new = sum(row not in decoded for row in listed)

            return {
                "points": len(listed),
                "markers": drawn["markers"],
                "listed": listed,
                "ready": ready,
                "shown": [
                    volume if has else "nothing"
                    for volume, has in zip(as_shown(listed), ready)
                ],
                "decode": decode_button(new, ready.count(False)),
            }

        expected = {"six points": as_owed(shorter)}

        if decoded_there:
            traj.decode()
            decoded |= set(shorter["listed"])
            pictured |= set(shorter["listed"])

        if redrawn == "turn":
            traj.rotate_view("x")
        elif redrawn == "level":
            traj.change_level()

        if redrawn:
            pictured &= set(shorter["listed"])

        traj.choose_points(10)
        seen = {"six points": shorter, "ten again": self.as_drawn(traj)}
        expected["ten again"] = as_owed(line["drawn"])
        seen["presses"] = traj.decode_all()
        expected["presses"] = 1 if redrawn else 0
        seen["decoded"] = self.as_drawn(traj)
        pictured |= decoded
        expected["decoded"] = as_owed(line["drawn"])
        assert seen == expected

    @pytest.mark.parametrize("redrawn", ["turn", "level"])
    def test_a_pc1_volume_put_back_after_a_redraw_owes_its_picture(
        self, traj, pc1_volumes, redrawn
    ):
        """The PC1 volumes rendered, PC1·3 taken off, and the others drawn again for a
        turn of the view or another level: put back, PC1·3 owes its picture, as the one
        it kept is of the view or level before, and one press renders it. (The page
        came to rest before another level was drawn: PC1·3, put back by then, owed
        nothing.)
        """
        traj.decode_all()
        traj.show_individual_volumes()
        traj.toggle_volume("PC1·3")

        if redrawn == "turn":
            traj.rotate_view("y")
        else:
            traj.change_level()

        def drawn() -> dict:
            return {
                **traj.state("ready", "decode"),
                "shown": named(traj.clicked_volumes()),
            }

        traj.toggle_volume("PC1·3")
        seen = {"put back": drawn()}
        traj.decode()
        seen["rendered"] = drawn()
        assert seen == {
            "put back": {
                "ready": [k != 2 for k in range(10)],
                "decode": "Render 1 volume",
                "shown": [*pc1_volumes[:2], "nothing", *pc1_volumes[3:]],
            },
            "rendered": {
                "ready": [True] * 10,
                "decode": "Decode and render volumes",
                "shown": pc1_volumes,
            },
        }

    @pytest.mark.parametrize("when", ["once it is decoded", "during its decode"])
    def test_a_particle_added_to_a_decoded_snapped_line_is_decoded_and_turned_with_it(
        self, traj, as_shown, catalog, plot_xy, when
    ):
        """A plain particle double-clicked onto the line snapped to particles, once the
        line is decoded or while it is: the decoded line has a point more, the
        particle's, and owes that one volume. Once it is decoded every position shows
        its own volume, and still does after a turn of the view. (The double click left
        only the line's two ends decoded: 'Decode and render 9 volumes'. During the
        decode it was taken while the decode's reply was handled, and the render that
        followed put every volume after the particle one position off.)
        """
        if when == "once it is decoded":
            line = self.a_snapped_line_decoded(traj, as_shown)["drawn"]["listed"]
        else:
            traj.choose_tab("direct")
            traj.choose_interpolation("nearest")
            traj.show_individual_volumes()
            line = rows_of(traj.state("list_ids")["list_ids"])

        taken = {c["plot_row"] for c in catalog} | set(line)
        row = next(r for r in range(len(plot_xy)) if r not in taken)

        if when == "once it is decoded":
            traj.double_click_free_particle(row)
        else:
            with HeldReplies(traj.page, _VOLUMES) as held, traj.overlapping():
                traj.decode()
                held.wait_for(1)
                traj.double_click_free_particle(row)
                held.release(0)
                held.wait_for(2)  # the render that follows the decode

        traj.wait_state(f"s.path_points === {len(line) + 1}")
        traj.settle()
        seen = {"added": self.as_drawn(traj)}
        listed = seen["added"]["listed"]
        assert [r for r in listed if r != row] == line
        added = [r == row for r in listed]
        whole = {
            "points": len(listed),
            "markers": seen["added"]["markers"],
            "listed": listed,
            "ready": [True] * len(listed),
            "shown": as_shown(listed),
            "decode": "Decode and render volumes",
        }
        traj.decode()
        seen["decoded"] = self.as_drawn(traj)
        traj.rotate_view("x")
        seen["turned"] = self.as_drawn(traj)
        assert seen == {
            "added": {
                **whole,
                "ready": [not new for new in added],
                "shown": [
                    "nothing" if new else volume
                    for new, volume in zip(added, whole["shown"])
                ],
                "decode": "Decode and render 1 volume",
            },
            "decoded": whole,
            "turned": whole,
        }

    @pytest.mark.parametrize(
        "path",
        ["random particles", "typed particles", "a snapped line less a particle"],
    )
    def test_a_particle_double_clicked_onto_a_decoded_path_of_particles_comes_off_again(
        self, traj, as_shown, catalog, plot_xy, path
    ):
        """A path of particles in the direct tab, decoded and rendered, then a double
        click on a particle off it, and another on that particle: the first puts it on
        where the path passes nearest it, a point, a marker and a slider position more
        that owe its volume alone; the second takes it off, and the path is as it was,
        every particle with the volume it had. (The double click was ignored on these
        paths. Before that it put a point between two particles, as on a drawn line: six
        typed particles had seven markers and ten slider positions, and the next decode
        failed, 'decode_indices out of range: 7'.)
        """
        line = self.a_path_of_particles_decoded(traj, as_shown, plot_xy, path)
        before = self.as_drawn(traj)
        taken = {c["plot_row"] for c in catalog} | set(before["listed"])
        row = next(r for r in range(len(plot_xy)) if r not in taken)
        traj.double_click_free_particle(row)
        traj.settle()
        seen = {"on": self.as_drawn(traj)}
        traj.double_click_particle(row)
        traj.settle()
        seen["off"] = self.as_drawn(traj)
        listed = put_on(before["listed"], row, plot_xy)
        added = [r == row for r in listed]
        assert seen == {
            "on": {
                "points": len(listed),
                "markers": [str(j) for j in range(1, len(listed) + 1)],
                "listed": listed,
                "ready": [not new for new in added],
                "shown": [
                    "nothing" if new else volume
                    for new, volume in zip(added, as_shown(listed, line=line))
                ],
                "decode": "Decode and render 1 volume",
            },
            "off": before,
        }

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

    def test_a_second_double_click_on_a_particle_takes_its_point_off_a_drawn_line(
        self, traj, plot_xy
    ):
        """The direct tab's line, then a particle off it double-clicked twice: the
        first puts a point of the line at the particle, the second takes that point off,
        and the line and what its button owes are as they were. (The second put another
        point there.)
        """
        traj.choose_tab("direct")
        line = traj.path_xy()
        owed = traj.state("path_points", "decode")
        row = traj.double_click_free_particle()
        traj.settle()
        on = traj.state("path_points")["path_points"]
        at = bool(np.abs(traj.path_xy() - plot_xy[row]).max(axis=1).min() < 1e-3)
        traj.double_click_particle(row)
        traj.settle()
        after = traj.path_xy()
        assert {
            "put on": (on, at),
            "taken off": traj.state("path_points", "decode"),
            "the line": after.shape == line.shape
            and bool(np.abs(after - line).max() < 1e-3),
        } == {
            "put on": (owed["path_points"] + 1, True),
            "taken off": owed,
            "the line": True,
        }

    def test_after_a_zoom_an_axis_change_shows_all_the_new_values(
        self, traj, dashboard_experiment
    ):
        """A zoom belongs to the columns zoomed in on. It used to stay over a change of
        axes, so that the new columns were drawn in the box zoomed in on in the old.
        """
        traj.zoom_in()
        traj.choose_axes("z0", "z1")
        values = dashboard_experiment.plot_df[["z0", "z1"]].values
        for low, high, (start, end) in zip(
            values.min(axis=0), values.max(axis=0), traj.plot_view()
        ):
            assert start <= low and high <= end
            # Plotly's padding, not a range left from other values.
            assert end - start <= 1.5 * (high - low)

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

    @pytest.mark.parametrize("stand_in_server", RUNS, indirect=True)
    @pytest.mark.parametrize("rendered", [False, True], ids=["owed", "rendered"])
    def test_pc1_taken_off_with_nothing_else_chosen_leaves_no_volume(
        self, traj, rendered
    ):
        """PC1 taken off with no other set or particle chosen, before its render or
        after it: no path, no slider, nothing to decode, record or show. Where the
        particles nearest two PC1 samples are k-means centres, those two stayed on the
        slider as the k-means volumes ("Render 2 volumes"); after the render they
        showed PC1 images there, and the GIF and the gallery were offered.
        """
        if rendered:
            traj.decode()

        traj.toggle_particle_set("pc1")
        state = traj.state(*NOTHING_CHOSEN, "decode", "enabled")
        assert {key: state[key] for key in (*NOTHING_CHOSEN, "decode")} == {
            **NOTHING_CHOSEN,
            "decode": "Decode and render volumes",
        }
        offered = ("decode", "gif", "gallery", "rotate", "slider")
        assert controls(state, offered) == dict.fromkeys(offered, False)

    @pytest.mark.parametrize("stand_in_server", RUNS, indirect=True)
    @pytest.mark.parametrize("how", ["graph", "line"])
    @pytest.mark.parametrize(
        "taken_off, reply",
        [
            ("custom", "succeeds"),
            ("custom", "fails"),
            ("pc1", "succeeds"),
            ("pc1", "fails"),
        ],
        ids=[
            "Other, it succeeds",
            "Other, it fails",
            "PC1, it succeeds",
            "PC1, it fails",
        ],
    )
    def test_a_particle_set_waits_for_the_points_being_added(
        self, traj, browser_problems, taken_off, reply, how
    ):
        """More points asked for: until the reply, the button of a particle set on the
        path waits, and pressed after it, it takes the set's own volumes or particles
        off the path the reply left. The points added that are not of the set stay:
        the same two presses leave the same path, whenever the reply comes. (A set
        taken off before the reply asked for the path anew without the points being
        added, and a reply that succeeded put the set's waypoints back on the path.
        With no waypoint left, a failed line left its 19 stops on the slider, to
        decode. Where the particles nearest two PC1 samples are k-means centres, PC1
        taken off alone kept those two on the slider.)
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")

        if taken_off == "custom":
            traj.add_random_indices()

        if how == "graph":
            traj.choose_neighbours(20, 20)

        name = "Other" if taken_off == "custom" else "PC1"
        before = traj.state("list_ids")["list_ids"]
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points(how, 1)
                held.wait_for(1)
                waited = name in traj.state("locked_sets")["locked_sets"]
            if reply == "succeeds":
                held.release()
            else:
                held.fail(0)

        traj.settle()
        added = traj.state("list_ids")["list_ids"]
        traj.toggle_particle_set(taken_off)
        after = traj.state("list_ids", "path_points", "ticks", "particle_sets")
        of_the_set = "#" if taken_off == "custom" else "PC1"
        left = [listed for listed in added if not listed.startswith(of_the_set)]
        assert {
            "waited": waited,
            "added": added != before,
            "left": after["list_ids"],
            "points": (after["path_points"], after["ticks"]),
            "set on": [on for on in after["particle_sets"] if on.startswith(name)],
        } == {
            "waited": True,
            "added": reply == "succeeds",
            "left": left,
            "points": (len(left), len(left)),
            "set on": [name],
        }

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

    @pytest.mark.parametrize(
        "change", ["rotate", "viewer"], ids=["Rotate X", "ChimeraX chosen"]
    )
    def test_the_volumes_drawn_again_while_points_are_added_stay_in_place(
        self, traj, browser_problems, pc1_volumes, change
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

        accepted = traj.state("path_points", "ticks", "list_ids")
        listed = accepted["list_ids"]
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points("line", 1)
                held.wait_for(1)
                assert traj.state(*accepted) == accepted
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
            pc1_volumes + rows_of(listed[10:]),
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
        """A traversal that fails, and every waypoint taken off after it (Particle Sets
        wait for the traversal): a change of the neighbour counts has nothing to join.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_coords")
        traj.type_anchors(SIX)
        traj.toggle_particle_set("pc1")
        with HeldReplies(traj.page, _PATH, _first(_adds_points)) as held:
            with traj.overlapping():
                traj.add_points("graph", 1)
            held.wait_for(1)
            held.fail(0)
        traj.settle()
        traj.toggle_particle_set("custom")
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
        assert traj.state("error_line")["error_line"] == (
            f"No particle has index {n}: this run's particles are 0 to {n - 1}."
        )
