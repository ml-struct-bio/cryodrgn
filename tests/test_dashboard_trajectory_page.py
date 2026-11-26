"""The trajectory creator as a user drives it.

Journeys first. The page from the moment it opens: its two tabs, the particle sets, typed and
random waypoints, points added between them. Its three viewers (ChimeraX images, 2-D slices,
3-D with VTK), the pop-out gallery, the GIF dialog and the files it writes. What it shows
after the anchor visit order is changed: at each slider position the volume of the path point
marked there. What it does when requests overlap and replies come late, in another order,
or when a button is pressed twice (``HeldReplies`` holds chosen requests back until the page
has moved on). And what it says when the decode, the renderer or a request fails.

The server decodes and renders with the stand-ins of ``tests/dashboard_stand_ins.py``, which
keep the one property these journeys need, identity: every image and every saved volume
names the particle (or the catalog volume) it stands for. Everything between them is the real
code: the page, the server's path computation, the decode cache and the routes. Journeys
that save files are served a run folder of their own (``own_run``), so nothing is written
into the shared fixture run.

Then the replies of the volume routes, and the tables of the volume arithmetic.

The trajectory creator's routes are tested in ``test_dashboard_trajectory.py``
(paths, anchors, visit orders, the z-path and GIF files) and
``test_dashboard_trajectory_decode.py`` (decoding, drawing and saving volumes), its
bookkeeping of which slider slot holds which volume in
``test_dashboard_trajectory_slots.py``.
"""

from __future__ import annotations

import base64
import io
import json
import os
from pathlib import Path

import numpy as np
import pytest

from cryodrgn.dashboard.volume_slice_viewer import (
    apply_reconstruction_window,
    discover_analyze_volume_catalog,
    discover_analyze_volume_markers,
    downsample_volume_box_average,
    enrich_analyze_volume_markers_plot_xy,
    kmeans_volume_ids_for_anchor_indices,
    project_latent_z_to_plot_xy,
    reconstruction_window_params,
    spherical_window_mask_3d,
    vtk_transfer_volume_payload,
)
from tests.conftest import dashboard_linked_run
from tests.dashboard_browser_support import HeldReplies
from tests.dashboard_pages.trajectory import TrajectoryPage
from tests.dashboard_stand_ins import catalog_identity, stand_in_dashboard

pytestmark = pytest.mark.dashboard

# Six plain particles (none carries a catalog volume), well apart on the PC1/PC2 plot.
# Typed in this order, Inexact and Exact both visit them as 89, 14, 52, 85, 0, 84.
SIX = [52, 14, 0, 89, 85, 84]

FIVE = [7, 33, 61, 12, 95]
PC1 = [f"PC1·{i}" for i in range(1, 11)]

# An exact path starts at its end with the lower particle index (a path and its reverse
# are equally short), so on SIX it is the inexact tour reversed.
VISITED = {
    "preserve": SIX,
    "heuristic": [89, 14, 52, 85, 0, 84],
    "exact": [84, 0, 85, 52, 14, 89],
}
# Eleven anchors: the exact order of 10 to 20 anchors comes from another solver (Held-Karp).
ELEVEN = [60, 23, 28, 24, 50, 69, 93, 41, 52, 63, 55]
ORDERS = pytest.mark.parametrize("order", ["heuristic", "exact"])

# The requests of the page that the journeys hold back or watch.
_CATALOG_VOLUME = "**/api/volume_viewer/analyze_volumes_batch"
_CATALOG_RENDER = "**/api/volume_viewer/analyze_volumes_chimerax_batch"
_VOLUMES = "**/api/trajectory_volumes"
_PATH = "**/api/trajectory_coords"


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


def linked_run(src: str, dst, epoch: int, *, pc1_volumes: bool = True) -> str:
    """The run ``src`` as a folder of links at ``dst`` whose ``analyze.N`` folder is a
    folder of links too, so that what a page writes into either stays out of ``src``.
    With ``pc1_volumes`` false the ``vol_*.mrc`` files of the PC1 traversal are left out
    (never generated, or deleted to save space); its ``z_values.txt`` stays."""
    analyze = f"analyze.{epoch}"
    run = dashboard_linked_run(src, dst, without=(analyze,))
    there, here = os.path.join(src, analyze), os.path.join(run, analyze)
    if pc1_volumes:
        dashboard_linked_run(there, here)
    else:
        dashboard_linked_run(there, here, without=("pc1",))
        volumes = [
            name
            for name in os.listdir(os.path.join(there, "pc1"))
            if name.startswith("vol_") and name.endswith(".mrc")
        ]
        dashboard_linked_run(
            os.path.join(there, "pc1"), os.path.join(here, "pc1"), without=volumes
        )
    return run


@pytest.fixture
def own_run(dashboard_workdir, dashboard_experiment, tmp_path) -> str:
    """The fixture run as a folder that is this test's own (see ``linked_run``)."""
    return linked_run(dashboard_workdir, tmp_path / "run", dashboard_experiment.epoch)


@pytest.fixture(scope="class")
def server_without_pc1_volumes(
    dashboard_workdir, dashboard_experiment, tmp_path_factory
):
    """A stand-in server on a run of its own whose PC1 volume files are missing."""
    run = linked_run(
        dashboard_workdir,
        tmp_path_factory.mktemp("no_pc1_volumes") / "run",
        dashboard_experiment.epoch,
        pc1_volumes=False,
    )
    with stand_in_dashboard(run) as server:
        yield server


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
def as_shown(dashboard_experiment):
    """What the viewer shows for a particle: its decoded volume, or, for the particle a
    k-means volume was made from, that catalog volume."""
    catalog = discover_analyze_volume_catalog(dashboard_experiment)
    paths = {entry["id"]: entry["path"] for entry in catalog}
    centres = {
        int(marker["plot_row"]): catalog_identity(paths[marker["vol_id"]])
        for marker in discover_analyze_volume_markers(dashboard_experiment, catalog)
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


@pytest.fixture
def failing_decode(browser_problems):
    """The test answers a decode with an error; the page logs it."""
    browser_problems.allow(
        r"HTTP 500 POST /api/trajectory_volumes",
        r"console error: .*(simulated failure|trajectory volume)",
    )


def named(volumes) -> list:
    """Particle rows and catalog identities of ``shown_volumes()`` or ``gallery()``."""
    return [v.get("row", v.get("catalog", "nothing")) for v in volumes]


def rows_of(list_ids) -> list:
    """``["#52", "#14"]`` -> ``[52, 14]``."""
    return [int(name.lstrip("#")) for name in list_ids]


def differs(a: np.ndarray, b: np.ndarray) -> float:
    """How much two pictures of the 3-D viewer differ: mean grey-level difference."""
    return float(np.abs(a - b).mean())


def controls(state: dict, of) -> dict:
    """Whether the controls named in ``of`` can be used, from a state with ``enabled``."""
    return {name: state["enabled"][name] for name in of}


def requests_to(traj: TrajectoryPage, part: str) -> list:
    """The JSON bodies of the page's requests whose URL contains ``part``, from now on."""
    bodies = []
    traj.page.on(
        "request",
        lambda r: bodies.append(json.loads(r.post_data or "{}"))
        if part in r.url
        else None,
    )
    return bodies


def _body(request) -> dict:
    try:
        return json.loads(request.post_data or "{}")
    except ValueError:
        return {}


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


def _asks_for(volume_id: str):
    """Requests for that one catalog volume (the slice viewer asks for each on its own)."""
    return lambda request: _body(request).get("ids") == [volume_id]


def plain_particles(rows, catalog, n_particles: int) -> list:
    """``rows``, with each particle that carries a catalog volume replaced by the next
    plain one. Which particles those are depends on how the fixture was trained (a GPU
    puts the k-means centres and PC markers on other particles than a CPU does)."""
    taken = {c["plot_row"] for c in catalog}
    spare = (r for r in range(n_particles) if r not in taken and r not in rows)
    return [r if r not in taken else next(spare) for r in rows]


def path_particles(traj: TrajectoryPage, xy, anchors) -> list:
    """The typed anchor at each point of the path drawn on the plot (``None`` where the
    path is at something else, such as a catalog volume's marker)."""
    places = xy[list(anchors)]
    rows = []
    for point in traj.path_xy():
        d = np.linalg.norm(places - point, axis=1)
        rows.append(int(anchors[int(np.argmin(d))]) if float(d.min()) < 5e-3 else None)
    return rows


def typed_particles_in_path_order(traj: TrajectoryPage, xy, anchors) -> list:
    return [row for row in path_particles(traj, xy, anchors) if row is not None]


def disagreements(traj: TrajectoryPage, xy, anchors) -> list:
    """Direct tab: one line per slider position where the path on the plot, the list of
    latent vectors and the volume shown do not agree."""
    rows = path_particles(traj, xy, anchors)
    listed = traj.state("list_ids", "list_z")
    shown = traj.shown_volumes()
    problems = []
    if not len(shown) == len(rows) == len(listed["list_ids"]):
        problems.append(
            f"{len(shown)} slider positions and {len(listed['list_ids'])} listed points "
            f"for a path of {len(rows)} points"
        )
    for j, (row, ident) in enumerate(zip(rows, shown)):
        where = f"position {j + 1}: path at #{row}"
        if j < len(listed["list_ids"]) and listed["list_ids"][j] != f"#{row}":
            problems.append(f"{where}, listed as {listed['list_ids'][j]}")
        if ident.get("missing"):
            problems.append(f"{where}, shows no volume of its own")
        elif "row" not in ident:
            problems.append(f"{where}, shows a catalog volume")
        else:
            if ident["row"] != row:
                problems.append(f"{where}, shows the volume of #{ident['row']}")
            z = listed["list_z"][j] if j < len(listed["list_z"]) else ident["z"]
            if max(abs(a - b) for a, b in zip(z, ident["z"])) > 2e-3:
                problems.append(
                    f"{where}, listed at {z}, volume decoded at "
                    f"{[round(v, 3) for v in ident['z']]}"
                )
    return problems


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


# The panel is the selected viewer's, and it does not say that work is still going on.
AT_REST = "s.panel === s.viewer && s.viewer_message === ''"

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
RENDERED_CONTROLS = {
    "decode": False,
    "gif": True,
    "gallery": True,
    "rotate": True,
    "slider": True,
    "save_volumes": False,  # catalog volumes are files of the run already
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="until the next decode the list does not follow the path: after Add points "
        "along direct line it has 19 lines (the PC1 volumes named as particles) for 16 "
        "points; after Add 10 random indices still its 10 lines for 20 points",
    )
    @pytest.mark.parametrize("add", ["points along the line", "random indices"])
    def test_points_added_to_the_waypoints_are_listed_at_once(self, traj, add):
        if add == "random indices":
            traj.add_random_indices()
        else:
            traj.add_points("line", 1)
        assert traj.comes_to(
            "s.list_ids.length === s.path_points && s.path_points === s.ticks"
        ), traj.state("list_ids", "path_points", "ticks")

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="after a graph traversal that fails, the numbered markers of the "
        "waypoints are gone from the plot",
    )
    def test_a_traversal_that_fails_leaves_the_path_on_the_plot(
        self, traj, browser_problems
    ):
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_coords")
        traj.add_points("graph", 2)
        assert traj.comes_to("s.markers.length === s.path_points"), traj.state(
            "markers", "path_points"
        )


class TestARunWithoutItsPc1Volumes:
    """The run's ``analyze.N/pc1`` has its ``z_values.txt`` but no ``vol_*.mrc`` (never
    generated, or deleted to save space). The page still opens on the PC1 traversal, and
    offers to decode it."""

    @pytest.fixture
    def traj(self, browser_page, server_without_pc1_volumes) -> TrajectoryPage:
        server = server_without_pc1_volumes
        return TrajectoryPage(browser_page, server["url"], zdim=server["zdim"]).open()

    @pytest.fixture
    def pc1_vectors(self, server_without_pc1_volumes, dashboard_experiment):
        """The latent vectors of the traversal, as ``cryodrgn analyze`` wrote them."""
        pc1 = Path(
            server_without_pc1_volumes["workdir"],
            f"analyze.{dashboard_experiment.epoch}",
            "pc1",
        )
        return np.loadtxt(pc1 / "z_values.txt")

    def test_the_page_opens_on_the_pc1_traversal_and_offers_to_decode_it(
        self, traj, pc1_vectors
    ):
        """No note about a fallback path, no complaint about the catalog; not in the
        slice viewer either, which has nothing to load yet, nor after a visit to the
        direct tab."""
        offered = {
            "decode": "Decode and render 10 volumes",
            "error_line": "",
            "note": "",
        }
        opened = traj.state(
            "tab", "list_ids", "list_z", "path_points", "markers", "ready", "enabled"
        )
        assert np.allclose(opened.pop("list_z"), pc1_vectors, atol=2e-3)
        assert controls(opened, ("decode",)) == {"decode": True}
        del opened["enabled"]
        assert opened == {
            "tab": "waypoint",
            "list_ids": PC1,
            "path_points": 10,
            "markers": [str(i) for i in range(1, 11)],
            "ready": [False] * 10,
        }
        assert traj.state(*offered) == offered

        traj.choose_viewer("slice")
        assert traj.state(*offered) == offered
        assert traj.state("enabled")["enabled"]["decode"]
        traj.choose_tab("direct")
        assert traj.state("tab", "note") == {"tab": "direct", "note": ""}
        traj.choose_tab("waypoint")
        assert traj.state("tab", "list_ids", *offered) == {
            "tab": "waypoint",
            "list_ids": PC1,
            **offered,
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="without the PC1 volume files the page has the particles nearest the PC1 "
        "vectors decoded (at those particles' own latent vectors), not the vectors it "
        "lists",
    )
    def test_the_volumes_decoded_are_those_of_the_listed_vectors(self, traj):
        traj.decode()
        listed = traj.state("list_z")["list_z"]
        decoded = [volume["z"] for volume in traj.shown_volumes()]
        apart = np.abs(np.asarray(decoded) - np.asarray(listed)).max(axis=1)
        assert np.allclose(decoded, listed, atol=2e-3), apart.round(3).tolist()


# ---------------------------------------------------------------------------
# Journeys: the viewers, and the files the page writes
# ---------------------------------------------------------------------------


class TestRenderedVolumes:
    """ChimeraX images of the path's volumes: the viewer, the gallery, the GIF, the files."""

    def test_the_viewer_the_gallery_and_a_rotation(self, traj, pc1_volumes):
        renders = requests_to(traj, "analyze_volumes_chimerax_batch")
        traj.decode()
        state = traj.state(
            "viewer", "panel", "showing", "decode", "ready", "slider_stops", "enabled"
        )
        # Every position has its image: nothing is left for the button to offer.
        assert controls(state, RENDERED_CONTROLS) == RENDERED_CONTROLS
        assert state == {
            "enabled": state["enabled"],
            "viewer": "chimerax",
            "panel": "chimerax",
            "showing": "image",
            "decode": "Decode and render volumes",
            "ready": [True] * 10,
            "slider_stops": 10,
        }
        assert named(traj.shown_volumes()) == pc1_volumes
        # The first render is ChimeraX's own view: nothing about the view is sent.
        assert not any(r.get("view_turns") or r.get("view_matrix") for r in renders)

        traj.open_gallery()
        cells = traj.gallery()
        assert [cell["label"] for cell in cells] == [str(i) for i in range(1, 11)]
        assert named(cells) == pc1_volumes
        traj.page.click("#traj-vol-column .cryo-traj-vol-cell:nth-child(4)")
        assert traj.state("active_tick", "highlighted", "dialogs") == {
            "active_tick": 3,
            "highlighted": ["4"],
            "dialogs": ["gallery"],
        }
        assert traj.shown_volume() == {"catalog": pc1_volumes[3]}
        traj.page.keyboard.press("Escape")
        assert traj.state("dialogs")["dialogs"] == []
        traj.open_gallery()
        traj.close_gallery()
        assert traj.state("dialogs")["dialogs"] == []

        del renders[:]
        traj.rotate_view("y")
        turns = [r.get("view_turns") for r in renders]
        assert turns and all(t == [{"axis": "y", "degrees": 180}] for t in turns), turns
        assert named(traj.shown_volumes()) == pc1_volumes
        traj.reverse()
        assert traj.state("positions")["positions"] == [
            f"PC1 vol{i}" for i in range(10, 0, -1)
        ]
        assert named(traj.shown_volumes()) == pc1_volumes[::-1]

    def test_the_gif_dialog(self, traj_on_own_run, own_run):
        """One frame per volume, beside the plot or alone, at the speed asked for, saved
        into the folder of the run that the file browser was taken to."""
        from PIL import Image

        traj = traj_on_own_run
        movies = Path(own_run, "movies")
        movies.mkdir()
        traj.decode()
        traj.choose_colour("labels")  # the plot's legend is drawn into the frames
        traj.open_gif_dialog()
        dialog = traj.gif_dialog()
        assert os.path.samefile(dialog.pop("folder"), own_run)  # it opens in the run
        assert dialog == {
            "preview": True,
            "message": "",
            "fps": "4",
            "with_plot": True,
            "name": "trajectory.gif",
            "save_enabled": True,
        }
        beside_plot = Image.open(io.BytesIO(traj.gif_preview()))
        assert (beside_plot.n_frames, beside_plot.info["duration"]) == (10, 250)

        traj.set_gif(with_plot=False, fps=10)
        alone = Image.open(io.BytesIO(traj.gif_preview()))
        assert (alone.n_frames, alone.info["duration"]) == (10, 100)
        assert alone.width * 2 == beside_plot.width and alone.height == alone.width

        traj.save_gif("movies", "walk")
        saved = Image.open(movies / "walk.gif")
        assert (saved.n_frames, saved.info["duration"], saved.size) == (
            10,
            100,
            alone.size,
        )
        assert traj.state("dialogs", "error_line") == {"dialogs": [], "error_line": ""}

        traj.open_gif_dialog()
        traj.close_gif_dialog()
        assert traj.state("dialogs")["dialogs"] == []

    def test_the_files_a_path_is_saved_to_and_read_from(
        self, traj_on_own_run, own_run, dashboard_experiment
    ):
        """The list of latent vectors saved through the file browser and into the run's
        folder, the decoded volumes saved to a folder, anchors read from a file: each as
        on the page. The file dialogs open in the run's ``analyze.N`` folder; every file
        is in a folder below it or beside it, in the run that is this test's own."""
        from cryodrgn.mrcfile import parse_mrc

        traj = traj_on_own_run
        paths = Path(own_run, f"analyze.{dashboard_experiment.epoch}", "paths")
        paths.mkdir()
        (paths / "anchors.txt").write_text("\n".join(str(row) for row in FIVE))
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.decode()
        traj.save_list_as("paths", "my-path")
        saved = np.loadtxt(paths / "my-path.txt")
        assert np.allclose(saved, dashboard_experiment.z[SIX], atol=1e-6)
        assert np.allclose(saved, traj.state("list_z")["list_z"], atol=2e-3)
        assert traj.state("dialogs")["dialogs"] == []
        traj.save_list_to_run()  # "Save z-path.txt to output folder"
        in_the_run = Path(own_run, "z-path.txt").read_text()
        assert in_the_run == (paths / "my-path.txt").read_text()

        assert traj.state("save_volumes")["save_volumes"] == "Save 6 volumes"
        traj.save_volumes(str(Path(own_run, "volumes")))
        files = sorted(Path(own_run, "volumes").iterdir())
        assert [f.name for f in files] == [
            f"trajectory_volume_{i:03d}.mrc" for i in range(1, 7)
        ]
        in_files = [np.asarray(parse_mrc(str(f))[0]).reshape(-1)[1] for f in files]
        assert [int(row) for row in in_files] == SIX  # the stand-in writes the row

        traj.import_anchors("paths/anchors.txt")
        assert traj.state("list_ids", "dialogs", "error_line") == {
            "list_ids": [f"#{row}" for row in FIVE],
            "dialogs": [],
            "error_line": "",
        }

    def test_a_render_in_progress_says_how_far_it_is(self, traj, monkeypatch):
        """Three of six images are made and the renderer is kept waiting: the viewer
        counts them and the button says what is going on. Let go, the six are shown."""
        import threading

        from cryodrgn.dashboard import particle_explorer

        go = threading.Event()
        render = particle_explorer.render_landscape_cycle_static_views

        def half_then_wait(views, **kwargs):
            views = list(views)
            first, _ = render(views[: len(views) // 2], **kwargs)
            go.wait(60)
            rest, extra = render(views[len(views) // 2 :], **kwargs)
            return first + rest, extra

        monkeypatch.setattr(
            particle_explorer, "render_landscape_cycle_static_views", half_then_wait
        )
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        try:
            with traj.overlapping():
                traj.decode()
            traj.wait_state("/ 50% complete$/.test(s.viewer_message)")
            during = traj.state("viewer_message", "decode", "enabled")
        finally:
            go.set()
        traj.settle()
        said = during["viewer_message"]
        assert said.startswith("Rendering 6 volumes with ") and "CPU" in said, said
        assert during["decode"] == "Rendering volumes…"
        assert not during["enabled"]["decode"]
        assert named(traj.shown_volumes()) == SIX
        assert traj.state("viewer_message", "error_line") == {
            "viewer_message": "",
            "error_line": "",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="once volumes were rendered, the GIF and Pop out viewer buttons stay "
        "enabled after Reset (or another particle set) has taken the images away; "
        "pressed, they do nothing",
    )
    def test_reset_takes_back_the_controls_that_need_images(self, traj):
        traj.decode()
        traj.reset()
        assert traj.comes_to("!s.enabled.gif && !s.enabled.gallery"), controls(
            traj.state("enabled"), ("gif", "gallery")
        )


class TestTheInteractiveViewers:
    """The ten PC1 volumes in the 2-D slice viewer and in the 3-D (VTK) viewer."""

    def test_the_slice_viewers_controls(self, traj):
        """One card per volume. Pan, depth, contrast and density floor act on all of them;
        a drag turns the cutting plane of one card, or of all once rotations are linked."""
        traj.choose_viewer("slice")
        assert traj.viewer_controls() == [
            *"▲◀−+▶▼",
            "Link rotations",
            "Isosurface level",
            "Image contrast",
            "Reset view",
        ]
        # The slices grow brighter along PC1; Reverse turns the cards with the path.
        brightness = traj.slice_brightness()[:10]
        assert brightness == sorted(brightness)
        traj.reverse()
        assert traj.slice_brightness()[:10] == pytest.approx(brightness[::-1], abs=0.2)
        traj.reverse()
        start = traj.slice_cards()[:10]

        def changed(since: list) -> list:
            now = traj.slice_cards()[:10]
            return [card for card in range(10) if now[card] != since[card]]

        steps = {
            "pan": lambda: traj.click("#btn-vslice-pan-up"),
            "depth": lambda: traj.click("#btn-vslice-zoom-in"),
            "contrast": lambda: traj.move_slider("#vslice-slice-contrast", +10),
        }
        for name, step in steps.items():
            before = traj.slice_cards()[:10]
            step()
            assert changed(before) == list(range(10)), name

        before = traj.slice_cards()[:10]
        traj.drag_slice(2, 40, 25)
        assert changed(before) == [2]
        traj.click("#vslice-rotation-lock-wrap")  # the others take card 3's rotation
        assert changed(before) == list(range(10))
        before = traj.slice_cards()[:10]
        traj.drag_slice(5, 30, -20)
        assert changed(before) == list(range(10))

        traj.click("#btn-vslice-reset-view")
        traj.move_slider("#vslice-slice-contrast", -10)
        assert changed(start) == []
        traj.move_slider("#vslice-iso-level", +20)  # a floor under the densities shown
        assert changed(start) == list(range(10))

    def in_3d(self, traj) -> None:
        """Choose the 3-D viewer; skip where the browser's WebGL does not draw."""
        from tests.conftest import (
            dashboard_webgl_report,
            skip_or_fail_without_vtk_render,
        )

        traj.choose_viewer("vtk")
        state = traj.state("viewer", "panel", "showing", "slider_shown", "enabled")
        assert controls(state, ("gallery", "rotate", "slider")) == {
            "gallery": False,  # the gallery and the rotations are the ChimeraX viewer's
            "rotate": False,
            "slider": True,
        }
        assert state == {
            "enabled": state["enabled"],
            "viewer": "vtk",
            "panel": "vtk",
            "showing": "3d",
            "slider_shown": True,
        }
        assert traj.viewer_controls() == [*"▲◀−+▶▼", "Isosurface level", "Reset view"]
        traj.slider_key("ArrowRight")
        traj.slider_key("ArrowLeft")
        assert traj.state("active_tick", "highlighted") == {
            "active_tick": 0,
            "highlighted": ["1"],
        }
        if not dashboard_webgl_report(traj.page).get("rasterised"):
            skip_or_fail_without_vtk_render(traj.page, "the 3-D viewer cannot draw")

    def test_the_3d_viewer(self, traj):
        """The volume changes with the slider and keeps the view an orbit gave it; pan,
        zoom and contour level act on the picture; the ChimeraX viewer is then asked for
        the orbited view."""
        self.in_3d(traj)
        first = traj.viewer_picture()
        assert first.std() > 5, "the 3-D viewer shows an empty picture"

        traj.slider_key("ArrowRight")
        assert traj.state("active_tick", "highlighted") == {
            "active_tick": 1,
            "highlighted": ["2"],
        }
        second = traj.viewer_picture(after=first)

        # An orbit, then the slider: coming back to the volume shows it from where the
        # orbit left the view (not from the first view, and not turned a second time).
        traj.orbit()
        orbited = traj.viewer_picture(after=second)
        turn = differs(second, orbited)
        assert turn > 5 * differs(first, second)
        traj.slider_key("ArrowRight")
        third = traj.viewer_picture(after=orbited)
        traj.slider_key("ArrowLeft")
        back = traj.viewer_picture(after=third)
        assert differs(back, orbited) < turn / 2 < differs(back, second)

        for control in ("#btn-vslice-pan-left", "#btn-vslice-zoom-in"):
            before = traj.viewer_picture()
            traj.click(control)
            traj.viewer_picture(after=before)  # the picture changes
        before = traj.viewer_picture()
        traj.move_slider("#vslice-iso-level", +15)
        traj.viewer_picture(after=before)

        renders = requests_to(traj, "analyze_volumes_chimerax_batch")
        traj.choose_viewer("chimerax")
        assert renders and all(r.get("view_turns") for r in renders), renders
        assert not any(r.get("view_matrix") for r in renders), renders
        assert traj.state("viewer", "panel", "showing") == {
            "viewer": "chimerax",
            "panel": "chimerax",
            "showing": "image",
        }
        traj.choose_viewer("vtk")
        assert traj.state("viewer", "panel", "showing") == {
            "viewer": "vtk",
            "panel": "vtk",
            "showing": "3d",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="in the 3-D viewer, Reset view leaves the picture as an orbit turned it",
    )
    def test_reset_view_undoes_an_orbit_of_the_3d_viewer(self, traj):
        self.in_3d(traj)
        first = traj.viewer_picture()
        traj.orbit()
        orbited = traj.viewer_picture(after=first)
        traj.press("#btn-vslice-reset-view")
        assert differs(traj.viewer_picture(), first) < differs(orbited, first)


class TestThePanelShowsTheChosenViewer:
    """At rest, the viewer panel is the one whose button is selected, and it does not
    say that something is still being decoded or rendered."""

    def at_rest(self, traj) -> None:
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    def test_through_the_three_viewers(self, traj):
        for viewer in ("slice", "chimerax", "slice", "chimerax"):
            traj.choose_viewer(viewer)
            self.at_rest(traj)
        traj.decode()
        self.at_rest(traj)
        assert traj.state("viewer", "showing") == {
            "viewer": "chimerax",
            "showing": "image",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="once the slice viewer has loaded the catalog volumes, a decode of typed "
        "waypoints puts the 3-D panel under the ChimeraX button; no image is shown",
    )
    def test_after_the_slice_viewer_typed_waypoints_and_a_decode(self, traj):
        traj.choose_viewer("slice")
        traj.choose_viewer("chimerax")
        traj.type_anchors(SIX)
        traj.decode()
        self.at_rest(traj)

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="direct tab, 2-D slices: typing anchors leaves 'Decoding 6 volumes…' on "
        "the viewer though nothing is decoded, and the button offers 5 of the 6",
    )
    def test_after_anchors_typed_in_the_slice_viewer_of_the_direct_tab(self, traj):
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        self.at_rest(traj)

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="a colour change renders the catalog volumes again and leaves "
        "'Rendering…' on the viewer",
    )
    def test_after_a_colour_change_rendered_the_volumes_again(self, traj):
        traj.decode()
        traj.choose_colour("labels")
        self.at_rest(traj)

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="after Reverse on the path the page opens with, Render answers 'Could "
        "not start ChimeraX rendering for the selected volumes.'",
    )
    def test_the_reversed_opening_path_can_be_rendered(self, traj):
        traj.reverse()
        traj.decode()
        assert traj.comes_to("s.showing === 'image' && !s.error_line"), traj.state(
            "showing", "error_line"
        )


# ---------------------------------------------------------------------------
# Journeys: the anchor visit order
# ---------------------------------------------------------------------------


class TestDecodedVolumesFollowTheVisitOrder:
    """Direct tab, typed anchors, ChimeraX viewer: at every slider position the volume shown
    is the one decoded for the path point marked there, and the list of latent vectors
    agrees."""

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
        view renders every volume from the server's cache) keeps them in place."""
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

    @ORDERS
    def test_volumes_decoded_after_a_reordering_follow_it(self, traj, plot_xy, order):
        """Original order brings back the typed order; the order chosen last is the one
        the decode uses."""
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
        path of eleven anchors, in its exact shortest order."""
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

    def test_anchors_that_carry_catalog_volumes(
        self, traj, dashboard_experiment, plot_xy, catalog
    ):
        """A first anchor that is K1's particle shows that catalog volume on the first
        press (or another catalog volume's on the same particle); the other anchors are
        decoded. A first anchor at which a PC volume is drawn (and no k-means centre)
        stays the particle: the list names it, with its own latent vector."""
        plain = plain_particles([52, 14, 0], catalog, len(plot_xy))
        k1_row = next(c["plot_row"] for c in catalog if c["label"] == "K1")
        traj.choose_tab("direct")
        traj.type_anchors([k1_row] + plain)
        traj.decode()
        shown = traj.shown_volumes()
        at_k1 = {c["hash"] for c in catalog if c["plot_row"] == k1_row}
        assert shown[0].get("catalog") in at_k1, shown[0]
        assert [volume.get("row") for volume in shown[1:]] == plain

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

    def test_random_indices_and_inexact_keep_what_is_decoded(self, traj):
        """The path the tab opens with, decoded; random indices added; then Inexact: the
        points that were decoded and rendered stay that way, and only the new indices are
        outstanding. The same from a path of two points snapped to particles, where the
        visit order used to stay pending."""

        def ready(now) -> int:
            return sum(now["ready"])

        traj.choose_tab("direct")
        traj.decode_all()
        before = traj.state("ready")
        assert len(before["ready"]) >= 2 and all(before["ready"]), before
        traj.add_random_indices()
        added = traj.state("ready")
        assert len(added["ready"]) == len(before["ready"]) + 10, (before, added)
        assert ready(added) >= ready(before), (before, added)
        traj.choose_visit_order("heuristic")
        assert ready(traj.state("ready")) >= ready(before)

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

    @ORDERS
    def test_volumes_decoded_after_a_reordering_follow_it(
        self, traj, plot_xy, catalog, order
    ):
        """Typed indices stay in the typed order under Original order, including after
        another order has rearranged the path."""
        traj.type_anchors(SIX)
        assert typed_particles_in_path_order(traj, plot_xy, SIX) == SIX
        traj.choose_visit_order(order)
        assert typed_particles_in_path_order(traj, plot_xy, SIX) != SIX
        traj.choose_visit_order("preserve")
        assert typed_particles_in_path_order(traj, plot_xy, SIX) == SIX
        traj.choose_visit_order(order)
        traj.decode_all()
        self.agree(traj, plot_xy, catalog)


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

    def test_two_quick_key_presses_on_the_point_count_leave_menu_and_path_agreeing(
        self, traj
    ):
        """Direct tab, the point-count menu focused, Arrow Up twice before the first path has
        come back. Whichever count the page settles on, the menu must show it."""
        traj.choose_tab("direct")
        with HeldReplies(traj.page, _PATH) as held:
            traj.page.focus("#n-points")
            traj.page.keyboard.press("ArrowUp")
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

    def test_the_point_count_is_locked_during_a_decode_and_works_afterwards(
        self, traj, failing_decode
    ):
        """While a decode runs the Points menu is out of reach; once it ends the menu works
        again, and it always shows the count the path has."""
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        options = traj.options("n-points")
        before = traj.state("points_menu")["points_menu"]
        other = options[(options.index(before) + 2) % len(options)]
        with HeldReplies(traj.page, _VOLUMES) as held:
            with traj.overlapping():
                traj.decode()
            held.wait_for(1)
            during = traj.state("points_menu", "path_points")
            points_enabled = traj.state("enabled")["enabled"]["points"]
            held.fail(0)
        traj.wait_state("s.enabled.decode")
        assert not points_enabled
        assert during == {"points_menu": before, "path_points": int(before)}
        traj.choose_points(other)  # waits until menu and path show the new count

    def test_a_scatter_point_chosen_during_a_decode_is_added_afterwards(
        self, traj, failing_decode
    ):
        """Direct tab. Double-clicking the scatter while a decode runs used to do nothing.
        The point is kept and added once the decode ends, and Add random indices is locked
        until then."""
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        before = traj.state("path_points")["path_points"]
        with HeldReplies(traj.page, _VOLUMES) as held:
            with traj.overlapping():
                traj.decode()
            held.wait_for(1)
            assert traj.double_click_free_particle() is not None
            during = traj.state("path_points", "plot_note", "enabled")
            held.fail(0)
        traj.wait_state("s.enabled.decode")
        traj.settle()
        assert during["path_points"] == before and not during["enabled"]["random"]
        assert (
            "will be added once the trajectory update finishes" in during["plot_note"]
        )
        after = traj.state("path_points", "plot_note", "enabled")
        assert (after["path_points"], after["plot_note"]) == (before + 1, "")
        assert after["enabled"]["random"]

    def test_a_waypoint_chosen_while_the_path_updates_is_added_afterwards(self, traj):
        """Waypoint tab. While points are being added along the direct line, a scatter
        double-click must not be dropped, and nothing can be added to the path: the volumes
        not on it, the other particle sets and the neighbor count are locked, and the
        particle is added when the calculation finishes."""
        traj.show_individual_volumes()
        other_sets = [
            name
            for name in traj.state("particle_sets")["particle_sets"]
            if not name.endswith(" (all)") and name != "Other"
        ]
        with HeldReplies(traj.page, _PATH) as held:
            with traj.overlapping():
                traj.add_points("line")
            held.wait_for(1)
            row = traj.double_click_free_particle()
            during = traj.state("enabled", "locked_sets", "picker", "plot_note")
        traj.settle()
        assert not during["enabled"]["random"] and not during["enabled"]["neighbours"]
        assert during["locked_sets"] == other_sets, during["locked_sets"]
        # A volume on the path can still be taken off it; the others cannot be added.
        assert all(button["enabled"] == button["on"] for button in during["picker"])
        assert f"particle #{row}" in during["plot_note"], during["plot_note"]
        assert row not in [button["row"] for button in during["picker"]]

        after = traj.state("enabled", "locked_sets", "picker", "plot_note")
        assert after["enabled"]["random"] and after["enabled"]["neighbours"]
        assert (after["locked_sets"], after["plot_note"]) == ([], "")
        assert row in [button["row"] for button in after["picker"]]


class TestTrajectoryPageWithDecodedVolumes:
    """Direct tab, with volumes decoded for the path."""

    def test_the_viewer_chosen_last_wins_over_volumes_loading_from_the_cache(
        self, traj
    ):
        """Choosing the slice viewer decodes the typed path and loads the decoded volumes
        from the server's cache; ChimeraX is chosen while that load is on its way."""
        self._choose_chimerax_while_the_cache_loads(traj)
        assert traj.state("viewer", "error_line") == {
            "viewer": "chimerax",
            "error_line": "",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the ChimeraX button stays selected, but the late volumes put the slice "
        "viewer back in the panel",
    )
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
        they are done."""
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
    values; the ten volumes suggest ten different levels (0.142 for the first, 0.127 for
    the last)."""

    def _level_sent(self, traj: TrajectoryPage, *, first_volume_arrives: str) -> float:
        """Load the volumes with the first one arriving first or last, render, and
        return the ``iso_level`` of the page's render request."""
        renders = []
        traj.page.on(
            "request",
            lambda r: renders.append(_body(r)) if "chimerax_batch" in r.url else None,
        )
        n = traj.state("ticks")["ticks"]
        first, others = _asks_for("pc1:0"), lambda r: not _asks_for("pc1:0")(r)
        late = first_volume_arrives == "last"
        with HeldReplies(traj.page, _CATALOG_VOLUME, first if late else others) as held:
            with traj.overlapping():
                traj.choose_viewer("slice")
            held.wait_for(1)
            loaded = n - 1 if late else 1
            traj.wait_state(f"s.viewer_message.indexOf('Loading {loaded}/{n} ') === 0")
        traj.settle()
        traj.choose_viewer("chimerax")
        traj.decode()
        return renders[0]["iso_level"]

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the first volume to arrive seeds the iso level (TODO.md B2)",
    )
    def test_the_level_does_not_depend_on_which_volume_arrives_first(self, traj):
        in_order = self._level_sent(traj, first_volume_arrives="first")
        traj.open()  # the page again, from the start
        assert self._level_sent(traj, first_volume_arrives="last") == in_order


# ---------------------------------------------------------------------------
# Journeys: failures
# ---------------------------------------------------------------------------


class TestFailuresAreShown:
    """The decode or the renderer fails on the server: the page names the failure, and the
    press that failed can be made again."""

    KEYWORD = "Decoding failed: the GPU is out of memory"
    PLAIN = "CUDA out of memory. Tried to allocate 2.00 GiB"

    def fail(self, monkeypatch, what: str, message: str) -> None:
        from cryodrgn.dashboard import particle_explorer, volume_slice_viewer

        def failing(*args, **kwargs):
            raise RuntimeError(message)

        module, name = {
            "decode": (particle_explorer, "_decode_z_values_to_vol_paths"),
            "render": (particle_explorer, "render_landscape_cycle_static_views"),
            "catalog render": (
                volume_slice_viewer,
                "render_landscape_cycle_static_views",
            ),
        }[what]
        monkeypatch.setattr(module, name, failing)

    def test_a_catalog_that_cannot_be_read_is_named(
        self, browser_page, stand_in_server, browser_problems
    ):
        """The reply to the request for the catalog of analyze volumes is not JSON (a
        server that fell over). The page used to swallow it; now it says so where a user
        reads it, and logs the cause."""
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_volumes",
            r"analyze volume catalog request failed",
        )
        logged = []
        browser_page.on(
            "console",
            lambda message: logged.append(message.text)
            if message.type == "error"
            else None,
        )
        browser_page.route(
            "**/api/volume_viewer/analyze_volumes?**",
            lambda route: route.fulfill(status=500, body="not json"),
        )
        traj = TrajectoryPage(browser_page, stand_in_server["url"])
        traj.open_until("s.error_line !== ''")
        assert traj.state("error_line", "path_points", "busy") == {
            "error_line": "Could not load analyze volumes for manual selection.",
            "path_points": 0,
            "busy": [],
        }
        assert any("analyze volume catalog request failed" in line for line in logged)

    @pytest.mark.parametrize("what", ["decode", "render", "catalog render"])
    def test_a_failure_is_named_and_the_press_can_be_repeated(
        self, traj, monkeypatch, browser_problems, what
    ):
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        if what != "catalog render":  # typed particles: to be decoded, then rendered
            traj.choose_tab("direct")
            traj.type_anchors(SIX)
        self.fail(monkeypatch, what, self.KEYWORD)
        traj.decode()
        failed = traj.state("error_line", "enabled", "busy")
        # The catalog render replaces the server's words by its own.
        told = (
            "ChimeraX rendering failed." if what == "catalog render" else self.KEYWORD
        )
        assert (failed["error_line"], failed["busy"]) == (told, [])
        assert failed["enabled"]["decode"], failed

        monkeypatch.undo()
        traj.decode()
        again = traj.state("showing", "ready")
        assert again == {"showing": "image", "ready": [True] * len(again["ready"])}

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="a message without one of the words error, failed, invalid, ... is taken "
        "for progress and hidden; 'Volume generation failed.' shows for an instant",
    )
    def test_a_failure_is_named_whatever_its_wording(
        self, traj, monkeypatch, browser_problems
    ):
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab("direct")
        self.fail(monkeypatch, "decode", self.PLAIN)
        traj.decode()
        assert traj.comes_to("s.error_line !== ''")

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="after a failed decode the viewer keeps saying 'Rendering…', and the 3-D "
        "panel is shown under the ChimeraX button",
    )
    def test_nothing_is_left_in_progress_after_a_failed_decode(
        self, traj, monkeypatch, browser_problems
    ):
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab("direct")
        self.fail(monkeypatch, "decode", self.KEYWORD)
        traj.decode()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="a re-render that fails leaves the viewer empty with Rotate and "
        "Decode/Render both disabled",
    )
    def test_a_rotation_that_fails_can_be_repeated(
        self, traj, monkeypatch, browser_problems
    ):
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.decode()
        self.fail(monkeypatch, "render", self.KEYWORD)
        traj.rotate_view("x")
        assert traj.comes_to(
            "s.error_line && (s.enabled.rotate || s.enabled.decode)"
        ), traj.state("error_line", "enabled", "showing")


# ---------------------------------------------------------------------------
# Server replies
# ---------------------------------------------------------------------------


class TestVolumeRoutes:
    """What the volume routes answer the page."""

    def test_the_catalog_its_markers_and_the_default_volume(self, flask_client):
        full = flask_client.get("/api/volume_viewer/analyze_volumes").get_json()
        assert full["ok"] is True and full.get("volumes") in (None, {})
        assert {e["kind"] for e in full["catalog"]} == {"kmeans", "pc"}
        assert len(full["markers"]) == len(full["catalog"]) > 0
        kmeans = [e for e in full["catalog"] if e["kind"] == "kmeans"]
        assert full["default_vol_id"] == min(kmeans, key=lambda e: e["znorm"])["id"]

        fast = flask_client.get(
            "/api/volume_viewer/analyze_volumes?include_markers=0"
        ).get_json()
        assert {**fast, "markers": full["markers"]} == full and fast["markers"] == []
        markers = flask_client.get("/api/volume_viewer/analyze_markers").get_json()
        assert markers == {"ok": True, "markers": full["markers"]}

    def test_one_volume_and_several(self, flask_client):
        catalog = flask_client.get(
            "/api/volume_viewer/analyze_volumes?include_markers=0"
        ).get_json()["catalog"]
        ids = [entry["id"] for entry in catalog[:2]]
        single = flask_client.get(f"/api/volume_viewer/analyze_volume?id={ids[0]}")
        batch = flask_client.post(
            "/api/volume_viewer/analyze_volumes_batch",
            json={"ids": ids, "target_d": 32},
        )
        assert (single.status_code, batch.status_code) == (200, 200)
        single, batch = single.get_json(), batch.get_json()
        assert (single["ok"], single["id"], batch["target_d"]) == (True, ids[0], 32)
        assert sorted(batch["volumes"]) == sorted(ids)
        for volume in batch["volumes"].values():
            assert volume["D"] == 32 < volume["source_D"] == single["D"]
            values = np.frombuffer(base64.b64decode(volume["volume_b64"]), np.float32)
            assert values.size == 32**3
        whole = flask_client.post(
            "/api/volume_viewer/analyze_volumes_batch", json={"ids": ids}
        ).get_json()
        assert whole["volumes"][ids[0]]["volume_b64"] == single["volume_b64"]

    @pytest.mark.parametrize(
        "path, payload",
        [
            ("/api/volume_viewer/analyze_volumes_batch", {"ids": []}),
            ("/api/volume_viewer/analyze_volumes_batch", {}),
            ("/api/volume_viewer/analyze_volumes_chimerax_batch", {"ids": []}),
            ("/api/volume_viewer/decode", {}),
        ],
        ids=["no volumes", "no ids", "nothing to render", "no particle"],
    )
    def test_requests_that_name_nothing_are_refused(
        self, flask_client_volumes_eligible, path, payload
    ):
        reply = flask_client_volumes_eligible.post(path, json=payload)
        assert reply.status_code == 400
        wanted = "row" if path.endswith("decode") else "ids"
        assert wanted in reply.get_json()["error"].lower()

    def test_a_particles_decoded_volume(
        self, flask_client_volumes_eligible, monkeypatch
    ):
        decoded = np.arange(8**3, dtype=np.float32).reshape(8, 8, 8)
        monkeypatch.setattr(
            "cryodrgn.dashboard.volume_slice_viewer._decode_volume_array",
            lambda _exp, row: decoded,
        )
        reply = flask_client_volumes_eligible.post(
            "/api/volume_viewer/decode", json={"row": 0}
        )
        answer = reply.get_json()
        values = np.frombuffer(base64.b64decode(answer.pop("volume_b64")), np.float32)
        assert np.array_equal(values.reshape(8, 8, 8), decoded)
        assert reply.status_code == 200 and answer == {
            "ok": True,
            "row": 0,
            "D": 8,
            "source_D": 8,
            "downsample": "none",
            "volume_dtype": "float32",
            "dataset_index": answer["dataset_index"],
            "default_slice_z": 4,
        }

    def test_blank_chimerax_images_are_an_error(
        self, flask_client_volumes_eligible, monkeypatch
    ):
        """ChimeraX can return white images (a wrong display, a broken volume)."""
        from PIL import Image

        def blank(views, **kwargs):
            for view in views:
                Image.new("RGB", (32, 32), (255, 255, 255)).save(view.out_png)
            return [view.out_png for view in views], None

        monkeypatch.setattr(
            "cryodrgn.dashboard.volume_slice_viewer.render_landscape_cycle_static_views",
            blank,
        )
        reply = flask_client_volumes_eligible.post(
            "/api/volume_viewer/analyze_volumes_chimerax_batch",
            json={"ids": ["pc1:0", "pc1:1"]},
        )
        assert reply.status_code == 400
        assert reply.get_json()["error"].startswith("ChimeraX produced blank volume")

    def test_the_3d_viewers_script_is_served(self, flask_client):
        """The VTK viewer is one vendored script, loaded when the viewer is first used."""
        reply = flask_client.get("/static/js/volume_raycast_vtk.bundle.js")
        assert reply.status_code == 200 and len(reply.data) > 100_000


class TestCatalogMarkers:
    """Where the catalog volumes are drawn on the plot, and which particles they are."""

    def test_kmeans_centres_are_particles_and_pc_volumes_latent_samples(
        self, dashboard_experiment
    ):
        catalog = discover_analyze_volume_catalog(dashboard_experiment)
        markers = discover_analyze_volume_markers(dashboard_experiment, catalog)
        kmeans = [m for m in markers if m["kind"] == "kmeans"]
        pcs = [m for m in markers if m["kind"] == "pc"]
        assert len(markers) == len(catalog) and kmeans and pcs
        assert [m["label"] for m in kmeans] == [f"K{i + 1}" for i in range(len(kmeans))]
        assert all(m["plot_row"] is not None and "z" not in m for m in kmeans)
        zdim = dashboard_experiment.z.shape[1]
        assert all(len(m["z"]) == zdim for m in pcs)

        rows = [int(m["plot_row"]) for m in kmeans[:3]]
        ids = kmeans_volume_ids_for_anchor_indices(dashboard_experiment, rows)
        assert ids == [m["vol_id"] for m in kmeans[:3]]

    def test_pc_volumes_are_drawn_at_their_own_coordinates(self, dashboard_experiment):
        """Not at the nearest particle's: the marker is the latent sample, projected."""
        markers = discover_analyze_volume_markers(dashboard_experiment)
        pcs = [m for m in markers if m["kind"] == "pc"]
        drawn = enrich_analyze_volume_markers_plot_xy(
            dashboard_experiment, pcs, "PC1", "PC2"
        )
        projected = project_latent_z_to_plot_xy(
            dashboard_experiment, np.asarray([m["z"] for m in pcs]), "PC1", "PC2"
        )
        assert np.allclose([m["xy"] for m in drawn], projected, atol=1e-5)


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------


def _box_average_per_block_loop(vol: np.ndarray, target_d: int) -> np.ndarray:
    """The per-block loop shipped up to v4.3.2, kept as the specification."""
    vol = np.asarray(vol, dtype=np.float32)
    src_d = int(vol.shape[0])
    scale = src_d / target_d
    out = np.zeros((target_d, target_d, target_d), dtype=np.float32)
    for iz in range(target_d):
        z0 = int(np.floor(iz * scale))
        z1 = int(min(src_d, np.ceil((iz + 1) * scale)))
        for iy in range(target_d):
            y0 = int(np.floor(iy * scale))
            y1 = int(min(src_d, np.ceil((iy + 1) * scale)))
            for ix in range(target_d):
                x0 = int(np.floor(ix * scale))
                x1 = int(min(src_d, np.ceil((ix + 1) * scale)))
                block = vol[x0:x1, y0:y1, z0:z1]
                out[ix, iy, iz] = float(block.mean()) if block.size else 0.0
    return out


class TestDownsampleVolumeBoxAverage:
    """The array-based downsample must reproduce the per-block loop it replaced."""

    @pytest.mark.parametrize(
        "src_d,target_d",
        [
            # Integer ratios, non-integer ratios (neighbouring blocks overlap by a
            # voxel), a prime source size, and target sizes above the source size.
            (16, 8),
            (17, 8),
            (30, 8),
            (33, 16),
            (21, 5),
            (9, 4),
            (5, 3),
            (40, 13),
            (8, 16),
            (3, 7),
        ],
    )
    def test_matches_the_per_block_loop(self, src_d: int, target_d: int) -> None:
        rng = np.random.default_rng(100 * src_d + target_d)
        vol = rng.standard_normal((src_d, src_d, src_d)).astype(np.float32)
        before = vol.copy()
        got = downsample_volume_box_average(vol, target_d=target_d)
        want = _box_average_per_block_loop(vol, target_d)
        assert got.shape == (target_d, target_d, target_d)
        assert got.dtype == np.float32
        np.testing.assert_allclose(got, want, rtol=0, atol=1e-6)
        np.testing.assert_array_equal(vol, before)  # the source is left untouched

    @pytest.mark.parametrize("factor", [2, 3, 4])
    def test_integer_ratio_recovers_a_tiled_map_exactly(self, factor: int) -> None:
        rng = np.random.default_rng(factor)
        small = rng.integers(-50, 50, size=(6, 6, 6)).astype(np.float32)
        big = np.kron(small, np.ones((factor, factor, factor), dtype=np.float32))
        np.testing.assert_array_equal(
            downsample_volume_box_average(big, target_d=6), small
        )

    @pytest.mark.parametrize("src_d,target_d", [(17, 8), (30, 8), (21, 5)])
    def test_constant_volume_stays_constant(self, src_d: int, target_d: int) -> None:
        vol = np.full((src_d, src_d, src_d), 0.3, dtype=np.float32)
        out = downsample_volume_box_average(vol, target_d=target_d)
        np.testing.assert_array_equal(out, np.float32(0.3))

    def test_non_positive_target_is_rejected(self) -> None:
        with pytest.raises(ValueError, match="positive"):
            downsample_volume_box_average(
                np.zeros((4, 4, 4), dtype=np.float32), target_d=0
            )

    def test_the_volume_sent_to_the_viewers(self) -> None:
        """Larger than the viewers' size: averaged down; at that size: sent as it is."""
        vol = np.arange(16**3, dtype=np.float32).reshape(16, 16, 16)
        sent = vtk_transfer_volume_payload(vol, target_d=8)
        values = np.frombuffer(base64.b64decode(sent.pop("volume_b64")), np.float32)
        averaged = downsample_volume_box_average(vol, target_d=8)
        np.testing.assert_allclose(values.reshape(8, 8, 8), averaged)
        assert sent == {
            "D": 8,
            "source_D": 16,
            "downsample": "box_average",
            "volume_dtype": "float32",
        }
        assert downsample_volume_box_average(averaged, target_d=8) is averaged


class TestReconstructionWindow:
    """Table: the window a decoded volume is shown under."""

    def test_the_soft_spherical_window_of_the_training_run(
        self, dashboard_experiment
    ) -> None:
        """Volumes are shown under the window they were reconstructed with."""
        mask = spherical_window_mask_3d(D=8, in_rad=0.5, out_rad=1.0)
        assert mask.shape == (8, 8, 8)
        assert (mask.max(), mask.min()) == pytest.approx((1.0, 0.0))
        assert mask[4, 4, 4] > mask[0, 0, 0]

        assert reconstruction_window_params(dashboard_experiment) == (
            True,
            pytest.approx(0.85),
            pytest.approx(0.99),
        )
        windowed = apply_reconstruction_window(
            np.ones((16, 16, 16), dtype=np.float32), dashboard_experiment
        )
        expected = spherical_window_mask_3d(D=16, in_rad=0.85, out_rad=0.99)
        np.testing.assert_allclose(windowed, expected)
