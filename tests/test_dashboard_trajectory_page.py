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

from cryodrgn.dashboard import particle_explorer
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
def pc2_volumes(dashboard_experiment) -> list:
    """The same for the PC2 catalog volumes."""
    return [
        catalog_identity(entry["path"])
        for entry in discover_analyze_volume_catalog(dashboard_experiment)
        if entry["id"].startswith("pc2:")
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


def _first(test):
    """Of the requests that pass ``test``, the first one only (a ``HeldReplies`` choice)."""
    held = []

    def first(request) -> bool:
        if not held and test(request):
            held.append(request)
            return True

        return False

    return first


def a_set_chosen_while_the_decode_loads(traj: TrajectoryPage, name: str) -> dict:
    """The slice viewer, Decode, and the particle set ``name`` chosen while the decoded
    volumes load from the cache (that reply held until then); then the ChimeraX viewer,
    with what it owes rendered: its slider, the volumes it shows and the error line.
    """
    from_cache = lambda r: bool(_body(r).get("volumes_from_cache"))  # noqa: E731
    traj.choose_viewer("slice")
    with HeldReplies(traj.page, _VOLUMES, from_cache) as held, traj.overlapping():
        traj.decode()
        held.wait_for(1)
        traj.toggle_particle_set(name)

    traj.settle()
    traj.choose_viewer("chimerax")
    traj.decode_all()

    return {
        **traj.state("decode", "ready", "error_line"),
        "shown": named(traj.shown_volumes()),
    }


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

    def test_the_volumes_decoded_are_those_of_the_listed_vectors(self, traj):
        traj.decode()
        listed = traj.state("list_z")["list_z"]
        decoded = [volume["z"] for volume in traj.shown_volumes()]
        apart = np.abs(np.asarray(decoded) - np.asarray(listed)).max(axis=1)
        assert np.allclose(decoded, listed, atol=2e-3), apart.round(3).tolist()

    @pytest.mark.parametrize(
        "before", ["nothing", "typed", "reversed", "typed_and_reordered"]
    )
    def test_after_a_reset_the_volumes_drawn_are_the_listed_ones(self, traj, before):
        """The traversal decoded (reversed first, or waypoints typed after it), then
        Reset, a look at the slice viewer, and Rotate. A decode of these volumes at these
        positions stays (nothing is offered again); one made in another order goes:
        kept, it was drawn in that order, or the slider grew.
        """
        kept = {"ready": [True] * 10, "decode": "Decode and render volumes"}

        if before == "reversed":
            traj.reverse()

        traj.decode()

        if before.startswith("typed"):
            traj.type_anchors(SIX)

        if before.endswith("reordered"):
            traj.choose_visit_order("heuristic")

        traj.reset()

        if before in ("nothing", "typed"):
            assert traj.state(*kept) == kept

        traj.choose_viewer("slice")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")

        if before in ("nothing", "typed"):
            assert traj.state(*kept) == kept

        traj.choose_viewer("chimerax")
        traj.decode_all()
        traj.rotate_view("x")
        listed = traj.state("list_z")["list_z"]
        shown = traj.shown_volumes()
        assert len(shown) == len(listed) and all("z" in v for v in shown), shown
        drawn = [volume["z"] for volume in shown]
        apart = np.abs(np.asarray(drawn) - np.asarray(listed)).max(axis=1)
        assert np.allclose(drawn, listed, atol=2e-3), apart.round(3).tolist()

    @pytest.mark.parametrize("there", ["a_decode", "a_reset"])
    def test_a_reset_after_the_direct_tab_keeps_the_decode(self, traj, there):
        """The traversal decoded, then in the direct tab particles typed and decoded, or
        a Reset; back in the waypoint tab, Reset, then the slice viewer: the traversal's
        decode stays, all ten ready and nothing offered. (Particles typed in the direct
        tab after the traversal's decode looked decoded there: Decode stayed disabled.)
        """
        kept = {"ready": [True] * 10, "decode": "Decode and render volumes"}
        traj.decode()
        traj.choose_tab("direct")

        if there == "a_decode":
            traj.type_anchors(SIX)
            traj.decode()
        else:
            traj.reset()

        traj.choose_tab("waypoint")
        traj.reset()
        assert traj.state("showing", *kept) == {"showing": "image", **kept}
        traj.choose_viewer("slice")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        assert traj.state(*kept) == kept

    @pytest.mark.parametrize("made_anew_by", ["reset", "points"])
    def test_a_reset_after_the_lines_decode_draws_the_listed_volumes(
        self, traj, made_anew_by
    ):
        """The traversal decoded; in the direct tab the line made anew (a Reset, or 12
        points) and decoded; back here, Reset: the decode stays, and the volumes drawn
        are those of the listed vectors. (The line's first and last volumes, filed under
        PC1·1 and PC1·10, were drawn there as ready.)
        """
        kept = {"ready": [True] * 10, "decode": "Decode and render volumes"}
        traj.decode()
        traj.choose_tab("direct")

        if made_anew_by == "reset":
            traj.reset()
        else:
            traj.choose_points(12)

        traj.decode_all()
        traj.choose_tab("waypoint")
        traj.reset()
        assert traj.state(*kept) == kept
        listed = traj.state("list_z")["list_z"]
        drawn = [volume.get("z") for volume in traj.shown_volumes()]
        assert None not in drawn, drawn
        apart = np.abs(np.asarray(drawn) - np.asarray(listed)).max(axis=1)
        assert np.allclose(drawn, listed, atol=2e-3), apart.round(3).tolist()

    def test_the_direct_line_reset_after_the_decode_owes_all_its_volumes(self, traj):
        """The traversal decoded, then in the direct tab Reset, the slice viewer and
        ChimeraX again: the line owes all ten volumes. (Its first and last showed the
        decoded PC1·1 and PC1·10, filed under the same volumes, as their own.)
        """
        traj.decode()
        traj.choose_tab("direct")
        traj.reset()
        traj.choose_viewer("slice")
        traj.choose_viewer("chimerax")
        assert traj.state("ready", "decode") == {
            "ready": [False] * 10,
            "decode": "Decode and render 10 volumes",
        }

    @pytest.mark.parametrize("typed", [False, True], ids=["decoded", "typed_after"])
    @pytest.mark.parametrize("viewer", ["slice", "vtk"])
    def test_a_viewer_kept_through_a_reset_shows_the_decoded_volumes(
        self, traj, viewer, typed
    ):
        """The slice or 3-D viewer chosen, the traversal decoded (waypoints typed after
        it), Reset: the viewer and the decode stay. (The slice viewer gave way to
        ChimeraX, offering to render all ten; the 3-D viewer was left without its
        volumes, offering to decode all ten again.)
        """
        traj.choose_viewer(viewer)
        traj.decode()

        if typed:
            traj.type_anchors(SIX)

        traj.reset()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        assert traj.state("viewer", "ready", "decode") == {
            "viewer": viewer,
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }

    @pytest.mark.parametrize("viewer", ["slice", "vtk"])
    def test_a_viewer_chosen_in_the_direct_tab_shows_the_decode_back_here(
        self, traj, viewer
    ):
        """The traversal decoded with ChimeraX, the slice or 3-D viewer chosen in the
        direct tab, then this tab again: the viewer shows the decoded volumes. (The
        return chose ChimeraX instead, with the decode's images ready.)
        """
        traj.decode()
        traj.choose_tab("direct")
        traj.choose_viewer(viewer)
        traj.choose_tab("waypoint")
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        assert traj.state("viewer", "ready", "decode") == {
            "viewer": viewer,
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }

    @pytest.mark.parametrize(
        "before",
        [
            "taken back in the slice viewer",
            "taken back in the 3-D viewer",
            "decoded in the slice viewer",
            "decoded in the slice viewer, the line too",
        ],
    )
    def test_chimerax_chosen_in_the_direct_tab_renders_the_decode_back_here(
        self, traj, before
    ):
        """The traversal's decode shown in the slice or 3-D viewer: decoded with
        ChimeraX, the k-means set and that viewer, then PC1 again, which takes the
        decode back; or decoded in the slice viewer (the direct tab's line decoded there
        too). Then ChimeraX chosen in the direct tab, and this tab again: ChimeraX owes
        the ten images and draws them from the cache, with nothing decoded again. (The
        first two came back with their images, nothing owed; the others came back in the
        slice viewer.)
        """
        if before.startswith("taken back"):
            traj.decode()
            traj.toggle_particle_set("kmeans")
            traj.choose_viewer("slice" if "slice" in before else "vtk")
            traj.toggle_particle_set("pc1")
        else:
            traj.choose_viewer("slice")
            traj.decode_all()

        traj.choose_tab("direct")
        traj.choose_viewer("chimerax")

        if before.endswith("the line too"):
            traj.decode_all()

        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.choose_tab("waypoint")
        back = traj.state("ticks", "decode", "enabled")
        traj.decode_all()
        listed = traj.state("list_z")["list_z"]
        drawn = [volume.get("z") for volume in traj.clicked_volumes()]
        assert {
            **back,
            "enabled": controls(back, ["decode"]),
            **traj.state("ready"),
            "decodes": [
                body for body in asked if body and "volume_cache_id" not in body
            ],
        } == {
            "ticks": 10,
            "decode": "Render 10 volumes",
            "enabled": {"decode": True},
            "ready": [True] * 10,
            "decodes": [],
        }
        assert None not in drawn, drawn
        apart = np.abs(np.asarray(drawn) - np.asarray(listed)).max(axis=1)
        assert np.allclose(drawn, listed, atol=2e-3), apart.round(3).tolist()

    @pytest.mark.parametrize("started_by", ["the slice viewer", "the return"])
    def test_the_direct_tab_chosen_while_the_decode_loads_back_owes_its_volumes(
        self, traj, started_by
    ):
        """The traversal decoded with ChimeraX, then the direct tab chosen while the
        decode is still loading back from the cache for the slice viewer: a load started
        by choosing that viewer here, or by coming back here after choosing it in the
        direct tab. The line owes its ten volumes, and decoded, each is at the vector
        listed at its position. (A load started here put the traversal's decoded volumes
        on the line as the line's own, all ready, once its reply came in the direct
        tab.)
        """
        from_cache = lambda r: bool(_body(r).get("volumes_from_cache"))  # noqa: E731
        traj.decode()

        if started_by == "the return":
            traj.choose_tab("direct")
            traj.choose_viewer("slice")

        with HeldReplies(traj.page, _VOLUMES, from_cache) as held, traj.overlapping():
            if started_by == "the return":
                traj.choose_tab("waypoint")
            else:
                traj.choose_viewer("slice")

            held.wait_for(1)
            traj.choose_tab("direct")
            traj.wait_state("s.tab === 'direct'")
        traj.settle()
        assert traj.state("viewer", "ready", "decode") == {
            "viewer": "slice",
            "ready": [False] * 10,
            "decode": "Decode and render 10 volumes",
        }
        traj.choose_viewer("chimerax")
        traj.decode_all()
        listed = traj.state("list_z")["list_z"]
        drawn = [volume.get("z") for volume in traj.shown_volumes()]
        assert None not in drawn, drawn
        apart = np.abs(np.asarray(drawn) - np.asarray(listed)).max(axis=1)
        assert np.allclose(drawn, listed, atol=2e-3), apart.round(3).tolist()

    @pytest.mark.parametrize("there", ["nothing", "a_decode", "a_reset"])
    def test_a_reset_after_the_set_was_taken_off_between_visits_keeps_the_decode(
        self, traj, there
    ):
        """The traversal decoded, the direct tab and back, its set taken off, then the
        direct tab again (nothing done there, particles typed and decoded, or a Reset)
        and back: the page brings the decoded traversal back as it kept it at the first
        visit, and Reset keeps it drawn. The journey relies on the return restoring the
        session stored last, from before the set was taken off, as the page does but no
        rule decides: should a return come back as the tab was left, this is a test to
        adjust, not a regression.
        """
        kept = {"ready": [True] * 10, "decode": "Decode and render volumes"}
        traj.decode()
        traj.choose_tab("direct")
        traj.choose_tab("waypoint")
        traj.toggle_particle_set("pc1")
        traj.choose_tab("direct")

        if there == "a_decode":
            traj.type_anchors(SIX)
            traj.decode()
        elif there == "a_reset":
            traj.reset()

        traj.choose_tab("waypoint")
        traj.reset()
        assert traj.state("showing", *kept) == {"showing": "image", **kept}

    def test_the_pc1_set_brought_back_by_the_tabs_is_turned_by_rotate(self, traj):
        """The traversal decoded and its set taken off, the direct tab and back (the
        page brings the PC1 set back), the slice viewer and ChimeraX again, then what it
        owes decoded: Rotate asks for the turn.
        """
        traj.decode()
        traj.toggle_particle_set("pc1")
        traj.choose_tab("direct")
        traj.choose_tab("waypoint")
        traj.choose_viewer("slice")
        traj.choose_viewer("chimerax")
        traj.decode_all()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turns = [body.get("view_turns") for body in asked if body]
        assert turns and all(t == [{"axis": "x", "degrees": 180}] for t in turns), turns
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    def test_the_kmeans_set_chosen_after_the_decode_shows_its_own_volumes(
        self, traj, dashboard_experiment, as_shown
    ):
        """(Once their render was done, the decoded PC1 traversal was rendered again
        from its cache onto their positions: PC1·1 to PC1·5 were shown.)
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        traj.decode()
        traj.toggle_particle_set("kmeans")
        traj.decode_all()
        assert named(traj.shown_volumes()) == as_shown(centres)

    @pytest.mark.parametrize("away", ["the k-means set", "PC1·5 off"])
    def test_the_pc1_set_chosen_again_is_turned_by_rotate(self, traj, away):
        """PC1 decoded, then the k-means set rendered or PC1·5 taken off, then the PC1
        set again and what it owes decoded: Rotate asks for the turn, and the viewer
        comes to rest.
        """
        traj.decode()

        if away == "the k-means set":
            traj.toggle_particle_set("kmeans")
            traj.decode_all()
        else:
            traj.show_individual_volumes()
            traj.toggle_volume("PC1·5")

        traj.toggle_particle_set("pc1")
        traj.decode_all()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turns = [body.get("view_turns") for body in asked if body]
        assert turns and all(t == [{"axis": "x", "degrees": 180}] for t in turns), turns
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.parametrize("reordered_by", [None, "Reverse", "the exact order"])
    @pytest.mark.parametrize("other", ["kmeans", "pc2"])
    def test_the_pc1_set_chosen_again_takes_its_decode_back(
        self, traj, other, reordered_by
    ):
        """The traversal decoded (and reversed, or put in the exact visit order),
        another set chosen, then PC1 again: nothing is owed, its decoded volumes are
        shown again in the set's order, and the slice viewer loads them from the cache;
        nothing is decoded again.
        """
        traj.decode()
        decoded = [volume.get("z") for volume in traj.shown_volumes()]

        if reordered_by == "Reverse":
            traj.reverse()
        elif reordered_by == "the exact order":
            traj.choose_visit_order("exact")

        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.toggle_particle_set(other)
        traj.toggle_particle_set("pc1")
        assert traj.state("decode", "ready") == {
            "decode": "Decode and render volumes",
            "ready": [True] * 10,
        }
        assert [volume.get("z") for volume in traj.shown_volumes()] == decoded
        traj.choose_viewer("slice")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        assert {
            "cards": sum(card is not None for card in traj.slice_cards()),
            "asked": [sorted(body) for body in asked],
        } == {
            "cards": 10,
            "asked": [["render_backend", "volume_cache_id", "volumes_from_cache"]],
        }

    def test_of_two_decodes_put_aside_the_last_comes_back(self, traj):
        """The traversal decoded, the PC2 set, Reset and a decode again, the PC2 set
        again, then the slice viewer and PC1: the slice viewer loads the decode put aside
        last, the one the server keeps longest (it lets the oldest go first). The journey
        relies on Reset decoding the traversal again for its second decode: Reset does
        not take back the decode put aside, a known cost. Should Reset take it back, this
        is a test to adjust, not a regression.
        """
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.decode()
        traj.toggle_particle_set("pc2")
        traj.reset()
        traj.decode_all()
        made = [body["volume_cache_id"] for body in asked if "volume_cache_id" in body]
        traj.toggle_particle_set("pc2")
        traj.choose_viewer("slice")
        del asked[:]
        traj.toggle_particle_set("pc1")
        assert traj.comes_to(AT_REST), traj.state("viewer_message")
        loaded = [
            body["volume_cache_id"] for body in asked if "volume_cache_id" in body
        ]
        assert {"decodes": len(set(made)), "loaded": loaded} == {
            "decodes": 2,
            "loaded": made[-1:],
        }

    @pytest.mark.parametrize("asked_by", ["rotate", "the slice viewer"])
    def test_a_decode_taken_back_whose_cache_is_gone_is_owed_again(
        self, traj, monkeypatch, browser_problems, asked_by
    ):
        """The traversal decoded, the k-means set, the server's cache of the decode gone
        (it keeps one for 2 h, 32 at most), then PC1 again: its own images, until the
        page asks the server for them (Rotate X, or the slice viewer). Then the failure
        is named and all ten are owed, with Decode/Render free; so they stay after the
        PC2 set and PC1 again, in ChimeraX too, and a decode brings them back.
        """
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_volumes")

        def owed() -> dict:
            state = traj.state("decode", "ready", "enabled")

            return {**state, "enabled": controls(state, ["decode"])}

        owing = {
            "decode": "Decode and render 10 volumes",
            "ready": [False] * 10,
            "enabled": {"decode": True},
        }
        traj.decode()
        decoded = [volume.get("z") for volume in traj.shown_volumes()]
        traj.toggle_particle_set("kmeans")
        monkeypatch.setattr(particle_explorer._mrc_cache, "_ttl_s", 0.0)  # gone
        traj.toggle_particle_set("pc1")
        assert traj.state("ready")["ready"] == [True] * 10
        assert [volume.get("z") for volume in traj.shown_volumes()] == decoded

        if asked_by == "rotate":
            traj.rotate_view("x")
        else:
            traj.choose_viewer("slice")

        asked = {**owed(), **traj.state("error_line")}
        traj.toggle_particle_set("pc2")
        traj.toggle_particle_set("pc1")

        if asked_by != "rotate":
            traj.choose_viewer("chimerax")

        assert {"asked": asked, "again": owed()} == {
            "asked": {**owing, "error_line": "Unknown or expired volume cache id."},
            "again": owing,
        }
        monkeypatch.setattr(particle_explorer._mrc_cache, "_ttl_s", 7200.0)
        traj.decode_all()
        assert [volume.get("z") for volume in traj.shown_volumes()] == decoded

    def test_the_decode_taken_back_is_not_shown_beside_a_failure_of_another_path(
        self, traj, monkeypatch, browser_problems
    ):
        """The traversal decoded, the k-means set with six particles typed beside it,
        whose decode fails (the GPU out of memory), the six taken off, then PC1 again:
        the traversal's decode comes back, and the failure of the path the set replaced
        is no longer named. (It stayed on the error line.)
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        failure = "Decoding failed: the GPU is out of memory"

        def out_of_memory(*args, **kwargs):
            raise RuntimeError(failure)

        traj.decode()
        traj.toggle_particle_set("kmeans")
        traj.type_anchors(SIX)
        monkeypatch.setattr(
            particle_explorer, "_decode_z_values_to_vol_paths", out_of_memory
        )
        traj.decode()
        assert traj.state("error_line") == {"error_line": failure}

        monkeypatch.undo()
        traj.toggle_particle_set("custom")
        traj.toggle_particle_set("pc1")
        assert traj.state("decode", "ready", "error_line") == {
            "decode": "Decode and render volumes",
            "ready": [True] * 10,
            "error_line": "",
        }

    def test_the_pc1_set_chosen_during_the_kmeans_render_takes_its_decode_back(
        self, traj
    ):
        """The traversal decoded, the k-means set, its Render, and PC1 chosen again
        before that render is drawn: the render is dropped without a word, and PC1's
        decode is drawn from the cache, with nothing decoded again.
        """
        traj.decode()
        decoded = [volume.get("z") for volume in traj.shown_volumes()]
        traj.toggle_particle_set("kmeans")
        with HeldReplies(traj.page, _CATALOG_RENDER) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.toggle_particle_set("pc1")
            traj.wait_state("s.ticks === 10")

        traj.settle()
        dropped = traj.state("error_line", "busy")
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.decode_all()
        assert {
            **dropped,
            "shown": [volume.get("z") for volume in traj.shown_volumes()],
            "decodes": [
                body for body in asked if body and "volume_cache_id" not in body
            ],
        } == {"error_line": "", "busy": [], "shown": decoded, "decodes": []}

    def test_kmeans_volumes_picked_after_the_pc1_set_show_their_own(
        self, traj, dashboard_experiment, as_shown
    ):
        """PC1 decoded and its set taken off, then K1 and K2 picked one at a time, then
        the k-means set: each shows its own volumes. (The decode stayed: the render of
        the picks drew it onto them by position, and those images, filed under their
        ids, came back with the k-means set.)
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        traj.decode()
        traj.toggle_particle_set("pc1")
        traj.show_individual_volumes()
        traj.toggle_volume("K1")
        traj.toggle_volume("K2")
        traj.decode_all()
        picked = named(traj.shown_volumes())
        traj.toggle_particle_set("kmeans")
        traj.decode_all()
        assert {"picked": picked, "set": named(traj.shown_volumes())} == {
            "picked": as_shown(centres[:2]),
            "set": as_shown(centres),
        }

    @pytest.mark.parametrize(
        "decoded", [False, True], ids=["nothing decoded", "PC1 decoded first"]
    )
    def test_a_kmeans_volume_and_a_pc1_volume_picked_are_both_shown(
        self, traj, dashboard_experiment, as_shown, decoded
    ):
        """The PC1 set taken off, then K1 and PC1·1 picked: K1 shows its volume, and
        PC1·1 is decoded at its listed vector. (Decode rendered K1 only, PC1·1 stayed
        owed: a selection was decoded only when none of its volumes had a file. With PC1
        decoded first, the two showed the decoded PC1·1 and PC1·2.)
        """
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]

        if decoded:
            traj.decode()

        traj.toggle_particle_set("pc1")
        traj.show_individual_volumes()
        traj.toggle_volume("K1")
        traj.toggle_volume("PC1·1")
        traj.decode_all()
        state = traj.state("positions", "list_z")
        shown = traj.shown_volumes()
        assert state["positions"] == ["Kmeans vol1", "PC1 vol1"]
        assert named(shown[:1]) == as_shown(centres[:1]) and "z" in shown[1], shown
        np.testing.assert_allclose(shown[1]["z"], state["list_z"][1], atol=2e-3)

    @pytest.mark.parametrize(
        "pc1_off", [False, True], ids=["its path kept", "PC1 taken off first"]
    )
    def test_the_traversal_after_a_decoded_line_is_decoded_at_its_vectors(
        self, traj, pc1_off
    ):
        """The direct tab's line decoded, then the waypoint tab again: the traversal owes
        all ten volumes, and they are decoded at the listed vectors. (It took the line's
        volumes, by their ids at its ends and by position between them. All ten looked
        decoded; once PC1 had been taken off, Decode only drew the line's cache again
        and six stayed owed.)
        """
        if pc1_off:
            traj.toggle_particle_set("pc1")

        traj.choose_tab("direct")
        traj.decode_all()
        traj.choose_tab("waypoint")
        # With PC1 taken off there is no path to bring back: the page builds the PC1
        # path on a timer after the return, and with no request before it, the wait
        # for rest after the click can end before the path is there.
        traj.wait_ready()
        offered = traj.state("decode", "ready")
        traj.decode_all()
        listed = traj.state("list_z")["list_z"]
        decoded = [volume.get("z") for volume in traj.shown_volumes()]
        assert offered == {
            "decode": "Decode and render 10 volumes",
            "ready": [False] * 10,
        }
        assert None not in decoded, decoded
        np.testing.assert_allclose(decoded, listed, atol=2e-3)

    def test_a_set_chosen_while_the_decode_loads_from_the_cache_shows_its_own(
        self, traj, pc2_volumes
    ):
        """The traversal decoded in the slice viewer, and the PC2 set chosen while the
        decoded volumes load from the cache. (The load, come back, put the PC1 decode
        under PC2's positions, all ready with nothing owed, and ChimeraX drew it there.)
        """
        assert a_set_chosen_while_the_decode_loads(traj, "pc2") == {
            "decode": "Decode and render volumes",
            "ready": [True] * 10,
            "error_line": "",
            "shown": pc2_volumes,
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the PC1 traversal decoded, then the direct tab, at once or again after "
        "its slice viewer and a return here: the line shows the traversal's decoded "
        "volumes as its own, all ready with none owed, so its positions show other "
        "vectors than those listed there.",
    )
    @pytest.mark.parametrize(
        "visit", ["at once", "after the slice viewer and a return"]
    )
    def test_the_direct_line_after_the_decode_shows_its_own_volumes(self, traj, visit):
        traj.decode()
        traj.choose_tab("direct")

        if visit != "at once":
            traj.choose_viewer("slice")
            traj.choose_tab("waypoint")
            traj.choose_tab("direct")
            traj.choose_viewer("chimerax")

        traj.decode_all()
        assert traj.state("ready", "decode") == {
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }
        listed = traj.state("list_z")["list_z"]
        drawn = [volume.get("z") for volume in traj.shown_volumes()]
        assert None not in drawn, drawn
        apart = np.abs(np.asarray(drawn) - np.asarray(listed)).max(axis=1)
        assert np.allclose(drawn, listed, atol=2e-3), apart.round(3).tolist()

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the k-means set chosen before the PC1 decode, or its render, was "
        "answered: the late reply brings the decoded PC1 traversal back, and it is "
        "drawn at the five k-means positions (a late decode also lists its ten rows).",
    )
    @pytest.mark.parametrize("answered_late", ["decode", "render"])
    def test_the_kmeans_set_chosen_during_the_decode_shows_its_own_volumes(
        self, traj, dashboard_experiment, as_shown, answered_late
    ):
        """The late reply is dropped, not reported: no 'Volume decode failed.'"""
        markers = discover_analyze_volume_markers(dashboard_experiment)
        centres = [int(m["plot_row"]) for m in markers if m["kind"] == "kmeans"]
        late = {
            "decode": lambda r: not _body(r).get("chimerax_rerender_only"),
            "render": lambda r: bool(_body(r).get("chimerax_rerender_only")),
        }[answered_late]
        with HeldReplies(traj.page, _VOLUMES, _first(late)) as held:
            with traj.overlapping():
                traj.decode()
                held.wait_for(1)
                traj.toggle_particle_set("kmeans")

        traj.settle()
        traj.decode_all()
        assert {
            "shown": named(traj.shown_volumes()),
            **traj.state("list_ids", "error_line"),
        } == {
            "shown": as_shown(centres),
            "list_ids": [f"#{row}" for row in centres],
            "error_line": "",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the PC1 traversal decoded, then the direct tab: its line shows the "
        "decoded images as ready, but their decode stayed with the waypoint tab, so "
        "Rotate asks for nothing and 're-rendering…' stays.",
    )
    def test_the_direct_line_after_the_decode_is_turned_by_rotate(self, traj):
        traj.decode()
        traj.choose_tab("direct")
        traj.decode_all()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turns = [body.get("view_turns") for body in asked if body]
        assert turns and all(t == [{"axis": "x", "degrees": 180}] for t in turns), turns
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the PC1 traversal decoded and reversed, then Rotate X, or a visit to the "
        "direct tab and back: the list and the slider stay reversed, all ready with "
        "nothing owed, but the images come back in the order of the decode, so the "
        "position listed as PC1·10 shows the volume decoded for PC1·1, and so on (a "
        "Reverse back shows each its own again).",
    )
    @pytest.mark.parametrize("then", ["Rotate X", "a visit to the direct tab"])
    def test_the_traversal_decoded_and_reversed_shows_each_points_volume(
        self, traj, then
    ):
        traj.decode()
        traj.reverse()

        if then == "Rotate X":
            traj.rotate_view("x")
        else:
            traj.choose_tab("direct")
            traj.choose_tab("waypoint")

        listed = traj.state("list_z")["list_z"]
        decoded_at = []
        for volume in traj.clicked_volumes():
            gaps = np.abs(np.subtract(listed, volume.get("z", np.nan))).max(axis=1)
            decoded_at.append([int(k) + 1 for k in np.flatnonzero(gaps < 2e-3)])

        assert {**traj.state("ready", "decode"), "decoded at": decoded_at} == {
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
            "decoded at": [[k] for k in range(1, 11)],
        }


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

    @pytest.mark.parametrize("first", ["reverse", "render"])
    def test_a_reversed_path_is_rendered_in_its_order(self, traj, pc1_volumes, first):
        """Reverse before or after Render: positions, list and images follow the path,
        and nothing is left to render. Reverse turned the path but not the particle set:
        Render was then refused ("Could not start ChimeraX rendering for the selected
        volumes."), or after Render the button offered all ten again.
        """
        if first == "reverse":
            traj.reverse()
            traj.decode()
        else:
            traj.decode()
            traj.reverse()

        state = traj.state("positions", "list_ids", "decode", "enabled")
        assert state.pop("enabled")["decode"] is False
        assert state == {
            "positions": [f"PC1 vol{i}" for i in range(10, 0, -1)],
            "list_ids": PC1[::-1],
            "decode": "Decode and render volumes",
        }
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

    @pytest.mark.parametrize(
        "reordered, visited",
        [
            ([], SIX),
            (["reverse"], SIX[::-1]),
            (["heuristic"], VISITED["heuristic"]),
            (["exact"], VISITED["exact"]),
            (["heuristic", "preserve"], SIX),
        ],
        ids=["as typed", "reversed", "Inexact", "Exact", "Original order again"],
    )
    def test_the_files_a_path_is_saved_to_and_read_from(
        self, traj_on_own_run, own_run, dashboard_experiment, reordered, visited
    ):
        """The list of latent vectors saved through the file browser and into the run's
        folder, the decoded volumes saved to a folder, anchors read from a file: each as
        on the page. The file dialogs open in the run's ``analyze.N`` folder; every file
        is in a folder below it or beside it, in the run that is this test's own. After a
        Reverse or a visit order, volume file i is the path's point i as the list shows
        it, like line i of the saved list. (The volume files followed the decode.)
        """
        from cryodrgn.mrcfile import parse_mrc

        traj = traj_on_own_run
        paths = Path(own_run, f"analyze.{dashboard_experiment.epoch}", "paths")
        paths.mkdir()
        (paths / "anchors.txt").write_text("\n".join(str(row) for row in FIVE))
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.decode()
        for change in reordered:
            if change == "reverse":
                traj.reverse()
            else:
                traj.choose_visit_order(change)

        traj.save_list_as("paths", "my-path")
        saved = np.loadtxt(paths / "my-path.txt")
        assert np.allclose(saved, dashboard_experiment.z[visited], atol=1e-6)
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
        assert [int(row) for row in in_files] == visited  # the stand-in writes the row

        traj.import_anchors("paths/anchors.txt")
        assert traj.state("list_ids", "dialogs", "error_line") == {
            "list_ids": [f"#{row}" for row in FIVE],
            "dialogs": [],
            "error_line": "",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "Direct tab, the line from PC1·1 to PC1·10 decoded: the button offers 'Save "
            "10 volumes', the page then says 'Saved 8 volumes to <folder>', and "
            "trajectory_volume_001 to _008 are the eight decoded points between the "
            "ends, z-path lines 2 to 9. The PC1 volumes at the ends are not written, and "
            "file i holds line i + 1. How the files of a path whose ends are catalog "
            "volumes should be named is still to be decided."
        ),
    )
    def test_each_volume_file_of_the_decoded_line_is_its_z_path_line(
        self, traj_on_own_run, own_run, pc1_volumes
    ):
        """Every file saved holds the volume of the line of z-path.txt its number names:
        an end by its PC1 volume, a point between by its latent vector.
        """
        from cryodrgn.mrcfile import parse_mrc

        traj = traj_on_own_run
        traj.choose_tab("direct")
        traj.decode_all()
        traj.save_list_to_run()
        lines = np.loadtxt(Path(own_run, "z-path.txt"))
        ends = {pc1_volumes[0]: 1, pc1_volumes[-1]: len(lines)}
        traj.save_volumes(str(Path(own_run, "volumes")))
        held = {}
        for file in sorted(Path(own_run, "volumes").iterdir()):
            if catalog_identity(str(file)) in ends:
                held[file.name] = ends[catalog_identity(str(file))]
                continue

            # The stand-in writes the latent vector after the row.
            z = np.asarray(parse_mrc(str(file))[0]).reshape(-1)[2 : 2 + traj.zdim]
            gaps = np.abs(lines - z).max(axis=1)
            held[file.name] = int(np.argmin(gaps)) + 1 if gaps.min() < 2e-3 else None

        assert held and held == {name: int(name[-7:-4]) for name in held}

    def test_a_decode_the_server_has_not_begun_is_not_said_to_be_complete(self, traj):
        """The server knows a decode only from when it begins it, after computing the path
        (a graph traversal through a million particles takes about 0.2 s per waypoint),
        until it is over. Before that the page's progress requests are answered that no
        such job is known, which the viewer took for "100% complete".
        """
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        with HeldReplies(traj.page, _VOLUMES) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            for _ in range(2):  # two answers, so the page has read the first
                with traj.page.expect_response(
                    lambda r: "/api/trajectory_volumes_decode_progress" in r.url
                ):
                    pass
            said = traj.state("viewer_message")
        traj.settle()
        assert said == {"viewer_message": "Decoding 6 volumes…"}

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

    @pytest.mark.parametrize(
        "take_away", ["reset", "another particle set", "the set taken off"]
    )
    def test_reset_takes_back_the_controls_that_need_images(self, traj, take_away):
        """Reset, PC2 (not rendered yet) chosen instead of PC1, or PC1 taken off: the
        images are gone, and the controls that need them must go with them.
        """
        traj.decode()

        if take_away == "reset":
            traj.reset()
        else:
            traj.toggle_particle_set(
                "pc1" if take_away == "the set taken off" else "pc2"
            )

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

    def test_reset_view_undoes_an_orbit_of_the_3d_viewer(self, traj):
        self.in_3d(traj)
        first = traj.viewer_picture()
        traj.orbit()
        orbited = traj.viewer_picture(after=first)
        traj.press("#btn-vslice-reset-view")
        assert differs(traj.viewer_picture(), first) < differs(orbited, first)

    @pytest.mark.parametrize("orbited", [False, True])
    def test_back_from_a_chimerax_viewer_without_images_the_volume_is_as_it_was_left(
        self, traj, orbited
    ):
        """The 3-D viewer shows the volume as it was left, an orbit turns it and Reset
        view brings back the first view. It used to put the camera at a corner of the
        volume (a nearly empty picture) and keep it there through both.
        """
        self.in_3d(traj)
        first = left = traj.viewer_picture()

        if orbited:
            traj.orbit()
            left = traj.viewer_picture(after=first)

        with HeldReplies(traj.page, _CATALOG_RENDER), traj.overlapping():
            traj.choose_viewer("chimerax")
            traj.wait_state("s.viewer === 'chimerax'")
            traj.choose_viewer("vtk")
            traj.wait_state("s.viewer === 'vtk' && s.showing === '3d'")
            back = traj.viewer_picture()
            traj.orbit()
            turned = traj.viewer_picture()
            traj.press("#btn-vslice-reset-view")
            reset = traj.viewer_picture()
        turn = differs(turned, back)
        assert differs(back, left) < turn / 2
        assert differs(reset, first) < differs(turned, first)


class TestThePanelShowsTheChosenViewer:
    """At rest, the viewer panel is the one whose button is selected, and it does not
    say that something is still being decoded or rendered.
    """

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

    def test_after_the_slice_viewer_typed_waypoints_and_a_decode(self, traj):
        traj.choose_viewer("slice")
        traj.choose_viewer("chimerax")
        traj.type_anchors(SIX)
        traj.decode()
        self.at_rest(traj)

    def test_after_anchors_typed_in_the_slice_viewer_of_the_direct_tab(self, traj):
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        self.at_rest(traj)

    def test_after_a_colour_change_rendered_the_volumes_again(self, traj):
        traj.decode()
        traj.choose_colour("labels")
        self.at_rest(traj)

    def test_the_reversed_opening_path_can_be_rendered(self, traj):
        traj.reverse()
        traj.decode()
        assert traj.comes_to("s.showing === 'image' && !s.error_line"), traj.state(
            "showing", "error_line"
        )

    @pytest.mark.parametrize("rendered", [False, True], ids=["unrendered", "rendered"])
    def test_typed_waypoints_leave_the_slice_viewer_chosen(self, traj, rendered):
        """They used to bring the ChimeraX viewer back."""
        if rendered:
            traj.decode()

        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        self.at_rest(traj)
        assert traj.state("viewer") == {"viewer": "slice"}

    @pytest.mark.parametrize(
        "rendered, viewers, in_direct_tab",
        [
            (True, ["slice"], None),
            (False, ["slice", "chimerax"], None),
            (False, [], "slice"),
            (False, ["slice"], "chimerax"),
        ],
        ids=[
            "images",
            "volumes",
            "chosen_in_the_direct_tab",
            "changed_in_the_direct_tab",
        ],
    )
    def test_the_tabs_leave_the_viewer_chosen(
        self, traj, rendered, viewers, in_direct_tab
    ):
        """They used to choose by what was there: ChimeraX for images, the 3-D viewer
        for volumes; back in the waypoint tab, the viewer that tab was left with. A
        slice viewer kept there shows every volume.
        """
        if rendered:
            traj.decode()

        for viewer in viewers:
            traj.choose_viewer(viewer)
        chosen = viewers[-1] if viewers else "chimerax"
        traj.choose_tab("direct")
        self.at_rest(traj)
        assert traj.state("viewer") == {"viewer": chosen}

        if in_direct_tab:
            traj.choose_viewer(in_direct_tab)
            chosen = in_direct_tab

        traj.choose_tab("waypoint")
        self.at_rest(traj)
        assert traj.state("viewer", "ready") == {
            "viewer": chosen,
            "ready": [rendered or chosen != "chimerax"] * 10,
        }

    @pytest.mark.parametrize("change", ["reset", "pc2"])
    @pytest.mark.parametrize("viewer", ["slice", "vtk"])
    def test_a_viewer_kept_through_a_new_path_shows_its_volumes(
        self, traj, viewer, change
    ):
        """Waypoint tab: Reset, or another particle set, used to turn the slice viewer
        into ChimeraX, and left the 3-D viewer empty, offering to decode volume files.
        """
        traj.choose_viewer(viewer)

        if change == "reset":
            traj.reset()
        else:
            traj.toggle_particle_set("pc2")

        self.at_rest(traj)
        assert traj.state("viewer", "ready", "decode") == {
            "viewer": viewer,
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }

    @pytest.mark.parametrize("chosen", ["before_the_decode", "after_it"])
    @pytest.mark.parametrize("viewer", ["slice", "vtk"])
    def test_a_viewer_kept_through_a_reset_of_decoded_waypoints(
        self, traj, viewer, chosen
    ):
        """Waypoint tab: waypoints decoded (and rendered, with ChimeraX still chosen),
        then Reset. The decode stayed with the default path: the viewer was left empty,
        offering to decode volume files, or the old path's images came back from the heap
        and selected ChimeraX. Typed again, the waypoints brought their images back and
        selected ChimeraX the same way.
        """
        if chosen == "before_the_decode":
            traj.choose_viewer(viewer)

        traj.type_anchors(SIX)
        traj.decode()

        if chosen == "after_it":
            traj.choose_viewer(viewer)

        traj.reset()
        self.at_rest(traj)
        assert traj.state("viewer", "ready", "decode") == {
            "viewer": viewer,
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }
        traj.type_anchors(SIX)
        self.at_rest(traj)
        assert traj.state("viewer") == {"viewer": viewer}

    @pytest.mark.parametrize(
        "late",
        [
            "load_from_the_cache",
            pytest.param(
                "decode",
                marks=pytest.mark.xfail(
                    strict=True,
                    raises=AssertionError,
                    reason="a decode still running at Reset is applied to the PC1 path "
                    "when its reply comes: 2 of the 10 positions look ready, 8 are "
                    "offered.",
                ),
            ),
        ],
    )
    def test_a_slice_viewer_kept_through_a_reset_before_the_volumes_came(
        self, traj, late
    ):
        """Waypoint tab, slice viewer, waypoints typed, Decode, then Reset before their
        volumes came: the slice viewer stays, with the ten PC1 volumes ready. (With the
        decode's reply late, the page came to rest with the ChimeraX button selected
        over another viewer's panel.)
        """
        held_reply = {
            "load_from_the_cache": lambda r: bool(_body(r).get("volumes_from_cache")),
            "decode": lambda r: bool(_body(r).get("decode_job_id")),
        }[late]
        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        with HeldReplies(traj.page, _VOLUMES, held_reply) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.reset()
            traj.wait_state("s.ticks === 10")
        traj.settle()
        self.at_rest(traj)
        assert traj.state("viewer", "ready", "decode") == {
            "viewer": "slice",
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }

    @pytest.mark.parametrize("how", ["reset", "remove indices"])
    def test_the_line_back_during_a_rotation_leaves_the_page_at_rest(self, traj, how):
        """Direct tab, typed anchors decoded, Rotate X, then Reset or Remove indices
        before the turn is drawn: the line comes back, and the page comes to rest and
        decodes it. (The turn's reply, stale once the line was drawn anew, left
        'Rendering…' up and Decode/Render busy for good.)
        """
        a_turn = lambda r: bool(_body(r).get("chimerax_rerender_only"))  # noqa: E731
        traj.choose_tab("direct")
        line = traj.state("positions", "list_ids")
        traj.type_anchors(SIX)
        traj.decode_all()
        with HeldReplies(traj.page, _VOLUMES, a_turn) as held, traj.overlapping():
            traj.rotate_view("x")
            held.wait_for(1)
            if how == "reset":
                traj.reset()
            else:
                traj.remove_indices()

            traj.wait_state("s.path_points === 10")

        traj.settle()
        self.at_rest(traj)
        assert traj.state("positions", "list_ids", "busy") == {**line, "busy": []}
        traj.decode_all()
        assert traj.state("ready", "busy") == {"ready": [True] * 10, "busy": []}

    @pytest.mark.parametrize(
        "again", ["the viewer chosen again", "the level moved first"]
    )
    @pytest.mark.parametrize("path", ["the line", "typed"])
    def test_a_turn_drawn_again_before_its_reply_keeps_it(self, traj, path, again):
        """Direct tab, decoded; Rotate X, and the turn drawn a second time before the
        first drawing's reply: the slice viewer and ChimeraX again while it is drawn, or
        the level moved just before the press (its redraw starts 400 ms later). The
        first reply comes first: the page renders on until the second drawing is in,
        and Rotate Y then turns on from the turn about X.
        """
        a_turn = lambda r: bool(_body(r).get("chimerax_rerender_only"))  # noqa: E731
        traj.choose_tab("direct")

        if path == "typed":
            traj.type_anchors(SIX)

        traj.decode_all()
        with HeldReplies(traj.page, _VOLUMES, a_turn) as held, traj.overlapping():
            if again == "the level moved first":
                traj.move_slider("#vslice-iso-level", -1)
                traj.rotate_view("x")
            else:
                traj.rotate_view("x")
                held.wait_for(1)
                traj.choose_viewer("slice")
                traj.wait_state("s.panel === 'slice' && s.viewer_message === ''")
                traj.choose_viewer("chimerax")

            held.wait_for(2)
            held.release(0)
            held.requests[0].response().finished()
            at_rest_too_soon = traj.comes_to(AT_REST, patience_ms=1500)
            held.release(1)

        traj.settle()
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.rotate_view("y")
        assert {
            "at rest before the second is drawn": at_rest_too_soon,
            "turns": [
                body.get("view_turns")
                for body in asked
                if body.get("chimerax_rerender_only")
            ],
        } == {
            "at rest before the second is drawn": False,
            "turns": [[{"axis": "y", "degrees": 180}, {"axis": "x", "degrees": 180}]],
        }

    @pytest.mark.parametrize("path", ["the line", "typed"])
    def test_a_view_matrix_drawn_again_before_its_reply_keeps_it(self, traj, path):
        """Direct tab, decoded and turned about Y; a view matrix applied, and while it is
        drawn the slice viewer and ChimeraX again, which draws it a second time. The
        first reply comes first: the page renders on until the second drawing is in, and
        the matrix stays the view, so coming back to ChimeraX from another viewer later
        draws nothing again. (Coming back drew every image again after any view matrix
        applied, also without a second drawing.)
        """
        a_redraw = lambda r: bool(_body(r).get("chimerax_rerender_only"))  # noqa: E731
        traj.choose_tab("direct")

        if path == "typed":
            traj.type_anchors(SIX)

        traj.decode_all()
        traj.rotate_view("y")
        with HeldReplies(traj.page, _VOLUMES, a_redraw) as held, traj.overlapping():
            traj.apply_view_matrix("camera 1,0,0,0,0,-1,0,0,0,0,-1,-40")
            held.wait_for(1)
            traj.choose_viewer("slice")
            traj.wait_state("s.panel === 'slice' && s.viewer_message === ''")
            traj.choose_viewer("chimerax")
            held.wait_for(2)
            held.release(0)
            held.requests[0].response().finished()
            at_rest_too_soon = traj.comes_to(AT_REST, patience_ms=1500)
            held.release(1)

        traj.settle()
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.choose_viewer("slice")
        traj.choose_viewer("chimerax")
        assert {
            "at rest before the second is drawn": at_rest_too_soon,
            "drawn again": [
                body.get("view_turns")
                for body in asked
                if body.get("chimerax_rerender_only")
            ],
        } == {"at rest before the second is drawn": False, "drawn again": []}

    @pytest.mark.parametrize("viewer", ["slice", "vtk"])
    @pytest.mark.parametrize("path", ["typed", "rendered"])
    def test_a_viewer_chosen_during_decode_and_render_stays(self, traj, path, viewer):
        """Direct tab, Decode and render pressed with ChimeraX, the other viewer chosen
        during the decode. Its end selected ChimeraX again: the render, and for a path
        with images already the decode itself. The volumes loaded for the viewer chosen
        were then shown under the ChimeraX button. Without the fix the typed variants
        meet this only some of the time (the load from the cache races the render's
        0 ms timer); the rendered ones every time.
        """
        a_decode = lambda r: bool(_body(r).get("decode_job_id"))  # noqa: E731
        traj.choose_tab("direct")

        if path == "typed":
            traj.type_anchors(SIX)
        else:
            traj.decode()
            traj.choose_points(12)  # two points more, without volumes

        with HeldReplies(traj.page, _VOLUMES, a_decode) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.choose_viewer(viewer)
            traj.wait_state(f"s.viewer === '{viewer}'")
        traj.settle()
        self.at_rest(traj)
        assert traj.state("viewer") == {"viewer": viewer}

    def test_the_3d_viewer_chosen_while_an_end_volume_loads_stays(self, traj):
        """Direct tab: the slice viewer chosen, then the 3-D viewer while the last end
        volume is still on its way. That volume used to select the slice viewer again.
        """
        traj.choose_tab("direct")
        with HeldReplies(traj.page, _CATALOG_VOLUME, _asks_for("pc1:9")) as held:
            with traj.overlapping():
                traj.choose_viewer("slice")
                held.wait_for(1)
                traj.choose_viewer("vtk")
                traj.wait_state("s.viewer === 'vtk'")
        traj.settle()
        self.at_rest(traj)
        assert traj.state("viewer", "ready") == {
            "viewer": "vtk",
            "ready": [True] + [False] * 8 + [True],
        }

    def test_the_3d_viewer_chosen_while_decoded_volumes_load_shows_them(self, traj):
        """Direct tab, slice viewer, Decode: the 3-D viewer chosen while the decoded
        volumes come from the server's cache. They used to be shown in the slice viewer,
        under the 3-D viewer's button.
        """
        from_cache = lambda r: bool(_body(r).get("volumes_from_cache"))  # noqa: E731
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        with HeldReplies(traj.page, _VOLUMES, from_cache) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.choose_viewer("vtk")
            traj.wait_state("s.viewer === 'vtk'")
        traj.settle()
        self.at_rest(traj)
        assert traj.state("viewer", "ready") == {"viewer": "vtk", "ready": [True] * 10}

    def test_the_3d_viewer_chosen_while_catalog_volumes_load_stays(self, traj):
        """Waypoint tab: Decode and render, the slice viewer chosen during the decode (its
        PC1 volumes start loading), the 3-D viewer once the decode is done. The PC1
        volumes used to select the slice viewer again.
        """
        a_decode = lambda r: bool(_body(r).get("decode_job_id"))  # noqa: E731
        traj.type_anchors(SIX)
        with HeldReplies(traj.page, _VOLUMES, a_decode) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            with HeldReplies(traj.page, _CATALOG_VOLUME) as catalog:
                traj.choose_viewer("slice")
                catalog.wait_for(1)
                held.release()
                traj.wait_state("!/^Decoding/.test(s.decode)")
                traj.choose_viewer("vtk")
                traj.wait_state("s.viewer === 'vtk'")
        traj.settle()
        self.at_rest(traj)
        assert traj.state("viewer") == {"viewer": "vtk"}

    def test_the_3d_viewer_chosen_while_catalog_volumes_fail_stays(
        self, traj, browser_problems
    ):
        """As above, with one PC1 volume in and the others failing after the 3-D viewer
        was chosen: the failure selected the slice viewer's button again, over the 3-D
        viewer's panel.
        """
        browser_problems.allow(
            r"HTTP 500 POST /api/volume_viewer/analyze_volumes_batch"
        )
        a_decode = lambda r: bool(_body(r).get("decode_job_id"))  # noqa: E731
        traj.type_anchors(SIX)
        with HeldReplies(traj.page, _VOLUMES, a_decode) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            with HeldReplies(traj.page, _CATALOG_VOLUME) as catalog:
                traj.choose_viewer("slice")
                catalog.wait_for(1)
                asked = len(catalog.requests)
                catalog.release(0)
                catalog.wait_for(asked + 1)  # the volume in: the next one is asked for
                held.release()
                traj.wait_state("!/^Decoding/.test(s.decode)")
                traj.choose_viewer("vtk")
                traj.wait_state("s.viewer === 'vtk'")
                for i, route in enumerate(catalog.routes):
                    if route is not None:
                        catalog.fail(i)
        traj.settle()
        self.at_rest(traj)
        assert traj.state("viewer") == {"viewer": "vtk"}

    @pytest.mark.parametrize(
        "tab, positions",
        [
            pytest.param("waypoint", 16, id="waypoint"),
            pytest.param(
                "direct",
                6,
                id="direct",
                marks=pytest.mark.xfail(
                    strict=True,
                    raises=AssertionError,
                    reason="each viewer chosen during the decode starts another decode "
                    "of the path; the first one's reply, coming first, loses the render "
                    "(no images, 'Render 6 volumes').",
                ),
            ),
        ],
    )
    def test_chimerax_chosen_again_during_decode_and_render_shows_the_images(
        self, traj, tab, positions
    ):
        """Decode and render, the slice viewer chosen during the decode, then ChimeraX
        again: the page ends with every image, nothing left to render. The replies come
        in the order asked. Meanwhile the button names the render only while ChimeraX is
        chosen. (It named the render while the slice viewer was chosen too, and the page
        could end with the ChimeraX button selected over another viewer's panel.)
        """
        a_decode = lambda r: bool(_body(r).get("decode_job_id"))  # noqa: E731

        if tab == "direct":
            traj.choose_tab("direct")

        traj.type_anchors(SIX)
        labels = []
        with HeldReplies(traj.page, _VOLUMES, a_decode) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.choose_viewer("slice")
            traj.wait_state("s.viewer === 'slice'")
            labels.append(traj.state("decode")["decode"])
            traj.choose_viewer("chimerax")
            traj.wait_state("s.viewer === 'chimerax'")
            labels.append(traj.state("decode")["decode"])
            for i, request in enumerate(held.requests):
                held.release(i)
                request.response()

        traj.settle()
        self.at_rest(traj)
        assert {
            "labels": labels,
            **traj.state("viewer", "showing", "ready", "decode"),
        } == {
            "labels": ["Decoding volumes…", "Decoding and rendering…"],
            "viewer": "chimerax",
            "showing": "image",
            "ready": [True] * positions,
            "decode": "Decode and render volumes",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="after a decode the slice viewer loads only the decoded volumes, from the "
        "cache, not the path's catalog volumes, which are files of the run: on the "
        "waypoint tab it shows 6 of 16 and offers to decode the 10 PC1 volumes, on the "
        "direct tab the line's two ends ('Decode and render 2 volumes').",
    )
    @pytest.mark.parametrize(
        "tab, positions", [("waypoint", 16), ("direct", 10)], ids=["waypoint", "direct"]
    )
    def test_the_slice_viewer_chosen_after_a_decode_shows_every_volume(
        self, traj, tab, positions
    ):
        """Six typed particles among the PC1 volumes, or the direct tab's line from PC1·1
        to PC1·10; also once the tabs were changed and changed back.
        """

        def shown() -> dict:
            at_rest = traj.comes_to(AT_REST)

            return {"at_rest": at_rest, **traj.state("viewer", "ready", "decode")}

        every_volume = {
            "at_rest": True,
            "viewer": "slice",
            "ready": [True] * positions,
            "decode": "Decode and render volumes",
        }

        if tab == "waypoint":
            traj.type_anchors(SIX)
        else:
            traj.choose_tab("direct")

        traj.decode()
        traj.choose_viewer("slice")
        assert shown() == every_volume
        traj.choose_tab("direct" if tab == "waypoint" else "waypoint")
        traj.choose_tab(tab)
        assert shown() == every_volume

    def test_after_chimerax_is_chosen_during_a_decode(self, traj):
        """Slice viewer, Decode, ChimeraX chosen during it: once the decode ends, the
        panel is ChimeraX's, with nothing in progress. (ChimeraX's button stayed
        selected over another viewer's panel.)
        """
        a_decode = lambda r: bool(_body(r).get("decode_job_id"))  # noqa: E731
        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        with HeldReplies(traj.page, _VOLUMES, a_decode) as held, traj.overlapping():
            traj.decode()
            held.wait_for(1)
            traj.choose_viewer("chimerax")
            traj.wait_state("s.viewer === 'chimerax'")
        traj.settle()
        self.at_rest(traj)

    def test_anchors_typed_in_the_slice_viewer_of_the_direct_tab_are_all_owed(
        self, traj
    ):
        """Position 1 kept the PC1 volume of the path before and counted as ready, and
        the button offered 5 of the 6.
        """
        traj.choose_tab("direct")
        traj.choose_viewer("slice")
        traj.type_anchors(SIX)
        assert traj.state("ready", "decode") == {
            "ready": [False] * 6,
            "decode": "Decode and render 6 volumes",
        }

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="waypoints decoded in the slice viewer, then the direct tab's line between "
        "their ends decoded there too: the line's end at the typed particle (#84) is "
        "ready from the waypoints' decode, so the line's decode leaves it out, and "
        "ChimeraX chosen then never renders it ('Render 1 volume' stays owed, its tick "
        "not ready). The 3-D viewer does the same.",
    )
    @pytest.mark.parametrize("reverse", [False, True], ids=["as typed", "reversed"])
    def test_a_line_decoded_in_the_slice_viewer_is_rendered_whole_in_chimerax(
        self, traj, pc1_volumes, reverse
    ):
        """Particles typed after the PC1 volumes, the slice viewer chosen and the
        waypoints decoded (and reversed); then the direct tab's line between the path's
        ends, PC1·1 and #84, decoded there too. ChimeraX chosen renders every position
        of the line, and nothing is left owed.
        """
        traj.type_anchors(SIX)
        traj.choose_viewer("slice")
        traj.decode_all()

        if reverse:
            traj.reverse()

        traj.choose_tab("direct")
        traj.decode_all()
        traj.choose_viewer("chimerax")
        traj.decode_all()
        assert traj.state("ready", "decode") == {
            "ready": [True] * (len(PC1) + len(SIX)),
            "decode": "Decode and render volumes",
        }
        shown = traj.shown_volumes()
        ends = [pc1_volumes[0], SIX[-1]]
        assert named([shown[0], shown[-1]]) == (ends[::-1] if reverse else ends)
        decoded_at = [volume.get("z") for volume in shown[1:-1]]
        assert None not in decoded_at, named(shown)
        listed = traj.state("list_z")["list_z"]
        np.testing.assert_allclose(decoded_at, listed[1:-1], atol=2e-3)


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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="every anchor decoded, then Reverse or a visit order: ChimeraX chosen "
        "again after the slice viewer shows at each position the volume of another "
        "point (the images, in the path's order already, are put in place again by "
        "the decode's slot numbers).",
    )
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
        as_shown,
        decoded,
        centre,
        given,
    ):
        """The line, or six typed particles, decoded and rendered; then anchors typed or
        read from a file, one of them the particle of a k-means volume. Decoded, every
        position shows its own volume, the centre's position its catalog volume. (No
        position showed an image, with every tick ready and nothing owed.)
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
        assert named(traj.shown_volumes()) == as_shown(rows)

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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "Direct tab, six points of the line snapped to particles and decoded, then "
            "Reverse: positions 2 to 5 lose their images (the slider skips them), and "
            "the button offers 'Decode and render 4 volumes' for volumes the decode "
            "holds."
        ),
    )
    def test_the_snapped_line_keeps_its_images_through_a_reverse(
        self, traj, pc1_volumes
    ):
        """Keeping the images is not a fix on its own: with positions 2 to 5 ready after
        the Reverse, the decode after a drag of one point is of that point and the ends
        only, and 'Save 6 volumes' writes only the volumes of the last decode.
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the waypoint tab chosen before the line's decode, or its render, was "
        "answered: the late reply puts the line's volumes on the PC1 set, its points "
        "at PC1·2 to PC1·9.",
    )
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="Reverse while the volumes of a path with a point between each two "
        "waypoints are drawn (the first Render, or Rotate X after it): the drawing's "
        "reply puts the slider back in the order from before the Reverse, under the "
        "reversed list, and positions show other points' volumes. After Rotate X "
        "nothing is owed, so they stay; after the first Render 'Decode 2 volumes and "
        "render 3 volumes' is owed, and once it is drawn one position still shows "
        "another point's volume, and two PC1 positions show their points decoded (#-1) "
        "instead of their files. With the k-means set the reply does the same.",
    )
    @pytest.mark.parametrize("drawing", ["render", "turn"], ids=["Render", "Rotate X"])
    def test_a_reverse_while_the_volumes_are_drawn_shows_each_points_volume(
        self, traj, catalog, as_shown, drawing
    ):
        """A point added along the line between each two PC1 volumes, then Reverse while
        the volumes are drawn: by the first Render, or by Rotate X after it. Once what is
        owed is drawn, each position shows the volume of the point the list names there,
        from its file where the run has one (read by clicking each position).
        """
        labels = {c["hash"]: c["label"] for c in catalog}
        volumes = {c["label"]: c["hash"] for c in catalog}

        def own(name: str):
            if name in volumes:
                return volumes[name]

            return as_shown([int(name.lstrip("#"))])[0]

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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the Other set taken off keeps the typed particles' decode at their "
        "positions: other particles typed there read it as theirs ('Render 5 "
        "volumes', then the first ones' volumes shown).",
    )
    def test_particles_typed_after_the_other_set_is_taken_off_show_their_own_volumes(
        self, traj, pc1_volumes
    ):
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="the k-means set chosen once PC1 and the typed particles were decoded: "
        "after its render the decode is rendered again at the typed particles' old "
        "positions, and the slider grows to 15 positions for the 11 points of the "
        "path.",
    )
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
        (on that visit, or on a second one), and PC1 taken off and chosen again. The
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

    @pytest.mark.parametrize("decoded_there", ["its line", "particles typed there"])
    def test_particles_typed_alone_are_turned_after_a_decode_in_the_direct_tab(
        self, traj, decoded_there
    ):
        """PC1 taken off, the six typed and decoded, the direct tab with a decode of its
        own, back (the page brings PC1 back beside the six) and what is owed decoded:
        Rotate turns the six too.
        """
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.choose_tab("direct")

        if decoded_there == "particles typed there":
            traj.type_anchors([3, 7, 11])

        traj.decode_all()
        traj.choose_tab("waypoint")
        traj.decode_all()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turned = [body for body in asked if body.get("view_turns")]
        assert {
            "all turned": len(turned) == len([body for body in asked if body]),
            "decoded": any(body.get("chimerax_rerender_only") for body in turned),
        } == {"all turned": True, "decoded": True}
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="PC1 taken off, the six typed and decoded, then the direct tab with no "
        "decode of its own left (nothing done there, the k-means set chosen, or its "
        "line decoded and a point of it dragged): back here the six look ready with "
        "nothing owed, but their decode is not given back, and Rotate turns the "
        "catalog volumes only.",
    )
    @pytest.mark.parametrize(
        "there", ["nothing done", "the k-means set chosen", "a decoded point dragged"]
    )
    def test_particles_typed_alone_are_turned_after_a_visit_to_the_direct_tab(
        self, traj, there
    ):
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.choose_tab("direct")

        if there == "the k-means set chosen":
            traj.toggle_particle_set("kmeans")
        elif there == "a decoded point dragged":
            traj.decode_all()
            traj.drag_path_point(traj.state("path_points")["path_points"] // 2, 25, 15)

        traj.choose_tab("waypoint")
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
        "line_decoded", [False, True], ids=["reset", "decode_reset"]
    )
    def test_particles_typed_alone_again_after_a_reset_in_the_direct_tab_are_turned(
        self, traj, line_decoded
    ):
        """PC1 taken off, the six typed and decoded, a Reset in the direct tab (its line
        decoded first, or not), back (the Reset took the six off), PC1 taken off, the six
        typed again and what they owe decoded: Rotate turns them. (The Reset had dropped
        their images, but the return put them back: they looked ready with nothing owed,
        and Rotate asked for a decode instead of the turn.)
        """
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.choose_tab("direct")

        if line_decoded:
            traj.decode_all()

        traj.reset()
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="a PC1 volume taken off once all was decoded: the decode's cache keeps the "
        "positions it was decoded at, so Rotate draws each typed particle one position "
        "late (#14's position shows #52, #0's shows #14, and so on).",
    )
    def test_a_catalog_volume_taken_off_after_the_decode_keeps_each_volume_in_place(
        self, traj, plot_xy, catalog
    ):
        """PC1·5 taken off once PC1 and the typed particles were decoded, then Rotate:
        each position still shows its own volume.
        """
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.show_individual_volumes()
        traj.toggle_volume("PC1·5")
        traj.rotate_view("x")
        self.agree(traj, plot_xy, catalog)

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="rendered and reversed, then points added along the line: the path is "
        "rebuilt with the typed particles first, three of the new points count as "
        "decoded, so the decode leaves them out and each later press renders the decode "
        "again; 'Render 3 volumes' stays owed and their ticks never become ready.",
    )
    def test_points_added_along_the_line_after_a_reverse_are_all_decoded(self, traj):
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason="after a Reverse, a volume added from the unfolded Particle sets row, or "
        "points added along the line, put the waypoints back in selection order, "
        "PC1·1 first.",
    )
    @pytest.mark.parametrize("added", ["PC2·1", "points along the line"])
    def test_an_addition_after_a_reverse_keeps_it(self, traj, added):
        """The PC1 set alone, reversed, then one volume more or points between the
        waypoints: the PC1 volumes stay in the reversed order, as they do through a
        graph traversal run again.
        """
        traj.reverse()
        assert traj.state("list_ids")["list_ids"] == PC1[::-1]

        if added == "PC2·1":
            traj.show_individual_volumes()
            traj.toggle_volume("PC2·1")
        else:
            traj.add_points("line", 1)

        listed = traj.state("list_ids")["list_ids"]
        assert [name for name in listed if name in PC1] == PC1[::-1], listed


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
    values; the ten volumes suggest ten different levels (0.142 for the first, 0.127 for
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
        screen, and the next drawing brings the changed path's level. (A Reverse or a
        waypoint taken off, in that viewer or in the slice viewer, moved it at once, over
        images still drawn at the level before. Another set hides the slider until it is
        drawn.)
        """
        renders = requests_to(traj, "chimerax_batch")
        traj.choose_viewer("slice")
        traj.settle()
        traj.choose_viewer("chimerax")
        traj.decode()
        drawn, drawn_at = traj.state("level_slider")["level_slider"], renders[-1]
        traj.choose_viewer(viewer)
        self._put_another_volume_first(traj, change)
        traj.choose_viewer("chimerax")
        changed = traj.state("level_slider")["level_slider"]
        self._draw_again(traj, change)
        redrawn = traj.state("level_slider")["level_slider"]
        assert {
            "after the change": changed,
            "moved when drawn": redrawn != drawn,
            "drawn at another level": renders[-1]["iso_level"] != drawn_at["iso_level"],
        } == {
            "after the change": drawn,
            "moved when drawn": True,
            "drawn at another level": True,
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
        "drawing",
        [
            "a volume added",
            "a volume added after a turn failed",
            "a turn on the direct tab",
        ],
    )
    def test_a_drawing_that_leaves_out_the_first_point_sends_the_level_on_screen(
        self, traj, browser_problems, drawing
    ):
        """ChimeraX viewer alone, the path drawn and then reversed. A drawing whose
        request does not begin with the path's first point (a volume added at the end,
        drawn alone; on the direct tab, a turn of the view, which draws the decoded points
        again) is drawn at the level of the images on screen, also after a turn that asked
        for the first point's level failed.
        """
        browser_problems.allow(
            r"HTTP 500 POST /api/volume_viewer/analyze_volumes_chimerax_batch"
        )

        if drawing == "a turn on the direct tab":
            traj.choose_tab("direct")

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

        if drawing == "a turn on the direct tab":
            traj.rotate_view()
        else:
            traj.show_individual_volumes()
            traj.toggle_volume("PC2·1")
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "Direct tab, ChimeraX viewer alone: a turn of the view after a Reverse is "
            "drawn at the old first point's level, not at the new first point's, which "
            "the turn gets when the path was reversed before its decode. The turn asks "
            "for the decode's volumes at the level the page has, and nothing asks for "
            "the new first point's level."
        ),
    )
    def test_on_the_direct_tab_a_turn_after_a_reverse_has_the_new_first_points_level(
        self, traj
    ):
        """On the line, whose ends' levels differ clearly (PC1·1's 0.143, PC1·10's
        0.127). A typed path reaches the same defect, but there the levels to tell apart
        are those of two decoded stand-in volumes, which all suggest nearly the same level
        (rows 52 and 84: 57.537434 and 57.537448): too close to show the defect for sure.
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

    @pytest.mark.xfail(
        strict=True,
        raises=AssertionError,
        reason=(
            "ChimeraX viewer alone, the path drawn and reversed: Rotate X asks for the "
            "level of the new first point, PC1·10 (its first request carries none). "
            "Reversed back while that request is out, the page does not take the level "
            "its reply brings and goes on asking: the turn's other requests carry no "
            "level either, and each is drawn at the level of its own first volume, "
            "while the slider keeps PC1·1's."
        ),
    )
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
        failed = traj.state("error_line", "enabled", "busy", "viewer_message")
        assert (failed["error_line"], failed["busy"], failed["viewer_message"]) == (
            self.KEYWORD,
            [],
            "",
        )
        assert failed["enabled"]["decode"], failed

        monkeypatch.undo()
        traj.decode()
        again = traj.state("showing", "ready")
        assert again == {"showing": "image", "ready": [True] * len(again["ready"])}

    def test_a_failure_is_named_whatever_its_wording(
        self, traj, monkeypatch, browser_problems
    ):
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab("direct")
        self.fail(monkeypatch, "decode", self.PLAIN)
        traj.decode()
        assert traj.comes_to("s.error_line !== ''")

    def test_nothing_is_left_in_progress_after_a_failed_decode(
        self, traj, monkeypatch, browser_problems
    ):
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab("direct")
        self.fail(monkeypatch, "decode", self.KEYWORD)
        traj.decode()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")

    @pytest.mark.parametrize(
        "tab, how",
        [("waypoint", "reset"), ("direct", "reset"), ("direct", "remove indices")],
    )
    def test_a_failed_decode_goes_with_the_path_it_was_of(
        self, traj, monkeypatch, browser_problems, tab, how
    ):
        """The decode of typed particles failed, then Reset or Remove indices brought
        back the path the tab opens with: the failure is no longer named, nor once that
        path is decoded. (In the waypoint tab it stayed, also once the PC1 volumes were
        rendered.)
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab(tab)
        opened = traj.state("list_ids")
        traj.type_anchors(SIX)
        self.fail(monkeypatch, "decode", self.KEYWORD)
        traj.decode()
        assert traj.state("error_line")["error_line"] == self.KEYWORD

        monkeypatch.undo()

        if how == "reset":
            traj.reset()
        else:
            traj.remove_indices()

        replaced = traj.state("error_line", "list_ids")
        traj.decode_all()
        decoded = traj.state("error_line", "ready")
        assert {"replaced": replaced, "decoded": decoded} == {
            "replaced": {"error_line": "", **opened},
            "decoded": {"error_line": "", "ready": [True] * len(decoded["ready"])},
        }

    @pytest.mark.parametrize("viewer", ["slice", "vtk"])
    @pytest.mark.parametrize("when", ["decoded for it", "chosen after a decode"])
    def test_volumes_a_viewer_cannot_load_leave_it_at_rest(
        self, traj, browser_problems, viewer, when
    ):
        """The slice and 3-D viewers load the decoded volumes from the server's cache
        (which forgets them two hours after the decode). When that load fails, the
        viewer chosen is in the panel with nothing in progress, and Decode/Render
        loads them.
        """
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_volumes")
        from_cache = lambda r: bool(_body(r).get("volumes_from_cache"))  # noqa: E731
        traj.choose_tab("direct")

        if when == "decoded for it":
            traj.choose_viewer(viewer)
        else:
            traj.decode()

        with HeldReplies(traj.page, _VOLUMES, from_cache) as held, traj.overlapping():
            if when == "decoded for it":
                traj.decode()
            else:
                traj.choose_viewer(viewer)
            held.wait_for(1)
            held.fail(0, status=400)
        traj.settle()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        failed = traj.state("viewer", "error_line", "enabled")
        assert (failed["viewer"], failed["error_line"]) == (viewer, "simulated failure")
        assert failed["enabled"]["decode"], failed

        traj.decode()
        again = traj.state("showing", "ready")
        shows = {"slice": "slices", "vtk": "3d"}[viewer]
        assert again == {"showing": shows, "ready": [True] * len(again["ready"])}

    @pytest.mark.parametrize(
        "asked_by, gone",
        [
            ("Rotate X", "expired"),
            ("Save", "expired"),
            ("Save", "its files deleted"),
        ],
    )
    def test_a_decode_the_server_no_longer_has_owes_its_volumes(
        self, traj, monkeypatch, browser_problems, tmp_path, asked_by, gone
    ):
        """Direct tab, the line decoded, and the server's cache of the decode gone (it
        keeps one for 2 h, 32 at most, none after a restart), or the files of the decode
        deleted: Rotate X or Save names the failure, and the line's eight points are
        owed, with Decode/Render free and Save off (its ends keep their catalog volumes);
        a decode brings them back. (Every tick stayed ready and Decode/Render off, and
        Save of the deleted files stayed offered, to fail again.)
        """
        browser_problems.allow(r"HTTP 400 POST /api/trajectory_(save_)?volumes")
        told = {
            "expired": "Unknown or expired volume cache id.",
            "its files deleted": "Cached volume files are no longer available. "
            "Regenerate first.",
        }
        traj.choose_tab("direct")
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.decode_all()
        line = named(traj.shown_volumes())

        if gone == "expired":
            monkeypatch.setattr(particle_explorer._mrc_cache, "_ttl_s", 0.0)
        else:
            made = [
                body["volume_cache_id"] for body in asked if "volume_cache_id" in body
            ]
            for path in particle_explorer._mrc_cache.get_meta(made[-1])["vol_files"]:
                os.remove(path)

        if asked_by == "Save":
            traj.save_volumes(str(tmp_path))
        else:
            traj.rotate_view("x")

        failed = traj.state("decode", "ready", "error_line", "enabled")
        assert {**failed, "enabled": controls(failed, ["decode", "save_volumes"])} == {
            "decode": "Decode and render 8 volumes",
            "ready": [True] + [False] * 8 + [True],
            "error_line": told[gone],
            "enabled": {"decode": True, "save_volumes": False},
        }
        monkeypatch.undo()
        traj.decode_all()
        assert named(traj.shown_volumes()) == line

    @pytest.mark.parametrize(
        "what, told",
        [
            ("decode", "Request failed."),
            ("render", "ChimeraX rendering request failed."),
        ],
    )
    def test_a_reply_that_is_not_json_is_named_a_failed_request(
        self, traj, browser_problems, what, told
    ):
        """A server that fell over answers with a page of its own, not JSON. The user
        reads that the request failed, not the browser's words for a page it cannot
        read.
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")

        def answer(route):
            body = _body(route.request)
            asked = "render" if body.get("chimerax_rerender_only") else "decode"

            if asked == what and body.get("decode_job_id"):
                route.fulfill(status=500, body="<html>Internal Server Error</html>")
            else:
                route.continue_()

        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.page.route(_VOLUMES, answer)
        traj.decode()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        failed = traj.state("error_line", "enabled")
        assert failed["error_line"] == told and failed["enabled"]["decode"], failed

    def test_a_save_the_server_refuses_is_named_in_the_systems_words(
        self, traj_on_own_run, own_run, browser_problems
    ):
        """'Save z-path.txt to output folder' where the run has a folder of that name:
        the server answers with the system's words, which name no failure.
        """
        browser_problems.allow(r"HTTP 500 POST /api/trajectory_save_zpath")
        Path(own_run, "z-path.txt").mkdir()
        traj = traj_on_own_run
        with traj.page.expect_response("**/api/trajectory_save_zpath") as reply:
            traj.save_list_to_run()
        assert traj.state("error_line") == {"error_line": reply.value.json()["error"]}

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

    @pytest.mark.parametrize(
        "path, what",
        [
            ("typed", "render"),
            ("typed and reversed", "render"),
            ("typed and visited inexactly", "render"),
            ("catalog", "catalog render"),
            ("catalog and points", "render"),
        ],
    )
    def test_a_rotation_that_fails_gives_back_the_images_and_their_view(
        self, traj, monkeypatch, browser_problems, path, what
    ):
        """A rotation draws every image again: of a decoded path (also once Reverse or a
        visit order has moved its images), of the catalog volumes, or of both (points
        added between catalog volumes are decoded, and drawn after them). When the
        drawing of ``what`` fails, the images drawn before are shown again where they
        were, with nothing left in progress, and the view is theirs again: the next
        press of Rotate asks for the turn that failed, and once drawn takes the failure
        off the error line.
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")

        if path.startswith("typed"):  # typed particles: decoded, then rendered
            traj.choose_tab("direct")
            traj.type_anchors(SIX)
        elif path == "catalog and points":
            traj.add_points("line", 1)

        traj.decode_all()

        if path.endswith("reversed"):
            traj.reverse()
        elif path.endswith("inexactly"):
            traj.choose_visit_order("heuristic")

        drawn = traj.shown_volumes()
        self.fail(monkeypatch, what, self.PLAIN)
        traj.rotate_view("x")
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        failed = traj.state("error_line", "showing", "enabled")
        assert (failed["error_line"], failed["showing"]) == (self.PLAIN, "image")
        assert failed["enabled"]["rotate"], failed
        assert traj.shown_volumes() == drawn

        monkeypatch.undo()
        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turns = [body.get("view_turns") for body in asked if body]
        assert turns and all(t == [{"axis": "x", "degrees": 180}] for t in turns), turns
        assert traj.state("error_line") == {"error_line": ""}

    @pytest.mark.parametrize("press", ["colour", "reset view"])
    def test_a_redraw_that_fails_after_a_reverse_gives_back_what_was_shown(
        self, traj, monkeypatch, browser_problems, press
    ):
        """A colour, or Reset view of a turned view, draws every image of a decoded path
        again. When that fails after Reverse, each slider position shows the image it
        showed before the press, and the page is as it was but for the failure named
        (and the colour chosen, which the plot takes).
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.decode_all()
        traj.reverse()

        if press == "reset view":
            traj.rotate_view("y")

        drawn = traj.shown_volumes()
        before = traj.state()
        self.fail(monkeypatch, "render", self.PLAIN)

        if press == "colour":
            traj.choose_colour("PC1")
        else:
            traj.press("#btn-vslice-reset-view")

        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        assert traj.shown_volumes() == drawn
        after = traj.state()
        changed = {key for key in before if after[key] != before[key]}
        chosen = {"colour", "plot_colour", "legend"} if press == "colour" else set()
        assert changed == {"error_line"} | chosen, {k: after[k] for k in changed}
        assert after["error_line"] == self.PLAIN

    @pytest.mark.parametrize("change", ["reverse", "heuristic"])
    def test_a_reordering_during_a_redraw_that_fails_is_shown_at_rest(
        self, traj, plot_xy, browser_problems, change
    ):
        """Reverse, or a visit order, while a rotation of a decoded path is drawn, and then
        the drawing fails. Each slider position shows its point's volume, and nothing is
        left in progress: Decode/Render used to stay on 'Rendering volumes…'.
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        redraw = lambda r: bool(_body(r).get("chimerax_rerender_only"))  # noqa: E731
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        traj.decode_all()
        first = SIX[-1] if change == "reverse" else VISITED[change][0]
        with HeldReplies(traj.page, _VOLUMES, redraw) as held, traj.overlapping():
            traj.rotate_view("x")
            held.wait_for(1)
            if change == "reverse":
                traj.reverse()
            else:
                traj.choose_visit_order(change)

            traj.wait_state(f"s.list_ids[0] === '#{first}'")
            held.fail(0)
        traj.settle()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        assert traj.state("error_line", "busy") == {
            "error_line": "simulated failure",
            "busy": [],
        }
        assert disagreements(traj, plot_xy, SIX) == []

    def test_a_colour_drawn_in_place_of_a_rotation_gives_back_the_view_if_both_fail(
        self, traj, browser_problems
    ):
        """The catalog volumes: a colour chosen while a rotation is drawn draws them again
        in its stead, from the turned view, and the rotation's reply is dropped. When both
        drawings fail, the images from before the rotation are shown again, and the view
        is theirs again: the next press of Rotate asks for the turn that failed. (Once
        both had failed, the viewer went on saying 'Rendering…' over no image, with
        Rotate off.)
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        traj.decode_all()
        drawn = traj.shown_volumes()
        with HeldReplies(traj.page, _CATALOG_RENDER) as held, traj.overlapping():
            traj.rotate_view("x")
            held.wait_for(1)
            traj.choose_colour("PC1")
            held.wait_for(2)
            held.fail(0)
            held.fail(1)
        traj.settle()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        assert traj.state("error_line", "busy") == {
            "error_line": "simulated failure",
            "busy": [],
        }
        assert traj.shown_volumes() == drawn

        asked = requests_to(traj, "/api/")
        traj.rotate_view("x")
        turns = [body.get("view_turns") for body in asked if body]
        assert turns and all(t == [{"axis": "x", "degrees": 180}] for t in turns), turns

    @pytest.mark.parametrize("fails", ["the second", "both"])
    @pytest.mark.parametrize("path", ["the line", "typed"])
    def test_a_turn_drawn_again_that_fails_gives_back_the_view(
        self, traj, browser_problems, path, fails
    ):
        """Direct tab, decoded; Rotate X, and while the turn is drawn the slice viewer and
        then ChimeraX again, which draws it a second time. The turn's reply comes first,
        and the second drawing fails (or both do). The page renders on until the second
        reply, names the failure and shows the images from before the turn again, and
        the view is theirs again: Rotate Y then asks for a turn about Y alone.
        """
        browser_problems.allow(r"HTTP 500 POST /api/", r"console error: ")
        a_turn = lambda r: bool(_body(r).get("chimerax_rerender_only"))  # noqa: E731
        traj.choose_tab("direct")

        if path == "typed":
            traj.type_anchors(SIX)

        traj.decode_all()
        with HeldReplies(traj.page, _VOLUMES, a_turn) as held, traj.overlapping():
            traj.rotate_view("x")
            held.wait_for(1)
            traj.choose_viewer("slice")
            traj.wait_state("s.panel === 'slice' && s.viewer_message === ''")
            traj.choose_viewer("chimerax")
            held.wait_for(2)
            if fails == "both":
                held.fail(0)
            else:
                held.release(0)

            held.requests[0].response().finished()
            at_rest_too_soon = traj.comes_to(AT_REST, patience_ms=1500)
            held.fail(1)

        traj.settle()
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        shown = traj.state("error_line", "ready")
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.rotate_view("y")
        assert {
            "at rest before the second is drawn": at_rest_too_soon,
            **shown,
            "turns": [
                body.get("view_turns")
                for body in asked
                if body.get("chimerax_rerender_only")
            ],
        } == {
            "at rest before the second is drawn": False,
            "error_line": "simulated failure",
            "ready": [True] * (10 if path == "the line" else 6),
            "turns": [[{"axis": "y", "degrees": 180}]],
        }

    def test_a_redraw_that_succeeds_leaves_a_failure_no_redraw_named(
        self, traj_on_own_run, own_run, browser_problems
    ):
        """A save failed. A rotation then fails on a catalog volume file that is gone,
        which owes a decode, not a drawing: it names no failure of its own. Once a
        rotation succeeds, the save's failure is still on the error line: a redraw that
        succeeds takes off only a failure a redraw named.
        """
        browser_problems.allow(r"HTTP (400|500) POST /api/", r"console error: ")
        Path(own_run, "z-path.txt").mkdir()
        traj = traj_on_own_run
        traj.decode_all()
        traj.save_list_to_run()
        refused = traj.state("error_line")
        assert refused["error_line"].startswith("[Errno 21]"), refused

        def gone(route):
            route.fulfill(
                status=400,
                content_type="application/json",
                body='{"error": "No volume file for analyze id: pc1:3"}',
            )

        traj.page.route(_CATALOG_RENDER, gone)
        traj.rotate_view("x")
        assert traj.comes_to(AT_REST), traj.state("viewer", "panel", "viewer_message")
        traj.page.unroute(_CATALOG_RENDER, gone)
        traj.rotate_view("x")
        assert traj.state("error_line", "showing") == dict(refused, showing="image")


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
