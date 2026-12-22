"""What the trajectory creator's journey files share: the particles they type, the
requests of the page they hold back or watch, and a run of links a test may write into.

For ``test_dashboard_trajectory_page.py``, ``test_dashboard_trajectory_viewers.py``,
``test_dashboard_trajectory_order.py``, ``test_dashboard_trajectory_overlaps.py`` and
``test_dashboard_trajectory_no_pc1_volumes.py``.
"""

from __future__ import annotations

import json
import os

import numpy as np

from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_markers

from tests.dashboard.conftest import dashboard_linked_run
from tests.dashboard.browser_support import HeldReplies
from tests.dashboard.interface_pages.trajectory import TrajectoryPage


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


# The requests of the page that the journeys hold back or watch.
_CATALOG_VOLUME = "**/api/volume_viewer/analyze_volumes_batch"
_CATALOG_RENDER = "**/api/volume_viewer/analyze_volumes_chimerax_batch"
_VOLUMES = "**/api/trajectory_volumes"
_PATH = "**/api/trajectory_coords"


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


def run_with_pc1_particles_as_kmeans_centres(
    src: str, dst, *, pc1_volumes: bool = True
) -> str:
    """The run ``src`` as links at ``dst`` (see ``linked_run``, and its ``pc1_volumes``)
    in which the particles nearest PC1·2 and PC1·5 are k-means centres, as a run
    trained on a GPU can have them: two particles are then both PC1 markers and k-means
    centres. Each that is not a centre yet becomes that of the last cluster whose
    centre is neither, in a ``centers_ind.txt`` of the run's own.
    """
    exp = load_experiment(src)
    markers = discover_analyze_volume_markers(exp)
    pc1 = [int(m["plot_row"]) for m in markers if m["vol_id"].startswith("pc1:")]
    shared = [pc1[1], pc1[4]]
    run = linked_run(src, dst, exp.epoch, pc1_volumes=pc1_volumes)
    kmeans = os.path.join(f"analyze.{exp.epoch}", f"kmeans{exp.kmeans_folder_id}")
    there, here = os.path.join(src, kmeans), os.path.join(run, kmeans)
    os.unlink(here)
    dashboard_linked_run(there, here, own=("centers_ind.txt",))
    centres_file = os.path.join(here, "centers_ind.txt")
    centres = [int(row) for row in np.atleast_1d(np.loadtxt(centres_file))]
    free = [i for i, row in enumerate(centres) if row not in shared]
    for row in shared:
        if row not in centres:
            centres[free.pop()] = row

    np.savetxt(centres_file, centres, fmt="%d")

    return run


def named(volumes) -> list:
    """Particle rows and catalog identities of ``shown_volumes()`` or ``gallery()``."""
    return [v.get("row", v.get("catalog", "nothing")) for v in volumes]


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


def _asks_for(volume_id: str):
    """Requests for that one catalog volume (the slice viewer asks for each on its own)."""
    return lambda request: _body(request).get("ids") == [volume_id]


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


def decoded_rows(bodies) -> list:
    """The particles that the page's requests for trajectory volumes (their JSON bodies,
    from ``requests_to``) asked to decode."""
    rows = []
    for body in bodies:
        anchors = body.get("anchor_indices") or []
        rows += [anchors[i] for i in body.get("decode_indices", range(len(anchors)))]

    return rows


def decode_button(decode: int, render: int) -> str:
    """The Decode button of a path that owes ``decode`` volumes a decode and ``render``
    volumes a picture, the ones to decode among them.
    """

    def volumes(n: int) -> str:
        return f"{n} volume" if n == 1 else f"{n} volumes"

    if not decode and not render:
        return "Decode and render volumes"

    if not decode:
        return f"Render {volumes(render)}"

    if render in (0, decode):
        return f"Decode and render {volumes(decode)}"

    return f"Decode {volumes(decode)} and render {volumes(render)}"


def plain_particles(rows, catalog, n_particles: int) -> list:
    """``rows``, with each particle that carries a catalog volume replaced by the next
    plain one. Which particles those are depends on how the fixture was trained (a GPU
    puts the k-means centres and PC markers on other particles than a CPU does)."""
    taken = {c["plot_row"] for c in catalog}
    spare = (r for r in range(n_particles) if r not in taken and r not in rows)
    return [r if r not in taken else next(spare) for r in rows]


def put_on(rows, row: int, xy) -> list:
    """The path of particles ``rows`` with the particle ``row`` put on where the path
    passes nearest it (``xy``: where each particle is drawn), as a double click or its
    Other button puts it on: between the two particles of the nearest stretch, or before
    the first or after the last where it lies beyond that end. Nearest a particle where
    two stretches meet, it goes into the one it lengthens least, as on the page
    (``CryoTrajectoryPath.placeAlongPath``).
    """
    places = np.asarray(xy, dtype=float)[list(rows)]
    point = np.asarray(xy, dtype=float)[row]
    last = len(rows)

    def detour(at: int) -> float:
        if at in (0, last):
            return float(np.linalg.norm(point - places[min(at, last - 1)]))
        a, b = places[at - 1], places[at]

        return float(
            np.linalg.norm(a - point)
            + np.linalg.norm(point - b)
            - np.linalg.norm(a - b)
        )

    best, at = None, last
    for j, (a, b) in enumerate(zip(places[:-1], places[1:])):
        ab = b - a
        t = float(np.dot(point - a, ab) / np.dot(ab, ab)) if np.dot(ab, ab) > 0 else 0.0
        # The stretch's point nearest the particle: an end itself where it is one, so
        # that two stretches meeting there tie exactly.
        gap = point - (a if t <= 0 else b if t >= 1 else a + t * ab)
        place = 0 if j == 0 and t <= 0 else last if j == last - 2 and t >= 1 else j + 1
        key = (float(np.dot(gap, gap)), detour(place))
        if best is None or key < best:
            best, at = key, place

    return [*rows[:at], row, *rows[at:]]


def path_particles(traj: TrajectoryPage, xy, anchors) -> list:
    """The typed anchor at each point of the path drawn on the plot (``None`` where the
    path is at something else, such as a catalog volume's marker)."""
    places = xy[list(anchors)]
    rows = []
    for point in traj.path_xy():
        d = np.linalg.norm(places - point, axis=1)
        rows.append(int(anchors[int(np.argmin(d))]) if float(d.min()) < 5e-3 else None)
    return rows


def particles_passed(traj: TrajectoryPage, plot_xy) -> list:
    """The particle the path takes at each of its points as drawn on the plot: the one
    nearest it (``plot_xy``: where each particle is drawn), as a drawn line's points,
    which the list does not name, are decoded at theirs.
    """
    points = traj.path_xy()
    far = np.linalg.norm(points[:, None, :] - plot_xy[None, :, :], axis=2)

    return [int(row) for row in far.argmin(axis=1)]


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


# The panel is the selected viewer's, and it does not say that work is still going on.
AT_REST = "s.panel === s.viewer && s.viewer_message === ''"
