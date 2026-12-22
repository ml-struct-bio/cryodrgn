"""The trajectory creator's server routes for paths, asked as the page asks them.

Who may ask and for which axes; the path through anchors and between two ends, with its
colours; the anchor visit order; where anchors come from (a file, k-means centres,
random waypoints, the default ends); the z-path and GIF files written for the user;
several requests in a row. Tables of shortest routes and visit orders close the file.

The routes that decode, draw and save volumes are tested in
``test_dashboard_trajectory_decode.py``, the page's bookkeeping of slider slots in
``test_dashboard_trajectory_slots.py``, and the page as a user drives it in
``test_dashboard_trajectory_page.py``, ``test_dashboard_trajectory_viewers.py``,
``test_dashboard_trajectory_order.py``, ``test_dashboard_trajectory_overlaps.py`` and
``test_dashboard_trajectory_no_pc1_volumes.py``.
"""

from __future__ import annotations

import dataclasses
import heapq
import io
import itertools
import json
import os
import re
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from cryodrgn.dashboard.trajectory import (
    _dijkstra_path_from_neighbors,
    order_anchor_indices_for_direct_path,
    order_points_shortest_noncrossing_path,
)
from tests.dashboard.conftest import _monkeypatch_explorer_volumes_eligible, png_b64_rgb
from tests.dashboard.trajectory_support import (
    ANCHORS,
    ask,
    only,
    path_for,
    refused,
)

pytestmark = pytest.mark.dashboard


# Two clicked ends of a straight line.
LINE = {"mode": "direct", "x": "z0", "y": "z1", "start": [0.0, 0.0], "end": [1.0, 1.0]}
# Typed in an order that no visit order would choose; eleven for the other exact solver.
SIX = [52, 14, 0, 89, 85, 84]
ELEVEN = [60, 23, 28, 24, 50, 69, 93, 41, 52, 63, 55]

NEEDS_A_GPU = "needs a CUDA GPU"
NOT_AN_AXIS = "That axis combination is not available in trajectory creator."


def plot_xy(exp, x: str, y: str) -> np.ndarray:
    """Every particle's position on the plot with these axes."""
    return exp.plot_df[[x, y]].to_numpy(dtype=np.float64)


def nearest_particle(xy: np.ndarray, point, besides=()) -> int:
    """The particle nearest ``point`` of those not in ``besides``."""
    far = ((xy - np.asarray(point, dtype=np.float64)) ** 2).sum(axis=1)
    far[list(besides)] = np.inf

    return int(np.argmin(far))


def legs(points: np.ndarray, added: int) -> np.ndarray:
    """``points`` with ``added`` evenly spaced points between each consecutive pair."""
    t = np.linspace(0.0, 1.0, added + 2)[:-1, None]
    parts = [(1 - t) * a + t * b for a, b in zip(points, points[1:])]
    return np.vstack(parts + [points[-1:]])


def path_length(points: np.ndarray) -> float:
    return float(np.linalg.norm(np.diff(points, axis=0), axis=1).sum())


def crossings(points: np.ndarray) -> int:
    """How many pairs of segments of the line through ``points`` cross each other."""

    def side(a, b, c) -> float:
        return np.sign((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))

    segments = list(zip(points, points[1:]))
    return sum(
        side(a, b, c) != side(a, b, d) and side(c, d, a) != side(c, d, b)
        for i, (a, b) in enumerate(segments)
        for c, d in segments[i + 2 :]
    )


def neighbour_graph(z: np.ndarray, max_neighbors: int, avg_neighbors: int) -> dict:
    """The graph of ``cryodrgn graph_traversal``: each particle's nearest neighbours,
    less the edges longer than the ``n * avg_neighbors`` shortest of them all."""
    dist = np.linalg.norm(z[:, None] - z[None], axis=2)
    nearest = np.argsort(dist, axis=1, kind="stable")[:, 1 : max_neighbors + 1]
    lengths = np.take_along_axis(dist, nearest, axis=1)
    cutoff = np.sort(lengths.ravel())[min(len(z) * avg_neighbors, lengths.size) - 1]
    return {
        i: [(int(j), float(d)) for j, d in zip(nearest[i], lengths[i]) if d <= cutoff]
        for i in range(len(z))
    }


def shortest_route(graph: dict, src: int, dst: int) -> float | None:
    """Length of the shortest route along the graph's edges, or ``None`` without one."""
    best = {src: 0.0}
    queue = [(0.0, src)]
    while queue:
        so_far, node = heapq.heappop(queue)
        if node == dst:
            return so_far
        if so_far > best[node]:
            continue
        for nxt, step in graph[node]:
            if so_far + step < best.get(nxt, np.inf):
                best[nxt] = so_far + step
                heapq.heappush(queue, (so_far + step, nxt))
    return None


@pytest.fixture
def client(flask_client_volumes_eligible):
    """The dashboard on the fixture run, on a machine with a GPU as far as it knows."""
    return flask_client_volumes_eligible


@pytest.fixture
def centres(dashboard_workdir, dashboard_experiment) -> list:
    """The fixture run's k-means centres (``centers_ind.txt``)."""
    exp = dashboard_experiment
    folder = Path(f"analyze.{exp.epoch}", f"kmeans{exp.kmeans_folder_id}")
    path = Path(dashboard_workdir, folder, "centers_ind.txt")
    return [int(v) for v in np.loadtxt(path)]


@pytest.fixture
def no_gpu_client(flask_client, monkeypatch):
    _monkeypatch_explorer_volumes_eligible(monkeypatch, eligible=False)
    return flask_client


@pytest.fixture
def serve_run(client, dashboard_experiment, monkeypatch):
    """``serve_run(field=value, ...)``: the client then answers for the fixture run with
    these fields replaced (another latent space, missing analysis outputs)."""

    def serve(**changes):
        run = dataclasses.replace(dashboard_experiment, **changes)
        monkeypatch.setattr(
            "cryodrgn.dashboard.context.get_dashboard_exp", lambda app: run
        )
        return client

    return serve


# ---------------------------------------------------------------------------
# Server replies: who may ask, and for which axes
# ---------------------------------------------------------------------------


class TestTrajectoryNeedsAGpu:
    """A run opened on a machine without a GPU, or without weights for its epoch."""

    @pytest.mark.parametrize(
        "route",
        [
            "trajectory_coords",
            "trajectory_volumes",
            "trajectory_kmeans_centers",
            "trajectory_random_indices",
            "trajectory_import_anchors",
            "trajectory_save_zpath",
            "trajectory_save_volumes",
            "trajectory_save_gif",
        ],
    )
    def test_every_route_says_what_is_missing(self, no_gpu_client, route):
        assert NEEDS_A_GPU in refused(no_gpu_client, route)

    def test_the_page_says_so_instead_of_opening(self, no_gpu_client):
        page = no_gpu_client.get("/trajectory").get_data(as_text=True)
        ends = no_gpu_client.get("/api/default_trajectory_endpoints?x=z0&y=z1")
        assert "Trajectory creator needs a CUDA GPU and model weights" in page
        assert ends.status_code == 400 and NEEDS_A_GPU in ends.get_json()["error"]


def page_offers(client) -> dict:
    """The axes the served trajectory page offers, and the pair it opens on."""
    body = client.get("/trajectory").get_data(as_text=True)
    found = re.findall(r"^\s*(trajAxisCols|defaultX|defaultY): (.*),$", body, re.M)
    return {key: json.loads(value) for key, value in found}


class TestTrajectoryAxisConsistency:
    """Someone choosing the plot's axes. What the page offers is what the routes accept:
    a pair that one route takes and another refuses strands the user mid-way."""

    ALL = ["z0", "z1", "z2", "z3", "PC1", "PC2", "PC3", "PC4", "UMAP1", "UMAP2"]

    @staticmethod
    def answers(client, anchors_file: Path, x: str, y: str) -> dict:
        """Per route that takes axes: its status and error message for this pair."""
        axes = {"x": x, "y": y, "mode": "direct"}
        path = str(anchors_file)
        replies = {
            "default_trajectory_endpoints": client.get(
                "/api/default_trajectory_endpoints", query_string={"x": x, "y": y}
            ),
            "trajectory_coords": client.post(
                "/api/trajectory_coords", json={**axes, "anchor_indices": [0, 1]}
            ),
            "trajectory_kmeans_centers": client.post(
                "/api/trajectory_kmeans_centers", json=axes
            ),
            "trajectory_import_anchors": client.post(
                "/api/trajectory_import_anchors", json={**axes, "server_path": path}
            ),
        }
        return {
            route: (r.status_code, r.get_json().get("error"))
            for route, r in replies.items()
        }

    @pytest.fixture
    def anchors_file(self, tmp_path) -> Path:
        path = tmp_path / "anchors.txt"
        path.write_text("0 1\n")
        return path

    def test_the_page_offers_latent_pc_and_umap_axes_and_opens_on_the_first_pcs(
        self, client
    ):
        assert page_offers(client) == {
            "trajAxisCols": self.ALL,
            "defaultX": "PC1",
            "defaultY": "PC2",
        }

    @pytest.mark.parametrize(
        "axes, opens_on",
        [
            (["z0", "z1", "UMAP1", "UMAP2"], ["UMAP1", "UMAP2"]),
            (["z0", "z1"], ["z0", "z1"]),
        ],
        ids=["two latent dimensions and a UMAP", "two latent dimensions alone"],
    )
    def test_a_run_without_pcs_opens_on_what_it_has(
        self, serve_run, dashboard_experiment, axes, opens_on
    ):
        exp = dashboard_experiment
        gone = [c for c in self.ALL if c not in axes]
        offers = page_offers(
            serve_run(
                z=exp.z[:, :2],
                plot_df=exp.plot_df.drop(columns=gone),
                umap=exp.umap if "UMAP1" in axes else None,
            )
        )
        assert [offers["trajAxisCols"], [offers["defaultX"], offers["defaultY"]]] == [
            axes,
            opens_on,
        ]

    def test_every_offered_axis_is_accepted_everywhere(self, client, anchors_file):
        axes = page_offers(client)["trajAxisCols"]
        for x in axes:
            y = next(other for other in axes if other != x)
            assert set(self.answers(client, anchors_file, x, y).values()) == {
                (200, None)
            }, f"({x}, {y})"

    def test_columns_left_out_of_the_menu_are_refused_everywhere(
        self, client, anchors_file, dashboard_experiment
    ):
        offered = page_offers(client)["trajAxisCols"]
        left_out = [c for c in dashboard_experiment.plot_df.columns if c not in offered]
        assert "labels" in left_out and "znorm" in left_out
        for column in left_out:
            assert set(self.answers(client, anchors_file, column, "z0").values()) == {
                (400, NOT_AN_AXIS)
            }, column

    def test_an_unknown_column_is_refused_everywhere(self, client, anchors_file):
        for x, y in [("not_a_column", "z0"), ("z0", "not_a_column"), ("", "")]:
            assert set(self.answers(client, anchors_file, x, y).values()) == {
                (400, "bad axis column")
            }, (x, y)

    def test_random_waypoints_return_coordinates_only_for_real_axes(
        self, client, dashboard_experiment
    ):
        """Here the axes are an optional hint: with them the reply also says where each
        waypoint lies on the plot; coordinates read off a wrong column would put the
        waypoints somewhere the user never looked."""
        placed = ask(client, "trajectory_random_indices", count=3, x="z0", y="PC2")
        unplaced = ask(client, "trajectory_random_indices", count=3, x="nope", y="PC2")
        where = plot_xy(dashboard_experiment, "z0", "PC2")[placed["indices"]]
        np.testing.assert_allclose(placed["xy"], where)
        assert len(unplaced["indices"]) == 3 and "xy" not in unplaced

    @pytest.mark.parametrize(
        "x, y, straight",
        [
            ("z0", "z1", True),
            ("PC1", "PC2", True),
            ("z0", "PC1", True),
            ("UMAP1", "z0", False),
            ("UMAP1", "UMAP2", False),
        ],
    )
    def test_a_straight_line_needs_latent_or_pc_axes_and_snapping_works_on_all(
        self, client, x, y, straight
    ):
        ends = {"x": x, "y": y, "start": [0.0, 0.0], "end": [1.0, 1.0]}
        if straight:
            assert ask(client, "trajectory_coords", mode="direct", **ends)["ok"]
        else:
            assert refused(client, "trajectory_coords", mode="direct", **ends) == (
                "Direct traversal is only available for principal-component "
                "or z latent axes."
            )
        assert ask(client, "trajectory_coords", mode="nearest", **ends)["ok"]


# ---------------------------------------------------------------------------
# Server replies: the path through anchors, and between two ends
# ---------------------------------------------------------------------------

BOTH_PATH_ROUTES = pytest.mark.parametrize(
    "route", ["trajectory_coords", "trajectory_volumes"]
)


class TestPathThroughAnchors:
    """A user with anchors on the plot (typed, imported, or the k-means centres) and a
    choice of how to add points between them: evenly in latent space, at the particles
    nearest the midpoints, or along the neighbour graph."""

    @pytest.mark.parametrize(
        "added, particles",
        [(0, [0, 5, 10]), (3, [0, None, None, None, 5, None, None, None, 10])],
        ids=["the anchors alone", "three points added to each leg"],
    )
    def test_added_points_divide_each_leg_evenly_in_latent_space(
        self, client, dashboard_experiment, added, particles
    ):
        """Only the anchors are particles; the page lists the points between as "—"."""
        exp = dashboard_experiment
        on = {**ANCHORS, "x": "PC1", "y": "UMAP2"}
        reply = path_for(client, **on, n_points=added)
        assert only(reply, "ok", "mode", "n_points", "xcol", "ycol") == {
            "ok": True,
            "mode": "direct",
            "n_points": added,
            "xcol": "PC1",
            "ycol": "UMAP2",
        }
        assert only(reply, "anchor_indices", "traj_rows", "traj_particle_indices") == {
            "anchor_indices": [0, 5, 10],
            "traj_rows": None if added else [0, 5, 10],
            "traj_particle_indices": particles,
        }
        np.testing.assert_allclose(reply["z_traj"], legs(exp.z[[0, 5, 10]], added))
        np.testing.assert_allclose(
            reply["traj_xy"], legs(plot_xy(exp, "PC1", "UMAP2")[[0, 5, 10]], added)
        )
        np.testing.assert_allclose(
            np.loadtxt(io.StringIO(reply["z_path_txt"])), reply["z_traj"]
        )

    @pytest.mark.parametrize(
        "sent, used",
        [
            (0, 0),
            (3, 3),
            ("7", 7),
            (3.7, 3),
            (-100, 0),
            (999, 20),
            ("abc", 0),
            ([1, 2], 0),
            (None, 0),
        ],
    )
    def test_the_number_of_added_points_is_kept_between_0_and_20(
        self, client, sent, used
    ):
        reply = path_for(client, **ANCHORS, n_points=sent)
        assert (reply["n_points"], len(reply["z_traj"])) == (used, 2 * (used + 1) + 1)

    @pytest.mark.parametrize("added", [1, 3])
    def test_snapped_points_are_the_particles_nearest_the_midpoints(
        self, client, dashboard_experiment, added
    ):
        """One added point is the particle nearest the middle of its leg; three are that
        one and the particles nearest the middles of the two halves it makes."""
        exp = dashboard_experiment
        xy = plot_xy(exp, "z0", "z1")
        reply = path_for(
            client, **ANCHORS, n_points=added, snap_to_nearest_particles=True
        )
        rows = reply["traj_rows"]

        def middle(a: int, b: int) -> int:
            return nearest_particle(xy, (xy[a] + xy[b]) / 2)

        expected = []
        for a, b in [(0, 5), (5, 10)]:
            m = middle(a, b)
            expected += [a, m] if added == 1 else [a, middle(a, m), m, middle(m, b)]
        assert rows == expected + [10]
        np.testing.assert_allclose(reply["z_traj"], exp.z[rows])
        np.testing.assert_allclose(reply["traj_xy"], xy[rows])

    def test_snapped_points_are_named_as_the_particles_they_are(self, client):
        """Unlike points added evenly, which the reply names ``None``, a snapped point
        is a particle; the reply named only the anchors.
        """
        reply = path_for(client, **ANCHORS, n_points=1, snap_to_nearest_particles=True)
        rows = reply["traj_rows"]
        assert len(rows) == 5 and reply["traj_particle_indices"] == rows

    def test_snapping_keeps_one_slot_per_point_when_particles_repeat(
        self, client, dashboard_experiment
    ):
        """Ten anchors with one point between each make 19 slider positions, also where
        the particle nearest a midpoint is one of its own two anchors."""
        anchors = [i * 11 for i in range(10)]
        reply = path_for(
            client,
            **{**ANCHORS, "anchor_indices": anchors},
            n_points=1,
            snap_to_volume_points=True,  # what older pages call the same request
        )
        assert len(reply["traj_rows"]) == len(reply["z_traj"]) == 19
        assert reply["traj_rows"][::2] == anchors

    @pytest.mark.parametrize(
        "drawn, kept",
        [
            ([[float(i), i * 0.5004] for i in range(5)], True),
            ([[float(i), i * 0.5] for i in range(4)], False),
        ],
        ids=["as many points as the path", "another number of points"],
    )
    def test_the_line_the_page_drew_is_kept_when_it_fits_the_path(
        self, client, dashboard_experiment, drawn, kept
    ):
        """The page draws PC and catalog paths itself and sends that line along: the
        reply keeps it (rounded for display) while the latents still come from the
        anchors. A line of another length belongs to another path and is ignored."""
        exp = dashboard_experiment
        reply = path_for(client, **ANCHORS, n_points=1, traj_xy=drawn)
        own = legs(plot_xy(exp, "z0", "z1")[[0, 5, 10]], 1)
        np.testing.assert_allclose(reply["z_traj"], legs(exp.z[[0, 5, 10]], 1))
        np.testing.assert_allclose(
            reply["traj_xy"], np.round(drawn, 3) if kept else own, rtol=0, atol=1e-9
        )

    @pytest.mark.parametrize("neighbours", [(20, 20), (200, 200), (12, 9)])
    def test_graph_traversal_takes_the_shortest_route_over_neighbours(
        self, client, dashboard_experiment, neighbours
    ):
        z = np.asarray(dashboard_experiment.z, dtype=np.float64)
        graph = neighbour_graph(z, min(neighbours[0], len(z) - 1), neighbours[1])
        some = range(0, len(z), 7)
        route = {
            (a, b): shortest_route(graph, a, b)
            for a, b in itertools.permutations(some, 2)
        }
        a, b, c = next(
            (a, b, c)
            for a, b, c in itertools.permutations(some, 3)
            if route[a, b] and route[b, c]
        )
        reply = path_for(
            client,
            anchor_indices=[a, b, c],
            mode="graph",
            x="z0",
            y="z1",
            max_neighbors=neighbours[0],
            avg_neighbors=neighbours[1],
        )
        rows = reply["traj_rows"]
        steps = list(zip(rows, rows[1:]))
        assert (rows[0], rows[-1], b in rows) == (a, c, True)
        assert all(nxt in dict(graph[node]) for node, nxt in steps), "leaves the graph"
        assert path_length(z[rows]) == pytest.approx(route[a, b] + route[b, c])
        assert reply["traj_particle_indices"] == rows
        np.testing.assert_allclose(reply["z_traj"], z[rows])

    def test_graph_traversal_names_the_anchors_it_cannot_join(
        self, client, dashboard_experiment
    ):
        z = np.asarray(dashboard_experiment.z, dtype=np.float64)
        graph = neighbour_graph(z, 2, 2)
        a, b = next(
            (a, b)
            for a, b in itertools.permutations(range(len(z)), 2)
            if shortest_route(graph, a, b) is None
        )
        apart = {"anchor_indices": [a, b], "mode": "graph", "x": "z0", "y": "z1"}
        assert (
            refused(
                client, "trajectory_coords", **apart, max_neighbors=2, avg_neighbors=2
            )
            == f"Could not find graph path between anchors {a} and {b}."
        )

    @BOTH_PATH_ROUTES
    @pytest.mark.parametrize(
        "changed, message",
        [
            ({"mode": "spline"}, 'anchor mode must be "direct" or "graph".'),
            (
                {"anchor_indices": [0, "five"]},
                "anchor_indices must be a list of integers",
            ),
            (
                {"anchor_indices": [0, None]},
                "anchor_indices must be a list of integers",
            ),
            (
                {"anchor_indices": [0, 100]},
                "Anchor index 100 out of range for z embeddings [0, 100).",
            ),
            (
                {"anchor_indices": [-1, 5]},
                "Anchor index -1 out of range for z embeddings [0, 100).",
            ),
            ({"x": None}, "bad axis column"),
            ({"y": "labels"}, NOT_AN_AXIS),
            ({"traj_xy": [[0, 0], [1]]}, "traj_xy[1] must be [x, y]."),
            (
                {"traj_xy": [[0, 0], ["a", 1]]},
                "traj_xy[1] has non-numeric coordinates.",
            ),
            (
                {"discrete_label_colors": "red"},
                "discrete_label_colors must be an object.",
            ),
            (
                {"discrete_label_colors": {"1": "red"}},
                "Bad hex colour for key '1' (use #RRGGBB — got 'red').",
            ),
        ],
    )
    def test_what_is_wrong_with_a_request_is_said(
        self, client, route, changed, message
    ):
        assert refused(client, route, **{**ANCHORS, **changed}) == message


class TestPathBetweenTwoEnds:
    """A user of the direct tab: two ends clicked on the plot, a number of points, and
    either a straight line in latent space or the particles nearest the line."""

    def test_a_straight_line_joins_the_particles_nearest_the_two_ends(
        self, client, dashboard_experiment
    ):
        exp = dashboard_experiment
        xy = plot_xy(exp, "z0", "z1")
        start, end = xy[3] + 0.002, xy[77] - 0.002
        nearest = [nearest_particle(xy, start), nearest_particle(xy, end)]
        reply = path_for(
            client, **{**LINE, "start": list(start), "end": list(end)}, n_points=5
        )
        np.testing.assert_allclose(reply["z_traj"], legs(exp.z[nearest], 3))
        np.testing.assert_allclose(
            reply["traj_xy"], np.round(legs(np.array([start, end]), 3), 3), atol=1e-12
        )
        assert only(
            reply, "mode", "n_points", "traj_rows", "traj_particle_indices"
        ) == {
            "mode": "direct",
            "n_points": 5,
            "traj_rows": None,
            "traj_particle_indices": None,
        }

    @pytest.mark.parametrize(
        "start, end, drawn",
        [
            (
                [0.123456, 0.987654],
                [0.111111, 0.999999],
                [[0.123, 0.988], [0.111, 1.0]],
            ),
            (
                [123.456789, 0.1234567],
                [5.5555, 200.98765],
                [[123.46, 0.12], [5.56, 200.99]],
            ),
        ],
        ids=["three decimals", "two decimals on an axis that reaches 100"],
    )
    def test_the_line_comes_back_rounded_for_display(self, client, start, end, drawn):
        reply = path_for(client, **{**LINE, "start": start, "end": end}, n_points=2)
        assert reply["traj_xy"] == drawn

    @pytest.mark.parametrize(
        "sent, used", [(None, 4), (1, 2), (2, 2), (7, 7), (99, 20), ("abc", 4)]
    )
    def test_the_number_of_points_is_kept_between_2_and_20(self, client, sent, used):
        reply = path_for(client, **LINE, n_points=sent)
        assert (reply["n_points"], len(reply["z_traj"])) == (used, used)

    def test_snapping_takes_the_particle_nearest_each_point_of_the_line(
        self, client, dashboard_experiment
    ):
        exp = dashboard_experiment
        xy = plot_xy(exp, "UMAP1", "UMAP2")
        ends = {"x": "UMAP1", "y": "UMAP2", "start": [0.0, 0.0], "end": [10.0, 5.0]}
        reply = path_for(client, mode="nearest", **ends, n_points=5)
        rows = [nearest_particle(xy, p) for p in np.linspace([0, 0], [10, 5], 5)]
        assert only(reply, "mode", "traj_rows", "traj_particle_indices") == {
            "mode": "nearest",
            "traj_rows": rows,
            "traj_particle_indices": rows,
        }
        np.testing.assert_allclose(reply["z_traj"], exp.z[rows])
        np.testing.assert_allclose(reply["traj_xy"], xy[rows])

    def test_dragged_points_snap_one_by_one_and_points_on_a_particle_stay_put(
        self, client, dashboard_experiment
    ):
        """The page sends the line as the user bent it. A point already on a particle,
        to the digits the page displays, keeps the coordinates it was sent with, so
        snapping moves nothing the user can see there; the others move onto theirs."""
        exp = dashboard_experiment
        xy = plot_xy(exp, "UMAP1", "UMAP2")
        between = (xy[7] + xy[40]) / 2
        bent = [list(np.round(xy[7], 3)), list(between), list(xy[40])]
        reply = path_for(client, mode="nearest", x="UMAP1", y="UMAP2", traj_xy=bent)
        landed = nearest_particle(xy, between)
        assert reply["traj_rows"] == [7, landed, 40]
        assert reply["traj_xy"][0] == bent[0]
        np.testing.assert_allclose(reply["traj_xy"][1:], xy[[landed, 40]])
        np.testing.assert_allclose(reply["z_traj"], exp.z[[7, landed, 40]])

    @pytest.mark.parametrize("sent", ["by its ends", "as points"])
    def test_a_line_snapped_to_particles_passes_each_particle_once(
        self, client, dashboard_experiment, sent
    ):
        """A line so short that its three points are nearest one particle, sent by its
        ends or as its points: its ends take their nearest particles, then the point
        between them the nearest one that the line is not at yet, and each point is
        drawn at its particle. (All three points were at the one particle.)
        """
        xy = plot_xy(dashboard_experiment, "UMAP1", "UMAP2")
        start, end = xy[7] + [0.002, 0.0], xy[7] + [0.004, 0.0]
        points = np.linspace(start, end, 3)
        assert [nearest_particle(xy, p) for p in points] == [7, 7, 7]
        taken = []
        for p in points[[0, 2, 1]]:
            taken.append(nearest_particle(xy, p, besides=taken))
        line = {"start": list(start), "end": list(end), "n_points": 3}

        if sent == "as points":
            line = {"traj_xy": points.tolist()}

        reply = path_for(client, mode="nearest", x="UMAP1", y="UMAP2", **line)
        rows = [taken[0], taken[2], taken[1]]
        assert reply["traj_rows"] == rows
        np.testing.assert_allclose(reply["traj_xy"], xy[rows])

    @pytest.mark.parametrize(
        "x, y", [("z0", "z1"), ("UMAP1", "UMAP2")], ids=["z0 and z1", "UMAP"]
    )
    def test_a_dragged_straight_line_takes_the_latents_of_the_nearest_particles(
        self, client, dashboard_experiment, x, y
    ):
        """Its points stay where they were drawn, and the reply names the particle each
        decodes, at which the page draws it on other axes: on UMAP too, where a line
        drawn on latent axes is kept at those particles. (A line sent with its points
        on UMAP was refused, as one given by its ends is: "Direct traversal is only
        available for principal-component or z latent axes.")
        """
        exp = dashboard_experiment
        xy = plot_xy(exp, x, y)
        bent = [list(xy[3]), list(xy[50] + 0.0004), list(xy[77])]
        reply = path_for(client, mode="direct", x=x, y=y, traj_xy=bent)
        assert reply["traj_rows"] is None
        nearest = [nearest_particle(xy, point) for point in bent]
        np.testing.assert_allclose(reply["z_traj"], exp.z[nearest])
        np.testing.assert_allclose(reply["traj_xy"], np.round(bent, 3), atol=1e-12)
        assert reply["z_rows"] == nearest

    @BOTH_PATH_ROUTES
    @pytest.mark.parametrize(
        "changed, message",
        [
            ({"mode": "spline"}, 'mode must be "direct" or "nearest".'),
            ({"mode": "graph"}, 'mode must be "direct" or "nearest".'),
            ({"start": [0.0]}, "start and end must be [x, y] coordinate pairs."),
            ({"end": None}, "start and end must be [x, y] coordinate pairs."),
            ({"start": ["a", "b"]}, "start/end coordinates must be numeric."),
            ({"x": "nope"}, "bad axis column"),
            ({"y": "znorm"}, NOT_AN_AXIS),
            ({"traj_xy": [[0, 0], 5]}, "traj_xy[1] must be [x, y]."),
        ],
    )
    def test_what_is_wrong_with_a_request_is_said(
        self, client, route, changed, message
    ):
        assert refused(client, route, **{**LINE, **changed}) == message

    def test_a_request_without_a_body_is_refused_not_crashed_on(self, client):
        r = client.post(
            "/api/trajectory_coords", data="not json", content_type="text/plain"
        )
        assert (r.status_code, r.get_json()["error"]) == (
            400,
            "start and end must be [x, y] coordinate pairs.",
        )


class TestPathColours:
    """The plot is coloured by a covariate: each path point that is a particle comes
    back with that particle's colour, for the page's markers and ChimeraX's volumes."""

    @staticmethod
    def colours(client, **body) -> list | None:
        return path_for(client, **body).get("traj_marker_colors")

    def test_each_particle_of_a_path_has_one_colour_whatever_the_path(
        self, client, dashboard_experiment
    ):
        by_znorm = np.argsort(dashboard_experiment.plot_df["znorm"].to_numpy())
        lowest_middle_highest = [int(by_znorm[i]) for i in (0, len(by_znorm) // 2, -1)]
        on = {**ANCHORS, "anchor_indices": lowest_middle_highest, "color": "znorm"}
        anchors = self.colours(client, **on)
        assert all(re.fullmatch("#[0-9a-f]{6}", c) for c in anchors)
        assert len(set(anchors)) == 3
        between = self.colours(client, **on, n_points=1)
        snapped = path_for(client, **on, n_points=1, snap_to_nearest_particles=True)
        alone = self.colours(
            client, **{**on, "anchor_indices": snapped["traj_rows"][1::2]}
        )
        # Points between anchors are no particles; snapped ones are.
        assert between == [anchors[0], None, anchors[1], None, anchors[2]]
        assert snapped["traj_marker_colors"][0::2] == anchors
        assert snapped["traj_marker_colors"][1::2] == alone

    @pytest.mark.parametrize(
        "colour_by",
        [{}, {"color": "none"}, {"color": "not_a_column"}, {"color": ""}],
        ids=["no colour asked", "none", "unknown column", "blank"],
    )
    def test_without_a_covariate_no_colours_are_sent(self, client, colour_by):
        assert self.colours(client, **ANCHORS, **colour_by) is None
        assert self.colours(client, **ANCHORS, n_points=1, **colour_by) is None

    def test_on_a_run_of_part_of_a_dataset_each_particle_has_its_own_colour(
        self, client, serve_run, dashboard_experiment
    ):
        """A run trained with ``--ind`` keeps part of a dataset, so a particle's index
        in the dataset is not its row on the plot. Each particle of a path still takes
        the colour of its own dot. (A particle whose row was another particle's index
        in the dataset took that particle's colour.)
        """
        on = {**ANCHORS, "anchor_indices": [4, 10, 16], "color": "znorm"}
        whole = self.colours(client, **on)
        every_other = 2 * np.arange(len(dashboard_experiment.all_indices))
        assert self.colours(serve_run(all_indices=every_other), **on) == whole

    def test_palette_and_label_colours_are_the_ones_the_page_asked_for(self, client):
        viridis = self.colours(client, **ANCHORS, color="znorm")
        plasma = self.colours(client, **ANCHORS, color="znorm", palette="Plasma")
        labels = self.colours(client, **ANCHORS, color="labels")
        assert set(viridis).isdisjoint(plasma)
        picked = {str(k): f"#0000{k:02x}" for k in range(1, 7)}
        repainted = self.colours(
            client, **ANCHORS, color="labels", discrete_label_colors=picked
        )
        assert set(repainted) <= set(picked.values()) and repainted != labels
        assert [labels.index(c) for c in labels] == [
            repainted.index(c) for c in repainted
        ], "particles of one class share a colour, before and after"


# ---------------------------------------------------------------------------
# Server replies: the anchor visit order
# ---------------------------------------------------------------------------


def shortest_order(xy: np.ndarray, rows: list) -> list:
    """Every order of ``rows`` tried: the shortest path through them on the plot, from
    its end with the lower particle index."""
    best = min(itertools.permutations(rows), key=lambda o: path_length(xy[list(o)]))
    return list(best if best[0] < best[-1] else best[::-1])


class TestAnchorVisitOrder:
    """Original order, Inexact, or Exact shortest path. The page sends its anchors with
    the order the user picked and draws what comes back; with every later request it
    sends that list back as ``preserve``. The server orders once, and never a list it is
    told to keep."""

    @staticmethod
    def ordered(client, anchors, order=None, **more) -> dict:
        body = {**ANCHORS, "x": "PC1", "y": "PC2", "anchor_indices": anchors, **more}
        if order is not None:
            body["anchor_path_order"] = order
        return path_for(client, **body)

    @pytest.mark.parametrize(
        "asked_as, applied",
        [
            (None, "preserve"),
            ("preserve", "preserve"),
            ("original", "preserve"),
            ("selection", "preserve"),
            ("", "preserve"),
            ("no such order", "preserve"),
            ("heuristic", "heuristic"),
            ("inexact", "heuristic"),
            ("exact", "exact"),
            ("held-karp", "exact"),
            (" Exact ", "exact"),
        ],
    )
    def test_the_reply_names_the_order_it_applied(self, client, asked_as, applied):
        """The page ticks the radio button of the order named in the reply."""
        reply = self.ordered(client, SIX, asked_as)
        assert reply["anchor_path_order"] == applied
        assert (reply["anchor_indices"] == SIX) == (applied == "preserve")

    @pytest.mark.parametrize("order", ["heuristic", "exact"])
    def test_an_ordered_list_sent_back_to_keep_comes_back_as_sent(self, client, order):
        """Both ways round: the reverse of a shortest path is as short, and a server
        that ordered again could turn the path the user is looking at."""
        ordered = self.ordered(client, SIX, order)["anchor_indices"]
        assert sorted(ordered) == sorted(SIX) and ordered != SIX
        for kept in (ordered, ordered[::-1]):
            reply = self.ordered(client, kept, "preserve")
            assert only(reply, "anchor_indices", "traj_rows", "anchor_path_order") == {
                "anchor_indices": kept,
                "traj_rows": kept,
                "anchor_path_order": "preserve",
            }

    @pytest.mark.parametrize("anchors", [SIX[:3], SIX], ids=["three", "six"])
    def test_exact_is_the_shortest_path_from_its_lower_numbered_end(
        self, client, dashboard_experiment, anchors
    ):
        xy = plot_xy(dashboard_experiment, "PC1", "PC2")
        ordered = self.ordered(client, anchors, "exact")["anchor_indices"]
        assert ordered == shortest_order(xy, anchors)

    @pytest.mark.parametrize("anchors", [SIX, ELEVEN], ids=["six", "eleven"])
    def test_exact_does_not_depend_on_the_order_the_anchors_arrive_in(
        self, client, dashboard_experiment, anchors
    ):
        """Six anchors are ordered by trying every order, eleven by another solver.
        Asking again with the ordered list, as the page once did, must not turn it."""
        xy = plot_xy(dashboard_experiment, "PC1", "PC2")
        ordered = self.ordered(client, anchors, "exact")["anchor_indices"]
        inexact = self.ordered(client, anchors, "heuristic")["anchor_indices"]
        assert sorted(ordered) == sorted(anchors) and ordered[0] < ordered[-1]
        assert path_length(xy[ordered]) <= path_length(xy[inexact]) + 1e-9
        for arriving in (
            ordered,
            ordered[::-1],
            sorted(anchors),
            anchors[3:] + anchors[:3],
        ):
            assert self.ordered(client, arriving, "exact")["anchor_indices"] == ordered

    @pytest.mark.parametrize(
        "anchors", [SIX[:3], SIX, ELEVEN], ids=["three", "six", "eleven"]
    )
    def test_inexact_visits_every_anchor_once_without_crossing_its_own_path(
        self, client, dashboard_experiment, anchors
    ):
        xy = plot_xy(dashboard_experiment, "PC1", "PC2")
        ordered = self.ordered(client, anchors, "heuristic")["anchor_indices"]
        assert sorted(ordered) == sorted(anchors)
        assert crossings(xy[ordered]) == 0
        assert path_length(xy[ordered]) <= path_length(xy[anchors])

    @pytest.mark.parametrize("order", ["heuristic", "exact"])
    def test_ordering_only_rearranges_the_anchors(
        self, client, dashboard_experiment, order
    ):
        """Without added points the reply holds the same particles, once each, in the
        new order: a longer path here gave the slider positions without volumes."""
        reply = self.ordered(client, SIX, order, n_points=0)
        ordered = reply["anchor_indices"]
        assert only(reply, "traj_rows", "traj_particle_indices") == {
            "traj_rows": ordered,
            "traj_particle_indices": ordered,
        }
        np.testing.assert_allclose(reply["z_traj"], dashboard_experiment.z[ordered])

    @pytest.mark.parametrize(
        "snap", [False, True], ids=["even points", "snapped points"]
    )
    def test_added_points_follow_the_ordered_anchors(
        self, client, dashboard_experiment, snap
    ):
        exp = dashboard_experiment
        ordered = self.ordered(client, SIX, "exact")["anchor_indices"]
        reply = self.ordered(
            client, SIX, "exact", n_points=2, snap_to_nearest_particles=snap
        )
        assert reply["anchor_indices"] == ordered and len(reply["z_traj"]) == 16
        np.testing.assert_allclose(reply["z_traj"][::3], exp.z[ordered])
        if not snap:
            np.testing.assert_allclose(reply["z_traj"], legs(exp.z[ordered], 2))

    @pytest.mark.parametrize("order", ["preserve", "heuristic", "exact"])
    def test_two_anchors_stay_as_typed(self, client, order):
        assert self.ordered(client, [50, 10], order)["anchor_indices"] == [50, 10]

    def test_more_anchors_than_the_exact_solvers_take_are_still_ordered(self, client):
        """Above twenty anchors Exact falls back on the inexact tour, and the reply names
        it: the page ticks the order the reply names, so it must be Inexact's own.
        """
        anchors = list(range(0, 100, 4))[:22][::-1]
        keys = ("anchor_indices", "anchor_path_order")
        exact = only(self.ordered(client, anchors, "exact"), *keys)
        inexact = only(self.ordered(client, anchors, "heuristic"), *keys)
        assert sorted(exact["anchor_indices"]) == sorted(anchors) and exact == inexact

    @pytest.mark.parametrize("count, applied", [(20, "exact"), (21, "heuristic")])
    def test_twenty_anchors_are_the_most_ordered_exactly(self, client, count, applied):
        """The reply names the order applied, after seconds of computing at most: the
        request's own thread time, which other work on the machine does not stretch.
        """
        anchors = list(range(0, 100, 4))[:count][::-1]
        start = time.thread_time()
        reply = self.ordered(client, anchors, "exact")
        took = time.thread_time() - start
        assert (reply["anchor_path_order"], took < 10) == (applied, True), took


# ---------------------------------------------------------------------------
# Server replies: where anchors come from
# ---------------------------------------------------------------------------


class TestAnchorsFromAFile:
    """A user importing anchors from a text file on the server."""

    @staticmethod
    def imported(
        client, tmp_path: Path, text: bytes, expect: int = 200, **more
    ) -> dict:
        path = tmp_path / more.pop("name", "anchors.txt")
        path.write_bytes(text)
        body = {"server_path": str(path), "mode": "direct", "x": "z0", "y": "z1"}
        return ask(client, "trajectory_import_anchors", expect, **{**body, **more})

    @pytest.mark.parametrize(
        "text, anchors",
        [
            (b"0 5 10\n", [0, 5, 10]),
            (b"0,5;10\t12", [0, 5, 10, 12]),
            (b"\n  1  2\r\n3\n", [1, 2, 3]),
            (b"99 0", [99, 0]),
        ],
    )
    def test_indices_may_be_separated_by_spaces_commas_semicolons_or_lines(
        self, client, tmp_path, dashboard_experiment, text, anchors
    ):
        reply = self.imported(client, tmp_path, text)
        assert only(reply, "ok", "mode", "n_points", "anchor_indices", "traj_rows") == {
            "ok": True,
            "mode": "direct",
            "n_points": 0,
            "anchor_indices": anchors,
            "traj_rows": anchors,
        }
        np.testing.assert_allclose(reply["z_traj"], dashboard_experiment.z[anchors])

    def test_a_particle_listed_again_is_on_the_path_once(self, client, tmp_path):
        """A file that lists a particle again: a path visits each particle once, so it
        is on the path where the file first lists it. (It was on the path as often as
        the file listed it.)
        """
        reply = self.imported(client, tmp_path, b"0 5 0 10 5")
        assert only(reply, "anchor_indices", "traj_rows") == {
            "anchor_indices": [0, 5, 10],
            "traj_rows": [0, 5, 10],
        }

    @pytest.mark.parametrize(
        "text, message",
        [
            (b"42", "Need at least two anchor indices"),
            (b"   \n  ", "Need at least two anchor indices"),
            (b"7 7", "Need at least two different anchor indices"),
            (b"0 5 foo", "Invalid anchor index token: 'foo'"),
            (b"0 5 3.14", "Invalid anchor index token: '3.14'"),
            (
                b"\xff\xfe\xfd",
                "Anchor file must be UTF-8 text with space-delimited indices.",
            ),
            (b"0 5 100", "Anchor index 100 out of range for z embeddings [0, 100)."),
            (b"-1 0 1", "Anchor index -1 out of range for z embeddings [0, 100)."),
        ],
    )
    def test_a_file_that_cannot_be_used_is_refused_with_the_reason(
        self, client, tmp_path, text, message
    ):
        assert self.imported(client, tmp_path, text, 400)["error"] == message

    def test_only_an_existing_txt_file_is_read(self, client, tmp_path):
        other = self.imported(client, tmp_path, b"0 5", 400, name="anchors.csv")
        missing = refused(
            client, "trajectory_import_anchors", server_path=str(tmp_path / "no.txt")
        )
        folder = refused(client, "trajectory_import_anchors", server_path=str(tmp_path))
        unnamed = refused(client, "trajectory_import_anchors", x="z0", y="z1")
        assert [other["error"], missing, folder, unnamed] == [
            "select a .txt file",
            "file not found on server",
            "select a .txt file",
            "no file path provided",
        ]

    @pytest.mark.parametrize(
        "asked, n_points, path_points",
        [
            ({"n_points": 2}, 2, 7),
            ({"n_points": 100}, 20, 43),
            ({"mode": "graph", "n_points": 999}, 20, None),
        ],
        ids=["two points per leg", "at most twenty", "graph traversal"],
    )
    def test_the_imported_anchors_are_joined_as_the_page_asks(
        self, client, tmp_path, asked, n_points, path_points
    ):
        reply = self.imported(client, tmp_path, b"0 5 10", **asked)
        assert reply["n_points"] == n_points
        if path_points is None:  # along the graph: particles all the way
            rows = reply["traj_rows"]
            assert (rows[0], rows[-1], 5 in rows) == (0, 10, True)
        else:
            assert len(reply["z_traj"]) == path_points
            assert reply["traj_particle_indices"][:: n_points + 1] == [0, 5, 10]

    def test_a_visit_order_is_applied_to_the_imported_anchors(
        self, client, tmp_path, dashboard_experiment
    ):
        xy = plot_xy(dashboard_experiment, "PC1", "PC2")
        text = " ".join(str(a) for a in SIX).encode()
        reply = self.imported(
            client, tmp_path, text, x="PC1", y="PC2", anchor_path_order="exact"
        )
        assert only(reply, "anchor_indices", "anchor_path_order") == {
            "anchor_indices": shortest_order(xy, SIX),
            "anchor_path_order": "exact",
        }


class TestAnchorsFromKmeansCentres:
    """A client asking for the path through the run's k-means centres. (No page script
    asks this route any more; it answers all the same.)"""

    def test_the_path_visits_the_centres_in_the_order_of_their_volumes(
        self, client, centres
    ):
        reply = ask(client, "trajectory_kmeans_centers", **{**ANCHORS, "n_points": 2})
        assert only(reply, "anchor_indices", "kmeans_volume_ids", "n_points") == {
            "anchor_indices": centres,
            "kmeans_volume_ids": [f"kmeans:{i}" for i in range(len(centres))],
            "n_points": 2,
        }
        assert reply["traj_particle_indices"][::3] == centres

    def test_each_centre_keeps_its_volume_when_the_centres_are_reordered(
        self, client, centres, dashboard_experiment
    ):
        xy = plot_xy(dashboard_experiment, "PC1", "PC2")
        reply = ask(
            client,
            "trajectory_kmeans_centers",
            x="PC1",
            y="PC2",
            anchor_path_order="exact",
        )
        ordered = shortest_order(xy, centres)
        assert only(reply, "anchor_indices", "kmeans_volume_ids") == {
            "anchor_indices": ordered,
            "kmeans_volume_ids": [f"kmeans:{centres.index(row)}" for row in ordered],
        }

    def test_a_run_without_kmeans_centres_says_how_to_get_them(self, serve_run):
        message = refused(
            serve_run(kmeans_folder_id=99), "trajectory_kmeans_centers", **ANCHORS
        )
        assert message.startswith("No k-means centers_ind.txt at ")
        assert message.endswith("Run cryodrgn analyze with k-means first.")


class TestAnchorsJoinedLikeTypedOnes:
    """A client asking for the path through anchors from a file or the k-means centres,
    joined as typed anchors are: directly or along the neighbour graph.
    """

    @pytest.mark.parametrize("mode", ["spline", "nearest", "", None])
    @pytest.mark.parametrize(
        "route", ["trajectory_import_anchors", "trajectory_kmeans_centers"]
    )
    def test_an_unknown_way_of_joining_them_is_refused_as_for_typed_anchors(
        self, client, tmp_path, route, mode
    ):
        """ "spline", or "nearest" (the direct tab's mode for a line snapped to particles,
        which the page never sends here), gave a direct path with four points added to
        each leg. The "nearest" cases, like the others, pin the routes' rule
        (``anchor_path_fields``), which typed anchors share.
        """
        anchors = tmp_path / "anchors.txt"
        anchors.write_text("0 5 10")
        asked = {"server_path": str(anchors), "x": "z0", "y": "z1", "mode": mode}
        typed = refused(client, "trajectory_coords", **{**ANCHORS, "mode": mode})
        assert refused(client, route, **asked) == typed


class TestRandomWaypoints:
    """A user pressing "add random indices": particles not yet on the path."""

    @staticmethod
    def drawn(client, **body) -> list:
        reply = ask(client, "trajectory_random_indices", **body)
        assert reply["anchor_indices"] == reply["indices"]
        return reply["indices"]

    @pytest.mark.parametrize(
        "asked, n",
        [
            ({}, 10),
            ({"count": 3}, 3),
            ({"count": 2.9}, 2),
            ({"count": 0}, 0),
            ({"count": -4}, 0),
            ({"count": 1000}, 100),
            ({"count": 5, "exclude_indices": list(range(98))}, 2),
            ({"count": 5, "exclude_indices": [-5, 1000]}, 5),
        ],
        ids=[
            "ten by default",
            "as many as asked",
            "a fraction is cut",
            "none",
            "fewer than none",
            "all there are",
            "all that are left",
            "exclusions outside the run",
        ],
    )
    def test_distinct_particles_that_are_not_excluded(self, client, centres, asked, n):
        """``n`` drawn, or as many as there are besides the excluded particles and the
        k-means centres."""
        drawn = self.drawn(client, **asked)
        allowed = set(range(100)) - set(asked.get("exclude_indices", [])) - set(centres)
        n = min(n, len(allowed))
        assert (len(drawn), len(set(drawn)), set(drawn) <= allowed) == (n, n, True)

    def test_the_kmeans_centres_are_never_drawn(self, client, centres):
        """The centres have volumes of their own (the k-means files): a draw of all the
        particles there are leaves them out, and with only the centres left there is
        none to draw."""
        others = sorted(set(range(100)) - set(centres))
        assert sorted(self.drawn(client, count=1000)) == others
        message = refused(client, "trajectory_random_indices", exclude_indices=others)
        assert message == "No unused particle indices available to sample"

    def test_a_large_run_is_sampled_too(self, serve_run, dashboard_experiment):
        """Runs above a thousand particles are sampled by drawing and rejecting, without
        a list of every particle."""
        n, zdim = 250_000, dashboard_experiment.z.shape[1]
        client = serve_run(z=np.zeros((n, zdim), dtype=np.float32))
        drawn = self.drawn(client, count=10, exclude_indices=[0, 1, 2])
        assert len(set(drawn)) == 10 and set(drawn) <= set(range(3, n))

    @pytest.mark.parametrize(
        "asked, message",
        [
            ({"count": "ten"}, "count must be an integer."),
            ({"count": None}, "count must be an integer."),
            ({"exclude_indices": "0,1"}, "exclude_indices must be a list of integers."),
            (
                {"exclude_indices": [0, "a"]},
                "exclude_indices must be a list of integers.",
            ),
            (
                {"exclude_indices": list(range(100))},
                "No unused particle indices available to sample",
            ),
        ],
    )
    def test_what_is_wrong_with_a_request_is_said(self, client, asked, message):
        assert refused(client, "trajectory_random_indices", **asked) == message


class TestDefaultPathEnds:
    """A user opening the direct tab: the two ends the page starts its line from."""

    @staticmethod
    def ends(client, x: str, y: str) -> np.ndarray:
        r = client.get(
            "/api/default_trajectory_endpoints", query_string={"x": x, "y": y}
        )
        assert r.status_code == 200, r.get_data(as_text=True)
        return np.array([r.get_json()["start"], r.get_json()["end"]])

    @pytest.mark.parametrize(
        "x, y", [("z0", "z1"), ("PC1", "PC2"), ("PC2", "PC1"), ("UMAP1", "UMAP2")]
    )
    def test_the_ends_span_the_point_cloud_along_its_long_axis(
        self, client, dashboard_experiment, x, y
    ):
        xy = plot_xy(dashboard_experiment, x, y)
        centre = xy.mean(axis=0)
        variance, direction = np.linalg.eigh(np.cov((xy - centre).T))
        along = (xy - centre) @ direction[:, np.argmax(variance)]
        spanned = centre + np.outer(
            [along.min(), along.max()], direction[:, np.argmax(variance)]
        )
        ends = self.ends(client, x, y)
        np.testing.assert_allclose(
            sorted(map(tuple, ends)), sorted(map(tuple, spanned))
        )

    def test_a_latent_space_collapsed_to_one_point_still_gets_two_ends(
        self, serve_run, dashboard_experiment
    ):
        plot = dashboard_experiment.plot_df.assign(z0=1.0, z1=2.0)
        ends = self.ends(serve_run(plot_df=plot), "z0", "z1")
        assert ends.tolist() == [[1.0, 2.0], [1.000001, 2.0]]

    def test_a_run_without_two_finite_points_is_refused(
        self, serve_run, dashboard_experiment
    ):
        plot = dashboard_experiment.plot_df.copy()
        plot.loc[1:, "z0"] = np.nan
        r = serve_run(plot_df=plot).get("/api/default_trajectory_endpoints?x=z0&y=z1")
        assert (r.status_code, r.get_json()["error"]) == (
            400,
            "not enough finite points for default trajectory",
        )


# ---------------------------------------------------------------------------
# Server replies: files written for the user
# ---------------------------------------------------------------------------


class TestSavedFiles:
    """A user saving the latent path as text, or the rendered frames as a GIF movie."""

    @pytest.mark.parametrize(
        "named, written",
        [
            ("z-path.txt", "z-path.txt"),
            ("z-path", "z-path.txt"),
            ("new/dir/p.TXT", "new/dir/p.TXT"),
        ],
        ids=["as named", "with .txt added", "in a folder made for it"],
    )
    def test_the_latent_path_is_written_where_asked(
        self, client, tmp_path, named, written
    ):
        reply = ask(
            client,
            "trajectory_save_zpath",
            z_path_txt="1 2\n3 4\n",
            out_path=str(tmp_path / named),
        )
        assert reply == {"ok": True, "path": str(tmp_path / written)}
        assert (tmp_path / written).read_text() == "1 2\n3 4\n"

    def test_without_a_folder_the_files_go_to_the_run_folder(self, serve_run, tmp_path):
        """A name alone, or none at all (``z-path.txt``, ``trajectory.gif``)."""
        run = serve_run(workdir=str(tmp_path))
        frames = [png_b64_rgb(rgb=(10, 20, 30)), png_b64_rgb(rgb=(200, 180, 40))]
        written = [
            ask(run, "trajectory_save_zpath", z_path_txt="5 6\n")["path"],
            ask(run, "trajectory_save_zpath", z_path_txt="5 6\n", out_path="p/q")[
                "path"
            ],
            ask(run, "trajectory_save_gif", images=frames)["path"],
            ask(run, "trajectory_save_gif", images=frames, out_path="movie")["path"],
        ]
        names = ["z-path.txt", "p/q.txt", "trajectory.gif", "movie.gif"]
        assert written == [str(tmp_path / name) for name in names]
        assert all(os.path.getsize(path) for path in written)

    def test_a_latent_path_that_cannot_be_written_is_refused(self, client, tmp_path):
        (tmp_path / "taken").write_text("a file, not a folder")
        inside_a_file = str(tmp_path / "taken" / "z.txt")
        assert [
            refused(
                client, "trajectory_save_zpath", z_path_txt=12345, out_path="z.txt"
            ),
            refused(client, "trajectory_save_zpath", out_path="z.txt"),
            refused(client, "trajectory_save_zpath", z_path_txt="1\n", out_path=5),
        ] == [
            "z_path_txt must be a string",
            "z_path_txt must be a string",
            "out_path must be a string path",
        ]
        failed = ask(
            client,
            "trajectory_save_zpath",
            500,
            z_path_txt="1\n",
            out_path=inside_a_file,
        )
        assert "taken" in failed["error"]

    @pytest.mark.parametrize(
        "frames, sent_as, speed, shown_for_ms",
        [
            (2, "images", {"fps": 5}, 200),
            (3, "images", {}, 250),
            (2, "frames", {"fps": 2}, 500),
        ],
        ids=["five per second", "four per second by default", "sent as frames"],
    )
    def test_the_frames_are_written_as_a_gif_at_the_speed_asked(
        self, client, tmp_path, frames, sent_as, speed, shown_for_ms
    ):
        from PIL import Image

        colours = [(10, 20, 30), (200, 180, 40), (0, 90, 250)][:frames]
        body = {sent_as: [png_b64_rgb(rgb=c) for c in colours], **speed}
        reply = ask(
            client, "trajectory_save_gif", **body, out_path=str(tmp_path / "movie")
        )
        assert reply == {"ok": True, "path": str(tmp_path / "movie.gif")}
        with Image.open(tmp_path / "movie.gif") as movie:
            assert (movie.format, movie.n_frames, movie.info["duration"]) == (
                "GIF",
                frames,
                shown_for_ms,
            )

    @pytest.mark.parametrize(
        "asked, message",
        [
            ({"images": ["only-one"]}, "At least two frames are required."),
            ({"images": "ab"}, "images must be a list of base64 PNG strings."),
            ({}, "images must be a list of base64 PNG strings."),
            ({"images": ["a", 5]}, "each frame must be a string."),
            ({"images": ["a", "b"], "fps": "fast"}, "fps must be a number."),
            ({"images": ["a", "b"], "fps": 0}, "fps must be between 0 and 60."),
            ({"images": ["a", "b"], "fps": 61}, "fps must be between 0 and 60."),
        ],
    )
    def test_frames_that_cannot_make_a_movie_are_refused(self, client, asked, message):
        assert refused(client, "trajectory_save_gif", **asked) == message

    def test_frames_that_are_no_images_and_a_name_that_is_no_text_are_refused(
        self, client
    ):
        frames = [png_b64_rgb(rgb=(10, 20, 30)), png_b64_rgb(rgb=(200, 180, 40))]
        assert refused(client, "trajectory_save_gif", images=["!!", "??"])
        assert refused(client, "trajectory_save_gif", images=frames, out_path=7) == (
            "out_path must be a string path"
        )


# ---------------------------------------------------------------------------
# Server replies: several requests in a row
# ---------------------------------------------------------------------------


class TestTrajectoryWorkflow:
    """What the page does in a row, each request built from the reply before it."""

    def test_the_default_ends_become_a_path_whose_latents_are_saved(
        self, client, dashboard_experiment, tmp_path
    ):
        """Opening the direct tab: the default ends, a line between them snapped to
        particles, then "Save z-path". The file holds the latents of the path."""
        exp = dashboard_experiment
        xy = plot_xy(exp, "PC1", "PC2")
        ends = client.get("/api/default_trajectory_endpoints?x=PC1&y=PC2").get_json()
        path = path_for(
            client,
            mode="nearest",
            x="PC1",
            y="PC2",
            start=ends["start"],
            end=ends["end"],
            n_points=6,
        )
        rows = path["traj_rows"]
        assert (rows[0], rows[-1]) == (
            nearest_particle(xy, ends["start"]),
            nearest_particle(xy, ends["end"]),
        )
        saved = ask(
            client,
            "trajectory_save_zpath",
            z_path_txt=path["z_path_txt"],
            out_path=str(tmp_path / "z-path.txt"),
        )
        np.testing.assert_allclose(np.loadtxt(saved["path"]), exp.z[rows], rtol=1e-6)


class TestTrajectoryAnchorSaveImportRoundtrip:
    """Anchors imported from a file, joined, and their latent path saved to a file."""

    def test_the_saved_latents_are_those_of_the_imported_anchors(
        self, client, dashboard_experiment, tmp_path
    ):
        exp = dashboard_experiment
        anchors_file = tmp_path / "anchors.txt"
        anchors_file.write_text("0 5 10\n")
        imported = ask(
            client,
            "trajectory_import_anchors",
            server_path=str(anchors_file),
            mode="direct",
            x="z0",
            y="z1",
            n_points=2,
        )
        path = path_for(
            client,
            **{**ANCHORS, "anchor_indices": imported["anchor_indices"]},
            n_points=2,
        )
        assert only(path, "z_traj", "z_path_txt") == only(
            imported, "z_traj", "z_path_txt"
        )
        saved = ask(
            client,
            "trajectory_save_zpath",
            z_path_txt=path["z_path_txt"],
            out_path=str(tmp_path / "z-path-roundtrip"),
        )
        np.testing.assert_allclose(
            np.loadtxt(saved["path"]), legs(exp.z[[0, 5, 10]], 2), rtol=1e-6
        )


# ---------------------------------------------------------------------------
# Tables: shortest routes and visit orders
# ---------------------------------------------------------------------------

INF = float("inf")
# Neighbour lists as the graph traversal keeps them: per node its neighbours and their
# distances, padded with -1 and infinity.
CHAIN = ([[1, -1], [0, 2], [1, 3], [2, -1]], [[1, INF], [1, 1], [1, 1], [1, INF]])
ISLANDS = ([[1, -1], [0, -1], [3, -1], [2, -1]], [[1, INF]] * 4)
SHORT_CUT = ([[1, 2], [0, 2], [0, 1]], [[2, 1], [2, 2], [1, 2]])
DETOUR = ([[1, 2], [0, 2], [0, 1]], [[1, 5], [1, 1], [5, 1]])


@pytest.mark.parametrize(
    "graph, src, dst, route",
    [
        (CHAIN, 0, 3, [0, 1, 2, 3]),
        (CHAIN, 3, 0, [3, 2, 1, 0]),
        (CHAIN, 2, 2, [2]),
        (ISLANDS, 0, 3, None),
        (SHORT_CUT, 0, 2, [0, 2]),
        (DETOUR, 0, 2, [0, 1, 2]),
    ],
    ids=[
        "along a chain",
        "and back",
        "to itself",
        "no route between islands",
        "the direct edge when it is shorter",
        "round the long edge when that is shorter",
    ],
)
def test_shortest_route_over_a_neighbour_graph(graph, src, dst, route):
    neighbours = np.array(graph[0], dtype=np.int64)
    distances = np.array(graph[1], dtype=np.float64)
    assert _dijkstra_path_from_neighbors(neighbours, distances, src, dst) == route


def particles_at(xy) -> SimpleNamespace:
    """A run of which only the plot positions matter, on axes ``x`` and ``y``."""
    return SimpleNamespace(
        plot_df=pd.DataFrame(np.asarray(xy, float), columns=["x", "y"])
    )


def particles_on_x_axis(x_by_row: dict) -> SimpleNamespace:
    xy = np.zeros((60, 2))
    for row, x in x_by_row.items():
        xy[row, 0] = x
    return particles_at(xy)


class TestVisitOrderOfPoints:
    """The two visit orders as computations on plot positions."""

    @pytest.mark.parametrize("order", ["exact", "heuristic"])
    def test_the_corners_of_a_square_are_visited_along_three_sides(self, order):
        square = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
        visited = order_points_shortest_noncrossing_path(square, path_order=order)
        assert sorted(visited) == [0, 1, 2, 3]
        assert (crossings(square[visited]), path_length(square[visited])) == (0, 3.0)

    @pytest.mark.parametrize("seed", [0, 1, 2])
    def test_exact_finds_the_shortest_of_all_orders(self, seed):
        xy = np.random.default_rng(seed).normal(size=(30, 2))
        rows = [int(r) for r in np.random.default_rng(seed).permutation(30)[:7]]
        ordered = order_anchor_indices_for_direct_path(
            particles_at(xy), rows, "x", "y", path_order="exact"
        )
        assert ordered == shortest_order(xy, rows)


class TestPathOrderTies:
    """A path and its reverse are equally long, but their sums can round differently
    (by platform and NumPy version). The rounding must not choose the direction."""

    def test_exact_path_starts_at_the_lower_particle_index(self):
        # From 10 to 50 this path adds up to 2.4300000000000006, back to 2.43.
        exp = particles_on_x_axis(
            {
                10: 0.0,
                20: 0.03,
                30: 1.1300000000000001,
                40: 2.2300000000000004,
                50: 2.4300000000000006,
            }
        )
        ordered = order_anchor_indices_for_direct_path(
            exp, [40, 50, 20, 30, 10], "x", "y", path_order="exact"
        )
        assert ordered == [10, 20, 30, 40, 50]
        # The page may send an ordered list back with the same visit order.
        again = order_anchor_indices_for_direct_path(
            exp, ordered, "x", "y", path_order="exact"
        )
        assert again == ordered

    @pytest.mark.parametrize("n", [6, 11])  # permutation search; Held-Karp
    def test_exact_path_is_the_same_for_any_input_order(self, n):
        rng = np.random.default_rng(n)
        exp = particles_at(rng.normal(size=(40, 2)))
        anchors = [int(a) for a in rng.choice(40, size=n, replace=False)]
        ordered = order_anchor_indices_for_direct_path(
            exp, anchors, "x", "y", path_order="exact"
        )
        assert ordered[0] < ordered[-1]
        for seed in range(3):
            shuffled = [
                int(a) for a in np.random.default_rng(seed).permutation(anchors)
            ]
            assert (
                order_anchor_indices_for_direct_path(
                    exp, shuffled, "x", "y", path_order="exact"
                )
                == ordered
            )

    def test_inexact_path_keeps_the_first_start_on_a_tie(self):
        # From 50 (typed first) this path adds up to 2.500000000000001; from 10 (typed
        # last), the same path backwards, to 2.5000000000000004.
        exp = particles_on_x_axis(
            {10: 0.0, 20: 0.2, 30: 1.3, 40: 2.4000000000000004, 50: 2.5000000000000004}
        )
        ordered = order_anchor_indices_for_direct_path(
            exp, [50, 30, 20, 40, 10], "x", "y", path_order="heuristic"
        )
        assert ordered == [50, 40, 30, 20, 10]
