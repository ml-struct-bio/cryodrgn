"""The trajectory creator's volume routes, asked as the page asks them.

Decoding the points of a path for the three viewers, drawing them with ChimeraX and
saving them; the progress of a job while it runs; the volumes ``cryodrgn analyze`` left
on disk and wrote again while the dashboard runs, also in a run whose PC1 volumes are
gone; the volume viewer's routes, and where the catalog volumes are drawn on the plot; a
decode and a save in a row. Tables of the volume arithmetic of the viewers close the
file.

The GPU decode and ChimeraX are replaced by the stand-ins of
``tests/dashboard/stand_ins.py``, which write into each volume the latent vector it was
decoded for, so a reply shows which volume it puts where. They replace the decode and
the render as wholes, except in the tests of a job's progress, which put them one level
further down (``StandInJob``) so that the server's own bookkeeping of the job runs. The
tests of the volume viewer's routes (``TestVolumeRoutes``) use no stand-in: they put a
function of their own in place of the one decode and the one render they need. The
dashboard's own decode and ChimeraX code is tested in ``test_dashboard_volumes.py`` and
``test_dashboard_volume_requests.py``.

Who may ask these routes, and the path a request names, are tested in
``test_dashboard_trajectory.py``, the page as a user drives it in
``test_dashboard_trajectory_page.py``, ``test_dashboard_trajectory_viewers.py``,
``test_dashboard_trajectory_order.py``, ``test_dashboard_trajectory_overlaps.py`` and
``test_dashboard_trajectory_no_pc1_volumes.py``.
"""

from __future__ import annotations

import base64
import filecmp
import logging
import os
import threading
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from cryodrgn.dashboard import app as dash_app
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
from tests.dashboard.conftest import (
    DASHBOARD_ANALYZE_EPOCH,
    _monkeypatch_explorer_volumes_eligible,
    dashboard_linked_run,
)
from tests.dashboard.stand_ins import (
    _fake_decoder,
    _fake_renderer,
    read_identity,
    stand_in_gpu,
)
from tests.dashboard.trajectory_support import (
    ANCHORS,
    ask,
    only,
    path_for,
    refused,
)
from tests.dashboard.volumes_support import Brake, JobClock

pytestmark = pytest.mark.dashboard


VOLUME_SIZE = 16  # voxels per side of a stand-in volume
CAMERA = "1,0,0,0,0,1,0,0,0,0,1,0"  # the view the stand-in for ChimeraX reports back


def volumes_for(client, expect: int = 200, **body) -> dict:
    """What the page gets when it asks for the volumes of a path, or of a decode."""
    return ask(client, "trajectory_volumes", expect, **body)


@pytest.fixture
def client(flask_client_volumes_eligible):
    """The dashboard on the fixture run, on a machine with a GPU as far as it knows."""
    return flask_client_volumes_eligible


@pytest.fixture
def chimerax_asked() -> list:
    """What the stand-in for ChimeraX was asked to draw: the views of each call."""
    return []


@pytest.fixture
def decoding_client(client, dashboard_experiment, chimerax_asked, monkeypatch):
    """The client, with the stand-ins for the GPU decode and for ChimeraX: a volume
    holds the latent vector it was decoded for, an image names the volume it shows."""
    from cryodrgn.dashboard import particle_explorer, volume_slice_viewer

    draw = _fake_renderer(int(dashboard_experiment.z.shape[1]))

    def render(views, **kwargs):
        chimerax_asked.append(list(views))
        return draw(views, **kwargs)[0], CAMERA

    monkeypatch.setenv("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", "0")
    monkeypatch.setattr(
        particle_explorer, "_decode_z_values_to_vol_paths", _fake_decoder(VOLUME_SIZE)
    )
    monkeypatch.setattr(
        particle_explorer, "render_landscape_cycle_static_views", render
    )
    monkeypatch.setattr(
        volume_slice_viewer, "render_landscape_cycle_static_views", render
    )
    return client


def latents_shown(images, zdim: int) -> np.ndarray:
    """Per image of a reply, the latent vector of the volume it shows (NaN: none)."""
    return np.array(
        [
            [np.nan] * zdim if im is None else read_identity(im, zdim)["z"]
            for im in images
        ]
    )


def latents_saved(paths, zdim: int) -> np.ndarray:
    """Per saved ``.mrc`` file, the latent vector its volume was decoded for."""
    from cryodrgn.mrcfile import parse_mrc

    return np.array(
        [np.asarray(parse_mrc(p)[0]).reshape(-1)[2 : 2 + zdim] for p in paths]
    )


# What the stand-in images can hold of a latent coordinate (16 bits below the point).
SHOWN = dict(rtol=0, atol=2e-5)


# ---------------------------------------------------------------------------
# Server replies: decoded and rendered volumes
# ---------------------------------------------------------------------------

# Five path points: three particles and the two points between them.
FIVE = {**ANCHORS, "n_points": 1}

# What a view of the volumes may not be, for a first render and for a later one.
BAD_VIEWS = [
    ({"view_matrix": 5}, "view_matrix must be a string."),
    (
        {"view_matrix": "1,0,0"},
        "ChimeraX view matrix must contain 12 numbers (optionally prefixed with "
        "'camera').",
    ),
    ({"view_turns": "x"}, "view_turns must be a list of {axis, degrees} objects."),
    (
        {"view_turns": ["x"]},
        "view_turns entries must be objects with axis and degrees.",
    ),
    (
        {"view_turns": [{"axis": "q", "degrees": 5}]},
        "Invalid ChimeraX view rotation axis: 'q'.",
    ),
    ({"iso_level": "high"}, "iso_level must be a finite number."),
    ({"discrete_label_colors": 5}, "discrete_label_colors must be an object."),
]


class TestTrajectoryVolumes:
    """A user pressing Decode/Render, with stand-ins for the GPU and for ChimeraX. Each
    slider position must get the volume of its own path point, so every reply is read
    for which volume it puts into which slot."""

    @pytest.fixture
    def zdim(self, dashboard_experiment) -> int:
        return int(dashboard_experiment.z.shape[1])

    @staticmethod
    def rendered(client, expect: int = 200, **asked) -> dict:
        return volumes_for(
            client, expect, **{**FIVE, "render_backend": "chimerax", **asked}
        )

    def test_chimerax_images_come_back_one_per_path_point_in_path_order(
        self, decoding_client, zdim
    ):
        reply = self.rendered(decoding_client)
        path = path_for(decoding_client, **FIVE)
        np.testing.assert_allclose(
            latents_shown(reply["images"], zdim), path["z_traj"], **SHOWN
        )
        same = ("z_traj", "traj_xy", "traj_particle_indices", "anchor_indices")
        assert only(reply, *same) == only(path, *same)
        assert only(reply, "ok", "render_backend") == {
            "ok": True,
            "render_backend": "chimerax",
        }
        assert reply["iso_range"]["min"] < reply["iso_level"]

    @pytest.mark.parametrize("backend", ["chimerax", "vtk"])
    def test_the_path_comes_back_with_the_colours_the_path_route_gives(
        self, decoding_client, backend
    ):
        """The page colours the path's markers from a decode reply as from a path reply;
        with points added between the anchors, the decode reply had no colours.
        """
        coloured = {**FIVE, "color": "znorm"}
        colours = path_for(decoding_client, **coloured)["traj_marker_colors"]
        reply = volumes_for(decoding_client, **coloured, render_backend=backend)
        assert len(colours) == 5 and reply.get("traj_marker_colors") == colours

    def test_a_point_named_as_a_pc_volume_is_decoded_at_that_sample(
        self, decoding_client, zdim, dashboard_experiment
    ):
        """A PC volume of ``cryodrgn analyze`` is a latent sample (``z_values.txt``), not
        a particle: a point the page names as one is decoded at the sample, not at the
        anchor particle that stands for it on the path.
        """
        pc1 = np.loadtxt(Path(dashboard_experiment.analyze_dir, "pc1", "z_values.txt"))
        reply = self.rendered(
            decoding_client, n_points=0, catalog_volume_ids=["pc1:3", None, "pc1:7"]
        )
        wanted = [pc1[3], dashboard_experiment.z[5], pc1[7]]
        np.testing.assert_allclose(
            latents_shown(reply["images"], zdim), wanted, **SHOWN
        )
        np.testing.assert_allclose(reply["z_traj"], wanted)

    @pytest.mark.parametrize("slots", [[1, 3], [4], [3, 0]])
    def test_a_partial_decode_fills_only_the_slots_it_was_asked_for(
        self, decoding_client, zdim, slots
    ):
        """After a densify the page asks only for the points it has no volume for. Each
        image must sit at its own slot of a full-length list, in whatever order the
        slots were asked for."""
        reply = self.rendered(decoding_client, decode_indices=slots)
        expected = np.full((5, zdim), np.nan)
        expected[slots] = np.asarray(reply["z_traj"])[slots]
        np.testing.assert_allclose(
            latents_shown(reply["images"], zdim), expected, **SHOWN
        )

    @pytest.mark.parametrize(
        "asked, backend, slots",
        [
            ({}, "vtk", [0, 1, 2, 3, 4]),
            ({"render_backend": "vtk"}, "vtk", [0, 1, 2, 3, 4]),
            ({"render_backend": "slice", "decode_indices": [1, 3]}, "slice", [1, 3]),
        ],
        ids=["by default", "the 3-D viewer", "the slice viewer, two points"],
    )
    def test_the_interactive_viewers_get_each_volume_with_the_slot_it_is_for(
        self, decoding_client, asked, backend, slots
    ):
        reply = volumes_for(decoding_client, **FIVE, **asked)
        assert reply["render_backend"] == backend
        assert [v and only(v, "index", "D") for v in reply["volumes"]] == [
            {"index": slot, "D": VOLUME_SIZE} if slot in slots else None
            for slot in range(5)
        ]
        voxels = {
            np.frombuffer(base64.b64decode(v["volume_b64"]), dtype=np.float32).size
            for v in reply["volumes"]
            if v
        }
        assert voxels == {VOLUME_SIZE**3}

    @pytest.mark.parametrize(
        "asked, slots",
        [
            ({"omit_volume_transfer": True}, [0, 1, 2, 3, 4]),
            ({"cache_only": True, "decode_indices": [2, 4]}, [2, 4]),
        ],
        ids=["the whole path", "two points"],
    )
    def test_a_decode_for_later_rendering_sends_markers_instead_of_volumes(
        self, decoding_client, asked, slots
    ):
        """Decode now, render later: the volumes stay on the server and the reply only
        says which slots are decoded."""
        reply = volumes_for(decoding_client, **FIVE, **asked)
        assert only(reply, "omit_volume_transfer", "slot_indices", "volumes") == {
            "omit_volume_transfer": True,
            "slot_indices": slots,
            "volumes": [
                {"index": slot, "decoded": True} if slot in slots else None
                for slot in range(5)
            ],
        }

    @pytest.mark.parametrize("slots", [None, [1, 3]], ids=["whole path", "two points"])
    def test_decoded_volumes_can_be_fetched_rendered_again_and_saved(
        self, decoding_client, chimerax_asked, zdim, tmp_path, slots
    ):
        """One decode, then the three things a page does with its cache token. Each
        hands the volumes over in the order they were decoded and says which slider
        slots they belong to; after a partial decode that is those points only."""
        decoded = self.rendered(
            decoding_client, **({} if slots is None else {"decode_indices": slots})
        )
        token = {"volume_cache_id": decoded["volume_cache_id"]}
        slots = slots or [0, 1, 2, 3, 4]
        latents = np.asarray(decoded["z_traj"])[slots]

        fetched = volumes_for(
            decoding_client,
            **token,
            volumes_from_cache=True,
            render_backend="vtk",
        )
        assert only(fetched, "ok", "render_backend", "slot_indices") == {
            "ok": True,
            "render_backend": "vtk",
            "slot_indices": slots,
        }
        assert [v["index"] for v in fetched["volumes"]] == slots

        turned = [{"axis": "x", "degrees": 90.0}]
        again = volumes_for(
            decoding_client,
            **token,
            chimerax_rerender_only=True,
            render_backend="chimerax",
            view_turns=turned,
            iso_level=0.5,
            volume_colors=["#a0", "#a1", "#a2", "#a3", "#a4"],
        )
        assert only(
            again, "slot_indices", "view_turns", "iso_level", "view_matrix"
        ) == {
            "slot_indices": slots,
            "view_turns": turned,
            "iso_level": 0.5,
            "view_matrix": CAMERA,
        }
        np.testing.assert_allclose(
            latents_shown(again["images"], zdim), latents, **SHOWN
        )
        # The page sends a colour per path point; each volume takes that of its slot.
        assert [
            (v.volume_color, v.volume_level, v.view_turns) for v in chimerax_asked[-1]
        ] == [(f"#a{slot}", 0.5, [("x", 90.0)]) for slot in slots]

        out = tmp_path / "out"
        saved = ask(
            decoding_client, "trajectory_save_volumes", **token, out_dir=str(out)
        )
        names = [f"trajectory_volume_{i:03d}.mrc" for i in range(1, len(slots) + 1)]
        assert saved == {
            "ok": True,
            "out_dir": str(out),
            "n_saved": len(slots),
            "files": [str(out / name) for name in names],
        }
        np.testing.assert_allclose(
            latents_saved(saved["files"], zdim), latents, rtol=1e-6
        )

    def test_the_cached_volumes_come_in_replies_that_a_page_can_read(
        self, decoding_client, monkeypatch
    ):
        """Seven volumes, three to a reply (a page reads a reply into one string, and
        V8 makes none longer than 47 volumes of 128 px): each reply says where the next
        begins, and the replies hold every volume once, in its slot. (One reply held
        them all.)
        """
        from cryodrgn.dashboard import volume_slice_viewer

        one = 4 * ((4 * VOLUME_SIZE**3 + 2) // 3)  # a volume's base64 characters
        monkeypatch.setattr(volume_slice_viewer, "VOLUME_REPLY_CHARS", 3 * one)
        body = dict(ANCHORS, n_points=2, render_backend="vtk")
        decoded = volumes_for(decoding_client, **body, omit_volume_transfer=True)
        from_cache = dict(volumes_from_cache=True, **only(decoded, "volume_cache_id"))
        replies = [volumes_for(decoding_client, **body, **from_cache)]
        while "next" in replies[-1]:
            first = replies[-1]["next"]
            replies.append(volumes_for(decoding_client, **from_cache, first=first))

        assert {
            "replies": [
                (r.get("first"), len(r["volumes"]), r.get("total")) for r in replies
            ],
            "slots": [v["index"] for r in replies for v in r["volumes"]],
            "slot_indices": [i for r in replies for i in r["slot_indices"]],
            "most characters": max(
                sum(len(v["volume_b64"]) for v in r["volumes"]) for r in replies
            ),
        } == {
            "replies": [(0, 3, 7), (3, 3, 7), (6, 1, 7)],
            "slots": list(range(7)),
            "slot_indices": list(range(7)),
            "most characters": 3 * one,
        }

    @pytest.mark.parametrize(
        "first, message",
        [
            (-1, "first must be a whole number, 0 or more."),
            ("2", "first must be a whole number, 0 or more."),
            (5, "first must be from 0 to 4."),
        ],
        ids=["below 0", "not a number", "past the last volume"],
    )
    def test_cached_volumes_from_one_that_is_not_there_are_refused(
        self, decoding_client, first, message
    ):
        token = self.rendered(decoding_client)["volume_cache_id"]
        asked = dict(volume_cache_id=token, volumes_from_cache=True, first=first)
        assert volumes_for(decoding_client, 400, **asked) == {"error": message}

    def test_the_view_the_user_turned_to_is_the_one_chimerax_is_given(
        self, decoding_client, chimerax_asked
    ):
        matrix = "1,0,0,0,0,1,0,0,0,0,1,0"
        self.rendered(decoding_client, view_matrix=matrix)
        assert {v.view_matrix_camera for v in chimerax_asked[-1]} == {matrix}

    @pytest.mark.parametrize(
        "asked, coloured",
        [
            ({"color": "znorm"}, [0, None, 1, None, 2]),
            ({"color": "znorm", "color_volumes": False}, [None] * 5),
            ({"color": "znorm", "color_volumes": "off"}, [None] * 5),
            ({"color": "none"}, [None] * 5),
            ({}, [None] * 5),
            ({"color": "znorm", "decode_indices": [0, 3, 4]}, [0, None, 2]),
            (
                {
                    "color": "znorm",
                    "volume_colors": ["#111111", None, "#333333", "", "#5"],
                },
                ["#111111", None, "#333333", None, "#5"],
            ),
            (
                {
                    "volume_colors": ["#1", None, "#3", "", "#5"],
                    "decode_indices": [2, 4],
                },
                ["#3", "#5"],
            ),
            ({"color": "znorm", "decode_indices": [1, 3]}, [None, None]),
            (
                {"volume_colors": ["#1", "#2", "#3"], "decode_indices": [1, 4]},
                ["#2", None],
            ),
            ({"volume_colors": [None, "", None, None, None]}, [None] * 5),
            (
                {
                    "color": "labels",
                    "discrete_label_colors": dict.fromkeys("123456", "#0a0b0c"),
                },
                ["#0a0b0c", None, "#0a0b0c", None, "#0a0b0c"],
            ),
        ],
        ids=[
            "by covariate",
            "switched off",
            "switched off, as text",
            "no covariate",
            "nothing asked",
            "by covariate, some points",
            "colours the page sends",
            "colours the page sends, some points",
            "by covariate, only points between particles",
            "colours for fewer points than the path has",
            "no colour among those the page sends",
            "class colours the user picked",
        ],
    )
    def test_each_volume_is_drawn_in_the_colour_of_its_path_point(
        self, decoding_client, chimerax_asked, asked, coloured
    ):
        """A number stands for the plot colour of that anchor. A volume decoded for a
        particle is drawn in the particle's colour, one between particles in ChimeraX's
        own; when some points are decoded, each still gets the colour of its slot."""
        anchors = path_for(decoding_client, **ANCHORS, color="znorm")[
            "traj_marker_colors"
        ]
        self.rendered(decoding_client, **asked)
        assert [v.volume_color for v in chimerax_asked[-1]] == [
            anchors[c] if isinstance(c, int) else c for c in coloured
        ]

    @pytest.mark.parametrize(
        "path",
        [
            {
                "mode": "nearest",
                "x": "UMAP1",
                "y": "UMAP2",
                "start": [0, 0],
                "end": [9, 5],
            },
            {**ANCHORS, "mode": "graph", "max_neighbors": 20, "avg_neighbors": 20},
        ],
        ids=["snapped to particles", "along the graph"],
    )
    def test_a_path_of_particles_comes_with_a_thumbnail_of_each(
        self, decoding_client, zdim, dashboard_experiment, path
    ):
        reply = volumes_for(decoding_client, **path, render_backend="chimerax")
        rows = reply["traj_rows"]
        assert [read_identity(im, zdim)["row"] for im in reply["images"]] == rows
        assert len(reply["particle_thumbs"]) == len(rows) and all(
            reply["particle_thumbs"]
        )
        np.testing.assert_allclose(reply["z_traj"], dashboard_experiment.z[rows])

    @pytest.mark.parametrize(
        "asked, message",
        [
            (
                {"render_backend": "pdf"},
                "render_backend must be vtk, slice, or chimerax.",
            ),
            ({"decode_job_id": 5}, "decode_job_id must be a string."),
            ({"decode_job_total": "all"}, "decode_job_total must be an integer."),
            ({"chimerax_cpus": "many"}, "chimerax_cpus must be an integer."),
            ({"decode_indices": [0, 5]}, "decode_indices out of range: 5"),
            ({"decode_indices": [-1]}, "decode_indices out of range: -1"),
            (
                {"decode_indices": []},
                "decode_indices must be a non-empty list of integers.",
            ),
            (
                {"decode_indices": "1"},
                "decode_indices must be a non-empty list of integers.",
            ),
            (
                {"catalog_volume_ids": ["pc1:0"]},
                "catalog_volume_ids must name one volume (or null) per trajectory "
                "point.",
            ),
            *BAD_VIEWS,
        ],
    )
    def test_what_is_wrong_with_a_decode_request_is_said(
        self, decoding_client, asked, message
    ):
        """Refused with the reason. (A count of CPUs that was not an integer was refused
        in Python's words.)
        """
        assert self.rendered(decoding_client, 400, **asked)["error"] == message

    @pytest.mark.parametrize("asked, message", BAD_VIEWS)
    def test_what_is_wrong_with_a_request_to_render_again_is_said(
        self, decoding_client, asked, message
    ):
        token = self.rendered(decoding_client)["volume_cache_id"]
        again = {"volume_cache_id": token, "chimerax_rerender_only": True, **asked}
        assert self.rendered(decoding_client, 400, **again)["error"] == message

    @pytest.mark.parametrize(
        "token, message",
        [
            ("from-before-a-restart", "Unknown or expired volume cache id."),
            ("", "Missing volume_cache_id. Generate volumes first."),
        ],
        ids=["unknown token", "no token"],
    )
    def test_a_page_that_outlived_its_volumes_is_told_to_decode_again(
        self, decoding_client, tmp_path, token, message
    ):
        """A token is unknown after the server was restarted, and after its volumes made
        room for newer ones."""
        held = {"volume_cache_id": token}
        assert [
            self.rendered(decoding_client, 400, **held, chimerax_rerender_only=True),
            volumes_for(
                decoding_client,
                400,
                **held,
                volumes_from_cache=True,
            ),
            ask(
                decoding_client,
                "trajectory_save_volumes",
                400,
                **held,
                out_dir=str(tmp_path),
            ),
        ] == [{"error": message}] * 3

    def test_saving_needs_a_folder_that_can_be_written_to(
        self, decoding_client, tmp_path
    ):
        token = {"volume_cache_id": self.rendered(decoding_client)["volume_cache_id"]}
        (tmp_path / "taken").write_text("a file, not a folder")
        inside_a_file = str(tmp_path / "taken" / "volumes")
        assert refused(decoding_client, "trajectory_save_volumes", **token) == (
            "Choose an output folder."
        )
        failed = ask(
            decoding_client,
            "trajectory_save_volumes",
            500,
            **token,
            out_dir=inside_a_file,
        )
        assert "taken" in failed["error"]

    @pytest.mark.parametrize(
        "volume_order, saved",
        [
            (None, [0, 1, 2, 3, 4]),
            ([4, 3, 2, 1, 0], [4, 3, 2, 1, 0]),
            ([3, 1, 4, 0, 2], [3, 1, 4, 0, 2]),
            ([2, 0], [2, 0]),
            ([0, 0, 1], [0, 0, 1]),
        ],
        ids=[
            "not given",
            "the path reversed",
            "another visit order",
            "two of them",
            "one of them twice",
        ],
    )
    def test_the_volumes_are_saved_in_the_order_the_page_gives(
        self, decoding_client, zdim, tmp_path, volume_order, saved
    ):
        """After a Reverse or a visit order the page lists the decode's volumes in the
        order of its path, each by its place in the decode (``volume_order``): file i
        is the i-th of them, and a volume the path visits twice (one particle at two of
        its points) is written for both. Without the list, the files follow the decode.
        """
        decoded = self.rendered(decoding_client)
        out = tmp_path / "out"
        ordered = {} if volume_order is None else {"volume_order": volume_order}
        reply = ask(
            decoding_client,
            "trajectory_save_volumes",
            volume_cache_id=decoded["volume_cache_id"],
            out_dir=str(out),
            **ordered,
        )
        names = [f"trajectory_volume_{i:03d}.mrc" for i in range(1, len(saved) + 1)]
        assert only(reply, "n_saved", "files") == {
            "n_saved": len(saved),
            "files": [str(out / name) for name in names],
        }
        np.testing.assert_allclose(
            latents_saved(reply["files"], zdim),
            np.asarray(decoded["z_traj"])[saved],
            rtol=1e-6,
        )

    @pytest.mark.parametrize(
        "volume_order",
        [
            "4,3,2,1,0",
            [],
            [0, 5],
            [-1, 0],
            [True, False],
            [0.0, 1.0],
            ["pc9:0", 0],
            ["PC1·1", 0],
        ],
        ids=[
            "text",
            "empty",
            "past the last volume",
            "negative",
            "booleans",
            "fractions",
            "no volume of cryodrgn analyze",
            "a volume's label",
        ],
    )
    def test_an_order_of_other_than_the_decoded_volumes_is_refused(
        self, decoding_client, tmp_path, volume_order
    ):
        token = {"volume_cache_id": self.rendered(decoding_client)["volume_cache_id"]}
        out = tmp_path / "out"
        message = refused(
            decoding_client,
            "trajectory_save_volumes",
            **token,
            out_dir=str(out),
            volume_order=volume_order,
        )
        assert (message, out.exists()) == (
            "volume_order must be a list of numbers of cached volumes (0 to 4) and ids "
            "of volumes of cryodrgn analyze.",
            False,
        )

    @pytest.mark.parametrize(
        "decoded_on", ["their grid", "another grid", "another pixel"]
    )
    def test_volumes_of_cryodrgn_analyze_are_saved_as_analyze_wrote_them(
        self,
        decoding_client,
        dashboard_experiment,
        zdim,
        tmp_path,
        monkeypatch,
        decoded_on,
    ):
        """A path that shows volumes of cryodrgn analyze (the PC1 volumes at the ends of
        the direct tab's line): the page names each by its id in its place, and the
        server copies its file there, once it finds it on the grid and at the pixel
        size of the decoded volumes. On another grid or at another pixel size they would
        be maps of another kind on one path: nothing is written, and the reply says
        why. (They were not written, and the files after them took their numbers.)
        """
        from cryodrgn.dashboard import particle_explorer
        from cryodrgn.mrcfile import MRCHeader

        catalog = {
            entry["id"]: entry
            for entry in discover_analyze_volume_catalog(dashboard_experiment)
        }
        first, last = catalog["pc1:0"], catalog["pc1:9"]
        header = MRCHeader.parse(first["path"])
        grid, apix = int(header.fields["nx"]), header.apix
        made = {
            "their grid": (grid, apix),
            "another grid": (VOLUME_SIZE, apix),
            "another pixel": (grid, 2 * apix),
        }[decoded_on]
        monkeypatch.setattr(
            particle_explorer, "_decode_z_values_to_vol_paths", _fake_decoder(*made)
        )
        decoded = self.rendered(decoding_client)
        out = tmp_path / "out"
        order = {"volume_order": ["pc1:0", 1, 2, 3, "pc1:9"]}
        asked = dict(volume_cache_id=decoded["volume_cache_id"], out_dir=str(out))

        if decoded_on == "their grid":
            reply = ask(decoding_client, "trajectory_save_volumes", **asked, **order)
            files = reply["files"]
            assert {
                "n_saved": reply["n_saved"],
                "ends": [
                    filecmp.cmp(files[0], first["path"], shallow=False),
                    filecmp.cmp(files[-1], last["path"], shallow=False),
                ],
            } == {"n_saved": 5, "ends": [True, True]}
            np.testing.assert_allclose(
                latents_saved(files[1:-1], zdim),
                np.asarray(decoded["z_traj"])[1:4],
                rtol=1e-6,
            )
        else:
            size = f"{grid}x{grid}x{grid} voxels of {apix:g} Å"
            other = "x".join([str(made[0])] * 3) + f" of {made[1]:g} Å"
            message = refused(
                decoding_client, "trajectory_save_volumes", **asked, **order
            )
            assert (message, out.exists()) == (
                f"The volume of cryodrgn analyze for {first['title']} is {size}, the "
                f"decoded volumes {other}: they cannot be saved as one path.",
                False,
            )

    @staticmethod
    def two_points_decoded(client) -> dict:
        """A first decode, of the second and the fourth of the five path points."""
        return volumes_for(
            client, **FIVE, omit_volume_transfer=True, decode_indices=[1, 3]
        )

    @pytest.mark.parametrize(
        "again, kept, at, cache",
        [
            ([0, 4], [0, 1], [1, 3], {"kept": [0, 1], "slots": [1, 3, 0, 4]}),
            ([0, 2], [1, 0], [4, -1], {"kept": [1, 0], "slots": [4, -1, 0, 2]}),
            ([1, 4], [0, 1], [1, 3], {"kept": [1], "slots": [3, 1, 4]}),
        ],
        ids=["where they were", "one moved, one off the path", "one decoded again"],
    )
    def test_a_decode_keeps_volumes_of_the_decode_before_it(
        self, decoding_client, zdim, tmp_path, again, kept, at, cache
    ):
        """A page decodes the points it has no volume for and names the volumes it
        keeps, each with its slot now: the new decode's cache holds those, then its
        own, also once the older cache is gone, so the page can draw and save every
        volume of its path. (The cache of a second decode held that decode's volumes
        only: a Rotate drew those, and Save wrote those.)
        """
        from cryodrgn.dashboard import particle_explorer

        first = self.two_points_decoded(decoding_client)
        second = volumes_for(
            decoding_client,
            **FIVE,
            omit_volume_transfer=True,
            decode_indices=again,
            keep_volume_cache_id=first["volume_cache_id"],
            keep_cache_indices=kept,
            keep_slot_indices=at,
        )
        with particle_explorer._VOL_CACHE_LOCK:
            particle_explorer._vol_cache_evict_unlocked(first["volume_cache_id"])

        token = only(second, "volume_cache_id")
        drawn = self.rendered(decoding_client, **token, chimerax_rerender_only=True)
        saved = ask(
            decoding_client,
            "trajectory_save_volumes",
            **token,
            out_dir=str(tmp_path / "out"),
        )
        assert {
            "decoded": second["slot_indices"],
            "kept": second["kept_cache_indices"],
            "slots": second["cache_slot_indices"],
            "drawn": drawn["slot_indices"],
        } == {"decoded": again, **cache, "drawn": cache["slots"]}
        # Each volume is the one decoded for its point: a kept one, for the point of
        # the first decode it was.
        points = [[1, 3][i] for i in cache["kept"]] + again
        latents = np.asarray(second["z_traj"])[points]
        np.testing.assert_allclose(
            latents_shown(drawn["images"], zdim), latents, **SHOWN
        )
        np.testing.assert_allclose(
            latents_saved(saved["files"], zdim), latents, rtol=1e-6
        )

    @pytest.mark.parametrize(
        "asked, message",
        [
            ({"keep_volume_cache_id": 5}, "keep_volume_cache_id must be a string."),
            (
                {"keep_volume_cache_id": "from-before-a-restart"},
                "Unknown or expired volume cache id.",
            ),
            (
                {"keep_cache_indices": [0]},
                "keep_cache_indices and keep_slot_indices must be lists of one length.",
            ),
            (
                {"keep_cache_indices": [0, 0]},
                "keep_cache_indices must be a list of distinct numbers of cached "
                "volumes (0 to 1).",
            ),
            (
                {"keep_cache_indices": [0, 2]},
                "keep_cache_indices must be a list of distinct numbers of cached "
                "volumes (0 to 1).",
            ),
            (
                {"keep_slot_indices": [1, 1]},
                "keep_slot_indices must give each kept volume its slot on the path "
                "(0 to 4, each once), or -1.",
            ),
            (
                {"keep_slot_indices": [1, 5]},
                "keep_slot_indices must give each kept volume its slot on the path "
                "(0 to 4, each once), or -1.",
            ),
            (
                {"keep_slot_indices": [1, "3"]},
                "keep_slot_indices must give each kept volume its slot on the path "
                "(0 to 4, each once), or -1.",
            ),
        ],
        ids=[
            "a token that is no text",
            "an unknown token",
            "a slot for every volume but one",
            "a volume twice",
            "past the last volume",
            "two volumes in one slot",
            "past the last slot",
            "a slot as text",
        ],
    )
    def test_what_is_wrong_with_the_volumes_a_decode_is_to_keep_is_said(
        self, decoding_client, asked, message
    ):
        first = self.two_points_decoded(decoding_client)
        keep = {
            "keep_volume_cache_id": first["volume_cache_id"],
            "keep_cache_indices": [0, 1],
            "keep_slot_indices": [1, 3],
            **asked,
        }
        refusal = volumes_for(decoding_client, 400, **FIVE, decode_indices=[0], **keep)
        assert refusal == {"error": message}

    def test_a_decode_that_fails_leaves_the_volumes_it_was_to_keep(
        self, decoding_client, monkeypatch, caplog
    ):
        """The kept volumes wait in a folder of their own while the decode runs. After
        a decode that failed the folder is gone, and the older cache has its volumes.
        """
        from cryodrgn.dashboard import particle_explorer, tempdirs

        first = self.two_points_decoded(decoding_client)
        token = only(first, "volume_cache_id")

        def fail(*args, **kwargs):
            raise RuntimeError("out of memory")

        monkeypatch.setattr(particle_explorer, "_decode_z_values_to_vol_paths", fail)
        caplog.set_level(logging.CRITICAL, logger="cryodrgn.dashboard.routes_analysis")
        failed = volumes_for(
            decoding_client,
            500,
            **FIVE,
            decode_indices=[0],
            keep_volume_cache_id=first["volume_cache_id"],
            keep_cache_indices=[0, 1],
            keep_slot_indices=[1, 3],
        )
        waiting = [
            name
            for name in os.listdir(tempdirs.session_root())
            if name.startswith("cryodrgn_trajectory_kept_")
        ]
        drawn = self.rendered(decoding_client, **token, chimerax_rerender_only=True)
        assert (failed, waiting, drawn["slot_indices"]) == (
            {"error": "out of memory"},
            [],
            [1, 3],
        )

    @pytest.mark.parametrize("drawn", [[3, 0], [2]], ids=["two of them", "one"])
    def test_some_of_the_decoded_volumes_are_drawn_again(
        self, decoding_client, chimerax_asked, zdim, drawn
    ):
        """A page has the volumes of its path drawn, each named by its place in the
        decode: those added to a path, and after a Rotate those still on it. The
        images come in the order asked, each in the colour sent for it.
        """
        decoded = self.rendered(decoding_client)
        colours = [f"#a{i}" for i in drawn]
        again = self.rendered(
            decoding_client,
            volume_cache_id=decoded["volume_cache_id"],
            chimerax_rerender_only=True,
            cache_indices=drawn,
            volume_colors=colours,
        )
        assert only(again, "cache_indices", "slot_indices") == {
            "cache_indices": drawn,
            "slot_indices": drawn,
        }
        np.testing.assert_allclose(
            latents_shown(again["images"], zdim),
            np.asarray(decoded["z_traj"])[drawn],
            **SHOWN,
        )
        assert [v.volume_color for v in chimerax_asked[-1]] == colours

    @pytest.mark.parametrize(
        "cache_indices",
        ["3,0", [], [0, 0, 1], [0, 5], [-1, 0], [True, False], [0.0, 1.0]],
        ids=[
            "text",
            "empty",
            "a volume twice",
            "past the last volume",
            "negative",
            "booleans",
            "fractions",
        ],
    )
    def test_a_render_of_other_than_the_decoded_volumes_is_refused(
        self, decoding_client, chimerax_asked, cache_indices
    ):
        token = {"volume_cache_id": self.rendered(decoding_client)["volume_cache_id"]}
        drawn_before = len(chimerax_asked)
        again = {
            **token,
            "chimerax_rerender_only": True,
            "cache_indices": cache_indices,
        }
        assert (self.rendered(decoding_client, 400, **again), len(chimerax_asked),) == (
            {
                "error": "cache_indices must be a list of distinct numbers of cached "
                "volumes (0 to 4)."
            },
            drawn_before,
        )

    def test_a_missing_chimerax_is_told_apart_from_other_failures(
        self, decoding_client, monkeypatch, caplog
    ):
        """Status 503 with ``need_chimerax`` makes the page offer to set the path to
        ChimeraX; anything else is shown as an error of the server."""
        from cryodrgn.dashboard import particle_explorer
        from cryodrgn.dashboard.chimerax_animation import ChimeraxUnavailableError

        caplog.set_level(logging.CRITICAL, logger="cryodrgn.dashboard.routes_analysis")

        def reply_when_rendering_raises(error, status: int) -> dict:
            def render(views, **kwargs):
                raise error

            monkeypatch.setattr(
                particle_explorer, "render_landscape_cycle_static_views", render
            )
            return self.rendered(decoding_client, status)

        missing = ChimeraxUnavailableError("ChimeraX not found.")
        assert reply_when_rendering_raises(missing, 503) == {
            "error": "ChimeraX not found.",
            "need_chimerax": True,
        }
        assert reply_when_rendering_raises(RuntimeError("it crashed"), 500) == {
            "error": "it crashed"
        }


class StandInJob:
    """The stand-ins one level further down, at the two calls a job makes per volume, so
    that the server's own bookkeeping of the job runs: its count of volumes decoded and
    rendered, and the images it hands out while the job goes on. The decode is the
    stand-in GPU's, in the dashboard's decode workers.

    ``during`` collects what the polling routes answered at chosen moments of a job."""

    def __init__(self, app_client, zdim: int, job_id: str, gpu) -> None:
        self.client = app_client
        self.job_id = job_id
        self.during: dict = {}
        self.first_image_handed_out = threading.Event()
        self._gpu = gpu
        self._draw = _fake_renderer(zdim)
        self._renders = 0
        self._counting = threading.Lock()

    def poll(self, route: str) -> dict:
        """Ask a polling route from a thread of its own, as a browser does mid-job."""
        answer = []

        def get() -> None:
            with self.client.application.test_client() as browser:
                r = browser.get(f"/api/{route}", query_string={"job_id": self.job_id})
                answer.append({"status": r.status_code, **r.get_json()})

        thread = threading.Thread(target=get)
        thread.start()
        thread.join()
        return answer[0]

    def decode(self, **body) -> dict:
        """The volumes of a path, asked for as the page asks: the decode is held at its
        first volume until a poll has said how far the job is (``during``,
        ``"decoding"``).
        """
        brake = self._gpu.hold = Brake()

        def poll_then_let_go() -> None:
            try:
                brake.arrived(1)
                self.during["decoding"] = self.poll(
                    "trajectory_volumes_decode_progress"
                )
            finally:
                brake.let_through(100)

        polling = threading.Thread(target=poll_then_let_go)
        polling.start()
        try:
            return volumes_for(self.client, **body, decode_job_id=self.job_id)
        finally:
            brake.wake()  # in case the request ended before its first volume
            polling.join(60)
            self._gpu.hold = None

    def render_one(self, mrc_path, out_png, dpi=100, **view):
        """The first image is drawn at once. The second waits until the server has put
        the first among the job's partial results, then asks what a page would see."""
        with self._counting:
            self._renders += 1
            turn = self._renders
        if turn == 1:
            self.during["first render"] = self.poll("trajectory_volumes_partial")
        elif turn == 2:
            assert self.first_image_handed_out.wait(30), "the first image never arrived"
            self.during["second render"] = self.poll("trajectory_volumes_partial")
            self.during["progress"] = self.poll("trajectory_volumes_decode_progress")
        self._draw([SimpleNamespace(mrc_path=mrc_path, out_png=out_png)])

    def install(self, monkeypatch) -> "StandInJob":
        from cryodrgn.dashboard import particle_explorer

        hand_out = particle_explorer.volume_job_partial_set_image

        def hand_out_and_tell(token, index, png_bytes):
            hand_out(token, index, png_bytes)
            self.first_image_handed_out.set()

        monkeypatch.delenv("CRYODRGN_DASHBOARD_VOLUME_PIPELINE", raising=False)
        monkeypatch.setattr(particle_explorer, "render_static_png", self.render_one)
        monkeypatch.setattr(
            particle_explorer, "volume_job_partial_set_image", hand_out_and_tell
        )
        return self


class TestTrajectoryVolumeJobPolling:
    """The page polls these two routes for the whole length of a decode or render, to
    draw its progress line and to fill slider positions as their images arrive. Outside
    a job's lifetime they answer 200 with ``ok: false``, not an error status, so that an
    early or late poll leaves no error in the browser's console."""

    ROUTES = ["trajectory_volumes_decode_progress", "trajectory_volumes_partial"]

    @pytest.fixture
    def job(self, client, dashboard_experiment, dashboard_workdir, monkeypatch):
        zdim = int(dashboard_experiment.z.shape[1])
        with stand_in_gpu(dashboard_workdir) as gpu:
            yield StandInJob(client, zdim, "job-7", gpu).install(monkeypatch)

    @pytest.mark.parametrize("route", ROUTES)
    @pytest.mark.parametrize("query", [{}, {"job_id": ""}, {"job_id": "   "}])
    def test_a_poll_without_a_job_id_is_a_client_error(self, client, route, query):
        r = client.get(f"/api/{route}", query_string=query)
        assert (r.status_code, r.get_json()) == (
            400,
            {"ok": False, "error": "Missing job_id."},
        )

    @pytest.mark.parametrize(
        "route, message",
        [
            (ROUTES[0], "Unknown or expired decode job."),
            (ROUTES[1], "Unknown or expired volume job."),
        ],
    )
    def test_an_unknown_job_answers_ok_false_rather_than_an_error_status(
        self, client, route, message
    ):
        r = client.get(f"/api/{route}", query_string={"job_id": "expired"})
        assert (r.status_code, r.get_json()) == (200, {"ok": False, "error": message})

    def test_a_job_never_ended_is_let_go_when_another_begins_a_day_on(
        self, client, monkeypatch
    ):
        """A job is known until the route that began it ends it, however long it runs
        (it was forgotten ten minutes after it began). One that was never ended would be
        kept for ever: the server lets it go when another job begins, a day on.
        """
        from cryodrgn.dashboard import particle_explorer, volume_caches

        clock = JobClock(monkeypatch)
        polled = "/api/trajectory_volumes_decode_progress?job_id=never-ended"
        particle_explorer.volume_job_progress_register("never-ended", 5, 1, "decode")
        try:
            clock.ahead = volume_caches.STALE_JOB_S + 60.0
            a_day_on = client.get(polled).get_json()["ok"]
            particle_explorer.volume_job_progress_register("another", 1, 1, "decode")
            particle_explorer.volume_job_progress_unregister("another")
            after_another = client.get(polled).get_json()["ok"]
        finally:
            particle_explorer.volume_job_progress_unregister("never-ended")
        assert (a_day_on, after_another) == (True, False)

    def test_a_decode_for_the_viewers_reports_how_far_it_is_until_it_ends(self, job):
        """Polled before the first volume is written: five to decode, none done."""
        reply = job.decode(**FIVE)
        assert len(reply["volumes"]) == 5
        assert job.during["decoding"] == {
            "status": 200,
            "ok": True,
            "phase": "decode",
            "total": 5,
            "done": 0,
            "percent": 0.0,
            "workers": 1,
            "n_gpus": 1,
            "rerender": False,
        }
        after = job.poll("trajectory_volumes_decode_progress")
        assert after == {
            "status": 200,
            "ok": False,
            "error": "Unknown or expired decode job.",
        }

    def test_images_are_handed_out_slot_by_slot_while_a_job_renders(
        self, job, dashboard_experiment
    ):
        """Two points of five are decoded and rendered. While the second image is being
        drawn, a poll returns the first one with the slider slot it belongs to, which
        is where the page then shows it."""
        zdim = int(dashboard_experiment.z.shape[1])
        reply = volumes_for(
            job.client,
            **FIVE,
            render_backend="chimerax",
            decode_indices=[1, 3],
            decode_job_id=job.job_id,
            chimerax_cpus=4,
        )
        early, later = job.during["first render"], job.during["second render"]
        assert only(early, "ok", "total", "complete", "render_done", "images") == {
            "ok": True,
            "total": 5,
            "complete": False,
            "render_done": 0,
            "images": [],
        }
        assert only(later, "ok", "total", "complete", "render_done", "decode_done") == {
            "ok": True,
            "total": 5,
            "complete": False,
            "render_done": 1,
            "decode_done": 2,
        }
        (first,) = later["images"]
        assert first["index"] in (1, 3)
        np.testing.assert_allclose(
            read_identity(first["b64"], zdim)["z"],
            reply["z_traj"][first["index"]],
            **SHOWN,
        )
        assert first["b64"] == reply["images"][first["index"]]
        assert only(job.during["progress"], "ok", "phase", "total", "decode_done") == {
            "ok": True,
            "phase": "pipeline",
            "total": 2,
            "decode_done": 2,
        }
        assert job.during["progress"]["render_done"] in (0, 1)
        after = [job.poll(route)["ok"] for route in self.ROUTES]
        assert after == [False, False], "a finished job must stop answering"

    def test_a_render_of_the_whole_path_ends_with_every_image_in_its_slot(
        self, job, dashboard_experiment
    ):
        zdim = int(dashboard_experiment.z.shape[1])
        reply = volumes_for(
            job.client,
            **FIVE,
            render_backend="chimerax",
            decode_job_id=job.job_id,
            decode_job_total=9,
            chimerax_cpus=4,
        )
        np.testing.assert_allclose(
            latents_shown(reply["images"], zdim), reply["z_traj"], **SHOWN
        )
        # The page may count a larger job than this request (volumes from the catalog).
        assert only(job.during["progress"], "phase", "total") == {
            "phase": "pipeline",
            "total": 9,
        }
        assert job.during["second render"]["total"] == 5

    @pytest.mark.parametrize(
        "drawn, phase",
        [({}, "decode"), ({"render_backend": "chimerax"}, "pipeline")],
        ids=["for the viewers", "decoded and drawn"],
    )
    def test_one_volume_is_said_to_be_decoded_on_one_gpu_of_two(
        self, client, dashboard_experiment, dashboard_workdir, monkeypatch, drawn, phase
    ):
        zdim = int(dashboard_experiment.z.shape[1])
        with stand_in_gpu(dashboard_workdir, gpus=2) as gpu:
            job = StandInJob(client, zdim, "job-1", gpu).install(monkeypatch)
            job.decode(**FIVE, decode_indices=[1], chimerax_cpus=4, **drawn)
        assert only(job.during["decoding"], "phase", "total", "n_gpus") == {
            "phase": phase,
            "total": 1,
            "n_gpus": 1,
        }


# ---------------------------------------------------------------------------
# Server replies: the volumes that ``cryodrgn analyze`` left on disk, also in a run
# whose PC1 volumes are gone
# ---------------------------------------------------------------------------


def _copy_run_without_pc1_volumes(src: str, dst: Path, *, keep_z_values: bool) -> str:
    """Copy the fixture run without ``analyze.N/pc1/vol_*.mrc`` (as after a cleanup).

    The weights are linked, not copied (450 MB of the 475 MB): nothing here decodes.
    """
    import glob
    import shutil

    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("weights*.pkl"))
    for weights in glob.glob(os.path.join(src, "weights*.pkl")):
        os.symlink(weights, os.path.join(dst, os.path.basename(weights)))
    pc1_dirs = glob.glob(os.path.join(dst, "analyze.*", "pc1"))
    assert pc1_dirs, "the fixture run must have a PC1 traversal"
    for pc1 in pc1_dirs:
        for vol in glob.glob(os.path.join(pc1, "vol_*.mrc")):
            os.remove(vol)
        if not keep_z_values:
            os.remove(os.path.join(pc1, "z_values.txt"))
    return str(dst)


@pytest.fixture(scope="module")
def workdir_without_pc1_volumes(
    dashboard_workdir: str, tmp_path_factory: pytest.TempPathFactory
) -> str:
    parent = tmp_path_factory.mktemp("no_pc1_volumes")
    return _copy_run_without_pc1_volumes(
        dashboard_workdir, parent / "cryo_out", keep_z_values=True
    )


class TestCatalogVolumeRenders:
    """A user of the waypoint tab: the volumes of the k-means centres and of the PC
    traversals are rendered from their files, without a decode."""

    def test_catalog_volumes_come_back_in_the_order_asked_coloured_as_their_markers(
        self, decoding_client, chimerax_asked, dashboard_workdir, dashboard_experiment
    ):
        from tests.dashboard.stand_ins import catalog_identity

        exp = dashboard_experiment
        folder = Path(dashboard_workdir, f"analyze.{exp.epoch}")
        asked = {
            "pc1:3": folder / "pc1" / "vol_004.mrc",
            "kmeans:1": folder / f"kmeans{exp.kmeans_folder_id}" / "vol_002.mrc",
            "pc1:0": folder / "pc1" / "vol_001.mrc",
        }
        markers = decoding_client.get("/api/volume_viewer/analyze_markers").get_json()
        row_of = {m["vol_id"]: m["plot_row"] for m in markers["markers"]}
        on_the_plot = path_for(
            decoding_client,
            **{**ANCHORS, "anchor_indices": [row_of[vol_id] for vol_id in asked]},
            color="znorm",
        )["traj_marker_colors"]

        reply = ask(
            decoding_client,
            "volume_viewer/analyze_volumes_chimerax_batch",
            ids=list(asked),
            color="znorm",
        )
        shown = [read_identity(im, exp.z.shape[1])["catalog"] for im in reply["images"]]
        assert reply["ids"] == list(asked)
        assert shown == [catalog_identity(str(path)) for path in asked.values()]
        assert [v.volume_color for v in chimerax_asked[-1]] == on_the_plot
        assert reply["view_matrix"] == CAMERA

    def test_a_catalog_volume_that_is_not_on_disk_is_named(
        self, workdir_without_pc1_volumes, monkeypatch
    ):
        _monkeypatch_explorer_volumes_eligible(monkeypatch, eligible=True)
        with dash_app.create_app(
            workdir=workdir_without_pc1_volumes
        ).test_client() as c:
            render = "volume_viewer/analyze_volumes_chimerax_batch"
            assert [
                refused(c, render, ids=["kmeans:0", "pc1:0"]),
                refused(c, render, ids=["kmeans:0", "pc9:0"]),
            ] == [
                "No volume file for analyze id: pc1:0",
                "Unknown analyze volume id: pc9:0",
            ]


class TestCatalogWithoutPc1Volumes:
    """The trajectory creator opens on the PC1 traversal of ``analyze.N/pc1``. A run
    whose ``vol_*.mrc`` files are missing (never generated, or deleted to save space)
    keeps that path: the catalog still lists the PC1 samples, and says how to get the
    volumes back, as analyze made them (``test_dashboard_volume_requests.py`` runs the
    command).
    """

    @staticmethod
    def catalog(workdir: str, monkeypatch, query: str = "") -> dict:
        _monkeypatch_explorer_volumes_eligible(monkeypatch, eligible=True)
        with dash_app.create_app(workdir=workdir).test_client() as client:
            r = client.get("/api/volume_viewer/analyze_volumes" + query)
        assert r.status_code == 200
        return r.get_json()

    def test_volumes_on_disk_need_no_restoring(
        self, dashboard_workdir, dashboard_experiment, monkeypatch
    ):
        listed = self.catalog(dashboard_workdir, monkeypatch, "?include_markers=0")
        assert listed["pc1_volumes"] == {
            "dir": f"analyze.{dashboard_experiment.epoch}/pc1",
            "has_z_values": True,
            "n_volumes": 10,
        }

    def test_missing_volumes_come_with_the_command_that_restores_them(
        self, workdir_without_pc1_volumes, monkeypatch
    ):
        import shlex

        status = self.catalog(workdir_without_pc1_volumes, monkeypatch)["pc1_volumes"]
        pc1 = status["dir"]
        epoch = pc1.split("/")[0].split(".")[1]
        change_folder, _, restore = status.pop("restore_command").partition(" && ")
        assert status == {"dir": pc1, "has_z_values": True, "n_volumes": 0}
        assert pc1 == f"analyze.{epoch}/pc1"
        assert shlex.split(change_folder) == ["cd", workdir_without_pc1_volumes]
        assert shlex.split(restore) == [
            "cryodrgn",
            "eval_vol",
            f"weights.{epoch}.pkl",
            "-c",
            "config.yaml",
            "--zfile",
            f"{pc1}/z_values.txt",
            "-o",
            pc1,
            "--Apix",
            "0.46875",  # analyze's, as its volumes' headers show
        ]

    @pytest.mark.parametrize(
        "damage, options",
        [("cut short", []), ("a link to nothing", ["--Apix", "0.46875"])],
    )
    def test_a_header_that_cannot_be_read_leaves_the_catalog_whole(
        self,
        dashboard_workdir,
        dashboard_experiment,
        tmp_path,
        monkeypatch,
        damage,
        options,
    ):
        """The command's options are read off the header of analyze's first k-means
        volume. When it cannot be read, the command comes without them, and the
        catalog, made and then kept, still lists the PC1 samples. A link to a file that
        is gone is passed over: the next volume's header gives them, and analyze's
        numbering is kept.
        """
        import shlex

        workdir = _copy_run_without_pc1_volumes(
            dashboard_workdir, tmp_path / "cryo_out", keep_z_values=True
        )
        exp = dashboard_experiment
        kmeans = f"analyze.{exp.epoch}/kmeans{exp.kmeans_folder_id}"
        first = os.path.join(workdir, kmeans, "vol_001.mrc")

        if damage == "cut short":
            os.truncate(first, 100)
        else:
            os.remove(first)
            os.symlink(first + ".gone", first)

        listed = [self.catalog(workdir, monkeypatch) for _ in range(2)]

        def state(reply: dict) -> dict:
            command = reply["pc1_volumes"]["restore_command"].partition(" && ")[2]
            words = shlex.split(command)

            return {
                "PC1 samples": [
                    (e["id"], e["has_volume"])
                    for e in reply["catalog"]
                    if e["id"].startswith("pc1:")
                ],
                "options": words[words.index("-o") + 2 :],
            }

        assert [state(reply) for reply in listed] == 2 * [
            {
                "PC1 samples": [(f"pc1:{i}", False) for i in range(10)],
                "options": options,
            }
        ]

    def test_a_slow_read_of_analyzes_header_keeps_no_other_request_waiting(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        """The command's options are read off a header of analyze's at each catalog
        request, also when the catalog itself is kept: on a slow disk, a request for
        the markers is answered meanwhile.
        """
        from cryodrgn.dashboard import particle_explorer

        workdir = _copy_run_without_pc1_volumes(
            dashboard_workdir, tmp_path / "cryo_out", keep_z_values=True
        )
        _monkeypatch_explorer_volumes_eligible(monkeypatch, eligible=True)
        app = dash_app.create_app(workdir=workdir)
        replies = {}

        def ask_for(what: str, route: str) -> None:
            with app.test_client() as client:
                replies[what] = client.get(f"/api/volume_viewer/{route}").status_code

        ask_for("catalog, made", "analyze_volumes")
        reading, may_read = threading.Event(), threading.Event()
        header_options = particle_explorer.header_options

        def slow_header_options(*args, **kwargs):
            reading.set()
            may_read.wait(240)

            return header_options(*args, **kwargs)

        monkeypatch.setattr(particle_explorer, "header_options", slow_header_options)
        kept = threading.Thread(
            target=ask_for, args=("catalog, kept", "analyze_volumes")
        )
        markers = threading.Thread(target=ask_for, args=("markers", "analyze_markers"))
        kept.start()
        try:
            came = reading.wait(60)
            markers.start()
            markers.join(60)
            meanwhile = not markers.is_alive() and kept.is_alive()
        finally:
            may_read.set()
            for thread in (kept, markers):
                if thread.ident is not None:  # started
                    thread.join(60)

        assert {
            "the kept catalog reads the header": came,
            "the markers are answered meanwhile": meanwhile,
            "replies": replies,
        } == {
            "the kept catalog reads the header": True,
            "the markers are answered meanwhile": True,
            "replies": {"catalog, made": 200, "catalog, kept": 200, "markers": 200},
        }

    def test_missing_volumes_keep_the_pc1_samples_in_the_catalog(
        self, workdir_without_pc1_volumes, monkeypatch
    ):
        listed = self.catalog(workdir_without_pc1_volumes, monkeypatch)
        pc1 = [e for e in listed["catalog"] if e["kind"] == "pc" and e["pc"] == 1]
        latent_of = {m["vol_id"]: m.get("z") for m in listed["markers"]}
        assert [only(e, "id", "sample_index", "has_volume") for e in pc1] == [
            {"id": f"pc1:{i}", "sample_index": i, "has_volume": False}
            for i in range(10)
        ]
        assert all(len(latent_of[e["id"]]) == 4 for e in pc1)

    def test_volumes_restored_while_the_dashboard_runs_are_seen(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        """The catalog is asked for again once the PC1 volumes are back: it lists them,
        and offers no command.
        """
        import shutil

        workdir = _copy_run_without_pc1_volumes(
            dashboard_workdir, tmp_path / "cryo_out", keep_z_values=True
        )
        missing = self.catalog(workdir, monkeypatch)
        pc1 = os.path.join(workdir, missing["pc1_volumes"]["dir"])
        made = os.path.join(dashboard_workdir, missing["pc1_volumes"]["dir"])
        for name in os.listdir(made):
            if name.endswith(".mrc"):
                shutil.copy2(os.path.join(made, name), os.path.join(pc1, name))
        restored = self.catalog(workdir, monkeypatch)

        def state(listed: dict) -> dict:
            pc1_entries = [e for e in listed["catalog"] if e["id"].startswith("pc1:")]

            return {
                **only(listed["pc1_volumes"], "n_volumes", "restore_command"),
                "on disk": [e["has_volume"] for e in pc1_entries],
            }

        assert [state(missing)["n_volumes"], state(restored)] == [
            0,
            {"n_volumes": 10, "restore_command": None, "on disk": [True] * 10},
        ]

    @pytest.mark.parametrize(
        "route",
        ["analyze_markers", "analyze_volumes"],
        ids=["the markers", "the catalog with its markers"],
    )
    def test_a_volume_written_as_its_folder_is_listed_is_marked_next_time(
        self, dashboard_workdir, dashboard_experiment, tmp_path, monkeypatch, route
    ):
        """``cryodrgn eval_vol`` writes the last PC1 volume just after a request for
        the markers has listed the folder: the next requests mark every volume the
        catalog lists.
        """
        import shutil
        import time

        from cryodrgn.dashboard import volume_slice_viewer

        workdir = _copy_run_without_pc1_volumes(
            dashboard_workdir, tmp_path / "cryo_out", keep_z_values=True
        )
        folder = f"analyze.{dashboard_experiment.epoch}/pc1"
        made = os.path.join(dashboard_workdir, folder)
        pc1 = os.path.join(workdir, folder)
        names = sorted(name for name in os.listdir(made) if name.endswith(".mrc"))
        for name in names[:-1]:
            shutil.copy2(os.path.join(made, name), pc1)
        # Folder times move in clock ticks: an hour back, pc1's shows the next write.
        an_hour_ago = time.time_ns() - 3600 * 10**9
        os.utime(pc1, ns=(an_hour_ago, an_hour_ago))
        list_volumes, last = volume_slice_viewer._sorted_vol_mrc_paths, names[-1]

        def listed_as_the_last_volume_is_written(directory: str) -> list:
            found = list_volumes(directory)

            if directory.endswith("pc1") and last not in os.listdir(directory):
                shutil.copy2(os.path.join(made, last), directory)

            return found

        def marked(asked: str) -> list:
            reply = client.get(f"/api/volume_viewer/{asked}").get_json()

            return [m["vol_id"] for m in reply["markers"]]

        monkeypatch.setattr(
            volume_slice_viewer,
            "_sorted_vol_mrc_paths",
            listed_as_the_last_volume_is_written,
        )
        _monkeypatch_explorer_volumes_eligible(monkeypatch, eligible=True)
        with dash_app.create_app(workdir=workdir).test_client() as client:
            raced = client.get(f"/api/volume_viewer/{route}").status_code
            query = "/api/volume_viewer/analyze_volumes?include_markers=0"
            catalog = [e["id"] for e in client.get(query).get_json()["catalog"]]
            after = [marked("analyze_markers"), marked("analyze_volumes")]

        assert {
            "asked as the volume was written": raced,
            "PC1 volumes listed": sum(vol_id.startswith("pc1:") for vol_id in catalog),
            "marked next time": after,
        } == {
            "asked as the volume was written": 200,
            "PC1 volumes listed": 10,
            "marked next time": [catalog, catalog],
        }

    def test_a_run_without_a_pc1_traversal_is_offered_no_command(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        workdir = _copy_run_without_pc1_volumes(
            dashboard_workdir, tmp_path / "cryo_out", keep_z_values=False
        )
        status = self.catalog(workdir, monkeypatch, "?include_markers=0")["pc1_volumes"]
        assert only(status, "has_z_values", "n_volumes", "restore_command") == {
            "has_z_values": False,
            "n_volumes": 0,
            "restore_command": None,
        }


# ---------------------------------------------------------------------------
# Server replies: the volume viewer's routes, and where the catalog volumes are drawn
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

    def test_several_volumes_come_in_replies_that_a_page_can_read(
        self, flask_client, monkeypatch
    ):
        """Five catalog volumes, two to a reply: each reply holds the first of the
        volumes asked for, and says from which of them to ask again. (One reply held
        as many as were asked for.)
        """
        from cryodrgn.dashboard import volume_slice_viewer

        batch = "/api/volume_viewer/analyze_volumes_batch"
        catalog = flask_client.get(
            "/api/volume_viewer/analyze_volumes?include_markers=0"
        ).get_json()["catalog"]
        ids = [entry["id"] for entry in catalog[:5]]
        one = flask_client.post(batch, json={"ids": ids[:1]}).get_json()["volumes"]
        chars = len(one[ids[0]]["volume_b64"])
        monkeypatch.setattr(volume_slice_viewer, "VOLUME_REPLY_CHARS", 2 * chars)
        replies, asked = [], ids
        while asked:
            reply = flask_client.post(batch, json={"ids": asked}).get_json()
            replies.append(sorted(reply["volumes"]))
            asked = asked[reply["next"] :] if "next" in reply else []

        assert replies == [sorted(ids[:2]), sorted(ids[2:4]), ids[4:]]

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
        markers = discover_analyze_volume_markers(dashboard_experiment)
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


class TestAnalyzeRunAgain:
    """A user runs ``cryodrgn analyze`` again over the folder the dashboard shows (after
    training again into the same folder, or with other options) while the dashboard
    runs: analyze writes its files again in place, which leaves the time of every
    folder as it was, and the trajectory creator (or a client of the volume routes)
    asks again. Or the run is trained again, which writes ``z.N.pkl`` again in place,
    and the user switches to another epoch and back before analyze runs again.
    """

    @pytest.mark.parametrize(
        "written_again",
        ["the k-means centres", "the points along PC1"],
    )
    def test_the_markers_follow_files_written_again_in_place(
        self, dashboard_workdir, tmp_path, written_again
    ):
        analyze = f"analyze.{DASHBOARD_ANALYZE_EPOCH}"
        run = dashboard_linked_run(dashboard_workdir, tmp_path / "run", own=[analyze])
        top = Path(run, analyze)
        kmeans = next(top.glob("kmeans*"))
        centres = np.loadtxt(kmeans / "centers_ind.txt", dtype=int)
        points = np.loadtxt(top / "pc1" / "z_values.txt")

        def folder_times() -> list:
            folders = [top, *sorted(p for p in top.iterdir() if p.is_dir())]

            return [os.stat(p).st_mtime_ns for p in folders]

        def marked(client) -> dict:
            query = "/api/volume_viewer/analyze_markers?x=z0&y=z1"
            markers = client.get(query).get_json()["markers"]

            return {
                "the k-means centres": [
                    m["plot_row"] for m in markers if m["kind"] == "kmeans"
                ],
                "the points along PC1": [
                    m["z"] for m in markers if m["vol_id"].startswith("pc1:")
                ],
            }

        with dash_app.create_app(workdir=run).test_client() as client:
            first = marked(client)
            times = folder_times()

            if written_again == "the k-means centres":
                np.savetxt(kmeans / "centers_ind.txt", centres[::-1], fmt="%d")
            else:
                np.savetxt(top / "pc1" / "z_values.txt", points[::-1])

            if folder_times() != times:
                pytest.fail("Writing a file again in place changed a folder's time.")

            again = marked(client)

        files = {
            "the k-means centres": centres.tolist(),
            "the points along PC1": points.tolist(),
        }
        assert {"first": first, "again": again} == {
            "first": files,
            "again": {**files, written_again: files[written_again][::-1]},
        }

    def test_a_volume_written_again_in_place_is_sent_as_it_is_now(
        self, dashboard_workdir, tmp_path
    ):
        import shutil

        analyze = f"analyze.{DASHBOARD_ANALYZE_EPOCH}"
        run = dashboard_linked_run(dashboard_workdir, tmp_path / "run", own=[analyze])
        kmeans = next(Path(run, analyze).glob("kmeans*"))
        with dash_app.create_app(workdir=run).test_client() as client:

            def sent(vol_id: str) -> str:
                query = f"/api/volume_viewer/analyze_volume?id={vol_id}"

                return client.get(query).get_json()["volume_b64"]

            first, second = sent("kmeans:0"), sent("kmeans:1")
            shutil.copyfile(kmeans / "vol_002.mrc", kmeans / "vol_001.mrc")
            again = sent("kmeans:0")

        assert {"first": first == second, "again": again == second} == {
            "first": False,
            "again": True,
        }

    def test_a_run_loaded_again_gets_a_catalog_of_its_own(
        self, dashboard_workdir, tmp_path
    ):
        """The catalog's values that come from the run (the norm of each k-means
        centre's latent vector, the volume shown first, the particles nearest the PC
        points) are those of the run as loaded again, as a dashboard started afresh on
        the folder gives them, not those of the run loaded before.
        """
        from cryodrgn import utils

        epoch = DASHBOARD_ANALYZE_EPOCH
        analyze, latents = f"analyze.{epoch}", f"z.{epoch}.pkl"
        run = dashboard_linked_run(
            dashboard_workdir, tmp_path / "run", own=[analyze, latents]
        )
        os.symlink(analyze, os.path.join(run, "analyze.1"))  # a second epoch to choose
        z = utils.load_pkl(os.path.join(run, latents))

        def from_the_run(client) -> dict:
            asked = "/api/volume_viewer/analyze_volumes?include_markers=0"
            reply = client.get(asked).get_json()
            markers = client.get("/api/volume_viewer/analyze_markers").get_json()

            return {
                "znorm of the k-means centres": [
                    e["znorm"] for e in reply["catalog"] if e["kind"] == "kmeans"
                ],
                "the volume shown first": reply["default_vol_id"],
                "the particles nearest the PC points": [
                    m["plot_row"] for m in markers["markers"] if m["kind"] == "pc"
                ],
            }

        with dash_app.create_app(workdir=run).test_client() as client:
            before = from_the_run(client)
            utils.save_pkl(z[::-1], os.path.join(run, latents))  # trained again
            switches = [
                client.post("/api/set_epoch", json={"epoch": chosen}).status_code
                for chosen in (1, epoch)
            ]
            after = from_the_run(client)

        afresh = dashboard_linked_run(run, tmp_path / "afresh")
        with dash_app.create_app(workdir=afresh).test_client() as client:
            expected = from_the_run(client)

        if expected == before:
            pytest.fail("The run trained again gives the catalog the values it had.")

        assert {"switches": switches, "after": after} == {
            "switches": [200, 200],
            "after": expected,
        }


# ---------------------------------------------------------------------------
# Server replies: several requests in a row
# ---------------------------------------------------------------------------


class TestTrajectoryWorkflow:
    """What the page does in a row, each request built from the reply before it."""

    def test_decoded_volumes_are_saved_through_the_token_of_their_decode(
        self, decoding_client, dashboard_experiment, tmp_path
    ):
        """The token is opaque to the page: only decode, then save, shows that it
        stands for these volumes."""
        zdim = int(dashboard_experiment.z.shape[1])
        first = volumes_for(decoding_client, **FIVE)
        second = volumes_for(
            decoding_client,
            **{**FIVE, "anchor_indices": [7, 8, 9]},
        )
        for name, decoded in [("first", first), ("second", second)]:
            saved = ask(
                decoding_client,
                "trajectory_save_volumes",
                volume_cache_id=decoded["volume_cache_id"],
                out_dir=str(tmp_path / name),
            )
            np.testing.assert_allclose(
                latents_saved(saved["files"], zdim), decoded["z_traj"], rtol=1e-6
            )


# ---------------------------------------------------------------------------
# Tables: the volume arithmetic of the viewers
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


class TestVolumesOfAReply:
    """Table: what a volume adds to a reply, and how long a reply can grow."""

    @pytest.mark.parametrize("box", [64, 96, 128, 160])
    def test_a_volume_is_counted_at_the_size_it_is_sent_at(self, tmp_path, box):
        """Volumes over 128 px are sent averaged down to 128. A reply of the most
        volumes of any box stays far below the longest string V8 makes, 2**29 - 24
        characters, into which a page reads the reply.
        """
        from cryodrgn.dashboard import volume_slice_viewer
        from cryodrgn.mrcfile import write_mrc

        vol = np.random.default_rng(box).random((box, box, box), dtype=np.float32)
        write_mrc(str(tmp_path / "vol.mrc"), vol)
        counted = volume_slice_viewer.sent_volume_chars(str(tmp_path / "vol.mrc"))
        most = volume_slice_viewer.VOLUME_REPLY_CHARS // counted * counted
        assert (counted, max(counted, most) < (2**29 - 24) // 4) == (
            len(vtk_transfer_volume_payload(vol)["volume_b64"]),
            True,
        )
