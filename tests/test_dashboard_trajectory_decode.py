"""The trajectory creator's volume routes, asked as the page asks them.

Decoding the points of a path for the three viewers, drawing them with ChimeraX and
saving them; the progress of a job while it runs; the volumes ``cryodrgn analyze`` left
on disk, also in a run whose PC1 volumes are gone; a decode and a save in a row.

The GPU decode and ChimeraX are replaced by the stand-ins of
``tests/dashboard_stand_ins.py``, which write into each volume the latent vector it was
decoded for, so a reply shows which volume it puts where. They replace the decode and
the render as wholes, except in the tests of a job's progress, which put them one level
further down (``StandInJob``) so that the server's own bookkeeping of the job runs. The
dashboard's own decode and ChimeraX code is tested in ``test_dashboard_volumes.py``.

Who may ask these routes, and the path a request names, are tested in
``test_dashboard_trajectory.py``. More replies of the volume viewer's catalog routes are
in ``test_dashboard_trajectory_page.py`` (``TestVolumeRoutes``, ``TestCatalogMarkers``),
with the page as a user drives it.
"""

from __future__ import annotations

import base64
import logging
import os
import threading
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from cryodrgn.dashboard import app as dash_app
from tests.conftest import _monkeypatch_explorer_volumes_eligible
from tests.dashboard_stand_ins import _fake_decoder, _fake_renderer, read_identity
from tests.dashboard_trajectory_support import (
    ANCHORS,
    ask,
    only,
    path_for,
    refused,
)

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
        "cache_order, saved",
        [
            (None, [0, 1, 2, 3, 4]),
            ([4, 3, 2, 1, 0], [4, 3, 2, 1, 0]),
            ([3, 1, 4, 0, 2], [3, 1, 4, 0, 2]),
            ([2, 0], [2, 0]),
        ],
        ids=["not given", "the path reversed", "another visit order", "two of them"],
    )
    def test_the_volumes_are_saved_in_the_order_the_page_gives(
        self, decoding_client, zdim, tmp_path, cache_order, saved
    ):
        """After a Reverse or a visit order the page lists the decode's volumes in the
        order of its path, each by its place in the decode (``cache_order``): file i is
        the i-th of them. Without the list, the files follow the decode.
        """
        decoded = self.rendered(decoding_client)
        out = tmp_path / "out"
        ordered = {} if cache_order is None else {"cache_order": cache_order}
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
        "cache_order",
        ["4,3,2,1,0", [], [0, 0, 1], [0, 5], [-1, 0], [True, False], [0.0, 1.0]],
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
    def test_an_order_of_other_than_the_decoded_volumes_is_refused(
        self, decoding_client, tmp_path, cache_order
    ):
        token = {"volume_cache_id": self.rendered(decoding_client)["volume_cache_id"]}
        out = tmp_path / "out"
        message = refused(
            decoding_client,
            "trajectory_save_volumes",
            **token,
            out_dir=str(out),
            cache_order=cache_order,
        )
        assert (message, out.exists()) == (
            "cache_order must be a list of distinct numbers of cached volumes "
            "(0 to 4).",
            False,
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
    rendered, and the images it hands out while the job goes on.

    ``during`` collects what the polling routes answered at chosen moments of a job."""

    def __init__(self, app_client, zdim: int, job_id: str) -> None:
        self.client = app_client
        self.job_id = job_id
        self.during: dict = {}
        self.first_image_handed_out = threading.Event()
        self._decode = _fake_decoder(VOLUME_SIZE)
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

    def decode_worker(self, exp, z_values, out_dir, *, device=0, vol_start_index=1):
        self.during["decoding"] = self.poll("trajectory_volumes_decode_progress")
        self._decode(exp, z_values, out_dir)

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
        monkeypatch.setattr(particle_explorer, "cuda_gpu_count_for_decode", lambda: 1)
        monkeypatch.setattr(
            particle_explorer, "_decode_z_values_worker", self.decode_worker
        )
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
    def job(self, client, dashboard_experiment, monkeypatch) -> StandInJob:
        zdim = int(dashboard_experiment.z.shape[1])
        return StandInJob(client, zdim, "job-7").install(monkeypatch)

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

    def test_a_decode_for_the_viewers_reports_how_far_it_is_until_it_ends(self, job):
        """Polled before the first volume is written: five to decode, none done."""
        reply = volumes_for(job.client, **FIVE, decode_job_id=job.job_id)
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
        from tests.dashboard_stand_ins import catalog_identity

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
    volumes back."""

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
        ]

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
