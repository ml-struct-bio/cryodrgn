"""The trajectory creator as a user drives it on a run whose PC1 traversal has no volume
files: ``analyze.N/pc1`` has its ``z_values.txt`` but no ``vol_*.mrc``.

The page opens on the traversal and offers to decode it. What becomes of that decode through
Reset, the direct tab and back, the other particle sets (a decode put aside and taken back,
or owed again when the server's cache is gone), Reverse and the three viewers: each slider
position shows the volume of the vector listed there.

The server decodes and renders with the stand-ins of ``tests/dashboard/stand_ins.py`` (every
image and every saved volume names what it stands for). The page as it opens, its tabs and
its path are driven in ``test_dashboard_trajectory_page.py``, its viewers, files and failures
in ``test_dashboard_trajectory_viewers.py``, the visit order in
``test_dashboard_trajectory_order.py``, and overlapping requests and late replies in
``test_dashboard_trajectory_overlaps.py``.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest

from cryodrgn.dashboard import particle_explorer
from cryodrgn.dashboard.volume_slice_viewer import (
    discover_analyze_volume_catalog,
    discover_analyze_volume_markers,
)
from tests.dashboard.browser_support import HeldReplies
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import catalog_identity, stand_in_dashboard
from tests.dashboard.trajectory_page_support import (
    AT_REST,
    PC1,
    SIX,
    _CATALOG_RENDER,
    _VOLUMES,
    _body,
    _first,
    a_set_chosen_while_the_decode_loads,
    controls,
    linked_run,
    named,
    requests_to,
    run_with_pc1_particles_as_kmeans_centres,
)

pytestmark = pytest.mark.dashboard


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


@pytest.fixture(scope="module")
def pc2_volumes(dashboard_experiment) -> list:
    """The identity each PC2 catalog volume's stand-in image carries, in catalog order."""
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
        for marker in discover_analyze_volume_markers(dashboard_experiment)
        if marker["kind"] == "kmeans"
    }
    return lambda rows: [centres.get(row, row) for row in rows]


# ---------------------------------------------------------------------------
# Journeys: a run without its PC1 volume files
# ---------------------------------------------------------------------------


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

    def test_the_traversal_the_page_decoded_can_be_saved(
        self, traj, server_without_pc1_volumes, pc1_vectors
    ):
        """The page decoded every volume of the traversal: Save is offered, and file i
        holds the volume of line i of the traversal's ``z_values.txt``. (Save stayed
        off, as for the volume files of ``cryodrgn analyze``.)
        """
        from cryodrgn.mrcfile import parse_mrc

        traj.decode()
        offered = traj.state("save_volumes", "enabled")
        assert (offered["save_volumes"], offered["enabled"]["save_volumes"]) == (
            "Save 10 volumes",
            True,
        )

        folder = Path(server_without_pc1_volumes["workdir"], "traversal_volumes")
        traj.save_volumes(str(folder))
        files = sorted(folder.iterdir())
        # The stand-in writes the latent vector after the particle row.
        saved = [
            np.asarray(parse_mrc(str(f))[0]).reshape(-1)[2 : 2 + traj.zdim]
            for f in files
        ]
        assert [f.name for f in files] == [
            f"trajectory_volume_{i:03d}.mrc" for i in range(1, 11)
        ]
        assert np.allclose(saved, pc1_vectors, atol=1e-5)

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

    @pytest.mark.parametrize(
        "then",
        [
            pytest.param(
                "Rotate X",
                marks=pytest.mark.xfail(
                    strict=True,
                    raises=AssertionError,
                    reason="the PC1 traversal decoded and reversed, then Rotate X: the "
                    "list and the slider stay reversed, all ready with nothing owed, "
                    "but the images come back in the order of the decode, so the "
                    "position listed as PC1·10 shows the volume decoded for PC1·1, and "
                    "so on (a Reverse back shows each its own again).",
                ),
            ),
            "a visit to the direct tab",
        ],
    )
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


class TestAKmeansCentreAtAPc1ParticleOnARunWithoutItsPc1Volumes:
    """The run without its PC1 volume files, in which the particles nearest PC1·2 and
    PC1·5 are k-means centres, as a run trained on a GPU can have them (see
    ``run_with_pc1_particles_as_kmeans_centres``)."""

    @pytest.fixture(scope="class")
    def server(self, dashboard_workdir, tmp_path_factory):
        run = run_with_pc1_particles_as_kmeans_centres(
            dashboard_workdir,
            tmp_path_factory.mktemp("no_pc1_volumes_shared") / "run",
            pc1_volumes=False,
        )
        with stand_in_dashboard(run) as server:
            yield server

    @pytest.fixture
    def traj(self, browser_page, server) -> TrajectoryPage:
        return TrajectoryPage(browser_page, server["url"], zdim=server["zdim"]).open()

    def test_its_kmeans_volume_picked_after_the_pc1_set_was_decoded_shows_its_own(
        self, traj, server, dashboard_experiment
    ):
        """PC1 decoded, the set taken off, then the k-means volume made from the
        particle nearest PC1·2 picked with PC1·1: the k-means volume shows its own, and
        PC1·1 is decoded at its listed vector. (Taking the set off named each of its
        positions after the volume at its particle, and kept the image there under that
        name: the k-means volume showed the volume decoded for PC1·2.)
        """
        pc1 = [
            int(marker["plot_row"])
            for marker in discover_analyze_volume_markers(dashboard_experiment)
            if marker["vol_id"].startswith("pc1:")
        ]
        kmeans = os.path.join(
            server["workdir"],
            f"analyze.{dashboard_experiment.epoch}",
            f"kmeans{dashboard_experiment.kmeans_folder_id}",
        )
        centres = [
            int(row) for row in np.loadtxt(os.path.join(kmeans, "centers_ind.txt"))
        ]
        k = centres.index(pc1[1])
        paths = {
            entry["id"]: entry["path"]
            for entry in discover_analyze_volume_catalog(dashboard_experiment)
        }
        traj.decode()
        traj.toggle_particle_set("pc1")
        traj.show_individual_volumes()
        traj.toggle_volume(f"K{k + 1}")
        traj.toggle_volume("PC1·1")
        traj.decode_all()
        state = traj.state("positions", "list_z", "ready")
        shown = dict(zip(state["positions"], traj.clicked_volumes()))
        assert {"ready": state["ready"], "centre": shown[f"Kmeans vol{k + 1}"]} == {
            "ready": [True, True],
            "centre": {"catalog": catalog_identity(paths[f"kmeans:{k}"])},
        }
        listed = state["list_z"][state["positions"].index("PC1 vol1")]
        np.testing.assert_allclose(shown["PC1 vol1"]["z"], listed, atol=2e-3)
