"""The trajectory creator as a user drives it: its viewers, the files it writes, and its
failures.

Its three viewers (ChimeraX images, 2-D slices, 3-D with VTK), the pop-out gallery, the GIF
dialog and the files it writes; the viewer panel that shows the viewer the user chose, also
after a Reset, a failure or a late load. What the page says when the decode, the renderer or
a request fails, and that the press that failed can be made again. Among those
failures, the catalog of analyze volumes and their markers on the plot: a reply that
is not JSON or whose ``ok`` is false, a failure named after the markers' failure that
their next reply leaves named, and a waypoint path handed to the direct tab while the
catalog fails, its failure still named once the line is drawn, also on other axes
chosen while the direct tab waits for the catalog, whose plot is drawn before the
catalog's reply or after it, or fails after it, the line then drawn on the plot still
shown.

The server decodes and renders with the stand-ins of ``tests/dashboard/stand_ins.py`` (every
image and every saved volume names what it stands for); journeys that save files are served
a run folder of their own (``own_run``). The page as it opens, its tabs and its path are
driven in ``test_dashboard_trajectory_page.py``, the visit order in
``test_dashboard_trajectory_order.py``, overlapping requests and late replies in
``test_dashboard_trajectory_overlaps.py``, and a run without its PC1 volume files in
``test_dashboard_trajectory_no_pc1_volumes.py``.
"""

from __future__ import annotations

import io
import json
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
from tests.dashboard.stand_ins import (
    _fake_decoder,
    catalog_identity,
    stand_in_dashboard,
)
from tests.dashboard.trajectory_page_support import (
    AT_REST,
    FIVE,
    PC1,
    SIX,
    VISITED,
    _CATALOG_RENDER,
    _CATALOG_VOLUME,
    _VOLUMES,
    _asks_for,
    _body,
    controls,
    disagreements,
    linked_run,
    named,
    requests_to,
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
def as_shown(dashboard_experiment):
    """What the viewer shows for a particle: its decoded volume, or, for the particle a
    k-means volume was made from, that catalog volume where the path takes it as that
    volume (the direct tab's line passes it, or the k-means set is chosen).
    """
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


def differs(a: np.ndarray, b: np.ndarray) -> float:
    """How much two pictures of the 3-D viewer differ: mean grey-level difference."""
    return float(np.abs(a - b).mean())


RENDERED_CONTROLS = {
    "decode": False,
    "gif": True,
    "gallery": True,
    "rotate": True,
    "slider": True,
    "save_volumes": False,  # catalog volumes are files of the run already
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

    @pytest.mark.parametrize(
        "path, when",
        [
            ("the line snapped to particles", "once rendered"),
            ("particles typed as waypoints", "once rendered"),
            ("the line snapped to particles", "during its render"),
        ],
        ids=[
            "the line snapped to particles",
            "particles typed as waypoints",
            "the line snapped to particles, during its render",
        ],
    )
    def test_a_particle_taken_off_a_decoded_path_is_not_saved(
        self, traj_on_own_run, own_run, path, when
    ):
        """A path decoded whole (the direct tab's line snapped to particles, or six
        particles typed on the waypoint tab with PC1 taken off), then one of its
        particles taken off in the particle sets, once its volumes are rendered or
        while they are: the button offers the volumes left, and file i is the path's
        point i as the list shows it. (Of the line, every volume of the decode was
        written, the one taken off among them; on the waypoint tab the button was off,
        as for a path that no one decode made whole. Taken off during the render, the
        particle came back with its reply: ten positions on the slider and ten files.)
        """
        from cryodrgn.mrcfile import parse_mrc

        traj = traj_on_own_run

        if path == "the line snapped to particles":
            traj.choose_tab("direct")
            traj.choose_interpolation("nearest")
        else:
            traj.toggle_particle_set("pc1")
            traj.type_anchors(SIX)

        def one_in_the_middle() -> str:
            """Of the path's particles that the Other set has a button for
            (``p<index>``), the middle one.
            """
            others = [
                button["label"]
                for button in traj.state("picker")["picker"]
                if button["on"] and button["label"].startswith("p")
            ]

            return others[len(others) // 2]

        if when == "during its render":
            traj.show_individual_volumes()
            n = traj.state("path_points")["path_points"] - 1

            def a_render(request) -> bool:
                return bool(_body(request).get("chimerax_rerender_only"))

            with HeldReplies(traj.page, _VOLUMES, a_render) as held, traj.overlapping():
                traj.decode()
                held.wait_for(1)
                traj.toggle_volume(one_in_the_middle())
            traj.settle()
        else:
            traj.decode_all()
            traj.show_individual_volumes()
            n = traj.state("path_points")["path_points"] - 1
            traj.toggle_volume(one_in_the_middle())

        state = traj.state("list_ids", "save_volumes")
        listed = [int(name.lstrip("#")) for name in state["list_ids"]]
        assert (len(listed), state["save_volumes"]) == (n, f"Save {n} volumes")
        traj.save_volumes(str(Path(own_run, "volumes")))
        files = sorted(Path(own_run, "volumes").iterdir())
        # The stand-in writes the particle's index into its volume.
        saved = [int(np.asarray(parse_mrc(str(f))[0]).reshape(-1)[1]) for f in files]
        assert {"files": [f.name for f in files], "particles": saved} == {
            "files": [f"trajectory_volume_{i:03d}.mrc" for i in range(1, n + 1)],
            "particles": listed,
        }

    @pytest.mark.parametrize(
        "reversed_first", [False, True], ids=["as drawn", "reversed"]
    )
    @pytest.mark.parametrize(
        "change", ["a particle double-clicked", "a point dragged to a particle"]
    )
    def test_a_volume_decoded_later_is_saved_with_those_of_the_first_decode(
        self,
        traj_on_own_run,
        own_run,
        dashboard_experiment,
        plot_xy,
        change,
        reversed_first,
    ):
        """The direct tab's line snapped to particles and decoded (and reversed), then
        a plain particle off it put on the path, by a double click or by a point of the
        line dragged to it, and decoded: the button offers every volume of the path, and
        file i is the path's point i as the list shows it. (After a double click the
        button offered eleven volumes and two files were written, the added particle's
        and the last of the line; of the reversed line ten, without its first.)
        """
        from cryodrgn.mrcfile import parse_mrc

        traj = traj_on_own_run
        traj.choose_tab("direct")
        traj.choose_interpolation("nearest")
        traj.decode_all()

        if reversed_first:
            traj.reverse()

        line = [int(name.lstrip("#")) for name in traj.state("list_ids")["list_ids"]]
        markers = discover_analyze_volume_markers(dashboard_experiment)
        taken = {int(marker["plot_row"]) for marker in markers} | set(line)
        row = next(r for r in range(len(plot_xy)) if r not in taken)

        if change == "a particle double-clicked":
            traj.double_click_free_particle(row)
            traj.wait_state(f"s.path_points === {len(line) + 1}")
            traj.settle()
            n = len(line) + 1
        else:
            traj.drag_path_point(len(line) // 2, to=plot_xy[row])
            n = len(line)

        traj.decode_all()
        state = traj.state("list_ids", "save_volumes")
        listed = [int(name.lstrip("#")) for name in state["list_ids"]]
        assert (len(listed), row in listed) == (n, True)
        traj.save_volumes(str(Path(own_run, "volumes")))
        files = sorted(Path(own_run, "volumes").iterdir())
        # The stand-in writes the particle's index into its volume.
        saved = [int(np.asarray(parse_mrc(str(f))[0]).reshape(-1)[1]) for f in files]
        assert {
            "offered": state["save_volumes"],
            "files": [f.name for f in files],
            "particles": saved,
        } == {
            "offered": f"Save {n} volumes",
            "files": [f"trajectory_volume_{i:03d}.mrc" for i in range(1, n + 1)],
            "particles": listed,
        }

    @pytest.mark.parametrize(
        "path", ["the direct tab's line", "PC1 with points added along the line"]
    )
    def test_each_volume_file_of_the_decoded_line_is_its_z_path_line(
        self, traj_on_own_run, own_run, dashboard_experiment, path
    ):
        """A decoded path that shows volumes of cryodrgn analyze (the ends of the direct
        tab's line, the PC1 volumes of the waypoint tab): Save writes a file for every
        point, and file i holds the volume of line i of z-path.txt, a volume of
        cryodrgn analyze as analyze wrote it. (The direct tab's line wrote the 8 points
        between its ends, file i holding line i + 1, and said "Saved 8 volumes" after
        offering 10; its list gave the ends the vectors of the particles nearest PC1·1
        and PC1·10. The waypoint tab did not save such a path.)
        """
        from cryodrgn.mrcfile import parse_mrc

        traj = traj_on_own_run
        if path == "the direct tab's line":
            traj.choose_tab("direct")
        else:
            traj.add_points("line", 1)

        traj.decode_all()
        traj.save_list_to_run()
        lines = np.loadtxt(Path(own_run, "z-path.txt"))
        offered = traj.state("save_volumes")["save_volumes"]
        traj.save_volumes(str(Path(own_run, "volumes")))

        def line_of(z) -> int | None:
            gaps = np.abs(lines - z).max(axis=1)

            return int(np.argmin(gaps)) + 1 if gaps.min() < 2e-3 else None

        # Analyze made vol_00k.mrc of each folder from line k of its z_values.txt.
        made_from = {}
        for entry in discover_analyze_volume_catalog(dashboard_experiment):
            volume = Path(entry["path"])
            made = np.loadtxt(volume.parent / "z_values.txt", ndmin=2)
            made_from[catalog_identity(str(volume))] = made[int(volume.stem[4:]) - 1]

        held = {}
        for file in sorted(Path(own_run, "volumes").iterdir()):
            if catalog_identity(str(file)) in made_from:
                held[file.name] = line_of(made_from[catalog_identity(str(file))])
                continue

            # The stand-in writes the latent vector after the row.
            z = np.asarray(parse_mrc(str(file))[0]).reshape(-1)[2 : 2 + traj.zdim]
            held[file.name] = line_of(z)

        assert {"offered": offered, "held": held} == {
            "offered": f"Save {len(lines)} volumes",
            "held": {
                f"trajectory_volume_{i:03d}.mrc": i for i in range(1, len(lines) + 1)
            },
        }

    @pytest.mark.parametrize(
        "path",
        [
            "particles, one added after the decode",
            "particles and PC1 volumes, one added after the decode",
        ],
        ids=["particles", "particles and PC1 volumes"],
    )
    def test_a_waypoint_path_that_save_cannot_write_whole_says_why(
        self, traj, dashboard_experiment, path
    ):
        """Waypoint tab, a path with a volume still to decode: Save would leave it out
        and number the files after it as if it were not on the path. It stays off and
        says what to decode; volumes of ``cryodrgn analyze`` beside them are no reason,
        Save writes them too. (It said 'or of an earlier decode', which a decode keeps;
        a path of particles only, one of them not decoded yet, was said to have volumes
        of ``cryodrgn analyze``, and a path with such volumes was not saved.)
        """
        traj.toggle_particle_set("pc1")
        traj.type_anchors(SIX)
        traj.decode_all()

        if path.startswith("particles and PC1 volumes"):
            traj.toggle_particle_set("pc1")

        taken = {
            int(marker["plot_row"])
            for marker in discover_analyze_volume_markers(dashboard_experiment)
        }
        row = next(
            r
            for r in range(len(dashboard_experiment.plot_df))
            if r not in taken and r not in SIX
        )
        points = traj.state("path_points")["path_points"]
        traj.double_click_free_particle(row)
        traj.wait_state(f"s.path_points === {points + 1}")
        traj.settle()
        offered = traj.state("save_volumes", "save_volumes_hint", "enabled")
        hint = "Decode the 1 volume the path still owes, then save it."
        assert {**offered, "enabled": offered["enabled"]["save_volumes"]} == {
            "save_volumes": "Save volumes",
            "save_volumes_hint": hint,
            "enabled": False,
        }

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

    @pytest.mark.parametrize("take_away", ["another particle set", "the set taken off"])
    def test_another_path_takes_back_the_controls_that_need_images(
        self, traj, take_away
    ):
        """PC2 (not rendered yet) chosen instead of PC1, or PC1 taken off: the images
        are gone, and the controls that need them must go with them.
        """
        traj.decode()
        traj.toggle_particle_set("pc1" if take_away == "the set taken off" else "pc2")
        assert traj.comes_to("!s.enabled.gif && !s.enabled.gallery"), controls(
            traj.state("enabled"), ("gif", "gallery")
        )

    @pytest.mark.parametrize("viewer", ["chimerax", "slice", "vtk"])
    @pytest.mark.parametrize("rendered", ["the PC1 volumes", "typed waypoints"])
    def test_reset_keeps_the_images_already_rendered(
        self, traj, pc1_volumes, rendered, viewer
    ):
        """The ten PC1 volumes rendered, on their own or on a path through typed
        waypoints decoded with ChimeraX chosen, then Reset with any viewer chosen: their
        images are kept, so a GIF can be recorded, and ChimeraX shows them, with
        nothing left to render. (With ChimeraX chosen, Reset dropped them and offered to
        render the ten volumes again; the slice and 3-D viewers kept them.)
        """
        if rendered == "typed waypoints":
            traj.type_anchors(SIX)

        traj.decode()

        if viewer != "chimerax":
            traj.choose_viewer(viewer)

        traj.reset()
        assert controls(traj.state("enabled"), ["gif"]) == {"gif": True}

        if viewer != "chimerax":
            traj.choose_viewer("chimerax")

        assert traj.state("viewer", "showing", "ready", "decode") == {
            "viewer": "chimerax",
            "showing": "image",
            "ready": [True] * 10,
            "decode": "Decode and render volumes",
        }
        assert named(traj.shown_volumes()) == pc1_volumes

    @pytest.mark.parametrize(
        "edit",
        [
            "a particle double-clicked",
            "a particle before it taken off",
            "Reverse",
            "its point dragged and decoded",
        ],
    )
    def test_the_viewer_stays_on_its_volume_through_an_edit_of_the_path(
        self, traj, as_shown, edit
    ):
        """Direct tab, the line snapped to particles and decoded, the viewer on its
        ninth position. After the edit the viewer is where that point went and shows the
        volume listed there: its particle's, or the dragged point's new one. (The
        viewer kept its position number, which a Reverse or a point put on the path or
        taken off before it gave to another volume, and a drag moved it to a neighbour:
        the neighbour shown while the dragged point was decoded stayed.)
        """
        traj.choose_tab("direct")
        traj.choose_interpolation("nearest")
        traj.decode()
        traj.view_position(8)
        viewed = traj.state("list_ids")["list_ids"][8]

        if edit == "a particle double-clicked":
            traj.double_click_free_particle()
        elif edit == "a particle before it taken off":
            traj.show_individual_volumes()
            traj.toggle_volume("p" + traj.state("list_ids")["list_ids"][3][1:])
        elif edit == "Reverse":
            traj.reverse()
        else:
            traj.drag_path_point(8, 40, 30)
            traj.decode()

        traj.settle()
        after = traj.state("active_tick", "list_ids")
        went_to = 8 if edit.startswith("its point") else after["list_ids"].index(viewed)
        listed = int(after["list_ids"][went_to].lstrip("#"))
        assert {
            "position": after["active_tick"],
            "shown": named([traj.shown_volume()]),
        } == {"position": went_to, "shown": as_shown([listed])}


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
        # Reverse turns the cards with the path. How bright each slice is depends on the
        # trained model (on one fixture they grow brighter along PC1, on another not);
        # the cards must only differ enough for a turn to be seen.
        brightness = traj.slice_brightness()[:10]
        assert None not in brightness
        assert brightness != pytest.approx(brightness[::-1], abs=0.2), brightness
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

    def test_a_decode_of_large_volumes_comes_in_several_replies_and_is_shown_whole(
        self, traj, monkeypatch
    ):
        """Six volumes of 128 px, the largest box a page is sent, two to a reply here (a
        page reads a reply into one string, and V8 makes none longer than 47 volumes of
        128 px): the page asks for the rest from where each reply ends, and the slice
        viewer shows all six. (One reply held every volume of a decode.)
        """
        from cryodrgn.dashboard import volume_slice_viewer

        two = 2 * 4 * ((4 * 128**3 + 2) // 3)  # base64 characters of two volumes
        monkeypatch.setattr(
            particle_explorer, "_decode_z_values_to_vol_paths", _fake_decoder(128)
        )
        monkeypatch.setattr(volume_slice_viewer, "VOLUME_REPLY_CHARS", two)
        traj.choose_viewer("slice")
        traj.choose_tab("direct")
        traj.type_anchors(SIX)
        asked = requests_to(traj, "/api/trajectory_volumes")
        traj.decode()
        loads = [body for body in asked if body.get("volumes_from_cache")]
        assert {
            "ready": traj.state("ready")["ready"],
            "drawn": [card is not None for card in traj.slice_cards()[:6]],
            "asked from": [body.get("first", 0) for body in loads],
        } == {"ready": [True] * 6, "drawn": [True] * 6, "asked from": [0, 2, 4]}

    def test_the_slice_viewer_shows_the_volumes_kept_through_a_change_of_points(
        self, traj
    ):
        """The direct tab's line of ten points decoded, then 12 points chosen: one card
        for each volume the points kept, and none for the points that owe one.
        """
        traj.choose_viewer("slice")
        traj.choose_tab("direct")
        traj.decode()
        traj.choose_points(12)
        ready = traj.state("ready")["ready"]
        drawn = sum(card is not None for card in traj.slice_cards())

        assert {"points": len(ready), "cards": drawn} == {
            "points": 12,
            "cards": ready.count(True),
        }

    def in_3d(self, traj) -> None:
        """Choose the 3-D viewer; skip where the browser's WebGL does not draw."""
        from tests.dashboard.conftest import (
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
        # The orbit's own change of the picture is the measure: how much a step of the
        # slider changes it depends on the run's volumes.
        traj.orbit()
        orbited = traj.viewer_picture(after=second)
        turn = differs(second, orbited)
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

    @pytest.mark.parametrize("late", ["load_from_the_cache", "decode"])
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
            pytest.param("direct", 6, id="direct"),
        ],
    )
    def test_chimerax_chosen_again_during_decode_and_render_shows_the_images(
        self, traj, tab, positions
    ):
        """Decode and render, the slice viewer chosen during the decode, then ChimeraX
        again: the same decode serves both viewers and the page ends with every image.
        Meanwhile the button names the render only while ChimeraX is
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
        assert len(held.requests) == 1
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

    @pytest.mark.parametrize("reverse", [False, True], ids=["as typed", "reversed"])
    def test_a_line_decoded_in_the_slice_viewer_is_rendered_whole_in_chimerax(
        self, traj, pc1_volumes, reverse
    ):
        """Particles typed after the PC1 volumes, the slice viewer chosen and the
        waypoints decoded (and reversed); then the direct tab's line between the path's
        ends, PC1·1 and #84, decoded there too. ChimeraX chosen renders every position
        of the line, and nothing is left owed. (The line's end at #84 was ready from
        the waypoints' decode, so the line's decode left it out, and ChimeraX never
        rendered it: 'Render 1 volume' stayed owed, its tick not ready.)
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
# Journeys: failures
# ---------------------------------------------------------------------------


class TestFailuresAreShown:
    """The decode or the renderer fails on the server: the page names the failure, and the
    press that failed can be made again."""

    KEYWORD = "Decoding failed: the GPU is out of memory"
    PLAIN = "CUDA out of memory. Tried to allocate 2.00 GiB"

    def fail(self, monkeypatch, what: str, message: str, error=RuntimeError) -> None:
        """``what`` raises ``error(message)`` on the server. The routes of the analyze
        catalog and of its markers answer a ``ValueError`` with 400, any other with 500.
        """
        from cryodrgn.dashboard import (
            particle_explorer,
            routes_explorer,
            volume_slice_viewer,
        )

        def failing(*args, **kwargs):
            raise error(message)

        module, name = {
            "decode": (particle_explorer, "_decode_z_values_to_vol_paths"),
            "render": (particle_explorer, "render_landscape_cycle_static_views"),
            "catalog render": (
                volume_slice_viewer,
                "render_landscape_cycle_static_views",
            ),
            "catalog": (routes_explorer, "analyze_volumes_catalog_payload"),
            "markers": (routes_explorer, "analyze_volume_markers_payload"),
        }[what]
        monkeypatch.setattr(module, name, failing)

    @pytest.mark.parametrize(
        "what, error",
        [("catalog", RuntimeError), ("catalog", ValueError), ("markers", RuntimeError)],
        ids=["catalog, 500", "catalog, 400", "markers, 500"],
    )
    def test_a_catalog_the_server_cannot_make_is_named_and_asked_for_again(
        self, browser_page, stand_in_server, monkeypatch, browser_problems, what, error
    ):
        """The server cannot make the catalog of analyze volumes, or their markers on
        the plot (here, a folder of analyze's it may not read), and says why in its
        reply. The page names that failure, stays on the waypoint tab without a word
        about a missing PC1 traversal and offers nothing to decode; Reset asks again,
        and once the server can answer, the page shows the traversal and the failure is
        gone. (The reply was read as an empty catalog: the page said that the run had no
        PC1 traversal and moved to the direct tab, or, for the markers, offered ten
        volumes with no path on the plot, and nothing asked again.)
        """
        reason = "[Errno 13] Permission denied: 'analyze.2/pc1'"
        told = f"Could not load analyze volumes for manual selection: {reason}"
        browser_problems.allow(
            r"HTTP (400|500) GET /api/volume_viewer/analyze_",
            r"analyze volume catalog request failed",
        )
        self.fail(monkeypatch, what, reason, error)
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        traj.open_until("s.ticks >= 2 || s.error_line !== '' || s.note !== ''")
        failed = traj.state(
            "tab", "note", "error_line", "path_points", "ticks", "enabled"
        )
        failed["enabled"] = controls(failed, ("decode", "slider"))
        assert failed == {
            "tab": "waypoint",
            "note": "",
            "error_line": told,
            "path_points": 0,
            "ticks": 0,
            "enabled": {"decode": False, "slider": False},
        }

        monkeypatch.undo()
        traj.reset()
        assert traj.state("tab", "list_ids", "path_points", "error_line", "note") == {
            "tab": "waypoint",
            "list_ids": PC1,
            "path_points": 10,
            "error_line": "",
            "note": "",
        }

    @pytest.mark.parametrize("reply", ["not json", "ok false"])
    def test_a_catalog_reply_that_is_not_json_or_says_it_failed_is_named(
        self, browser_page, stand_in_server, browser_problems, reply
    ):
        """The reply to the request for the catalog of analyze volumes is not JSON (a
        server that fell over), or JSON whose ``ok`` is false. The page used to swallow
        the first and read the second as an empty catalog; now it says so where a user
        reads it, with the server's reason when it gives one, and logs the cause. Reset
        asks again, and once the catalog has come the failure is no longer named (it
        stayed on the error line).
        """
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

        if reply == "not json":
            status, body, told = 500, "not json", "."
        else:
            reason = "[Errno 13] Permission denied: 'analyze.2/pc1'"
            status, body = 200, json.dumps({"ok": False, "error": reason})
            told = f": {reason}"

        catalog = "**/api/volume_viewer/analyze_volumes?**"
        browser_page.route(
            catalog, lambda route: route.fulfill(status=status, body=body)
        )
        traj = TrajectoryPage(browser_page, stand_in_server["url"])
        traj.open_until("s.error_line !== '' || s.note !== ''")
        assert traj.state("tab", "note", "error_line", "path_points", "busy") == {
            "tab": "waypoint",
            "note": "",
            "error_line": f"Could not load analyze volumes for manual selection{told}",
            "path_points": 0,
            "busy": [],
        }
        assert any("analyze volume catalog request failed" in line for line in logged)

        browser_page.unroute(catalog)
        traj.reset()
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }

    @pytest.mark.parametrize("reply", ["an error", "none"])
    def test_other_axes_chosen_while_the_markers_fail_draw_the_path_on_them(
        self, traj, dashboard_experiment, monkeypatch, browser_problems, reply
    ):
        """Other axes chosen, and the markers of the analyze volumes for them cannot be
        had: the PC1 traversal is drawn on the new axes, each volume at its particle,
        the failure is named, and Reset keeps the traversal there. The next axes, once
        the markers come again, put each volume back at its place and take the failure
        away. (An error reply was read as no markers: nothing was named, and Reset left
        no path; with no reply the path stayed where the old axes had it.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_markers",
            r"request failed: .* GET /api/volume_viewer/analyze_markers",
            r"analyze volume markers request failed",
        )
        particle_of = {
            m["label"]: m["plot_row"]
            for m in discover_analyze_volume_markers(dashboard_experiment)
        }
        umap = dashboard_experiment.plot_df[["UMAP1", "UMAP2"]].values
        particles = umap[[particle_of[name] for name in PC1]]
        places = traj.path_xy()

        def drawn_at(points) -> bool:
            """Whether the path drawn goes through ``points`` (to three decimals)."""
            path = traj.path_xy()
            close = path.shape == points.shape and np.abs(path - points).max() < 1e-3

            return bool(close)

        markers = "**/api/volume_viewer/analyze_markers?**"

        if reply == "an error":
            reason = "[Errno 13] Permission denied: 'analyze.2/pc1'"
            self.fail(monkeypatch, "markers", reason)
            told = f"Could not load analyze volume positions for these axes: {reason}"
        else:
            traj.page.route(markers, lambda route: route.abort())
            told = "Could not load analyze volume positions for these axes."

        traj.choose_axes("UMAP1", "UMAP2")
        failed = traj.state("axes", "list_ids", "error_line")
        assert {**failed, "drawn at the particles": drawn_at(particles)} == {
            "axes": ["UMAP1", "UMAP2"],
            "list_ids": PC1,
            "error_line": told,
            "drawn at the particles": True,
        }, traj.path_xy()

        traj.reset()
        kept = traj.state("list_ids", "error_line")
        assert {**kept, "drawn at the particles": drawn_at(particles)} == {
            "list_ids": PC1,
            "error_line": told,
            "drawn at the particles": True,
        }, traj.path_xy()

        if reply == "an error":
            monkeypatch.undo()
        else:
            traj.page.unroute(markers)

        traj.choose_axes("PC1", "PC2")
        back = traj.state("list_ids", "error_line")
        assert {**back, "drawn at their places": drawn_at(places)} == {
            "list_ids": PC1,
            "error_line": "",
            "drawn at their places": True,
        }, traj.path_xy()

    @pytest.mark.parametrize("reply", ["an error", "none"])
    def test_a_session_given_back_while_the_markers_fail_keeps_the_volumes_in_place(
        self, traj, monkeypatch, browser_problems, reply
    ):
        """The waypoint tab gives back its path on the axes it was left on, and the
        markers of the analyze volumes, asked for again, cannot be had. Their places
        are still those of these axes: the PC1 volumes stay there, also through Reset,
        and the failure is named. Once the markers come again the failure is gone. (A
        failure took every place away, and the volumes moved to their particles.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_markers",
            r"request failed: .* GET /api/volume_viewer/analyze_markers",
            r"analyze volume markers request failed",
        )
        places = traj.path_xy()
        markers = "**/api/volume_viewer/analyze_markers?**"
        traj.choose_tab("direct")

        if reply == "an error":
            reason = "[Errno 13] Permission denied: 'analyze.2/pc1'"
            self.fail(monkeypatch, "markers", reason)
            told = f"Could not load analyze volume positions for these axes: {reason}"
        else:
            traj.page.route(markers, lambda route: route.abort())
            told = "Could not load analyze volume positions for these axes."

        traj.choose_tab("waypoint")
        assert traj.state("tab", "axes", "list_ids", "error_line") == {
            "tab": "waypoint",
            "axes": ["PC1", "PC2"],
            "list_ids": PC1,
            "error_line": told,
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

        traj.reset()
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": told,
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

        if reply == "an error":
            monkeypatch.undo()
        else:
            traj.page.unroute(markers)

        traj.choose_tab("direct")
        traj.choose_tab("waypoint")
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": "",
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

    def test_a_failure_named_after_a_markers_failure_stays_when_the_markers_come(
        self, traj, monkeypatch, browser_problems
    ):
        """The PC1 volumes rendered; other axes, for which the markers of the analyze
        volumes cannot be had; then a rotation of the images, which fails too: its
        failure takes the place of theirs on the error line. The markers that come for
        the next axes take away only a failure of their own: the rotation's is still
        named.
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_markers",
            r"HTTP 500 POST /api/",
            r"console error: ",
        )
        places = traj.path_xy()
        traj.decode()
        reason = "[Errno 13] Permission denied: 'analyze.2/pc1'"
        told = f"Could not load analyze volume positions for these axes: {reason}"
        self.fail(monkeypatch, "markers", reason)
        traj.choose_axes("UMAP1", "UMAP2")
        assert traj.state("error_line") == {"error_line": told}

        monkeypatch.undo()
        self.fail(monkeypatch, "catalog render", self.KEYWORD)
        traj.rotate_view()
        assert traj.state("error_line") == {"error_line": self.KEYWORD}

        traj.choose_axes("PC1", "PC2")
        traj.wait_for_path(places)
        assert traj.state("list_ids", "error_line") == {
            "list_ids": PC1,
            "error_line": self.KEYWORD,
        }
        np.testing.assert_allclose(traj.path_xy(), places, atol=1e-3)

    @pytest.mark.parametrize("reply", ["an error", "not json"])
    def test_a_path_handed_to_the_direct_tab_while_the_catalog_fails_is_drawn_there(
        self, browser_page, stand_in_server, monkeypatch, browser_problems, reply
    ):
        """The catalog of analyze volumes cannot be had; particles typed in the waypoint
        tab, then the direct tab. The direct tab draws its line between the typed
        path's ends, with as many points, the catalog's failure still named, and Decode
        decodes that line. (The direct tab waited for the catalog to take the path
        over: it kept the typed particles as its path, with the points menu at its
        default, and Decode decoded those particles. Then the line's latent points,
        once come, took the failure off the error line.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_volumes",
            r"analyze volume catalog request failed",
        )
        told = "Could not load analyze volumes for manual selection"

        if reply == "an error":
            self.fail(monkeypatch, "catalog", "[Errno 13] Permission denied: 'pc1'")
            told += ": [Errno 13] Permission denied: 'pc1'"
        else:
            browser_page.route(
                "**/api/volume_viewer/analyze_volumes?**",
                lambda route: route.fulfill(status=500, body="not json"),
            )
            told += "."

        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        decodes = requests_to(traj, "/api/trajectory_volumes")
        traj.open_until("s.error_line !== ''")
        traj.type_anchors(SIX)
        typed = traj.path_xy()
        assert len(typed) == len(SIX)

        traj.choose_tab("direct")
        traj.wait_state("s.viewer_message === ''")  # the catalog's failure has come
        traj.settle()
        assert traj.state("tab", "path_points", "points_menu", "error_line") == {
            "tab": "direct",
            "path_points": len(SIX),
            "points_menu": str(len(SIX)),
            "error_line": told,
        }
        line = np.linspace(typed[0], typed[-1], len(SIX))
        np.testing.assert_allclose(traj.path_xy(), line, atol=1e-3)

        traj.decode()
        asked = [
            {key: body.get(key) for key in ("anchor_indices", "n_points")}
            for body in decodes
            if body.get("decode_job_id")
        ]
        assert asked[:1] == [{"anchor_indices": None, "n_points": len(SIX)}]

    @pytest.mark.parametrize("catalog", ["fails", "comes"])
    def test_a_path_handed_to_the_direct_tab_on_axes_chosen_meanwhile_is_drawn_on_them(
        self,
        browser_page,
        stand_in_server,
        dashboard_experiment,
        browser_problems,
        catalog,
    ):
        """The catalog of analyze volumes fails as the page opens; particles typed in
        the waypoint tab, then the direct tab, which asks for the catalog again, and
        another x axis while it waits for it. The catalog fails again, or comes: the
        direct tab draws its line between the typed path's ends on the axes chosen,
        with as many points, and names the catalog's failure if it failed. (The line
        went between the places the ends had on the axes the path was handed over on.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_volumes",
            r"analyze volume catalog request failed",
        )
        told = "Could not load analyze volumes for manual selection: simulated failure"
        typed = dashboard_experiment.plot_df[["z0", "PC2"]].values[SIX]
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        with HeldReplies(
            browser_page,
            "**/api/volume_viewer/**",
            lambda request: "/api/volume_viewer/analyze_volumes?" in request.url,
        ) as held:
            with traj.overlapping():
                traj.open_until("s.axes.join() === 'PC1,PC2'")
                held.wait_for(1)

            held.fail(0)
            traj.wait_state(f"s.error_line === {json.dumps(told)}")
            traj.settle()
            traj.type_anchors(SIX)
            with traj.overlapping():
                traj.choose_tab("direct")
                held.wait_for(2)
                traj.choose("sx", "z0")
                traj.wait_for_path(typed)  # the typed path on the new axes

            if catalog == "fails":
                held.fail(1)
            else:
                held.release(1)

        traj.wait_state("s.viewer_message === ''")  # the catalog, or its failure
        traj.settle()
        assert traj.state(
            "tab", "axes", "path_points", "points_menu", "error_line"
        ) == {
            "tab": "direct",
            "axes": ["z0", "PC2"],
            "path_points": len(SIX),
            "points_menu": str(len(SIX)),
            "error_line": told if catalog == "fails" else "",
        }
        line = np.linspace(typed[0], typed[-1], len(SIX))
        np.testing.assert_allclose(traj.path_xy(), line, atol=1e-3)

    @pytest.mark.parametrize("catalog", ["fails", "comes"])
    def test_a_path_handed_over_before_the_axes_chosen_are_drawn_is_drawn_on_them(
        self,
        browser_page,
        stand_in_server,
        dashboard_experiment,
        browser_problems,
        catalog,
    ):
        """The catalog of analyze volumes fails as the page opens; particles typed in
        the waypoint tab, then the direct tab, which asks for the catalog again, and
        another x axis while it waits for it. The catalog fails again, or comes, before
        the plot of the axes chosen is drawn: once it is, the direct tab draws its line
        between the typed path's ends on those axes, with as many points, and names the
        catalog's failure if it failed. (The line went between the places the ends had
        on the axes the path was handed over on, and stayed there once the plot was
        drawn.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_volumes",
            r"analyze volume catalog request failed",
        )
        told = "Could not load analyze volumes for manual selection: simulated failure"
        typed = dashboard_experiment.plot_df[["z0", "PC2"]].values[SIX]
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        with HeldReplies(
            browser_page,
            "**/api/volume_viewer/**",
            lambda request: "/api/volume_viewer/analyze_volumes?" in request.url,
        ) as held:
            with traj.overlapping():
                traj.open_until("s.axes.join() === 'PC1,PC2'")
                held.wait_for(1)

            held.fail(0)
            traj.wait_state(f"s.error_line === {json.dumps(told)}")
            traj.settle()
            traj.type_anchors(SIX)
            with HeldReplies(
                browser_page, "**/api/scatter?**", lambda r: "x=z0" in r.url
            ) as plot:
                with traj.overlapping():
                    traj.choose_tab("direct")
                    held.wait_for(2)
                    traj.choose("sx", "z0")
                    plot.wait_for(1)

                    if catalog == "fails":
                        held.fail(1)
                    else:
                        held.release(1)

                    held.requests[1].response()
                    traj.wait_state("s.viewer_message === ''")  # the catalog's reply

        traj.wait_state("s.axes.join() === 'z0,PC2' && s.busy.indexOf('plot') < 0")
        traj.settle()
        assert traj.state(
            "tab", "axes", "path_points", "points_menu", "error_line"
        ) == {
            "tab": "direct",
            "axes": ["z0", "PC2"],
            "path_points": len(SIX),
            "points_menu": str(len(SIX)),
            "error_line": told if catalog == "fails" else "",
        }
        line = np.linspace(typed[0], typed[-1], len(SIX))
        np.testing.assert_allclose(traj.path_xy(), line, atol=1e-3)

    @pytest.mark.parametrize("catalog", ["fails", "comes"])
    def test_a_path_handed_over_while_the_plot_of_the_axes_chosen_fails_is_drawn(
        self,
        browser_page,
        stand_in_server,
        dashboard_experiment,
        browser_problems,
        catalog,
    ):
        """The catalog of analyze volumes fails as the page opens; particles typed in
        the waypoint tab, then the direct tab, which asks for the catalog again, and
        another x axis while it waits for it. The catalog fails again, or comes, and
        then the plot of the axes chosen fails: the direct tab draws its line on the
        plot still shown, with as many points as the typed path. 8 points chosen then
        give a line of 8 points, and choosing the x axis of that plot again keeps
        them, the line's ends at the typed path's ends. (The direct tab went on waiting
        for the plot that failed: it kept the typed particles as its path, with the
        points menu at its default; 8 points chosen then drew those particles at their
        places on the axes chosen, and choosing the x axis again drew the line with 6
        points.)
        """
        browser_problems.allow(
            r"HTTP 500 GET /api/volume_viewer/analyze_volumes",
            r"analyze volume catalog request failed",
            r"HTTP 500 GET /api/scatter",
            r"simulated failure",
        )
        told = "Could not load analyze volumes for manual selection: simulated failure"
        typed = np.asarray(
            dashboard_experiment.plot_df[["PC1", "PC2"]].values[SIX], dtype=np.float64
        )
        traj = TrajectoryPage(
            browser_page, stand_in_server["url"], zdim=stand_in_server["zdim"]
        )
        with HeldReplies(
            browser_page,
            "**/api/volume_viewer/**",
            lambda request: "/api/volume_viewer/analyze_volumes?" in request.url,
        ) as held:
            with traj.overlapping():
                traj.open_until("s.axes.join() === 'PC1,PC2'")
                held.wait_for(1)

            held.fail(0)
            traj.wait_state(f"s.error_line === {json.dumps(told)}")
            traj.settle()
            traj.type_anchors(SIX)
            with HeldReplies(
                browser_page, "**/api/scatter?**", lambda r: "x=z0" in r.url
            ) as plot:
                with traj.overlapping():
                    traj.choose_tab("direct")
                    held.wait_for(2)
                    traj.choose("sx", "z0")
                    plot.wait_for(1)

                    if catalog == "fails":
                        held.fail(1)
                    else:
                        held.release(1)

                    held.requests[1].response()
                    traj.wait_state("s.viewer_message === ''")  # the catalog's reply
                    plot.fail(0)
                    plot.requests[0].response()

        traj.settle()
        once_failed = traj.state("tab", "path_points", "points_menu")
        with traj.overlapping():
            traj.choose_points(8)

        traj.settle()
        traj.choose("sx", "PC1")
        traj.wait_state("s.axes.join() === 'PC1,PC2' && s.busy.indexOf('plot') < 0")
        traj.settle()
        # Only the ends: the axis change binds the line's inner points to particles.
        path = traj.path_xy()
        ends = np.asarray([path[0], path[-1]], dtype=np.float64)
        assert {
            "once the plot failed": once_failed,
            **traj.state("tab", "path_points", "points_menu"),
            "ends": np.round(ends, 3).tolist(),
        } == {
            "once the plot failed": {
                "tab": "direct",
                "path_points": len(SIX),
                "points_menu": str(len(SIX)),
            },
            "tab": "direct",
            "path_points": 8,
            "points_menu": "8",
            "ends": np.round([typed[0], typed[-1]], 3).tolist(),
        }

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
        a decode brings them back. The slider goes back to a point still ready, and the
        point highlighted on the plot goes with it. (Every tick stayed ready and
        Decode/Render off, and Save of the deleted files stayed offered, to fail again.)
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
        at = traj.state("active_tick", "highlighted")
        assert at["highlighted"] == [str(at["active_tick"] + 1)]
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
