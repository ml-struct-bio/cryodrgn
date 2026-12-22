"""The volume landscape page: the sketched volumes of a run, chosen on a plot and animated.

Journeys come first. A user looks at the plot, picks volumes with a button, a double click
or a lasso, and watches them in the animation panel, which the 3-D landscape page has too.
The animations are ChimeraX renders; ``stand_in_volume_renders`` replaces ChimeraX by
renders that name their volume, so that a test can tell what a panel was given.

Then the replies of the page's routes: for landscape folders in every state they are
found in, and for requests the page does not make. Last come three classes that belong to
the tests of volumes and ChimeraX and are kept here as they were.
"""

from __future__ import annotations

import base64
import shutil
from pathlib import Path

import numpy as np
import pytest

from cryodrgn import utils
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard.landscape_volpca import (
    _plot_color_mode_is_continuous_numeric,
    clear_landscape_animation_cache,
)
from tests.dashboard.conftest import (
    DASHBOARD_ANALYZE_EPOCH as _ANALYZE_EPOCH,
    dashboard_live_server,
    decode_plotly_figure,
)
from tests.dashboard.interface_pages.landscape import VolumeLandscapePage, uncircled
from tests.dashboard.interface_pages.latent3d import Landscape3dPage
from tests.dashboard.stand_ins import stand_in_volume_renders, volumes_in_gif

pytestmark = pytest.mark.dashboard

_LANDSCAPE_K = 3


class _FakeVolPcaObj:
    """Stand-in for sklearn PCA with ``explained_variance_ratio_`` (pickle-safe)."""

    explained_variance_ratio_ = np.array([0.453, 0.12], dtype=np.float64)


def _write_landscape_bundle(
    root: Path,
    *,
    epoch: int = _ANALYZE_EPOCH,
    k: int = _LANDSCAPE_K,
    with_states: bool = False,
    with_evr: bool = False,
    bad_centers: bool = False,
) -> tuple[str, str]:
    """Minimal ``landscape.{epoch}`` tree under ``root`` for unit tests."""
    land = root / f"landscape.{epoch}"
    if land.is_dir():
        shutil.rmtree(land)
    km = land / f"kmeans{k}"
    km.mkdir(parents=True)
    pc = np.array(
        [[0.0, 0.1], [1.0, -0.5], [0.2, 0.3]],
        dtype=np.float64,
    )
    utils.save_pkl(pc, land / f"vol_pca_{k}.pkl")
    for i in range(1, k + 1):
        (km / f"vol_{i:03d}.mrc").write_bytes(b"\x00")
    centers_path = km / "centers_ind.txt"
    if bad_centers:
        centers_path.write_text("0\n1\n", encoding="utf-8")
    else:
        with centers_path.open("w", encoding="utf-8") as fh:
            for row in range(k):
                fh.write(f"{row}\n")
    umap_full = np.array(
        [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0], [6.0, 7.0], [8.0, 9.0]],
        dtype=np.float64,
    )
    utils.save_pkl(umap_full, land / "umap.pkl")
    if with_states:
        sk = land / "sketch_clustering_0.5"
        sk.mkdir()
        utils.save_pkl(np.array([0, 1, 2], dtype=np.int64), sk / "state_labels.pkl")
    if with_evr:
        utils.save_pkl(_FakeVolPcaObj(), land / "vol_pca_obj.pkl")
    return str(land), str(km)


@pytest.fixture(autouse=True)
def _reset_landscape_animation_cache() -> None:
    yield
    clear_landscape_animation_cache()


@pytest.fixture
def sketch(browser_page, dashboard_landscape_volpca_live_url) -> VolumeLandscapePage:
    """The volume landscape page of a run with three sketched volumes, open."""
    return VolumeLandscapePage(browser_page, dashboard_landscape_volpca_live_url).open()


def _matches(plotted: list[dict], sent: list[dict]) -> None:
    """The plot holds, volume for volume, what the server sent."""
    assert [p["volume"] for p in plotted] == [p["volume"] for p in sent]
    for shown, wanted in zip(plotted, sent):
        assert (shown["x"], shown["y"]) == pytest.approx((wanted["x"], wanted["y"]))
        if isinstance(wanted["colour"], str):
            assert shown["colour"] == wanted["colour"]
        else:
            assert shown["colour"] == pytest.approx(wanted["colour"])


# ---------------------------------------------------------------------------
# Journeys: the plot and the selection
# ---------------------------------------------------------------------------


class TestVolumeLandscapePlot:
    """A user looks at the sketched volumes of a run and picks some of them."""

    def test_axes_and_colours_plot_what_the_server_sends(self, sketch):
        page = sketch
        state = page.state()
        assert (state["x"], state["y"], state["colour"]) == ("pc:0", "pc:1", "none")
        assert [axis["label"] for axis in state["axes_offered"]] == [
            "Vol PC1",
            "Vol PC2",
            "UMAP1",
            "UMAP2",
        ]
        assert state["colours_unavailable"] == ["state"], "this run has no states"
        assert state["plot"] == {
            "volumes": [1, 2, 3],
            "titles": ["Vol PC1", "Vol PC2"],
            "letters": 0,
            "others_dimmed": False,
        }
        grey = page.points()
        _matches(grey, page.server_points())

        page.choose_colour("labels")
        by_label = page.points()
        _matches(by_label, page.server_points())
        assert {p["colour"] for p in by_label}.isdisjoint({p["colour"] for p in grey})

        page.choose_colour("znorm")
        _matches(page.points(), page.server_points())
        assert all(isinstance(p["colour"], float) for p in page.points())

        page.choose_x("umap:0")
        _matches(page.points(), page.server_points())
        assert page.state()["plot"]["titles"] == ["Volume UMAP1", "Vol PC2"]

        page.choose_y("umap:0")
        state = page.state()
        assert (state["x"], state["y"]) == ("umap:1", "umap:0"), "x must give way to y"
        assert state["plot"]["titles"] == ["Volume UMAP2", "Volume UMAP1"]
        _matches(page.points(), page.server_points())
        assert state["status"] == ""

    def test_volumes_chosen_at_random_are_lettered_until_cleared(self, sketch):
        page = sketch
        page.choose_random_volumes()
        panel = page.state()["volumes"]
        chosen = {v["volume"]: v["letter"] for v in panel["selected"]}
        assert list(chosen.items()) == [(1, "A"), (2, "B"), (3, "C")]
        assert panel["summary"] == "3/3 sketched volumes selected"

        def lettered() -> None:
            """Each point carries the letter of its volume, and no letter is elsewhere."""
            points = page.points()
            assert all(point["highlighted"] for point in points)
            assert {p["volume"]: p["letter"] for p in points} == chosen
            assert page.state()["plot"]["letters"] == len(chosen)

        lettered()
        page.choose_colour("labels")
        lettered()
        page.choose_x("umap:0")
        lettered()
        _matches(page.points(), page.server_points())

        page.clear_volumes()
        state = page.state()
        assert state["volumes"]["summary"] == "0/3 sketched volumes selected"
        assert state["volumes"]["selected"] == [] and state["plot"]["letters"] == 0
        assert not any(p["letter"] or p["highlighted"] for p in page.points())

    def test_double_clicks_and_a_lasso_choose_volumes(
        self, browser_page, dashboard_landscape_volpca_live_url
    ):
        """A double click adds or removes one volume and keeps the letters of the
        others; a lasso replaces the selection. The colour is changed first: each
        redraw once added another set of click handlers, and a double click then
        toggled a volume in and out again. An axis is changed before a chosen volume
        is double-clicked again, because of the defect recorded in the next test."""
        page = VolumeLandscapePage(browser_page, dashboard_landscape_volpca_live_url)
        page.open_with_webgl().choose_colour("labels")
        page.choose_colour("none")

        def chosen() -> dict:
            state = page.state()
            letters = {v["volume"]: v["letter"] for v in state["volumes"]["selected"]}
            marked = [p for p in page.points() if p["highlighted"]]
            dimmed = state["plot"]["others_dimmed"]
            assert {p["volume"]: p["letter"] for p in marked} == letters
            assert dimmed == bool(letters), "the volumes not chosen are dimmed"
            return letters

        page.double_click_volume(2)
        assert chosen() == {2: "A"}
        page.double_click_volume(1)
        assert chosen() == {2: "A", 1: "B"}
        page.choose_x("umap:0")
        assert chosen() == {2: "A", 1: "B"}
        page.double_click_volume(2)
        assert chosen() == {1: "B"}
        page.lasso([1, 3])
        assert chosen() == {1: "A", 3: "B"}
        page.clear_volumes()
        assert chosen() == {}

    def test_a_colour_change_leaves_each_point_its_volume(
        self, browser_page, dashboard_landscape_volpca_live_url
    ):
        page = VolumeLandscapePage(browser_page, dashboard_landscape_volpca_live_url)
        page.open_with_webgl().double_click_volume(2)
        page.choose_colour("labels")
        page.double_click_volume(2)
        assert page.state()["volumes"]["selected"] == []
        assert page.label_on(1).startswith("volume: 1")


# ---------------------------------------------------------------------------
# Journeys: the animation panel, on both pages that have it
# ---------------------------------------------------------------------------

_VIEW = "camera 1,0,0,0,0,1,0,0,0,0,1,0"
_OTHER_VIEW = "camera 0,1,0,0,1,0,0,0,0,0,1,0"


@pytest.fixture(scope="class")
def stand_in_server(dashboard_workdir_with_landscape_full):
    """A dashboard whose ChimeraX is the stand-in, on a run with both landscape pages."""
    with stand_in_volume_renders() as asked, dashboard_live_server(
        dashboard_workdir_with_landscape_full
    ) as url:
        yield {"url": url, "asked": asked}


_PANEL_PAGES = {
    "volume landscape": VolumeLandscapePage,
    "3-D landscape": Landscape3dPage,
}


@pytest.fixture(params=list(_PANEL_PAGES))
def panel_page(request, browser_page, stand_in_server):
    return _PANEL_PAGES[request.param](browser_page, stand_in_server["url"]).open()


def _of(state: dict, *keys: str) -> list:
    return [state[key] for key in keys]


class TestVolumeAnimationPanel:
    """A user watches the chosen volumes in the animation panel (ChimeraX stand-ins)."""

    def test_the_panel_shows_the_chosen_volumes_and_saves_them(
        self, panel_page, stand_in_server, tmp_path
    ):
        page, renders = panel_page, stand_in_server["asked"]
        page.choose_random_volumes()
        panel = page.state()["volumes"]
        chosen = sorted(v["volume"] for v in panel["selected"])
        letters = sorted(v["letter"] for v in panel["selected"])
        assert _of(panel, "previews", "can_save", "can_turn") == [0, False, False]

        made = page.animated(lambda: page.choose_animation("cycle"))
        assert made["asked"]["vol_indices"] == chosen
        assert (made["asked"]["mode"], made["asked"]["color_mode"]) == ("cycle", "none")
        panel, [preview] = page.state()["volumes"], page.previews()
        assert panel["says"].startswith("Finished animating in ")
        assert _of(panel, "previews", "can_save", "can_turn") == [1, True, True]
        assert panel["view_matrix"] == _VIEW, "the view the renderer reported"
        assert preview["gif"] == base64.b64decode(made["reply"]["items"][0]["gif_b64"])
        assert volumes_in_gif(preview["gif"]) == chosen
        played = page.preview_letters(2)
        assert {uncircled(letter) for letter in played} <= set(letters), played

        made = page.animated(lambda: page.choose_colour("znorm"))
        assert made["asked"]["color_mode"] == "znorm"
        assert page.previews()[0]["covariate"].startswith("znorm")
        assert len({render["colour"] for render in renders[-len(chosen) :]}) > 1

        made = page.animated(lambda: page.turn_view("x", 30))
        assert made["asked"]["view_rotations"] == {"x": 30, "y": 0, "z": 0}
        assert renders[-1]["turns"] == [("x", 30.0)]

        page.apply_view_matrix("camera 1,2")
        assert "View matrix must contain 12 numbers" in page.state()["volumes"]["says"]
        made = page.animated(lambda: page.apply_view_matrix(_OTHER_VIEW))
        assert made["asked"]["view_matrix"] == _OTHER_VIEW
        assert (renders[-1]["camera"], renders[-1]["turns"]) == (_OTHER_VIEW[7:], [])

        shown = page.previews()[0]["gif"]
        assert page.save_animations(str(tmp_path)) == f"Saved: {tmp_path / 'cycle.gif'}"
        assert (tmp_path / "cycle.gif").read_bytes() == shown

        made = page.animated(lambda: page.choose_animation("rotate"))
        tiles = page.previews()
        assert made["asked"]["mode"] == "rotate_each" and len(tiles) == len(chosen)
        assert [volumes_in_gif(tile["gif"]) for tile in tiles] == [[v] for v in chosen]
        assert sorted(uncircled(tile["letter"]) for tile in tiles) == letters
        assert page.state()["volumes"]["frames"] == made["asked"]["gif_frames"] == 20

        page.choose_animation("disabled")
        page.wait_panel("s.previews === 0 && /^Animation disabled/.test(s.says)")
        panel = page.state()["volumes"]
        assert _of(panel, "can_save", "can_turn", "frames") == [False, False, None]
        assert sorted(v["volume"] for v in panel["selected"]) == chosen

    def test_a_preview_names_a_volume_by_the_letter_it_has_on_the_plot(
        self, browser_page, stand_in_server
    ):
        page = VolumeLandscapePage(browser_page, stand_in_server["url"])
        page.open_with_webgl().double_click_volume(2)
        page.double_click_volume(1)
        on_plot = {
            v["volume"]: v["letter"] for v in page.state()["volumes"]["selected"]
        }
        page.animated(lambda: page.choose_animation("rotate"))
        in_panel = {
            volumes_in_gif(tile["gif"])[0]: tile["letter"] for tile in page.previews()
        }
        assert in_panel == on_plot


# ---------------------------------------------------------------------------
# Server replies
# ---------------------------------------------------------------------------


@pytest.fixture
def landscape_with(dashboard_workdir_plain_copy):
    """Write a landscape folder into a run that has none, and return a client on the
    run; the folder is taken away again afterwards.

    ``change(folder, volumes_folder)`` alters what ``_write_landscape_bundle`` wrote.
    """
    run = Path(dashboard_workdir_plain_copy)

    def write(change=None, **options):
        land, volumes = _write_landscape_bundle(run, **options)
        if change:
            change(Path(land), Path(volumes))
        return dash_app.create_app(workdir=str(run)).test_client()

    yield write
    shutil.rmtree(run / f"landscape.{_ANALYZE_EPOCH}", ignore_errors=True)


@pytest.fixture
def renders():
    """ChimeraX replaced by the stand-ins; the list of what they were asked for."""
    with stand_in_volume_renders() as asked:
        yield asked


def _no_particle_umap(folder: Path, volumes: Path) -> None:
    (folder / "umap.pkl").unlink()


def _a_mean_volume_too(folder: Path, volumes: Path) -> None:
    (volumes / "vol_mean.mrc").write_bytes(b"\x00")


def _a_volume_missing(folder: Path, volumes: Path) -> None:
    (volumes / "vol_003.mrc").unlink()


def _no_volume_files(folder: Path, volumes: Path) -> None:
    for volume in volumes.glob("vol_*.mrc"):
        volume.unlink()


def _no_folder_of_volumes(folder: Path, volumes: Path) -> None:
    shutil.rmtree(volumes)


def _a_list_for_a_table(folder: Path, volumes: Path) -> None:
    utils.save_pkl(np.array([1.0, 2.0]), folder / f"vol_pca_{_LANDSCAPE_K}.pkl")


def _nothing_at_all(folder: Path, volumes: Path) -> None:
    shutil.rmtree(folder)


_COMPLETE = {"ok": True, "n_volumes": 3, "n_pc": 2, "n_umap": 2, "kmeans_k": 3}
_THREE = {"volumes": ["1", "2", "3"]}

# What the landscape folder holds; what ``meta`` then says; a plot the page may ask for;
# what the scatter route answers (the reason, when it refuses).
_LANDSCAPE_FOLDERS = [
    pytest.param(
        {},
        {**_COMPLETE, "has_state_color": False, "explained_variance_ratio": None},
        {},
        {**_THREE, "x": "Vol PC1", "colours": 1},
        id="as analyze_landscape writes it",
    ),
    pytest.param(
        {"with_states": True},
        {**_COMPLETE, "has_state_color": True},
        {"color": "state"},
        {**_THREE, "colours": 3},
        id="with agglomerative states",
    ),
    pytest.param(
        {"with_evr": True},
        {**_COMPLETE, "explained_variance_ratio": [0.453, 0.12]},
        {},
        {**_THREE, "x": "Vol PC1 (45.3%)", "y": "Vol PC2 (12.0%)"},
        id="with the variance each PC explains",
    ),
    pytest.param(
        {"change": _a_mean_volume_too},
        _COMPLETE,
        {},
        _THREE,
        id="with a mean volume beside the sketched ones",
    ),
    pytest.param(
        {"change": _no_particle_umap},
        {**_COMPLETE, "n_umap": 0},
        {"axis_x": "umap:0"},
        "UMAP axes need landscape umap.pkl",
        id="without the particle UMAP",
    ),
    pytest.param(
        {"bad_centers": True},
        {**_COMPLETE, "n_umap": 0},
        {},
        "centers_ind.txt has 2 rows but vol_pca has 3",
        id="with a centre particle missing",
    ),
    pytest.param(
        {"change": _a_volume_missing},
        _COMPLETE,
        {},
        "Found 2 vol_*.mrc files but vol_pca has 3 rows",
        id="with a volume file missing",
    ),
    pytest.param(
        {"change": _a_list_for_a_table},
        {"ok": False, "error": "Expected 2-D vol PCA array"},
        {},
        "Expected 2-D vol PCA array",
        id="with a PCA file that is not a table",
    ),
    pytest.param(
        {"change": _no_folder_of_volumes},
        {"ok": False, "error": "No vol_pca_<K>.pkl + kmeans<K> pair"},
        {},
        "No vol_pca_<K>.pkl + kmeans<K> pair",
        id="without the folder of volumes",
    ),
    pytest.param(
        {"change": _nothing_at_all},
        {"ok": False, "error": "No landscape.N directories found"},
        {},
        "No landscape outputs for this workdir",
        id="without a landscape folder",
    ),
]

# A plot request on a complete landscape, and the coordinates or the refusal it gets.
_PLOT_REQUESTS = [
    ({"axis_x": "pc:0", "axis_y": "pc:1"}, ([0.0, 1.0, 0.2], [0.1, -0.5, 0.3])),
    ({"pc_x": 1, "pc_y": 0}, ([0.1, -0.5, 0.3], [0.0, 1.0, 0.2])),
    ({"pc_x": "one", "pc_y": 0}, "pc_x must be an integer."),
    ({"axis_x": "UMAP:0", "axis_y": " umap:1 "}, ([0.0, 2.0, 4.0], [1.0, 3.0, 5.0])),
    ({"axis_x": "pc:0", "axis_y": "pc:1", "color": "None"}, ([0.0, 1.0, 0.2], None)),
    ({"axis_x": "pc:0"}, "Provide both axis_x and axis_y"),
    ({"axis_x": "pc:0", "axis_y": "pc:0"}, "Choose two distinct axes"),
    ({"axis_x": "first", "axis_y": "pc:1"}, "Invalid axis 'first'"),
    ({"axis_x": "tsne:0", "axis_y": "pc:1"}, "Unknown axis kind"),
    ({"axis_x": "pc:one", "axis_y": "pc:1"}, "Invalid axis index"),
    ({"axis_x": "pc:-1", "axis_y": "pc:1"}, "must be non-negative"),
    ({"axis_x": "pc:7", "axis_y": "pc:0"}, "PCA axis out of range (0..1)"),
    ({"axis_x": "umap:9", "axis_y": "umap:0"}, "UMAP axis out of range (0..1)"),
    ({"axis_x": "pc:0", "axis_y": "pc:1", "color": "nope"}, "bad color column"),
    ({"axis_x": "pc:0", "axis_y": "pc:1", "color": "STATE"}, "is not available"),
]

_GENERATE = "/api/landscape_volpca/generate_animations"
_SAVE = "/api/landscape_volpca/save_animations"

# An animation request, and what then reaches the renderer and comes back to the page.
_ANIMATION_REQUESTS = [
    (
        "two volumes, one after the other",
        {"vol_indices": [2, 1]},
        {
            "rendered": [1, 2],
            "turns": [],
            "camera": None,
            "previews": [("cycle", None)],
            "letters": ["A", "B"],
            "timing": (8, 100),
            "played": [[1, 2]],
            "view": _VIEW,
        },
    ),
    (
        "one volume",
        {"volumes": [3]},
        {"previews": [("cycle", 3)], "letters": ["A"], "played": [[3]]},
    ),
    (
        "no more than thirty frames for a volume",
        {"vol_indices": [1, 2], "cycle_frames_per_vol": 100},
        {"timing": (30, 30)},
    ),
    (
        "a view turned about two axes",
        {"vol_indices": [1], "view_rotations": {"x": 90, "y": 0, "z": -45}},
        {"turns": [("x", 90.0), ("z", -45.0)], "camera": None},
    ),
    (
        "a view given as a matrix, which overrides turns",
        {"vol_indices": [1], "view_matrix": _OTHER_VIEW, "view_rotations": {"x": 90}},
        {"turns": [], "camera": _OTHER_VIEW[7:], "view": _OTHER_VIEW},
    ),
    (
        "each volume turning, in no fewer than four frames",
        {"vol_indices": [3, 1], "mode": "rotate_each", "gif_frames": 2},
        {
            "rendered": [1, 3],
            "frames": 4,
            "previews": [("rotate", 1), ("rotate", 3)],
            "letters": ["A", "B"],
            "played": [[1], [3]],
        },
    ),
    (
        "each volume lettered as the page letters it",
        {
            "vol_indices": [3, 1],
            "mode": "rotate_each",
            "vol_labels": {"3": "A", "1": "B"},
        },
        {"previews": [("rotate", 1), ("rotate", 3)], "letters": ["B", "A"]},
    ),
    (
        "letters for only some of the volumes, which are then lettered by number",
        {"vol_indices": [3, 1], "mode": "rotate_each", "vol_labels": {"3": "A"}},
        {"previews": [("rotate", 1), ("rotate", 3)], "letters": ["A", "B"]},
    ),
    (
        "coloured by a latent PC",
        {"vol_indices": [1], "color_mode": "PC1"},
        {"covariate": "latent-space PC1"},
    ),
    (
        "coloured by k-means labels",
        {"vol_indices": [1], "color": "labels"},
        {"covariate": "k-means labels"},
    ),
    (
        "coloured by states the landscape does not have",
        {"vol_indices": [1], "color_mode": "state"},
        {"covariate": None},
    ),
]

_REFUSED_ANIMATIONS = [
    (_GENERATE, {}, "Provide vol_indices"),
    (_GENERATE, {"vol_indices": ["first"]}, "vol_indices must be integers"),
    (_GENERATE, {"vol_indices": [99]}, "No valid k-means sketch volumes"),
    (_GENERATE, {"vol_indices": [1], "mode": "both"}, "no longer supported"),
    (_GENERATE, {"vol_indices": [1], "vol_labels": ["A"]}, "map volume numbers"),
    (_GENERATE, {"vol_indices": [1], "vol_labels": {"1": ""}}, "map volume numbers"),
    (
        _GENERATE,
        {"vol_indices": [1], "mode": "spin"},
        'must be "cycle" or "rotate_each"',
    ),
    (_GENERATE, {"vol_indices": [1], "view_rotations": [1, 2, 3]}, "must be an object"),
    (
        _GENERATE,
        {"vol_indices": [1], "view_rotations": {"x": "left"}},
        "view_rotations.x must be a number",
    ),
    (
        _GENERATE,
        '{"vol_indices": [1], "view_rotations": {"y": NaN}}',
        "view_rotations.y must be finite",
    ),
    (
        _GENERATE,
        {"vol_indices": [1], "view_matrix": 12},
        "view_matrix must be a string",
    ),
    (_GENERATE, {"vol_indices": [1], "view_matrix": "camera 1,2"}, "12 numbers"),
    (_SAVE, {}, "Missing token"),
    (_SAVE, {"token": "nope", "out_dir": 123}, "out_dir must be a string"),
    (_SAVE, {"token": "nope"}, "Unknown or expired animation batch"),
]


class TestVolumeLandscapeReplies:
    """What the routes of the volume landscape page return."""

    @pytest.mark.parametrize("folder, meta, asked, plotted", _LANDSCAPE_FOLDERS)
    def test_what_the_landscape_folder_holds_decides_what_can_be_plotted(
        self, landscape_with, folder, meta, asked, plotted
    ):
        client = landscape_with(**folder)
        said = client.get("/api/landscape_volpca/meta").get_json()
        for key, wanted in meta.items():
            assert wanted in said[key] if key == "error" else said[key] == wanted, key
        reply = client.get(
            "/api/landscape_volpca/scatter",
            query_string={"axis_x": "pc:0", "axis_y": "pc:1", **asked},
        )
        if isinstance(plotted, str):
            assert reply.status_code == 400 and plotted in reply.get_json()["error"]
            return
        assert reply.status_code == 200, reply.get_data(as_text=True)[:300]
        figure = decode_plotly_figure(reply.get_json())
        colour = figure["data"][0]["marker"]["color"]
        got = {
            "volumes": figure["data"][0]["ids"],
            "x": figure["layout"]["xaxis"]["title"]["text"],
            "y": figure["layout"]["yaxis"]["title"]["text"],
            "colours": len(set(colour)) if isinstance(colour, list) else 1,
        }
        assert {key: got[key] for key in plotted} == plotted

    @pytest.mark.parametrize(
        "change, path, told",
        [
            (_nothing_at_all, "/landscape-volpca", "No landscape.N folders in this"),
            (
                _no_folder_of_volumes,
                "/landscape-volpca",
                "No complete landscape output",
            ),
            (_nothing_at_all, "/landscape-full-3d", "(from <code>cryodrgn analyze_la"),
        ],
        ids=["no landscape folder", "an unfinished one", "none for the 3-D landscape"],
    )
    def test_a_run_whose_landscape_cannot_be_shown_gets_a_page_that_says_why(
        self, landscape_with, change, path, told
    ):
        page = landscape_with(change=change).get(path)
        assert page.status_code == 200 and told in page.get_data(as_text=True)

    @pytest.mark.parametrize(
        "change",
        [_a_volume_missing, _no_volume_files],
        ids=["a volume file missing", "no volume files"],
    )
    def test_a_colour_is_told_continuous_by_the_particles_without_all_volumes(
        self, tmp_path, dashboard_experiment, change
    ):
        """The previews of an animation ask whether its colour is a continuous
        covariate. With fewer volume files than rows of the PCA table, the particles'
        own values tell, as every other reader of the k-means folder takes it. No route
        reaches this with the volume files missing: an animation is refused before.
        (With no volume file at all, it raised IndexError.)
        """
        land, volumes = _write_landscape_bundle(tmp_path)
        change(Path(land), Path(volumes))

        assert _plot_color_mode_is_continuous_numeric(
            dashboard_experiment, "znorm", landscape_dir=land
        )

    def test_every_axis_and_colour_the_page_is_told_of_is_plotted(
        self, flask_client_landscape
    ):
        """The page builds its menus from ``meta``, and the scatter route checks them
        again; an entry offered and then refused is a dead one (every column with a
        capital letter once was), and so is one that is accepted and colours nothing."""
        client = flask_client_landscape
        meta = client.get("/api/landscape_volpca/meta").get_json()
        axes = [f"pc:{i}" for i in range(meta["n_pc"])]
        axes += [f"umap:{i}" for i in range(meta["n_umap"])]
        colours = [option["value"] for option in meta["color_options"]]
        assert len(axes) == 4 and {"none", "state", "labels", "UMAP1"} <= set(colours)
        assert meta["has_state_color"] is False, "the page greys the entry out by this"
        asked = [{"axis_x": axis, "axis_y": axes[i - 1]} for i, axis in enumerate(axes)]
        asked += [
            {"axis_x": "pc:0", "axis_y": "pc:1", "color": colour}
            for colour in colours
            if colour != "state"
        ]
        for query in asked:
            reply = client.get("/api/landscape_volpca/scatter", query_string=query)
            assert reply.status_code == 200, (query, reply.get_data(as_text=True)[:200])
            trace = decode_plotly_figure(reply.get_json())["data"][0]
            assert len(trace["x"]) == meta["n_volumes"], query
            if query.get("color", "none") != "none":
                assert isinstance(trace["marker"]["color"], list), query

    @pytest.mark.parametrize("asked, answer", _PLOT_REQUESTS)
    def test_a_plot_request_gets_its_coordinates_or_the_reason_it_cannot(
        self, flask_client_landscape, asked, answer
    ):
        """The volumes' places on the axes asked for, or a 400 that says why there are
        none. (A legacy ``pc_x`` that was not an integer got Flask's HTML error page.)
        """
        reply = flask_client_landscape.get(
            "/api/landscape_volpca/scatter", query_string=asked
        )
        if isinstance(answer, str):
            assert reply.status_code == 400 and answer in reply.get_json()["error"]
            return
        trace = decode_plotly_figure(reply.get_json())["data"][0]
        assert (trace["type"], trace["ids"]) == ("scattergl", ["1", "2", "3"])
        assert trace["x"] == answer[0] and answer[1] in (None, trace["y"])

    @pytest.mark.parametrize(
        "asked, wanted",
        [pytest.param(*row[1:], id=row[0]) for row in _ANIMATION_REQUESTS],
    )
    def test_an_animation_request_reaches_the_renderer_as_asked(
        self, flask_client_landscape, renders, asked, wanted
    ):
        reply = flask_client_landscape.post(_GENERATE, json=asked)
        assert reply.status_code == 200, reply.get_data(as_text=True)[:300]
        sent = reply.get_json()
        overlays = [item["preview_overlay"] for item in sent["items"]]
        got = {
            "rendered": sent["rendered_vol_indices"],
            "turns": renders[0]["turns"],
            "camera": renders[0]["camera"],
            "frames": renders[0].get("frames"),
            "previews": [(item["kind"], item["vol"]) for item in sent["items"]],
            "letters": overlays[0].get("segment_labels")
            or [overlay["text"] for overlay in overlays],
            "timing": (
                overlays[0].get("frames_per_segment"),
                overlays[0].get("frame_duration_ms"),
            ),
            "played": [
                volumes_in_gif(base64.b64decode(item["gif_b64"]))
                for item in sent["items"]
            ],
            "covariate": overlays[0].get("covariate_variable_label"),
            "view": sent["view_matrix"],
        }
        assert {key: got[key] for key in wanted} == wanted

    @pytest.mark.parametrize("route, sent, refusal", _REFUSED_ANIMATIONS)
    def test_an_animation_request_the_page_does_not_make_is_refused(
        self, flask_client_landscape, renders, route, sent, refusal
    ):
        if isinstance(sent, str):
            reply = flask_client_landscape.post(
                route, data=sent, content_type="application/json"
            )
        else:
            reply = flask_client_landscape.post(route, json=sent)
        assert reply.status_code == 400, reply.get_data(as_text=True)[:300]
        assert refusal in reply.get_json()["error"] and renders == []

    def test_volumes_are_rendered_in_the_colours_of_their_states(
        self, landscape_with, renders
    ):
        client = landscape_with(with_states=True)
        asked = {"vol_indices": [1, 2, 3], "color_mode": "state"}
        made = client.post(_GENERATE, json=asked).get_json()
        overlay = made["items"][0]["preview_overlay"]
        assert len({render["colour"] for render in renders}) == 3
        assert len(set(overlay["segment_backgrounds"])) == 3
        assert overlay["segment_covariate_texts"] == ["0", "1", "2"]
        assert overlay["covariate_variable_label"] == "Agglomerative state"

    def test_the_view_asked_for_is_shown_when_the_renderer_reports_none(
        self, flask_client_landscape
    ):
        with stand_in_volume_renders(view=None):
            asked = {"vol_indices": [1], "view_matrix": _OTHER_VIEW}
            given = flask_client_landscape.post(_GENERATE, json=asked).get_json()
            asked = {"vol_indices": [1]}
            unasked = flask_client_landscape.post(_GENERATE, json=asked).get_json()
        assert (given["view_matrix"], unasked["view_matrix"]) == (_OTHER_VIEW, None)

    def test_saved_animations_are_the_rendered_ones_and_replace_nothing(
        self, flask_client_landscape, renders, tmp_path
    ):
        made = flask_client_landscape.post(
            _GENERATE, json={"vol_indices": [1, 2]}
        ).get_json()
        rendered = base64.b64decode(made["items"][0]["gif_b64"])

        def save(folder: Path):
            return flask_client_landscape.post(
                _SAVE, json={"token": made["token"], "out_dir": str(folder)}
            )

        assert save(tmp_path).get_json() == {
            "ok": True,
            "paths": [str(tmp_path / "cycle.gif")],
        }
        assert save(tmp_path).get_json()["paths"] == [str(tmp_path / "cycle_saved.gif")]
        assert (tmp_path / "cycle.gif").read_bytes() == rendered
        assert (tmp_path / "cycle_saved.gif").read_bytes() == rendered
        refused = save(tmp_path / "not there")
        assert refused.status_code == 400
        assert "Output directory does not exist" in refused.get_json()["error"]
