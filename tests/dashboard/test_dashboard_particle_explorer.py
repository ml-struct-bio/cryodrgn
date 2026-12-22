"""The particle explorer: picking particles on the scatter, colouring them, seeing them.

Journeys drive ``/explorer`` in a browser through
``tests/dashboard/interface_pages/explorer.py`` and compare what the page shows with
what the run's own files say. Server replies ask the explorer's routes for what the page
asks them. Tables pin the order of tilt images and which particles get a thumbnail. See
``tests/dashboard/README.md``.

The journeys use two runs made from the trained fixture: one "trained" on 100 of 200
particles, so that the row of a particle in the plot is not its index in the dataset,
and a tilt-series ab initio run with three tilt images per particle.

Also a run trained in a RELION or cryoSPARC project folder, whose .star, .cs or
configuration names files from that folder (its index files and its datadir among them,
a datadir of ``.`` too), with the dashboard started there. Two dashboards of one process
started in two folders: the thumbnails of each from its own folder's stack, kept when
the other's are cleared, and the decodes of each at the pixel size of its own folder's
CTF parameters. Decodes at the pixel size of CTF parameters written again in place, at
the same size, while the dashboard runs, and thumbnails made without the run's images.
"""

from __future__ import annotations

import base64
import io
import os
import pickle
import shlex
import shutil
import threading
from contextlib import contextmanager
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest
import yaml
from matplotlib.path import Path as Outline

from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import decode_workers
from cryodrgn.dashboard.context import PRELOAD_CACHE
from cryodrgn.dashboard.data import (
    TILT_ABINIT_NO_EXPORT_MSG,
    TILT_ABINIT_NO_IMAGES_MSG,
    list_z_epochs,
    load_experiment,
)
from cryodrgn.dashboard.particle_explorer import montage_cell_label
from cryodrgn.dashboard.preload import (
    MAX_PRELOAD_IMAGES_PER_HTTP_RESPONSE,
    _grid_spaced_outlier_pick,
    encode_particle_batch,
    explorer_initial_preload_image_limit,
    particle_thumbnail_b64_from_row,
)
from cryodrgn.dashboard.tilt_images import build_tilt_by_particle, lowest_dose_order
from tests.conftest import DATA_DIR
from tests.dashboard.conftest import (
    BROWSER_KEEPS_WEBGL_ARGS,
    dashboard_linked_run,
    _launch_playwright_chromium,
    _patch_explorer_volumes_eligible,
    dashboard_live_server,
    decode_plotly_figure,
    skip_where_software_webgl_lets_go,
)
from tests.dashboard.browser_support import HeldReplies, WatchedBrowser
from tests.dashboard.interface_pages.explorer import ExplorerPage
from tests.dashboard.stand_ins import StandInDashboard, stand_in_gpu

pytestmark = pytest.mark.dashboard

# The particle stack of the fixture run: 100 images of 64 pixels.
HAND_STACK = os.path.abspath(os.path.join(DATA_DIR, "hand.mrcs"))
N_PARTICLES = 100
TILTS_PER_PARTICLE = 3

# Parts of the plot, as fractions of its axis ranges: two boxes that share no particle,
# and a lasso (its corners) that overlaps the first, once ``_lasso_across`` has moved
# it onto that box's particles.
LEFT = dict(x0=0.05, x1=0.35, y0=0.05, y1=0.95)
RIGHT = dict(x0=0.65, x1=0.95, y0=0.05, y1=0.95)
ACROSS_LEFT = [[0.20, 0.0], [0.50, 0.20], [0.50, 0.80], [0.20, 1.0]]


# ---------------------------------------------------------------------------
# The runs the journeys open, and what their rows are
# ---------------------------------------------------------------------------


@dataclass
class Run:
    """A run folder made from the trained fixture, and what each of its rows is."""

    workdir: str
    #: Per plot row, the particle's index in the dataset (what an index file must hold).
    dataset_index: np.ndarray
    #: Per plot row, the image of ``hand.mrcs`` the particle has; for a tilt series one
    #: per tilt, lowest dose first.
    image: np.ndarray


def _copy_of_run(src: str, dst: Path) -> str:
    """Copy the fixture run for tests that look at its particles only.

    Left out: the model weights and volumes (470 of its 475 MB), and its figures.
    """
    skipped = shutil.ignore_patterns("weights*.pkl", "*.mrc", "*.png", "*.ipynb")
    shutil.copytree(src, dst, ignore=skipped)
    return str(dst)


@contextmanager
def _config_of(workdir: str):
    """The run's ``config.yaml``, written back when the block ends."""
    path = os.path.join(workdir, "config.yaml")
    with open(path) as fh:
        cfg = yaml.safe_load(fh)
    yield cfg
    with open(path, "w") as fh:
        yaml.safe_dump(cfg, fh)


def _pickled(path) -> np.ndarray:
    with open(path, "rb") as fh:
        return np.asarray(pickle.load(fh))


def _pickle_to(path, obj) -> str:
    with open(path, "wb") as fh:
        pickle.dump(obj, fh)
    return str(path)


def _write_star(path, rows: list[dict]) -> str:
    """A particle star file; ``rows`` map column names (without ``_rln``) to values."""
    columns = list(rows[0])
    lines = ["data_particles", "", "loop_"]
    lines += [f"_rln{name} #{i + 1}" for i, name in enumerate(columns)]
    lines += [" ".join(str(row[name]) for name in columns) for row in rows]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


def _run_on_a_subset(fixture_run: str, folder: Path) -> Run:
    """The fixture run as if trained on 100 of 200 particles (``--ind``).

    Its star file lists 200 particles, each with an image of ``hand.mrcs``; the run kept
    the 100 listed in its index file. Row ``i`` of the plot is then particle
    ``dataset_index[i]``, with the pose, CTF and image of that star row.
    """
    workdir = _copy_of_run(fixture_run, folder / "cryo_out")
    os.mkdir(os.path.join(workdir, "picked"))
    Path(workdir, "notes.txt").write_text("a file the save dialog lists\n")
    kept = np.sort(np.random.default_rng(7).choice(200, N_PARTICLES, replace=False))
    image_of = (np.arange(200) * 37 + 11) % N_PARTICLES
    with _config_of(workdir) as cfg:
        ds = cfg["dataset_args"]
        ctf = _pickled(ds["ctf"])
        with open(ds["poses"], "rb") as fh:
            rot, trans = pickle.load(fh)
        all_ctf = np.repeat(ctf[:1], 200, axis=0)
        all_rot = np.repeat(np.eye(3, dtype=rot.dtype)[None], 200, axis=0)
        all_trans = np.zeros((200, 2), dtype=trans.dtype)
        all_ctf[kept], all_rot[kept], all_trans[kept] = ctf, rot, trans
        ds["ctf"] = _pickle_to(folder / "ctf.pkl", all_ctf)
        ds["poses"] = _pickle_to(folder / "poses.pkl", (all_rot, all_trans))
        ds["ind"] = _pickle_to(folder / "ind.pkl", kept)
        ds["particles"] = _write_star(
            folder / "particles.star",
            [{"ImageName": f"{k + 1}@{HAND_STACK}"} for k in image_of],
        )
    return Run(workdir, kept, image_of[kept])


def _rewrite_as_tilt_abinit_run(workdir: str, *, ind: np.ndarray | None = None) -> None:
    """Edit a copy of the fixture run so that it reads like a tilt-series ab initio run.

    ``cryodrgn abinit`` on tilt series marks its config with
    ``training.subtomogram_averaging`` and sets no ``model_args.encode_mode``. Its
    ``z.N.pkl`` keeps one row per particle, while the CTF table, ``pose.N.pkl``
    and an ``ind`` filter have one row per tilt image.
    """
    with _config_of(workdir) as cfg:
        ds_args = cfg["dataset_args"]

        def _per_tilt(arr: np.ndarray) -> np.ndarray:
            return np.repeat(np.asarray(arr), TILTS_PER_PARTICLE, axis=0)

        with open(ds_args.pop("poses"), "rb") as fh:
            rot, trans = pickle.load(fh)
        epoch = max(list_z_epochs(workdir))
        _pickle_to(
            os.path.join(workdir, f"pose.{epoch}.pkl"),
            (_per_tilt(rot), _per_tilt(trans)),
        )
        ds_args["ctf"] = _pickle_to(
            os.path.join(workdir, "ctf_per_tilt.pkl"),
            _per_tilt(_pickled(ds_args["ctf"])),
        )
        if ind is not None:
            ds_args["ind"] = _pickle_to(
                os.path.join(workdir, "ind_tilt_images.pkl"), np.asarray(ind)
            )
        cfg["model_args"].pop("encode_mode", None)
        cfg["training"] = {"subtomogram_averaging": True}


def _tilt_series_run(fixture_run: str, folder: Path, stack: str = HAND_STACK) -> Run:
    """A tilt-series ab initio run of 100 particles with three tilt images each.

    The star file gives each tilt an image of ``hand.mrcs`` (which it names ``stack``)
    and a dose. The lowest dose is never on the first star row of a particle: it is on
    the second row of the even particles and on the third of the odd ones.
    """
    workdir = _copy_of_run(fixture_run, folder / "cryo_out")
    _rewrite_as_tilt_abinit_run(workdir)
    star_rows, by_dose = [], []
    for p in range(N_PARTICLES):
        doses = (3.0, 0.0, 6.0) if p % 2 == 0 else (6.0, 3.0, 0.0)
        images = [(p + 37 * (t + 1)) % N_PARTICLES for t in range(TILTS_PER_PARTICLE)]
        for image, dose in zip(images, doses):
            star_rows.append(
                {
                    "GroupName": f"p{p}",
                    "ImageName": f"{image + 1}@{stack}",
                    "AccumulatedDose": dose,
                }
            )
        by_dose.append([images[t] for t in np.argsort(doses)])
    with _config_of(workdir) as cfg:
        cfg["dataset_args"]["particles"] = _write_star(folder / "tilts.star", star_rows)
        cfg["dataset_args"]["ind"] = None
        cfg["dataset_args"]["tilt_ind"] = None
    return Run(workdir, np.arange(N_PARTICLES), np.asarray(by_dose))


def _tilt_abinit_run_with_star(
    dashboard_workdir: str, tmp_path
) -> tuple[str, np.ndarray]:
    """A tilt-series ab initio run over a star file of 110 particles, 100 of them kept.

    Written the way current abinit does: particles in ``ind``, and a ``tilt_ind``
    key (here unused). Returns the run folder and the kept particle numbers.
    """
    workdir = _copy_of_run(dashboard_workdir, tmp_path / "cryo_out")
    _rewrite_as_tilt_abinit_run(workdir)
    kept = np.array([p for p in range(110) if p % 11 != 5])
    with _config_of(workdir) as cfg:
        cfg["dataset_args"]["particles"] = _write_star(
            tmp_path / "tilts.star",
            [
                {
                    "GroupName": f"p{p}",
                    "ImageName": f"{p * TILTS_PER_PARTICLE + t + 1}@stack.mrcs",
                }
                for p in range(110)
                for t in range(TILTS_PER_PARTICLE)
            ],
        )
        cfg["dataset_args"]["ind"] = _pickle_to(
            os.path.join(workdir, "ind_particles.pkl"), kept
        )
        cfg["dataset_args"]["tilt_ind"] = None
    return workdir, kept


# Where a RELION and a cryoSPARC project keep the particle stack, and the file that
# lists the particles, which names the stack from the project folder: not from its own.
PROJECT_FILES = {
    ".star": ("Extract/job007/Micrographs/hand.mrcs", "Select/job010/particles.star"),
    ".cs": ("J10/extract/hand.mrc", "J20/J20_particles.cs"),
}
# What a run was trained on in a project folder (``_trained_in_a_project``). What a
# configuration names from the project folder was written there by hand: cryoDRGN
# writes full paths.
PROJECT_RUNS = [
    "a .star file",
    "a .star file, without CTF parameters",
    "a .cs file, without CTF parameters",
    "a tilt series",
    "a .star file, its configuration naming its files from the project folder",
    "a .star file, its configuration naming its index file from the project folder",
    "a .star file naming its stack alone, its configuration naming its datadir from"
    " the project folder",
    "a tilt series, its configuration naming its tilt index file from the project"
    " folder",
    "a .star file of a stack moved into the project folder, its configuration naming"
    " its datadir '.'",
]
# The run of ``PROJECT_RUNS`` whose configuration names its CTF parameters from the
# project folder.
NAMED_FROM_THE_PROJECT = PROJECT_RUNS[4]


def _write_cs(path, rows: list[tuple[str, int]]) -> str:
    """A cryoSPARC particle file: for each particle its stack and its image there."""
    table = np.zeros(len(rows), dtype=[("blob/path", "S128"), ("blob/idx", "<u4")])
    table["blob/path"] = [stack.encode() for stack, _ in rows]
    table["blob/idx"] = [image for _, image in rows]
    with open(path, "wb") as fh:  # np.save would add .npy to a name
        np.save(fh, table)
    return str(path)


def _trained_in_a_project(
    fixture_run: str, project: Path, how: str, *, own=("config.yaml",)
) -> Run:
    """The fixture run as if trained in the folder of a RELION or cryoSPARC project,
    without ``--datadir``, on ``how`` (one of ``PROJECT_RUNS``) of the project: row
    ``i`` shows image ``i`` of ``hand.mrcs``, but in a tilt series, and with an index
    file, which keeps the particles in reverse order. ``own``: the entries of the run
    folder that are copies, not links.
    """
    kind = ".cs" if ".cs" in how else ".star"
    stack, particles = PROJECT_FILES[kind]
    for path in (project / stack, project / particles):
        path.parent.mkdir(parents=True, exist_ok=True)
    moved = "moved" in how  # out of the folders its .star names
    os.symlink(HAND_STACK, project / (os.path.basename(stack) if moved else stack))

    if how.startswith("a tilt series"):
        run = _tilt_series_run(fixture_run, (project / particles).parent, stack)

        if "tilt index file" in how:  # every tilt image kept
            every_tilt = np.arange(TILTS_PER_PARTICLE * N_PARTICLES)
            with _config_of(run.workdir) as cfg:
                _pickle_to(project / "tilts.pkl", every_tilt)
                cfg["dataset_args"]["tilt_ind"] = "tilts.pkl"

        return run

    run = dashboard_linked_run(fixture_run, project.parent / "run", own=own)
    kept = np.arange(N_PARTICLES)
    with _config_of(run) as cfg:
        ds = cfg["dataset_args"]
        named = os.path.basename(stack) if "stack alone" in how else stack

        if kind == ".cs":
            listed = [(named, i) for i in range(N_PARTICLES)]
            ds["particles"] = _write_cs(project / particles, listed)
        else:
            listed = [{"ImageName": f"{i + 1}@{named}"} for i in range(N_PARTICLES)]
            ds["particles"] = _write_star(project / particles, listed)

        if "stack alone" in how:
            ds["datadir"] = os.path.dirname(stack)
        elif moved:  # cryoDRGN looks for its name there
            ds["datadir"] = "."
        else:
            ds["datadir"] = None

        if "without CTF" in how:
            ds["ctf"] = None

        if "its files" in how:
            for key, name in (("ctf", "ctf.pkl"), ("poses", "poses.pkl")):
                os.symlink(ds[key], project / name)
                ds[key] = name
            ds["particles"] = particles

        if "its index file" in how:
            kept = kept[::-1]
            _pickle_to(project / "kept.pkl", kept)
            ds["ind"] = "kept.pkl"

    return Run(run, kept, kept)


def _without_volumes_of_analyzes(fixture_run: str, project: Path) -> Run:
    """The fixture run as if trained in ``project`` on ``NAMED_FROM_THE_PROJECT``, with
    no volume of analyze's: it is decoded with analyze's defaults.
    """
    analyze = f"analyze.{max(list_z_epochs(fixture_run))}"
    own = ("config.yaml", analyze)
    run = _trained_in_a_project(fixture_run, project, NAMED_FROM_THE_PROJECT, own=own)
    for volume in Path(run.workdir, analyze).glob("*/vol_*.mrc"):
        volume.unlink()

    return run


# What the trajectory creator asks for as it opens: analyze's volumes, and the command
# that makes the volumes of PC1 again when none is left.
ANALYZE_VOLUMES = "/api/volume_viewer/analyze_volumes?include_markers=0"


def _restore_options(status: int, reply) -> list:
    """The options of the command that makes the volumes of PC1 again, in a reply of
    ``ANALYZE_VOLUMES``.
    """
    command = reply["pc1_volumes"]["restore_command"] if status == 200 else ""
    words = shlex.split(command.partition(" && ")[2])

    return words[words.index("-o") + 2 :] if words else []


@lru_cache(maxsize=None)
def _hand_images() -> np.ndarray:
    """The images of ``hand.mrcs`` as the thumbnails show them, each with unit norm."""
    from cryodrgn.mrcfile import parse_mrc

    stack = np.asarray(parse_mrc(HAND_STACK)[0], dtype=np.float32)
    low = np.percentile(stack, 2, axis=(1, 2), keepdims=True)
    high = np.percentile(stack, 98, axis=(1, 2), keepdims=True)
    shown = np.clip((stack - low) / (high - low + 1e-9), 0, 1)
    shown -= shown.mean(axis=(1, 2), keepdims=True)
    return shown / np.linalg.norm(shown, axis=(1, 2), keepdims=True)


def _hand_image_in(thumbnail: str) -> int:
    """Which image of ``hand.mrcs`` a thumbnail (base64 JPEG or data URL) shows."""
    from PIL import Image

    jpeg = base64.b64decode(thumbnail.split(",", 1)[-1])
    image = Image.open(io.BytesIO(jpeg)).convert("L").resize((64, 64))
    pixels = np.asarray(image, dtype=np.float32)
    pixels -= pixels.mean()
    return int(np.argmax((_hand_images() * pixels).sum(axis=(1, 2))))


def _rows_inside(table: dict, region: dict, x="UMAP1", y="UMAP2") -> list[int]:
    """The rows whose point lies inside a region, going by the run's own files.

    ``region`` is what the driver returns for a selection: ``corners`` in plot units.
    """
    points = np.column_stack([table[x], table[y]])
    return np.flatnonzero(Outline(region["corners"]).contains_points(points)).tolist()


def _lasso_across(explorer: ExplorerPage, table: dict, rows: list) -> list:
    """``ACROSS_LEFT`` moved along the plot so that its left edge lies just left of the
    rightmost particle of ``rows``: it takes in that particle, wherever the run's UMAP
    has put the particles.
    """
    low, high = explorer.state()["plot"]["x_range"]
    rightmost = float(max(table["UMAP1"][row] for row in rows) - low) / (high - low)
    shift = rightmost - 0.05 - ACROSS_LEFT[0][0]

    return [[x + shift, y] for x, y in ACROSS_LEFT]


def _scatter(client, **query) -> dict:
    """The figure ``/api/scatter`` gives the explorer, its arrays decoded."""
    query = {"x": "UMAP1", "y": "UMAP2", "explorer_scatter": "1", **query}
    reply = client.get("/api/scatter", query_string=query)
    assert reply.status_code == 200, reply.get_data(as_text=True)[:400]
    return decode_plotly_figure(reply.get_json())


@contextmanager
def _refused(page, url: str):
    """While the block runs, requests of ``page`` to ``url`` get an error for answer."""
    page.route(
        url,
        lambda route: route.fulfill(
            status=500,
            content_type="application/json",
            body='{"error": "simulated failure"}',
        ),
    )
    try:
        yield
    finally:
        page.unroute(url)


@contextmanager
def _dashboard(workdir: str, **options):
    """A dashboard on ``workdir``, started with ``options`` (``--plot-inds``, say)."""
    from werkzeug.serving import make_server

    server = make_server(
        "127.0.0.1", 0, dash_app.create_app(workdir=workdir, **options), threaded=True
    )
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}"
    finally:
        server.shutdown()
        thread.join(timeout=10)


@pytest.fixture(autouse=True)
def _no_thumbnails_from_another_test() -> None:
    """A dashboard that has just started holds no thumbnails.

    The dashboards of this file all run in the test process and share its thumbnail
    store, and many of them show the same run.
    """
    PRELOAD_CACHE.clear()


@pytest.fixture(scope="module")
def table(dashboard_workdir: str) -> dict:
    """Columns of the fixture run's analysis table, read from the run's own files."""
    epoch = max(list_z_epochs(dashboard_workdir))
    analysis = Path(dashboard_workdir, f"analyze.{epoch}")
    z = _pickled(Path(dashboard_workdir, f"z.{epoch}.pkl"))
    umap = _pickled(analysis / "umap.pkl")
    columns = {
        "UMAP1": umap[:, 0],
        "UMAP2": umap[:, 1],
        "znorm": np.sqrt((z.astype(np.float64) ** 2).sum(axis=1)),
        "labels": _pickled(next(analysis.glob("kmeans*")) / "labels.pkl"),
    }
    columns.update({f"z{i}": z[:, i] for i in range(z.shape[1])})
    return columns


@pytest.fixture(scope="module")
def plot_inds_file(tmp_path_factory) -> Path:
    """Where the dashboards of the journeys were told to look for ``--plot-inds``.

    Nothing is there unless a test puts it there.
    """
    return tmp_path_factory.mktemp("plot_inds") / "plot_inds.pkl"


@pytest.fixture(scope="module")
def subset_run(dashboard_workdir: str, tmp_path_factory) -> Run:
    return _run_on_a_subset(dashboard_workdir, tmp_path_factory.mktemp("subset_run"))


@pytest.fixture(scope="module")
def subset_url(subset_run: Run, plot_inds_file: Path):
    with _dashboard(subset_run.workdir, filter_plot_inds=str(plot_inds_file)) as url:
        yield url


@pytest.fixture
def subset_client(subset_run: Run):
    with dash_app.create_app(workdir=subset_run.workdir).test_client() as client:
        yield client


@pytest.fixture(scope="module")
def tilt_run(dashboard_workdir: str, tmp_path_factory) -> Run:
    return _tilt_series_run(dashboard_workdir, tmp_path_factory.mktemp("tilt_run"))


@pytest.fixture(scope="module")
def tilt_url(tilt_run: Run, plot_inds_file: Path):
    with _dashboard(tilt_run.workdir, filter_plot_inds=str(plot_inds_file)) as url:
        yield url


@pytest.fixture
def tilt_client(tilt_run: Run):
    with dash_app.create_app(workdir=tilt_run.workdir).test_client() as client:
        yield client


@pytest.fixture(scope="module")
def tilt_abinit_workdir(dashboard_workdir: str, tmp_path_factory) -> str:
    """A tilt-series ab initio run without a star file, and so without a tilt map."""
    workdir = _copy_of_run(
        dashboard_workdir, tmp_path_factory.mktemp("tilt_abinit") / "cryo_out"
    )
    _rewrite_as_tilt_abinit_run(workdir)
    return workdir


@pytest.fixture
def unmapped_tilt_client(tilt_abinit_workdir: str):
    with dash_app.create_app(workdir=tilt_abinit_workdir).test_client() as client:
        yield client


@pytest.fixture(scope="module")
def playwright_browser(playwright_instance):
    """The module's browser, which starts its GPU process again after every crash
    (``BROWSER_KEEPS_WEBGL_ARGS``): its pages, one after another in one tab, would
    otherwise lose WebGL with its third crash, and the box dragged with the mouse with
    it.
    """

    def launch():
        return _launch_playwright_chromium(
            playwright_instance, *BROWSER_KEEPS_WEBGL_ARGS
        )

    browser = WatchedBrowser(launch(), launch)
    yield browser
    browser.close()


@pytest.fixture
def open_explorer(playwright_page):
    """Open the explorer of a dashboard: ``open_explorer(url)``.

    In the one browser tab of the module: a tab that has loaded the page before opens it
    again in a tenth of the time a new tab takes.
    """
    opened = []

    def _open(url: str) -> ExplorerPage:
        opened.append(ExplorerPage(playwright_page, url))
        return opened[-1].open()

    yield _open
    for explorer in opened:
        explorer.close()


@pytest.fixture
def explorer(open_explorer, subset_url: str) -> ExplorerPage:
    """The explorer of the run trained on a subset, as it opens."""
    return open_explorer(subset_url)


def _check(seen: dict, **expected) -> None:
    """Compare the named fields of what a page shows, as one dict."""
    assert {name: seen[name] for name in expected} == expected


def _particles_shown(explorer: ExplorerPage) -> dict:
    """Which image of ``hand.mrcs`` each grid cell shows: ``{row: image}``."""
    return {row: _hand_image_in(src) for row, src in explorer.grid_images().items()}


def _folder_entries(folder: str) -> list:
    """What the save dialog lists of a folder: folders and ``.txt`` files, by name."""
    return sorted(
        entry.name
        for entry in os.scandir(folder)
        if entry.is_dir() or entry.name.lower().endswith(".txt")
    )


def _selected(n: int, how: str = "region", **other) -> dict:
    """What the page says of a selection of ``n`` of the hundred particles."""
    return {
        "count": n,
        "of": N_PARTICLES,
        "share": f"{n}.0%",
        "footnote": "",
        "made_with": how if n else None,
        "can_clear": n > 0,
        "can_save": n > 0,
        "chips": [],
        "save_note": "",
        "tooltip": "",
        **other,
    }


def _cache(images: int, to_add: int = 0, **other) -> dict:
    """What the cache panel says when it holds ``images`` of the hundred particles, and
    ``to_add`` of the selected ones are not among them."""
    left = N_PARTICLES - images
    if images:
        size, note = "New size", f"{images} images cached."
        build, load = f"Expand cache by {left} random images", "Load remaining"
    else:
        size, note = "Cache size", ""
        build, load = "Build new cache with 100 images", "Load all"
    return {
        "size": 100,
        "size_label": size,
        "limit": N_PARTICLES,
        "images": images,
        "note": note,
        "build": {"label": build, "enabled": left > 0},
        "load_all": {"label": f"{load} {left} images", "enabled": 0 < images < 100},
        "add_selection": {
            "label": f"Add {to_add} selection images to cache",
            "enabled": to_add > 0,
        },
        "can_clear": images > 0,
        "loading": False,
        **other,
    }


NOTHING_MARKED = dict(marked=0, regions=[], region_outlines=0, pending_outlines=0)
NO_GRID = dict(open=False, hint="Build image cache to populate grid", inverted=False)


# ---------------------------------------------------------------------------
# Journeys
# ---------------------------------------------------------------------------


class TestExplorerOpens:
    """Someone opens the explorer of a run."""

    def test_every_particle_is_plotted_and_nothing_is_selected_or_cached(
        self, explorer, subset_client, table
    ):
        state = explorer.state()
        points = explorer.points()
        served = [int(c[1]) for c in _scatter(subset_client)["data"][0]["customdata"]]
        assert sorted(points) == sorted(served) == list(range(N_PARTICLES))
        for row, place in points.items():
            assert place == pytest.approx((table["UMAP1"][row], table["UMAP2"][row]))
        _check(state, x="UMAP1", y="UMAP2", colour="none", dialog=None)
        _check(state["plot"], x="UMAP1", y="UMAP2", colour="none", points=N_PARTICLES)
        _check(state["plot"], drawing=False, note="", letters=[], **NOTHING_MARKED)
        assert state["selection"] == _selected(0)
        _check(state["legend"], open=False, kind=None, categories=[])
        # The first cache offered is what the server's rule gives for 100 points.
        first = explorer_initial_preload_image_limit(N_PARTICLES)
        build = {"label": f"Build new cache with {first} images", "enabled": True}
        assert state["cache"] == _cache(0, size=first, build=build)
        _check(state["grid"], can_resample=False, choose_tilt=None, **NO_GRID)
        assert [
            (c["letter"], c["row"], c["image"]) for c in state["grid"]["cells"]
        ] == [(letter, None, False) for letter in "ABCDEFGHJ"]
        assert state["notices"] == {"images": "", "saving": ""}

    def test_every_column_the_menus_offer_can_be_plotted_and_has_a_legend(
        self, explorer, subset_client
    ):
        """The menus are filled by the page's route, the plot and the legend by others:
        an entry that only one of them knows gives a menu that produces errors."""
        state = explorer.state()
        axes, colours = state["axes"], state["colours"]
        assert len(axes) >= 2 and colours

        def scatter(**query) -> int:
            query["explorer_scatter"] = "1"
            return subset_client.get("/api/scatter", query_string=query).status_code

        other = {axis: next(a for a in axes if a != axis) for axis in axes}
        assert [a for a in axes if scatter(x=a, y=other[a], color="none") != 200] == []
        coloured = {c: scatter(x=axes[0], y=axes[1], color=c) for c in colours}
        assert [c for c in colours if coloured[c] != 200] == []
        for column in colours:
            legend = subset_client.post(
                "/api/covariate_legend_context", json={"column": column}
            ).get_json()
            if legend["mode"] == "discrete":
                assert legend["categories"], column
                continue
            assert legend["mode"] == "continuous" and legend["values"], column
            threshold = subset_client.post(
                "/api/covariate_threshold_rows",
                json={"column": column, "level": float(np.median(legend["values"]))},
            )
            assert threshold.status_code == 200, column

    @pytest.mark.parametrize("can_decode", [True, False])
    def test_the_volumes_panel_is_offered_only_to_a_run_that_can_decode(
        self, open_explorer, subset_url, can_decode
    ):
        with _patch_explorer_volumes_eligible(can_decode):
            assert open_explorer(subset_url).state()["volumes_panel"] is can_decode

    @pytest.mark.parametrize(
        "run, selected",
        [("subset", [2, 4, 6]), ("tilt", [])],
        ids=["rows of the listed particles", "tilt series: not used"],
    )
    def test_a_dashboard_started_with_plot_inds_opens_with_those_particles_selected(
        self, request, open_explorer, plot_inds_file, caplog, run, selected
    ):
        """``--plot-inds`` lists dataset indices; the page selects their plot rows. The
        file of a tilt-series ab initio run may list tilt images, so it is not used."""
        listed = request.getfixturevalue(f"{run}_run").dataset_index[[2, 4, 6]]
        _pickle_to(plot_inds_file, listed)
        try:
            with caplog.at_level("WARNING"):
                explorer = open_explorer(request.getfixturevalue(f"{run}_url"))
        finally:
            plot_inds_file.unlink()
        assert explorer.selected_rows() == selected
        _check(
            explorer.state()["selection"], count=len(selected), can_save=bool(selected)
        )
        assert ("Ignoring --plot-inds" in caplog.text) == (not selected)


class TestExplorerSelection:
    """A user picks particles on the plot and writes them out as an index file."""

    def test_a_region_outlives_a_colour_change_and_is_saved_as_dataset_indices(
        self, explorer, subset_run, table
    ):
        picked = explorer.select_region(**LEFT)
        rows = _rows_inside(table, picked)
        state = explorer.state()
        assert sorted(picked["rows"]) == explorer.selected_rows() == rows
        assert state["selection"] == _selected(len(rows))
        _check(state["plot"], marked=len(rows), region_outlines=1, pending_outlines=0)
        # The region is drawn under the points: grid letters stay readable on it.
        assert [region["under_points"] for region in state["plot"]["regions"]] == [True]
        to_add = {
            "label": f"Add {len(rows)} selection images to cache",
            "enabled": True,
        }
        assert state["cache"]["add_selection"] == to_add

        explorer.choose_colour("labels")
        coloured = explorer.state()
        assert explorer.selected_rows() == rows
        assert coloured["selection"] == state["selection"]
        _check(coloured["plot"], colour="labels", regions=state["plot"]["regions"])
        # A category is switched on in the legend when the selection holds all of it.
        whole = {
            str(label + 1): set(np.flatnonzero(table["labels"] == label)) <= set(rows)
            for label in np.unique(table["labels"])
        }
        assert {c["key"]: c["on"] for c in coloured["legend"]["categories"]} == whole

        explorer.also_save_inverse()
        explorer.open_save_dialog()
        assert explorer.state()["dialog"] == {
            "kind": "save",
            "title": "Save selection",
            "folder": subset_run.workdir,
            "entries": _folder_entries(subset_run.workdir),
            "listed": True,
            "name": "indices.pkl",
            "note": None,
        }
        explorer.open_folder("picked")
        folder = os.path.join(subset_run.workdir, "picked")
        _check(explorer.state()["dialog"], folder=folder, entries=[])
        note = explorer.save_here("left_side")
        chosen = subset_run.dataset_index[rows]
        others = np.setdiff1d(subset_run.dataset_index, chosen)
        assert note == (
            f"Saved {len(rows)} indices to {folder}/left_side.pkl;"
            f" inverse to {folder}/left_side_inverse.pkl."
        )
        assert explorer.state()["dialog"] is None
        assert _pickled(f"{folder}/left_side.pkl").tolist() == chosen.tolist()
        assert _pickled(f"{folder}/left_side_inverse.pkl").tolist() == others.tolist()

        # The one-click button writes the same into the run's folder.
        note = explorer.save_as_indices_pkl()
        assert note == (
            f"Saved {len(rows)} indices to {subset_run.workdir}/indices.pkl;"
            f" inverse to {subset_run.workdir}/indices_inverse.pkl."
        )
        assert _pickled(f"{subset_run.workdir}/indices.pkl").tolist() == chosen.tolist()

        explorer.clear_selection()
        cleared = explorer.state()
        assert cleared["selection"] == _selected(0, save_note=note)
        _check(cleared["plot"], **NOTHING_MARKED)
        assert not any(c["on"] for c in cleared["legend"]["categories"])

    def test_the_save_dialog_walks_folders_and_can_be_left_without_saving(
        self, explorer, subset_run, table
    ):
        rows = _rows_inside(table, explorer.select_region(**RIGHT))
        before = sorted(os.listdir(subset_run.workdir))
        explorer.open_save_dialog()
        explorer.go_up()
        above = os.path.dirname(subset_run.workdir)
        _check(explorer.state()["dialog"], folder=above, entries=_folder_entries(above))
        explorer.open_folder(os.path.basename(subset_run.workdir))
        assert explorer.state()["dialog"]["folder"] == subset_run.workdir
        explorer.close_dialog(with_escape=True)
        assert sorted(os.listdir(subset_run.workdir)) == before

        explorer.open_save_dialog()
        refusal = "Filename cannot contain path separators."
        assert explorer.save_here("../elsewhere") == refusal
        explorer.pick_file("notes.txt")  # a listed file gives its name
        note = explorer.save_here("right side.pkl", with_enter=True)
        saved = os.path.join(subset_run.workdir, "right side.pkl")
        assert note == f"Saved {len(rows)} indices to {saved}."
        assert _pickled(saved).tolist() == subset_run.dataset_index[rows].tolist()
        written = set(os.listdir(subset_run.workdir)) - set(before)
        assert written == {"right side.pkl"}

    def test_regions_add_up_and_each_keeps_its_own_count_colour_and_file(
        self, explorer, subset_run, table
    ):
        def chips(*particles: int) -> list:
            return [{"region": i, "particles": n} for i, n in enumerate(particles)]

        left = _rows_inside(table, explorer.select_region(**LEFT))
        assert explorer.state()["selection"] == _selected(len(left))  # no counters yet

        right = _rows_inside(table, explorer.select_region(**RIGHT))
        assert not set(left) & set(right)
        assert explorer.selected_rows() == sorted(left + right)
        assert explorer.state()["selection"] == _selected(
            len(left) + len(right), chips=chips(len(left), len(right))
        )

        lasso = explorer.lasso_region(_lasso_across(explorer, table, left))
        across = _rows_inside(table, lasso)
        three = explorer.state()
        union = sorted(set(left) | set(right) | set(across))
        assert set(left) & set(across), "the lasso was meant to overlap the first box"
        assert explorer.selected_rows() == union
        # A particle under two regions is counted in both, and once in the selection.
        assert three["selection"] == _selected(
            len(union), chips=chips(len(left), len(right), len(across))
        )
        assert len({region["colour"] for region in three["plot"]["regions"]}) == 3
        _check(three["plot"], region_outlines=3, pending_outlines=0)
        assert [explorer.chip_controls(region) for region in range(3)] == [
            [
                "Choose colour…",
                "Keep only this lasso/box region",
                "Save this region's indices as…",
                "Remove this region from the selection",
            ]
        ] * 3

        # Plotly reports a deselect while a selection is edited: the regions stay.
        explorer.click_off_the_points()
        assert explorer.state() == three

        # A region's counter can be dragged off the points it hides; the others stay.
        places = explorer.chip_places()
        dropped_at = explorer.drag_chip(1, -60, 40)
        moved = explorer.chip_places()
        assert moved[1] == pytest.approx(dropped_at, abs=2) and moved[1] != places[1]
        assert (moved[0], moved[2]) == (places[0], places[2])

        explorer.also_save_inverse()  # a single region is saved without its inverse
        explorer.open_region_save_dialog(1)
        _check(
            explorer.state()["dialog"],
            title="Save region selection",
            name="indices_region_2.pkl",
            folder=subset_run.workdir,
        )
        explorer.open_folder("picked")
        saved = os.path.join(subset_run.workdir, "picked", "indices_region_2.pkl")
        assert explorer.save_here() == f"Saved {len(right)} indices to {saved}."
        assert _pickled(saved).tolist() == subset_run.dataset_index[right].tolist()
        assert not os.path.exists(saved.replace(".pkl", "_inverse.pkl"))

    def test_a_region_can_be_removed_kept_alone_or_all_cleared(self, explorer, table):
        left = _rows_inside(table, explorer.select_region(**LEFT))
        explorer.select_region(**RIGHT)
        lasso = explorer.lasso_region(_lasso_across(explorer, table, left))
        across = _rows_inside(table, lasso)

        explorer.remove_region(1)
        both = sorted(set(left) | set(across))
        assert explorer.selected_rows() == both
        counters = [
            {"region": 0, "particles": len(left)},
            {"region": 1, "particles": len(across)},
        ]
        assert explorer.state()["selection"] == _selected(len(both), chips=counters)

        explorer.keep_only_region(1)
        alone = explorer.state()
        assert explorer.selected_rows() == across
        assert alone["selection"] == _selected(len(across))
        assert len(alone["plot"]["regions"]) == alone["plot"]["region_outlines"] == 1

        explorer.clear_selection()
        cleared = explorer.state()
        assert cleared["selection"] == _selected(0)
        _check(cleared["plot"], **NOTHING_MARKED)

    def test_a_box_dragged_with_the_mouse_selects_the_particles_under_it(
        self, explorer, table
    ):
        """The other journeys hand Plotly's selection event to the page, because the
        tests' software renderer loses WebGL after a redraw. Here the mouse does it, on
        a scatter that has its WebGL scene before each box: the renderer can let it go
        after the first.
        """
        if not explorer.state()["plot"]["webgl"]:
            skip_where_software_webgl_lets_go(
                "the browser gave the scatter no WebGL scene"
            )
        tooltip = explorer.drag_region(**LEFT)
        state = explorer.state()
        rows = explorer.selected_rows()
        x_range, y_range = state["plot"]["x_range"], state["plot"]["y_range"]

        def box(grow: float) -> dict:
            """The dragged box in plot units, ``grow`` pixels larger on every side."""
            x0, x1 = (x_range[0] + (x_range[1] - x_range[0]) * f for f in (0.05, 0.35))
            y0, y1 = (y_range[0] + (y_range[1] - y_range[0]) * f for f in (0.05, 0.95))
            dx, dy = (grow * (r[1] - r[0]) / 500 for r in (x_range, y_range))
            x0, x1, y0, y1 = x0 - dx, x1 + dx, y0 - dy, y1 + dy
            return {"corners": [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]}

        inner, outer = (set(_rows_inside(table, box(grow))) for grow in (-1, +1))
        assert rows and inner <= set(rows) <= outer
        assert state["selection"] == _selected(len(rows))
        assert tooltip.startswith("Box filter: ")
        assert tooltip.endswith("(val_x = UMAP1, val_y = UMAP2)")

        if not explorer.state()["plot"]["webgl"]:
            skip_where_software_webgl_lets_go(
                "the browser let the scatter's WebGL scene go after the first box"
            )

        explorer.drag_region(**RIGHT)
        both = explorer.selected_rows()
        assert set(rows) < set(both)
        counters = [
            {"region": 0, "particles": len(rows)},
            {"region": 1, "particles": len(both) - len(rows)},
        ]
        assert explorer.state()["selection"] == _selected(len(both), chips=counters)


class TestExplorerColours:
    """A user colours the particles by a covariate and selects with its legend."""

    def test_a_continuous_colour_selects_by_threshold_and_by_range(
        self, explorer, table
    ):
        explorer.choose_colour("znorm")
        state = explorer.state()
        _check(state["plot"], colour="znorm", colour_kind="continuous")
        _check(state["legend"], open=True, kind="histogram", heading="Range selection")
        assert state["legend"]["box"] == {
            "label": "Use as maximum (≤)",
            "ticked": False,
        }
        znorm = table["znorm"]

        def asked() -> dict:
            return explorer.replies("/api/covariate_threshold_rows")[-1]["asked"]

        def seen() -> tuple:
            """The legend's note up to its numbers, and the particles selected."""
            state = explorer.state()
            note = state["legend"]["threshold"]
            count, how = state["selection"]["count"], state["selection"]["made_with"]
            return (
                note.rstrip("0123456789. <=znorm"),
                count,
                how,
                explorer.selected_rows(),
            )

        def expected(note: str, passing: np.ndarray) -> tuple:
            rows = np.flatnonzero(passing).tolist()
            return note, len(rows), "threshold" if rows else None, rows

        explorer.click_histogram(0.5)
        level = asked()["level"]
        low, high = state["legend"]["values"]
        assert level == pytest.approx((low + high) / 2, rel=0.01)
        assert asked() == {"column": "znorm", "level": level, "use_max": False}
        above = expected("Threshold: ≥", znorm >= level)
        assert seen() == above

        # Another palette redraws the points; the threshold and its particles stay.
        explorer.choose_palette("Magma")
        assert seen() == above
        assert explorer.state()["legend"]["palette"] == "Magma"

        explorer.tick_histogram_box()
        assert asked() == {"column": "znorm", "level": level, "use_max": True}
        assert seen() == expected("Threshold: ≤", znorm <= level)

        explorer.drag_histogram(0.3, 0.7)
        low, high = asked()["range_min"], asked()["range_max"]
        assert asked() == {
            "column": "znorm",
            "range_min": low,
            "range_max": high,
            "invert_range": False,
        }
        assert seen() == expected("Range:", (znorm >= low) & (znorm <= high))
        box = {"label": "Invert range selection", "ticked": False}
        assert explorer.state()["legend"]["box"] == box

        explorer.tick_histogram_box()
        assert asked()["invert_range"] is True
        assert seen() == expected("Outside", (znorm < low) | (znorm > high))

        explorer.clear_selection()
        assert seen() == ("", 0, None, [])

    def test_another_palette_keeps_a_maximum_a_maximum(self, explorer, table):
        explorer.choose_colour("znorm")
        explorer.click_histogram(0.5)
        explorer.tick_histogram_box()
        level = explorer.replies("/api/covariate_threshold_rows")[-1]["asked"]["level"]
        below = np.flatnonzero(table["znorm"] <= level).tolist()
        assert explorer.selected_rows() == below
        explorer.choose_palette("Magma")
        legend = explorer.state()["legend"]
        assert explorer.selected_rows() == below
        assert legend["box"]["ticked"] and legend["threshold"].startswith(
            "Threshold: ≤"
        )

    def test_a_refused_threshold_request_still_selects_by_the_plotted_values(
        self, explorer, table, browser_problems
    ):
        """The page asks the server which rows pass (the scatter may show only a sample
        of them); when that fails it falls back on the values it plots."""
        browser_problems.allow(r"HTTP 500 POST /api/covariate_threshold_rows")
        route = "/api/covariate_threshold_rows"
        znorm = table["znorm"]
        explorer.choose_colour("znorm")
        with _refused(explorer.page, f"**{route}"):
            explorer.click_histogram(0.4)
            level = explorer.replies(route)[-1]["asked"]["level"]
            assert explorer.selected_rows() == np.flatnonzero(znorm >= level).tolist()
            explorer.drag_histogram(0.3, 0.7)
            asked = explorer.replies(route)[-1]["asked"]
            inside = (znorm >= asked["range_min"]) & (znorm <= asked["range_max"])
            assert explorer.selected_rows() == np.flatnonzero(inside).tolist()
        assert [reply["status"] for reply in explorer.replies(route)] == [500, 500]

    def test_a_discrete_colour_selects_by_category(self, explorer, table):
        explorer.choose_colour("labels")
        state = explorer.state()
        # The page numbers the k-means clusters from 1.
        members = {
            str(label + 1): np.flatnonzero(table["labels"] == label).tolist()
            for label in np.unique(table["labels"])
        }
        keys = sorted(members)
        _check(state["plot"], colour="labels", colour_kind="discrete")
        _check(state["legend"], kind="categories", invert=None)
        assert state["legend"]["categories"] == [
            dict(key=key, label=f"kmeans={key}", particles=len(members[key]), on=False)
            for key in keys
        ]
        assert set(state["plot"]["category_colours"]) == set(keys)

        def seen() -> tuple:
            state = explorer.state()
            on = [c["key"] for c in state["legend"]["categories"] if c["on"]]
            return on, explorer.selected_rows(), state["selection"]["made_with"]

        def expected(*on: str) -> tuple:
            rows = sorted(row for key in on for row in members[key])
            return list(on), rows, "categories" if rows else None

        explorer.toggle_category(keys[1])
        assert seen() == expected(keys[1])
        assert explorer.state()["legend"]["invert"] == "Invert selection ⇄"
        explorer.toggle_category(keys[3])
        assert seen() == expected(keys[1], keys[3])
        explorer.invert_categories()
        assert seen() == expected(keys[0], keys[2], keys[4])
        explorer.keep_only_category(keys[0])
        assert seen() == expected(keys[0])

        # A colour of the user's own for one category: its points take it.
        colours = explorer.state()["plot"]["category_colours"]
        explorer.recolour_category(keys[0], "#123456")
        recoloured = {**colours, keys[0]: "#123456"}
        assert explorer.state()["plot"]["category_colours"] == recoloured
        assert seen() == expected(keys[0])

        explorer.toggle_category(keys[0])
        assert seen() == expected()
        assert explorer.state()["selection"] == _selected(0)

        # A selection made with the legend of one colour goes when another is chosen.
        explorer.toggle_category(keys[2])
        explorer.choose_colour("znorm")
        assert explorer.state()["selection"] == _selected(0)
        assert explorer.selected_rows() == []

    def test_an_extra_covariate_is_loaded_from_a_pkl_through_the_file_browser(
        self, open_explorer, dashboard_workdir, tmp_path, browser_problems
    ):
        """On a run of its own: a loaded covariate becomes a column on the server."""
        workdir = _copy_of_run(dashboard_workdir, tmp_path / "cryo_out")
        analysis = Path(workdir, f"analyze.{max(list_z_epochs(workdir))}")
        grades = np.array(["good", "bad", "fair"], dtype=object)
        _pickle_to(analysis / "grade.pkl", grades[np.arange(N_PARTICLES) % 3])
        _pickle_to(analysis / "too_short.pkl", np.arange(7.0))
        os.mkdir(Path(workdir, "more"))
        doses = np.linspace(1.0, 2.0, N_PARTICLES)
        _pickle_to(Path(workdir, "more", "dose.pkl"), doses)
        browser_problems.allow(r"HTTP 400 POST /api/load_covariate_pkl")

        with dashboard_live_server(workdir) as url:
            explorer = open_explorer(url)
            explorer.choose_colour("znorm")
            explorer.open_covariate_dialog()
            state = explorer.state()
            assert state["colour"] == "znorm"  # the menu went back to the colour shown
            _check(
                state["dialog"],
                kind="covariate",
                title="Load covariate from .pkl",
                folder=str(analysis),
                note="",
            )
            listed = set(state["dialog"]["entries"])
            assert {"grade.pkl", "too_short.pkl", "umap.pkl"} <= listed

            refusal = (
                "Covariate length 7 does not match particle count 100"
                " (plot_df row count)."
            )
            assert explorer.pick_file("too_short.pkl") == refusal
            state = explorer.state()
            assert (state["plot"]["note"], state["colour"]) == (refusal, "znorm")

            explorer.go_up()
            explorer.open_folder("more")
            assert explorer.state()["dialog"]["entries"] == ["dose.pkl"]
            assert explorer.pick_file("dose.pkl") == ""
            state = explorer.state()
            _check(state["plot"], colour="dose", colour_kind="continuous")
            assert state["colour"] == "dose" and "dose" in state["colours"]
            assert state["legend"]["values"] == pytest.approx([1.0, 2.0], abs=0.1)

            explorer.open_covariate_dialog()
            assert explorer.pick_file("grade.pkl") == ""
            state = explorer.state()
            _check(state["plot"], colour="grade", colour_kind="discrete")
            counted = {c["key"]: c["particles"] for c in state["legend"]["categories"]}
            assert counted == {"bad": 33, "fair": 33, "good": 34}

            explorer.open_covariate_dialog()
            explorer.close_dialog()
            assert explorer.state()["colour"] == "grade"
            # A page opened afterwards offers the loaded columns too.
            assert {"dose", "grade"} <= set(open_explorer(url).state()["colours"])


class TestExplorerKeepsTheLastChoice:
    """Two requests overlap: the page must end where the second action put it."""

    @pytest.mark.parametrize("first_reply", ["arrives", "fails"])
    def test_a_second_colour_choice_wins_over_a_late_first_reply(
        self, explorer, browser_problems, first_reply
    ):
        """Colour by k-means labels, then by ``znorm`` before the first figure is there.
        The first request has been replaced: neither its figure nor its failure may
        reach the page."""
        if first_reply == "fails":
            browser_problems.allow(r"HTTP 500 GET /api/scatter", r"simulated failure")
        with HeldReplies(
            explorer.page, "**/api/scatter?*", lambda r: "color=labels" in r.url
        ) as held:
            explorer.choose("sc", "labels")
            held.wait_for(1)
            explorer.choose_colour("znorm")
            explorer.wait_still()
            settled = explorer.state()
            if first_reply == "arrives":
                held.release()
            else:
                held.fail(0)
            explorer.settle()
            explorer.wait_still()
        assert explorer.state() == settled
        _check(settled["plot"], colour="znorm", colour_kind="continuous", note="")
        assert settled["plot"]["drawing"] is False

    def test_a_second_threshold_wins_over_a_late_first_reply(self, explorer, table):
        explorer.choose_colour("znorm")
        route = "**/api/covariate_threshold_rows"
        with HeldReplies(explorer.page, route) as held:
            explorer.press_histogram(0.2)
            held.wait_for(1)
            explorer.press_histogram(0.6)
            held.wait_for(2)
            with explorer.page.expect_response(route):
                held.release(1)
            explorer.wait_idle()
            with explorer.page.expect_response(route):
                held.release(0)
            explorer.wait_idle()
            explorer.wait_still()
            level = held.requests[1].post_data_json["level"]
        assert explorer.state()["legend"]["threshold"].startswith("Threshold: ≥ ")
        passing = np.flatnonzero(table["znorm"] >= level).tolist()
        assert explorer.selected_rows() == passing

    def test_a_category_switched_on_and_straight_off_leaves_the_plot_taking_selections(
        self, explorer, table
    ):
        """A click taken back at once: the switch goes on and off while the page still
        ignores the plot's selection events after the first click. A box drawn once the
        page is still selects its particles."""
        explorer.choose_colour("labels")
        explorer.press_category("1")
        explorer.press_category("1")
        explorer.wait_idle()
        explorer.wait_still()
        assert explorer.selected_rows() == []
        picked = explorer.select_region(**LEFT)
        assert explorer.selected_rows() == _rows_inside(table, picked)


class TestExplorerImageCache:
    """A user loads particle images and looks at them in the grid."""

    def test_the_cache_grows_as_asked_and_the_grid_shows_its_particles(
        self, explorer, subset_run, table
    ):
        # The arrow keys step the size by its power of ten, up to the plotted particles.
        up = [explorer.press_in_cache_size("ArrowUp") for _ in range(11)]
        assert up == [2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 30]
        build = explorer.state()["cache"]["build"]["label"]
        assert build == "Build new cache with 30 images"
        assert [explorer.press_in_cache_size("ArrowDown") for _ in range(3)] == [
            20,
            10,
            1,
        ]

        explorer.build_cache(12)
        built = explorer.replies("/api/preload_images")[-1]
        assert built["asked"] == {
            "x": "UMAP1",
            "y": "UMAP2",
            "cache_size": 12,
            "restrict_to_scatter_plot": True,
            "scatter_max_points": 200_000,
        }
        cached = set(built["reply"]["rows"])
        state = explorer.state()
        assert len(cached) == 12
        assert state["cache"] == _cache(12)
        cells = state["grid"]["cells"]
        shown = [cell["row"] for cell in cells]
        assert state["grid"]["open"] and all(cell["image"] for cell in cells)
        assert state["grid"]["choose_tilt"] is None  # no tilts to choose in this run
        assert len(set(shown)) == 9 and set(shown) <= cached
        # Each image is that of its particle, and each letter sits on its point.
        assert _particles_shown(explorer) == {r: subset_run.image[r] for r in shown}
        assert state["plot"]["letters"] == list("ABCDEFGHJ")
        for (letter, x, y), cell in zip(explorer.letter_places(), cells):
            row = cell["row"]
            assert letter == cell["letter"]
            assert (x, y) == pytest.approx((table["UMAP1"][row], table["UMAP2"][row]))

        explorer.build_cache(30)
        grown = explorer.replies("/api/preload_images")[-1]
        _check(grown["asked"], cache_size=30, response_mode="delta")
        added = set(grown["reply"]["rows"])
        assert len(added) == 18 and not added & cached
        cached |= added
        assert explorer.state()["cache"] == _cache(30)

        # A larger grid keeps the particles it showed and is lettered by the same rule
        # as the server's volume grids.
        before = {cell["row"] for cell in explorer.state()["grid"]["cells"]}
        explorer.set_grid_size(5)
        grid = explorer.state()["grid"]
        shown = {cell["row"] for cell in grid["cells"]}
        letters = [cell["letter"] for cell in grid["cells"]]
        assert letters == [montage_cell_label(i) for i in range(25)]
        assert before <= shown <= cached and len(shown) == 25
        assert grid["resample_label"] == "Randomly reselect 25 grid images"
        explorer.resample_grid()
        assert {cell["row"] for cell in explorer.state()["grid"]["cells"]} <= cached

        # With a selection the grid shows its cached particles first, the rest faded.
        selected = set(_rows_inside(table, explorer.select_region(**LEFT)))
        missing = selected - cached
        state = explorer.state()
        note = f"{len(selected & cached)} of 30 cached images in selection."
        assert state["cache"] == _cache(30, len(missing), note=note)
        cells = state["grid"]["cells"]
        in_selection = sum(cell["row"] in selected for cell in cells)
        assert in_selection == min(25, len(selected & cached))
        assert all(cell["faded"] == (cell["row"] not in selected) for cell in cells)

        explorer.add_selection_images()
        fetched = explorer.replies("/api/preload_images")[-1]
        assert set(fetched["asked"]["selected_rows"]) == missing
        assert set(fetched["reply"]["rows"]) == missing
        cached |= missing
        state = explorer.state()
        assert state["cache"] == _cache(len(cached))
        shown = [cell["row"] for cell in state["grid"]["cells"]]
        assert set(shown) <= selected or len(selected) < 25
        assert _particles_shown(explorer) == {r: subset_run.image[r] for r in shown}

        explorer.load_all_images()
        assert explorer.state()["cache"] == _cache(100)

        explorer.clear_cache()
        state = explorer.state()
        assert state["cache"] == _cache(0, len(selected))
        _check(state["grid"], can_resample=False, **NO_GRID)
        assert state["plot"]["letters"] == []
        assert not any(cell["image"] for cell in state["grid"]["cells"])
        assert PRELOAD_CACHE == {}  # the server dropped its thumbnails too

    def test_colour_and_axis_changes_keep_the_cache_and_reset_only_what_they_must(
        self, explorer, table
    ):
        explorer.build_cache(30)
        cached = set(explorer.replies("/api/preload_images")[-1]["reply"]["rows"])
        explorer.invert_contrast()
        selected = _rows_inside(table, explorer.select_region(**LEFT))
        shown = sorted(cell["row"] for cell in explorer.state()["grid"]["cells"])

        def kept() -> dict:
            state = explorer.state()
            return dict(
                images=state["cache"]["images"],
                inverted=state["grid"]["inverted"],
                grid=state["grid"]["open"],
                selected=explorer.selected_rows(),
                regions=len(state["plot"]["regions"]),
            )

        all_of_it = dict(
            images=30, inverted=True, grid=True, selected=selected, regions=1
        )
        assert kept() == all_of_it

        # Another colour: same particles in the grid, now captioned and ordered by it.
        explorer.choose_colour("labels")
        cells = explorer.state()["grid"]["cells"]
        assert kept() == all_of_it
        assert sorted(cell["row"] for cell in cells) == shown
        clusters = [int(table["labels"][cell["row"]]) + 1 for cell in cells]
        captions = [cell["caption"] for cell in cells]
        assert captions == [f"k-means cluster = {cluster}" for cluster in clusters]
        assert clusters == sorted(clusters)

        explorer.choose_colour("znorm")
        cells = explorer.state()["grid"]["cells"]
        assert kept() == all_of_it
        assert sorted(cell["row"] for cell in cells) == shown
        values = [table["znorm"][cell["row"]] for cell in cells]
        assert [cell["caption"] for cell in cells] == [f"znorm={v:.2f}" for v in values]
        assert values == sorted(values)

        # Another axis: the selection goes (its region was drawn on the old axes), the
        # cache and the grid stay, and the letters sit on the points of the new plot.
        explorer.choose_y("z0")
        state = explorer.state()
        without_selection = {**all_of_it, "selected": [], "regions": 0}
        assert kept() == without_selection
        assert state["selection"] == _selected(0)
        assert state["cache"] == _cache(30)
        cells = state["grid"]["cells"]
        assert all(cell["image"] for cell in cells)
        assert {cell["row"] for cell in cells} <= cached
        for (letter, x, y), cell in zip(explorer.letter_places(), cells):
            row = cell["row"]
            assert (x, y) == pytest.approx((table["UMAP1"][row], table["z0"][row]))

        # No colour, then nothing: the page stays as it is.
        explorer.choose_colour("none")
        explorer.wait_still()
        state = explorer.state()
        assert [cell["caption"] for cell in state["grid"]["cells"]] == [""] * 9
        assert kept() == without_selection
        explorer.settle()
        explorer.wait_still()
        assert explorer.state() == state

    def test_a_click_on_a_point_moves_the_grid_to_it_and_a_double_click_fetches_it(
        self, explorer, subset_run, table
    ):
        explorer.build_cache(30)
        cached = sorted(explorer.replies("/api/preload_images")[-1]["reply"]["rows"])
        place = np.column_stack([table["UMAP1"], table["UMAP2"]])

        shown = {cell["row"] for cell in explorer.state()["grid"]["cells"]}
        clicked = next(row for row in cached if row not in shown)
        explorer.click_point(clicked)
        distance = np.linalg.norm(place[cached] - place[clicked], axis=1)
        nearest = {cached[i] for i in np.argsort(distance)[:9]}
        cells = explorer.state()["grid"]["cells"]
        assert {cell["row"] for cell in cells} == nearest

        other = next(row for row in range(N_PARTICLES) if row not in cached)
        explorer.double_click_point(other)
        state = explorer.state()
        rows = [cell["row"] for cell in state["grid"]["cells"]]
        assert rows == [other, *(cell["row"] for cell in cells[1:])]
        assert state["cache"]["images"] == 31
        assert _particles_shown(explorer)[other] == subset_run.image[other]
        fetched = explorer.replies("/api/preload_images")[-1]["asked"]
        assert fetched["selected_rows"] == [other]

    def test_a_failed_build_says_why_and_the_button_works_again(
        self, explorer, browser_problems
    ):
        browser_problems.allow(
            r"HTTP 500 POST /api/preload_images",
            r"console error: (preload|chunked preload|build cache) failed",
        )
        with HeldReplies(explorer.page, "**/api/preload_images") as held:
            explorer.press_build(12)
            held.wait_for(1)
            assert explorer.state()["cache"]["loading"] is True
            held.fail(0)
            explorer.wait_state("!s.cache.loading && s.cache.note !== ''")
        build = {"label": "Build new cache with 12 images", "enabled": True}
        failed = _cache(0, size=12, note="simulated failure", build=build)
        assert explorer.state()["cache"] == failed
        explorer.build_cache(12)
        assert explorer.state()["cache"] == _cache(12)

    def test_the_plot_keeps_its_axis_ranges_when_grid_letters_are_put_on_it(
        self, explorer
    ):
        opened = explorer.state()["plot"]
        explorer.build_cache(16)
        explorer.set_grid_size(4)  # every cached particle is shown, whatever the draw
        explorer.wait_still()
        lettered = explorer.state()["plot"]
        assert len(lettered["letters"]) == 16
        _check(lettered, x_range=opened["x_range"], y_range=opened["y_range"])

    def test_after_an_axis_change_the_cache_grows_to_the_size_asked_for(self, explorer):
        explorer.build_cache(12)
        explorer.choose_y("z0")
        explorer.build_cache(20)
        assert explorer.state()["cache"]["images"] == 20

    def test_after_a_reload_the_cache_can_still_be_expanded(self, explorer):
        explorer.build_cache(30)
        explorer.open()
        explorer.build_cache(12)
        explorer.press_build(20)
        explorer.wait_idle()
        explorer.settle()
        assert explorer.state()["cache"]["images"] == 20


class TestExplorerRedraws:
    """A control change should draw the scatter once.

    Every Plotly call that touches a trace or the selection redraws all the points.
    After drawing a new figure the page used to add the grid-letter trace, re-apply the
    selection and re-draw the region outlines as six more such calls (and a dozen more
    on an axis change, on a plot it was about to replace).
    """

    def test_opening_and_each_change_of_colour_or_axis_draw_the_scatter_once(
        self, browser_page, subset_url
    ):
        # In a tab of its own: the count stays with the tab.
        explorer = ExplorerPage(browser_page, subset_url)
        explorer.count_draws()
        explorer.open()
        assert explorer.draws() == ["newPlot"]

        explorer.choose_colour("labels")
        assert explorer.draws() == ["react"]

        # A legend switch marks its particles; with no lasso or box on the plot there is
        # no selection geometry to clear.
        key = explorer.state()["legend"]["categories"][0]["key"]
        explorer.toggle_category(key)
        draws = explorer.draws(quiet_ms=400)
        assert explorer.state()["plot"]["marked"] > 0
        assert set(draws) == {"restyle"} and len(draws) <= 2

        # The selection and its region come with the one draw of a colour change.
        explorer.select_region(**LEFT)
        marked = explorer.state()["plot"]["marked"]
        explorer.draws(quiet_ms=400)
        explorer.choose_colour("znorm")
        assert explorer.draws() == ["react"]
        _check(explorer.state()["plot"], marked=marked, region_outlines=1)

        # An axis change takes the region outline off the plot: Plotly keeps the drawn
        # outline of a shape that a new figure merely no longer has, so it is deleted,
        # which redraws no points.
        explorer.choose_x("z0")
        draws = explorer.draws()
        _check(explorer.state()["plot"], **NOTHING_MARKED)
        assert draws.count("react") == 1 and set(draws) <= {"react", "relayout"}
        assert draws.count("relayout") <= 2


_PLOTTED_EXTENT_JS = """() => {
  var gd = document.getElementById('scatter'), A = window.CryoPlotlyArrays;
  var xs = A.slice(gd.data[0].x), ys = A.slice(gd.data[0].y);
  var low = function (v) { return Math.min.apply(null, v); };
  var high = function (v) { return Math.max.apply(null, v); };
  return [[low(xs), high(xs)], [low(ys), high(ys)]];
}"""


class TestExplorerAxes:
    """The scatter's axes span the particles of the columns chosen for them."""

    @pytest.mark.parametrize(
        "axes",
        [[("x", "z0")], [("x", "z0"), ("y", "z1")], [("y", "z0"), ("y", "UMAP2")]],
    )
    def test_after_an_axis_change_the_axes_span_the_new_values(self, explorer, axes):
        """The page pins the axes to the range Plotly gave the particles. A change of
        axis used to keep the first range (UMAP's) for every column after it, so
        that z or the angles were drawn mostly off the plot."""
        for which, column in axes:
            (explorer.choose_x if which == "x" else explorer.choose_y)(column)
        plot = explorer.state()["plot"]
        for (low, high), (start, end) in zip(
            explorer.page.evaluate(_PLOTTED_EXTENT_JS),
            (plot["x_range"], plot["y_range"]),
        ):
            assert start <= low and high <= end
            # Plotly's padding, not a range left from other values.
            assert end - start <= 1.5 * (high - low)


class TestTiltSeriesExplorer:
    """The explorer of a tilt-series run: a row per particle, several images of each."""

    def test_the_grid_shows_the_lowest_dose_tilt_and_steps_through_the_others(
        self, open_explorer, tilt_url, tilt_run, tilt_client, browser_problems
    ):
        explorer = open_explorer(tilt_url)
        state = explorer.state()
        assert state["plot"]["points"] == N_PARTICLES
        assert state["notices"] == {"images": "", "saving": TILT_ABINIT_NO_EXPORT_MSG}
        # Poses and CTF values are per tilt image: they cannot be axes of particles.
        assert not {"theta", "tx", "df1"} & set(state["axes"])

        explorer.build_cache(9)
        grid = explorer.state()["grid"]
        cells = grid["cells"]
        rows = [cell["row"] for cell in cells]
        lowest = {row: tilt_run.image[row][0] for row in rows}
        assert _particles_shown(explorer) == lowest
        assert grid["choose_tilt"] is False  # the switch is offered, and off
        assert [cell["tilt"] for cell in cells] == [None] * 9
        for row, src in explorer.grid_images().items():
            first = tilt_client.get(f"/api/particle_tilt_image?row={row}&tilt=0")
            assert src == "data:image/jpeg;base64," + first.get_json()["image"]

        explorer.choose_tilt()
        cells = explorer.state()["grid"]["cells"]
        steps = [(cell["tilt"], cell["earlier"], cell["later"]) for cell in cells]
        assert steps == [("Lowest dose", False, True)] * 9

        def first_cell() -> tuple:
            cell = explorer.state()["grid"]["cells"][0]
            image = _particles_shown(explorer)[rows[0]]
            return cell["tilt"], cell["earlier"], cell["later"], image

        by_dose = tilt_run.image[rows[0]].tolist()
        seen = []
        for step in (+1, +1, -1, -1):
            explorer.step_tilt(0, step)
            seen.append(first_cell())
        assert seen == [
            ("Tilt 2 of 3", True, True, by_dose[1]),
            ("Tilt 3 of 3", True, False, by_dose[2]),  # no later tilt to step to
            ("Tilt 2 of 3", True, True, by_dose[1]),
            ("Lowest dose", False, True, by_dose[0]),  # none earlier
        ]
        assert _particles_shown(explorer) == lowest  # the other cells did not move

        # Without the switch every cell is back on its lowest dose.
        explorer.step_tilt(0, +1)
        explorer.choose_tilt(False)
        cells = explorer.state()["grid"]["cells"]
        assert [cell["tilt"] for cell in cells] == [None] * 9
        assert _particles_shown(explorer) == lowest

        # Index files of such a run could list tilt images: saving is refused.
        browser_problems.allow(r"HTTP 400 POST /api/save_selection")
        explorer.select_region(**LEFT)
        assert explorer.save_as_indices_pkl() == TILT_ABINIT_NO_EXPORT_MSG
        assert not os.path.exists(os.path.join(tilt_run.workdir, "indices.pkl"))

    def test_two_quick_steps_end_on_the_second_tilt_when_the_first_image_comes_last(
        self, open_explorer, tilt_url, tilt_run
    ):
        explorer = open_explorer(tilt_url)
        explorer.build_cache(9)
        explorer.choose_tilt()
        row = explorer.state()["grid"]["cells"][0]["row"]
        with HeldReplies(
            explorer.page, "**/api/particle_tilt_image?*", lambda r: "tilt=1" in r.url
        ) as held:
            explorer.press_tilt_arrow(0, +1)
            held.wait_for(1)
            with explorer.page.expect_response(lambda r: "tilt=2" in r.url):
                explorer.press_tilt_arrow(0, +1)
            held.release()
            explorer.settle()
        _check(explorer.state()["grid"]["cells"][0], tilt="Tilt 3 of 3", later=False)
        assert _particles_shown(explorer)[row] == tilt_run.image[row][2]

    def test_a_run_without_a_tilt_map_says_what_is_off_and_plots_its_particles(
        self, open_explorer, tilt_abinit_workdir, browser_problems
    ):
        """Row ``i`` of such a run is particle ``i``, but image ``i`` of its stack is a
        tilt image of some other particle: no image is better than a wrong one."""
        browser_problems.allow(
            r"HTTP 400 POST /api/preload_images",
            r"console error: (preload|chunked preload|build cache) failed",
        )
        notices = {
            "images": TILT_ABINIT_NO_IMAGES_MSG,
            "saving": TILT_ABINIT_NO_EXPORT_MSG,
        }
        with dashboard_live_server(tilt_abinit_workdir) as url:
            explorer = open_explorer(url)
            assert sorted(explorer.points()) == list(range(N_PARTICLES))
            assert explorer.state()["notices"] == notices
            explorer.press_build(9)
            explorer.wait_state("!s.cache.loading && s.cache.note !== ''")
            state = explorer.state()
            _check(state["cache"], images=0, note=TILT_ABINIT_NO_IMAGES_MSG)
            _check(state["grid"], open=False, choose_tilt=None)


# ---------------------------------------------------------------------------
# Server replies
# ---------------------------------------------------------------------------


class TestSaveSelectionReplies:
    """``/api/save_selection``, asked for what the page cannot be made to ask."""

    def test_rows_are_saved_once_each_as_dataset_indices_under_the_default_name(
        self, subset_client, subset_run, tmp_path
    ):
        reply = subset_client.post(
            "/api/save_selection",
            json={"rows": [4, 2, 2, 0], "sel_dir": str(tmp_path), "basename": " "},
        )
        assert reply.get_json() == {
            "ok": True,
            "path": str(tmp_path / "indices.pkl"),
            "n_selected": 3,
        }
        saved = _pickled(tmp_path / "indices.pkl")
        assert saved.tolist() == subset_run.dataset_index[[0, 2, 4]].tolist()
        assert os.listdir(tmp_path) == ["indices.pkl"]  # no inverse unless asked for

    @pytest.mark.parametrize(
        "client, body, error",
        [
            ("subset_client", {}, "No particles selected."),
            ("subset_client", {"rows": []}, "No particles selected."),
            ("subset_client", {"rows": ["first"]}, "Invalid row list."),
            (
                "subset_client",
                {"rows": [0, N_PARTICLES + 5]},
                "Row index out of range.",
            ),
            ("subset_client", {"rows": [-1, 0]}, "Row index out of range."),
            (
                "subset_client",
                {"rows": [0], "sel_dir": "{folder}/nowhere"},
                "Directory does not exist: {folder}/nowhere",
            ),
            ("tilt_client", {"rows": [0, 1, 2]}, TILT_ABINIT_NO_EXPORT_MSG),
        ],
    )
    def test_a_selection_that_cannot_be_saved_is_refused_and_nothing_is_written(
        self, request, tmp_path, client, body, error
    ):
        body = {
            "basename": "refused",
            "sel_dir": "{folder}",
            "save_inverse": True,
            **body,
        }
        body["sel_dir"] = body["sel_dir"].format(folder=tmp_path)
        reply = request.getfixturevalue(client).post("/api/save_selection", json=body)
        assert (reply.status_code, reply.get_json()["error"]) == (
            400,
            error.format(folder=tmp_path),
        )
        assert os.listdir(tmp_path) == []


class TestColourThresholdReplies:
    """``/api/covariate_threshold_rows``: the rows a histogram selection stands for."""

    @pytest.mark.parametrize(
        "body, passing",
        [
            ({"level": 2.5}, lambda v: v >= 2.5),
            ({"level": 2.5, "use_max": True}, lambda v: v <= 2.5),
            ({"level": 1e30}, lambda v: v >= 1e30),
            ({"range_min": 2.0, "range_max": 3.0}, lambda v: (v >= 2.0) & (v <= 3.0)),
            ({"range_min": 3.0, "range_max": 2.0}, lambda v: (v >= 2.0) & (v <= 3.0)),
            (
                {"range_min": 2.0, "range_max": 3.0, "invert_range": True},
                lambda v: (v < 2.0) | (v > 3.0),
            ),
            (
                {"range_min": -1e30, "range_max": 1e30, "invert_range": True},
                lambda v: v != v,
            ),
        ],
    )
    def test_the_rows_that_pass_are_those_of_the_table(
        self, subset_client, table, body, passing
    ):
        reply = subset_client.post(
            "/api/covariate_threshold_rows", json={"column": "znorm", **body}
        )
        rows = np.flatnonzero(passing(table["znorm"])).tolist()
        assert reply.get_json() == {"rows": rows, "n": len(rows)}

    @pytest.mark.parametrize(
        "body, error",
        [
            ({"column": "not_a_column", "level": 0.0}, "Invalid column."),
            ({"level": 0.0}, "Invalid column."),
            ({"column": "index", "level": 0.0}, "Cannot threshold index column."),
            ({"column": "znorm", "level": "high"}, "Invalid threshold level."),
            ({"column": "znorm"}, "Invalid threshold level."),
            (
                {"column": "znorm", "range_min": "low", "range_max": 1.0},
                "Invalid range bounds.",
            ),
        ],
    )
    def test_a_threshold_that_makes_no_sense_is_refused(
        self, subset_client, body, error
    ):
        reply = subset_client.post("/api/covariate_threshold_rows", json=body)
        assert (reply.status_code, reply.get_json()) == (
            400,
            {"error": error, "rows": []},
        )


@pytest.fixture
def star_file_reads(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Every star file parsed while the test runs, in order."""
    import cryodrgn.dataset
    import cryodrgn.starfile

    reads: list[str] = []
    parse_star = cryodrgn.starfile.parse_star

    def counting_parse_star(path, *args, **kwargs):
        reads.append(str(path))
        return parse_star(path, *args, **kwargs)

    monkeypatch.setattr(cryodrgn.starfile, "parse_star", counting_parse_star)
    monkeypatch.setattr(cryodrgn.dataset, "parse_star", counting_parse_star)
    return reads


class TestTiltSeriesStarFileIsReadLate:
    """Parsing a large star file takes long: loading a tilt-series run must not do it.

    The tilt map (which images are a particle's) is read once, when something first
    needs a particle image.
    """

    def test_the_star_file_is_read_by_the_first_image_request_not_by_loading(
        self, dashboard_workdir: str, tmp_path, star_file_reads: list[str]
    ) -> None:
        workdir, _kept = _tilt_abinit_run_with_star(dashboard_workdir, tmp_path)
        exp = load_experiment(workdir)
        assert exp.can_preview_particles
        assert star_file_reads == []

        assert exp.particle_images_unavailable is None
        n_reads = len(star_file_reads)
        assert n_reads > 0
        assert exp.tilt_count_for_row(0) == TILTS_PER_PARTICLE
        assert exp.image_stack_index(1, 2) == 1 * TILTS_PER_PARTICLE + 2
        assert len(star_file_reads) == n_reads

    def test_requests_arriving_together_read_the_star_file_once(
        self, dashboard_workdir: str, tmp_path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        from cryodrgn.dashboard import tilt_images

        workdir, _kept = _tilt_abinit_run_with_star(dashboard_workdir, tmp_path)
        exp = load_experiment(workdir)
        build = tilt_images.build_tilt_by_particle
        builds: list[int] = []
        asking = [threading.Event() for _ in range(4)]
        go_on = threading.Event()

        def held_build(*args, **kwargs):
            # The first read does not finish before every request has asked for the map.
            builds.append(1)
            go_on.wait(timeout=30)
            return build(*args, **kwargs)

        monkeypatch.setattr(tilt_images, "build_tilt_by_particle", held_build)
        maps: list[object] = []

        def ask(mine: threading.Event) -> None:
            mine.set()
            maps.append(exp.tilt_by_particle)

        threads = [threading.Thread(target=ask, args=(event,)) for event in asking]
        for th in threads:
            th.start()
        assert all(event.wait(timeout=30) for event in asking)
        go_on.set()
        for th in threads:
            th.join()
        assert len(builds) == 1
        assert len(maps) == 4 and all(m is maps[0] and m is not None for m in maps)

    def test_only_a_page_that_shows_images_reads_the_star_file(
        self, dashboard_workdir: str, tmp_path, star_file_reads: list[str]
    ) -> None:
        workdir, _kept = _tilt_abinit_run_with_star(dashboard_workdir, tmp_path)
        app = dash_app.create_app(workdir=workdir)
        with app.test_client() as client:
            for path in ("/", "/pairplot", "/latent-3d", "/trajectory"):
                assert client.get(path).status_code == 200, path
            assert star_file_reads == []
            assert client.get("/explorer").status_code == 200
        assert star_file_reads


class TestTiltSeriesReplies:
    """What the routes say of tilt-series ab initio runs: rows are particles, images are
    per tilt, and the run's index files may list either."""

    @pytest.mark.parametrize(
        "ask, answer",
        [
            ("row=5&tilt=0", (0, 0)),
            ("row=5&tilt=1", (1, 1)),
            ("row=5&tilt=2", (2, 2)),
            ("row=5&tilt=99", (2, 2)),  # past the last tilt: the last
            ("row=5&tilt=-3", (0, 0)),  # before the first: the first
            ("row=6", (0, 0)),
            ("row=100", "row is outside the particle table."),
            ("row=-1", "row is outside the particle table."),
            ("row=five", "row and tilt must be integers."),
            ("tilt=1", "row and tilt must be integers."),
        ],
    )
    def test_a_tilt_image_is_named_by_row_and_dose_rank(
        self, tilt_client, tilt_run, ask, answer
    ):
        reply = tilt_client.get(f"/api/particle_tilt_image?{ask}")
        if isinstance(answer, str):
            assert (reply.status_code, reply.get_json()) == (400, {"error": answer})
            return
        told = reply.get_json()
        row = int(ask.split("&")[0].split("=")[1])
        assert (told["tilt"], told["n_tilts"]) == (answer[0], TILTS_PER_PARTICLE)
        assert _hand_image_in(told["image"]) == tilt_run.image[row][answer[1]]

    def test_a_run_that_is_no_tilt_series_has_no_tilt_images(self, subset_client):
        reply = subset_client.get("/api/particle_tilt_image?row=0&tilt=0")
        assert (reply.status_code, reply.get_json()) == (
            400,
            {"error": "This run has no tilt images to choose."},
        )

    @pytest.mark.parametrize(
        "kept_by, tilts_of_row",
        [
            # (how the config says what the run read) -> star rows of plot rows 0, 5, 99
            ("particles in ind", {0: [0, 1, 2], 5: [18, 19, 20], 99: [327, 328, 329]}),
            ("tilt images in tilt_ind", {0: [1, 2], 5: [16, 17], 99: [298, 299]}),
            (
                "tilt images in ind, as older runs",
                {0: [1, 2], 5: [16, 17], 99: [298, 299]},
            ),
            ("fewer particles than the run has rows", None),
        ],
    )
    def test_the_tilt_images_of_a_row_are_those_the_run_kept(
        self, dashboard_workdir, tmp_path, kept_by, tilts_of_row
    ):
        """Star row ``j`` shows image ``j % 100`` of ``hand.mrcs``. A config that does
        not fit its star file gets no tilt map, never the images of other particles."""
        workdir = _copy_of_run(dashboard_workdir, tmp_path / "cryo_out")
        in_star = 110 if kept_by.startswith("particles") else N_PARTICLES
        star_rows = range(in_star * TILTS_PER_PARTICLE)
        after_the_first = [j for j in star_rows if j % TILTS_PER_PARTICLE]
        _rewrite_as_tilt_abinit_run(
            workdir, ind=after_the_first if "older" in kept_by else None
        )
        with _config_of(workdir) as cfg:
            ds = cfg["dataset_args"]
            ds["particles"] = _write_star(
                tmp_path / "tilts.star",
                [
                    {
                        "GroupName": f"p{j // TILTS_PER_PARTICLE}",
                        "ImageName": f"{j % N_PARTICLES + 1}@{HAND_STACK}",
                    }
                    for j in star_rows
                ],
            )
            if kept_by.startswith("particles"):
                kept = [p for p in range(in_star) if p % 11 != 5]
                ds.update(ind=_pickle_to(tmp_path / "kept.pkl", np.array(kept)))
                ds["tilt_ind"] = None
            elif kept_by.startswith("fewer"):
                ds.update(ind=_pickle_to(tmp_path / "kept.pkl", np.arange(90)))
                ds["tilt_ind"] = None
            elif "tilt_ind" in kept_by:
                ds["ind"] = None
                ds["tilt_ind"] = _pickle_to(
                    tmp_path / "tilts.pkl", np.array(after_the_first)
                )
        with dash_app.create_app(workdir=workdir).test_client() as client:
            rows = [int(c[1]) for c in _scatter(client)["data"][0]["customdata"]]
            assert rows == list(range(N_PARTICLES))  # the rows are the particles
            if tilts_of_row is None:
                reply = client.get("/api/particle_tilt_image?row=0&tilt=0")
                assert reply.status_code == 400
                reply = client.post("/api/preload_images", json={"cache_size": 2})
                assert reply.get_json() == {"error": TILT_ABINIT_NO_IMAGES_MSG}
                return
            for row, star in tilts_of_row.items():
                shown = []
                for tilt in range(len(star)):
                    told = client.get(
                        f"/api/particle_tilt_image?row={row}&tilt={tilt}"
                    ).get_json()
                    assert told["n_tilts"] == len(star)
                    shown.append(_hand_image_in(told["image"]))
                assert shown == [j % N_PARTICLES for j in star], row

    @pytest.mark.parametrize(
        "url",
        [
            "/api/preload_images?x=UMAP1&y=UMAP2&selected_rows=0,1,2,3",
            "/api/preview_montage?rows=0,1",
        ],
    )
    def test_without_a_tilt_map_thumbnails_are_refused_with_the_reason(
        self, unmapped_tilt_client, url
    ):
        reply = unmapped_tilt_client.get(url)
        assert (reply.status_code, reply.get_json()) == (
            400,
            {"error": TILT_ABINIT_NO_IMAGES_MSG},
        )

    @pytest.mark.parametrize(
        "path", ["/", "/explorer", "/pairplot", "/latent-3d", "/trajectory"]
    )
    def test_without_a_tilt_map_the_latent_space_views_stay_available(
        self, unmapped_tilt_client, path: str
    ) -> None:
        assert unmapped_tilt_client.get(path).status_code == 200, path

    def test_a_tilt_series_run_without_a_tilt_map_is_refused_a_decode(
        self, dashboard_workdir: str, tmp_path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """With a GPU and the weights in place. A tilt-series run is taken to have its
        map until a page has read it, so the explorer is opened first, as by a user."""
        from cryodrgn.dashboard import route_helpers

        run = dashboard_linked_run(
            dashboard_workdir, tmp_path / "run", without=("config.yaml",)
        )
        with open(os.path.join(dashboard_workdir, "config.yaml")) as fh:
            config = yaml.safe_load(fh)
        config["model_args"]["encode_mode"] = "tilt"  # its particles are no star file
        Path(run, "config.yaml").write_text(yaml.safe_dump(config))
        monkeypatch.setattr(
            "cryodrgn.dashboard.particle_explorer.torch_cuda_available", lambda: True
        )
        with dash_app.create_app(workdir=run).test_client() as client:
            assert client.get("/explorer").status_code == 200
            reply = client.post(
                "/api/explorer_volume_media", json={"rows": [3], "mode": "static"}
            )
        assert (reply.status_code, reply.get_json()) == (
            400,
            {"error": route_helpers._EXPLORER_VOLUMES_INELIGIBLE_MSG},
        )

    def test_the_helpers_behind_the_trajectory_thumbnails_show_no_other_particle(
        self, tilt_abinit_workdir: str, subset_run
    ) -> None:
        """Called directly: only the trajectory creator's volume route uses them, behind
        a GPU. The thumbnail of a particle larger than asked for is shrunk."""
        from PIL import Image

        from cryodrgn.dashboard.data import particle_image_array

        unmapped = load_experiment(tilt_abinit_workdir)
        assert particle_thumbnail_b64_from_row(unmapped, 0) is None
        with pytest.raises(RuntimeError, match="tilt-series ab initio"):
            particle_image_array(unmapped, 0)

        small = particle_thumbnail_b64_from_row(
            load_experiment(subset_run.workdir), 3, max_side=48
        )
        assert Image.open(io.BytesIO(base64.b64decode(small))).size == (48, 48)


class TestPoseFileWithoutTranslations:
    """``abinit --no-trans`` saves the rotations alone, not a (rot, trans) pair."""

    def test_a_run_with_rotations_only_plots_its_angles_and_offers_no_shifts(
        self, dashboard_workdir: str, tmp_path
    ) -> None:
        workdir = _copy_of_run(dashboard_workdir, tmp_path / "cryo_out")
        with _config_of(workdir) as cfg:
            with open(cfg["dataset_args"].pop("poses"), "rb") as fh:
                rot, _trans = pickle.load(fh)
        epoch = max(list_z_epochs(workdir))
        _pickle_to(os.path.join(workdir, f"pose.{epoch}.pkl"), np.asarray(rot))

        with dash_app.create_app(workdir=workdir).test_client() as client:
            angles = _scatter(client, x="theta", y="psi")["data"][0]
            assert len(angles["x"]) == N_PARTICLES
            shifts = client.get("/api/scatter", query_string={"x": "tx", "y": "ty"})
            assert (shifts.status_code, shifts.get_json()) == (
                400,
                {"error": "bad axis column"},
            )


def _thumbnails(client, **body) -> dict:
    reply = client.post(
        "/api/preload_images", json={"x": "UMAP1", "y": "UMAP2", **body}
    )
    assert reply.status_code == 200, reply.get_data(as_text=True)[:400]
    return reply.get_json()


class TestThumbnailReplies:
    """``/api/preload_images``: the thumbnails behind the explorer's image cache."""

    def test_each_thumbnail_is_the_image_of_its_row(self, subset_client, subset_run):
        reply = _thumbnails(subset_client, cache_size=20)
        rows = reply["rows"]
        assert len(set(rows)) == len(reply["images"]) == reply["total_cached"] == 20
        assert [_hand_image_in(image) for image in reply["images"]] == (
            subset_run.image[rows].tolist()
        )

    def test_a_particle_larger_than_a_thumbnail_is_shrunk_to_96_pixels(
        self, dashboard_workdir, tmp_path
    ):
        from PIL import Image

        from cryodrgn.mrcfile import parse_mrc, write_mrc

        four = np.asarray(parse_mrc(HAND_STACK)[0][:4], dtype=np.float32)
        stack = str(tmp_path / "particles_128px.mrcs")
        write_mrc(
            stack, np.kron(four, np.ones((1, 2, 2), dtype=np.float32)), is_vol=False
        )
        workdir = _copy_of_run(dashboard_workdir, tmp_path / "cryo_out")
        with _config_of(workdir) as cfg:
            cfg["dataset_args"]["particles"] = _write_star(
                tmp_path / "particles.star",
                [{"ImageName": f"{row % 4 + 1}@{stack}"} for row in range(N_PARTICLES)],
            )
        with dash_app.create_app(workdir=workdir).test_client() as client:
            reply = _thumbnails(client, selected_rows=[0, 1, 2, 7])
        sizes = {
            Image.open(io.BytesIO(base64.b64decode(image))).size
            for image in reply["images"]
        }
        assert sizes == {(96, 96)}
        assert [_hand_image_in(image) for image in reply["images"]] == [
            row % 4 for row in reply["rows"]
        ]

    @pytest.mark.parametrize(
        "body, count, among",
        [
            ({"selected_rows": [3, 1, 2]}, 3, {1, 2, 3}),
            ({"selected_rows": []}, N_PARTICLES, None),  # no selection: any particle
            ({"cache_size": 2}, 2, None),
            ({"cache_size": 5000}, N_PARTICLES, None),
            ({"cache_size": 3, "initial_rows": [0, 1]}, 2, {0, 1}),
            ({"cache_size": 50, "restrict_to_scatter_plot": True}, 50, None),
            (
                {
                    "cache_size": 50,
                    "restrict_to_scatter_plot": True,
                    "scatter_max_points": 12,
                },
                12,
                "a scatter of 12 points",
            ),
            (
                {
                    "cache_size": 5,
                    "restrict_to_scatter_plot": True,
                    "scatter_max_points": 10,
                    "selected_rows": "a row that a scatter of 10 points leaves out",
                },
                0,
                None,
            ),
        ],
    )
    def test_which_particles_get_a_thumbnail(self, subset_client, body, count, among):
        """With ``restrict_to_scatter_plot`` only particles on the scatter get one: a
        selection made by colour can hold particles the scatter left out, and the page
        then stops at what it has instead of failing."""
        plotted = None
        if "scatter_max_points" in body:
            points = _scatter(
                subset_client,
                explorer_scatter="0",
                max_points=body["scatter_max_points"],
            )
            plotted = {int(c[1]) for c in points["data"][0]["customdata"]}
            assert len(plotted) == body["scatter_max_points"]
        if isinstance(body.get("selected_rows"), str):
            left_out = next(r for r in range(N_PARTICLES) if r not in plotted)
            body = {**body, "selected_rows": [left_out]}
        reply = _thumbnails(subset_client, **body)
        rows = reply["rows"]
        assert len(set(rows)) == len(rows) == len(reply["images"]) == count
        assert count <= MAX_PRELOAD_IMAGES_PER_HTTP_RESPONSE
        if among is not None:
            assert set(rows) <= (plotted if isinstance(among, str) else among)

    def test_a_selection_can_also_be_asked_for_in_the_address(self, subset_client):
        reply = subset_client.get(
            "/api/preload_images?x=UMAP1&y=UMAP2&selected_rows=0,1,2,3"
        ).get_json()
        assert sorted(reply["rows"]) == [0, 1, 2, 3] and len(reply["images"]) == 4

    @pytest.mark.parametrize(
        "body, error",
        [
            ({"cache_size": 0}, "cache_size must be a positive integer."),
            ({"cache_size": -3}, "cache_size must be a positive integer."),
            ({"cache_size": True}, "cache_size must be a positive integer."),
            ({"cache_size": False}, "cache_size must be a positive integer."),
            ({"cache_size": 2.5}, "cache_size must be a positive integer."),
            ({"cache_size": "2.5"}, "cache_size must be a positive integer."),
            ({"cache_size": [2]}, "cache_size must be a positive integer."),
            ({"selected_rows": ["bogus"]}, "selected_rows must be a list of integers."),
            ({"selected_rows": "1,2"}, "selected_rows must be a list of integers."),
            ({"initial_rows": ["bogus"]}, "initial_rows must be a list of integers."),
            ({"initial_rows": "1,2"}, "initial_rows must be a list of integers."),
            (
                {"response_mode": "delta", "have_rows": ["bogus"]},
                "have_rows must be a list of integers.",
            ),
            (
                {"response_mode": "delta", "have_rows": "1,2"},
                "have_rows must be a list of integers.",
            ),
        ],
    )
    def test_a_request_that_makes_no_sense_is_refused(self, subset_client, body, error):
        """The reason names the value and what it must be, as other routes say it. (A
        list of rows was said to have to be a JSON array of integers.)
        """
        reply = subset_client.post("/api/preload_images", json=body)
        assert (reply.status_code, reply.get_json()) == (400, {"error": error})
        reply = subset_client.get("/api/preload_images?selected_rows=1,b")
        assert reply.status_code == 400
        assert PRELOAD_CACHE == {}

    @pytest.fixture
    def two_browsers(self, dashboard_workdir, subset_run, tmp_path) -> tuple:
        """One dashboard started on a folder of two runs with the same epoch, k-means
        and axes, and two browsers, one on each run (``subset``, then ``whole``).
        """
        os.symlink(subset_run.workdir, tmp_path / "subset")
        _copy_of_run(dashboard_workdir, tmp_path / "whole")  # its row i is image i
        app = dash_app.create_app(workdir=None, discovery_root=str(tmp_path))
        one, other = app.test_client(), app.test_client()  # each with its own session
        for browser, run in ((one, "subset"), (other, "whole")):
            picked = browser.post(
                "/api/set_workdir", json={"workdir": str(tmp_path / run)}
            )
            assert picked.status_code == 200, picked.get_json()

        return one, other

    def test_two_runs_picked_in_two_browsers_get_their_own_thumbnails(
        self, two_browsers, subset_run
    ):
        one, other = two_browsers
        first = _thumbnails(one, cache_size=5)
        second = _thumbnails(other, cache_size=5)
        assert [_hand_image_in(image) for image in first["images"]] == (
            subset_run.image[first["rows"]].tolist()
        )
        assert [_hand_image_in(image) for image in second["images"]] == second["rows"]

    def test_thumbnails_dropped_in_one_browser_stay_in_the_other(self, two_browsers):
        one, other = two_browsers
        for browser in (one, other):
            _thumbnails(browser, cache_size=5)
        dropped = one.post("/api/preload_images", json={"invalidate_cache": True})
        kept = _thumbnails(other, cache_size=5, response_mode="delta")
        assert (dropped.get_json(), kept["rows"], kept["total_cached"]) == (
            {"ok": True, "cleared": 1},
            [],  # nothing to add: its five are still there
            5,
        )

    def test_a_cache_grows_by_what_is_new_until_it_is_dropped(
        self, subset_client, subset_run
    ):
        """The page first asks for a list, then for what was added to it (``delta``)."""
        first = _thumbnails(subset_client, cache_size=2)
        assert len(first["rows"]) == first["total_cached"] == 2

        again = _thumbnails(subset_client, cache_size=4)
        assert again["rows"][:2] == first["rows"] and len(again["rows"]) == 4

        nothing_new = _thumbnails(subset_client, cache_size=4, response_mode="delta")
        _check(nothing_new, rows=[], images=[], total_cached=4, batch_elapsed=0.0)

        more = _thumbnails(subset_client, cache_size=8, response_mode="delta")
        assert len(more["rows"]) == len(more["images"]) == 4
        assert not set(more["rows"]) & set(again["rows"])
        assert more["total_cached"] == 8 and more["batch_elapsed"] >= 0

        # Asked for less than it holds, the server has nothing to add.
        fewer = _thumbnails(subset_client, cache_size=2, response_mode="delta")
        _check(fewer, rows=[], images=[], total_cached=8)

        # Another restriction is another list; the same restriction extends its own,
        # until it has no particle left to add.
        of_two = _thumbnails(subset_client, cache_size=1, initial_rows=[0, 1])
        both = _thumbnails(subset_client, cache_size=2, initial_rows=[0, 1])
        assert both["rows"][:1] == of_two["rows"] and sorted(both["rows"]) == [0, 1]
        no_third = _thumbnails(subset_client, cache_size=3, initial_rows=[0, 1])
        assert no_third["rows"] == both["rows"]
        no_third = _thumbnails(
            subset_client, cache_size=3, initial_rows=[0, 1], response_mode="delta"
        )
        _check(no_third, rows=[], total_cached=2)
        assert len(PRELOAD_CACHE) == 2

        dropped = subset_client.post(
            "/api/preload_images", json={"invalidate_cache": True}
        )
        assert dropped.get_json() == {"ok": True, "cleared": 2}
        assert PRELOAD_CACHE == {}
        rebuilt = _thumbnails(subset_client, cache_size=3, response_mode="delta")
        assert len(rebuilt["images"]) == rebuilt["total_cached"] == 3

        # Choosing an epoch (this run has one to choose) drops the thumbnails too.
        epoch = max(list_z_epochs(subset_run.workdir))
        chosen = subset_client.post("/api/set_epoch", json={"epoch": epoch})
        assert chosen.status_code == 200 and PRELOAD_CACHE == {}

    def test_a_cache_is_grown_from_the_rows_the_page_holds(
        self, subset_client, subset_run
    ):
        """The page holds one cache across axes and reloads; the server one list per
        pair of axes. Told what the page holds, the server adds only what it lacks,
        first from images it has already made."""
        made = _thumbnails(subset_client, cache_size=12)["rows"]
        held = made[:5]  # a page reloaded since, which has had five of them
        topped = _thumbnails(
            subset_client, cache_size=9, response_mode="delta", have_rows=held
        )
        assert topped["rows"] == made[5:9] and topped["total_cached"] == 9
        assert [_hand_image_in(image) for image in topped["images"]] == (
            subset_run.image[topped["rows"]].tolist()
        )

        # Other axes: a new list there, which leaves out what the page holds.
        held = made[:9]
        other_axes = _thumbnails(
            subset_client,
            x="UMAP2",
            y="UMAP1",
            cache_size=14,
            response_mode="delta",
            have_rows=held,
        )
        assert len(set(other_axes["rows"])) == len(other_axes["images"]) == 5
        assert not set(other_axes["rows"]) & set(held)
        assert other_axes["total_cached"] == 14

        enough = _thumbnails(
            subset_client, cache_size=9, response_mode="delta", have_rows=held
        )
        _check(enough, rows=[], images=[], total_cached=9)


class TestPreviewMontageReplies:
    """``/api/preview_montage``: one picture of up to 25 particles."""

    def test_the_montage_is_a_png_of_the_rows_asked_for_up_to_25(self, subset_client):
        from PIL import Image

        def picture(rows: range) -> tuple:
            reply = subset_client.get(
                "/api/preview_montage", query_string={"rows": ",".join(map(str, rows))}
            )
            assert reply.mimetype == "image/png"
            return Image.open(io.BytesIO(reply.data)).size

        hint, four, most, more = (picture(range(n)) for n in (0, 4, 25, 30))
        assert len({hint, four, most}) == 3
        assert more == most

    def test_rows_that_are_no_numbers_are_refused(self, subset_client):
        reply = subset_client.get("/api/preview_montage?rows=one,two")
        assert (reply.status_code, reply.get_json()) == (
            400,
            {"error": "rows must be integers"},
        )


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="StandInDashboard reads /proc")
class TestARunTrainedInAProjectFolder:
    """A run trained in the folder of a RELION or cryoSPARC project without
    ``--datadir``: its .star or .cs file names the particle stack from the project
    folder, where cryoDRGN finds it as the folder it runs in, and a configuration edited
    by hand may name its files, or the datadir of its stack, from there too. ``cryodrgn
    dashboard`` is started there, and works in the root of the file system.
    """

    @pytest.mark.parametrize("how", PROJECT_RUNS)
    def test_the_dashboard_started_there_loads_it_and_shows_its_particles(
        self, dashboard_workdir, tmp_path, how
    ):
        """Without CTF parameters, loading the run counts the particles in its stack.
        A tilt series shows the lowest-dose image of each particle.
        """
        project = tmp_path / "project"
        run = _trained_in_a_project(dashboard_workdir, project, how)
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        with StandInDashboard(
            run.workdir, gpus=0, tmp_dir=str(tmp), cwd=str(project)
        ) as dashboard:
            page, _ = dashboard.answering().ask("/explorer")
            status, reply = dashboard.ask(
                "/api/preload_images", {"x": "UMAP1", "y": "UMAP2", "cache_size": 20}
            )
        rows = reply["rows"] if status == 200 else []
        images = reply["images"] if status == 200 else []
        their_images = [int(np.ravel(run.image[row])[0]) for row in rows]

        assert {
            "explorer": page,
            "thumbnails": (status, len(rows)),
            "they show": [_hand_image_in(image) for image in images],
        } == {"explorer": 200, "thumbnails": (200, 20), "they show": their_images}

    def test_thumbnails_made_without_the_runs_images_look_for_its_stack_there_too(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        """``encode_particle_batch`` opens the run's stacks itself when it is not given
        the run's images, and then looks for them from the folder the dashboard was
        started in too, as the run's images do.
        """
        project = tmp_path / "project"
        _trained_in_a_project(dashboard_workdir, project, "a .star file")
        star = str(project / PROJECT_FILES[".star"][1])
        monkeypatch.chdir(tmp_path)  # it works in another folder
        images = encode_particle_batch(star, "", [7, 3], 96, start_folder=str(project))

        assert [_hand_image_in(image) for image in images] == [7, 3]

    def test_two_dashboards_of_one_process_each_look_from_their_own_start_folder(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        """A program makes two dashboards of the run (``create_app``): one in another
        folder, which holds another stack under the name the run's .star file gives,
        and one in the project folder; then it works in a third folder. The first shows
        its thumbnails first, of the other folder's stack; those of the second still
        come from the stack of the project folder. The first's page then clears its
        images: the server keeps the second's, which its page holds.
        """
        from cryodrgn.mrcfile import parse_mrc, write_mrc

        project, elsewhere = tmp_path / "project", tmp_path / "elsewhere"
        away = tmp_path / "away"  # the folder it works in
        run = _trained_in_a_project(dashboard_workdir, project, "a .star file")
        stack = elsewhere / PROJECT_FILES[".star"][0]
        stack.parent.mkdir(parents=True)
        images, header = parse_mrc(HAND_STACK)
        write_mrc(str(stack), np.ascontiguousarray(images[::-1]), header=header)
        away.mkdir()
        monkeypatch.chdir(elsewhere)
        first = dash_app.create_app(workdir=run.workdir).test_client()
        monkeypatch.chdir(project)
        second = dash_app.create_app(workdir=run.workdir).test_client()
        monkeypatch.chdir(away)
        shown, expected = {}, {}
        for name, client, image_of in (
            ("the first's", first, lambda image: len(images) - 1 - image),
            ("the second's", second, lambda image: image),
        ):
            reply = client.post(
                "/api/preload_images",
                json={"x": "UMAP1", "y": "UMAP2", "cache_size": 20},
            )
            thumbnails = reply.get_json() if reply.status_code == 200 else {}
            rows = thumbnails.get("rows", [])
            shown[name] = (
                reply.status_code,
                len(rows),
                [_hand_image_in(image) for image in thumbnails.get("images", [])],
            )
            expected[name] = (200, 20, [image_of(int(run.image[row])) for row in rows])
        cleared = first.post("/api/preload_images", json={"invalidate_cache": True})
        kept = _thumbnails(second, cache_size=20, response_mode="delta")
        shown["once the first's are cleared"] = (
            cleared.get_json(),
            kept["rows"],
            kept["total_cached"],
        )
        expected["once the first's are cleared"] = ({"ok": True, "cleared": 1}, [], 20)

        assert shown == expected

    def test_its_volumes_are_made_at_the_pixel_size_of_the_ctf_parameters_it_names(
        self, dashboard_workdir, tmp_path
    ):
        """A run of which analyze kept no volume is decoded with analyze's defaults:
        the pixel size of its CTF parameters, which its configuration names from the
        project folder. The trajectory creator gives it in the command that makes the
        volumes of PC1 again: before a decode, as it reads it from the run; once a
        decode has worked out the options that decodes follow, as the decode did.
        """
        project = tmp_path / "project"
        run = _without_volumes_of_analyzes(dashboard_workdir, project)
        tmp = tmp_path / "tmp"
        tmp.mkdir()
        with StandInDashboard(
            run.workdir, gpus=1, tmp_dir=str(tmp), cwd=str(project)
        ) as dashboard:
            before = _restore_options(*dashboard.answering().ask(ANALYZE_VOLUMES))
            decoded, _ = dashboard.ask("/api/volume_viewer/decode", {"row": 3})
            after = _restore_options(*dashboard.ask(ANALYZE_VOLUMES))

        # The particles' 30 pixels of 1 Å in the CTF parameters, in a box of 64.
        apix = ["--Apix", "0.46875"]
        assert (before, decoded, after) == (apix, 200, apix)

    def test_two_dashboards_of_one_process_decode_at_their_own_folders_pixel_size(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        """The run of which analyze kept no volume, as above. A program makes two
        dashboards of it (``create_app``): one in another folder, whose CTF parameters
        under the name the configuration gives have twice the pixel size, and one in
        the project folder; then it works in a third folder. Each decodes, the first
        first: each makes its volumes at the pixel size of its own folder's CTF
        parameters, as the command that makes the volumes of PC1 again says.
        """
        project, elsewhere = tmp_path / "project", tmp_path / "elsewhere"
        away = tmp_path / "away"  # the folder it works in
        run = _without_volumes_of_analyzes(dashboard_workdir, project)
        for name in ("poses.pkl", PROJECT_FILES[".star"][1]):  # what else it names
            (elsewhere / name).parent.mkdir(parents=True, exist_ok=True)
            os.symlink(os.path.realpath(project / name), elsewhere / name)
        ctf = _pickled(project / "ctf.pkl").copy()
        ctf[:, 1] *= 2  # the pixel size of the particles
        _pickle_to(elsewhere / "ctf.pkl", ctf)
        away.mkdir()
        monkeypatch.chdir(project)  # where the stand-in GPU loads the run from
        with stand_in_gpu(run.workdir):
            clients = {}
            for name, folder in (("the first", elsewhere), ("the second", project)):
                monkeypatch.chdir(folder)
                clients[name] = dash_app.create_app(workdir=run.workdir).test_client()
            monkeypatch.chdir(away)
            made = {}
            try:
                for name, client in clients.items():
                    reply = client.post("/api/volume_viewer/decode", json={"row": 3})
                    offered = client.get(ANALYZE_VOLUMES)
                    made[name] = (
                        reply.status_code,
                        _restore_options(offered.status_code, offered.get_json()),
                    )
            finally:  # the workers of the stand-in GPU
                decode_workers.stop()

        assert made == {
            "the first": (200, ["--Apix", "0.9375"]),
            "the second": (200, ["--Apix", "0.46875"]),
        }

    def test_its_volumes_follow_its_ctf_parameters_written_again_while_it_runs(
        self, dashboard_workdir, tmp_path, monkeypatch
    ):
        """The run of which analyze kept no volume, as above. Its CTF parameters, a file
        of the project's own, are written again in place while the dashboard runs, with
        twice the pixel size (``cryodrgn parse_ctf_star`` run again): the file keeps its
        path and its size, and the next decode makes its volume at the new pixel size,
        as the command that makes the volumes of PC1 again says.
        """
        project = tmp_path / "project"
        run = _without_volumes_of_analyzes(dashboard_workdir, project)
        ctf = _pickled(project / "ctf.pkl").copy()
        # A file of the project's own, not the link to the fixture's: pickled as it is
        # written again below, at the same size.
        os.unlink(project / "ctf.pkl")
        _pickle_to(project / "ctf.pkl", ctf)
        ctf[:, 1] *= 2  # the pixel size of the particles
        monkeypatch.chdir(project)  # where the stand-in GPU loads the run from
        with stand_in_gpu(run.workdir):
            client = dash_app.create_app(workdir=run.workdir).test_client()
            made = []
            try:
                for written_again in (False, True):
                    if written_again:  # in place: only the file's time changes
                        size = os.path.getsize(project / "ctf.pkl")
                        _pickle_to(project / "ctf.pkl", ctf)
                        assert os.path.getsize(project / "ctf.pkl") == size

                    reply = client.post("/api/volume_viewer/decode", json={"row": 3})
                    offered = client.get(ANALYZE_VOLUMES)
                    made.append(
                        (
                            reply.status_code,
                            _restore_options(offered.status_code, offered.get_json()),
                        )
                    )
            finally:  # the workers of the stand-in GPU
                decode_workers.stop()

        assert made == [(200, ["--Apix", "0.46875"]), (200, ["--Apix", "0.9375"])]


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "columns, order",
    [
        # The first usable column decides: accumulated dose, then pre-exposure, both
        # smallest first; then the CTF scale factor, largest first (cryoDRGN's tilt 0).
        (
            {"accumulated_dose": [4.0, 0.5, 2.0], "ctf_scale": [0.9, 0.1, 0.4]},
            [11, 12, 10],
        ),
        ({"pre_exposure": [9.0, 0.0, 3.0]}, [11, 12, 10]),
        ({"ctf_scale": [0.2, 0.9, 0.5]}, [11, 12, 10]),
        (
            {"accumulated_dose": [np.nan, 1.0, 0.0], "ctf_scale": [0.2, 0.9, 0.5]},
            [11, 12, 10],
        ),
        # No usable column: the star file's own order.
        ({"ctf_scale": [0.2, np.nan, 0.9]}, [10, 11, 12]),
        ({}, [10, 11, 12]),
    ],
)
def test_tilt_images_are_ordered_from_the_lowest_dose(columns, order) -> None:
    """The montage's default image is the lowest-dose tilt of each particle; the arrows
    of its grid step to the later ones."""
    columns = {name: np.array(values) for name, values in columns.items()}
    ordered = lowest_dose_order(np.array([10, 11, 12]), **columns)
    assert ordered.tolist() == order


@pytest.mark.parametrize(
    "star, options, groups",
    [
        # star rows as (particle, accumulated dose, CTF scale factor)
        (
            [
                ("p0", 3, 0.2),
                ("p0", 0, 0.1),
                ("p1", 2, 0.9),
                ("p1", 0, 0.2),
                ("p0", 1, 0.8),
            ],
            {"n_particles": 2},
            [[1, 4, 0], [3, 2]],
        ),
        # An index filter drops tilt images, and the particles left with none.
        (
            [("p0", 3, 0.2), ("p0", 0, 0.1), ("p1", 2, 0.9), ("p1", 0, 0.2)],
            {"n_particles": 2, "keep_tilt_indices": np.array([0, 3])},
            [[0], [3]],
        ),
        (
            [("p0", 3, 0.2), ("p0", 0, 0.1), ("p1", 2, 0.9), ("p1", 0, 0.2)],
            {"keep_tilt_indices": slice(2)},
            [[1, 0]],
        ),
        # A particle count that does not fit refuses the map: no image rather than
        # that of another particle.
        ([("p0", 0, 1.0), ("p0", 1, 0.5)], {"n_particles": 4}, None),
        ([("p0", 0, 1.0), ("p0", 1, 0.5)], {"keep_tilt_indices": np.array([7])}, None),
    ],
)
def test_the_tilt_images_of_each_particle_are_read_from_the_star_file(
    tmp_path, star, options, groups
) -> None:
    path = _write_star(
        tmp_path / "particles.star",
        [
            {
                "GroupName": name,
                "AccumulatedDose": dose,
                "CtfScalefactor": scale,
                "ImageName": f"{i + 1}@tilts.mrcs",
            }
            for i, (name, dose, scale) in enumerate(star)
        ],
    )
    built = build_tilt_by_particle(path, **options)
    assert (built and [group.tolist() for group in built]) == groups


@pytest.mark.parametrize("particles", ["particles.mrcs", "particles.txt", ""])
def test_a_stack_that_is_no_star_file_has_no_tilt_map(tmp_path, particles) -> None:
    path = str(tmp_path / particles) if particles else ""
    assert build_tilt_by_particle(path, n_particles=1) is None


@pytest.mark.parametrize(
    "plotted, first_cache",
    [
        (0, 1),
        (5, 1),
        (100, 1),
        (1000, 10),
        (10_000, 100),
        (49_999, 1000),
        (200_000, 10_000),
    ],
)
def test_the_first_cache_offered_is_the_power_of_ten_within_5_percent_of_the_plot(
    plotted, first_cache
) -> None:
    """The size the explorer's cache field opens with (and the fixture's 100 particles
    can only show its smallest value)."""
    assert explorer_initial_preload_image_limit(plotted) == first_cache


@pytest.mark.parametrize(
    "cells, want, picked",
    [
        # Points by falling outlier score: one near the first corner, that corner, the
        # other three. With 2 x 2 cells the first corner shares a cell and waits;
        (2, 4, [4, 3, 1, 2]),
        # it is taken once every cell has given a point;
        (2, 5, [4, 3, 1, 2, 0]),
        # and with finer cells it has one of its own, and its turn by score.
        (4, 4, [4, 0, 3, 1]),
    ],
)
def test_outlying_thumbnails_are_spread_one_per_part_of_the_plot_first(
    cells, want, picked
) -> None:
    """Half of a cache is drawn at random and half from the outliers of the plot, at
    most one per grid cell while cells are left: they do not pile up in one corner."""
    corners_and_one_more = np.array([[0, 0], [1, 0], [0, 1], [1, 1], [0.4, 0.4]])
    by_score = np.array([4, 0, 3, 1, 2])
    assert (
        _grid_spaced_outlier_pick(
            corners_and_one_more, by_score, want=want, exclude=set(), n_bins=cells
        )
        == picked
    )
