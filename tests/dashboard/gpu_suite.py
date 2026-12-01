"""A manually run test of the dashboard to be run on a machine with GPUs.

This is designed to be a smaller testing suite of the dashboard on a machine where
there are one or more actual GPUs available, as opposed to the primary CI test suite's
CPU-only testing.

The dashboard on real GPUs: a small suite run by hand on a machine with one or more
CUDA GPUs, never by CI (which collects only ``test_*.py`` files).

    python tests/dashboard/gpu_suite.py [pytest options]

CI (continuous integration) testing is meant to be run automatically when triggered by
e.g. a push to GitHub and is run on machines with no GPUs.
CI dashboard tests decode with a stand-in for ``cryodrgn eval_vol``
(``stand_ins.stand_in_gpu``, on one stand-in GPU or two) on runs whose GPU check is
patched, so what runs only on a machine with GPUs never runs there: the pages a run is
offered because there is a GPU, ``eval_vol`` on a GPU, a decode shared out between real
GPUs, and the 3-D scenes Chromium draws with WebGL on a GPU.

This suite runs all of that on the machine's GPUs with the tests' own fixture
run, servers, fake ChimeraX, browser, page drivers and problems
guard; only ChimeraX is replaced, but in a tier of its own.

- Journeys: Chromium draws with WebGL on a GPU; the trajectory creator decodes the ten
  volumes of a PC1 traversal shared out between the GPUs, says on how many while it
  works, shows each volume in its slot in the ChimeraX viewer and in the 3-D viewer
  (each slot its own picture); the particle explorer decodes the particles of its image
  grid; a DRGN-AI run of a box of 160 is drawn in the 3-D viewer, averaged to 128.
- Server replies: a machine with a GPU is offered the pages that decode; the k-means
  centres and a path through them, decoded as on machines with one GPU, two and all of
  this one's, are the volumes ``cryodrgn analyze`` made of the same points (their files
  too: pixel size, box and origin) and those of one GPU, each in its place, and each GPU
  decodes a share; two paths decoded at once; GPU memory after five decodes in the
  server; a ``cryodrgn abinit`` (DRGN-AI) run decoded as ``eval_vol``, the CPU and
  analyze decode it; and, recorded as a known defect, the decode workers that a render
  between two decodes ends.
- The tests of the other files that need WebGL (CI's ``-m webgl``, the journeys that
  skip without it, and those that pass in CI only as WebGL never starts there), in
  Chromium started on the GPU.
- The real ChimeraX (``gpu_suite_chimerax.py``), where ChimeraX and Xvfb run.

On a machine with GPUs no test may skip (but those that need two, on a machine with
one): the script fails when one does.

The script prints what makes one run differ from another (the machine, the checkout,
what else runs on the GPUs, the CPUs this user may use, versions), and after the tests
what they recorded (times, memory, which GPU each worker held, Chromium's renderer). It
keeps that in ``reports/`` beside the fixture runs and says what changed since the last
run on the same host and number of GPUs. Times never fail a run.

The script trains the fixture run the first time on as many GPUs as pytest-xdist's
``-n`` starts workers, on one without ``-n``, and stops when the machine has fewer (CI
trains it on the CPU). It is kept in ``$CRYODRGN_DASHBOARD_TEST_OUTDIR/gpus<N>``, by
default ``$TMPDIR/cryodrgn_gpu_suite/gpus<N>``. The script starts Chromium on the GPU
(``CRYODRGN_TEST_BROWSER_ARGS``, unless it is set). ``CUDA_VISIBLE_DEVICES=0`` checks a
machine with one GPU, ``-k gpu_suite`` runs only the tests of this file (``-k`` narrows
the run; a test's node id would add to it), and ``-m "not browser"`` only its server
replies. ``--no-chimerax`` leaves the real ChimeraX out, ``--chimerax`` makes a machine
without it an error.
"""

import gc
import json
import os
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
import warnings
from contextlib import contextmanager
from pathlib import Path

if str(Path(__file__).resolve().parents[2]) not in sys.path:
    # When this file runs as a script, this checkout has to come first on sys.path, as
    # pytest's ``pythonpath`` setting puts it: else the installed cryodrgn is imported.
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pytest
import torch

import cryodrgn
from cryodrgn import analysis
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import particle_explorer, routes_analysis
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import (
    discover_analyze_volume_catalog,
    discover_analyze_volume_markers,
)
from cryodrgn.mrcfile import MRCHeader, parse_mrc

from tests.dashboard.conftest import (
    BROWSER_ARGS_ENV,
    BROWSER_ON_A_GPU_ENV,
    DASHBOARD_ANALYZE_EPOCH,
    DASHBOARD_FIXTURE_GPUS_ENV,
    _DASHBOARD_FIXTURE_SUBDIR,
    _dashboard_is_usable_workdir,
    dashboard_devices,
    dashboard_fixture_run,
    dashboard_live_server,
    dashboard_trained_on,
    dashboard_webgl_report,
    torch_cuda_reports_available_but_broken,
)
from tests.dashboard.interface_pages.explorer import ExplorerPage
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import (
    RENDER_ENDS_DECODE_WORKERS,
    THREAD_VARIABLES,
    _stop_joblib_workers,
    catalog_identity,
    fake_chimerax,
    read_render,
)
from tests.dashboard.trajectory_page_support import linked_run
from tests.dashboard.trajectory_support import ask
from tests.dashboard.volumes_support import ANALYZE, TRAJECTORY, drgnai_run, shown

pytestmark = pytest.mark.dashboard

ROOT = str(Path(__file__).resolve().parents[2])
GPUS = torch.cuda.device_count() if torch.cuda.is_available() else 0

# One GPU, two and all of this machine's: the code paths of machines with that many.
COUNTS = sorted({1, 2, GPUS} & set(range(1, GPUS + 1)))
GPU_BROWSER_ARGS = (
    "--use-angle=vulkan --enable-features=Vulkan --ignore-gpu-blocklist --enable-gpu"
)

# A first decode on several GPUs starts joblib's workers, which import torch and
# cryodrgn and start CUDA: on a busy machine, longer than the page drivers' 30 s.
TIMEOUT_MS = 180_000

# How far a GPU's decode may be from the volume analyze made of the same point, as a
# fraction of that volume's largest value (1.5e-7 on two H100s, measured when analyze
# still made its volumes on the CPU; it now makes them on the GPUs).
ANALYZE_RTOL = 1e-5
OUTDIR_ENV = "CRYODRGN_DASHBOARD_TEST_OUTDIR"
TWO_GPUS = "needs two GPUs or more"

# The pixel size analyze is told for the DRGN-AI run's volumes (``--Apix``).
DRGNAI_APIX = 1.7

# A ``cryodrgn abinit`` (DRGN-AI) decoder as on a machine with GPUs: three residual
# layers, so that its fused matrix products run several times.
DRGNAI = {
    "resolution": 33,
    "n_layers": 3,
    "hidden_dim": 64,
    "pe_type": "gaussian",
    "pe_dim": 8,
    "feat_sigma": 0.5,
    "domain": "hartley",
}


# The tests of the other files that need WebGL: CI's ``-m webgl`` (but the check of
# headless WebGL, which ``test_chromium_draws_the_pages_with_webgl_on_a_gpu`` makes on a
# page), the journeys that skip in a browser that cannot draw a scene (the 3-D viewer's
# skip even when ``CRYODRGN_REQUIRE_WEBGL`` is set), and those that pass in CI only as
# WebGL never starts there: the census of the pages with 3-D plots (it excuses what lies
# under Plotly's "WebGL is not supported" box), and the 3-D viewer chosen while volumes
# load. A test renamed in its file is renamed here too (pytest stops with "not found"),
# and a new journey that needs WebGL is added here. Here they run on a run trained on
# GPUs, not on CI's CPU-trained run: none may depend on particulars of that run.
WEBGL_TIER = (
    "test_dashboard_core.py::TestDashboardPagesKeepWebgl",
    "test_dashboard_landscape_volpca.py::TestVolumeLandscapePlot::"
    "test_double_clicks_and_a_lasso_choose_volumes",
    "test_dashboard_landscape_volpca.py::TestVolumeLandscapePlot::"
    "test_a_colour_change_leaves_each_point_its_volume",
    "test_dashboard_landscape_volpca.py::TestVolumeAnimationPanel::"
    "test_a_preview_names_a_volume_by_the_letter_it_has_on_the_plot",
    "test_dashboard_scatter3d.py::TestLatent3dView::"
    "test_a_turned_scene_stays_turned_through_every_redraw",
    "test_dashboard_scatter3d.py::TestLatent3dView::"
    "test_a_scene_turned_as_soon_as_it_appears_stays_turned",
    "test_dashboard_scatter3d.py::TestLandscape3dVolumes::"
    "test_double_clicking_particles_adds_their_nearest_volumes",
    "test_dashboard_scatter3d.py::TestLandscape3dVolumes::"
    "test_a_second_double_click_takes_the_volume_out_again",
    "test_dashboard_scatter3d.py::TestLandscape3dView::"
    "test_the_scene_shows_all_its_data_on_every_visit",
    "test_dashboard_scatter3d.py::TestPlotAnimations::"
    "test_an_orbit_animation_is_captured_assembled_and_saved",
    "test_dashboard_particle_explorer.py::TestExplorerSelection::"
    "test_a_box_dragged_with_the_mouse_selects_the_particles_under_it",
    "test_dashboard_trajectory_viewers.py::TestTheInteractiveViewers::"
    "test_the_3d_viewer",
    "test_dashboard_trajectory_viewers.py::TestTheInteractiveViewers::"
    "test_reset_view_undoes_an_orbit_of_the_3d_viewer",
    "test_dashboard_trajectory_viewers.py::TestTheInteractiveViewers::"
    "test_back_from_a_chimerax_viewer_without_images_the_volume_is_as_it_was_left",
    *(
        "test_dashboard_controls.py::TestEveryPageAsTheBrowserShowsIt::"
        f"test_a_pointer_reaches_each_control[{page}]"
        for page in ("/latent-3d", "/explorer", "/trajectory")
    ),
    *(
        "test_dashboard_trajectory_viewers.py::TestThePanelShowsTheChosenViewer::"
        + test
        for test in (
            "test_the_3d_viewer_chosen_while_an_end_volume_loads_stays",
            "test_the_3d_viewer_chosen_while_decoded_volumes_load_shows_them",
            "test_the_3d_viewer_chosen_while_catalog_volumes_load_stays",
            "test_the_3d_viewer_chosen_while_catalog_volumes_fail_stays",
            "test_a_viewer_chosen_during_decode_and_render_stays[typed-vtk]",
            "test_a_viewer_chosen_during_decode_and_render_stays[rendered-vtk]",
        )
    ),
)

# Expected failures of the software renderer only: on a GPU they pass.
PASS_ON_A_GPU = ("tests/dashboard/test_dashboard_core.py::TestDashboardPagesKeepWebgl",)

if not GPUS and __name__ != "__main__":
    pytest.skip("the dashboard's GPU suite needs a CUDA GPU", allow_module_level=True)


# ---------------------------------------------------------------------------
# The run, what analyze made of it, and a server with the fake ChimeraX
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def run(dashboard_workdir, tmp_path_factory) -> str:
    """The fixture run as a folder of links, without the volume files of its PC1
    traversal: the trajectory creator decodes those ten points.
    """
    return linked_run(
        dashboard_workdir,
        tmp_path_factory.mktemp("gpu_suite") / "run",
        DASHBOARD_ANALYZE_EPOCH,
        pc1_volumes=False,
    )


@pytest.fixture(scope="module")
def exp(run):
    """The run as the dashboard loads it."""
    return load_experiment(run)


@pytest.fixture(scope="module")
def analysed(dashboard_experiment) -> dict:
    """The volumes ``cryodrgn analyze`` made of the fixture run, by catalog id
    (``kmeans:0``, ``pc1:0``, ...): points decoded once already, elsewhere.
    """
    catalog = discover_analyze_volume_catalog(dashboard_experiment)

    return {entry["id"]: volume_of(entry["path"]) for entry in catalog}


@pytest.fixture(scope="module")
def analysed_files(dashboard_experiment) -> dict:
    """The files of ``analysed``, by catalog id."""
    catalog = discover_analyze_volume_catalog(dashboard_experiment)

    return {entry["id"]: entry["path"] for entry in catalog}


@pytest.fixture(scope="module")
def centres(exp) -> tuple:
    """The plot rows of the particles at the k-means centres, and the catalog ids of
    their volumes, in the order of the volumes.
    """
    markers = sorted(
        (m for m in discover_analyze_volume_markers(exp) if m["kind"] == "kmeans"),
        key=lambda marker: int(marker["vol_id"].split(":")[1]),
    )

    return [int(m["plot_row"]) for m in markers], [m["vol_id"] for m in markers]


@pytest.fixture(scope="module")
def chimerax(exp):
    """The fake ChimeraX, there before any app is made: an app looks for ChimeraX when
    it is created. What it draws says which volume it was given.
    """
    with fake_chimerax(int(exp.z.shape[1])) as fake:
        yield fake


@pytest.fixture(scope="module")
def live_url(run, chimerax):
    with dashboard_live_server(run) as url:
        yield url


@pytest.fixture
def client(run, chimerax):
    with dash_app.create_app(workdir=run).test_client() as flask_client:
        yield flask_client


@pytest.fixture(scope="module")
def one_gpu_path(run, chimerax, centres) -> list:
    """The volumes of the path through the k-means centres, ``through(rows)``, as one
    GPU decodes them.
    """
    app = dash_app.create_app(workdir=run)
    with app.test_client() as flask_client, decoding_on(1):
        reply = ask(flask_client, "trajectory_volumes", **through(centres[0]))

    return [volume_of(path) for path in decoded_files(reply)]


@pytest.fixture(scope="module")
def drgnai(dashboard_workdir, exp, tmp_path_factory) -> str:
    """The fixture run as a ``cryodrgn abinit`` (DRGN-AI) run as one is on a machine
    with GPUs: a decoder of ``DRGNAI``, saved from the first GPU, no
    ``dataset_args.norm`` (abinit writes none), and k-means volumes made with it as
    analyze makes them when told ``--invert --Apix 1.7``: decodes follow both, which
    analyze's defaults would not give.
    """
    params = dict(DRGNAI, z_dim=int(exp.z.shape[1]))
    folder = tmp_path_factory.mktemp("gpu_suite_drgnai") / "run"

    return drgnai_run(
        dashboard_workdir,
        str(folder),
        params=params,
        norm=False,
        device="cuda:0",
        analyze_volumes=True,
        invert=True,
        apix=DRGNAI_APIX,
    )


@pytest.fixture(scope="module")
def drgnai_one_gpu(drgnai, chimerax, centres) -> list:
    """The volumes of ``through(rows)`` of the DRGN-AI run, as one GPU decodes them."""
    app = dash_app.create_app(workdir=drgnai)
    with app.test_client() as flask_client, decoding_on(1):
        reply = ask(flask_client, "trajectory_volumes", **through(centres[0]))

    return [volume_of(path) for path in decoded_files(reply)]


@pytest.fixture(scope="module")
def big_drgnai(dashboard_workdir, exp, tmp_path_factory) -> str:
    """A DRGN-AI run of a box of 160: larger than the 3-D viewer's 128."""
    params = dict(DRGNAI, resolution=161, z_dim=int(exp.z.shape[1]))
    folder = tmp_path_factory.mktemp("gpu_suite_160") / "run"

    return drgnai_run(
        dashboard_workdir,
        str(folder),
        params=params,
        norm=False,
        device="cuda:0",
        analyze_volumes=True,
    )


# ---------------------------------------------------------------------------
# Helpers: how many GPUs the dashboard decodes on, and what it decoded
# ---------------------------------------------------------------------------


def volume_of(path: str) -> np.ndarray:
    return np.asarray(parse_mrc(path)[0])


def header_of(path: str) -> tuple:
    """What a volume's header says of it: its pixel size, box and origin."""
    header = MRCHeader.parse(path)

    return header.apix, int(header.fields["nx"]), tuple(header.origin)


@contextmanager
def options_worked_out_here(caplog):
    """The options the decodes follow are worked out afresh, from a decode of one of
    analyze's points on the first GPU (not taken from an earlier test): yields the
    lines of the log that say how it went.
    """
    said = []
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(particle_explorer, "_OPTIONS_OF_RUNS", {})
        with caplog.at_level("INFO", logger=particle_explorer.__name__):
            yield said
            said += [
                (r.levelname, r.getMessage())
                for r in caplog.records
                if r.name == particle_explorer.__name__
            ]


def followed(said: list) -> bool:
    """Whether the log says that the options were worked out, and nothing worse."""
    return any("follow analyze's" in m for _, m in said) and not any(
        level != "INFO" for level, _ in said
    )


@contextmanager
def few_threads(count: int = 4):
    """At most ``count`` of torch's threads on the CPU: with one for each CPU of a busy
    machine, a small decode takes a hundred times longer.
    """
    before = torch.get_num_threads()
    torch.set_num_threads(min(before, count))
    try:
        yield
    finally:
        torch.set_num_threads(before)


def on_the_cpu(run: str, points) -> list:
    """What a DRGN-AI run's decoder makes of ``points`` on the CPU, without the
    dashboard (``models_ai.eval_volume_method``, the code of analyze's volumes of such a
    run).
    """
    from cryodrgn import models_ai
    from cryodrgn.lattice import Lattice

    epoch = load_experiment(run).epoch
    checkpoint = torch.load(
        os.path.join(run, f"weights.{epoch}.pkl"),
        map_location="cpu",
        weights_only=False,
    )
    params = checkpoint["hypervolume_params"]
    decoder = models_ai.HyperVolume(**params)
    decoder.load_state_dict(checkpoint["hypervolume_state_dict"])
    decoder.eval()
    lattice = Lattice(params["resolution"], extent=0.5, device="cpu")
    with few_threads(), torch.no_grad():
        return [
            models_ai.eval_volume_method(
                decoder,
                lattice,
                params["z_dim"],
                (0.0, 2.0),
                zval=np.asarray(z, dtype=np.float32),
                radius=checkpoint["output_mask_radius"],
            )
            .cpu()
            .numpy()
            for z in points
        ]


def decoded_files(reply: dict) -> list:
    """The volume files of a reply's ``volume_cache_id``, in the order of its points."""
    return particle_explorer._mrc_cache.entries[reply["volume_cache_id"]]["vol_files"]


def as_analyze_made(volumes: list, made: list) -> list:
    """For each volume, whether it is the one analyze made of its point (float32 sums
    on another device, or in another order, end a few ulps apart).
    """
    return [
        float(np.abs(v - m).max()) <= ANALYZE_RTOL * float(np.abs(m).max())
        for v, m in zip(volumes, made)
    ]


def as_one_gpu_decoded(volumes: list, decoded: list) -> list:
    """For each volume, whether it is the one decoded on one GPU: the same bit for bit
    on GPUs of one model, as close as two devices' float32 sums get on a mix.
    """
    if len({torch.cuda.get_device_name(i) for i in range(GPUS)}) == 1:
        return [np.array_equal(v, d) for v, d in zip(volumes, decoded)]

    return as_analyze_made(volumes, decoded)


def eval_vol(run: str, z: np.ndarray, folder: str) -> list:
    """What ``cryodrgn eval_vol`` makes of the latent vectors ``z`` on the first GPU,
    without the dashboard.
    """
    os.makedirs(folder)
    zfile = os.path.join(folder, "z.txt")
    np.savetxt(zfile, z)
    epoch = load_experiment(run).epoch
    analysis.gen_volumes(
        os.path.join(run, f"weights.{epoch}.pkl"),
        os.path.join(run, "config.yaml"),
        zfile,
        folder,
        device=0,
    )

    return [
        volume_of(os.path.join(folder, f"vol_{i:03d}.mrc"))
        for i in range(1, 1 + len(z))
    ]


def through(rows, *, n_points: int = 1, job: str = "gpu-suite") -> dict:
    """A path through the particles ``rows`` with ``n_points`` points between each two,
    decoded for the viewers as the page asks (Decode; the volumes stay on the server).
    """
    return {
        "anchor_indices": list(rows),
        "mode": "direct",
        "n_points": n_points,
        "x": "z0",
        "y": "z1",
        "render_backend": "vtk",
        "omit_volume_transfer": True,
        "decode_job_id": job,
    }


def _gpus_id(gpus: int) -> str:
    return f"{gpus} GPU" if gpus == 1 else f"{gpus} GPUs"


@contextmanager
def decoding_on(gpus: int):
    """The dashboard decodes as on a machine with ``gpus`` GPUs, on the first ``gpus``
    of this one. Both names of the count are pinned: ``routes_analysis`` imports it.
    """
    with pytest.MonkeyPatch.context() as mp:
        if gpus != GPUS:
            for module in (particle_explorer, routes_analysis):
                mp.setattr(module, "cuda_gpu_count_for_decode", lambda: gpus)

        yield


class Decodes:
    """The decodes the dashboard started meanwhile: ``shared`` has (volumes, GPUs) for
    each one it shared out between GPUs. A held decode waits at its start, its progress
    registered, until ``let_go()`` (never longer than a page waits).
    """

    def __init__(self, held: bool) -> None:
        self.shared = []
        self.go = threading.Event()

        if not held:
            self.go.set()

    def let_go(self) -> None:
        self.go.set()


@contextmanager
def watched_decodes(*, held: bool = False):
    """Watch the decodes the dashboard starts meanwhile; yields a ``Decodes``. Its two
    wrappers run in this process around the real functions: joblib's workers get only
    what the real code sends them.
    """
    decodes = Decodes(held)
    share_out = particle_explorer._decode_z_values_parallel_impl
    with_progress = particle_explorer._run_decode_with_mrc_progress

    def shared_out(exp, z_values, mrc_dir, n_gpus):
        decodes.shared.append((len(z_values), n_gpus))

        return share_out(exp, z_values, mrc_dir, n_gpus)

    def held_with_progress(*args, **kwargs):
        decodes.go.wait(TIMEOUT_MS / 1000)

        return with_progress(*args, **kwargs)

    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(particle_explorer, "_decode_z_values_parallel_impl", shared_out)
        mp.setattr(
            particle_explorer, "_run_decode_with_mrc_progress", held_with_progress
        )
        try:
            yield decodes
        finally:
            decodes.let_go()


def gpus_of_the_decode_workers() -> set:
    """The GPUs on which joblib's workers of this process hold memory."""
    return {gpu for gpus in gpus_by_decode_worker().values() for gpu in gpus}


def decode_worker_pids() -> list:
    """joblib's (loky's) worker processes of this process, running now."""
    return sorted(
        int(name)
        for name in os.listdir("/proc")
        if name.isdigit() and _is_a_decode_worker(int(name))
    )


def gpus_by_decode_worker() -> dict:
    """For each of joblib's workers of this process that holds GPU memory, the GPUs it
    holds it on, as nvidia-smi lists them (a worker keeps its GPU until it ends). It
    must list this process too, which holds a GPU of its own: in a container with PIDs
    of its own it lists none of them, and which GPU decoded what cannot be read here.
    """
    visible = {
        f"GPU-{torch.cuda.get_device_properties(i).uuid}": i for i in range(GPUS)
    }
    try:
        listed = subprocess.run(
            [
                "nvidia-smi",
                "--query-compute-apps=pid,gpu_uuid",
                "--format=csv,noheader",
            ],
            capture_output=True,
            text=True,
            check=True,
            timeout=60,
        ).stdout
    except FileNotFoundError:
        raise AssertionError("no nvidia-smi: which GPU decoded what cannot be read")

    held = {}
    for line in listed.splitlines():
        pid, uuid = (part.strip() for part in line.split(","))
        held.setdefault(int(pid), set()).add(uuid)

    if os.getpid() not in held:
        raise AssertionError(
            f"nvidia-smi lists no GPU memory of this process ({os.getpid()}): in a "
            "container it cannot see its processes, nor which GPU decoded what"
        )

    return {
        pid: {visible[uuid] for uuid in uuids if uuid in visible}
        for pid, uuids in held.items()
        if _is_a_decode_worker(pid)
    }


def gpu_memory_by_process() -> dict:
    """The GPU memory (MiB) of each process nvidia-smi lists, on this machine's GPUs."""
    listed = subprocess.run(
        [
            "nvidia-smi",
            "--query-compute-apps=pid,used_memory",
            "--format=csv,noheader,nounits",
        ],
        capture_output=True,
        text=True,
        timeout=60,
    ).stdout
    held = {}
    for line in listed.splitlines():
        pid, used = (part.strip() for part in line.split(","))
        held[int(pid)] = held.get(int(pid), 0) + int(used)

    return held


def _is_a_decode_worker(pid: int) -> bool:
    """A process of joblib's (loky's) that this process started."""
    try:
        with open(f"/proc/{pid}/stat") as stat:
            parent = int(stat.read().rsplit(")", 1)[1].split()[1])
        with open(f"/proc/{pid}/cmdline", "rb") as cmd:
            command = cmd.read()
    except OSError:
        return False

    return parent == os.getpid() and b"loky" in command


def _is_the_decode(response) -> bool:
    """The trajectory creator's Decode request: the only request to this route that
    sends ``omit_volume_transfer`` (its renders and cache reads do not).
    """
    return response.url.endswith(TRAJECTORY) and "omit_volume_transfer" in (
        response.request.post_data or ""
    )


# ---------------------------------------------------------------------------
# Journeys: the pages on a machine with GPUs
# ---------------------------------------------------------------------------


@pytest.fixture
def explorer(browser_page, live_url):
    browser_page.set_default_timeout(TIMEOUT_MS)
    page = ExplorerPage(browser_page, live_url, timeout_ms=TIMEOUT_MS)
    yield page.open()
    page.close()


@pytest.fixture
def traj(browser_page, live_url) -> TrajectoryPage:
    browser_page.set_default_timeout(TIMEOUT_MS)

    return TrajectoryPage(browser_page, live_url, timeout_ms=TIMEOUT_MS).open()


class TestPagesOnAMachineWithGpus:
    """A user on a machine with GPUs: the pages share their decodes out between the
    GPUs, and Chromium draws their 3-D scenes on one.
    """

    @pytest.mark.webgl
    def test_chromium_draws_the_pages_with_webgl_on_a_gpu(
        self, browser_page, live_url, record_property
    ):
        browser_page.goto(live_url + "/", wait_until="domcontentloaded")
        report = dashboard_webgl_report(browser_page)
        renderer = report.get("unmaskedRenderer") or ""
        record_property("Chromium draws with", renderer)
        models = sorted({torch.cuda.get_device_name(i) for i in range(GPUS)})
        on_a_gpu = any(model in renderer for model in models)
        if GPU_BROWSER_ARGS in os.environ.get(BROWSER_ARGS_ENV, ""):
            remedy = (
                "Chromium's Vulkan found no GPU here (is a Vulkan driver installed?)"
            )
        else:
            remedy = f"start the suite as a script, or set {BROWSER_ARGS_ENV}"

        assert (report["webgl2"], report["rasterised"], on_a_gpu) == (
            True,
            True,
            True,
        ), f"Chromium draws with {renderer!r}, not on {' or '.join(models)}: {remedy}"

    def test_the_pc1_traversal_decoded_on_the_gpus_shows_each_volume_in_its_slot(
        self, traj, analysed, analysed_files
    ):
        page = traj.page
        assert traj.state("decode", "error_line") == {
            "decode": "Decode and render 10 volumes",
            "error_line": "",
        }

        # While the volumes decode, the page says on how many GPUs.
        with watched_decodes(held=True) as decodes:
            with page.expect_response(_is_the_decode, timeout=TIMEOUT_MS) as decoding:
                with traj.overlapping():
                    traj.decode()
                traj.wait_state("/ with \\d+ GPU/.test(s.viewer_message)")
                working = traj.state("decode", "viewer_message")
                decodes.let_go()
        reply = decoding.value
        assert reply.status == 200, reply.text()
        assert working == {
            "decode": "Decoding and rendering…",
            "viewer_message": f"Decoding 10 volumes with {_gpus_id(GPUS)}, 0% complete",
        }
        assert decodes.shared == ([(10, GPUS)] if GPUS > 1 else [])

        # Then ChimeraX draws them: each slot shows its own point's volume, the one
        # analyze made of that point.
        traj.settle()
        assert traj.state(
            "decode", "ready", "showing", "viewer_message", "error_line", "busy"
        ) == {
            "decode": "Decode and render volumes",
            "ready": [True] * 10,
            "showing": "image",
            "viewer_message": "",
            "error_line": "",
            "busy": [],
        }
        files = decoded_files(reply.json())
        drawn = shown(traj.shown_volumes(read=read_render))
        assert drawn == [catalog_identity(path) for path in files]
        made = [analysed[f"pc1:{i}"] for i in range(10)]
        assert as_analyze_made([volume_of(path) for path in files], made) == [True] * 10
        # Their files are as analyze's: the same pixel size, box and origin.
        ids = [f"pc1:{i}" for i in range(10)]
        assert [header_of(p) for p in files] == [
            header_of(analysed_files[i]) for i in ids
        ]

        # The 3-D viewer draws them with WebGL, each slot its own volume: a picture of
        # each slot, then of three again, each nearest its own slot's first picture.
        traj.choose_viewer("vtk")
        assert traj.state("showing", "error_line") == {
            "showing": "3d",
            "error_line": "",
        }
        last = traj.viewer_picture()
        assert last.std() > 5, "the 3-D viewer shows an empty picture"
        first = []
        for key in ["Home"] + ["ArrowRight"] * 9:
            traj.slider_key(key)
            traj.settle()
            first.append(traj.viewer_picture(after=first[-1] if first else last))
        again = {}
        for slot, keys in ((0, ["Home"]), (9, ["End"]), (4, ["ArrowLeft"] * 5)):
            for key in keys:
                traj.slider_key(key)
                traj.settle()
                last = traj.viewer_picture(after=last if again else first[-1])
            again[slot] = last
        nearest = {
            slot: int(np.argmin([np.abs(picture - f).mean() for f in first]))
            for slot, picture in again.items()
        }
        assert nearest == {0: 0, 9: 9, 4: 4}
        assert traj.state("error_line") == {"error_line": ""}

    def test_the_grids_particles_decoded_on_the_gpus_show_their_own_volumes(
        self, explorer, run, exp, tmp_path
    ):
        assert explorer.state()["volumes_panel"] is True
        explorer.build_cache(25)
        explorer.set_grid_size(2)
        explorer.open_volumes_panel()
        with watched_decodes() as decodes:
            generated = explorer.generate_volumes()
        assert generated["status"] == 200, generated["reply"]
        rows = generated["asked"]["rows"]
        cells = explorer.grid_images()
        panel = explorer.state()["volumes"]

        # Each cell shows the volume of its own particle, decoded on the GPUs as
        # ``cryodrgn eval_vol`` decodes it on one.
        drawn = shown([read_render(src) for src in cells.values()])
        files = decoded_files(generated["reply"])
        volumes = [volume_of(path) for path in files]
        decoded = eval_vol(run, np.asarray(exp.z)[rows], str(tmp_path / "z"))
        assert {
            "particles": list(cells),
            "volumes drawn": drawn,
            "different volumes": len(set(drawn)),
            "as eval_vol decodes them": as_one_gpu_decoded(volumes, decoded),
            "shared out": decodes.shared,
            "status, working": (panel["status"], panel["working"]),
        } == {
            "particles": [int(p) for p in exp.all_indices[rows]],
            "volumes drawn": [catalog_identity(path) for path in files],
            "different volumes": 4,
            "as eval_vol decodes them": [True] * 4,
            "shared out": [(4, GPUS)] if GPUS > 1 else [],
            "status, working": ("", False),
        }

    def test_a_160_px_volume_is_drawn_in_the_3d_viewer_averaged_to_128(
        self, browser_page, big_drgnai, chimerax, centres, record_property
    ):
        """No other test draws a volume larger than the 3-D viewer's 128 px (CI's
        stand-in decodes the fixture's 64): the server averages a box of 160 down to 128
        before it sends it. Five typed particles, none at a k-means centre (whose
        volumes analyze made), are decoded on the GPUs and drawn, each in its slot.
        """
        big = load_experiment(big_drgnai)
        centred = {int(p) for p in big.all_indices[centres[0]]}
        particles = [int(p) for p in big.all_indices if int(p) not in centred][:5]
        sent, polled = [], []
        payloads = routes_analysis.trajectory_volume_b64_list_from_cache

        def sending(*args, **kwargs):
            out = payloads(*args, **kwargs)
            for v in out:
                sent.append(
                    (v["D"], v["source_D"], v["downsample"], len(v["volume_b64"]))
                )

            return out

        def seen(response) -> None:
            if (
                response.ok
                and "/api/trajectory_volumes_decode_progress?" in response.url
            ):
                polled.append(response.json().get("percent"))

        with (
            pytest.MonkeyPatch.context() as mp,
            dashboard_live_server(big_drgnai) as url,
        ):
            # The server runs in this process: its replies are read before they go.
            mp.setattr(
                routes_analysis, "trajectory_volume_b64_list_from_cache", sending
            )
            browser_page.set_default_timeout(TIMEOUT_MS)
            traj = TrajectoryPage(browser_page, url, timeout_ms=TIMEOUT_MS).open()
            browser_page.on("response", seen)
            traj.choose_tab("direct")
            traj.choose_viewer("vtk")
            traj.type_anchors(particles)
            traj.settle()
            started = time.monotonic()
            with browser_page.expect_response(
                _is_the_decode, timeout=TIMEOUT_MS
            ) as decoding:
                traj.decode()
            assert decoding.value.status == 200, decoding.value.text()
            traj.settle()
            took = time.monotonic() - started
            pictures = []
            for key in ["Home"] + ["ArrowRight"] * 4:
                traj.slider_key(key)
                traj.settle()
                pictures.append(
                    traj.viewer_picture(after=pictures[-1] if pictures else None)
                )
            state = traj.state("showing", "ready", "error_line")
        record_property("a path of 5 at 160 px: decoded and drawn (s)", round(took, 2))
        record_property(
            "a path of 5 at 160 px: base64 bytes of each volume sent",
            sorted({size for *_, size in sent}),
        )
        record_property("a path of 5 at 160 px: progress polled (%)", polled)
        assert state == {"showing": "3d", "ready": [True] * 5, "error_line": ""}
        assert len(sent) >= 5 and {entry[:3] for entry in sent} == {
            (128, 160, "box_average")
        }
        assert min(picture.std() for picture in pictures[1:]) > 5


# ---------------------------------------------------------------------------
# Server replies: decodes on one GPU, on two and on all of them
# ---------------------------------------------------------------------------


class TestDecodesOnTheGpus:
    """What the pages ask the server for, answered on the GPUs of the machine: decoded
    as on machines with one GPU, two or all of this one's, the volumes are those
    analyze made of the same points and those of one GPU, each in its place.
    """

    def test_a_machine_with_a_gpu_is_offered_the_pages_that_decode(self, client):
        landing = client.get("/").get_data(as_text=True)
        cards = re.findall(
            r'<a class="landing-card landing-card-link" href="([^"]+)"', landing
        )
        creator = client.get("/trajectory").get_data(as_text=True)
        count = re.search(r"^\s*trajDecodeGpuCount: (\d+),$", creator, re.M)
        explorer = client.get("/explorer").get_data(as_text=True)
        assert {
            "trajectory card": "/trajectory" in cards,
            "GPUs the creator counts": count and int(count.group(1)),
            "volume panel": 'id="btn-volume-generate"' in explorer,
        } == {
            "trajectory card": True,
            "GPUs the creator counts": GPUS,
            "volume panel": True,
        }

    @pytest.mark.parametrize("gpus", COUNTS, ids=_gpus_id)
    def test_the_kmeans_centres_are_decoded_as_analyze_made_them(
        self, client, centres, analysed, analysed_files, gpus, caplog
    ):
        """The same values, and the same file: the pixel size, box and origin of
        analyze's (the options it made its volumes with, which decodes follow, worked
        out from a decode of one of its points on the first GPU).
        """
        rows, made = centres
        with decoding_on(gpus), watched_decodes() as decodes:
            with options_worked_out_here(caplog) as said:
                reply = ask(
                    client,
                    "explorer_volume_media",
                    rows=rows,
                    mode="static",
                    chimerax_cpus=1,
                )
        assert followed(said), said
        files = decoded_files(reply)
        drawn = shown([read_render(image) for image in reply["images"]])
        assert decodes.shared == ([(len(rows), gpus)] if gpus > 1 else [])
        volumes = [volume_of(path) for path in files]
        assert as_analyze_made(volumes, [analysed[m] for m in made]) == [True] * 5
        assert [header_of(p) for p in files] == [
            header_of(analysed_files[m]) for m in made
        ]
        assert drawn == [catalog_identity(path) for path in files]

    @pytest.mark.parametrize("gpus", COUNTS, ids=_gpus_id)
    def test_a_path_decoded_on_gpus_is_the_path_decoded_on_one(
        self, client, centres, analysed, analysed_files, one_gpu_path, gpus, tmp_path
    ):
        """Each GPU decodes a share (as many GPUs as the nine points can keep busy):
        joblib's workers of earlier decodes are ended first, as they keep their GPUs.
        Saved, the anchors' files are analyze's own: values, pixel size, box, origin.
        """
        rows, made = centres
        _stop_joblib_workers()
        with decoding_on(gpus), watched_decodes() as decodes:
            reply = ask(client, "trajectory_volumes", **through(rows))
            workers_on = gpus_of_the_decode_workers() if gpus > 1 else set()
        files = decoded_files(reply)
        volumes = [volume_of(path) for path in files]
        redrawn = ask(
            client,
            "trajectory_volumes",
            render_backend="chimerax",
            chimerax_rerender_only=True,
            volume_cache_id=reply["volume_cache_id"],
            chimerax_cpus=1,
        )
        assert {
            "shared out": decodes.shared,
            "GPUs of the workers": workers_on,
            "points": len(volumes),
        } == {
            "shared out": [(9, gpus)] if gpus > 1 else [],
            "GPUs of the workers": set(range(min(9, gpus))) if gpus > 1 else set(),
            "points": 9,
        }

        # The anchors (every other point) are the particles at the k-means centres.
        anchors = volumes[::2]
        assert as_analyze_made(anchors, [analysed[m] for m in made]) == [True] * 5
        assert as_one_gpu_decoded(volumes, one_gpu_path) == [True] * 9

        # ChimeraX draws each slot's volume from the files decoded.
        drawn = shown([read_render(image) for image in redrawn["images"]])
        assert drawn == [catalog_identity(path) for path in files]

        saved = ask(
            client,
            "trajectory_save_volumes",
            volume_cache_id=reply["volume_cache_id"],
            out_dir=str(tmp_path / "saved"),
        )["files"][::2]
        assert [header_of(p) for p in saved] == [
            header_of(analysed_files[m]) for m in made
        ]
        assert (
            as_analyze_made([volume_of(p) for p in saved], [analysed[m] for m in made])
            == [True] * 5
        )

    @pytest.mark.parametrize("gpus", COUNTS, ids=_gpus_id)
    def test_two_paths_decoded_at_once_are_both_shared_out_between_the_gpus(
        self, client, centres, analysed, gpus, record_property
    ):
        """Two pages, or two tabs, may ask at once: the server answers them in two
        threads, and each shares its decode out between the GPUs. On one GPU both decode
        in this process at once (nothing makes two decodes wait for each other).
        """
        rows, made = centres
        asked = [(rows, made), (rows[::-1], made[::-1])]
        replies = [None, None]

        def ask_for(i: int) -> None:
            body = through(asked[i][0], n_points=0, job=f"gpu-suite-{i}")
            reply = client.application.test_client().post(TRAJECTORY, json=body)
            replies[i] = (reply.status_code, reply.get_json())

        threads = [threading.Thread(target=ask_for, args=(i,)) for i in range(2)]
        with decoding_on(gpus), watched_decodes() as decodes:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                for thread in threads:
                    thread.start()
                for thread in threads:
                    thread.join(TIMEOUT_MS / 1000)
            workers = gpus_by_decode_worker() if gpus > 1 else {}
        stopped = [w for w in caught if "worker stopped" in str(w.message)]
        record_property(
            f"two paths at once on {_gpus_id(gpus)}: the GPUs of each worker",
            {pid: sorted(held) for pid, held in workers.items()},
        )
        record_property(
            f"two paths at once on {_gpus_id(gpus)}: workers loky stopped",
            len(stopped),
        )
        assert [reply and reply[0] for reply in replies] == [200, 200], replies
        assert decodes.shared == ([(5, gpus), (5, gpus)] if gpus > 1 else [])
        for (_, ids), (_, reply) in zip(asked, replies):
            volumes = [volume_of(path) for path in decoded_files(reply)]
            assert as_analyze_made(volumes, [analysed[m] for m in ids]) == [True] * 5

    @pytest.mark.skipif(GPUS < 2, reason=TWO_GPUS)
    @pytest.mark.xfail(strict=True, reason=RENDER_ENDS_DECODE_WORKERS)
    def test_a_render_between_two_decodes_keeps_the_decode_workers(
        self, client, centres, monkeypatch: pytest.MonkeyPatch, record_property
    ):
        """A decode on all GPUs, a render on 4 CPUs of its volumes, a decode of the
        path reversed: the second decode is given the workers of the first. The times
        are recorded before the check, which fails as long as they are not.
        """
        rows, _ = centres
        for variable in THREAD_VARIABLES:
            monkeypatch.delenv(variable, raising=False)
        _stop_joblib_workers()
        seconds = {}
        with decoding_on(GPUS):
            started = time.monotonic()
            first = ask(client, "trajectory_volumes", **through(rows, job="first"))
            seconds["first decode"] = time.monotonic() - started
            before = gpus_by_decode_worker()
            started = time.monotonic()
            ask(
                client,
                "trajectory_volumes",
                render_backend="chimerax",
                chimerax_rerender_only=True,
                volume_cache_id=first["volume_cache_id"],
                chimerax_cpus=4,
            )
            seconds["render on 4 CPUs"] = time.monotonic() - started
            started = time.monotonic()
            ask(client, "trajectory_volumes", **through(rows[::-1], job="second"))
            seconds["second decode"] = time.monotonic() - started
            after = gpus_by_decode_worker()
        for step, took in seconds.items():
            record_property(f"a render between two decodes: {step} (s)", round(took, 2))
        record_property(
            "a render between two decodes: the GPUs of each worker, before and after",
            [
                {pid: sorted(held) for pid, held in workers.items()}
                for workers in (before, after)
            ],
        )
        assert len(before) == GPUS and sorted(after) == sorted(before)

    def test_gpu_memory_stays_flat_over_decodes_in_this_process(
        self, client, centres, record_property
    ):
        """On one GPU, and for a single volume, the server decodes in its own process,
        which lives as long as the dashboard: five decodes of a path leave on its GPU
        what the first left.
        """
        rows, _ = centres
        decoded, allocated = [], []
        decode = particle_explorer._decode_z_values_worker

        def counted(run, z_values, *args, **kwargs):
            decoded.append(len(z_values))

            return decode(run, z_values, *args, **kwargs)

        with decoding_on(1), pytest.MonkeyPatch.context() as mp:
            mp.setattr(particle_explorer, "_decode_z_values_worker", counted)
            for i in range(5):
                ask(client, "trajectory_volumes", **through(rows, job=f"memory-{i}"))
                gc.collect()
                allocated.append(torch.cuda.memory_allocated(0))
        record_property(
            "five decodes on one GPU: memory allocated after each (MiB)",
            [round(a / 2**20, 2) for a in allocated],
        )
        record_property(
            "five decodes on one GPU: memory reserved (MiB)",
            round(torch.cuda.memory_reserved(0) / 2**20, 1),
        )
        record_property(
            "five decodes on one GPU: memory of each process (MiB)",
            gpu_memory_by_process(),
        )
        assert decoded == [9] * 5
        assert allocated[1:] == [allocated[0]] * 4


class TestADrgnaiRunOnTheGpus:
    """A ``cryodrgn abinit`` (DRGN-AI) run is decoded with the dashboard's own code, not
    with ``eval_vol``: CI decodes one on the CPU only. On each GPU of a share its
    volumes have to be those of one GPU, of ``eval_vol`` (its branch for such runs), of
    the CPU and of analyze.
    """

    @pytest.mark.parametrize("gpus", COUNTS, ids=_gpus_id)
    def test_a_path_is_decoded_as_eval_vol_the_cpu_and_analyze_decode_it(
        self, drgnai, drgnai_one_gpu, centres, gpus, tmp_path, record_property, caplog
    ):
        """analyze inverted the run's volumes: so are the decodes, unlike those of
        ``eval_vol`` and of the CPU, which are given no option here.
        """
        rows, _ = centres
        _stop_joblib_workers()
        app = dash_app.create_app(workdir=drgnai)
        with app.test_client() as flask_client, decoding_on(gpus):
            with watched_decodes() as decodes, options_worked_out_here(caplog) as said:
                started = time.monotonic()
                reply = ask(flask_client, "trajectory_volumes", **through(rows))
                took = time.monotonic() - started
                workers_on = gpus_of_the_decode_workers() if gpus > 1 else set()
        record_property(
            f"a DRGN-AI path of 9 on {_gpus_id(gpus)}: decode (s)", round(took, 2)
        )
        files = decoded_files(reply)
        volumes = [volume_of(path) for path in files]
        points = np.asarray(reply["z_traj"])
        kmeans = os.path.join(
            drgnai, ANALYZE, f"kmeans{load_experiment(drgnai).kmeans_folder_id}"
        )
        made = [
            volume_of(os.path.join(kmeans, f"vol_{i:03d}.mrc")) for i in range(1, 6)
        ]
        apart = min(
            float(np.abs(a - b).max())
            for i, a in enumerate(volumes)
            for b in volumes[i + 1 :]
        )
        by_eval_vol = eval_vol(drgnai, points, str(tmp_path / "eval_vol"))
        assert {
            "options worked out": followed(said),
            "shared out": decodes.shared,
            "GPUs of the workers": workers_on,
            "as one GPU decodes them": as_one_gpu_decoded(volumes, drgnai_one_gpu),
            "as eval_vol decodes them": as_analyze_made(
                volumes, [-v for v in by_eval_vol]
            ),
            "as the CPU decodes them": as_analyze_made(
                volumes, [-v for v in on_the_cpu(drgnai, points)]
            ),
            "the anchors as analyze made them": as_analyze_made(volumes[::2], made),
            "the files as analyze's": {header_of(p) for p in files}
            == {header_of(os.path.join(kmeans, "vol_001.mrc"))},
            "all different": apart > 1e-4 * float(np.abs(volumes[0]).max()),
        } == {
            "options worked out": True,
            "shared out": [(9, gpus)] if gpus > 1 else [],
            "GPUs of the workers": set(range(min(9, gpus))) if gpus > 1 else set(),
            "as one GPU decodes them": [True] * 9,
            "as eval_vol decodes them": [True] * 9,
            "as the CPU decodes them": [True] * 9,
            "the anchors as analyze made them": [True] * 5,
            "the files as analyze's": True,
            "all different": True,
        }


# ---------------------------------------------------------------------------
# The script: the fixture run trained on the GPUs, Chromium on the GPU, then pytest
# ---------------------------------------------------------------------------


def gpus_asked(argv: list) -> int | None:
    """On how many GPUs the fixture run is trained: as many as pytest-xdist's ``-n``
    starts workers (the last ``-n`` given, ``PYTEST_ADDOPTS`` first), one without it or
    with ``-n 0``; None for ``-n auto`` and the like, which name no number. ``_Workers``
    checks it against the workers pytest starts.
    """
    args = [*shlex.split(os.environ.get("PYTEST_ADDOPTS", "")), *argv]
    asked = "1"
    for i, arg in enumerate(args):
        option = re.fullmatch(r"(?:-n|--numprocesses)=?(.*)", arg)

        if option:
            asked = option.group(1) or (args[i + 1] if i + 1 < len(args) else "")

    return max(1, int(asked)) if asked.isdigit() else None


def fixture_run(gpus: int) -> str:
    """The trained run of the tests, in ``$CRYODRGN_DASHBOARD_TEST_OUTDIR/gpus<N>``:
    trained the first time on ``gpus`` GPUs, then found there by the tests' own fixture
    (``conftest.dashboard_workdir``). A second suite started meanwhile waits for it.
    """
    default = os.path.join(tempfile.gettempdir(), "cryodrgn_gpu_suite")
    cache = os.path.abspath(os.environ.get(OUTDIR_ENV) or default)
    os.environ[OUTDIR_ENV] = os.path.join(cache, f"gpus{gpus}")
    os.environ[DASHBOARD_FIXTURE_GPUS_ENV] = str(gpus)
    workdir = os.path.join(os.environ[OUTDIR_ENV], _DASHBOARD_FIXTURE_SUBDIR)

    if not _dashboard_is_usable_workdir(workdir):
        print(
            f"Training the fixture run on {dashboard_devices(gpus)} in {workdir}, or "
            "waiting for the suite that does (about a minute)"
        )

    try:
        return dashboard_fixture_run(workdir, gpus)
    except RuntimeError as failed:
        sys.exit(str(failed))


class _Workers:
    """Stops the run when pytest starts another number of xdist workers than the
    fixture run was trained on GPUs: for a ``-n`` that ``gpus_asked`` does not read
    (``-xn2``, one cut by ``--maxprocesses``).
    """

    def __init__(self, gpus: int) -> None:
        self.gpus = gpus

    def pytest_configure(self, config) -> None:
        if hasattr(config, "workerinput"):  # in an xdist worker: the controller checks
            return

        workers = getattr(config.option, "numprocesses", None) or 1

        if workers != self.gpus:
            pytest.exit(
                f"pytest starts {workers} worker(s), and the fixture run was trained "
                f"on {dashboard_devices(self.gpus)}: give -n on its own, as -n "
                f"{workers}.",
                returncode=2,
            )


class _Skips:
    """The tests that skipped: on a machine with GPUs they covered nothing they should
    have, all but the one that needs two GPUs, on a machine with one. Two kinds of
    expected failure count too: one that the WebGL guard caused (with
    ``CRYODRGN_REQUIRE_WEBGL`` set, a missing WebGL is an error, which an expected
    failure absorbs), and one of ``PASS_ON_A_GPU``.
    """

    def __init__(self) -> None:
        self.skipped = []

    def pytest_runtest_logreport(self, report) -> None:
        if not report.skipped:
            return

        text = str(report.longrepr)
        if hasattr(report, "wasxfail"):
            if "must not be skipped" in text or report.nodeid.startswith(PASS_ON_A_GPU):
                self.skipped.append(report.nodeid)
        elif TWO_GPUS not in text:
            self.skipped.append(report.nodeid)


def _output(command: list) -> str:
    """What a command prints, or nothing when it cannot run."""
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return ""

    return done.stdout.strip()


def cpu_quota() -> float | None:
    """The CPUs this process may use at once, by the tightest ``cpu.max`` of its
    control groups (cgroup v2); None when none limits it.
    """
    try:
        with open("/proc/self/cgroup") as fh:
            group = fh.read().strip().split("::", 1)[1]
    except (OSError, IndexError):
        return None

    quotas = []
    while group:
        try:
            with open(f"/sys/fs/cgroup{group}/cpu.max") as fh:
                quota, period = fh.read().split()
        except (OSError, ValueError):
            quota = "max"
        if quota != "max":
            quotas.append(int(quota) / int(period))

        group = "" if group == "/" else os.path.dirname(group)

    return min(quotas) if quotas else None


def machine(chimerax: str) -> dict:
    """What the report says of the machine and the checkout before the tests: what
    makes one run slower or different from another.
    """
    from importlib import metadata

    def version(package: str) -> str:
        try:
            return metadata.version(package)
        except metadata.PackageNotFoundError:
            return "not installed"

    gpus, driver = [], ""
    for line in _output(
        [
            "nvidia-smi",
            "--query-gpu=index,uuid,name,memory.used,memory.total,driver_version,"
            "compute_mode",
            "--format=csv,noheader,nounits",
        ]
    ).splitlines():
        index, uuid, name, used, total, driver, mode = (
            p.strip() for p in line.split(",")
        )
        gpus.append(
            {
                "index": int(index),
                "uuid": uuid,
                "name": name,
                "MiB used": int(used),
                "MiB": int(total),
                "mode": mode,
            }
        )
    others = []
    for line in _output(
        [
            "nvidia-smi",
            "--query-compute-apps=pid,gpu_uuid,used_memory,process_name",
            "--format=csv,noheader,nounits",
        ]
    ).splitlines():
        pid, uuid, used, name = (p.strip() for p in line.split(",", 3))
        index = next((g["index"] for g in gpus if g["uuid"] == uuid), uuid)

        if int(pid) != os.getpid():  # this process has started CUDA already
            others.append(f"{name} ({pid}) on GPU {index}: {used} MiB")
    changed = _output(
        ["git", "-C", ROOT, "status", "--porcelain", "--untracked-files=no"]
    )
    try:
        from joblib.externals import loky

        loky_version = loky.__version__
    except ImportError:
        loky_version = "not installed"

    return {
        "host": socket.gethostname(),
        "commit": _output(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"]),
        "changed files": len(changed.splitlines()),
        "GPU memory": [
            f"{g['index']}: {g['MiB used']} of {g['MiB']} MiB used" for g in gpus
        ],
        # Exclusive modes allow one process a GPU: the server holds the first one.
        "compute mode": sorted({g["mode"] for g in gpus}),
        "other processes on the GPUs": others,
        "driver": driver,
        "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES", "(not set)"),
        "CPUs": {"seen": os.cpu_count(), "this user may use": cpu_quota()},
        "thread variables": {v: os.environ.get(v, "") for v in THREAD_VARIABLES},
        "versions": {
            "torch": torch.__version__,
            "CUDA": torch.version.cuda,
            "joblib": version("joblib"),
            "loky": loky_version,
            "psutil": version("psutil"),
            "playwright": version("playwright"),
        },
        "real ChimeraX": chimerax,
    }


class _Report:
    """What the tests record (``record_property``; pytest-xdist brings it from its
    workers) and how long each took: printed after the tests, kept as JSON in
    ``reports/`` beside the fixture runs, and compared with the last run on this host on
    as many GPUs, versions first. Times never fail a run.
    """

    def __init__(self, header: dict, folder: str, gpus: int) -> None:
        self.header, self.folder, self.gpus = header, folder, gpus
        self.recorded, self.seconds = {}, {}

    def pytest_runtest_logreport(self, report) -> None:
        self.seconds[report.nodeid] = self.seconds.get(report.nodeid, 0.0) + float(
            report.duration
        )

        if report.when == "call":
            self.recorded.update(report.user_properties)

    def pytest_terminal_summary(self, terminalreporter) -> None:
        write = terminalreporter.write_line
        terminalreporter.section("the GPU suite's report")
        for name, value in self.recorded.items():
            write(f"{name}: {value}")
        record = {
            "header": self.header,
            "recorded": self.recorded,
            "seconds": {k: round(v, 2) for k, v in self.seconds.items()},
        }
        stem = f"{self.header['host']}-gpus{self.gpus}-"
        os.makedirs(self.folder, exist_ok=True)
        earlier = sorted(n for n in os.listdir(self.folder) if n.startswith(stem))
        path = os.path.join(
            self.folder, stem + time.strftime("%Y%m%d-%H%M%S") + ".json"
        )
        with open(path, "w") as fh:
            json.dump(record, fh, indent=1, default=str)
        write(f"kept in {path}")

        if not earlier:
            return

        with open(os.path.join(self.folder, earlier[-1])) as fh:
            last = json.load(fh)
        write(f"since {earlier[-1]}:")
        for name, was, now in _changes(
            last, json.loads(json.dumps(record, default=str))
        ):
            write(f"  {name}: {was} -> {now}")


def _changes(last: dict, now: dict) -> list:
    """What differs between two reports: versions first, then the rest of the header,
    the recorded values and the total time.
    """
    out = []
    old, new = last["header"], now["header"]
    for key in ("versions",) + tuple(k for k in new if k != "versions"):
        if isinstance(new.get(key), dict):
            for sub in new[key]:
                if old.get(key, {}).get(sub) != new[key][sub]:
                    out.append(
                        (f"{key}: {sub}", old.get(key, {}).get(sub), new[key][sub])
                    )
        elif old.get(key) != new.get(key):
            out.append((key, old.get(key), new.get(key)))
    for name, value in now["recorded"].items():
        if last["recorded"].get(name) != value:
            out.append((name, last["recorded"].get(name), value))
    totals = [round(sum(r["seconds"].values()), 1) for r in (last, now)]
    out.append(("seconds in all tests", *totals))

    return out


CHIMERAX_TIER = "gpu_suite_chimerax.py"
# A plugin of its own (``-p``), which pytest-xdist's workers load too.
WATCHDOG = "tests.dashboard.gpu_suite_watchdog"


def real_chimerax(argv: list) -> tuple:
    """Whether the tier of the real ChimeraX runs (``CHIMERAX_TIER``), why, and the
    arguments without ``--chimerax`` and ``--no-chimerax``: it runs where ChimeraX runs
    (``CHIMERAX_PATH`` or ``chimerax`` on the PATH) and ``Xvfb`` is on the PATH, unless
    ``--no-chimerax``; ``--chimerax`` makes a machine without them an error.
    """
    from cryodrgn.dashboard import chimerax_animation

    asked = {"--chimerax": True, "--no-chimerax": False}
    wanted = None
    rest = []
    for arg in argv:
        if arg in asked:
            wanted = asked[arg]
        else:
            rest.append(arg)

    if wanted is False:
        return False, "left out (--no-chimerax)", rest

    try:
        program = chimerax_animation.chimerax_path()
    except Exception as err:
        program, why = None, f"no ChimeraX ({err})"
    if program:
        said = [line for line in _output([program, "--version"]).splitlines()]
        named = [line.strip() for line in said if "ChimeraX version" in line]
        why = None if named else f"{program} does not run"

    if not why and not shutil.which("Xvfb"):
        why = "no Xvfb on the PATH"

    return (not why), why or f"on ({program}, {named[0]})", rest


def main(argv: list) -> int:
    """Run the suite (see the module's docstring): pytest's exit status. 1 also when a
    test skipped, or when the fixture run could not be built or was trained otherwise;
    2 when there is no GPU to run it on, when ``-n`` names no number or more workers
    than the machine has GPUs, when pytest starts another number of workers (pytest
    says 2 too when it is interrupted), or when ``--chimerax`` finds no ChimeraX.
    """
    if not GPUS or torch_cuda_reports_available_but_broken():
        print("The dashboard's GPU suite needs a CUDA GPU that PyTorch can run on.")

        return 2

    on, why, argv = real_chimerax(argv)

    if not on and "--chimerax" in sys.argv[1:]:
        print(f"The real ChimeraX was asked for (--chimerax), but: {why}.")

        return 2

    asked = gpus_asked(argv)

    if asked is None or asked > GPUS:
        print(
            "The GPU suite trains its fixture run on as many GPUs as -n starts workers "
            f"(one without -n), and needs a number: this machine has {GPUS}."
        )

        return 2

    os.environ.setdefault(BROWSER_ARGS_ENV, GPU_BROWSER_ARGS)

    if "--enable-gpu" in os.environ[BROWSER_ARGS_ENV].split():
        os.environ[BROWSER_ON_A_GPU_ENV] = "1"
    # What starts another Python (the fixture's training, a CLI call) runs this
    # checkout too; joblib's workers take this process's sys.path anyway.
    os.environ["PYTHONPATH"] = os.pathsep.join(
        p for p in (ROOT, os.environ.get("PYTHONPATH")) if p
    )
    workdir = fixture_run(asked)
    gpus = ", ".join(f"{i}: {torch.cuda.get_device_name(i)}" for i in range(GPUS))
    trained = dashboard_devices(dashboard_trained_on(workdir))
    header = machine(why)
    print(f"{'GPUs':<28}{gpus} (torch {torch.__version__}, CUDA {torch.version.cuda})")
    print(f"{'cryodrgn':<28}{os.path.dirname(cryodrgn.__file__)}")
    print(f"{'fixture run':<28}{workdir}, trained on {trained}")
    print(f"{'Chromium':<28}{os.environ[BROWSER_ARGS_ENV]}")
    for key in (
        "host",
        "commit",
        "changed files",
        "GPU memory",
        "compute mode",
        "other processes on the GPUs",
        "driver",
        "CUDA_VISIBLE_DEVICES",
        "CPUs",
        "thread variables",
        "versions",
        "real ChimeraX",
    ):
        print(f"{key:<28}{header[key]}")
    sys.stdout.flush()

    skips = _Skips()
    report = _Report(
        header, os.path.join(os.path.dirname(os.environ[OUTDIR_ENV]), "reports"), asked
    )
    others = [os.path.join(ROOT, "tests", "dashboard", node) for node in WEBGL_TIER]

    if on:
        others.append(os.path.join(ROOT, "tests", "dashboard", CHIMERAX_TIER))
    # These files are collected even when a folder that holds them is named after one.
    files = f"python_files=test_*.py *_test.py {Path(__file__).name} {CHIMERAX_TIER}"
    status = pytest.main(
        [__file__, *others, "-o", files, "-p", WATCHDOG, *argv],
        plugins=[skips, report, _Workers(asked)],
    )

    if status == 0 and skips.skipped:
        print("Skipped on a machine with GPUs:", *skips.skipped, sep="\n  ")

        return 1

    return int(status)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
