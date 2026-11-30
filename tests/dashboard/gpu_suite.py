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
guard; only ChimeraX is replaced.

- Journeys: Chromium draws with WebGL on a GPU; the trajectory creator decodes the ten
  volumes of a PC1 traversal shared out between the GPUs, says on how many while it
  works, shows each volume in its slot in the ChimeraX viewer and draws them in the 3-D
  viewer; the particle explorer decodes the particles of its image grid.
- Server replies: a machine with a GPU is offered the pages that decode; the k-means
  centres and a path through them, decoded as on machines with one GPU, two and all of
  this one's, are the volumes ``cryodrgn analyze`` made of the same points and those of
  one GPU, each in its place, and each GPU decodes a share; two paths decoded at once.
- The tests of the other files that need WebGL (CI's ``-m webgl`` and the journeys that
  skip without it), in Chromium started on the GPU.

On a machine with GPUs no test may skip (but the one that needs two, on a machine with
one): the script fails when one does.

The script trains the fixture run the first time on as many GPUs as pytest-xdist's
``-n`` starts workers, on one without ``-n``, and stops when the machine has fewer (CI
trains it on the CPU). It is kept in ``$CRYODRGN_DASHBOARD_TEST_OUTDIR/gpus<N>``, by
default ``$TMPDIR/cryodrgn_gpu_suite/gpus<N>``. The script starts Chromium on the GPU
(``CRYODRGN_TEST_BROWSER_ARGS``, unless it is set). ``CUDA_VISIBLE_DEVICES=0`` checks a
machine with one GPU, ``-k gpu_suite`` runs only the tests of this file (``-k`` narrows
the run; a test's node id would add to it), and ``-m "not browser"`` only its server
replies.
"""

import os
import re
import shlex
import subprocess
import sys
import tempfile
import threading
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
from cryodrgn.mrcfile import parse_mrc

from tests.dashboard.conftest import (
    BROWSER_ARGS_ENV,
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
    _stop_joblib_workers,
    catalog_identity,
    fake_chimerax,
    read_render,
)
from tests.dashboard.trajectory_page_support import linked_run
from tests.dashboard.trajectory_support import ask
from tests.dashboard.volumes_support import TRAJECTORY, shown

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

# The tests of the other files that need WebGL: CI's ``-m webgl``, and the journeys that
# skip in a browser that cannot draw a scene (the 3-D viewer's skip even when
# ``CRYODRGN_REQUIRE_WEBGL`` is set). A test renamed in its file is renamed here too
# (pytest stops with "not found"), and a new journey that needs WebGL is added here.
# Here they run on a run trained on GPUs, not on CI's CPU-trained run: none may depend
# on particulars of that run.
WEBGL_TIER = (
    "test_dashboard_core.py::TestHeadlessWebglCapability",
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


# ---------------------------------------------------------------------------
# Helpers: how many GPUs the dashboard decodes on, and what it decoded
# ---------------------------------------------------------------------------


def volume_of(path: str) -> np.ndarray:
    return np.asarray(parse_mrc(path)[0])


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
    """The GPUs on which joblib's workers of this process hold memory, as nvidia-smi
    lists them (a worker keeps its GPU until it ends). It must list this process too,
    which holds a GPU of its own: in a container with PIDs of its own it lists none of
    them, and which GPU decoded what cannot be read here.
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
        visible[uuid]
        for pid, uuids in held.items()
        if _is_a_decode_worker(pid)
        for uuid in uuids
        if uuid in visible
    }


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
    def test_chromium_draws_the_pages_with_webgl_on_a_gpu(self, browser_page, live_url):
        browser_page.goto(live_url + "/", wait_until="domcontentloaded")
        report = dashboard_webgl_report(browser_page)
        renderer = report.get("unmaskedRenderer") or ""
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
        self, traj, analysed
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

        # The 3-D viewer draws them with WebGL: another slot, another picture.
        traj.choose_viewer("vtk")
        assert traj.state("showing", "error_line") == {
            "showing": "3d",
            "error_line": "",
        }
        last = traj.viewer_picture()
        assert last.std() > 5, "the 3-D viewer shows an empty picture"
        traj.slider_key("Home")
        traj.settle()
        traj.viewer_picture(after=last)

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
        self, client, centres, analysed, gpus
    ):
        rows, made = centres
        with decoding_on(gpus), watched_decodes() as decodes:
            reply = ask(
                client,
                "explorer_volume_media",
                rows=rows,
                mode="static",
                chimerax_cpus=1,
            )
        files = decoded_files(reply)
        drawn = shown([read_render(image) for image in reply["images"]])
        assert decodes.shared == ([(len(rows), gpus)] if gpus > 1 else [])
        volumes = [volume_of(path) for path in files]
        assert as_analyze_made(volumes, [analysed[m] for m in made]) == [True] * 5
        assert drawn == [catalog_identity(path) for path in files]

    @pytest.mark.parametrize("gpus", COUNTS, ids=_gpus_id)
    def test_a_path_decoded_on_gpus_is_the_path_decoded_on_one(
        self, client, centres, analysed, one_gpu_path, gpus
    ):
        """Each GPU decodes a share (as many GPUs as the nine points can keep busy):
        joblib's workers of earlier decodes are ended first, as they keep their GPUs.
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

    @pytest.mark.skipif(GPUS < 2, reason=TWO_GPUS)
    def test_two_paths_decoded_at_once_are_both_shared_out_between_the_gpus(
        self, client, centres, analysed
    ):
        """Two pages, or two tabs, may ask at once: the server answers them in two
        threads, and each shares its decode out between the GPUs.
        """
        rows, made = centres
        asked = [(rows, made), (rows[::-1], made[::-1])]
        replies = [None, None]

        def ask_for(i: int) -> None:
            body = through(asked[i][0], n_points=0, job=f"gpu-suite-{i}")
            reply = client.application.test_client().post(TRAJECTORY, json=body)
            replies[i] = (reply.status_code, reply.get_json())

        threads = [threading.Thread(target=ask_for, args=(i,)) for i in range(2)]
        with watched_decodes() as decodes:
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join(TIMEOUT_MS / 1000)
        assert [reply and reply[0] for reply in replies] == [200, 200], replies
        assert decodes.shared == [(5, GPUS), (5, GPUS)]
        for (_, ids), (_, reply) in zip(asked, replies):
            volumes = [volume_of(path) for path in decoded_files(reply)]
            assert as_analyze_made(volumes, [analysed[m] for m in ids]) == [True] * 5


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


def main(argv: list) -> int:
    """Run the suite (see the module's docstring): pytest's exit status. 1 also when a
    test skipped, or when the fixture run could not be built or was trained otherwise;
    2 when there is no GPU to run it on, when ``-n`` names no number or more workers
    than the machine has GPUs, or when pytest starts another number of workers (pytest
    says 2 too when it is interrupted).
    """
    if not GPUS or torch_cuda_reports_available_but_broken():
        print("The dashboard's GPU suite needs a CUDA GPU that PyTorch can run on.")

        return 2

    asked = gpus_asked(argv)

    if asked is None or asked > GPUS:
        print(
            "The GPU suite trains its fixture run on as many GPUs as -n starts workers "
            f"(one without -n), and needs a number: this machine has {GPUS}."
        )

        return 2

    os.environ.setdefault(BROWSER_ARGS_ENV, GPU_BROWSER_ARGS)
    # What starts another Python (the fixture's training, a CLI call) runs this
    # checkout too; joblib's workers take this process's sys.path anyway.
    os.environ["PYTHONPATH"] = os.pathsep.join(
        p for p in (ROOT, os.environ.get("PYTHONPATH")) if p
    )
    workdir = fixture_run(asked)
    gpus = ", ".join(f"{i}: {torch.cuda.get_device_name(i)}" for i in range(GPUS))
    trained = dashboard_devices(dashboard_trained_on(workdir))
    print(f"GPUs        {gpus} (torch {torch.__version__}, CUDA {torch.version.cuda})")
    print(f"cryodrgn    {os.path.dirname(cryodrgn.__file__)}")
    print(f"fixture run {workdir}, trained on {trained}")
    print(f"Chromium    {os.environ[BROWSER_ARGS_ENV]}", flush=True)

    skips = _Skips()
    others = [os.path.join(ROOT, "tests", "dashboard", node) for node in WEBGL_TIER]
    # This file is collected even when a folder that holds it is named after it.
    files = f"python_files=test_*.py *_test.py {Path(__file__).name}"
    status = pytest.main(
        [__file__, *others, "-o", files, *argv], plugins=[skips, _Workers(asked)]
    )

    if status == 0 and skips.skipped:
        print("Skipped on a machine with GPUs:", *skips.skipped, sep="\n  ")

        return 1

    return int(status)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
