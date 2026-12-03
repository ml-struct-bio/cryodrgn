"""A manually run test of the dashboard to be run on a machine with GPUs.

This is designed to be a smaller testing suite of the dashboard on a machine where
there are one or more actual GPUs available, as opposed to the primary CI test suite's
CPU-only testing.

The dashboard on real GPUs: a small suite run by hand on a machine with one or more
CUDA GPUs, never by CI (which collects only ``test_*.py`` files).

    python tests/dashboard/gpu_suite.py [--fast | --normal | --long] [--run PATH]
        [--chimerax | --no-chimerax] [pytest options]

CI (continuous integration) testing is meant to be run automatically when triggered by
e.g. a push to GitHub and is run on machines with no GPUs.
CI dashboard tests decode with a stand-in for ``cryodrgn eval_vol``
(``stand_ins.stand_in_gpu``, on one stand-in GPU or two) on runs whose GPU check is
patched, so what runs only on a machine with GPUs never runs there: the pages a run is
offered because there is a GPU, ``eval_vol`` on a GPU, a decode shared out between real
GPUs, and the 3-D scenes Chromium draws with WebGL on a GPU.

This suite runs all of that on the machine's GPUs with the tests' own fixture
run, servers, fake ChimeraX, browser, page drivers and problems
guard; only ChimeraX is replaced, but in tests of their own.

- Journeys: Chromium draws with WebGL on a GPU; the trajectory creator decodes the ten
  volumes of a PC1 traversal shared out between the GPUs, says on how many while it
  works, shows each volume in its slot in the ChimeraX viewer and in the 3-D viewer
  (each slot its own picture); the particle explorer decodes the particles of its image
  grid; a DRGN-AI run of a box of 160 is drawn in the 3-D viewer, averaged to 128.
- Server replies: a machine with a GPU is offered the pages that decode, which have the
  decode worker of each GPU ready for their first path as they open; the k-means
  centres and a path through them, decoded as on machines with one GPU, two and all of
  this one's, are the volumes ``cryodrgn analyze`` made of the same points (their files
  too: pixel size, box and origin) and those of one GPU, each in its place, and each GPU
  decodes a share; two paths decoded at once; the GPU memory of a decode worker over
  decodes; a ``cryodrgn abinit`` (DRGN-AI) run decoded as ``eval_vol``, the CPU and
  analyze decode it; and the decode workers kept across a render between two decodes.
- The tests of the other files that need WebGL or a GPU (``OTHER_FILES``): CI's ``-m
  webgl``, the journeys that skip without WebGL, those that pass in CI only as WebGL
  never starts there, and more of CI's journeys that draw with WebGL, in Chromium
  started on the GPU; CI's decodes of the options analyze made its volumes with, here
  with CUDA.
- The real ChimeraX (``gpu_suite_chimerax.py``), where ChimeraX and Xvfb run.
- With ``--run PATH`` (again for more), the tests of ``gpu_suite_runs.py`` on runs of
  one's own that the dashboard can load; their time does not count.

Tiers: each runs its own tests and those of the smaller ones. Its time is the wall time
of the script with one pytest worker, the machine's GPUs and the fixture run kept from
an earlier run (della-rse's two H100s). ``--fast`` (60 s) asks whether each path that
needs a GPU is alive; ``--normal`` (180 s, the default) runs each check of the current
behaviour that needs a GPU; ``--long`` (600 s) runs everything: the expected failures
that CI holds too, the slow tests of one thing, and more of CI's journeys on real WebGL.
A test of the suite's own files names its tier with ``@pytest.mark.gpu_tier(...)`` (a
parametrized one may name it for each parameter, ``counts``), a test of another file by
its entry in ``OTHER_FILES``; a test in no tier stops the run (``gpu_suite_plugin.py``).

On a machine with GPUs no test may skip (but those that need two, on a machine with
one): the script fails when one does.

The script prints what makes one run differ from another (the machine, the checkout,
what else runs on the GPUs, the CPUs this user may use, versions), and after the tests
what they recorded (times, memory, which GPU each worker held, Chromium's renderer) and
the run's time against its tier's: start-up, tests, the slowest tests, on --long what
the smaller tiers would take, and last a line for scripts (``GPU suite tier: --normal
157 s of 180 s``). It keeps that in ``reports/`` beside the fixture runs and says what
changed since the last run of the same tier on the same host, GPUs and workers. Times
never fail a run: a run longer than its tier is warned of.

The script trains the fixture run the first time on as many GPUs as pytest-xdist's
``-n`` starts workers, on one without ``-n``, while the suite starts (the tests wait for
it, and that wait does not count), and stops when the machine has fewer (CI trains it on
the CPU). It is kept in ``$CRYODRGN_DASHBOARD_TEST_OUTDIR/gpus<N>``, by default
``$TMPDIR/cryodrgn_gpu_suite/gpus<N>``. The script starts Chromium on the GPU
(``CRYODRGN_TEST_BROWSER_ARGS``, unless it is set). ``CUDA_VISIBLE_DEVICES=0`` checks a
machine with one GPU; ``-k`` and ``-m`` narrow a run within its tier (``--long -k
<name>`` runs any one test), ``-m "not browser"`` to its server replies.
``--no-chimerax`` leaves the real ChimeraX out, ``--chimerax`` makes a machine without
it an error.
"""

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
from cryodrgn.dashboard import decode_workers, particle_explorer, routes_analysis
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
from tests.dashboard import worker_calls
from tests.dashboard.gpu_suite_plugin import (
    OTHER_FILES_ENV,
    TIER_ENV,
    TIER_SECONDS,
    TIERS,
    Report,
    tier_asked,
    to_collect,
)
from tests.dashboard.interface_pages.explorer import ExplorerPage
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import (
    THREAD_VARIABLES,
    catalog_identity,
    fake_chimerax,
    read_render,
)
from tests.dashboard.trajectory_page_support import linked_run
from tests.dashboard.trajectory_support import ask
from tests.dashboard.volumes_support import (
    ANALYZE,
    TRAJECTORY,
    drgnai_run,
    shown,
    until_workers_ready,
)

pytestmark = pytest.mark.dashboard

ROOT = str(Path(__file__).resolve().parents[2])
GPUS = torch.cuda.device_count() if torch.cuda.is_available() else 0

# One GPU, two and all of this machine's: the code paths of machines with that many.
COUNTS = sorted({1, 2, GPUS} & set(range(1, GPUS + 1)))
GPU_BROWSER_ARGS = (
    "--use-angle=vulkan --enable-features=Vulkan --ignore-gpu-blocklist --enable-gpu"
)

# A first decode starts the decode workers, which import torch and cryodrgn and start
# CUDA: on a busy machine, longer than the page drivers' 30 s.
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


def _tiers(prefix: str, **tiers: list) -> dict:
    """Entries of ``OTHER_FILES``: each test ``prefix`` + name, in its tier."""
    return {prefix + name: tier for tier, names in tiers.items() for name in names}


# The tests of the other files that the suite runs, each in its tier: the longest entry
# that is a test's node id (from ``tests/dashboard``) or a part of it up to a ``::`` or
# a ``[`` gives it its tier (``gpu_suite_plugin.tier_in_table``). They are:
# - CI's decodes of the options analyze made its volumes with, here with CUDA: in the
#   first GPU's decode worker, and in this process;
# - the tests that need WebGL: CI's ``-m webgl`` (but the check of headless WebGL,
#   which ``test_chromium_draws_the_pages_with_webgl_on_a_gpu`` makes on a page), the
#   journeys that skip in a browser that cannot draw a scene (the 3-D viewer's skip
#   even when ``CRYODRGN_REQUIRE_WEBGL`` is set), and those that pass in CI only as
#   WebGL never starts there (the census of the pages with 3-D plots excuses what lies
#   under Plotly's "WebGL is not supported" box, the pointer's double click on the
#   trajectory plot takes that box away first, the 3-D viewer chosen while volumes
#   load never draws);
# - in --long, more of the journeys that CI runs on its software renderer, on the pages
#   that draw with WebGL: the 3-D scenes, the volume landscape, the explorer, the
#   trajectory creator's plot (a point of it dragged with the pointer), its 3-D viewer
#   and its GIF dialog.
# A test renamed in its file is renamed here too: pytest stops with "not found", and an
# entry that names no test stops the run. The script passes each file's entries
# together (pytest sets a module up again after another's tests). They run here on a
# run trained on GPUs, not on CI's CPU-trained run: none may depend on particulars of
# that run.
OTHER_FILES = {
    **_tiers(
        "test_dashboard_volume_requests.py::TestDecodesFollowAnalyze::",
        fast=[
            "test_the_options_analyze_was_given_are_found_and_followed[all of them]",
            "test_a_drgnai_runs_volumes_follow_its_pixel_size_and_contrast",
            "test_the_command_that_restores_pc1_volumes_remakes_analyzes"
            "[all of them-after a decode]",
        ],
        normal=[
            "test_the_options_analyze_was_given_are_found_and_followed",
            "test_the_decode_of_analyzes_point_leaves_no_folder_behind",
            "test_the_command_that_restores_pc1_volumes_remakes_analyzes",
            "test_a_volume_its_point_does_not_decode_to_gives_only_what_its_header"
            "_holds",
        ],
    ),
    **_tiers("test_dashboard_core.py::", long=["TestDashboardPagesKeepWebgl"]),
    **_tiers(
        "test_dashboard_landscape_volpca.py::",
        long=["TestVolumeLandscapePlot", "TestVolumeAnimationPanel"],
    ),
    **_tiers(
        "test_dashboard_scatter3d.py::",
        long=[
            "TestLatent3dPlot",
            "TestLatent3dView",
            "TestLandscape3dVolumes",
            "TestLandscape3dView",
            "TestPlotAnimations",
        ],
    ),
    **_tiers(
        "test_dashboard_particle_explorer.py::",
        long=[
            "TestExplorerOpens",
            "TestExplorerSelection",
            "TestExplorerColours",
            "TestExplorerImageCache::test_a_click_on_a_point_moves_the_grid_to_it_and_a"
            "_double_click_fetches_it",
            "TestExplorerImageCache::test_the_plot_keeps_its_axis_ranges_when_grid"
            "_letters_are_put_on_it",
            "TestExplorerRedraws",
            "TestTiltSeriesExplorer",
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_page.py::TestTrajectoryCreatorJourneys::",
        normal=[
            "test_a_particle_double_clicked_on_a_zoomed_plot_is_added_and_the_zoom"
            "_stays",
        ],
        long=[
            "test_the_page_as_it_opens_then_slices_and_colours",
            "test_the_direct_tab",
            "test_points_added_along_the_direct_line",
            "test_other_axes_keep_the_direct_tab",
            *(
                "test_other_axes_chosen_while_points_are_added_show_the_waypoints_on"
                f"_them[{how}]"
                for how in ("graph-succeeds", "line-fails")
            ),
            # Particle sets taken off on the run trained here, where the particles
            # nearest PC1 samples are often k-means centres too.
            *(
                "test_a_particle_set_taken_off_while_points_are_added_stays_off"
                f"[{case}-{how}-the fixture run]"
                for case in ("Other, it succeeds", "PC1, it succeeds", "PC1, it fails")
                for how in ("graph", "line")
            ),
            *(
                "test_pc1_taken_off_with_nothing_else_chosen_leaves_no_volume"
                f"[{when}-the fixture run]"
                for when in ("owed", "rendered")
            ),
            # One drawing again of each kind, each with another viewer.
            *(
                "test_the_plot_drawn_again_while_points_are_added_keeps_the_volumes"
                f"_in_place[{case}]"
                for case in (
                    "line, another colour-chimerax",
                    "graph, other axes-vtk",
                    "line, other axes-slice",
                )
            ),
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_no_pc1_volumes.py::TestARunWithoutItsPc1Volumes::",
        long=[
            "test_a_viewer_chosen_in_the_direct_tab_shows_the_decode_back_here[vtk]",
            "test_a_viewer_kept_through_a_reset_shows_the_decoded_volumes"
            "[vtk-decoded]",
            "test_a_viewer_kept_through_a_reset_shows_the_decoded_volumes"
            "[vtk-typed_after]",
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_order.py::",
        long=[
            "TestDecodedVolumesFollowTheVisitOrder::test_the_waypoint_tab_after_a_point"
            "_of_the_decoded_line_moved",
            "TestWaypointVolumesFollowTheVisitOrder::test_volumes_rendered_first_are"
            "_reordered_with_the_waypoints",
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_overlaps.py::TestTheIsoLevelIsTheFirstVolumes::",
        long=[
            "test_after_a_typed_path_the_waypoint_tab_is_drawn_at_its_first_volumes"
            "_level[3-D viewer first]"
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_viewers.py::TestTheInteractiveViewers::",
        normal=["test_the_3d_viewer"],
        long=[
            "test_reset_view_undoes_an_orbit_of_the_3d_viewer",
            "test_back_from_a_chimerax_viewer_without_images_the_volume_is_as_it_was"
            "_left",
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_viewers.py::TestThePanelShowsTheChosenViewer::",
        long=[
            "test_through_the_three_viewers",
            "test_a_viewer_kept_through_a_new_path_shows_its_volumes[vtk-reset]",
            "test_a_viewer_kept_through_a_new_path_shows_its_volumes[vtk-pc2]",
            "test_a_viewer_kept_through_a_reset_of_decoded_waypoints"
            "[vtk-before_the_decode]",
            "test_a_viewer_kept_through_a_reset_of_decoded_waypoints[vtk-after_it]",
            "test_a_viewer_chosen_during_decode_and_render_stays[typed-vtk]",
            "test_a_viewer_chosen_during_decode_and_render_stays[rendered-vtk]",
            "test_the_3d_viewer_chosen_while_an_end_volume_loads_stays",
            "test_the_3d_viewer_chosen_while_decoded_volumes_load_shows_them",
            "test_the_3d_viewer_chosen_while_catalog_volumes_load_stays",
            "test_the_3d_viewer_chosen_while_catalog_volumes_fail_stays",
        ],
    ),
    **_tiers(
        "test_dashboard_trajectory_viewers.py::",
        long=[
            "TestFailuresAreShown::test_volumes_a_viewer_cannot_load_leave_it_at_rest"
            f"[{when}-vtk]"
            for when in ("decoded for it", "chosen after a decode")
        ]
        + ["TestRenderedVolumes::test_the_gif_dialog"],
    ),
    **_tiers(
        "test_dashboard_controls.py::TestEveryPageAsTheBrowserShowsIt::",
        normal=[
            f"test_a_pointer_reaches_each_control[{page}]"
            for page in ("/latent-3d", "/explorer", "/trajectory")
        ],
    ),
}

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


def counts(*fast: int, more: str = "normal") -> list:
    """``COUNTS`` as the parameters of a test, each in its tier: the counts ``fast``
    names in --fast, one GPU otherwise in --normal, and more GPUs in the tier ``more``.
    A parameter's tier is its own mark: a mark of the function would not tell its
    parameters apart.
    """
    return [
        pytest.param(
            gpus,
            id=_gpus_id(gpus),
            marks=pytest.mark.gpu_tier(
                "fast" if gpus in fast else "normal" if gpus == 1 else more
            ),
        )
        for gpus in COUNTS
    ]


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
    wrappers run in this process around the real functions: the decode workers get only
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
    """The GPUs on which the decode workers of this process hold memory."""
    return {gpu for gpus in gpus_by_decode_worker().values() for gpu in gpus}


def gpus_by_decode_worker() -> dict:
    """For each decode worker of this process that holds GPU memory, the GPUs it holds
    it on, as nvidia-smi lists them (a worker keeps its GPU until it ends). It must list
    one of them at least: in a container with PIDs of its own it lists none, and which
    GPU decoded what cannot be read here.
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
    workers = set(decode_workers.pids().values())

    if workers and not workers & set(held):
        raise AssertionError(
            f"nvidia-smi lists no GPU memory of a decode worker {sorted(workers)}: in "
            "a container it cannot see its processes, nor which GPU decoded what"
        )

    return {
        pid: {visible[uuid] for uuid in uuids if uuid in visible}
        for pid, uuids in held.items()
        if pid in workers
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

    @pytest.mark.gpu_tier("fast")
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

    @pytest.mark.gpu_tier("fast")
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

    @pytest.mark.gpu_tier("fast")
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

    @pytest.mark.gpu_tier("long")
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
            out, total = payloads(*args, **kwargs)
            for v in out:
                sent.append(
                    (v["D"], v["source_D"], v["downsample"], len(v["volume_b64"]))
                )

            return out, total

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

    @pytest.mark.gpu_tier("fast")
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

    @pytest.mark.gpu_tier("normal")
    def test_a_page_that_decodes_has_each_gpus_worker_ready_for_its_first_path(
        self, client, centres, monkeypatch: pytest.MonkeyPatch, record_property
    ):
        """The trajectory creator opens: the decode worker of each GPU starts, and
        imports what a decode imports. The page's first path, whose options are worked
        out afresh, then waits for no worker: it takes longer than the next by less
        than the workers took to get ready (on two H100s 0.9 s, against 2.5 s; with no
        worker started as the page opened, 5.9 s).
        """
        rows, _ = centres
        monkeypatch.setattr(particle_explorer, "_OPTIONS_OF_RUNS", {})
        decode_workers.stop()
        seconds = {}
        with decoding_on(GPUS):
            started = time.monotonic()
            opened = client.get("/trajectory").status_code
            until_workers_ready(TIMEOUT_MS / 1000)
            seconds["the workers got ready"] = time.monotonic() - started
            ready = decode_workers.pids()
            for job in ("first", "next"):
                started = time.monotonic()
                ask(client, "trajectory_volumes", **through(rows, job=job))
                seconds[f"the {job} path"] = time.monotonic() - started
            same = decode_workers.pids() == ready
        for step, took in seconds.items():
            record_property(f"a page that decodes opens: {step} (s)", round(took, 2))
        waited = seconds["the first path"] - seconds["the next path"]

        assert {
            "page": opened,
            "workers ready": sorted(ready),
            "the same workers": same,
            "the first path waited for a worker": (
                waited >= seconds["the workers got ready"]
            ),
        } == {
            "page": 200,
            "workers ready": list(range(GPUS)),
            "the same workers": True,
            "the first path waited for a worker": False,
        }

    @pytest.mark.parametrize("gpus", counts(1, GPUS))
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

    @pytest.mark.parametrize("gpus", counts(GPUS))
    def test_a_path_decoded_on_gpus_is_the_path_decoded_on_one(
        self, client, centres, analysed, analysed_files, one_gpu_path, gpus, tmp_path
    ):
        """Each GPU decodes a share (as many GPUs as the nine points can keep busy): the
        decode workers of earlier decodes are ended first, as they keep their GPUs.
        Saved, the anchors' files are analyze's own: values, pixel size, box, origin.
        """
        rows, made = centres
        decode_workers.stop()
        with decoding_on(gpus), watched_decodes() as decodes:
            reply = ask(client, "trajectory_volumes", **through(rows))
            workers_on = gpus_of_the_decode_workers()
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
            "GPUs of the workers": set(range(min(9, gpus))),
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

    @pytest.mark.parametrize("gpus", counts(1, GPUS))
    def test_two_paths_decoded_at_once_are_both_shared_out_between_the_gpus(
        self, client, centres, analysed, gpus, record_property
    ):
        """Two pages, or two tabs, may ask at once: the server answers them in two
        threads, and each shares its decode out between the GPUs. On one GPU the second
        path waits for the first (a GPU's worker decodes one at a time).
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
            for thread in threads:
                thread.start()
            for thread in threads:
                thread.join(TIMEOUT_MS / 1000)
            workers = gpus_by_decode_worker()
        record_property(
            f"two paths at once on {_gpus_id(gpus)}: the GPUs of each worker",
            {pid: sorted(held) for pid, held in workers.items()},
        )
        assert [reply and reply[0] for reply in replies] == [200, 200], replies
        assert decodes.shared == ([(5, gpus), (5, gpus)] if gpus > 1 else [])
        for (_, ids), (_, reply) in zip(asked, replies):
            volumes = [volume_of(path) for path in decoded_files(reply)]
            assert as_analyze_made(volumes, [analysed[m] for m in ids]) == [True] * 5

    @pytest.mark.gpu_tier("normal")
    @pytest.mark.skipif(GPUS < 2, reason=TWO_GPUS)
    def test_a_render_between_two_decodes_keeps_the_decode_workers(
        self, client, centres, monkeypatch: pytest.MonkeyPatch, record_property
    ):
        """A decode on all GPUs, a render on 4 CPUs of its volumes (in the render
        processes), a decode of the path reversed: the second decode is given the
        workers of the first. The times are recorded, not compared.
        """
        rows, _ = centres
        for variable in THREAD_VARIABLES:
            monkeypatch.delenv(variable, raising=False)
        decode_workers.stop()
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

    @pytest.mark.gpu_tier("long")
    def test_a_decode_workers_gpu_memory_stays_flat(
        self, client, centres, record_property
    ):
        """On one GPU every decode runs in its worker, which lives as long as the
        dashboard: five paths and five single volumes leave on its GPU what the first
        path and volume left (it gives back what torch keeps for later after each
        call), in the same worker, whose torch has 4 threads.
        """
        rows, _ = centres
        decode_workers.stop()
        workers, memory = [], []
        with decoding_on(1):
            for i in range(5):
                ask(client, "trajectory_volumes", **through(rows, job=f"memory-{i}"))
                ask(client, "volume_viewer/decode", row=int(rows[i]))
                workers.append(decode_workers.pids()[0])
                memory.append(gpu_memory_by_process().get(workers[-1]))
        threads = decode_workers.call(0, worker_calls.facts)["torch threads"]
        record_property(
            "five paths and volumes on one GPU: memory of its worker after each (MiB)",
            memory,
        )
        record_property(
            "five paths and volumes on one GPU: memory of each process (MiB)",
            gpu_memory_by_process(),
        )
        assert {
            "workers": len(set(workers)),
            "memory after each": memory[1:] == [memory[0]] * 4,
            "torch threads": threads,
        } == {"workers": 1, "memory after each": True, "torch threads": 4}


class TestADrgnaiRunOnTheGpus:
    """A ``cryodrgn abinit`` (DRGN-AI) run is decoded with the dashboard's own code, not
    with ``eval_vol``: CI decodes one on the CPU only. On each GPU of a share its
    volumes have to be those of one GPU, of ``eval_vol`` (its branch for such runs), of
    the CPU and of analyze.
    """

    @pytest.mark.parametrize("gpus", counts(more="long"))
    def test_a_path_is_decoded_as_eval_vol_the_cpu_and_analyze_decode_it(
        self, drgnai, drgnai_one_gpu, centres, gpus, tmp_path, record_property, caplog
    ):
        """analyze inverted the run's volumes: so are the decodes, unlike those of
        ``eval_vol`` and of the CPU, which are given no option here.
        """
        rows, _ = centres
        decode_workers.stop()
        app = dash_app.create_app(workdir=drgnai)
        with app.test_client() as flask_client, decoding_on(gpus):
            with watched_decodes() as decodes, options_worked_out_here(caplog) as said:
                started = time.monotonic()
                reply = ask(flask_client, "trajectory_volumes", **through(rows))
                took = time.monotonic() - started
                workers_on = gpus_of_the_decode_workers()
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
            "GPUs of the workers": set(range(min(9, gpus))),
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


def runs_asked(argv: list) -> tuple:
    """The runs of one's own that ``--run PATH`` names (given again for more, or as
    ``--run=PATH``) and the arguments without them: ValueError for a ``--run`` with no
    path after it.
    """
    runs, rest = [], []
    args = iter(argv)
    for arg in args:
        if arg.startswith("--run="):
            runs.append(arg.split("=", 1)[1])
        elif arg == "--run":
            path = next(args, "")

            if not path or path.startswith("-"):
                raise ValueError("--run is given the folder of a run: --run PATH.")

            runs.append(path)
        else:
            rest.append(arg)

    return runs, rest


def why_not_a_run(path: str) -> str | None:
    """Why the dashboard cannot load the run in ``path``; None when it can."""
    try:
        load_experiment(path)
    except Exception as err:  # what the dashboard would say of it
        return f"{path}: {err}"

    return None


def suite_folder() -> str:
    """Where the suite keeps its fixture runs (``gpus<N>``) and its reports:
    ``$CRYODRGN_DASHBOARD_TEST_OUTDIR``, by default ``$TMPDIR/cryodrgn_gpu_suite``.
    """
    default = os.path.join(tempfile.gettempdir(), "cryodrgn_gpu_suite")

    return os.path.abspath(os.environ.get(OUTDIR_ENV) or default)


def fixture_run(folder: str, gpus: int) -> tuple:
    """The trained run of the tests, in ``<folder>/gpus<N>``, and the build of it to
    start (a ``_Build``; None when the run is there): trained the first time on
    ``gpus`` GPUs, then found there by the tests' own fixture
    (``conftest.dashboard_workdir``), which waits for a build under way. A second suite
    started meanwhile waits for it too.
    """
    os.environ[OUTDIR_ENV] = os.path.join(folder, f"gpus{gpus}")
    os.environ[DASHBOARD_FIXTURE_GPUS_ENV] = str(gpus)
    workdir = os.path.join(os.environ[OUTDIR_ENV], _DASHBOARD_FIXTURE_SUBDIR)

    if not _dashboard_is_usable_workdir(workdir):
        return workdir, _Build(workdir, gpus)

    try:
        return dashboard_fixture_run(workdir, gpus), None
    except RuntimeError as failed:  # trained on another number of GPUs
        sys.exit(str(failed))


class _Build(threading.Thread):
    """The fixture run built while the suite starts: pytest collects, Chromium starts
    and the tests that need no run go on meanwhile; the tests' fixture of the run takes
    the build's lock, and so waits for it. The environment is set before it starts.
    """

    def __init__(self, workdir: str, gpus: int) -> None:
        super().__init__(name="the fixture run's build")
        self.workdir, self.gpus = workdir, gpus
        self.seconds, self.failed = 0.0, None

    def run(self) -> None:
        started = time.monotonic()
        try:
            dashboard_fixture_run(self.workdir, self.gpus)
        except RuntimeError as failed:  # the tests' fixture tries again, and says so
            self.failed = str(failed)
        finally:
            self.seconds = time.monotonic() - started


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


# The suite's files beside this one, collected when they are there: its own tests,
# those of the real ChimeraX where it runs, those of the runs given with ``--run``.
OWN_FILES = ("gpu_suite.py", "gpu_suite_server.py", "gpu_suite_pages.py")
CHIMERAX_TESTS = "gpu_suite_chimerax.py"
RUNS_TESTS = "gpu_suite_runs.py"

# The runs given with ``--run`` (absolute, os.pathsep-separated), for ``RUNS_TESTS``.
RUNS_ENV = "CRYODRGN_GPU_SUITE_RUNS"

# A plugin of its own (``-p``), which pytest-xdist's workers load too.
PLUGIN = "tests.dashboard.gpu_suite_plugin"


def chimerax_version(program: str, folder: str) -> str:
    """The line of its version that ``program --version`` prints, "" when it prints
    none: asked once for each install of ChimeraX (it takes 3 to 11 s), then kept in
    ``<folder>/chimerax.json`` under the program's real path, size and time of change.
    """
    real = os.path.realpath(shutil.which(program) or program)
    try:
        stat = os.stat(real)
    except OSError:
        return ""

    key = f"{real} {stat.st_size} {stat.st_mtime_ns}"
    kept = os.path.join(folder, "chimerax.json")
    try:
        with open(kept) as fh:
            known = json.load(fh)
    except (OSError, ValueError):
        known = {}

    if key not in known:
        said = _output([program, "--version"]).splitlines()
        named = [line.strip() for line in said if "ChimeraX version" in line]

        if not named:
            return ""

        known[key] = named[0]
        os.makedirs(folder, exist_ok=True)
        with open(f"{kept}.{os.getpid()}", "w") as fh:
            json.dump(known, fh, indent=1)
        os.replace(f"{kept}.{os.getpid()}", kept)

    return known[key]


def real_chimerax(argv: list, folder: str) -> tuple:
    """Whether the tests of the real ChimeraX run (``CHIMERAX_TESTS``), why, and the
    arguments without ``--chimerax`` and ``--no-chimerax``: they run where ChimeraX runs
    (``CHIMERAX_PATH``; its version is kept in ``folder``) and ``Xvfb`` is on the PATH
    and can choose a display of its own (``-displayfd``, as the dashboard starts it),
    unless ``--no-chimerax``; ``--chimerax`` makes a machine without them an error.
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
        named = chimerax_version(program, folder)
        why = None if named else f"{program} does not run"

    if not why and not shutil.which("Xvfb"):
        why = "no Xvfb on the PATH"

    if not why:
        told = subprocess.run(
            [shutil.which("Xvfb"), "-help"], capture_output=True, text=True, timeout=60
        )

        if "-displayfd" not in told.stdout + told.stderr:
            why = "an Xvfb that cannot choose a display of its own (no -displayfd)"

    return (not why), why or f"on ({program}, {named})", rest


def collected(on: bool, runs: list) -> tuple:
    """What pytest is given to collect: the suite's files that are there (the real
    ChimeraX's when ``on``, those of the runs given when there are ``runs``) and the
    entries of ``OTHER_FILES`` that name no others' tests, each file's together; and
    pytest's ``python_files``, which makes it collect the suite's files even when a
    folder that holds them is named.
    """
    here = os.path.join(ROOT, "tests", "dashboard")
    names = [name for name in OWN_FILES if os.path.isfile(os.path.join(here, name))]
    later = [
        name
        for name, wanted in ((CHIMERAX_TESTS, on), (RUNS_TESTS, runs))
        if wanted and os.path.isfile(os.path.join(here, name))
    ]
    entries = to_collect(OTHER_FILES)
    files = list(dict.fromkeys(entry.split("::")[0] for entry in entries))
    entries.sort(key=lambda entry: files.index(entry.split("::")[0]))
    paths = [os.path.join(here, name) for name in names + entries + later]

    return paths, " ".join(["test_*.py", "*_test.py", *names, *later])


def _started() -> float:
    """When this process started (s since the epoch); without psutil, now."""
    try:
        import psutil

        return psutil.Process().create_time()
    except Exception:
        return time.time()


def main(argv: list) -> int:
    """Run the suite (see the module's docstring): pytest's exit status. 1 also when a
    test skipped, or when the fixture run could not be built or was trained otherwise;
    2 when there is no GPU to run it on, for two tiers, for a run given with ``--run``
    that the dashboard cannot load, when ``-n`` names no number or more workers than the
    machine has GPUs, when pytest starts another number of workers (pytest says 2 too
    when it is interrupted), or when ``--chimerax`` finds no ChimeraX; 4 (pytest's usage
    error) when a test is in no tier.
    """
    started = _started()

    if not GPUS or torch_cuda_reports_available_but_broken():
        print("The dashboard's GPU suite needs a CUDA GPU that PyTorch can run on.")

        return 2

    default = not any(f"--{tier}" in argv for tier in TIERS)
    try:
        tier, argv = tier_asked(argv)
        runs, argv = runs_asked(argv)
    except ValueError as err:
        print(err)

        return 2

    unloadable = [why for why in map(why_not_a_run, runs) if why]

    if unloadable:
        print(
            "The dashboard cannot load a run given with --run:", *unloadable, sep="\n  "
        )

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
    # checkout too; the decode workers take this process's sys.path anyway.
    os.environ["PYTHONPATH"] = os.pathsep.join(
        p for p in (ROOT, os.environ.get("PYTHONPATH")) if p
    )
    os.environ[TIER_ENV] = tier
    os.environ[OTHER_FILES_ENV] = json.dumps(
        {f"tests/dashboard/{entry}": t for entry, t in OTHER_FILES.items()}
    )
    os.environ.pop(RUNS_ENV, None)

    if runs:
        os.environ[RUNS_ENV] = os.pathsep.join(os.path.abspath(r) for r in runs)

    folder = suite_folder()
    workdir, build = fixture_run(folder, asked)

    if build:  # the environment is set: nothing changes it while the build reads it
        build.start()

    chimerax_asked = "--chimerax" in argv
    on, why, argv = real_chimerax(argv, os.path.join(folder, "reports"))

    if not on and chimerax_asked:
        print(f"The real ChimeraX was asked for (--chimerax), but: {why}.")

        if build:  # the run is there for the next time
            build.join()

        return 2

    gpus = ", ".join(f"{i}: {torch.cuda.get_device_name(i)}" for i in range(GPUS))
    header = machine(why)
    print(
        f"{'tier':<28}--{tier}{' (the default)' * default}: {TIER_SECONDS[tier]} s "
        "with one worker and the fixture run kept"
    )
    print(f"{'GPUs':<28}{gpus} (torch {torch.__version__}, CUDA {torch.version.cuda})")
    print(f"{'cryodrgn':<28}{os.path.dirname(cryodrgn.__file__)}")

    if build:
        print(
            f"{'fixture run':<28}{workdir}: built on {dashboard_devices(asked)} while "
            "the suite starts, or by the suite that builds it (about 25 s)"
        )
    else:
        trained = dashboard_devices(dashboard_trained_on(workdir))
        print(f"{'fixture run':<28}{workdir}, trained on {trained}")

    if runs:
        print(f"{'runs (--run)':<28}{os.environ[RUNS_ENV]}")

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
    report = Report(
        header,
        os.path.join(folder, "reports"),
        tier=tier,
        gpus=GPUS,
        workers=asked,
        started=started,
    )
    paths, python_files = collected(on, runs)
    status = pytest.main(
        [*paths, "-o", f"python_files={python_files}", "-p", PLUGIN, *argv],
        plugins=[skips, report, _Workers(asked)],
    )
    joined = time.monotonic()

    if build:
        build.join()

        if build.failed:
            print(f"Building the fixture run failed:\n{build.failed}")

    waited = time.monotonic() - joined

    if report.phases:
        report.close(
            built=build.seconds if build else None,
            waited_after=waited,
            apart=(f"tests/dashboard/{RUNS_TESTS}",),
        )

    if status == 0 and skips.skipped:
        print("Skipped on a machine with GPUs:", *skips.skipped, sep="\n  ")

        return 1

    return int(status)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
