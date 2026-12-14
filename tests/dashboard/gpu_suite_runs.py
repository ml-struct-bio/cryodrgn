"""The GPU suite on real runs, named with ``gpu_suite.py --run PATH`` (more than one
``--run`` for more runs), which the script passes on in ``CRYODRGN_GPU_SUITE_RUNS``
(paths separated by ``os.pathsep``): it collects this file only then, and CI never
does (it collects ``test_*.py`` files only). Nothing is written into a run.

- The options analyze made a run's volumes with are worked out again, from a decode on
  the first GPU of the point of one of its volumes, and reproduce that volume.
- Its k-means centres, decoded on one GPU and on all of them, are analyze's files: the
  same pixel size, box and origin, and values within ``REPRODUCED_RTOL`` of analyze's as
  a root mean square (analyze ran on other GPUs, and with other versions).
- In the long tier, journeys on the run: latent-3D draws every particle and turns; the
  explorer's grid of four particles is decoded on the GPUs and drawn; the trajectory
  creator draws the PC1 volumes of analyze's catalog in ChimeraX, each in its slot, and
  in the 3-D viewer, then a path through k-means centres decoded on the GPUs.
"""

import os
import time

import numpy as np
import pytest

from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import particle_explorer
from cryodrgn.dashboard.analyze_volume_options import (
    REPRODUCED_RTOL,
    analyze_volume_probe,
)
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import (
    discover_analyze_volume_catalog,
    discover_analyze_volume_markers,
)
from cryodrgn.mrcfile import MRCHeader

from tests.dashboard.conftest import dashboard_live_server
from tests.dashboard.gpu_suite import (
    GPUS,
    _gpus_id,
    _is_the_decode,
    chimerax,
    decoded_files,
    decoding_on,
    exp,
    followed,
    header_of,
    options_worked_out_here,
    run,
    through,
    volume_of,
)
from tests.dashboard.gpu_suite_support import rms_gap
from tests.dashboard.interface_pages.explorer import ExplorerPage
from tests.dashboard.interface_pages.latent3d import Latent3dPage
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.stand_ins import catalog_identity, read_render
from tests.dashboard.trajectory_support import ask
from tests.dashboard.volumes_support import shown

# The fixtures of ``gpu_suite.py`` this file uses.
__all__ = ["chimerax", "exp", "run"]

RUNS_ENV = "CRYODRGN_GPU_SUITE_RUNS"
RUNS = [path for path in os.environ.get(RUNS_ENV, "").split(os.pathsep) if path]

# The k-means centres a path of the trajectory creator goes through.
PATH_CENTRES = 5

# How long a page of a real run may take to come to rest: the explorer's first images of
# a tilt-series run wait for its star file to be read (142 s for 46,765 particles).
PAGE_TIMEOUT_MS = 600_000


def _named(path: str) -> str:
    return os.path.basename(os.path.normpath(path))


@pytest.fixture(scope="module", params=RUNS, ids=_named)
def real(request) -> dict:
    """A run named with ``--run``, as the dashboard loads it: its name, the plot rows
    of the particles at its k-means centres and the catalog ids of their volumes, in
    the order of analyze's volumes, and analyze's volume files by catalog id.
    """
    loaded = load_experiment(request.param)
    markers = sorted(
        (m for m in discover_analyze_volume_markers(loaded) if m["kind"] == "kmeans"),
        key=lambda marker: int(marker["vol_id"].split(":")[1]),
    )

    return {
        "path": request.param,
        "name": _named(request.param),
        "exp": loaded,
        "rows": [int(m["plot_row"]) for m in markers],
        "ids": [m["vol_id"] for m in markers],
        "files": {
            entry["id"]: entry["path"]
            for entry in discover_analyze_volume_catalog(loaded)
        },
    }


@pytest.fixture(scope="module")
def real_url(real, chimerax):
    with dashboard_live_server(real["path"]) as url:
        yield url


class TestARealRunDecodedAsAnalyzeMadeIt:
    """The volumes of a real run, decoded as a page asks for them on the machine's
    GPUs, are those analyze made of the same points: its options are worked out again,
    and its k-means centres come out as its files.
    """

    @pytest.mark.gpu_tier("fast")
    def test_the_options_analyze_made_its_volumes_with_are_reproduced(
        self, real, caplog, record_property
    ):
        loaded = real["exp"]
        run = particle_explorer.DecodeRun(
            loaded.workdir,
            int(loaded.epoch),
            int(loaded.z.shape[1]),
            loaded.train_configs,
        )
        started = time.monotonic()
        with options_worked_out_here(caplog) as said:
            options = particle_explorer.volume_options_of(loaded, run)
        took = time.monotonic() - started
        volume = analyze_volume_probe(loaded.analyze_dir, first=(loaded.kmeans_dir,))[0]
        name = real["name"]
        record_property(
            f"{name}: worked out from", os.path.relpath(volume, loaded.workdir)
        )
        record_property(f"{name}: the options decodes follow", options.describe())
        record_property(f"{name}: worked out in (s)", round(took, 2))
        assert {"followed": followed(said), "pixel size": options.apix} == {
            "followed": True,
            "pixel size": MRCHeader.parse(volume).apix,
        }, said

    @pytest.mark.parametrize(
        "gpus",
        [
            pytest.param(n, id=_gpus_id(n), marks=pytest.mark.gpu_tier("fast"))
            for n in sorted({1, GPUS})
        ],
    )
    def test_its_kmeans_centres_are_decoded_as_analyzes_files(
        self, real, chimerax, gpus, record_property
    ):
        made = [real["files"][i] for i in real["ids"]]
        body = through(real["rows"], n_points=0, job=f"kmeans-{gpus}")
        with (
            dash_app.create_app(workdir=real["path"]).test_client() as client,
            decoding_on(gpus),
        ):
            started = time.monotonic()
            reply = ask(client, "trajectory_volumes", **body)
            took = time.monotonic() - started
        files = decoded_files(reply)
        gaps, peaks = [], []
        for path, theirs in zip(files, made):
            volume, theirs = volume_of(path), volume_of(theirs)
            gaps.append(rms_gap(volume, theirs))
            peaks.append(float(np.abs(volume - theirs).max() / np.abs(theirs).max()))

        on = f"{real['name']} on {_gpus_id(gpus)}"
        record_property(f"{on}: k-means centres decoded (s)", round(took, 2))
        record_property(f"{on}: largest RMS gap to analyze's", f"{max(gaps):.2e}")
        record_property(f"{on}: largest gap to analyze's peak", f"{max(peaks):.2e}")
        assert {
            "volumes": len(files),
            "their files": [header_of(path) for path in files],
            "within REPRODUCED_RTOL": [gap < REPRODUCED_RTOL for gap in gaps],
        } == {
            "volumes": len(made),
            "their files": [header_of(path) for path in made],
            "within REPRODUCED_RTOL": [True] * len(made),
        }


class TestTheJourneysOnARealRun:
    """A user on a machine with GPUs opens the pages on a real run of tens of thousands
    of particles. The times are recorded.
    """

    @pytest.mark.gpu_tier("long")
    def test_latent_3d_draws_every_particle_and_turns(
        self, real, browser_page, real_url, record_property
    ):
        browser_page.set_default_timeout(PAGE_TIMEOUT_MS)
        page = Latent3dPage(browser_page, real_url, timeout_ms=PAGE_TIMEOUT_MS)
        started = time.monotonic()
        page.open_with_webgl()
        opened = time.monotonic() - started
        rows = page.points()["row"]
        before = page.state()["scene"]["camera"]
        started = time.monotonic()
        after = page.orbit()
        turned = time.monotonic() - started
        record_property(f"{real['name']}: latent-3D opened (s)", round(opened, 2))
        record_property(f"{real['name']}: latent-3D turned (s)", round(turned, 2))
        assert {
            "particles": sorted(rows),
            "turned": after != before,
            "scene alive": page.state()["scene"]["alive"],
        } == {
            "particles": list(range(len(real["exp"].z))),
            "turned": True,
            "scene alive": True,
        }

    @pytest.mark.gpu_tier("long")
    def test_the_explorers_grid_is_decoded_on_the_gpus_and_drawn(
        self, real, browser_page, real_url, record_property
    ):
        browser_page.set_default_timeout(PAGE_TIMEOUT_MS)
        explorer = ExplorerPage(browser_page, real_url, timeout_ms=PAGE_TIMEOUT_MS)
        started = time.monotonic()
        explorer.open()
        explorer.build_cache(25)
        cached = time.monotonic() - started
        explorer.set_grid_size(2)
        explorer.open_volumes_panel()
        started = time.monotonic()
        generated = explorer.generate_volumes()
        took = time.monotonic() - started
        cells = explorer.grid_images()
        panel = explorer.state()["volumes"]
        explorer.close()
        name = real["name"]
        record_property(f"{name}: explorer open with 25 images (s)", round(cached, 2))
        record_property(
            f"{name}: explorer's grid decoded and drawn (s)", round(took, 2)
        )
        assert generated["status"] == 200, generated["reply"]
        files = decoded_files(generated["reply"])
        assert {
            "cells": len(cells),
            "volumes drawn": shown([read_render(src) for src in cells.values()]),
            "different volumes": len(set(files)),
            "status, working": (panel["status"], panel["working"]),
        } == {
            "cells": 4,
            "volumes drawn": [catalog_identity(path) for path in files],
            "different volumes": 4,
            "status, working": ("", False),
        }

    @pytest.mark.gpu_tier("long")
    def test_the_trajectory_creator_draws_pc1_and_a_path_decoded_on_the_gpus(
        self, real, browser_page, real_url, record_property
    ):
        """The PC1 volumes of analyze's catalog, in ChimeraX and in the 3-D viewer (a
        box larger than its 128 averaged down), then a path through k-means centres,
        decoded on the GPUs and drawn in the 3-D viewer: each slot its own volume.
        """
        browser_page.set_default_timeout(PAGE_TIMEOUT_MS)
        traj = TrajectoryPage(browser_page, real_url, timeout_ms=PAGE_TIMEOUT_MS).open()
        pc1 = [real["files"][f"pc1:{i}"] for i in range(10)]
        traj.decode()
        drawn = shown(traj.shown_volumes(read=read_render))
        traj.choose_viewer("vtk")
        catalog = traj.state("showing", "ready", "error_line")
        catalog_pictures = _each_slot(traj, 10)

        rows = real["rows"][:PATH_CENTRES]
        traj.choose_tab("direct")
        traj.type_anchors(rows)
        started = time.monotonic()
        with browser_page.expect_response(
            _is_the_decode, timeout=PAGE_TIMEOUT_MS
        ) as asked:
            traj.decode()
        traj.settle()
        took = time.monotonic() - started
        reply = asked.value
        assert reply.status == 200, reply.text()
        path = traj.state("showing", "ready", "error_line")
        path_pictures = _each_slot(traj, len(rows))
        files = decoded_files(reply.json())
        made = [real["files"][i] for i in real["ids"][:PATH_CENTRES]]
        record_property(
            f"{real['name']}: a path through {len(rows)} centres decoded and loaded "
            "(s)",
            round(took, 2),
        )
        assert {
            "PC1 in ChimeraX": drawn,
            "PC1 in the 3-D viewer": catalog,
            "PC1 drawn in each slot": [bool(p.std() > 5) for p in catalog_pictures],
            "the path": path,
            "the path drawn in each slot": [bool(p.std() > 5) for p in path_pictures],
            "the path as analyze made it": [
                rms_gap(volume_of(f), volume_of(m)) < REPRODUCED_RTOL
                for f, m in zip(files, made)
            ],
        } == {
            "PC1 in ChimeraX": [catalog_identity(path) for path in pc1],
            "PC1 in the 3-D viewer": {
                "showing": "3d",
                "ready": [True] * 10,
                "error_line": "",
            },
            "PC1 drawn in each slot": [True] * 10,
            "the path": {
                "showing": "3d",
                "ready": [True] * len(rows),
                "error_line": "",
            },
            "the path drawn in each slot": [True] * len(rows),
            "the path as analyze made it": [True] * len(rows),
        }


def _each_slot(traj, slots: int) -> list:
    """A picture of the 3-D viewer at each slot of the slider, from the first on."""
    pictures = []
    for key in ["Home"] + ["ArrowRight"] * (slots - 1):
        traj.slider_key(key)
        traj.settle()
        pictures.append(traj.viewer_picture(after=pictures[-1] if pictures else None))

    return pictures
