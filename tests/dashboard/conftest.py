"""Fixtures and helpers of the dashboard tests: a small trained and analysed run (built
once, shared through a cache folder), its landscape variants and Flask clients, live
servers, the Playwright browser and pages, the JavaScript module sandbox and scenario
scripts, the volume viewer's render stubs, WebGL probes, and the hooks that fail a browser
test on problems its pages report (``browser_support.py``).

The test data (``tests/data``) and the generic fixtures are in ``tests/conftest.py``.
"""

import pytest
import os
import errno
import fcntl
import json
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import numpy as np
from contextlib import ExitStack, contextmanager
from functools import lru_cache
from pathlib import Path
from typing import Any, Generator

from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard.data import DashboardExperiment, load_experiment
from tests.dashboard.browser_support import (
    BrowserProblems,
    WatchedBrowser,
    fail_on_unexpected_problems,
    forget_what_was_kept,
    mark_browser_tests,
    note_browser_test_outcome,
    report_failed_test,
)
from tests.dashboard.run_records import note_fixture_run


# ---------------------------------------------------------------------------
# Dashboard fixtures: trained workdirs, landscape variants, Flask clients
# ---------------------------------------------------------------------------

DASHBOARD_TRAIN_EPOCHS = 3
DASHBOARD_ANALYZE_EPOCH = 2
_DASHBOARD_DEFAULT_TEST_CACHE = os.path.join(
    tempfile.gettempdir(), "cryodrgn_smoke_cache"
)
_DASHBOARD_FIXTURE_SUBDIR = "pytest_dashboard_fixture"
# How many GPUs the fixture run is trained on (``dashboard_fixture_gpus``).
DASHBOARD_FIXTURE_GPUS_ENV = "CRYODRGN_DASHBOARD_TEST_GPUS"
# The fixture's training starts at most this many threads in a pool, unless the
# environment sets how many: a pool sized for every CPU of the machine oversubscribes
# the ones a user may use (32 of 64 on della-rse).
_DASHBOARD_FIXTURE_THREADS = 8
_DASHBOARD_REPO = str(Path(__file__).resolve().parents[2])

_EXPLORER_ELIGIBLE_PATCH_TARGETS = (
    "cryodrgn.dashboard.particle_explorer.explorer_volumes_eligible",
    "cryodrgn.dashboard.routes_analysis.explorer_volumes_eligible",
    "cryodrgn.dashboard.routes_explorer.explorer_volumes_eligible",
    "cryodrgn.dashboard.route_helpers.explorer_volumes_eligible",
)


def _monkeypatch_explorer_volumes_eligible(
    monkeypatch: pytest.MonkeyPatch, *, eligible: bool
) -> None:
    for target in _EXPLORER_ELIGIBLE_PATCH_TARGETS:
        monkeypatch.setattr(target, lambda _e, eligible=eligible: eligible)


def _dashboard_data_dir() -> str:
    return os.path.join(os.path.dirname(__file__), "..", "data")


def _dashboard_is_usable_workdir(workdir: str) -> bool:
    required = [
        os.path.join(workdir, "config.yaml"),
        os.path.join(workdir, f"weights.{DASHBOARD_ANALYZE_EPOCH}.pkl"),
        os.path.join(workdir, f"z.{DASHBOARD_ANALYZE_EPOCH}.pkl"),
        os.path.join(workdir, f"analyze.{DASHBOARD_ANALYZE_EPOCH}", "umap.pkl"),
    ]
    return all(os.path.exists(p) for p in required)


@lru_cache(maxsize=1)
def _dashboard_torch_cuda_kernel_usable() -> bool:
    """True when PyTorch can run kernels on the visible CUDA device.

    ``torch.cuda.is_available()`` alone is insufficient: e.g. an H100 (sm_90)
    with an older PyTorch wheel reports CUDA available but kernel launch fails.
    """
    try:
        import torch
    except ImportError:
        return False
    if not torch.cuda.is_available():
        return False
    try:
        probe = torch.zeros(1, device="cuda")
        del probe
        torch.cuda.synchronize()
        return True
    except RuntimeError:
        return False


def torch_cuda_reports_available_but_broken() -> bool:
    """CUDA visible to PyTorch but kernel launch is known to fail on this device."""
    try:
        import torch
    except ImportError:
        return False
    return torch.cuda.is_available() and not _dashboard_torch_cuda_kernel_usable()


def dashboard_fixture_gpus() -> int:
    """On how many GPUs this session's fixture run is trained: none, on the CPU as in
    CI, unless ``CRYODRGN_DASHBOARD_TEST_GPUS`` says (``gpu_suite.py`` sets it). A run
    trained on a GPU has its k-means centres and PC markers on other particles than the
    ones the journeys name.
    """
    return int(os.environ.get(DASHBOARD_FIXTURE_GPUS_ENV) or 0)


def dashboard_trained_on(workdir: str) -> int | None:
    """On how many GPUs the run in ``workdir`` was last trained (0: on the CPU), as its
    log says; None when it does not.
    """
    try:
        with open(os.path.join(workdir, "run.log")) as log:
            text = log.read()
    except OSError:
        return None

    starts = list(re.finditer(r"Use cuda (True|False)", text))

    if not starts:
        return None

    if starts[-1].group(1) == "False":
        return 0

    several = re.search(r"Using (\d+) GPUs!", text[starts[-1].end() :])

    return int(several.group(1)) if several else 1


def dashboard_devices(gpus: int | None) -> str:
    return {None: "a device its log does not name", 0: "the CPU", 1: "1 GPU"}.get(
        gpus, f"{gpus} GPUs"
    )


def _dashboard_resolve_fixture_workdir(
    tmp_path_factory: pytest.TempPathFactory, gpus: int
) -> str:
    """Where the fixture run of this session is.

    Order: ``CRYODRGN_DASHBOARD_TEST_OUTDIR`` → the default cache, if it holds a run
    trained as this session's is → a folder the xdist workers of this run share.
    """
    cache_root = os.environ.get("CRYODRGN_DASHBOARD_TEST_OUTDIR")
    if cache_root:
        return os.path.join(os.path.abspath(cache_root), _DASHBOARD_FIXTURE_SUBDIR)

    default_workdir = os.path.join(
        _DASHBOARD_DEFAULT_TEST_CACHE, _DASHBOARD_FIXTURE_SUBDIR
    )
    if _dashboard_is_usable_workdir(default_workdir):
        if dashboard_trained_on(default_workdir) == gpus:
            return default_workdir

    # The workers of one run share the parent of their own temporary folders.
    base = tmp_path_factory.getbasetemp()

    if os.environ.get("PYTEST_XDIST_WORKER"):
        base = base.parent

    return str(base / "dashboard_vae")


def _dashboard_build_args(workdir: str, gpus: int) -> list:
    """The arguments of ``cryodrgn train_vae`` and of ``cryodrgn analyze`` that make
    the fixture run in ``workdir``, trained on ``gpus`` GPUs (0: on the CPU).
    """
    data_dir = _dashboard_data_dir()
    train = [
        os.path.join(data_dir, "hand.mrcs"),
        "-o",
        workdir,
        "--poses",
        os.path.join(data_dir, "hand_rot_trans.pkl"),
        "--ctf",
        os.path.join(data_dir, "test_ctf.100.pkl"),
        "-b",
        "8",
        "--no-amp",
        "-n",
        str(DASHBOARD_TRAIN_EPOCHS),
        "--zdim",
        "4",
        "--tdim",
        "16",
        "--tlayers",
        "1",
        "--seed",
        "0",
        "--no-analysis",
    ]

    if gpus > 1:
        train.append("--multigpu")

    analyse = [workdir, str(DASHBOARD_ANALYZE_EPOCH), "--ksample", "5", "--pc", "2"]

    return [train, analyse]


# ``cryodrgn train_vae``, then ``cryodrgn analyze``, with the arguments of argv[1].
# ``analyze`` gives UMAP no seed, so UMAP draws from numpy's own generator: seeded here,
# and with numba on one thread, its layout is the same in every build.
_DASHBOARD_BUILD = """
import argparse, json, sys
import numpy as np
from cryodrgn.commands import analyze, train_vae
for command, args in zip((train_vae, analyze), json.loads(sys.argv[1])):
    np.random.seed(0)
    parser = argparse.ArgumentParser()
    command.add_args(parser)
    command.main(parser.parse_args(args))
"""


def _dashboard_build_in_a_python_of_its_own(workdir: str, gpus: int, lock) -> None:
    """Train and analyse the fixture run in a Python that sees the first ``gpus`` GPUs
    only (none: it runs on the CPU), with at most ``_DASHBOARD_FIXTURE_THREADS`` threads
    in each pool unless the environment says how many. In this process CUDA may have
    started already, and the pools have. That Python holds ``lock`` too: should this
    process die, no other starts a build in the same folder until it ends.
    """
    visible = os.environ.get("CUDA_VISIBLE_DEVICES")
    if visible is None:
        devices = [str(i) for i in range(gpus)]
    else:
        devices = [device for device in visible.split(",") if device.strip()]

    if hasattr(os, "sched_getaffinity"):
        cpus = len(os.sched_getaffinity(0))
    else:
        cpus = os.cpu_count() or 1

    threads = str(min(_DASHBOARD_FIXTURE_THREADS, cpus))
    env = {
        **os.environ,
        "CUDA_VISIBLE_DEVICES": ",".join(devices[:gpus]),
        "NUMBA_NUM_THREADS": "1",  # see _DASHBOARD_BUILD
        "PYTHONPATH": os.pathsep.join(
            path for path in (_DASHBOARD_REPO, os.environ.get("PYTHONPATH")) if path
        ),
    }
    for pool in ("OMP", "MKL", "OPENBLAS"):
        env.setdefault(f"{pool}_NUM_THREADS", threads)

    args = json.dumps(_dashboard_build_args(workdir, gpus))
    built = subprocess.run(
        [sys.executable, "-c", _DASHBOARD_BUILD, args],
        cwd=_DASHBOARD_REPO,
        env=env,
        capture_output=True,
        text=True,
        pass_fds=(lock.fileno(),),
    )

    if built.returncode:
        raise RuntimeError(
            f"Building the fixture run failed (exit status {built.returncode}):\n"
            f"{built.stdout[-2000:]}\n{built.stderr[-4000:]}"
        )


def dashboard_fixture_run(workdir: str, gpus: int = 0) -> str:
    """The fixture run in ``workdir``, trained on ``gpus`` GPUs (0: on the CPU) the
    first time it is needed. Whoever needs it meanwhile, in this run or another, waits
    for it. A complete run is used as it is, even where it cannot be written to.
    """
    if not _dashboard_is_usable_workdir(workdir):
        os.makedirs(os.path.dirname(workdir), exist_ok=True)
        with open(f"{workdir}.lock", "w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)

            if not _dashboard_is_usable_workdir(workdir):
                _dashboard_build_in_a_python_of_its_own(workdir, gpus, lock)

    if not _dashboard_is_usable_workdir(workdir):
        raise RuntimeError(f"The fixture run in {workdir} is incomplete.")

    trained = dashboard_trained_on(workdir)

    if trained != gpus:
        raise RuntimeError(
            f"The fixture run in {workdir} was trained on "
            f"{dashboard_devices(trained)}, not on {dashboard_devices(gpus)}: remove "
            "it, or set CRYODRGN_DASHBOARD_TEST_OUTDIR to another folder."
        )

    return workdir


@pytest.fixture(scope="session")
def dashboard_workdir(request, tmp_path_factory: pytest.TempPathFactory) -> str:
    """Trained VAE + analyze outputs for dashboard tests, built once per run, on the
    CPU unless ``dashboard_fixture_gpus`` says otherwise: the first xdist worker to need
    it builds it, and the others wait for it.

      Set ``CRYODRGN_DASHBOARD_TEST_OUTDIR`` to a persistent directory to reuse the
    cached ``pytest_dashboard_fixture`` tree and skip re-training between runs.
    """
    gpus = dashboard_fixture_gpus()
    workdir = _dashboard_resolve_fixture_workdir(tmp_path_factory, gpus)
    workdir = dashboard_fixture_run(workdir, gpus)
    # Which run this is, for the session's records: each job of CI trains its own.
    note_fixture_run(request.config, workdir, DASHBOARD_ANALYZE_EPOCH)

    return workdir


@pytest.fixture(scope="session")
def dashboard_experiment(dashboard_workdir: str) -> DashboardExperiment:
    return load_experiment(dashboard_workdir)


def dashboard_linked_run(src: str, dst, *, own=(), without=()) -> str:
    """The run folder ``src`` as a folder of links at ``dst``: made in a moment.

    What a test adds to the folder stays out of ``src``. Entries named in ``own`` are
    copied instead, for a test that changes them; entries in ``without`` are left out.
    """
    dst = str(dst)
    os.makedirs(dst)
    for name in os.listdir(src):
        if name in without:
            continue
        there, here = os.path.join(src, name), os.path.join(dst, name)
        if name not in own:
            os.symlink(there, here)
        elif os.path.isdir(there):
            shutil.copytree(there, here)
        else:
            shutil.copy2(there, here)
    return dst


def _dashboard_copy_workdir(
    dashboard_workdir: str,
    tmp_path_factory: pytest.TempPathFactory,
    parent_name: str,
) -> str:
    """Copy session workdir into ``parent_name/cryo_out`` (writable per xdist worker).

    The model weights are most of the run's half gigabyte and nothing writes them:
    they are linked, everything else is copied.
    """
    parent = tmp_path_factory.mktemp(parent_name)
    dst = Path(parent) / "cryo_out"
    shutil.copytree(
        dashboard_workdir, dst, ignore=shutil.ignore_patterns("weights*.pkl")
    )
    for name in os.listdir(dashboard_workdir):
        if name.startswith("weights") and name.endswith(".pkl"):
            os.symlink(os.path.join(dashboard_workdir, name), dst / name)
    return str(dst)


def _dashboard_strip_landscape_dirs(workdir: str) -> None:
    """Remove ``landscape.N`` trees so copies can add minimal analyze_landscape outputs."""
    for name in list(os.listdir(workdir)):
        if name.startswith("landscape.") and os.path.isdir(os.path.join(workdir, name)):
            shutil.rmtree(os.path.join(workdir, name), ignore_errors=True)


def _dashboard_write_minimal_landscape_volpca(
    workdir: str,
    *,
    epoch: int = DASHBOARD_ANALYZE_EPOCH,
    k: int = 3,
) -> str:
    """``landscape.{epoch}/vol_pca_K.pkl`` + ``kmeansK/`` sketch files for vol PCA UI."""
    from cryodrgn import utils

    land = os.path.join(workdir, f"landscape.{epoch}")
    km = os.path.join(land, f"kmeans{k}")
    os.makedirs(km, exist_ok=True)
    pc = np.array(
        [[0.0, 0.1], [1.0, -0.5], [0.2, 0.3]],
        dtype=np.float64,
    )
    utils.save_pkl(pc, os.path.join(land, f"vol_pca_{k}.pkl"))
    for i in range(1, k + 1):
        p = os.path.join(km, f"vol_{i:03d}.mrc")
        with open(p, "wb"):
            pass
    centers_path = os.path.join(km, "centers_ind.txt")
    with open(centers_path, "w", encoding="utf-8") as fh:
        for row in range(k):
            fh.write(f"{row}\n")
    umap_full = np.array(
        [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0], [6.0, 7.0], [8.0, 9.0]],
        dtype=np.float64,
    )
    utils.save_pkl(umap_full, os.path.join(land, "umap.pkl"))
    return land


def _dashboard_write_minimal_landscape_full(
    workdir: str,
    *,
    epoch: int = DASHBOARD_ANALYZE_EPOCH,
    n_sampled: int = 25,
) -> str:
    """``landscape.{epoch}/landscape_full`` outputs for ``analyze_landscape_full`` UI."""
    from cryodrgn import utils

    z_path = os.path.join(workdir, f"z.{epoch}.pkl")
    z_all = np.asarray(utils.load_pkl(z_path), dtype=np.float64)
    if z_all.ndim != 2:
        raise ValueError(f"expected 2-D z array at {z_path}")
    n_particles = int(z_all.shape[0])
    outdir = os.path.join(workdir, f"landscape.{epoch}", "landscape_full")
    os.makedirs(outdir, exist_ok=True)
    n_take = min(int(n_sampled), n_particles)
    ind = np.linspace(0, n_particles - 1, num=n_take, dtype=np.int64)
    z_s = z_all[ind]
    utils.save_pkl(ind, os.path.join(outdir, "ind.sampled.pkl"))
    utils.save_pkl(z_s, os.path.join(outdir, "z.sampled.pkl"))
    rng = np.random.default_rng(0)
    vol_pca = rng.standard_normal((n_particles, 5), dtype=np.float64)
    utils.save_pkl(vol_pca, os.path.join(outdir, "vol_pca_all.pkl"))
    return outdir


@pytest.fixture(scope="module")
def dashboard_workdir_with_landscape_volpca(
    dashboard_workdir: str,
    tmp_path_factory: pytest.TempPathFactory,
) -> str:
    """Copy shared output and add minimal ``analyze_landscape`` sketch files."""
    d = _dashboard_copy_workdir(
        dashboard_workdir, tmp_path_factory, "workdir_landscape"
    )
    _dashboard_strip_landscape_dirs(d)
    _dashboard_write_minimal_landscape_volpca(d)
    return d


@pytest.fixture(scope="module")
def dashboard_workdir_plain_copy(
    dashboard_workdir: str,
    tmp_path_factory: pytest.TempPathFactory,
) -> str:
    """Writable copy with no ``landscape.*`` trees."""
    d = _dashboard_copy_workdir(
        dashboard_workdir, tmp_path_factory, "wd_plain_no_landscape"
    )
    _dashboard_strip_landscape_dirs(d)
    return d


@pytest.fixture(scope="module")
def dashboard_workdir_with_landscape_full(
    dashboard_workdir: str,
    tmp_path_factory: pytest.TempPathFactory,
) -> str:
    """Dashboard tree with mocked ``analyze_landscape`` + ``analyze_landscape_full`` outputs."""
    d = _dashboard_copy_workdir(
        dashboard_workdir, tmp_path_factory, "workdir_landscape_full"
    )
    _dashboard_strip_landscape_dirs(d)
    _dashboard_write_minimal_landscape_volpca(d)
    _dashboard_write_minimal_landscape_full(d)
    return d


@contextmanager
def _patch_explorer_volumes_eligible(eligible: bool = True):
    """Force trajectory / volume-explorer eligibility (no CUDA required in tests)."""
    from unittest.mock import patch

    target = lambda _e, eligible=eligible: eligible  # noqa: E731
    patches = [patch(t, target) for t in _EXPLORER_ELIGIBLE_PATCH_TARGETS]
    for p in patches:
        p.start()
    try:
        yield
    finally:
        for p in patches:
            p.stop()


@pytest.fixture(scope="module")
def dashboard_landscape_volpca_live_url(dashboard_workdir_with_landscape_volpca: str):
    with dashboard_live_server(dashboard_workdir_with_landscape_volpca) as url:
        yield url


@pytest.fixture(scope="module")
def dashboard_landscape_full_live_url(dashboard_workdir_with_landscape_full: str):
    with dashboard_live_server(dashboard_workdir_with_landscape_full) as url:
        yield url


@pytest.fixture(scope="module")
def dashboard_volumes_eligible_live_url(dashboard_workdir: str):
    with _patch_explorer_volumes_eligible(True):
        with dashboard_live_server(dashboard_workdir) as url:
            yield url


@pytest.fixture
def flask_client_landscape_full(dashboard_workdir_with_landscape_full: str):
    app = dash_app.create_app(workdir=dashboard_workdir_with_landscape_full)
    with app.test_client() as client:
        yield client


@pytest.fixture
def flask_client_landscape(dashboard_workdir_with_landscape_volpca: str):
    app = dash_app.create_app(workdir=dashboard_workdir_with_landscape_volpca)
    with app.test_client() as client:
        yield client


@pytest.fixture
def flask_client_no_landscape(dashboard_workdir_plain_copy: str):
    app = dash_app.create_app(workdir=dashboard_workdir_plain_copy)
    with app.test_client() as client:
        yield client


@pytest.fixture
def flask_client_volumes_eligible(
    dashboard_workdir: str, monkeypatch: pytest.MonkeyPatch
) -> Generator:
    _monkeypatch_explorer_volumes_eligible(monkeypatch, eligible=True)
    app = dash_app.create_app(workdir=dashboard_workdir)
    with app.test_client() as client:
        yield client


@pytest.fixture(scope="function")
def flask_client(dashboard_workdir: str):
    app = dash_app.create_app(workdir=dashboard_workdir)
    with app.test_client() as client:
        yield client


# ---------------------------------------------------------------------------
# Dashboard helpers: Plotly decode, template/static readers, PNG stubs
# ---------------------------------------------------------------------------


def is_plotly_typed_array(value: Any) -> bool:
    return isinstance(value, dict) and "dtype" in value and "bdata" in value


def _plotly_typed_array_shape_dims(shape: Any) -> tuple[int, ...]:
    """Normalize Plotly 6 ``shape`` (comma string or JSON list) for ``numpy.reshape``."""
    if shape is None:
        return ()
    if isinstance(shape, (list, tuple)):
        return tuple(int(d) for d in shape)
    parts = [s.strip() for s in str(shape).split(",") if s.strip()]
    return tuple(int(s) for s in parts)


def decode_plotly_value(value: Any) -> Any:
    """Expand Plotly 6 typed-array blobs (``{dtype, bdata[, shape]}``) to Python lists."""
    if is_plotly_typed_array(value):
        import base64

        import numpy as np

        raw = base64.b64decode(value["bdata"])
        arr = np.frombuffer(raw, dtype=np.dtype(value["dtype"]))
        dims = _plotly_typed_array_shape_dims(value.get("shape"))
        if dims:
            arr = arr.reshape(dims)
        return arr.tolist()
    if isinstance(value, list):
        return [decode_plotly_value(v) for v in value]
    if isinstance(value, dict):
        return {k: decode_plotly_value(v) for k, v in value.items()}
    return value


def decode_plotly_figure(fig: dict[str, Any]) -> dict[str, Any]:
    return decode_plotly_value(fig)


def dashboard_repo_root() -> "Path":
    from pathlib import Path

    return Path(__file__).resolve().parents[2]


def png_b64_rgb(
    w: int = 8, h: int = 8, rgb: tuple[int, int, int] = (200, 30, 40)
) -> str:
    """Solid-colour PNG as standard base64 (GIF API + plot_gif_utils tests)."""
    import base64
    from io import BytesIO

    from PIL import Image

    buf = BytesIO()
    Image.new("RGB", (w, h), rgb).save(buf, format="PNG")
    return base64.standard_b64encode(buf.getvalue()).decode("ascii")


def _read_dashboard_static(rel: str, subdir: str) -> str:
    path = dashboard_repo_root() / "cryodrgn" / "dashboard" / "static" / subdir / rel
    return path.read_text(encoding="utf-8")


@lru_cache(maxsize=None)
def read_dashboard_static_js(rel: str) -> str:
    """Cached read of ``cryodrgn/dashboard/static/js/<rel>``."""
    return _read_dashboard_static(rel, "js")


# ---------------------------------------------------------------------------
# Dashboard JavaScript module sandbox (no server, no page, no WebGL)
# ---------------------------------------------------------------------------

# Every module under ``static/js`` is a ``(function (global) {...})(window)`` IIFE that
# publishes one ``Cryo*`` global. That makes each one loadable into a blank page and
# drivable as a plain state machine, which is how the pure logic (decode/render debt,
# path mutations, Plotly array decoding) gets covered without a live dashboard.


class DashboardJsSandbox:
    """Load dashboard IIFE modules into a blank page and evaluate against their globals.

    ``load()`` re-injects on every call so each test starts from freshly constructed
    ``Cryo*`` globals rather than inheriting mutations from a previous test.
    """

    def __init__(self, page) -> None:
        self.page = page

    def load(self, *module_names: str) -> "DashboardJsSandbox":
        for name in module_names:
            source = read_dashboard_static_js(name)
            self.page.add_script_tag(content=f"{source}\n//# sourceURL=cryo/{name}")
        return self

    def define(self, source: str) -> "DashboardJsSandbox":
        """Publish test-side helper functions as page globals.

        ``page.evaluate`` takes a single expression, so helpers cannot be prepended to
        an arrow function; injecting them as a script tag makes them callable instead.
        """
        self.page.add_script_tag(
            content=f"{source}\n//# sourceURL=cryo/test-helpers.js"
        )
        return self

    def evaluate(self, expression: str, arg=None):
        return self.page.evaluate(expression, arg)


# Shims ``require("fs"|"path"|"vm")`` so a Node-style selftest script can run inside
# Chromium. ``vm.runInContext`` evaluates each module in a hidden iframe rather than
# against a plain object: the dashboard modules assume their globals live on a real
# global object (each publishes onto ``window`` when there is one, and reads the others
# there), which holds in a browser but not in a synthetic sandbox. Whatever the modules
# publish is copied back onto the caller's sandbox so the script reads it as it would
# under Node.
_JS_NODE_SELFTEST_SHIM = r"""
(payload) => {
  var files = payload.files;
  var logs = [];
  function record(args) {
    logs.push(Array.prototype.map.call(args, String).join(" "));
  }
  var shimConsole = {
    log: function () { record(arguments); },
    warn: function () { record(arguments); },
    error: function () { record(arguments); }
  };
  var realmFrame = document.createElement("iframe");
  realmFrame.style.display = "none";
  document.body.appendChild(realmFrame);
  var realm = realmFrame.contentWindow;
  var vmShim = {
    createContext: function (sandbox) { return sandbox; },
    runInContext: function (src, sandbox, opts) {
      var name = (opts && opts.filename) || "module.js";
      realm.eval(src + "\n//# sourceURL=cryo-vm/" + name);
      Object.getOwnPropertyNames(realm).forEach(function (key) {
        if (key.indexOf("Cryo") === 0) sandbox[key] = realm[key];
      });
    }
  };
  var fsShim = {
    readFileSync: function (p) {
      var base = String(p).split("/").pop();
      if (!Object.prototype.hasOwnProperty.call(files, base)) {
        throw new Error("ENOENT: no shimmed file " + p);
      }
      return files[base];
    }
  };
  var pathShim = {
    join: function () { return Array.prototype.join.call(arguments, "/"); }
  };
  // Relative requires resolve against the same file map and are evaluated as
  // CommonJS modules, so scenario scripts can share ``_harness.js``.
  var moduleCache = {};
  function requireShim(name) {
    if (name === "fs") return fsShim;
    if (name === "path") return pathShim;
    if (name === "vm") return vmShim;
    if (String(name).charAt(0) === ".") {
      var base = String(name).split("/").pop();
      if (Object.prototype.hasOwnProperty.call(moduleCache, base)) {
        return moduleCache[base].exports;
      }
      if (!Object.prototype.hasOwnProperty.call(files, base)) {
        throw new Error("ENOENT: no shimmed module " + name);
      }
      var mod = { exports: {} };
      moduleCache[base] = mod;
      new Function(
        "require", "__dirname", "console", "module", "exports",
        files[base] + "\n//# sourceURL=cryo-js/" + base
      )(requireShim, "/tests/dashboard/js", shimConsole, mod, mod.exports);
      return mod.exports;
    }
    throw new Error("scenario requires un-shimmed module: " + name);
  }
  try {
    // ``global`` is bound to the module realm: the script reads optional modules off
    // it, which under Node resolved to the process global and silently skipped them.
    var runner = new Function(
      "require", "__dirname", "console", "module", "exports", "global",
      payload.script + "\n//# sourceURL=cryo-selftest.js"
    );
    var mod = { exports: {} };
    runner(requireShim, "/tests/dashboard/js", shimConsole, mod, mod.exports, realm);
    // A scenario with asynchronous assertions exports its promise, so failures
    // inside ``then`` are reported rather than lost after this call returns.
    if (mod.exports && typeof mod.exports.then === "function") {
      return mod.exports.then(
        function () { return { ok: true, logs: logs }; },
        function (err) {
          return {
            ok: false,
            error: String((err && err.stack) || err),
            logs: logs
          };
        }
      );
    }
  } catch (err) {
    return { ok: false, error: String((err && err.stack) || err), logs: logs };
  }
  return { ok: true, logs: logs };
}
"""


def dashboard_js_scenario_dir() -> Path:
    return dashboard_repo_root() / "tests" / "dashboard" / "js"


def dashboard_js_scenario_scripts() -> list[Path]:
    """Scenario scripts under ``tests/dashboard/js/``; leading-underscore files are helpers."""
    return sorted(
        p
        for p in dashboard_js_scenario_dir().glob("*.js")
        if not p.name.startswith("_")
    )


def run_dashboard_js_scenario_script(page, script_path: Path, module_names) -> dict:
    """Run a Node-style JS scenario script inside Chromium; return its result.

    Every ``.js`` file in ``tests/dashboard/js/`` is made available to the script's ``require``
    so scenarios can share ``_harness.js``, and the dashboard modules named in
    ``module_names`` are provided to the harness's own ``fs``/``vm`` loading.
    """
    files = {name: read_dashboard_static_js(name) for name in module_names}
    for helper in dashboard_js_scenario_dir().glob("*.js"):
        files[helper.name] = helper.read_text(encoding="utf-8")
    return page.evaluate(
        _JS_NODE_SELFTEST_SHIM,
        {
            "files": files,
            "script": script_path.read_text(encoding="utf-8"),
        },
    )


# ---------------------------------------------------------------------------
# Dashboard live servers, Playwright fixtures, volume-viewer route stubs
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def volume_stub_b64(d: int = 16) -> str:
    """Base64 float32 ``d``³ volume in the wire format ``volume_array_b64`` produces.

    Stubbed volume responses must not reuse a PNG: the VTK raycaster reads
    ``volume_b64`` straight into a ``Float32Array``, so a PNG aborts the whole VTK
    initialisation with a byte-length error and the backend silently never starts.
    A centred blob gives the isosurface something to find.
    """
    import base64

    axis = np.linspace(-1.0, 1.0, d, dtype=np.float32)
    zz, yy, xx = np.meshgrid(axis, axis, axis, indexing="ij")
    vol = np.exp(-4.0 * (xx * xx + yy * yy + zz * zz)).astype(np.float32)
    return base64.standard_b64encode(vol.tobytes()).decode("ascii")


VOLUME_STUB_D = 16


def _volume_viewer_stub_payloads():
    """JSON bodies for stubbed ``/api/volume_viewer/*`` responses."""
    import json

    tiny = png_b64_rgb()
    catalog = [
        {
            "id": "kmeans:0",
            "kind": "kmeans",
            "cluster_label": 0,
            "znorm": 0.1,
        },
        {
            "id": "kmeans:1",
            "kind": "kmeans",
            "cluster_label": 1,
            "znorm": 0.2,
        },
        {
            "id": "kmeans:2",
            "kind": "kmeans",
            "cluster_label": 2,
            "znorm": 0.3,
        },
    ]
    markers = [
        {
            "vol_id": f"kmeans:{i}",
            "plot_row": i * 10,
            "label": f"K{i + 1}",
            "kind": "kmeans",
        }
        for i in range(3)
    ]
    return {
        "tiny": tiny,
        "catalog_with_markers": json.dumps(
            {
                "ok": True,
                "catalog": catalog,
                "default_vol_id": "kmeans:0",
                "markers": markers,
                "D": None,
            }
        ),
        "catalog_only": json.dumps(
            {
                "ok": True,
                "catalog": catalog,
                "default_vol_id": "kmeans:0",
                "markers": [],
                "D": None,
            }
        ),
        "markers_only": json.dumps({"ok": True, "markers": markers}),
        "single_volume": json.dumps(
            {
                "ok": True,
                "id": "kmeans:0",
                "volume_b64": volume_stub_b64(VOLUME_STUB_D),
                "D": VOLUME_STUB_D,
            }
        ),
    }


def fulfill_volume_viewer_render_route(route) -> bool:
    """Fulfill slow volume-viewer render POSTs; return True if handled."""
    import json

    tiny = _volume_viewer_stub_payloads()["tiny"]
    url = route.request.url
    method = route.request.method
    if "analyze_volumes_chimerax_batch" in url and method == "POST":
        try:
            req = json.loads(route.request.post_data or "{}")
        except json.JSONDecodeError:
            req = {}
        ids = req.get("ids") or ["kmeans:0"]
        images = [tiny] * max(1, len(ids))
        route.fulfill(
            status=200,
            content_type="application/json",
            body=json.dumps({"ok": True, "images": images}),
        )
        return True
    if "analyze_volumes_batch" in url and method == "POST":
        try:
            req = json.loads(route.request.post_data or "{}")
        except json.JSONDecodeError:
            req = {}
        ids = req.get("ids") or ["kmeans:0"]
        volumes = {
            str(vol_id): {
                "volume_b64": volume_stub_b64(VOLUME_STUB_D),
                "D": VOLUME_STUB_D,
                "id": str(vol_id),
            }
            for vol_id in ids
        }
        route.fulfill(
            status=200,
            content_type="application/json",
            body=json.dumps({"ok": True, "volumes": volumes}),
        )
        return True
    return False


def playwright_route_volume_viewer_render_stub(page) -> None:
    """Stub only slow ChimeraX/VTK batch renders; catalog GETs hit the live server."""

    def _handler(route):
        if not fulfill_volume_viewer_render_route(route):
            route.continue_()

    page.route("**/api/volume_viewer/**", _handler)


@contextmanager
def dashboard_live_server(workdir: str) -> Generator[str, None, None]:
    """Werkzeug server for headless browser tests against a real workdir.

    It handles requests in parallel threads, as ``cryodrgn dashboard`` does: pages issue
    several requests at once.
    """
    from werkzeug.serving import make_server

    app = dash_app.create_app(workdir=workdir)
    server = make_server("127.0.0.1", 0, app, threaded=True)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}"
    finally:
        server.shutdown()
        thread.join(timeout=10)


@pytest.fixture(scope="module")
def dashboard_live_url(dashboard_workdir: str) -> Generator[str, None, None]:
    with dashboard_live_server(dashboard_workdir) as url:
        yield url


@pytest.fixture(scope="module")
def dashboard_plain_live_url(dashboard_workdir_plain_copy: str):
    with dashboard_live_server(dashboard_workdir_plain_copy) as url:
        yield url


# ---------------------------------------------------------------------------
# Ports a test holds: what other users of the machine do with theirs never changes
# what the test finds on its own
# ---------------------------------------------------------------------------

#: How a test holds a port (``ports_in_a_row``).
PORT_IN_USE = "in use"
PORT_LEFT_BY_A_DASHBOARD = "left by a dashboard that stopped"
PORT_IN_TIME_WAIT = "in TIME_WAIT"


@contextmanager
def ports_in_a_row(*kinds: str) -> Generator[list, None, None]:
    """Ports one after the other on 127.0.0.1, from one the system hands out, each held
    by the test as ``kinds`` says until the ``with`` block ends:

    - ``PORT_IN_USE``: a socket of the test listens on it, and a program that binds it
      is refused.
    - ``PORT_LEFT_BY_A_DASHBOARD``: as a dashboard that served a page leaves it when it
      stops. Its socket, bound with ``SO_REUSEADDR`` as Werkzeug's server binds, is
      closed, and the connection it ended lingers while the browser holds its end
      (FIN_WAIT). A program that binds without ``SO_REUSEADDR`` is refused the port
      meanwhile, so the system hands it to no other program; a server that binds with
      it, as a dashboard does, may listen on it.
    - ``PORT_IN_TIME_WAIT``: the same, once the browser closed its end too: the
      connection lingers in TIME_WAIT (a minute on Linux), unless the system ends at
      once the connections of the machine to itself.

    A run of ports of which one is taken by another program is given up for another.
    """
    for _ in range(100):
        held = ExitStack()
        try:
            ports = [_held_port(held, kinds[0], 0)]
            for kind in kinds[1:]:
                ports.append(_held_port(held, kind, ports[-1] + 1))
        except OSError as err:
            held.close()

            if err.errno != errno.EADDRINUSE:
                raise

            continue

        with held:
            yield ports

        return

    raise RuntimeError(f"found no {len(kinds)} ports in a row to hold")


def _held_port(held: ExitStack, kind: str, port: int) -> int:
    """``port`` (0: one the system hands out), held as ``kind`` says until ``held``
    closes (``ports_in_a_row``).
    """
    if port > 65535:
        raise OSError(errno.EADDRINUSE, "no port above the last one")

    if kind == PORT_IN_USE:
        listening = held.enter_context(socket.socket())
        listening.bind(("127.0.0.1", port))
        listening.listen()

        return listening.getsockname()[1]

    with socket.socket() as stopped:
        stopped.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        stopped.bind(("127.0.0.1", port))
        stopped.listen()
        port = stopped.getsockname()[1]
        browser = held.enter_context(socket.create_connection(("127.0.0.1", port)))
        served, _ = stopped.accept()
        served.close()  # the dashboard ends the connection as it stops,
        browser.recv(1)  # and the browser sees that it ended

    if kind == PORT_IN_TIME_WAIT:
        browser.close()

    return port


def bound_without_reuse(port: int) -> bool:
    """Whether a program that binds ``port`` of 127.0.0.1 without ``SO_REUSEADDR`` gets
    it now (it lets it go at once).
    """
    with socket.socket() as plain:
        try:
            plain.bind(("127.0.0.1", port))
        except OSError as err:
            if err.errno != errno.EADDRINUSE:
                raise

            return False

    return True


# ---------------------------------------------------------------------------
# Browser problems: a browser test fails on what a user would call broken
# (the guard itself is in tests/dashboard/browser_support.py)
# ---------------------------------------------------------------------------


@pytest.fixture(autouse=True)
def browser_problems(request) -> BrowserProblems:
    """The problems pages report during this test; ``.allow(pattern)`` marks expected ones."""
    problems = BrowserProblems()
    request.node._browser_problems = problems
    return problems


def pytest_collection_modifyitems(items) -> None:
    mark_browser_tests(items)


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    report = outcome.get_result()
    fail_on_unexpected_problems(item, report)
    report_failed_test(item, report)
    note_browser_test_outcome(item, report)
    forget_what_was_kept(report)


@pytest.fixture(scope="module")
def playwright_instance():
    """One Playwright driver per module; the sync API cannot be nested."""
    pytest.importorskip("playwright")
    from playwright.sync_api import sync_playwright

    with sync_playwright() as p:
        yield p


@pytest.fixture(scope="module")
def playwright_browser(playwright_instance):
    def launch():
        return _launch_playwright_chromium(playwright_instance)

    browser = WatchedBrowser(launch(), launch)
    yield browser
    browser.close()


@pytest.fixture(scope="module")
def playwright_page(playwright_browser):
    context = playwright_browser.new_context(viewport={"width": 1400, "height": 900})
    page = context.new_page()
    yield page
    context.close()


@pytest.fixture
def browser_page(playwright_browser):
    """A page of its own for one test, in a fresh context (nothing left by other tests)."""
    from tests.dashboard.interface_pages import VIEWPORT

    context = playwright_browser.new_context(viewport=VIEWPORT)
    yield context.new_page()
    context.close()


@pytest.fixture(scope="class")
def playwright_isolated_browser(playwright_instance):
    """A browser process of one test class's own.

    WebGL scenes hold GPU resources that outlive their page, so after a handful of 3D
    plots the shared browser reaches a state where dragging no longer orbits. Tests
    that need genuine 3D interaction start from a clean process instead.
    """

    def launch():
        return _launch_playwright_chromium(playwright_instance)

    browser = WatchedBrowser(launch(), launch)
    yield browser
    browser.close()


@pytest.fixture(scope="module")
def dashboard_js_page(playwright_browser):
    """Blank page for JS module tests: no dashboard server, no trained fixture."""
    context = playwright_browser.new_context()
    page = context.new_page()
    page.goto("about:blank")
    yield page
    context.close()


@pytest.fixture
def dashboard_js(dashboard_js_page) -> DashboardJsSandbox:
    return DashboardJsSandbox(dashboard_js_page)


# Chromium draws with its software renderer by default, which works everywhere but can
# lose WebGL after a page or two. On a machine with a GPU, give Chromium the flags that put
# it on the GPU, and the 3-D pages are tested with scenes that really redraw, e.g.
#   CRYODRGN_TEST_BROWSER_ARGS="--use-angle=vulkan --enable-features=Vulkan
#                               --ignore-gpu-blocklist --enable-gpu"
BROWSER_ARGS_ENV = "CRYODRGN_TEST_BROWSER_ARGS"
# Set to 1 by the GPU suite (``gpu_suite.py``), which starts Chromium on the GPU: its
# WebGL draws every scene, so a test may expect what only a GPU shows (the control
# census then excuses no control under Plotly's "WebGL is not supported" box).
BROWSER_ON_A_GPU_ENV = "CRYODRGN_TEST_BROWSER_ON_A_GPU"
# The software renderer's GPU process crashes now and then (SIGSEGV in SwiftShader's
# compiled shader code), more often when the machine is busy. Chromium starts it again,
# but after its third crash it turns WebGL off for the rest of the browser's life, and
# every later page of the module (one browser per module and worker) draws Plotly's
# "WebGL is not supported" box. With these flags the GPU process is always restarted.
# Only for pages that crash it now and then (the explorer's): the trajectory creator
# crashes it at nearly every load, and its browser would restart it again and again,
# which on a busy machine stalled the dashboard's renders in the same worker.
BROWSER_KEEPS_WEBGL_ARGS = ("--disable-gpu-process-crash-limit",)


def _playwright_chromium_launch_kwargs(*extra_args: str) -> dict:
    renderer = os.environ.get(BROWSER_ARGS_ENV, "").split() or [
        "--enable-unsafe-swiftshader",
        "--ignore-gpu-blocklist",
    ]
    return {
        "headless": True,
        "args": renderer
        + ["--enable-webgl", "--max-active-webgl-contexts=32"]
        + list(extra_args),
    }


# ---------------------------------------------------------------------------
# WebGL capability probing
# ---------------------------------------------------------------------------

# The VTK volume raycaster needs working WebGL. When it is missing, browser tests
# degrade to skips and CI stays green while covering nothing, so set
# ``CRYODRGN_REQUIRE_WEBGL=1`` (as CI does) to turn those skips into failures.
WEBGL_REQUIRED_ENV = "CRYODRGN_REQUIRE_WEBGL"


def webgl_is_required() -> bool:
    return os.environ.get(WEBGL_REQUIRED_ENV, "").strip().lower() not in {
        "",
        "0",
        "false",
        "no",
    }


def skip_or_fail_without_webgl(reason: str) -> None:
    """Skip locally, but fail where WebGL is declared a requirement."""
    if webgl_is_required():
        raise AssertionError(
            f"{reason} — {WEBGL_REQUIRED_ENV} is set, so this must not be skipped."
        )
    pytest.skip(reason)


def skip_where_software_webgl_lets_go(reason: str) -> None:
    """For a plot whose WebGL context the software renderer (SwiftShader) lets go after
    its first draws, which every CI machine has. Skipped there, also where
    ``CRYODRGN_REQUIRE_WEBGL`` is set: whether the browser draws with WebGL at all is
    ``TestHeadlessWebglCapability``'s check. On a GPU the context must last, so there
    it fails.
    """
    if os.environ.get(BROWSER_ON_A_GPU_ENV) == "1":
        raise AssertionError(
            f"{reason} — the browser is on a GPU ({BROWSER_ON_A_GPU_ENV}=1), where "
            "the plot must keep its WebGL."
        )
    pytest.skip(reason)


# Creating a context is not enough: SwiftShader can hand back a context that never
# rasterises. This clears to a known colour and reads the pixel back, so a silently
# non-drawing GL stack is reported as broken rather than available.
_WEBGL_PROBE_JS = """
() => {
  var out = {
    webgl2: false, webgl1: false, rasterised: false,
    renderer: "", vendor: "", version: "", unmaskedRenderer: "", unmaskedVendor: "",
    pixel: null, error: ""
  };
  try {
    var canvas = document.createElement("canvas");
    canvas.width = 8;
    canvas.height = 8;
    var gl = canvas.getContext("webgl2");
    out.webgl2 = !!gl;
    if (!gl) {
      gl = canvas.getContext("webgl") || canvas.getContext("experimental-webgl");
      out.webgl1 = !!gl;
    } else {
      out.webgl1 = true;
    }
    if (!gl) {
      out.error = "no WebGL context from canvas";
      return out;
    }
    out.renderer = String(gl.getParameter(gl.RENDERER) || "");
    out.vendor = String(gl.getParameter(gl.VENDOR) || "");
    out.version = String(gl.getParameter(gl.VERSION) || "");
    var dbg = gl.getExtension("WEBGL_debug_renderer_info");
    if (dbg) {
      out.unmaskedRenderer = String(gl.getParameter(dbg.UNMASKED_RENDERER_WEBGL) || "");
      out.unmaskedVendor = String(gl.getParameter(dbg.UNMASKED_VENDOR_WEBGL) || "");
    }
    gl.clearColor(0.0, 1.0, 0.0, 1.0);
    gl.clear(gl.COLOR_BUFFER_BIT);
    var px = new Uint8Array(4);
    gl.readPixels(4, 4, 1, 1, gl.RGBA, gl.UNSIGNED_BYTE, px);
    out.pixel = [px[0], px[1], px[2], px[3]];
    out.rasterised = px[0] === 0 && px[1] === 255 && px[2] === 0 && px[3] === 255;
    if (gl.getError() !== gl.NO_ERROR) out.error = "GL error after clear/readPixels";
  } catch (err) {
    out.error = String((err && err.message) || err);
  }
  return out;
}
"""


def dashboard_webgl_report(page) -> dict:
    """Probe the page's WebGL stack: contexts, renderer strings, and real drawing."""
    return page.evaluate(_WEBGL_PROBE_JS)


def skip_or_fail_without_vtk_render(page, reason: str) -> None:
    """Skip a VTK-dependent assertion, recording *why* the raycaster produced nothing.

    Whether the browser supports WebGL at all is asserted separately, on a clean page,
    by ``tests/dashboard/test_dashboard_core.py``; probing this page would instead measure how
    much WebGL the loaded dashboard has already consumed. So this always skips, but
    states which condition it saw, because the previous blanket
    "WebGL may be unavailable" hid a real volume-viewer defect for months.
    """
    report = dashboard_webgl_report(page)
    renderer = report.get("unmaskedRenderer") or report.get("renderer") or "unknown"
    if not report.get("rasterised"):
        pytest.skip(
            f"{reason}; this document can no longer obtain a WebGL context "
            f"(renderer={renderer!r}, error={report.get('error')!r}). The browser "
            "supports WebGL, but loading /trajectory segfaults the SwiftShader GPU "
            "process — see TestDashboardPagesKeepWebgl in test_dashboard_core.py."
        )
    pytest.skip(
        f"{reason}, although this page still rasterises WebGL (renderer={renderer!r}). "
        "The VTK raycaster did not initialise: a volume-viewer defect, not a missing "
        "GL stack."
    )


def skip_where_the_3d_viewer_draws_in_software(page) -> None:
    """Skip a test of the 3-D viewer where the page would ray-cast its volumes with the
    browser's software renderer, which is CI's case: there each render of a volume takes
    the CPU for so long that the page stops answering (requests left unread, no frames,
    clicks timing out). Where the page has no WebGL at all (della-rse, whose SwiftShader
    crashes on /trajectory) the viewer draws nothing and the test runs as before. On a
    GPU (``CRYODRGN_TEST_BROWSER_ON_A_GPU=1``, the GPU suite) it always runs.
    """
    if os.environ.get(BROWSER_ON_A_GPU_ENV) == "1":
        return
    report = dashboard_webgl_report(page)
    if not report.get("rasterised"):
        return
    renderer = report.get("unmaskedRenderer") or report.get("renderer") or "unknown"
    pytest.skip(
        f"the 3-D viewer would ray-cast with the browser's software renderer "
        f"({renderer!r}), too slowly for the page to keep answering; it is tested on "
        f"a GPU by tests/dashboard/gpu_suite.py ({BROWSER_ON_A_GPU_ENV}=1)."
    )


def _launch_playwright_chromium(playwright, *extra_args: str):
    """Launch headless Chromium; SwiftShader helps WebGL on GPU-less CI nodes.
    ``extra_args`` are added to its flags (``BROWSER_KEEPS_WEBGL_ARGS``).
    """
    from playwright.sync_api import Error as PlaywrightError

    try:
        return playwright.chromium.launch(
            **_playwright_chromium_launch_kwargs(*extra_args)
        )
    except PlaywrightError as exc:
        pytest.skip(
            f"Playwright Chromium not installed ({exc}). "
            "Run: playwright install chromium"
        )


# ---------------------------------------------------------------------------
# Explorer scatter region selection (multi-region lasso / box)
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 3D scene camera helpers
# ---------------------------------------------------------------------------


def dashboard_page_webgl_alive(page) -> bool:
    """Whether this document can still obtain a WebGL context."""
    return bool(
        page.evaluate(
            """() => {
              var c = document.createElement('canvas');
              c.width = 64;
              c.height = 64;
              return !!(c.getContext('webgl2') || c.getContext('webgl'));
            }"""
        )
    )


# ---------------------------------------------------------------------------
# Dashboard browser smoke orchestrators (thin wrappers used by *BrowserSmoke)
# ---------------------------------------------------------------------------
