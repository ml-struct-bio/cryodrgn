"""Fixtures used across many unit test modules."""

import pytest
import os
import argparse
import resource
import shutil
import tempfile
import threading
import numpy as np
from contextlib import contextmanager, nullcontext
from functools import lru_cache
from pathlib import Path
from typing import Any, Generator, Optional, Union
from dataclasses import dataclass

from cryodrgn.commands import analyze, train_vae
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard.data import DashboardExperiment, load_experiment
from cryodrgn.utils import run_command
from tests.dashboard_browser_support import (
    BrowserProblems,
    WatchedBrowser,
    fail_on_unexpected_problems,
    mark_browser_tests,
)

os.environ["NUMEXPR_NUM_THREADS"] = "1"
DATA_DIR = os.path.join(os.path.dirname(__file__), "..", "tests", "data")


def pytest_configure():
    pytest.DATADIR = DATA_DIR
    # Playwright's headless Chromium (WebGL/SwiftShader) can segfault on teardown
    # and leave multi-hundred-MB core.* files in the pytest cwd. Tests still pass.
    try:
        resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    except (ValueError, OSError):
        pass


def get_testing_datasets(dataset_lbl: str) -> tuple[str, str]:
    """Retrieve the input files corresponding to a given dataset label."""

    if dataset_lbl == "toy":
        particles = os.path.join(DATA_DIR, "toy_projections.mrcs")
        poses = os.path.join(DATA_DIR, "toy_angles.pkl")
    elif dataset_lbl == "hand":
        particles = os.path.join(DATA_DIR, "hand.mrcs")
        poses = os.path.join(DATA_DIR, "hand_rot.pkl")
    else:
        raise ValueError(f"Unrecognized dataset label `{dataset_lbl}`!")

    return particles, poses


# Data fixtures for cryoDRGN inputs
PARTICLES_FILES = {
    "hand": "hand.mrcs",
    "hand-5": "hand.5.mrcs",
    "hand-tilt": "hand_tilt.mrcs",
    "toy.mrcs": "toy_projections.mrcs",
    "toy.mrcs-999": "toy_projections_0-999.mrcs",
    "toy.star": "toy_projections.star",
    "toydatadir.star": "toy_projections_dir.star",
    "toy.star-13": "toy_projections_13.star",
    "toy.txt": "toy_projections.txt",
    "tilts.star": "sta_testing_bin8.star",
    "csparc_small": "cryosparc_J2_particles_exported.cs",
    "csparc_big": "cryosparc_P12_J24_001_particles.cs",
}
POSES_FILES = {
    "hand-rot": "hand_rot.pkl",
    "hand-poses": "hand_rot_trans.pkl",
    "toy-poses": "toy_rot_trans.pkl",
    "toy-angles": "toy_angles.pkl",
    "tilt-poses": "sta_pose.pkl",
}
CTF_FILES = {
    "CTF-Test": "test_ctf.pkl",
    "CTF-Test.100": "test_ctf.100.pkl",
    "CTF-Tilt": "sta_ctf.pkl",
    "CTF1": "ctf1.pkl",
}
IND_FILES = {
    "first-100": "ind100.pkl",
    "random-100": "ind100-rand.pkl",
    "just-4": "ind4.pkl",
    "just-5": "ind5.pkl",
}
WEIGHTS_FILES = {
    "het": "het_weights.pkl",
}
CONFIG_FILES = {
    "het": "het_config.yaml",
}
DATA_FOLDERS = {
    "default-datadir": ".",
    "toy": "toy_datadir",
}
TRANS_FILES = {
    "toy": "toy_trans.pkl",
    "toy-zero": "toy_zero.pkl",
}


# Data fixtures for cryoDRGN outputs (and sometimes inputs)
VOLUME_FILES = {
    "toy": "toy_projections.mrc",
    "toy-small": "toymodel_small_nocenter.mrc",
    "hand": "hand-vol.mrc",
    "spike": "spike-vol.mrc",
    "empiar": "empiar_10076_7.mrc",
}


@dataclass
class DataFixture:
    label: str
    path: Union[None, str]


def produce_data_fixture(
    data_dict: dict[str, str], labels: str
) -> Union[DataFixture, dict[str, DataFixture]]:
    """Retrieves and parses a request for a fixture defined in a data dictionary."""
    if labels is None:
        files = DataFixture(label="None", path=None)

    else:
        lbls = labels if isinstance(labels, dict) else {None: labels}
        files = dict()

        for k, lbl in lbls.items():
            if lbl in data_dict:
                files[k] = DataFixture(
                    label=lbl, path=os.path.join(DATA_DIR, data_dict[lbl])
                )
            else:
                files[k] = DataFixture(label=lbl, path=os.path.join(DATA_DIR, lbl))

        if not isinstance(labels, dict):
            files = files[None]

    return files


@pytest.fixture(scope="function")
def particles(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(PARTICLES_FILES, request.param)


@pytest.fixture(scope="function")
def poses(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(POSES_FILES, request.param)


@pytest.fixture(scope="function")
def ctf(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(CTF_FILES, request.param)


@pytest.fixture(scope="function")
def indices(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(IND_FILES, request.param)


@pytest.fixture(scope="function")
def datadir(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(DATA_FOLDERS, request.param)


@pytest.fixture(scope="function")
def trans(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(TRANS_FILES, request.param)


@pytest.fixture(scope="function")
def volume(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(VOLUME_FILES, request.param)


@pytest.fixture(scope="function")
def weights(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(WEIGHTS_FILES, request.param)


@pytest.fixture(scope="function")
def configs(request) -> Union[DataFixture, dict[str, DataFixture]]:
    return produce_data_fixture(CONFIG_FILES, request.param)


class TrainDir:
    """A folder containing trained cryoDRGN reconstruction output for use in tests.

    Note that the reconstruction model training is done during initialization of an
    instance of this class, and that the `replace_files` method can be used to clean
    up after individual tests via the `orig_cache` subfolder.
    """

    def __init__(
        self,
        dataset: str,
        train_cmd: str,
        epochs: int = 10,
        seed: Optional[int] = None,
        out_lbl: Optional[str] = None,
    ) -> None:
        self.dataset = dataset
        self.particles, self.poses = get_testing_datasets(dataset)

        self.train_cmd = train_cmd
        self.epochs = epochs
        self.out_lbl = out_lbl or "_".join([dataset, train_cmd])
        self.outdir = os.path.abspath(self.out_lbl)
        self.orig_cache = os.path.join(self.outdir, "orig_cache")

        cmd = (
            f"cryodrgn {self.train_cmd} {self.particles} -o {self.outdir} "
            f"--poses {self.poses} -b 8 --no-amp -n={self.epochs} "
        )
        if self.train_cmd == "train_vae":
            cmd += "--zdim=8 --tdim=16 --tlayers=1 --no-analysis "
        elif self.train_cmd == "train_nn":
            cmd += "--dim=16 --layers=2 "

        if seed:
            cmd += f" --seed={seed}"

        out, err = run_command(cmd)
        assert ") Finished in " in out, err
        assert self.all_files_present

        orig_files = self.out_files
        os.makedirs(self.orig_cache)
        for orig_file in orig_files:
            shutil.copy(
                os.path.join(self.outdir, orig_file),
                os.path.join(self.orig_cache, orig_file),
            )

    @classmethod
    def parse_request(cls, req: dict[str, Any]) -> dict[str, Any]:
        train_args = dict()

        if "dataset" in req:
            train_args["dataset"] = req["dataset"]
        else:
            train_args["dataset"] = "hand"

        if "train_cmd" in req:
            train_args["train_cmd"] = req["train_cmd"]
        else:
            train_args["train_cmd"] = "train_nn"

        if "epochs" in req:
            train_args["epochs"] = req["epochs"]
        else:
            train_args["epochs"] = 10

        if "seed" in req:
            train_args["seed"] = req["seed"]
        else:
            train_args["seed"] = None

        if "out_lbl" not in train_args:
            train_args["out_lbl"] = "_".join([str(x) for x in train_args.values()])

        return train_args

    @property
    def out_files(self) -> list[str]:
        return os.listdir(self.outdir)

    def epoch_cleaned(self, epoch: Union[int, None]) -> bool:
        if epoch and not 1 <= epoch <= self.epochs:
            raise ValueError(
                f"Cannot check if given epoch {epoch} has been cleaned "
                f"for output folder `{self.outdir}` which only contains "
                f"{self.epochs} epochs!"
            )

        cleaned = True
        out_files = self.out_files

        if epoch:
            epoch_lbl = f".{epoch}"
        else:
            epoch_lbl = ""

        if f"weights{epoch_lbl}.pkl" in out_files:
            cleaned = False

        if self.train_cmd == "train_nn":
            if f"reconstruct{epoch_lbl}.mrc" in out_files:
                cleaned = False
        elif self.train_cmd == "train_vae":
            if f"z{epoch_lbl}.pkl" in out_files:
                cleaned = False

        return cleaned

    @property
    def all_files_present(self) -> bool:
        return not any(
            self.epoch_cleaned(epoch)
            for epoch in list(range(1, self.epochs + 1)) + [None]
        )

    def replace_files(self) -> None:
        for orig_file in os.listdir(self.orig_cache):
            shutil.copy(
                os.path.join(self.orig_cache, orig_file),
                os.path.join(self.outdir, orig_file),
            )

    def train_load_epoch(self, load_epoch: int, train_epochs: int) -> None:
        if not 1 <= load_epoch <= self.epochs:
            raise ValueError(
                f"Given epoch to load {load_epoch} is not valid for experiment "
                f"with {self.epochs} epochs!"
            )

        cmd = (
            f"cryodrgn {self.train_cmd} {self.particles} -o {self.outdir} "
            f"--poses {self.poses} --no-amp -n={train_epochs} "
            f"--load {os.path.join(self.outdir, f'weights.{load_epoch}.pkl')} "
        )
        if self.train_cmd == "train_vae":
            cmd += "--zdim=8 --tdim=16 --tlayers=1 "
        elif self.train_cmd == "train_nn":
            cmd += "--dim=16 --layers=2 "

        out, err = run_command(cmd)
        assert ") Finished in " in out, err
        self.epochs = train_epochs
        assert self.all_files_present


# Note the use of nested fixtures here with a function->session scope hierarchy that
# allows for separate setup/teardown routines to be defined for the same `train_dir`
# fixture across these scopes. Thus each time we need a directory with trained
# experiment results we get one and replace any moved/deleted output files afterwards,
# but the experiment is only run as often as necessary for each session, with the output
# folder being cleaned up each time.


@pytest.fixture(scope="session")
def train_dir(request, tmpdir_factory) -> Generator[TrainDir, None, None]:
    """Run an experiment to generate output; remove this output when finished."""
    args = TrainDir.parse_request(request.param)
    out_lbl = f"train-outs_{request.node.__class__.__name__}"
    args.update(dict(out_lbl=tmpdir_factory.mktemp(out_lbl)))

    tdir = TrainDir(**args)
    yield tdir
    shutil.rmtree(tdir.outdir)


@pytest.fixture(scope="function")
def trained_dir(train_dir: TrainDir) -> Generator[TrainDir, None, None]:
    """Get an experiment that has been run; restore its output when done."""
    yield train_dir
    train_dir.replace_files()


@pytest.fixture(scope="session")
def train_dirs(request) -> Generator[list[TrainDir], None, None]:
    """Run experiments to generate outputs; remove these outputs when finished."""
    tdirs = [TrainDir(**TrainDir.parse_request(req)) for req in request.param]
    yield tdirs
    for tdir in tdirs:
        shutil.rmtree(tdir.outdir)


@pytest.fixture(scope="function")
def trained_dirs(train_dirs) -> Generator[list[TrainDir], None, None]:
    """Get experiments that have been run; restore their output when done."""
    yield train_dirs
    for train_dir in train_dirs:
        train_dir.replace_files()


class AbInitioDir:
    """A folder for running cryoDRGN ab initio experiment tests."""

    def __init__(
        self,
        zdim: int,
        dataset: str = "hand",
        epochs: int = 2,
        out_lbl: Optional[str] = None,
        seed: Optional[int] = None,
    ) -> None:
        self.zdim = zdim
        self.dataset = dataset
        self.particles, _ = get_testing_datasets(dataset)

        if out_lbl is None:
            self.outdir = os.path.abspath(f"test-output_{dataset}")
        else:
            self.outdir = os.path.abspath(out_lbl)

        shutil.rmtree(self.outdir, ignore_errors=True)
        os.makedirs(self.outdir)
        self.epochs = epochs
        self.seed = seed

    @classmethod
    def parse_request(cls, req: dict[str, Any]) -> dict[str, Any]:
        train_args = dict()

        if "zdim" not in req:
            raise ValueError("AbinitioDir fixture request must specify a zdim!")
        train_args["zdim"] = req["zdim"]

        if "dataset" in req:
            train_args["dataset"] = req["dataset"]
        else:
            train_args["dataset"] = "hand"

        if "epochs" in req:
            train_args["epochs"] = req["epochs"]
        else:
            train_args["epochs"] = 2

        if "seed" in req:
            train_args["seed"] = req["seed"]
        else:
            train_args["seed"] = None

        return train_args

    def train(self, load_epoch: Optional[int] = None) -> None:
        train_cmd = "abinit_het_old" if self.zdim > 0 else "abinit_homo_old"

        cmd = (
            f"cryodrgn {train_cmd} {self.particles} -o {self.outdir} "
            f"--num-epochs {self.epochs} --no-window --pretrain 100 "
        )
        if self.zdim > 0:
            cmd += f"--zdim {self.zdim} --no-analysis "
            cmd += "--enc-dim 8 --enc-layers 2 --dec-dim 8 --pe-dim 8 "
        else:
            cmd += "--dim 16 --pe-dim 8 "

        if self.seed is not None:
            cmd += f"--seed={self.seed} "

        if load_epoch is not None:
            cmd += f"--load {os.path.join(self.outdir, f'weights.{load_epoch}.pkl')} "
            cmd += (
                f"--load-poses {os.path.join(self.outdir, f'pose.{load_epoch}.pkl')} "
            )

        out, err = run_command(cmd)
        assert ") Finished in " in out, err
        assert os.path.exists(
            os.path.join(self.outdir, f"weights.{self.epochs}.pkl")
        ), err

    def analyze(self, analysis_epoch: int) -> None:
        out, err = run_command(f"cryodrgn analyze {self.outdir} {analysis_epoch}")
        assert ") Finished in " in out, err
        assert os.path.isdir(
            os.path.join(self.outdir, f"analysis.{analysis_epoch}")
        ), err

    def backproject(self) -> None:
        out_path = os.path.join(self.outdir, "backproject")
        out_fl = os.path.join(out_path, "vol.mrc")
        in_poses = os.path.join(self.outdir, "pose.pkl")

        out, err = run_command(
            f"cryodrgn backproject_voxel {self.particles} "
            f"-o {out_fl} --poses {in_poses} "
        )
        assert "Backprojected 100 images in" in out, err


@pytest.fixture
def abinit_dir(request, tmpdir_factory) -> AbInitioDir:
    args = AbInitioDir.parse_request(request.param)
    out_lbl = f"abinit-outs_{request.function.__name__}"
    args.update(dict(out_lbl=tmpdir_factory.mktemp(out_lbl)))

    adir = AbInitioDir(**args)
    yield adir
    shutil.rmtree(adir.outdir)


# ---------------------------------------------------------------------------
# Dashboard fixtures: trained workdirs, landscape variants, Flask clients
# ---------------------------------------------------------------------------

DASHBOARD_TRAIN_EPOCHS = 3
DASHBOARD_ANALYZE_EPOCH = 2
_DASHBOARD_DEFAULT_TEST_CACHE = os.path.join(
    tempfile.gettempdir(), "cryodrgn_smoke_cache"
)
_DASHBOARD_FIXTURE_SUBDIR = "pytest_dashboard_fixture"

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
    return os.path.join(os.path.dirname(__file__), "data")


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


@contextmanager
def _dashboard_hide_cuda_devices():
    """Hide GPUs from cryoDRGN CLI entry points that auto-select CUDA."""
    prev = os.environ.get("CUDA_VISIBLE_DEVICES")
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop("CUDA_VISIBLE_DEVICES", None)
        else:
            os.environ["CUDA_VISIBLE_DEVICES"] = prev


def _dashboard_train_device_context():
    """Use CPU for fixture training when the local GPU is incompatible with torch."""
    if torch_cuda_reports_available_but_broken():
        return _dashboard_hide_cuda_devices()
    return nullcontext()


def torch_cuda_reports_available_but_broken() -> bool:
    """CUDA visible to PyTorch but kernel launch is known to fail on this device."""
    try:
        import torch
    except ImportError:
        return False
    return torch.cuda.is_available() and not _dashboard_torch_cuda_kernel_usable()


def _dashboard_resolve_fixture_workdir(
    tmp_path_factory: pytest.TempPathFactory,
) -> tuple[str, bool]:
    """Pick workdir for ``dashboard_workdir`` and whether it is a shared cache path.

    Order: ``CRYODRGN_DASHBOARD_TEST_OUTDIR`` → complete default cache → fresh tmp.
    """
    cache_root = os.environ.get("CRYODRGN_DASHBOARD_TEST_OUTDIR")
    if cache_root:
        workdir = os.path.join(cache_root, _DASHBOARD_FIXTURE_SUBDIR)
        os.makedirs(workdir, exist_ok=True)
        return workdir, True

    default_workdir = os.path.join(
        _DASHBOARD_DEFAULT_TEST_CACHE, _DASHBOARD_FIXTURE_SUBDIR
    )
    if _dashboard_is_usable_workdir(default_workdir):
        return default_workdir, True

    return str(tmp_path_factory.mktemp("dashboard_vae")), False


def _dashboard_run_train_and_analyze(workdir: str) -> None:
    data_dir = _dashboard_data_dir()
    with _dashboard_train_device_context():
        parser = argparse.ArgumentParser()
        train_vae.add_args(parser)
        train_args = parser.parse_args(
            [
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
        )
        train_vae.main(train_args)

        parser = argparse.ArgumentParser()
        analyze.add_args(parser)
        analyze_args = parser.parse_args(
            [workdir, str(DASHBOARD_ANALYZE_EPOCH), "--ksample", "5", "--pc", "2"]
        )
        analyze.main(analyze_args)


@pytest.fixture(scope="session")
def dashboard_workdir(tmp_path_factory: pytest.TempPathFactory) -> str:
    """Trained VAE + analyze outputs for dashboard tests.

      Set ``CRYODRGN_DASHBOARD_TEST_OUTDIR`` to a persistent directory to reuse the
    cached ``pytest_dashboard_fixture`` tree and skip re-training between runs.
    """
    workdir, _shared = _dashboard_resolve_fixture_workdir(tmp_path_factory)
    if _dashboard_is_usable_workdir(workdir):
        return workdir
    _dashboard_run_train_and_analyze(workdir)
    assert _dashboard_is_usable_workdir(
        workdir
    ), f"Dashboard fixture incomplete at {workdir!r}"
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

    return Path(__file__).resolve().parents[1]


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
# global object (``trajectory_session.js`` reads a bare ``CryoTrajectoryPath``), which
# holds in a browser but not in a synthetic sandbox. Whatever the modules publish is
# copied back onto the caller's sandbox so the script reads it as it would under Node.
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
      )(requireShim, "/tests/js", shimConsole, mod, mod.exports);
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
    runner(requireShim, "/tests/js", shimConsole, mod, mod.exports, realm);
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
    return dashboard_repo_root() / "tests" / "js"


def dashboard_js_scenario_scripts() -> list[Path]:
    """Scenario scripts under ``tests/js/``; leading-underscore files are helpers."""
    return sorted(
        p
        for p in dashboard_js_scenario_dir().glob("*.js")
        if not p.name.startswith("_")
    )


def run_dashboard_js_scenario_script(page, script_path: Path, module_names) -> dict:
    """Run a Node-style JS scenario script inside Chromium; return its result.

    Every ``.js`` file in ``tests/js/`` is made available to the script's ``require``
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

    It handles requests in parallel threads, as ``cryodrgn dashboard`` does
    (``app.run(threaded=True)``): pages issue several requests at once.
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
# Browser problems: a browser test fails on what a user would call broken
# (the guard itself is in tests/dashboard_browser_support.py)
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
    fail_on_unexpected_problems(item, outcome.get_result())


@pytest.fixture(scope="module")
def playwright_instance():
    """One Playwright driver per module; the sync API cannot be nested."""
    pytest.importorskip("playwright")
    from playwright.sync_api import sync_playwright

    with sync_playwright() as p:
        yield p


@pytest.fixture(scope="module")
def playwright_browser(playwright_instance):
    browser = _launch_playwright_chromium(playwright_instance)
    yield WatchedBrowser(browser)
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
    from tests.dashboard_pages import VIEWPORT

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
    browser = _launch_playwright_chromium(playwright_instance)
    yield WatchedBrowser(browser)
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


def _playwright_chromium_launch_kwargs() -> dict:
    renderer = os.environ.get(BROWSER_ARGS_ENV, "").split() or [
        "--enable-unsafe-swiftshader",
        "--ignore-gpu-blocklist",
    ]
    return {
        "headless": True,
        "args": renderer + ["--enable-webgl", "--max-active-webgl-contexts=32"],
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
    by ``tests/test_dashboard_core.py``; probing this page would instead measure how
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


def _launch_playwright_chromium(playwright):
    """Launch headless Chromium; SwiftShader helps WebGL on GPU-less CI nodes."""
    from playwright.sync_api import Error as PlaywrightError

    try:
        return playwright.chromium.launch(**_playwright_chromium_launch_kwargs())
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
