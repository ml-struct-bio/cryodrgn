"""Launch and access, the landing page, loading and switching runs, what pages share.

Journeys come first (a user in a browser), then server replies (what a route answers
for a run folder prepared in some way), then tables (computations of the shared script
modules, run in a blank page). See ``tests/dashboard/README.md``.

Loading and switching runs:

- An epoch analysed, still being analysed, or removed to be analysed again while the
  dashboard runs, also while another browser switches, before or after the removal: the
  pages say so while analyze makes it again, and move once when it is removed for good.
  A browser opened meanwhile, or after every browser left a run kept for them. The runs
  a switch keeps, there at every moment of it. A dashboard started while an epoch is
  analysed.
- An analysis whose k-means were removed since it was listed (also by hand, under the
  run's kept list of epochs: the run in use kept, also when it loses the ``kmeans5`` it
  was loaded with, a run picked again, a new browser), kept aside by hand, or other than
  ``--kmeans K`` asks for, which a switch refuses with the reason, and which the pages
  of a browser kept on that epoch name with the same reason once its analysis is made
  again with another ``--ksample``. An empty k-means folder listed before a whole one.
  A ``--kmeans K`` that no analysis has, which the command refuses before it prints the
  link.
- An ``-e N`` that cannot be opened, replaced with a warning. A run folder removed while
  a browser shows it. A run that fails to load (its CTF file moved): its pages lead to
  the landing page, which says why and keeps the menus to leave it, the command builder
  opens without it, and the scripts of its pages get the reason. A browser whose run
  fails to load switching away. An epoch chosen as the first request after a restart.
  Two dashboards of one process started in two folders on one run. A run folder named
  with brackets. A run without CTF parameters whose datadir is gone.

The navigation bar: the epochs its menu offers meanwhile, and with ``--kmeans K``.

A dashboard whose start folder is removed: its pages, also of one made without a run in
a folder already gone, and paths named relative to that folder, refused with that
reason.

The folder it serves from, the root of the file system. ``run_server_here`` calls
``run_server`` in the test's process with its serving (``_serve``) replaced, and
``python_dotenv()`` stands in for python-dotenv.

- Its temporary folder removed while it serves. The ``.env`` file read from the start
  folder only (none from above the folder it moves to, none with
  ``FLASK_SKIP_DOTENV``), ``--debug``, a relative ``plot_inds``.
- The folder a program is back in when ``run_server`` returns, with ``sys.path``,
  ``PATH`` and ``CHIMERAX_PATH`` as they were (a module and a program of the folder it
  goes to next are found; a ChimeraX chosen on its page is for that run only, also where
  ``CHIMERAX_PATH`` is not set, and a relative ``CHIMERAX_PATH`` names the program of
  the folder it is run from). ``PATH`` left as it is when the start folder's name holds
  a ``:``, and a ``~`` entry of ``PATH`` left for bash.

The port it serves on (``TestThePortItServesOn``):

- A program that names no port is served on the first free one from the default, an
  empty host or none on 127.0.0.1, and a port given as text is taken. One that names a
  port in use is refused with the reason and is back in its folder. The link it logs
  names the port served.
- With ``debug`` it names its token for the process the reloader starts. ``cryodrgn
  dashboard --debug`` in a process of its own prints one link, which opens the dashboard
  before and after a reload.
"""

from __future__ import annotations

import base64
import datetime
import html
import http.client
import json
import os
import pickle
import queue
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
import types
from contextlib import contextmanager
from urllib.parse import parse_qs, quote, urlsplit

import numpy as np
import pytest
import yaml
from scipy.spatial.transform import Rotation

import cryodrgn
from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import chimerax_animation, experiment_store, tempdirs
from cryodrgn.dashboard.analyze_volume_options import analyze_volume_probe
from cryodrgn.dashboard.context import EXPERIMENT_STORE
from cryodrgn.mrcfile import write_mrc
from tests.dashboard.conftest import (
    BROWSER_KEEPS_WEBGL_ARGS,
    PORT_IN_USE,
    PORT_LEFT_BY_A_DASHBOARD,
    _dashboard_write_minimal_landscape_full,
    _dashboard_write_minimal_landscape_volpca,
    _launch_playwright_chromium,
    _patch_explorer_volumes_eligible,
    dashboard_page_webgl_alive,
    dashboard_webgl_report,
    decode_plotly_figure,
    playwright_route_volume_viewer_render_stub,
    ports_in_a_row,
    skip_or_fail_without_webgl,
    webgl_is_required,
)
from tests.dashboard.browser_support import WatchedBrowser
from tests.dashboard.interface_pages import VIEWPORT, DashboardPage
from tests.dashboard.interface_pages.landing import LandingPage, NavigationBar
from tests.dashboard.stand_ins import fake_chimerax

pytestmark = pytest.mark.dashboard

ANALYZE_EPOCH = 2
# Where the package under test is imported from, for the processes the tests start.
CODE = os.path.dirname(os.path.dirname(os.path.abspath(cryodrgn.__file__)))

# ---------------------------------------------------------------------------
# Run folders prepared for a test, and dashboards started on them
# ---------------------------------------------------------------------------


def write(path, content) -> str:
    """Write text as text, anything else as a pickle."""
    if isinstance(content, str):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(content)
    else:
        with open(path, "wb") as fh:
            pickle.dump(content, fh)
    return str(path)


def linked_run(source: str, folder, *, epochs=(ANALYZE_EPOCH,), own=None) -> str:
    """A run folder that shares the files of the trained run ``source`` through links.

    Nothing is copied (the trained run is half a gigabyte), and the files a test adds to
    the folder stay out of ``source``. ``epochs`` are the epochs the folder offers as
    analysed; each gets the analysis of the source run. ``own`` maps a path inside the
    folder to the folder's own version of that file (see ``write``), or to ``None`` when
    the folder is to lack it.
    """
    folder = str(folder)
    os.makedirs(folder)
    for name in os.listdir(source):
        if re.fullmatch(r"config\.yaml|run\.log|(z|weights)(\.\d+)?\.pkl", name):
            os.symlink(os.path.join(source, name), os.path.join(folder, name))
    analysis = os.path.join(source, f"analyze.{ANALYZE_EPOCH}")
    for epoch in epochs:
        os.makedirs(os.path.join(folder, f"analyze.{epoch}"))
        for name in os.listdir(analysis):
            os.symlink(
                os.path.join(analysis, name),
                os.path.join(folder, f"analyze.{epoch}", name),
            )
        if not os.path.lexists(os.path.join(folder, f"z.{epoch}.pkl")):
            os.symlink(
                os.path.join(source, f"z.{ANALYZE_EPOCH}.pkl"),
                os.path.join(folder, f"z.{epoch}.pkl"),
            )
    for path, content in (own or {}).items():
        if os.path.lexists(os.path.join(folder, path)):
            os.remove(os.path.join(folder, path))
        if content is not None:
            write(os.path.join(folder, path), content)
    return folder


def config_of(source: str, **changes) -> str:
    """The ``config.yaml`` of the run ``source`` as text, with some entries changed."""
    with open(os.path.join(source, "config.yaml"), encoding="utf-8") as fh:
        return yaml.safe_dump({**yaml.safe_load(fh), **changes})


def analysis_under_way(run: str, source: str, epoch: int) -> str:
    """The folder of ``cryodrgn analyze`` run on ``run`` at ``epoch``, while it runs:
    made, with the PC traversals in it (those of the trained run ``source``), and not
    yet the k-means and the UMAP, which analyze writes after the PC volumes.
    """
    folder = os.path.join(run, f"analyze.{epoch}")
    os.makedirs(folder)
    for name in ("pc1", "pc2"):
        os.symlink(
            os.path.join(source, f"analyze.{ANALYZE_EPOCH}", name),
            os.path.join(folder, name),
        )

    return folder


def analysis_done(folder: str, source: str) -> None:
    """The analysis under way in ``folder`` (``analysis_under_way``) done: the k-means
    and the UMAP of ``source`` written there too.
    """
    analysis = os.path.join(source, f"analyze.{ANALYZE_EPOCH}")
    for name in os.listdir(analysis):
        if name.startswith("kmeans") or name == "umap.pkl":
            os.symlink(os.path.join(analysis, name), os.path.join(folder, name))


def synthetic_run(folder, *, particles: int, zdim: int = 2, epoch: int = 1) -> str:
    """A run folder written from scratch: random latents for ``particles`` particles."""
    folder = str(folder)
    rng = np.random.default_rng(0)
    os.makedirs(os.path.join(folder, f"analyze.{epoch}", "kmeans3"))
    rotations = Rotation.random(particles, random_state=0).as_matrix()
    files = {
        f"z.{epoch}.pkl": rng.standard_normal((particles, zdim)).astype(np.float32),
        "poses.pkl": (rotations.astype(np.float32), np.zeros((particles, 2), "f4")),
        "ctf.pkl": np.ones((particles, 9), dtype=np.float32),
        f"analyze.{epoch}/kmeans3/labels.pkl": rng.integers(0, 3, particles),
    }
    for name, content in files.items():
        write(os.path.join(folder, name), content)
    config = {
        "cmd": ["cryodrgn", "train_vae", "particles.mrcs", "--zdim", str(zdim)],
        "dataset_args": {
            "particles": os.path.join(folder, "particles.mrcs"),
            "ctf": os.path.join(folder, "ctf.pkl"),
            "poses": os.path.join(folder, "poses.pkl"),
            "ind": None,
            "datadir": None,
        },
        "model_args": {"zdim": zdim, "encode_mode": "resid"},
    }
    write(os.path.join(folder, "config.yaml"), yaml.safe_dump(config))
    return folder


def on_folder(parent, **options):
    """The dashboard that ``cryodrgn dashboard <parent>`` makes of a folder of runs."""
    return dash_app.create_app(workdir=None, discovery_root=str(parent), **options)


@contextmanager
def serving(app):
    """The address of ``app``, served in threads as ``cryodrgn dashboard`` serves it."""
    from werkzeug.serving import make_server

    server = make_server("127.0.0.1", 0, app, threaded=True)
    thread = threading.Thread(
        target=server.serve_forever, kwargs={"poll_interval": 0.05}, daemon=True
    )
    thread.start()
    try:
        yield f"http://127.0.0.1:{server.server_port}"
    finally:
        server.shutdown()
        thread.join(timeout=10)


@contextmanager
def landing_page_of(app, browser):
    """The landing page of ``app``, open in a browser context of its own."""
    context = browser.new_context(viewport=VIEWPORT)
    try:
        with serving(app) as url:
            yield LandingPage(context.new_page(), url).open()
    finally:
        context.close()


def run_error_shown(reply) -> str | None:
    """The reason a landing page gives for the run in use failing to load, as a user
    reads it, or None when it gives none.
    """
    page = reply.get_data(as_text=True)
    found = re.search(r'class="landing-run-error-reason">(.*?)</p>', page, re.S)

    return html.unescape(found.group(1)) if found else None


def runs_held(parent) -> set:
    """The runs under ``parent`` the server has loaded, as ``(folder name, epoch)``."""
    return {
        (os.path.basename(workdir), epoch)
        for workdir, epoch, *_ in list(EXPERIMENT_STORE.experiments)
        if os.path.dirname(workdir) == str(parent)
    }


def embedding(run: int, epoch: int, particles: int = 100) -> np.ndarray:
    """A UMAP table that names its run and epoch: no two of them share a point."""
    t = np.linspace(0.0, 1.0, particles)
    return np.column_stack([t + 10 * run, t * t + epoch]).astype(np.float32)


def plotted(driver: DashboardPage) -> np.ndarray:
    """The points of the page's scatter plot, one row per particle, in table order."""
    trace = driver.trace(0, keys=("x", "y", "customdata"))
    rows = np.argsort([int(c[1]) for c in trace["customdata"]])
    return np.column_stack([trace["x"], trace["y"]])[rows]


# ===========================================================================
# Journeys
# ===========================================================================


# The two runs of the journeys: the epochs each was analysed at, its training command as
# the navigation bar shows it, and the version its log names (the second names none).
TWO_RUNS = {
    "first": ((1, 2, 3), "cryodrgn train_vae|apo.mrcs|-o first|-n 5", "4.2.2.dev3"),
    "second": ((2,), "cryodrgn abinit|bound.mrcs|-o second|-n 5", None),
}


@pytest.fixture(scope="class")
def two_runs(dashboard_workdir, tmp_path_factory):
    """A folder with the runs of ``TWO_RUNS``. Each analysis has an embedding of its own
    (``embedding``), so that a plot says which run and epoch it shows."""
    parent = tmp_path_factory.mktemp("experiments")
    for number, (name, (epochs, command, version)) in enumerate(TWO_RUNS.items()):
        command = command.replace("|", " ")
        own = {
            "config.yaml": config_of(dashboard_workdir, cmd=command.split()),
            "run.log": f"{command}\ncryoDRGN {version or 'src'}+g7c39d6d\n",
            **{f"analyze.{ep}/umap.pkl": embedding(number, ep) for ep in epochs},
        }
        linked_run(dashboard_workdir, parent / name, epochs=epochs, own=own)
    return parent


@pytest.fixture(scope="class")
def two_runs_url(two_runs):
    with serving(on_folder(two_runs)) as url:
        yield url


class TestSwitchingRunAndEpoch:
    """A dashboard started on a folder that holds two analysed runs. The user moves from
    run to run, and between the epochs of one, with the menus of the navigation bar."""

    @pytest.fixture(autouse=True)
    def _none_of_its_runs_loaded(self, two_runs):
        """As after its start. The runs a server has loaded are kept for the process,
        and the tests of the class share one server."""
        for key in list(EXPERIMENT_STORE.experiments):
            if os.path.dirname(key[0]) == str(two_runs):
                del EXPERIMENT_STORE.experiments[key]

    def test_each_choice_shows_that_run_and_epoch_on_every_page(
        self, browser_page, two_runs_url, two_runs
    ) -> None:
        def on_disk(run: str, epoch: int) -> np.ndarray:
            with open(two_runs / run / f"analyze.{epoch}" / "umap.pkl", "rb") as fh:
                return pickle.load(fh)

        def shows(nav: NavigationBar, run: str, epoch: int) -> None:
            """The bar says of the run, at that epoch, what the run's folder holds."""
            epochs, command, version = TWO_RUNS[run]
            changed = os.path.getmtime(two_runs / run / f"analyze.{epoch}")
            when = datetime.datetime.fromtimestamp(changed).strftime("%Y-%m-%d %H:%M")
            expected = {
                "run": run,
                "epochs": list(epochs),
                "epoch": epoch,
                "analysed": f"analyze.{epoch} updated {when}",
                "command": command.split("|"),
                "trained_with": version and f"trained with cryoDRGN v{version}",
                "kmeans": "k-means 5",
            }
            state = nav.state()
            assert {key: state[key] for key in expected} == expected

        # The landing page offers the runs; none is loaded yet.
        landing = LandingPage(browser_page, two_runs_url).open()
        nav = landing.nav.state()
        assert nav["runs"] == ["first", "second"]
        assert (nav["run"], nav["epochs"], nav["command"]) == (None, [], [])
        assert nav["version"] == "v" + cryodrgn.__version__.split("+")[0]
        assert landing.active_cards() == {"Command builder": "/command-builder"}
        assert runs_held(two_runs) == set()

        # The first run: its latest epoch, its command, the version in its log.
        landing.nav.choose_run("first")
        shows(landing.nav, "first", 3)
        assert runs_held(two_runs) == {("first", 3)}

        # Its particle explorer plots the embedding of that run at that epoch.
        landing.open_card("Particle explorer")
        nav = NavigationBar.of_open_page(browser_page, two_runs_url, plot_id="scatter")
        assert nav.state()["page"] == "particle explorer"
        shows(nav, "first", 3)
        assert plotted(nav.driver) == pytest.approx(on_disk("first", 3))

        # The other run, from the menu of the explorer: one epoch, no version stamp.
        nav.choose_run("second")
        shows(nav, "second", 2)
        assert plotted(nav.driver) == pytest.approx(on_disk("second", 2))
        assert runs_held(two_runs) == {("second", 2)}

        # Back to the first run, then to an earlier epoch of it.
        nav.choose_run("first")
        shows(nav, "first", 3)
        nav.choose_epoch(1)
        shows(nav, "first", 1)
        assert plotted(nav.driver) == pytest.approx(on_disk("first", 1))
        assert runs_held(two_runs) == {("first", 1)}

        # The choice goes with the user to the other pages.
        nav.go_home()
        shows(landing.nav, "first", 1)
        landing.open_card("Command builder")
        nav = NavigationBar.of_open_page(browser_page, two_runs_url)
        shows(nav, "first", 1)

        # "No output folder" lets go of the run.
        nav.choose_no_run()
        state = nav.state()
        assert (state["run"], state["epochs"], state["command"]) == (None, [], [])
        assert runs_held(two_runs) == set()

    @pytest.mark.parametrize(
        "failure, message",
        [("no reply", "Failed to fetch"), ("an error reply", "the server refused it.")],
    )
    def test_a_switch_that_fails_leaves_the_page_on_its_data_and_says_why(
        self, browser_page, browser_problems, two_runs_url, two_runs, failure, message
    ) -> None:
        """The menu used to keep the new value over the old data, without a word."""
        browser_problems.allow(
            r"console error: \[cryodrgn\] switching the epoch failed",
            r"request failed: net::ERR_CONNECTION_REFUSED POST /api/set_epoch",
            r"HTTP 500 POST /api/set_epoch",
        )

        def answer(route) -> None:
            if failure == "no reply":
                route.abort("connectionrefused")
            else:
                route.fulfill(status=500, body="{}")

        landing = LandingPage(browser_page, two_runs_url).open()
        landing.nav.choose_run("first")
        before = landing.state()
        browser_page.route("**/api/set_epoch", answer)
        said = landing.nav.choose_epoch_refused(2)
        assert said == f"Could not switch the epoch: {message}"
        assert landing.state() == before
        assert runs_held(two_runs) == {("first", 3)}

    def test_a_run_that_fails_to_load_is_left_from_the_landing_page_that_says_why(
        self, browser_page, two_runs_url, two_runs
    ) -> None:
        """Every page of the browser answered Internal Server Error, with no menu to
        leave the run: the user had to restart the dashboard."""
        landing = LandingPage(browser_page, two_runs_url).open()
        landing.nav.choose_run("first")
        landing.open_card("Particle explorer")
        nav = NavigationBar.of_open_page(browser_page, two_runs_url, plot_id="scatter")

        # The CTF file of the second run has moved since it was trained.
        config = two_runs / "second" / "config.yaml"
        trained = config.read_text(encoding="utf-8")
        moved = str(two_runs / "moved" / "ctf.pkl")
        config.write_text(
            with_its_ctf_moved(two_runs / "second", moved), encoding="utf-8"
        )
        try:
            landing = nav.choose_run_that_fails_to_load("second")
            state = landing.state()
            said = landing.run_error()
        finally:
            config.write_text(trained, encoding="utf-8")

        # The explorer has sent the browser to the landing page, which says why; only
        # the command builder opens, and the bar still offers the runs and the epochs.
        missing = f"No such file or directory: {moved!r}"
        cards = state["cards"]
        bar = state["nav"]
        assert (browser_page.url, said) == (
            f"{two_runs_url}/",
            f"FileNotFoundError: [Errno 2] {missing}",
        )
        assert {title: c["opens"] for title, c in cards.items() if c["opens"]} == {
            "Command builder": "/command-builder"
        }
        assert {c["note"] for c in cards.values() if not c["opens"]} == {
            "Opens once the run in use loads."
        }
        assert (bar["runs"], bar["run"], bar["epochs"]) == (
            ["first", "second"],
            "second",
            [2],
        )

        # The user picks the first run again, and its pages open.
        landing.nav.choose_run("first")
        assert landing.run_error() is None
        assert landing.active_cards()["Particle explorer"] == "/explorer"
        assert runs_held(two_runs) == {("first", 3)}


class TestARestartedDashboard:
    """The dashboard is stopped and started again while a browser still has the cookie
    of the earlier session (``CRYODRGN_DASHBOARD_SECRET`` is set, so it can be read)."""

    def test_it_starts_as_it_was_launched_not_as_the_browser_left_it(
        self, browser_page, two_runs, monkeypatch
    ) -> None:
        monkeypatch.setenv("CRYODRGN_DASHBOARD_SECRET", "kept-between-launches")
        first = str(two_runs / "first")

        # Launched on a run: the epoch asked for on the command line is the one shown.
        with serving(dash_app.create_app(workdir=first)) as url:
            LandingPage(browser_page, url).open().nav.choose_epoch(1)
        with serving(dash_app.create_app(workdir=first, epoch=2)) as url:
            landing = LandingPage(browser_page, url).open()
            assert landing.nav.state()["epoch"] == 2
            landing.nav.choose_epoch(3)
            assert landing.open().nav.state()["epoch"] == 3

        # Launched on a folder of runs: the run is asked for again.
        with serving(on_folder(two_runs)) as url:
            LandingPage(browser_page, url).open().nav.choose_run("first")
        with serving(on_folder(two_runs)) as url:
            assert LandingPage(browser_page, url).open().nav.state()["run"] is None


@pytest.fixture(scope="class")
def started_in_a_folder(dashboard_workdir, tmp_path_factory):
    """``cryodrgn dashboard`` with no argument, in a folder that holds this and that."""
    here = tmp_path_factory.mktemp("projects")
    trained = {"cmd": ["cryodrgn", "train_vae", "particles.mrcs", "-o", "out"]}
    linked_run(
        dashboard_workdir,
        here / "analysed",
        own={"config.yaml": config_of(dashboard_workdir, **trained)},
    )
    configs = {
        "trained_only": yaml.safe_dump(trained),
        "string_command": "cmd: cryodrgn train_vae particles.mrcs -o out\n",
        "relion_job": yaml.safe_dump({"cmd": ["relion_refine", "--o", "Refine3D"]}),
        "no_command": "{}\n",
        "null_command": "cmd: null\n",
        "not_a_mapping": "just a note\n",
        "broken_yaml": ": : :\nnot valid",
    }
    for name, text in configs.items():
        (here / name).mkdir()
        (here / name / "config.yaml").write_text(text)
    (here / "bare").mkdir()
    (here / "notes.yaml").write_text(configs["string_command"])
    with pytest.MonkeyPatch.context() as mp:
        mp.chdir(here)
        app = dash_app.create_app(workdir=None)
    with serving(app) as url:
        yield url


class TestStartedWithoutAFolder:
    """``cryodrgn dashboard`` alone offers the folders beside it that hold a cryoDRGN
    run: those whose ``config.yaml`` records a ``cryodrgn`` command, analysed or not."""

    def test_only_an_analysed_run_can_be_chosen_and_a_refusal_says_why(
        self, browser_page, browser_problems, started_in_a_folder
    ) -> None:
        browser_problems.allow(
            r"console error: \[cryodrgn\] switching the run folder failed",
            r"HTTP 400 POST /api/set_workdir",
        )
        refusal = (
            "Could not switch the run folder: "
            "No analyzed epochs found in selected output folder."
        )
        landing = LandingPage(browser_page, started_in_a_folder).open()
        offered = ["analysed", "string_command", "trained_only"]
        assert landing.nav.state()["runs"] == offered

        assert landing.nav.choose_run_refused("trained_only") == refusal
        assert landing.nav.state()["run"] is None

        landing.nav.choose_run("analysed")
        assert landing.nav.state()["run"] == "analysed"

        # On the other pages the folders are a menu, which goes back to the run in use.
        landing.open_card("Command builder")
        nav = NavigationBar.of_open_page(browser_page, started_in_a_folder)
        assert nav.choose_run_refused("string_command") == refusal
        state = nav.state()
        assert (state["runs"], state["run"]) == (offered, "analysed")


# What the bar shows of a run, by what the run's folder holds. Each table has, per run,
# the one thing that folder has of its own and what follows from it.
_LONG = "/data/" + "x" * 294
_LONG_AS_SHOWN = _LONG[:59] + "\u2026" + _LONG[-60:]
VERSION_IN_THE_LOG = {  # run.log -> the version the run was trained with
    "after_the_command": (
        "cryodrgn train_vae p.txt\ncryoDRGN 4.2.2.dev3+g7c3\n",
        "4.2.2.dev3+g7c3",
    ),
    "with_a_log_level": ("INFO:__main__:cryoDRGN 3.1.0\n", "3.1.0"),
    "command_only": ("/opt/bin/cryodrgn train_vae particles.txt\n", None),
    "no_log": (None, None),
}
COMMAND_RECORDED = {  # the command in config.yaml -> its lines in the bar
    "as_a_module": (
        "/usr/bin/python -m cryodrgn train_vae -o out",
        ["cryodrgn train_vae", "-o out"],
    ),
    "by_its_path": (
        "/opt/envs/cdrgn/bin/cryodrgn analyze out 10",
        ["cryodrgn analyze", "out", "10"],
    ),
    "as_a_script": (
        "/usr/bin/python /opt/bin/cryodrgn analyze 10",
        ["cryodrgn analyze", "10"],
    ),
    "one_word": ("cryodrgn", ["cryodrgn"]),
    "another_program": ("bash train.sh", ["bash train.sh"]),
    "none": ("", ["unknown z4"]),
    "three_options": (
        "cryodrgn train_vae particles.mrcs -o out --zdim 8",
        ["cryodrgn train_vae", "particles.mrcs", "-o out", "--zdim 8"],
    ),
    "a_long_path": (
        f"cryodrgn train_vae {_LONG}",
        ["cryodrgn train_vae", _LONG_AS_SHOWN],
    ),
    # A script of the user's that runs train_vae's main() on its own arguments: the
    # config, of train_vae (an encoder and given poses), names the command.
    "by_a_script_of_the_user": (
        "/home/user/scripts/run_vae.py particles.mrcs -o out",
        ["cryodrgn train_vae", "particles.mrcs", "-o out"],
    ),
}
EPOCHS_ANALYSED = {  # analyze.N beside z.N.pkl -> the epochs offered
    "once": ((ANALYZE_EPOCH,), [ANALYZE_EPOCH]),
    "out_of_order": ((5, 1, 3), [1, 3, 5]),
}


@pytest.fixture(scope="class")
def gallery(dashboard_workdir, tmp_path_factory, playwright_browser):
    """The landing page of a dashboard on a folder with the runs of the three tables."""
    parent = tmp_path_factory.mktemp("gallery")
    for name, (log, _version) in VERSION_IN_THE_LOG.items():
        linked_run(dashboard_workdir, parent / name, own={"run.log": log})
    for name, (command, _lines) in COMMAND_RECORDED.items():
        config = config_of(dashboard_workdir, cmd=command.split())
        linked_run(dashboard_workdir, parent / name, own={"config.yaml": config})
    for name, (epochs, _offered) in EPOCHS_ANALYSED.items():
        linked_run(dashboard_workdir, parent / name, epochs=epochs)
    with landing_page_of(on_folder(parent), playwright_browser) as landing:
        yield landing


def analysing_another_epoch(run: str, source: str) -> None:
    """``cryodrgn analyze`` started on the run's epoch 3, and under way."""
    analysis_under_way(run, source, 3)


def removing_its_analysis(run: str, source: str) -> None:
    """The analysis of the epoch shown removed, for analyze to make it again."""
    shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))


def analysed_with_k_means_named(run: str, epoch: int, name: str) -> None:
    """The k-means of the run's analysis of ``epoch`` in a folder named ``name``, not in
    the ``kmeans5`` of the other analyses: ``kmeans7`` after ``cryodrgn analyze
    --ksample 7``, ``kmeans5_old`` when kept aside by hand.
    """
    analysis = os.path.join(run, f"analyze.{epoch}")
    os.rename(os.path.join(analysis, "kmeans5"), os.path.join(analysis, name))


# What happens to the analyses of a run while the bar shows its epoch 2: the epochs
# analysed before, the change, and the epochs the menu then offers, 2 still shown.
ANALYSES_CHANGED = {
    "another being made": ((ANALYZE_EPOCH,), analysing_another_epoch, [ANALYZE_EPOCH]),
    "its own removed": ((1, ANALYZE_EPOCH), removing_its_analysis, [1, ANALYZE_EPOCH]),
}


class TestWhatTheBarShowsOfARun:
    """One dashboard on a folder of runs that differ in one file each; the user chooses
    them in turn."""

    @staticmethod
    def bar_of(gallery, run: str) -> dict:
        gallery.nav.choose_run(run)
        state = gallery.nav.state()
        assert state["run"] == run
        return state

    def test_the_runs_are_named_as_seen_from_the_folder_of_the_dashboard(
        self, gallery
    ) -> None:
        runs = [*VERSION_IN_THE_LOG, *COMMAND_RECORDED, *EPOCHS_ANALYSED]
        assert gallery.nav.state()["runs"] == sorted(runs)

    @pytest.mark.parametrize("run", VERSION_IN_THE_LOG)
    def test_the_version_is_the_first_that_the_log_names(self, gallery, run) -> None:
        """Logs start with the command line: ``cryodrgn train_vae`` names no version."""
        version = VERSION_IN_THE_LOG[run][1]
        state = self.bar_of(gallery, run)
        if version is None:
            assert state["trained_with"] is None
        else:
            read_from = (
                f"{run}/run.log \u2014 cryoDRGN version from training log: {version}"
            )
            short = version.split("+")[0]
            assert state["trained_with"] == f"trained with cryoDRGN v{short}"
            assert state["trained_with_tooltip"].endswith(read_from)

    @pytest.mark.parametrize("run", COMMAND_RECORDED)
    def test_the_command_is_shown_without_its_path_on_at_most_four_lines(
        self, gallery, run
    ) -> None:
        """A word of over 120 characters is cut in its middle; the tooltip is not."""
        lines = COMMAND_RECORDED[run][1]
        state = self.bar_of(gallery, run)
        assert state["command"] == lines
        assert state["command_tooltip"] == " ".join(lines).replace(
            _LONG_AS_SHOWN, _LONG
        )

    @pytest.mark.parametrize("run", EPOCHS_ANALYSED)
    def test_the_epochs_offered_are_the_analysed_ones_and_the_latest_is_shown(
        self, gallery, run
    ) -> None:
        offered = EPOCHS_ANALYSED[run][1]
        state = self.bar_of(gallery, run)
        assert (state["epochs"], state["epoch"]) == (offered, offered[-1])

    @pytest.mark.parametrize("change", ANALYSES_CHANGED)
    def test_the_epochs_offered_are_those_that_open_and_the_one_shown_stays(
        self, dashboard_workdir, tmp_path, browser_page, change
    ) -> None:
        analysed, make_change, offered = ANALYSES_CHANGED[change]
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=analysed)
        with serving(dash_app.create_app(workdir=run)) as url:  # on its epoch 2
            landing = LandingPage(browser_page, url).open()
            make_change(run, dashboard_workdir)
            bar = landing.open().nav.state()
        assert (bar["epochs"], bar["epoch"]) == (offered, ANALYZE_EPOCH)

    @pytest.mark.parametrize("asked", [-1, 1], ids=["none asked", "that one asked"])
    def test_with_k_means_asked_for_the_epochs_offered_are_those_that_have_them(
        self, dashboard_workdir, tmp_path, browser_page, asked
    ) -> None:
        """``cryodrgn dashboard --kmeans 5`` on a run whose epoch 1 has other k-means:
        the menu offered epoch 1, and once it was chosen, or asked for with ``-e 1``,
        every page answered Internal Server Error ("No k-means results for k=5").
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        analysed_with_k_means_named(run, 1, "kmeans7")
        app = dash_app.create_app(workdir=run, epoch=asked, kmeans=5)
        with serving(app) as url:
            bar = LandingPage(browser_page, url).open().nav.state()
        assert (bar["epochs"], bar["epoch"], bar["kmeans"]) == (
            [ANALYZE_EPOCH],
            ANALYZE_EPOCH,
            "k-means 5",
        )

    def test_a_script_that_ran_abinit_shows_as_cryodrgn_abinit(
        self, dashboard_workdir, tmp_path, browser_page
    ) -> None:
        """A script of the user's that runs abinit's main() on its own arguments records
        itself as the command; abinit's config is the one with a ``training`` section.
        """
        command = "/home/user/scripts/run_cryodrgn_abinit.py particles.mrcs -o out"
        config = config_of(
            dashboard_workdir, cmd=command.split(), training={"batch_size_hps": 16}
        )
        run = linked_run(
            dashboard_workdir, tmp_path / "run", own={"config.yaml": config}
        )
        with serving(dash_app.create_app(workdir=run)) as url:
            shown = LandingPage(browser_page, url).open().nav.state()["command"]
        assert shown == ["cryodrgn abinit", "particles.mrcs", "-o out"]

    def test_an_option_stays_on_one_line_with_its_value(
        self, dashboard_workdir, tmp_path, browser_page
    ) -> None:
        command = "cryodrgn train_vae particles.mrcs -o out".split()
        config = config_of(dashboard_workdir, cmd=command)
        run = linked_run(
            dashboard_workdir, tmp_path / "run", own={"config.yaml": config}
        )
        with serving(dash_app.create_app(workdir=run)) as url:
            shown = LandingPage(browser_page, url).open().nav.state()["command"]
        assert shown == ["cryodrgn train_vae", "particles.mrcs", "-o out"]


CARDS = {
    "Particle explorer": "/explorer",
    "Pair-plot generator": "/pairplot",
    "3D visualizer": "/latent-3d",
    "Command builder": "/command-builder",
    "Trajectory creator": "/trajectory",
    "Volume sketched landscape explorer": "/landscape-volpca",
    "3D volume landscapes": "/landscape-full-3d",
}
_NO_GPU = {"Trajectory creator": "running dashboard on a CUDA-enabled machine"}
_NO_SKETCH = {"Volume sketched landscape explorer": "analyze_landscape <outdir> 2"}
_NO_LANDSCAPE = {"3D volume landscapes": "analyze_landscape_full <outdir> 2"}
# A run, whether the machine has a GPU, and the cards that then open no page, each with
# what it says is missing. Every other card opens its page.
INACTIVE_CARDS = [
    ("plain", False, {**_NO_GPU, **_NO_SKETCH, **_NO_LANDSCAPE}),
    ("plain", True, {**_NO_SKETCH, **_NO_LANDSCAPE}),
    ("sketched", False, {**_NO_GPU, **_NO_LANDSCAPE}),
    ("with_landscapes", False, _NO_GPU),
    (
        "two_latent_dimensions",
        False,
        {
            **_NO_GPU,
            "3D visualizer": "at least three latent dimensions (current: 2)",
            "Volume sketched landscape explorer": "analyze_landscape <outdir> 1",
            "3D volume landscapes": "analyze_landscape_full <outdir> 1",
        },
    ),
]


@pytest.fixture(scope="class")
def outputs_landing(dashboard_workdir, tmp_path_factory, playwright_browser):
    """The landing page of a dashboard on runs that differ in what was computed."""
    parent = tmp_path_factory.mktemp("outputs")
    linked_run(dashboard_workdir, parent / "plain")
    _dashboard_write_minimal_landscape_volpca(
        linked_run(dashboard_workdir, parent / "sketched")
    )
    landscapes = linked_run(dashboard_workdir, parent / "with_landscapes")
    _dashboard_write_minimal_landscape_volpca(landscapes)
    _dashboard_write_minimal_landscape_full(landscapes)
    synthetic_run(parent / "two_latent_dimensions", particles=40, zdim=2)
    with landing_page_of(on_folder(parent), playwright_browser) as landing:
        yield landing


class TestLandingPageCards:
    """The landing page has a card per page. A card opens its page when the run in use
    has what that page needs, and says what is missing when it does not."""

    @pytest.mark.parametrize(
        "run, gpu, inactive",
        INACTIVE_CARDS,
        ids=[f"{run}{', GPU' if gpu else ''}" for run, gpu, _ in INACTIVE_CARDS],
    )
    def test_cards_follow_what_the_run_has(
        self, outputs_landing, run, gpu, inactive
    ) -> None:
        with _patch_explorer_volumes_eligible(gpu):
            outputs_landing.nav.choose_run(run)
            cards = outputs_landing.state()["cards"]
        assert {title: card["opens"] for title, card in cards.items()} == {
            title: None if title in inactive else address
            for title, address in CARDS.items()
        }
        said = {title: why in cards[title]["note"] for title, why in inactive.items()}
        assert all(said.values()), {title: cards[title]["note"] for title in inactive}

    def test_without_a_run_only_the_command_builder_opens(
        self, browser_page, outputs_landing
    ) -> None:
        landing = LandingPage(browser_page, outputs_landing.base_url).open()
        cards = landing.state()["cards"]
        assert landing.active_cards() == {"Command builder": "/command-builder"}
        how = "Activate this interface by running cryodrgn dashboard <outdir>"
        notes = [card["note"] for card in cards.values() if not card["opens"]]
        assert len(notes) == 6 and all(note.startswith(how) for note in notes), notes


class TestChimeraxInstallationDialog:
    """A dashboard started without ``CHIMERAX_PATH`` has a button in the navigation bar
    to name the ChimeraX program for the session."""

    def test_a_path_is_checked_saved_shown_again_and_cleared(
        self, browser_page, browser_problems, plain_run, tmp_path, monkeypatch
    ) -> None:
        browser_problems.allow(r"HTTP 400 POST /api/set_chimerax_path")
        # Not set when the dashboard starts; what it sets later is undone afterwards.
        monkeypatch.setenv("CHIMERAX_PATH", "")
        program = tmp_path / "ChimeraX"
        program.write_text("#!/bin/sh\nexit 0\n")
        program.chmod(0o755)
        refused = {
            "": "Enter the full path to the ChimeraX executable.",
            write(tmp_path / "notes.txt", "not a program"): "File is not executable.",
            str(tmp_path / "missing"): "Path is not a regular file.",
        }
        unset = "Set CHIMERAX_PATH for this dashboard session"

        with serving(dash_app.create_app(workdir=plain_run)) as url:
            nav = LandingPage(browser_page, url).open().nav
            state = nav.state()
            assert (state["chimerax"], state["chimerax_dialog"]) == (unset, None)

            nav.open_chimerax_dialog()
            assert nav.state()["chimerax_dialog"] == {"path": "", "message": ""}
            said = {}
            for path in refused:
                nav.type_chimerax_path(path)
                nav.save_chimerax_path(accepted=False)
                said[path] = nav.state()["chimerax_dialog"]["message"]
            assert said == refused

            # Closing the dialog, each way, sets nothing and forgets the message.
            for how in ("escape", "outside", "cancel"):
                nav.close_chimerax_dialog(how)
                assert nav.state()["chimerax_dialog"] is None, how
                nav.open_chimerax_dialog()
                assert nav.state()["chimerax_dialog"]["message"] == "", how
            assert "CHIMERAX_PATH" not in os.environ

            # A program is accepted: the server now starts ChimeraX from that path.
            nav.type_chimerax_path(str(program))
            nav.save_chimerax_path(accepted=True)
            assert nav.state()["chimerax"] == "Change or clear saved ChimeraX path"
            assert os.environ["CHIMERAX_PATH"] == os.path.realpath(program)
            nav.open_chimerax_dialog()
            assert nav.state()["chimerax_dialog"]["path"] == os.path.realpath(program)

            nav.clear_chimerax_path()
            assert nav.state()["chimerax"] == unset
            assert "CHIMERAX_PATH" not in os.environ
            nav.open_chimerax_dialog()
            assert nav.state()["chimerax_dialog"] == {"path": "", "message": ""}
            nav.close_chimerax_dialog()
            assert nav.state()["chimerax_dialog"] is None

    def test_a_dashboard_started_with_chimerax_path_keeps_it(
        self, plain_run, monkeypatch
    ) -> None:
        monkeypatch.setenv("CHIMERAX_PATH", "/opt/chimerax/bin/ChimeraX")
        client = dash_app.create_app(workdir=plain_run).test_client()
        reply = client.post("/api/set_chimerax_path", json={"path": "/usr/bin/true"})
        assert reply.status_code == 400
        assert "restart the dashboard" in reply.get_json()["error"]
        assert os.environ["CHIMERAX_PATH"] == "/opt/chimerax/bin/ChimeraX"


def started_process(*argv, tmp_dir, **pipes) -> subprocess.Popen:
    """A Python process that imports the code under test, with ``tmp_dir`` for temp."""
    env = dict(os.environ, TMPDIR=str(tmp_dir))
    env["PYTHONPATH"] = os.pathsep.join(p for p in (CODE, env.get("PYTHONPATH")) if p)
    env.pop("CRYODRGN_DASHBOARD_TOKEN", None)
    return subprocess.Popen(
        [sys.executable, *argv], env=env, stdout=subprocess.PIPE, text=True, **pipes
    )


def pid_of_a_finished_process() -> int:
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


class DashboardCommand:
    """``cryodrgn dashboard <folder>`` in a process of its own, as a user starts it, on
    a port the system chooses (``--port 0``): the dashboard binds it before it prints
    its link, which names it. A port found free before the dashboard starts can be
    taken by another program before the dashboard binds it.
    """

    def __init__(self, folder, tmp_dir) -> None:
        start = "from cryodrgn.command_line import main_commands; main_commands()"
        # ``-vv`` makes the server say when it listens; the link is printed regardless.
        options = ["--no-browser", "--port", "0", "-vv"]
        # In a checkout that was never run, Python compiles the package first and
        # warns about an escape sequence in cryodrgn/analysis.py: not the dashboard's.
        quiet_compile = ["-W", "ignore::SyntaxWarning"]
        argv = [*quiet_compile, "-c", start, "dashboard", str(folder), *options]
        self.process = started_process(*argv, tmp_dir=tmp_dir, stderr=subprocess.STDOUT)
        self.printed: list[str] = []
        self._lines: queue.Queue = queue.Queue()
        threading.Thread(target=self._read, daemon=True).start()

    def _read(self) -> None:
        for line in self.process.stdout:
            self._lines.put(line.rstrip("\n"))
        self._lines.put(None)

    def wait_for_line(self, pattern: str, timeout_s: float = 120.0) -> re.Match:
        """The next line the command prints that matches ``pattern``."""
        while True:
            try:
                line = self._lines.get(timeout=timeout_s)
            except queue.Empty:
                line = None
            if line is None:
                printed = "\n".join(self.printed)
                raise AssertionError(f"no line like {pattern!r} in:\n{printed}")
            self.printed.append(line)
            found = re.search(pattern, line)
            if found:
                return found

    def stop(self) -> None:
        if self.process.poll() is None:
            self.process.kill()
        self.process.wait()
        self.process.stdout.close()


@pytest.fixture(scope="class")
def dashboard_command(two_runs, tmp_path_factory):
    """``cryodrgn dashboard`` on the folder of two runs, with a temp directory in which
    a dashboard that was killed has left its folders (``command.left_behind``)."""
    tmp_dir = tmp_path_factory.mktemp("tmp_of_the_command")
    host, pid = tempdirs._host_tag(), pid_of_a_finished_process()
    dead = f"cryodrgn_dashboard_{host}_{pid}_k3x9"
    (tmp_dir / dead / "cryodrgn_explorer_mrc_x").mkdir(parents=True)
    command = DashboardCommand(two_runs, tmp_dir)
    command.left_behind = tmp_dir / dead
    yield command
    command.stop()


# A process that sets itself up as ``run_server`` does, makes a temporary folder, prints
# its path, and then answers each line it is sent for as long as it lives.
_PROCESS_WITH_A_TEMP_FOLDER = """
import signal
import sys

from cryodrgn.dashboard import app as dash_app
from cryodrgn.dashboard import tempdirs

# A child inherits ignored signals, and the tests may themselves be running under
# ``nohup``: set what each case needs instead of relying on what was inherited.
signal.signal(signal.SIGTERM, signal.SIG_DFL)
signal.signal(
    signal.SIGHUP,
    # "hangup-ignored" is what a process started under ``nohup`` inherits.
    signal.SIG_IGN if sys.argv[1] == "hangup-ignored" else signal.SIG_DFL,
)
dash_app._exit_cleanly_on_termination_signals()
print(tempdirs.make_tempdir("cryodrgn_explorer_mrc_"), flush=True)
for line in sys.stdin:
    print("still running", flush=True)
"""


# The command is started when the first test of the class starts: importing takes
# seconds, which that test's own processes spend importing too.
@pytest.mark.usefixtures("dashboard_command")
@pytest.mark.skipif(not hasattr(signal, "SIGHUP"), reason="needs POSIX signals")
class TestTheDashboardProcess:
    """``cryodrgn dashboard`` from the command line to its last moment: the link it
    prints is the only way in, and however it is stopped, its temporary folders go."""

    def test_stopped_by_a_signal_it_removes_its_temporary_folders(self, tmp_path):
        """SIGTERM and SIGHUP end the process through its exit hooks. A hangup that is
        ignored, as under ``nohup``, stays ignored."""
        started = {
            "terminated": "default",
            "hung up": "default",
            "hung up under nohup": "hangup-ignored",
        }
        processes: dict[str, subprocess.Popen] = {}
        try:
            for name, mode in started.items():
                (tmp_path / name).mkdir()
                argv = ("-c", _PROCESS_WITH_A_TEMP_FOLDER, mode)
                processes[name] = started_process(
                    *argv, tmp_dir=tmp_path / name, stdin=subprocess.PIPE
                )
            roots = {
                name: os.path.dirname(process.stdout.readline().strip())
                for name, process in processes.items()
            }
            assert all(os.path.isdir(root) for root in roots.values()), roots

            def ended(name: str, sig: int) -> tuple:
                processes[name].send_signal(sig)
                return processes[name].wait(timeout=60), os.path.exists(roots[name])

            assert ended("terminated", signal.SIGTERM) == (128 + signal.SIGTERM, False)
            assert ended("hung up", signal.SIGHUP) == (128 + signal.SIGHUP, False)

            survivor = processes["hung up under nohup"]
            survivor.send_signal(signal.SIGHUP)
            survivor.stdin.write("are you there?\n")
            survivor.stdin.flush()
            assert survivor.stdout.readline().strip() == "still running"
            assert os.path.isdir(roots["hung up under nohup"])
            ended_at_last = ended("hung up under nohup", signal.SIGTERM)
            assert ended_at_last == (128 + signal.SIGTERM, False)
        finally:
            for process in processes.values():
                if process.poll() is None:
                    process.kill()
                    process.wait()
                process.stdin.close()
                process.stdout.close()

    def test_the_link_it_prints_is_the_only_way_in(
        self, dashboard_command, browser_page, browser_problems, playwright_browser
    ) -> None:
        from playwright.sync_api import Error as PlaywrightError

        browser_problems.allow(
            r"reply: HTTP 403 GET /$",
            r"request failed: net::ERR_CONNECTION_REFUSED GET /$",
        )
        command = dashboard_command
        link = command.wait_for_line(
            r"^cryoDRGN dashboard: (http://127\.0\.0\.1:[1-9]\d*)/\?token=(\S+)$"
        )
        assert command.printed == [link[0]], "the link is the first thing printed"
        address, token = link[1], link[2]
        # The port the link names is the one it serves on.
        command.wait_for_line(rf"Running on {re.escape(address)}$")
        assert len(token) >= 24
        # What a dashboard that was killed left behind went when this one started.
        assert not command.left_behind.exists()

        def headline(page, path: str) -> str:
            page.goto(address + path, wait_until="domcontentloaded")
            return page.inner_text("h1")

        refused = "This dashboard needs its access link"
        assert headline(browser_page, "/") == refused
        assert headline(browser_page, "/?token=wrong") == refused

        # The link opens the dashboard and leaves the token out of the address bar.
        landing = LandingPage(browser_page, address).open(f"/?token={token}")
        assert browser_page.url == f"{address}/"
        assert landing.nav.state()["runs"] == ["first", "second"]
        landing.nav.choose_run("second")

        # Later visits need no token, and find the run that was chosen.
        assert landing.open().nav.state()["run"] == "second"

        # Another user of the machine, who has the address but not the link, is refused;
        # a script may send the token in a header instead.
        stranger = playwright_browser.new_context()
        assert headline(stranger.new_page(), "/") == refused
        script = stranger.request.get(address, headers={"X-Cryodrgn-Token": token})
        assert script.status == 200
        stranger.close()

        # Terminated, it ends as a process that was asked to, and answers no more.
        command.process.send_signal(signal.SIGTERM)
        assert command.process.wait(timeout=60) == 128 + signal.SIGTERM
        with pytest.raises(PlaywrightError, match="ERR_CONNECTION_REFUSED"):
            browser_page.goto(address + "/")


class TestWebFontsNeverHoldUpAPage:
    """Every page asks fonts.googleapis.com for two font families. A browser that cannot
    reach it (on a cluster node the request may never be answered) shows the page at
    once, in other fonts."""

    def test_a_page_is_there_before_the_fonts_answer_and_uses_them_once_they_do(
        self, browser_page, dashboard_live_url
    ) -> None:
        asked: list = []
        browser_page.route(
            "https://fonts.googleapis.com/**", lambda route: asked.append(route)
        )
        landing = LandingPage(browser_page, dashboard_live_url).open()
        assert "Command builder" in landing.active_cards()
        families = {
            parse_qs(urlsplit(route.request.url).query)["family"][0].split(":")[0]
            for route in asked
        }
        assert families == {"Barlow", "Roboto"}
        assert landing.web_fonts_in_use() == 0

        for route in asked:
            route.fulfill(content_type="text/css", body="/* the fonts */")
        landing.wait_for_web_fonts(2)


class TestTwoDashboardsInOneBrowser:
    """Two dashboards on two ports of one machine, open in one browser. A browser keeps
    one set of cookies per host, whatever the port."""

    def test_each_keeps_its_own_access_and_its_own_run(
        self, browser_page, two_runs
    ) -> None:
        with serving(on_folder(two_runs, access_token="one")) as here, serving(
            on_folder(two_runs, access_token="two")
        ) as there:
            ours = LandingPage(browser_page, here).open("/?token=one")
            ours.nav.choose_run("first")
            theirs = LandingPage(browser_page, there).open("/?token=two")
            theirs.nav.choose_run("second")
            shown = {
                "here": ours.open().nav.state()["run"],
                "there": theirs.open().nav.state()["run"],
            }
        assert shown == {"here": "first", "there": "second"}


# ===========================================================================
# Server replies
# ===========================================================================


@pytest.fixture(scope="module")
def plain_run(dashboard_workdir, tmp_path_factory) -> str:
    """The trained run in a folder of this module's own, analysed at one epoch."""
    return linked_run(dashboard_workdir, tmp_path_factory.mktemp("plain") / "run")


def with_its_ctf_moved(run, moved: str) -> str:
    """The ``config.yaml`` of ``run`` as text, naming ``moved`` for its CTF file."""
    with open(os.path.join(run, "config.yaml"), encoding="utf-8") as fh:
        dataset = yaml.safe_load(fh)["dataset_args"]

    return config_of(run, dataset_args={**dataset, "ctf": moved})


@pytest.fixture(scope="module")
def ctf_moved(dashboard_workdir, tmp_path_factory) -> tuple[str, str]:
    """A run whose CTF file has moved since it was trained, and the reason it fails to
    load with, as the dashboard gives it."""
    moved = str(tmp_path_factory.mktemp("moved") / "ctf.pkl")
    run = linked_run(
        dashboard_workdir,
        tmp_path_factory.mktemp("ctf_moved") / "run",
        own={"config.yaml": with_its_ctf_moved(dashboard_workdir, moved)},
    )

    return run, f"FileNotFoundError: [Errno 2] No such file or directory: {moved!r}"


@pytest.fixture(scope="module")
def flat_run(tmp_path_factory) -> str:
    """A run with two latent dimensions and 60,000 particles (see ``synthetic_run``)."""
    folder = tmp_path_factory.mktemp("flat") / "run"
    return synthetic_run(folder, particles=60_000, zdim=2)


@pytest.fixture
def client(plain_run):
    """Asks a dashboard on ``plain_run`` what its pages ask it."""
    with dash_app.create_app(workdir=plain_run).test_client() as client:
        yield client


def figure_in(reply) -> dict:
    """The Plotly figure of a reply, its packed arrays as lists."""
    assert reply.status_code == 200, reply.get_data(as_text=True)[:300]
    return decode_plotly_figure(reply.get_json())


class TestPagesAndTheirAddresses:
    """Every address a browser may ask for, on a machine with no GPU."""

    @pytest.fixture(autouse=True)
    def _no_gpu(self):
        with _patch_explorer_volumes_eligible(False):
            yield

    @pytest.mark.parametrize(
        "address, title",
        [
            ("/", None),
            ("/explorer", "particle explorer"),
            ("/pairplot", "pair-plot generator"),
            ("/latent-3d", "3D visualizer"),
            ("/command-builder", "command builder"),
            ("/landscape-volpca", "volume sketched landscape explorer"),
            ("/landscape-full-3d", "3D volume landscapes"),
        ],
    )
    def test_a_page_answers_under_its_title(self, client, address, title) -> None:
        reply = client.get(address)
        named = re.search(
            r'class="nav-page-title">([^<]*)<', reply.get_data(as_text=True)
        )
        assert (reply.status_code, named and named[1]) == (200, title)

    @pytest.mark.parametrize(
        "run, address, says",
        [
            ("plain_run", "/trajectory", "Trajectory creator needs a CUDA GPU"),
            ("plain_run", "/landscape-volpca", "No landscape.N folders in this output"),
            ("plain_run", "/landscape-full-3d", "with at least three PCA columns"),
            ("flat_run", "/latent-3d", "needs at least three latent coordinates"),
        ],
    )
    def test_a_page_the_run_cannot_fill_says_what_is_missing(
        self, request, run, address, says
    ) -> None:
        app = dash_app.create_app(workdir=request.getfixturevalue(run))
        reply = app.test_client().get(address)
        assert reply.status_code == 200
        assert says in reply.get_data(as_text=True)

    @pytest.mark.parametrize(
        "old, new",
        [
            ("/abinit-builder", "/command-builder"),
            ("/filter", "/explorer"),
            ("/volume-viewer", "/trajectory"),
        ],
    )
    def test_an_old_address_leads_to_the_page_that_replaced_it(
        self, client, old, new
    ) -> None:
        reply = client.get(old)
        assert (reply.status_code, reply.headers["Location"]) == (302, new)

    @pytest.mark.parametrize(
        "address, status, leads_to",
        [
            ("/", 200, None),
            ("/command-builder", 200, None),
            ("/abinit-builder", 302, "/command-builder"),
            ("/explorer", 302, "/"),
            ("/pairplot", 302, "/"),
            ("/latent-3d", 302, "/"),
            ("/trajectory", 302, "/"),
            ("/landscape-volpca", 302, "/"),
            ("/filter", 302, "/"),
            ("/api/scatter", 302, "/"),
            ("/vendor/plotly.min.js", 200, None),
            ("/no/such/page", 404, None),
        ],
    )
    def test_without_a_run_only_the_landing_page_and_the_builder_answer(
        self, tmp_path, monkeypatch, address, status, leads_to
    ) -> None:
        """The builder needs no run, so its old address opens it, as it does with a run
        that fails to load; the other pages and their requests need one. (The old
        address led to the landing page.)
        """
        monkeypatch.chdir(tmp_path)
        reply = dash_app.create_app(workdir=None).test_client().get(address)
        assert (reply.status_code, reply.headers.get("Location")) == (status, leads_to)

    @pytest.mark.parametrize(
        "address, status, leads_to",
        [
            ("/", 200, None),
            ("/command-builder", 200, None),
            ("/abinit-builder", 302, "/command-builder"),
            ("/explorer", 302, "/"),
            ("/pairplot", 302, "/"),
            ("/latent-3d", 302, "/"),
            ("/trajectory", 302, "/"),
            ("/landscape-volpca", 302, "/"),
            ("/landscape-full-3d", 302, "/"),
            ("/filter", 302, "/"),
            ("/vendor/plotly.min.js", 200, None),
            ("/no/such/page", 404, None),
        ],
    )
    def test_a_run_that_fails_to_load_opens_only_the_landing_page_and_the_builder(
        self, ctf_moved, monkeypatch, address, status, leads_to
    ) -> None:
        """Every page answered Internal Server Error, the landing page included, with no
        menu to leave the run. It now says why (``TestSwitchingRunAndEpoch``)."""
        run, _ = ctf_moved
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        reply = app.test_client().get(address)
        assert (reply.status_code, reply.headers.get("Location")) == (status, leads_to)

    def test_a_script_of_a_page_whose_run_fails_to_load_gets_the_reason(
        self, ctf_moved, monkeypatch
    ) -> None:
        """It got an Internal Server Error page, which it cannot read."""
        run, reason = ctf_moved
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        replies = [
            client.get("/api/scatter?x=UMAP1&y=UMAP2"),
            client.post("/api/pairplot", json={}),
        ]
        said = {"error": f"Could not load the run in {run}: {reason}"}
        assert [(r.status_code, r.get_json()) for r in replies] == [(500, said)] * 2


@pytest.fixture(scope="class")
def run_with_a_landscape(dashboard_workdir, tmp_path_factory) -> str:
    """The trained run in a folder of its own, with a volume landscape."""
    run = linked_run(dashboard_workdir, tmp_path_factory.mktemp("landscape") / "run")
    _dashboard_write_minimal_landscape_volpca(run)

    return run


class TestAFolderThatIsGone:
    """The folder the dashboard was started in is removed while it runs (a temporary
    folder, or one deleted from another terminal): its pages do not need it, and a path
    given relative to it is refused with the reason.
    """

    # A request of each kind that names a file or a folder on the server, here by a
    # path relative to the folder the dashboard was started in.
    RELATIVE = {
        "a selection saved": ("/api/save_selection", {"rows": [1], "sel_dir": "mine"}),
        "a covariate file loaded": ("/api/load_covariate_pkl", {"path": "labels.pkl"}),
        "anchors imported": (
            "/api/trajectory_import_anchors",
            {"server_path": "a.txt"},
        ),
        "a folder browsed": ("/api/list_server_files?dir=mine", None),
        "volumes saved": (
            "/api/trajectory_save_volumes",
            {"volume_cache_id": "made", "out_dir": "volumes"},
        ),
        "GIFs saved": (
            "/api/landscape_volpca/save_animations",
            {"token": "made", "out_dir": "gifs"},
        ),
        "ChimeraX named": ("/api/set_chimerax_path", {"path": "chimerax/ChimeraX"}),
    }

    @pytest.fixture(autouse=True)
    def _no_gpu(self):
        with _patch_explorer_volumes_eligible(False):
            yield

    @pytest.mark.parametrize(
        "with_a_run, pages",
        [
            (
                True,
                [
                    "/",
                    "/explorer",
                    "/pairplot",
                    "/latent-3d",
                    "/command-builder",
                    "/landscape-volpca",
                    "/landscape-full-3d",
                    "/trajectory",
                ],
            ),
            (False, ["/", "/command-builder"]),
        ],
        ids=["a run", "no run"],
    )
    def test_every_page_answers_once_the_folder_is_gone(
        self, plain_run, tmp_path, monkeypatch, with_a_run, pages
    ) -> None:
        folder = tmp_path / "started here"
        folder.mkdir()
        monkeypatch.chdir(folder)
        app = dash_app.create_app(workdir=plain_run if with_a_run else None)
        folder.rmdir()
        client = app.test_client()
        answered = {page: client.get(page).status_code for page in pages}

        assert answered == dict.fromkeys(pages, 200)

    def test_a_dashboard_without_a_run_made_once_the_folder_is_gone_answers(
        self, tmp_path, monkeypatch
    ) -> None:
        """A program makes a dashboard without a run (``create_app``) in a folder that
        was removed before: it finds no run there to offer, and its pages answer.
        """
        folder = tmp_path / "started here"
        folder.mkdir()
        monkeypatch.chdir(folder)
        folder.rmdir()
        client = dash_app.create_app(workdir=None).test_client()
        pages = ["/", "/command-builder"]
        answered = {page: client.get(page).status_code for page in pages}

        assert answered == dict.fromkeys(pages, 200)

    @pytest.mark.parametrize("asked", list(RELATIVE))
    def test_a_path_relative_to_it_is_refused_with_the_reason(
        self, run_with_a_landscape, tmp_path, monkeypatch, asked
    ) -> None:
        monkeypatch.delenv("CHIMERAX_PATH", raising=False)  # else no page may name one
        folder = tmp_path / "started here"
        folder.mkdir()
        monkeypatch.chdir(folder)
        started_in = os.getcwd()
        app = dash_app.create_app(workdir=run_with_a_landscape)
        folder.rmdir()
        route, body = self.RELATIVE[asked]
        with _patch_explorer_volumes_eligible(True):
            reply = app.test_client().open(
                route, method="GET" if body is None else "POST", json=body
            )
        said = (reply.get_json(silent=True) or {}).get("error", "")
        # Not a route's own refusal of a folder that does not exist: it names the
        # folder the path was taken from, and why.
        reason = (
            f"is relative to the folder the dashboard was started in ({started_in}), "
            "which does not exist any more"
        )

        assert (reply.status_code, reason in said) == (400, True)


@pytest.fixture
def run_server_here(tmp_path, monkeypatch, temp_dir_of_its_own):
    """``run_server(workdir, while_serving, **options)`` in this process, as ``cryodrgn
    dashboard`` calls it in the folder ``tmp_path / "started here"``, on a port the
    system chooses unless ``options`` name one: in place of serving (``_serve``),
    ``while_serving`` is called with a client of the app that carries its token. What
    that returned (``"result"``) is given back with the folder the process worked in
    meanwhile (``"folder"``), the port of the socket it would have served on
    (``"port"``), its token (``"token"``) and the token its environment named then
    (``"named token"``).

    The dashboard's temporary folder is made in a temporary directory of the test's
    own. What ``run_server`` changes in this process (its folder, ``sys.path``,
    ``PATH``, ``CHIMERAX_PATH``) is undone after the test, and what would outlast the
    test is not done: its signal handlers, the end of the decode workers and of the
    render processes, the sweep of the temporary directory.
    """
    folder = tmp_path / "started here"
    folder.mkdir()
    monkeypatch.chdir(folder)
    monkeypatch.setattr(sys, "path", list(sys.path))
    monkeypatch.setenv("PATH", os.environ["PATH"])
    monkeypatch.setenv("CHIMERAX_PATH", "")
    for name in (
        "sweep_stale_tempdirs",
        "_exit_cleanly_on_termination_signals",
        "close_render_workers",
    ):
        monkeypatch.setattr(dash_app, name, lambda: None)
    monkeypatch.setattr(dash_app.decode_workers, "close", lambda: None)
    token = "the-token-of-this-test"

    def run(workdir, while_serving=lambda client: None, **options) -> dict:
        served: dict = {}

        def instead_of_serving(app, sock, host, debug) -> None:
            served["token"] = app.config["DASHBOARD_ACCESS_TOKEN"]
            client = app.test_client()
            client.set_cookie(app.config["DASHBOARD_ACCESS_COOKIE"], served["token"])
            served["folder"] = os.getcwd()
            served["address"], served["port"] = sock.getsockname()[:2]
            served["named token"] = os.environ.get("CRYODRGN_DASHBOARD_TOKEN")
            served["result"] = while_serving(client)

        monkeypatch.setattr(dash_app, "_serve", instead_of_serving)
        dash_app.run_server(workdir, **{"port": 0, "access_token": token, **options})

        return served

    return run


def python_dotenv() -> types.ModuleType:
    """A stand-in for python-dotenv, which the tests' environment lacks: the two
    functions Flask calls, which do what python-dotenv's do. ``find_dotenv`` looks for
    the file in the folder the process is in, then in each folder above it;
    ``dotenv_values`` reads its ``NAME=value`` lines.
    """
    module = types.ModuleType("dotenv")

    def find_dotenv(filename=".env", raise_error_if_not_found=False, usecwd=False):
        folder = os.getcwd()
        while not os.path.isfile(os.path.join(folder, filename)):
            if os.path.dirname(folder) == folder:
                return ""

            folder = os.path.dirname(folder)

        return os.path.join(folder, filename)

    def dotenv_values(path, encoding=None):
        with open(path, encoding=encoding) as fh:
            return dict(line.strip().split("=", 1) for line in fh if "=" in line)

    module.find_dotenv, module.dotenv_values = find_dotenv, dotenv_values

    return module


class TestTheFolderItServesFrom:
    """``cryodrgn dashboard`` serves from the root of the file system, a folder that no
    one removes while it runs: the folder it was started in may be removed meanwhile,
    and so may its temporary folder (a cleaner of /tmp removes folders left unused for
    days). (``run_server`` called in this process: ``run_server_here``.)
    """

    # The requests that read analyze's text files (numpy's text files look up the
    # folder they are read in).
    READ_FROM_ANALYZE = {
        "analyze's volumes": ("/api/volume_viewer/analyze_volumes", None),
        "the k-means centres as a path": (
            "/api/trajectory_kmeans_centers",
            {"x": "z0", "y": "z1", "mode": "direct"},
        ),
        "the volume landscape": ("/api/landscape_volpca/scatter", None),
    }

    def test_what_reads_analyzes_files_answers_once_its_temporary_folder_is_removed(
        self, run_server_here, dashboard_workdir, tmp_path
    ) -> None:
        """A cleaner of /tmp removes the dashboard's temporary folder while it serves:
        what reads analyze's text files still answers, and its decodes still find a
        volume of analyze's whose options they follow.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run")  # none of it read yet
        _dashboard_write_minimal_landscape_volpca(run)

        def asked_once_it_is_removed(client) -> dict:
            shutil.rmtree(tempdirs.session_root())
            with _patch_explorer_volumes_eligible(True):
                replies = {
                    name: client.open(
                        route, method="GET" if body is None else "POST", json=body
                    ).status_code
                    for name, (route, body) in self.READ_FROM_ANALYZE.items()
                }
            probe = analyze_volume_probe(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))

            return {"replies": replies, "a volume of analyze's": probe is not None}

        served = run_server_here(run, asked_once_it_is_removed)

        assert served["result"] == {
            "replies": dict.fromkeys(self.READ_FROM_ANALYZE, 200),
            "a volume of analyze's": True,
        }

    @pytest.mark.parametrize(
        "debug", [False, True], ids=["without --debug", "with --debug"]
    )
    def test_it_serves_from_the_root_and_with_debug_from_the_folder_it_was_started_in(
        self, run_server_here, plain_run, tmp_path, debug
    ) -> None:
        """With ``--debug``, Werkzeug's reloader starts the command line again in the
        folder the process is in, where the paths typed on it must name the files they
        named.
        """
        served = run_server_here(plain_run, debug=debug)
        started_in = os.path.realpath(tmp_path / "started here")

        assert served["folder"] == (started_in if debug else os.path.abspath(os.sep))

    @pytest.mark.parametrize(
        "skip, of_the_start_folder",
        [(None, "read"), ("1", None)],
        ids=["FLASK_SKIP_DOTENV unset", "FLASK_SKIP_DOTENV=1"],
    )
    def test_it_reads_the_dotenv_file_of_the_folder_it_was_started_in_only(
        self,
        run_server_here,
        plain_run,
        tmp_path,
        temp_dir_of_its_own,
        monkeypatch,
        skip,
        of_the_start_folder,
    ) -> None:
        """With python-dotenv, Flask reads the .env file of the folder the process is
        in, or of the nearest folder above it that has one, unless FLASK_SKIP_DOTENV
        says not to: the dashboard reads that of the folder it was started in, as
        before it moved, and never one above the folder it moves to, which here lies in
        the temporary directory, where any user of the machine may write one (/tmp).
        Each folder with a .env has a .flaskenv too, where the search for one ends:
        none above the test's folders is read into the environment of later tests.
        """
        monkeypatch.setitem(sys.modules, "dotenv", python_dotenv())

        if skip is None:
            monkeypatch.delenv("FLASK_SKIP_DOTENV", raising=False)
        else:
            monkeypatch.setenv("FLASK_SKIP_DOTENV", skip)

        moves_to = temp_dir_of_its_own / "served from here"
        moves_to.mkdir()
        monkeypatch.setattr(dash_app.decode_workers, "FOLDER", str(moves_to))
        written = {
            "the temporary directory's": (temp_dir_of_its_own, "CRYODRGN_TEST_OF_TMP"),
            "the start folder's": (tmp_path / "started here", "CRYODRGN_TEST_OF_START"),
        }
        for folder, name in written.values():
            (folder / ".env").write_text(f"{name}=read\n")
            (folder / ".flaskenv").write_text("")
            monkeypatch.setenv(name, "")  # so that the end of the test unsets it again
            monkeypatch.delenv(name)
        run_server_here(plain_run)
        read = {which: os.environ.get(name) for which, (_, name) in written.items()}

        assert read == {
            "the temporary directory's": None,
            "the start folder's": of_the_start_folder,
        }

    def test_a_relative_plot_inds_names_a_file_of_the_folder_it_was_started_in(
        self, run_server_here, plain_run, tmp_path
    ) -> None:
        """A program that runs the dashboard names the file of the particles to select
        (``plot_inds``) by a path relative to its folder (the command line of
        ``cryodrgn dashboard`` makes it absolute): the explorer opens with those
        particles selected.
        """
        write(tmp_path / "started here" / "kept.pkl", np.array([2, 4, 6]))

        def selected_as_the_explorer_opens(client) -> list:
            page = client.get("/explorer").get_data(as_text=True)

            return json.loads(re.search(r"initialRows: (\[[^\]]*\])", page)[1])

        served = run_server_here(
            plain_run, selected_as_the_explorer_opens, plot_inds="kept.pkl"
        )

        assert served["result"] == [2, 4, 6]

    def test_path_never_names_another_folder_when_the_start_folders_name_holds_a_colon(
        self, run_server_here, plain_run, tmp_path, monkeypatch
    ) -> None:
        """``PATH`` has an empty entry (as ``PATH=$UNSET:$PATH`` makes it), which names
        the folder the dashboard was started in, and that folder's name holds a ``:``
        (a time of day, say), which separates the entries of ``PATH``: an entry made of
        its path would name the folder of its name cut at the ``:``, which anyone may
        have made, and a program there would run in place of the user's.
        """
        start, cut = tmp_path / "run:1", tmp_path / "run"
        for folder in (start, cut):
            folder.mkdir()
        program = write(cut / "program_of_another_folder", "#!/bin/sh\necho other\n")
        os.chmod(program, 0o755)
        monkeypatch.setenv("PATH", os.pathsep + "/usr/bin:/bin")
        monkeypatch.chdir(start)
        served = run_server_here(
            plain_run, lambda client: shutil.which("program_of_another_folder")
        )

        assert served["result"] is None

    def test_a_path_entry_of_the_home_folder_is_left_for_bash(
        self, run_server_here, plain_run, tmp_path, monkeypatch
    ) -> None:
        """``export PATH="~/bin:$PATH"``, quoted, puts ``~/bin`` itself on ``PATH``,
        which bash takes from the home folder in its own lookups: a script that starts
        ChimeraX (``CHIMERAX_PATH`` may name one) still finds the programs there.
        """
        home = tmp_path / "home"
        (home / "bin").mkdir(parents=True)
        program = write(home / "bin" / "program_of_the_home", "#!/bin/sh\necho ran\n")
        os.chmod(program, 0o755)
        monkeypatch.setenv("HOME", str(home))
        monkeypatch.setenv("PATH", "~/bin:/usr/bin:/bin")

        def run_by_bash(client) -> str:
            ran = ["/bin/bash", "-c", "program_of_the_home"]

            return subprocess.run(ran, capture_output=True, text=True).stdout

        served = run_server_here(plain_run, run_by_bash)

        assert served["result"] == "ran\n"

    def test_a_program_that_ran_it_is_back_in_its_folder_once_it_returns(
        self, run_server_here, plain_run, tmp_path
    ) -> None:
        """``run_server`` returns when it is interrupted (Werkzeug's server takes Ctrl-C
        for the end of serving): a notebook that ran it goes on in its own folder, where
        its relative paths name the files they named before.
        """
        run_server_here(plain_run)

        assert os.getcwd() == os.path.realpath(tmp_path / "started here")

    def test_a_program_that_ran_it_finds_modules_and_programs_in_the_folder_it_goes_to(
        self, run_server_here, plain_run, tmp_path, monkeypatch
    ) -> None:
        """A notebook (IPython puts ``''`` on ``sys.path``) runs it, and once it returns
        goes on in another folder: ``''`` of ``sys.path`` and ``.`` of ``PATH`` name
        that folder, as they did before it ran.
        """
        import importlib.util

        other = tmp_path / "other"
        other.mkdir()
        write(other / "module_of_the_other_folder.py", "")
        program = write(other / "program_of_the_other_folder", "#!/bin/sh\n")
        os.chmod(program, 0o755)
        monkeypatch.setattr(sys, "path", ["", *sys.path])
        monkeypatch.setenv("PATH", os.pathsep.join([".", os.environ["PATH"]]))
        run_server_here(plain_run)
        monkeypatch.chdir(other)
        importlib.invalidate_caches()
        found = (
            importlib.util.find_spec("module_of_the_other_folder") is not None,
            shutil.which("program_of_the_other_folder"),
        )

        assert found == (True, os.path.join(".", "program_of_the_other_folder"))

    def test_a_chimerax_chosen_on_its_page_is_for_that_run_only(
        self, run_server_here, plain_run, tmp_path
    ) -> None:
        """A notebook with no ChimeraX named runs it, chooses one on its page, and runs
        it again once it returns: the second run's page takes another ChimeraX, as the
        first's did, and once each returned the notebook has none named.
        """
        chosen = []
        for name in ("first", "second"):
            program = write(tmp_path / f"the {name} chimerax", "#!/bin/sh\n")
            os.chmod(program, 0o755)

            def choose(client, program=program) -> int:
                reply = client.post("/api/set_chimerax_path", json={"path": program})

                return reply.status_code

            chosen.append(run_server_here(plain_run, choose)["result"])

        assert (chosen, os.environ["CHIMERAX_PATH"]) == ([200, 200], "")

    def test_a_chimerax_chosen_where_none_is_named_is_for_that_run_only(
        self, run_server_here, plain_run, tmp_path, monkeypatch
    ) -> None:
        """As above, in a notebook whose environment has no ``CHIMERAX_PATH`` at all
        (above it is set to nothing): once each run returned the notebook has none
        again, and the second run's page takes another ChimeraX, as the first's did.
        """
        monkeypatch.delenv("CHIMERAX_PATH", raising=False)  # run_server_here sets it
        chosen, named = [], []
        for name in ("first", "second"):
            program = write(tmp_path / f"the {name} chimerax", "#!/bin/sh\n")
            os.chmod(program, 0o755)

            def choose(client, program=program) -> int:
                reply = client.post("/api/set_chimerax_path", json={"path": program})

                return reply.status_code

            chosen.append(run_server_here(plain_run, choose)["result"])
            named.append(os.environ.get("CHIMERAX_PATH"))

        assert (chosen, named) == ([200, 200], [None, None])

    def test_a_chimerax_named_from_the_folder_it_is_run_from_is_that_folders(
        self, run_server_here, plain_run, tmp_path, monkeypatch
    ) -> None:
        """A notebook names its ChimeraX relative to the folder it is in, and runs it
        from one folder, then from another: each run takes the program of the folder
        it is run from.
        """
        monkeypatch.setenv("CHIMERAX_PATH", os.path.join("tools", "chimerax"))
        used, programs = [], []
        for folder in (tmp_path / "started here", tmp_path / "other"):
            (folder / "tools").mkdir(parents=True)
            program = write(folder / "tools" / "chimerax", "#!/bin/sh\n")
            os.chmod(program, 0o755)
            programs.append(os.path.realpath(program))
            monkeypatch.chdir(folder)
            served = run_server_here(
                plain_run, lambda client: os.path.realpath(os.environ["CHIMERAX_PATH"])
            )
            used.append(served["result"])

        assert used == programs


class TestThePortItServesOn:
    """The port a dashboard serves on is bound before its link is printed or logged
    (``serving_socket``), for a program that runs it in its own process
    (``run_server_here``) as for ``cryodrgn dashboard`` (``TestDashboardCLIPort`` of
    ``test_dashboard_command_builder.py``), whose ``--debug`` runs the command line
    again in a process that serves.
    """

    def test_a_program_that_names_no_port_is_served_on_the_first_free_one(
        self, run_server_here, plain_run, monkeypatch
    ) -> None:
        """As ``cryodrgn dashboard`` without ``--port``: the default port is in use, and
        the port after it is free.
        """
        with ports_in_a_row(PORT_IN_USE, PORT_LEFT_BY_A_DASHBOARD) as (held, free):
            monkeypatch.setattr(dash_app, "DEFAULT_PORT", held)
            served = run_server_here(plain_run, port=None)

        assert served["port"] == free

    def test_a_program_that_names_a_port_in_use_is_refused_and_is_back_in_its_folder(
        self, run_server_here, plain_run, tmp_path
    ) -> None:
        """It ends the process with the reason, as Werkzeug's server did; a program that
        catches the end goes on in its own folder.
        """
        with ports_in_a_row(PORT_IN_USE) as (held,):
            with pytest.raises(SystemExit) as refused:
                run_server_here(plain_run, port=held)

        assert (str(refused.value), os.getcwd()) == (
            f"Port {held} is in use on 127.0.0.1: choose another port with --port, or "
            "leave out --port to take the first free port from "
            f"{dash_app.DEFAULT_PORT} up.",
            os.path.realpath(tmp_path / "started here"),
        )

    def test_the_link_it_logs_for_a_program_names_the_port_it_serves_on(
        self, run_server_here, plain_run, caplog
    ) -> None:
        """A program that gives it no token finds the link in the log: to the port the
        system chose for ``port=0``, where it named port 0.
        """
        with caplog.at_level("WARNING", logger="cryodrgn.dashboard"):
            served = run_server_here(plain_run, access_token=None)
        said = [r.getMessage() for r in caplog.records if r.name == dash_app.__name__]
        link = f"http://127.0.0.1:{served['port']}/?token={served['token']}"

        assert said == [f"Dashboard link: {link}"]

    @pytest.mark.parametrize("host", ["", None])
    def test_a_program_that_names_no_host_is_served_on_127_0_0_1(
        self, run_server_here, plain_run, host
    ) -> None:
        """Flask's ``app.run`` served an empty host, or None, on 127.0.0.1: not on every
        address of the machine, and without an error.
        """
        served = run_server_here(plain_run, host=host)

        assert served["address"] == "127.0.0.1"

    def test_a_program_that_names_its_port_as_text_is_served_on_it(
        self, run_server_here, plain_run
    ) -> None:
        """Flask's ``app.run`` took a port given as text (``"0"``: one the system
        chooses).
        """
        served = run_server_here(plain_run, port="0")

        assert served["port"] > 0

    @pytest.mark.parametrize("named", [None, "a token of the user's"])
    def test_with_debug_it_names_its_token_for_the_process_the_reloader_starts(
        self, run_server_here, plain_run, monkeypatch, named
    ) -> None:
        """With ``debug``, Werkzeug's reloader runs the command line again in a process
        that serves: while it serves, the environment names its token, which that
        process takes (``new_access_token``), so that the link printed opens the
        dashboard there. Once it returns, the environment names what it named before.
        """
        if named is None:
            monkeypatch.delenv("CRYODRGN_DASHBOARD_TOKEN", raising=False)
        else:
            monkeypatch.setenv("CRYODRGN_DASHBOARD_TOKEN", named)

        served = run_server_here(plain_run, debug=True)

        assert (served["named token"], os.environ.get("CRYODRGN_DASHBOARD_TOKEN")) == (
            served["token"],
            named,
        )

    @pytest.mark.skipif(not hasattr(os, "killpg"), reason="needs POSIX sessions")
    def test_with_debug_the_link_printed_opens_the_dashboard_before_and_after_a_reload(
        self, tmp_path
    ) -> None:
        """``cryodrgn dashboard --debug``: Werkzeug's reloader runs the command line
        again in a process that serves, and again each time a module it imported
        changes. The command prints one link, to the port the system chose for
        ``--port 0``, and the dashboard takes it before and after a reload: a 302 sets
        its cookie. (The link named port 0, with a token no process served; the process
        the reloader started printed another link, and each reload made a new token.)
        """
        module = tmp_path / "changed_while_it_serves.py"
        module.write_text("")
        (tmp_path / "started here").mkdir()
        start = (
            "import changed_while_it_serves; "
            "from cryodrgn.command_line import main_commands; main_commands()"
        )
        env = dict(os.environ, TMPDIR=str(tmp_path))
        env.pop("CRYODRGN_DASHBOARD_TOKEN", None)
        paths = (CODE, str(tmp_path), env.get("PYTHONPATH"))
        env["PYTHONPATH"] = os.pathsep.join(p for p in paths if p)
        argv = ["-W", "ignore::SyntaxWarning", "-c", start, "dashboard", "--debug"]
        process = subprocess.Popen(
            [sys.executable, *argv, "--port", "0", "--no-browser", "-vv"],
            cwd=tmp_path / "started here",
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            start_new_session=True,
        )
        lines: queue.Queue = queue.Queue()
        printed: list[str] = []

        def read() -> None:
            for line in process.stdout:
                lines.put(line.rstrip("\n"))

        reading = threading.Thread(target=read, daemon=True)
        reading.start()

        def next_line(pattern: str) -> re.Match:
            while True:
                try:
                    printed.append(lines.get(timeout=120))
                except queue.Empty:
                    said = "\n".join(printed)
                    raise AssertionError(f"no line like {pattern!r} after:\n{said}")

                found = re.search(pattern, printed[-1])

                if found:
                    return found

        def answer_to(link: str) -> int:
            address = urlsplit(link)
            asked = http.client.HTTPConnection("127.0.0.1", address.port, timeout=120)
            try:
                asked.request("GET", f"{address.path}?{address.query}")

                return asked.getresponse().status
            finally:
                asked.close()

        try:
            link = next_line(r"^cryoDRGN dashboard: (\S+)$")[1]
            # Answered once the reloader of the process that serves watches the module.
            before = answer_to(link)
            changed = module.stat().st_mtime + 10
            os.utime(module, (changed, changed))
            next_line(r"Detected change in .*changed_while_it_serves\.py")
            next_line(r"Restarting with")  # the process that served has ended
            after = answer_to(link)
        finally:
            os.killpg(process.pid, signal.SIGTERM)
            try:
                process.wait(timeout=60)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
            reading.join(60)
            process.stdout.close()
        while not lines.empty():
            printed.append(lines.get())
        links = [line for line in printed if line.startswith("cryoDRGN dashboard:")]

        assert (before, after, len(links), urlsplit(link).port > 0) == (
            302,
            302,
            1,
            True,
        )


class TestScatterRoute:
    """``/api/scatter``, which draws the 2-D plot of the explorer and of the trajectory
    creator, asked about the trained run of 100 particles."""

    AXES = "/api/scatter?x=UMAP1&y=UMAP2"

    @pytest.mark.parametrize(
        "asked, points, drawn_with, legend",
        [
            ("&color=labels&filter_ui=1", 100, "scattergl", "discrete"),
            ("&color=labels&explorer_scatter=1", 100, "scattergl", "discrete"),
            ("&color=labels", 100, "scattergl", "discrete"),
            ("&color=znorm", 100, "scattergl", "continuous"),
            ("&color=none&marker_size=3", 100, "scattergl", None),
            ("&color=none&use_svg=1", 100, "scatter", None),
            ("&color=none&full=1", 100, "scattergl", None),
            ("&color=none&max_points=2", 2, "scattergl", None),
            ("&color=none&max_points=many", 100, "scattergl", None),
        ],
    )
    def test_what_is_asked_decides_points_renderer_and_legend(
        self, client, asked, points, drawn_with, legend
    ) -> None:
        """WebGL markers are the rule: SVG ones do not scale to a whole dataset."""
        figure = figure_in(client.get(self.AXES + asked))
        trace = figure["data"][0]
        colours = figure["layout"].get("meta", {}).get("cdrgn_color_legend", {})
        shown = (len(trace["customdata"]), trace["type"], colours.get("type"))
        assert shown == (points, drawn_with, legend)

    @pytest.mark.parametrize("x, y", [("z0", "z3"), ("PC1", "znorm")])
    def test_the_points_are_the_rows_of_the_runs_table(
        self, client, plain_run, x, y
    ) -> None:
        """And the latent columns of the table are ``z.N.pkl`` as the run wrote it."""
        table = EXPERIMENT_STORE.get_experiment(plain_run, ANALYZE_EPOCH, -1).plot_df
        trace = figure_in(client.get(f"/api/scatter?x={x}&y={y}&full=1"))["data"][0]
        assert [int(row[1]) for row in trace["customdata"]] == list(range(100))
        assert trace["x"] == pytest.approx(table[x].tolist())
        assert trace["y"] == pytest.approx(table[y].tolist())
        with open(os.path.join(plain_run, f"z.{ANALYZE_EPOCH}.pkl"), "rb") as fh:
            latents = pickle.load(fh)
        assert table[["z0", "z3"]].to_numpy() == pytest.approx(latents[:, [0, 3]])

    def test_rows_named_in_the_request_are_marked_in_the_plot(self, client) -> None:
        figure = figure_in(
            client.get(self.AXES + "&color=labels&preselect_rows=3,7,11")
        )
        marked = figure["layout"]["meta"]["cdrgn_preselected"]
        rows = sorted(figure["data"][0]["customdata"][i][1] for i in marked)
        assert rows == [3, 7, 11]

    def test_a_colour_chosen_for_a_label_is_used_for_its_points(self, client) -> None:
        chosen = quote('{"1": "#ff0000"}')
        figure = figure_in(
            client.get(f"{self.AXES}&color=labels&discrete_label_colors={chosen}")
        )
        trace = figure["data"][0]
        red = {
            row[2]
            for row, colour in zip(trace["customdata"], trace["marker"]["color"])
            if colour == "#ff0000"
        }
        legend = figure["layout"]["meta"]["cdrgn_color_legend"]["items"]
        assert red == {"1"}
        assert [i["color"] for i in legend if i["label"] == "1"] == ["#ff0000"]

    @pytest.mark.parametrize(
        "palette, first_colour",
        [
            (None, "#440154"),
            ("viridis", "#440154"),
            ("PLASMA", "#0d0887"),
            ("  Plasma  ", "#0d0887"),
            ("TURBO", "#30123b"),
            ("not_a_real_palette", "#440154"),
        ],
    )
    def test_a_palette_is_known_by_its_name_in_any_case_and_else_viridis(
        self, client, palette, first_colour
    ) -> None:
        asked = self.AXES + "&color=znorm" + (f"&palette={palette}" if palette else "")
        scale = figure_in(client.get(asked))["data"][0]["marker"]["colorscale"]
        assert scale[0] == [0.0, first_colour]

    def test_the_preview_of_some_particles_is_a_picture(self, client) -> None:
        reply = client.get("/api/preview_montage?rows=0,1,2,3")
        assert (reply.status_code, reply.data[:8]) == (200, b"\x89PNG\r\n\x1a\n")

    @pytest.mark.parametrize(
        "limit, asked, points",
        [
            (None, "&explorer_scatter=1", 60_000),
            ("50000", "&explorer_scatter=1", 50_000),
            ("10", "&explorer_scatter=1", 50_000),
            ("not a number", "&explorer_scatter=1", 60_000),
            ("50000", "&filter_ui=1", 50_000),
            ("50000", "&full=1", 60_000),
            ("50000", "", 60_000),
            ("50000", "&max_points=7", 7),
        ],
    )
    def test_the_limit_on_plotted_points(
        self, flat_run, monkeypatch, limit, asked, points
    ) -> None:
        """``--filter-max N`` (``CRYODRGN_DASHBOARD_FILTER_MAX_POINTS``) limits the
        plots of the explorer, to no fewer than 50,000 points; a plot that asks for the
        full table, or names a limit of its own, is not affected. The run has 60,000."""
        from cryodrgn.dashboard.figure_columns import decode_figure_columns

        if limit is None:
            monkeypatch.delenv("CRYODRGN_DASHBOARD_FILTER_MAX_POINTS", raising=False)
        else:
            monkeypatch.setenv("CRYODRGN_DASHBOARD_FILTER_MAX_POINTS", limit)
        client = dash_app.create_app(workdir=flat_run).test_client()
        reply = client.get("/api/scatter?x=z0&y=z1&color=none&wire=columns" + asked)
        assert reply.status_code == 200
        assert decode_figure_columns(reply.data)[1]["n"] == points


class TestRefusedRequests:
    """A request that cannot be met is refused with status 400 and the reason."""

    PAIRPLOT = {"color_col": "labels", "diagonal_emb": "umap", "upper_style": "scatter"}
    SCATTER = "/api/scatter?x=UMAP1&y=UMAP2"

    @pytest.mark.parametrize(
        "method, address, body, reason",
        [
            ("get", "/api/scatter?x=labels&y=notacolumn", None, "bad axis column"),
            ("get", SCATTER + "&color=bogus", None, "bad color column"),
            ("get", SCATTER + "&preselect_rows=0,foo", None, "invalid preselect_rows"),
            (
                "get",
                SCATTER
                + "&color=labels&discrete_label_colors="
                + quote('{"1": "red"}'),
                None,
                "Bad hex colour",
            ),
            ("get", "/api/preview_montage?rows=0,foo,2", None, "rows must be integers"),
            ("post", "/api/pairplot", {"diagonal_emb": "pc"}, "Choose a color"),
            (
                "post",
                "/api/pairplot",
                {**PAIRPLOT, "diagonal_emb": "bogus"},
                "diagonal_emb must be pc or umap",
            ),
            (
                "post",
                "/api/pairplot",
                {**PAIRPLOT, "upper_style": "stack"},
                "upper_style must be scatter or hex",
            ),
            (
                "post",
                "/api/pairplot",
                {**PAIRPLOT, "color_col": "z0"},
                "Latent z columns cannot be used as the color covariate",
            ),
            ("post", "/api/save_selection", {"rows": []}, "No particles selected"),
            ("post", "/api/save_selection", {"rows": [0, 999999]}, "out of range"),
            (
                "post",
                "/api/covariate_legend_context",
                {"column": "z0", "scope": "landscape_full_sampled"},
                "Landscape full outputs not found",
            ),
            ("get", "/api/list_server_files?dir=/no/such", None, "directory not found"),
        ],
    )
    def test_the_reply_says_what_is_wrong(
        self, client, method, address, body, reason
    ) -> None:
        reply = getattr(client, method)(address, json=body)
        assert reply.status_code == 400, reply.get_data(as_text=True)[:300]
        assert reason in reply.get_json()["error"]


class TestSwitchingRoutes:
    """What ``/api/set_workdir`` and ``/api/set_epoch`` answer when the navigation bar's
    menus could not have sent the request, or the folder has changed since the page was
    drawn. (The switches a user makes are in ``TestSwitchingRunAndEpoch``.)"""

    @staticmethod
    def analysis_shown(client) -> str | None:
        """The analysis folder of the epoch a browser is shown (the run folder when that
        analysis is gone), or None when its pages fail.
        """
        reply = client.get("/api/list_server_files")

        if reply.status_code != 200:
            return None

        return os.path.basename(reply.get_json()["dir"])

    @pytest.mark.parametrize(
        "started_on, route, body, reply",
        [
            ("a run", "set_epoch", {"epoch": 2}, {"ok": True, "epoch": 2}),
            (
                "a run",
                "set_epoch",
                {"epoch": 9},
                "Epoch not available for this output folder.",
            ),
            ("a run", "set_epoch", {"epoch": "abc"}, "Invalid epoch."),
            ("a run", "set_epoch", {}, "Invalid epoch."),
            ("a run", "set_workdir", {"workdir": "/no/such"}, "Invalid output folder."),
            ("a run", "set_workdir", {}, "Cannot clear output folder in this mode."),
            ("a folder", "set_epoch", {"epoch": 2}, "Select an output folder first."),
            ("a folder", "set_workdir", {"workdir": "/etc"}, "Invalid output folder."),
            ("a folder", "set_workdir", {}, {"ok": True, "workdir": None}),
            ("nothing", "set_workdir", {}, "No output folders available."),
        ],
    )
    def test_a_switch_is_answered_or_refused_with_the_reason(
        self, plain_run, tmp_path, monkeypatch, started_on, route, body, reply
    ) -> None:
        monkeypatch.chdir(tmp_path)  # no run beside the dashboard started on nothing
        app = {
            "a run": lambda: dash_app.create_app(workdir=plain_run),
            "a folder": lambda: on_folder(os.path.dirname(plain_run)),
            "nothing": lambda: dash_app.create_app(workdir=None),
        }[started_on]()
        got = app.test_client().post(f"/api/{route}", json=body)
        refused = isinstance(reply, str)
        expected = (400, {"error": reply}) if refused else (200, reply)
        assert (got.status_code, got.get_json()) == expected

    def test_a_run_that_cannot_be_loaded_is_refused_and_the_one_in_use_stays(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Here a run analysed without k-means. Once accepted, every page of the browser
        answered Internal Server Error, with no menu left to switch back with.
        """
        without_clusters = {f"analyze.{ANALYZE_EPOCH}/kmeans5": None}
        good = linked_run(dashboard_workdir, tmp_path / "runs" / "analysed")
        half = linked_run(
            dashboard_workdir, tmp_path / "runs" / "half", own=without_clusters
        )
        app = on_folder(tmp_path / "runs")
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        assert (
            client.post("/api/set_workdir", json={"workdir": good}).status_code == 200
        )
        refused = client.post("/api/set_workdir", json={"workdir": half})
        landing_page = client.get("/")
        missing = (
            f"No epoch of {half} has an analysis with k-means outputs yet (is cryodrgn "
            "analyze still running?)"
        )
        assert (refused.status_code, refused.get_json(), landing_page.status_code) == (
            400,
            {"error": missing},
            200,
        )

    def test_an_epoch_whose_analysis_is_gone_is_refused_and_the_one_in_use_stays(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, 2))
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        assert client.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, "analyze.1"))
        refused = client.post("/api/set_epoch", json={"epoch": 1})
        landing_page = client.get("/")
        assert (refused.status_code, landing_page.status_code) == (400, 200)

    def test_an_epoch_analysed_while_the_dashboard_runs_can_be_chosen(
        self, dashboard_workdir, tmp_path
    ) -> None:
        run = linked_run(dashboard_workdir, tmp_path / "run")
        client = dash_app.create_app(workdir=run).test_client()
        assert client.get("/").status_code == 200
        shutil.copytree(  # analyze run on epoch 3, which has its z.3.pkl
            os.path.join(run, f"analyze.{ANALYZE_EPOCH}"),
            os.path.join(run, "analyze.3"),
            symlinks=True,
        )
        chosen = client.post("/api/set_epoch", json={"epoch": 3})
        landing_page = client.get("/")
        assert (chosen.status_code, chosen.get_json(), landing_page.status_code) == (
            200,
            {"ok": True, "epoch": 3},
            200,
        )

    def test_an_epoch_still_being_analysed_is_taken_only_once_its_k_means_are_there(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Chosen while analyze wrote its PC volumes, the epoch was taken, and every
        page of the browser then answered Internal Server Error until the k-means were
        there (for good if analyze stopped before).
        """
        run = linked_run(dashboard_workdir, tmp_path / "run")
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        assert client.get("/").status_code == 200
        analysis = analysis_under_way(run, dashboard_workdir, 3)
        refused = client.post("/api/set_epoch", json={"epoch": 3})
        landing_page = client.get("/")
        analysis_done(analysis, dashboard_workdir)
        chosen = client.post("/api/set_epoch", json={"epoch": 3})
        its_landing_page = client.get("/")
        assert {
            "while it is analysed": (
                refused.status_code,
                refused.get_json(),
                landing_page.status_code,
            ),
            "once it is": (
                chosen.status_code,
                chosen.get_json(),
                its_landing_page.status_code,
            ),
        } == {
            "while it is analysed": (
                400,
                {
                    "error": "The analysis of epoch 3 has no k-means outputs yet (is "
                    "cryodrgn analyze still running?)"
                },
                200,
            ),
            "once it is": (200, {"ok": True, "epoch": 3}, 200),
        }

    def test_an_epoch_whose_k_means_were_removed_since_it_was_listed_is_refused(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """The run's list of epochs, kept while its folder's time stays, still offered
        it: once it was taken, every page of the browser answered Internal Server Error,
        the switch back included.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        assert client.get("/").status_code == 200
        # by hand, as before analyze runs again: the time of the run folder stays
        os.remove(os.path.join(run, "analyze.1", "kmeans5"))
        refused = client.post("/api/set_epoch", json={"epoch": 1})
        landing_page = client.get("/")
        missing = (
            "The analysis of epoch 1 has no k-means outputs yet (is cryodrgn analyze "
            "still running?)"
        )
        assert (refused.status_code, refused.get_json(), landing_page.status_code) == (
            400,
            {"error": missing},
            200,
        )

    @pytest.mark.parametrize(
        "folder, asked, reason",
        [
            (
                "kmeans7",
                5,
                "The analysis of epoch 1 has no k-means outputs for k=5 (cryodrgn "
                "analyze --ksample 5 makes them)",
            ),
            (
                "kmeans5_old",
                -1,
                "The analysis of epoch 1 has no k-means outputs yet (is cryodrgn "
                "analyze still running?)",
            ),
        ],
        ids=["other than asked for", "only kept aside"],
    )
    def test_an_epoch_without_the_k_means_its_run_is_loaded_with_is_refused(
        self, dashboard_workdir, tmp_path, monkeypatch, folder, asked, reason
    ) -> None:
        """Any ``kmeans*/labels.pkl`` passed, whatever ``--kmeans K`` asked for and
        whatever the folder's name, where a run is loaded with ``kmeans{K}`` or the
        first folder named ``kmeans`` and a number: once such an epoch was taken, every
        page of the browser answered Internal Server Error ("No k-means results for
        k=5", "No k-means outputs found under the analysis folder."), the switch back
        included.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        analysed_with_k_means_named(run, 1, folder)
        app = dash_app.create_app(workdir=run, kmeans=asked)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        refused = client.post("/api/set_epoch", json={"epoch": 1})
        landing_page = client.get("/")
        assert (refused.status_code, refused.get_json(), landing_page.status_code) == (
            400,
            {"error": reason},
            200,
        )

    @pytest.mark.parametrize("started_on", ["a run", "a folder"])
    def test_a_browser_whose_run_fails_to_load_can_switch_away(
        self, dashboard_workdir, tmp_path, monkeypatch, started_on
    ) -> None:
        """A switch loaded the run in use first, as every other request does, and failed
        with it: the browser had no way to another epoch or run.
        """
        runs = tmp_path / "runs"
        # analyze writing the UMAP, after the k-means: the file is there, still empty
        empty_umap = {f"analyze.{ANALYZE_EPOCH}/umap.pkl": ""}
        failing = linked_run(
            dashboard_workdir,
            runs / "failing",
            epochs=(1, ANALYZE_EPOCH),
            own=empty_umap,
        )
        other = linked_run(dashboard_workdir, runs / "other")
        app, switch, shown = {
            "a run": (
                lambda: dash_app.create_app(workdir=failing),
                ("set_epoch", {"epoch": 1}),
                ("failing", 1),
            ),
            "a folder": (
                lambda: on_folder(runs),
                ("set_workdir", {"workdir": other}),
                ("other", ANALYZE_EPOCH),
            ),
        }[started_on]
        app = app()
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()

        if started_on == "a folder":
            client.post("/api/set_workdir", json={"workdir": failing})

        failed = client.get("/")
        route, body = switch
        switched = client.post(f"/api/{route}", json=body)
        landing_page = client.get("/")
        assert {
            "its run": (failed.status_code, run_error_shown(failed)),
            "the switch": switched.status_code,
            "the run it switched to": (
                landing_page.status_code,
                run_error_shown(landing_page),
            ),
            "held": runs_held(runs),
        } == {
            "its run": (200, "EOFError: Ran out of input"),
            "the switch": 200,
            "the run it switched to": (200, None),
            "held": {shown},
        }

    def test_an_epoch_chosen_as_the_first_request_after_a_restart_stays(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """The switch marks the session as one of this process itself: it does not load
        the run in use, which marked it before.
        """
        monkeypatch.setenv("CRYODRGN_DASHBOARD_SECRET", "kept-between-launches")
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        before = dash_app.create_app(workdir=run).test_client()
        assert before.get("/").status_code == 200
        after = dash_app.create_app(workdir=run).test_client()  # on its latest epoch
        after.set_cookie("session", before.get_cookie("session").value)
        chosen = after.post("/api/set_epoch", json={"epoch": 1})
        shown = after.get("/api/list_server_files").get_json()["dir"]
        assert (chosen.status_code, shown) == (200, os.path.join(run, "analyze.1"))

    def test_a_run_started_while_its_only_analysis_is_under_way_says_what_is_missing(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Its pages failed with "No z.N.pkl epochs in workdir." (The folder menu's
        words for such a run are in the test of a run that cannot be loaded.)
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=())
        analysis_under_way(run, dashboard_workdir, ANALYZE_EPOCH)
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        missing = (
            f"No epoch of {run} has an analysis with k-means outputs yet (is cryodrgn "
            "analyze still running?)"
        )
        assert run_error_shown(app.test_client().get("/")) == f"RuntimeError: {missing}"

    def test_a_run_whose_folder_is_removed_says_it_has_no_analysed_epoch_any_more(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Its pages asked whether cryodrgn analyze was still running."""
        runs = tmp_path / "runs"
        gone = linked_run(dashboard_workdir, runs / "gone")
        other = linked_run(dashboard_workdir, runs / "other")
        app = on_folder(runs)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.post("/api/set_workdir", json={"workdir": gone}).status_code == 200
        assert mine.get("/").status_code == 200
        picked = theirs.post("/api/set_workdir", json={"workdir": other})
        assert picked.status_code == 200
        shutil.rmtree(gone)
        missing = f"{gone} has no analysed epoch (z.N.pkl beside analyze.N/) any more."
        assert run_error_shown(mine.get("/")) == f"RuntimeError: {missing}"

    def test_a_run_picked_in_the_folder_menu_stays_open_while_an_epoch_is_analysed(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """The browser followed the run's latest epoch: once analyze had made the folder
        of another, every page answered Internal Server Error, with no action of the
        user's.
        """
        run = linked_run(dashboard_workdir, tmp_path / "runs" / "analysed")
        app = on_folder(tmp_path / "runs")
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        picked = client.post("/api/set_workdir", json={"workdir": run})
        landing_page = client.get("/")
        analysis_under_way(run, dashboard_workdir, 3)
        while_analysed = client.get("/")
        replies = (picked, landing_page, while_analysed)
        assert [reply.status_code for reply in replies] == [200, 200, 200]

    @pytest.mark.parametrize("asked", [-1, 3], ids=["none asked", "that one asked"])
    def test_a_dashboard_started_while_an_epoch_is_analysed_stays_on_the_one_it_shows(
        self, dashboard_workdir, tmp_path, asked
    ) -> None:
        """It started on the epoch under way and showed another until that epoch's
        k-means were written; then its pages moved to it with no switch made, and the
        server held both runs.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run")
        analysis = analysis_under_way(run, dashboard_workdir, 3)
        client = dash_app.create_app(workdir=run, epoch=asked).test_client()
        shown = client.get("/api/list_server_files").get_json()["dir"]
        analysis_done(analysis, dashboard_workdir)
        shown_once_done = client.get("/api/list_server_files").get_json()["dir"]
        in_use = os.path.join(run, f"analyze.{ANALYZE_EPOCH}")
        assert (shown, shown_once_done, runs_held(tmp_path)) == (
            in_use,
            in_use,
            {("run", ANALYZE_EPOCH)},
        )

    @pytest.mark.parametrize(
        "analysed", [(ANALYZE_EPOCH,), (1, ANALYZE_EPOCH)], ids=["alone", "of two"]
    )
    def test_the_epoch_in_use_stays_while_its_analysis_is_made_again(
        self, dashboard_workdir, tmp_path, monkeypatch, analysed
    ) -> None:
        """Its analysis removed for analyze to make it again, the pages went over to
        another epoch, loaded beside it, or with none other answered Internal Server
        Error.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=analysed)
        app = dash_app.create_app(workdir=run)  # on its latest epoch
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        assert client.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))
        landing_page = client.get("/")
        assert (landing_page.status_code, runs_held(tmp_path)) == (
            200,
            {("run", ANALYZE_EPOCH)},
        )

    @pytest.mark.parametrize("chosen_in", ["the epoch menu", "the folder menu"])
    def test_an_epoch_chosen_stays_while_its_analysis_is_made_again(
        self, dashboard_workdir, tmp_path, monkeypatch, chosen_in
    ) -> None:
        """The epoch of the session (chosen in the menu, or given with the run picked in
        the folder menu) must stay as the one a dashboard starts on does.
        """
        runs = tmp_path / "runs"
        run = linked_run(dashboard_workdir, runs / "run", epochs=(1, ANALYZE_EPOCH))
        app, route, body, chosen = {
            "the epoch menu": (
                lambda: dash_app.create_app(workdir=run),
                "set_epoch",
                {"epoch": 1},
                1,
            ),
            "the folder menu": (
                lambda: on_folder(runs),
                "set_workdir",
                {"workdir": run},
                ANALYZE_EPOCH,
            ),
        }[chosen_in]
        app = app()
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of a failure
        client = app.test_client()
        assert client.post(f"/api/{route}", json=body).status_code == 200
        assert client.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{chosen}"))
        landing_page = client.get("/")
        assert (landing_page.status_code, runs_held(runs)) == (200, {("run", chosen)})

    def test_the_epoch_in_use_stays_when_another_browser_chooses_an_epoch(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Its analysis removed for analyze to make it again, the choice of another
        browser dropped its run: its pages went over to the epoch chosen there.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)  # on its latest epoch
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of a failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))
        chosen = theirs.post("/api/set_epoch", json={"epoch": 1})
        landing_page = mine.get("/")
        assert (chosen.status_code, landing_page.status_code, runs_held(tmp_path)) == (
            200,
            200,
            {("run", ANALYZE_EPOCH)},
        )

    def test_a_run_in_use_stays_open_when_another_browser_picks_another_run(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Its only analysis removed for analyze to make it again, the pick of another
        browser dropped its run: every page of the browser answered Internal Server
        Error, the switches included, until analyze had written the k-means again.
        """
        runs = tmp_path / "runs"
        run = linked_run(dashboard_workdir, runs / "run")
        other = linked_run(dashboard_workdir, runs / "other")
        app = on_folder(runs)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.post("/api/set_workdir", json={"workdir": run}).status_code == 200
        assert mine.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))
        picked = theirs.post("/api/set_workdir", json={"workdir": other})
        landing_page = mine.get("/")
        assert (picked.status_code, landing_page.status_code, runs_held(runs)) == (
            200,
            200,
            {("run", ANALYZE_EPOCH)},
        )

    def test_a_switch_before_the_analysis_in_use_is_removed_does_not_move_the_browser(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Another browser's switch dropped the run in use while its analysis could
        still be loaded. Once that analysis was removed to be made again, the pages
        showed another epoch with no switch made, and went back to theirs once analyze
        was done. A browser opened meanwhile stays on the epoch it is shown first.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)  # on its latest epoch
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        mine, theirs, newcomer = (app.test_client() for _ in range(3))
        assert mine.get("/").status_code == 200
        assert theirs.post("/api/set_epoch", json={"epoch": 1}).status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))
        analysis = analysis_under_way(run, dashboard_workdir, ANALYZE_EPOCH)
        missing = (
            f"The analysis of epoch {ANALYZE_EPOCH} has no k-means outputs now (is "
            "cryodrgn analyze making it again?)"
        )
        assert run_error_shown(mine.get("/")) == f"RuntimeError: {missing}"
        opened_meanwhile = self.analysis_shown(newcomer)
        analysis_done(analysis, dashboard_workdir)
        assert (
            opened_meanwhile,
            self.analysis_shown(mine),
            self.analysis_shown(newcomer),
        ) == ("analyze.1", f"analyze.{ANALYZE_EPOCH}", "analyze.1")

    def test_a_browser_whose_k_means_are_made_again_for_another_k_says_what_makes_them(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Started with ``--kmeans 5``, another browser's switch dropped the run in use
        while its analysis could still be loaded, and that analysis was then made again
        with ``--ksample 7``: its pages asked whether cryodrgn analyze was making it
        again, while nothing ran that would write ``kmeans5``.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run, kmeans=5)  # on its latest epoch
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.get("/").status_code == 200
        assert theirs.post("/api/set_epoch", json={"epoch": 1}).status_code == 200
        analysed_with_k_means_named(run, ANALYZE_EPOCH, "kmeans7")
        missing = (
            f"The analysis of epoch {ANALYZE_EPOCH} has no k-means outputs for k=5 "
            "(cryodrgn analyze --ksample 5 makes them)"
        )
        assert run_error_shown(mine.get("/")) == f"RuntimeError: {missing}"

    def test_a_browser_whose_analysis_is_removed_for_good_moves_once_and_stays(
        self, dashboard_workdir, tmp_path
    ) -> None:
        """Another browser's switch dropped the run in use while its analysis could
        still be loaded. Once that analysis was removed, the pages showed another
        epoch, and went back to theirs with no switch made once it was analysed again,
        maybe much later.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)  # on its latest epoch
        mine, theirs = app.test_client(), app.test_client()
        assert mine.get("/").status_code == 200
        assert theirs.post("/api/set_epoch", json={"epoch": 1}).status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))
        moved_to = self.analysis_shown(mine)
        analysis = analysis_under_way(run, dashboard_workdir, ANALYZE_EPOCH)
        analysis_done(analysis, dashboard_workdir)
        assert (moved_to, self.analysis_shown(mine)) == ("analyze.1", "analyze.1")

    def test_a_new_browser_does_not_open_on_a_run_kept_after_everyone_left_it(
        self, dashboard_workdir, tmp_path
    ) -> None:
        """A run whose analysis is removed is kept at every switch, and so stays once
        the browsers that showed it have left it too: every browser opened since was
        shown that run, the start epoch's, whose analysis is gone.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)  # on its latest epoch
        mine, newcomer = app.test_client(), app.test_client()
        assert mine.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))  # for good
        assert mine.post("/api/set_epoch", json={"epoch": 1}).status_code == 200
        held = runs_held(tmp_path)
        assert (held, self.analysis_shown(newcomer)) == (
            {("run", ANALYZE_EPOCH)},
            "analyze.1",
        )

    def test_a_new_browser_opens_on_an_epoch_whose_k_means_are_there(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Removed by hand, the k-means of the start epoch's analysis leave the time of
        the run folder, and with it the run's kept list of epochs, as they were: a
        browser opened since was given that epoch, and its pages answered Internal
        Server Error.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)  # its start keeps the list [1, 2]
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        os.remove(os.path.join(run, f"analyze.{ANALYZE_EPOCH}", "kmeans5"))
        client = app.test_client()
        landing_page = client.get("/")
        assert (landing_page.status_code, self.analysis_shown(client)) == (
            200,
            "analyze.1",
        )

    def test_a_run_that_a_switch_keeps_is_there_at_every_moment_of_the_switch(
        self, tmp_path
    ) -> None:
        """A switch emptied the runs held and then put back those it keeps: a request of
        another browser in between found the run it shows missing, and was answered
        from another epoch's run, or failed.
        """
        kept, gone = tmp_path / "kept", tmp_path / "gone"
        kept.mkdir()
        (kept / "z.2.pkl").write_bytes(b"")  # its analysis made again: it stays
        (gone / "analyze.1" / "kmeans5").mkdir(parents=True)
        (gone / "z.1.pkl").write_bytes(b"")
        (gone / "analyze.1" / "kmeans5" / "labels.pkl").write_bytes(b"")
        store, seen = experiment_store.ExperimentStore(), []

        class Watched(dict):
            """The runs held, asked for the kept one after each change a switch makes to
            them, as a request of another browser may at any moment.
            """

            def look(self) -> None:
                seen.append(2 in store.loaded_epochs(str(kept), -1, None))

            def clear(self) -> None:
                super().clear()
                self.look()

            def pop(self, *args):
                value = super().pop(*args)
                self.look()

                return value

            def __delitem__(self, key) -> None:
                super().__delitem__(key)
                self.look()

        store.experiments = Watched(
            {(str(kept), 2, -1, None): object(), (str(gone), 1, -1, None): object()}
        )
        store.clear_all()
        assert (seen and all(seen), set(store.experiments)) == (
            True,
            {(str(kept), 2, -1, None)},
        )

    def test_a_switch_keeps_the_run_in_use_whose_k_means_were_removed_by_hand(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Removing them leaves the time of the run folder, and with it the run's kept
        list of epochs, as they were: the switch of another browser looks at the
        analysis itself, and keeps the run, without which the pages would fail.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run)  # on its latest epoch
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of a failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.get("/").status_code == 200
        os.remove(os.path.join(run, f"analyze.{ANALYZE_EPOCH}", "kmeans5"))
        assert theirs.post("/api/set_epoch", json={"epoch": 1}).status_code == 200
        assert (mine.get("/").status_code, runs_held(tmp_path)) == (
            200,
            {("run", ANALYZE_EPOCH)},
        )

    def test_a_switch_keeps_the_run_in_use_without_the_k_means_it_was_loaded_with(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Started with ``--kmeans 5``, the run in use loses its ``kmeans5`` to a
        ``kmeans7`` (analyze made again with ``--ksample 7``): it cannot be loaded again
        with k=5, though it could with the first k-means folder, and the switch of
        another browser keeps it.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        app = dash_app.create_app(workdir=run, kmeans=5)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of a failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.get("/").status_code == 200
        analysed_with_k_means_named(run, ANALYZE_EPOCH, "kmeans7")
        assert theirs.post("/api/set_epoch", json={"epoch": 1}).status_code == 200
        assert (mine.get("/").status_code, runs_held(tmp_path)) == (
            200,
            {("run", ANALYZE_EPOCH)},
        )

    def test_a_run_picked_again_gets_an_epoch_whose_k_means_are_there(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """The k-means of its latest analysis removed by hand since it was first picked,
        the run's kept list of epochs still offers that epoch: the pick looks at the
        analyses themselves, or the browser is given an epoch whose pages fail.
        """
        runs = tmp_path / "runs"
        run = linked_run(dashboard_workdir, runs / "run", epochs=(1, ANALYZE_EPOCH))
        other = linked_run(dashboard_workdir, runs / "other")
        app = on_folder(runs)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of a failure
        mine, theirs = app.test_client(), app.test_client()
        assert mine.post("/api/set_workdir", json={"workdir": run}).status_code == 200
        assert mine.get("/").status_code == 200
        assert mine.post("/api/set_workdir", json={"workdir": other}).status_code == 200
        os.remove(os.path.join(run, f"analyze.{ANALYZE_EPOCH}", "kmeans5"))
        picked = theirs.post("/api/set_workdir", json={"workdir": run})
        landing_page = theirs.get("/")
        assert (picked.get_json()["epoch"], landing_page.status_code) == (1, 200)

    def test_two_dashboards_of_one_process_keep_in_use_only_the_runs_each_loaded(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """Dashboards of one process (a notebook's) started in two folders each keep a
        run of their own; the run that one loaded does not keep an epoch whose analysis
        is made again in use for the other, which could not load it.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run", epochs=(1, ANALYZE_EPOCH))
        folders = {}
        for name in ("first", "second"):
            (tmp_path / name).mkdir()
            monkeypatch.chdir(tmp_path / name)
            folders[name] = (dash_app.create_app(workdir=run), os.getcwd())
        for app, _ in folders.values():
            monkeypatch.setattr(app.logger, "disabled", True)  # no trace of a failure
        first, second = (app.test_client() for app, _ in folders.values())
        assert first.get("/").status_code == 200
        shutil.rmtree(os.path.join(run, f"analyze.{ANALYZE_EPOCH}"))
        pages = {"first": first.get("/"), "second": second.get("/")}
        held = {
            (epoch, start)
            for workdir, epoch, _, start in list(EXPERIMENT_STORE.experiments)
            if workdir == run
        }
        assert ({name: page.status_code for name, page in pages.items()}, held) == (
            {"first": 200, "second": 200},
            {(ANALYZE_EPOCH, folders["first"][1]), (1, folders["second"][1])},
        )

    def test_a_run_picked_in_the_folder_menu_keeps_its_epoch_as_another_is_analysed(
        self, dashboard_workdir, tmp_path
    ) -> None:
        """The run's latest epoch was taken at each request: a page drawn for one epoch
        had its next requests answered from the run of an epoch analysed since.
        """
        run = linked_run(dashboard_workdir, tmp_path / "runs" / "analysed")
        client = on_folder(tmp_path / "runs").test_client()
        picked = client.post("/api/set_workdir", json={"workdir": run})
        assert client.get("/").status_code == 200
        shutil.copytree(  # analyze run on epoch 3, which has its z.3.pkl
            os.path.join(run, f"analyze.{ANALYZE_EPOCH}"),
            os.path.join(run, "analyze.3"),
            symlinks=True,
        )
        browsed = client.get("/api/list_server_files").get_json()["dir"]
        assert (picked.get_json()["epoch"], browsed, runs_held(tmp_path / "runs")) == (
            ANALYZE_EPOCH,
            os.path.join(run, f"analyze.{ANALYZE_EPOCH}"),
            {("analysed", ANALYZE_EPOCH)},
        )

    def test_a_run_chosen_before_its_first_analysis_opens_once_it_is_analysed(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        trained = {"cmd": ["cryodrgn", "train_vae", "particles.mrcs", "-o", "out"]}
        config = config_of(dashboard_workdir, **trained)
        run = linked_run(
            dashboard_workdir,
            tmp_path / "runs" / "trained",
            epochs=(),
            own={"config.yaml": config},
        )
        monkeypatch.chdir(tmp_path / "runs")  # the dashboard started beside the run
        client = dash_app.create_app(workdir=None).test_client()
        chosen = os.path.realpath(run)
        before = os.stat(run)
        refused = client.post("/api/set_workdir", json={"workdir": chosen})
        os.symlink(  # analyze run on the run's epoch
            os.path.join(dashboard_workdir, f"analyze.{ANALYZE_EPOCH}"),
            os.path.join(run, f"analyze.{ANALYZE_EPOCH}"),
        )
        # Within one tick of a clock that counts whole seconds: the folder's time stays.
        os.utime(run, ns=(before.st_atime_ns, before.st_mtime_ns))
        opened = client.post("/api/set_workdir", json={"workdir": chosen})
        landing_page = client.get("/")
        assert {
            "before its analysis": (refused.status_code, refused.get_json()),
            "after it": (opened.status_code, opened.get_json()),
            "its landing page": landing_page.status_code,
        } == {
            "before its analysis": (
                400,
                {"error": "No analyzed epochs found in selected output folder."},
            ),
            "after it": (200, {"ok": True, "workdir": chosen, "epoch": ANALYZE_EPOCH}),
            "its landing page": 200,
        }


TOKEN = "the-token-of-this-launch"


class TestAccessWithTheToken:
    """Each launch has a token, and without it the dashboard answers nobody: 127.0.0.1
    is reachable by every user of a shared node, and routes unpickle and write files at
    paths taken from the request. (A browser's visits: ``TestTheDashboardProcess``.)"""

    @pytest.fixture
    def guarded(self, plain_run):
        return dash_app.create_app(workdir=plain_run, access_token=TOKEN)

    @pytest.mark.parametrize(
        "address, cookie, header, status",
        [
            ("/explorer", None, None, 403),
            ("/api/scatter?x=z0&y=z1", None, None, 403),
            ("/?token=wrong", None, None, 403),
            ("/", "wrong", None, 403),
            ("/", None, "wrong", 403),
            ("/", TOKEN, None, 200),
            ("/", None, TOKEN, 200),
            (f"/api/scatter?x=z0&y=z1&token={TOKEN}", None, None, 200),
            (f"/explorer?token={TOKEN}", None, None, 302),
        ],
    )
    def test_a_request_is_answered_only_with_the_token(
        self, guarded, address, cookie, header, status
    ) -> None:
        client = guarded.test_client()
        if cookie:
            client.set_cookie(guarded.config["DASHBOARD_ACCESS_COOKIE"], cookie)
        headers = {"X-Cryodrgn-Token": header} if header else {}
        assert client.get(address, headers=headers).status_code == status

    def test_a_refusal_points_to_the_link_and_loads_nothing(
        self, guarded, monkeypatch
    ) -> None:
        loads = []
        load = EXPERIMENT_STORE.get_experiment
        monkeypatch.setattr(
            EXPERIMENT_STORE,
            "get_experiment",
            lambda *a, **k: loads.append(a) or load(*a, **k),
        )
        client = guarded.test_client()
        page = client.get("/explorer").get_data(as_text=True)
        data = client.get("/api/scatter?x=z0&y=z1").get_json()["error"]
        assert "access link" in page and "access link" in data
        assert loads == []

    def test_the_link_is_traded_for_a_cookie_and_an_address_without_the_token(
        self, guarded
    ) -> None:
        client = guarded.test_client()
        reply = client.get(f"/explorer?token={TOKEN}&x=z0")
        cookie = reply.headers["Set-Cookie"]
        assert reply.headers["Location"] == "/explorer?x=z0"
        assert cookie.startswith(guarded.config["DASHBOARD_ACCESS_COOKIE"] + "=")
        assert "HttpOnly" in cookie and "SameSite=Strict" in cookie
        assert client.get("/explorer").status_code == 200

    @pytest.mark.parametrize(
        "address",
        [
            "/static/css/cryo_dashboard.css",
            "/static/js/cryo_figure_columns.js",
            "/static/favicon.png",
            "/vendor/plotly.min.js",
        ],
    )
    def test_the_files_of_the_package_need_neither_the_token_nor_the_run(
        self, guarded, monkeypatch, address
    ) -> None:
        """Stylesheets and scripts must not wait behind a load, nor start one."""

        def refuse(*_args, **_kwargs):
            raise AssertionError("a request for a package file loaded the run")

        monkeypatch.setattr(EXPERIMENT_STORE, "get_experiment", refuse)
        reply = guarded.test_client().get(address)
        assert reply.status_code == 200 and len(reply.data) > 0
        reply.close()

    def test_plotly_comes_from_the_package_not_from_the_internet(self, guarded) -> None:
        from cryodrgn.dashboard.bundled_plotly import bundled_plotly_js_version

        reply = guarded.test_client().get("/vendor/plotly.min.js")
        assert "javascript" in reply.content_type
        assert len(reply.data) > 1_000_000 and b"Plotly" in reply.data
        assert reply.headers["X-Plotly-Version"] == bundled_plotly_js_version()

    def test_each_dashboard_signs_its_sessions_with_a_key_of_its_own(
        self, plain_run, monkeypatch
    ) -> None:
        """With one fixed key anyone could forge a session, and with it point a
        dashboard at another folder. ``CRYODRGN_DASHBOARD_SECRET`` names a key."""
        monkeypatch.delenv("CRYODRGN_DASHBOARD_SECRET", raising=False)
        keys = {dash_app.create_app(workdir=plain_run).secret_key for _ in range(2)}
        assert len(keys) == 2
        monkeypatch.setenv("CRYODRGN_DASHBOARD_SECRET", "chosen")
        assert dash_app.create_app(workdir=plain_run).secret_key == "chosen"

    @pytest.mark.parametrize(
        "host, path, link",
        [
            ("127.0.0.1", "/", "http://127.0.0.1:5050/?token=t%2Bu"),
            ("0.0.0.0", "/explorer", "http://127.0.0.1:5050/explorer?token=t%2Bu"),
            ("::1", "/", "http://[::1]:5050/?token=t%2Bu"),
            ("node7", "/a?b=1", "http://node7:5050/a?b=1&token=t%2Bu"),
        ],
    )
    def test_the_link_for_a_host_and_a_page(self, host, path, link) -> None:
        from cryodrgn.dashboard.access import access_url

        assert access_url(host, 5050, path, "t+u") == link

    @pytest.mark.parametrize(
        "option, page, named_token",
        [([], "/", None), (["--pair-grid"], "/pairplot", "bookmarked")],
    )
    def test_the_command_prints_one_line_the_link_with_the_servers_token(
        self, plain_run, monkeypatch, capsys, option, page, named_token
    ) -> None:
        """``CRYODRGN_DASHBOARD_TOKEN`` names the token, for a link that can be kept.
        (The default port is one the test holds, free for a dashboard: what other users
        of the machine hold changes nothing here.)
        """
        import argparse

        from cryodrgn.commands import dashboard as command

        if named_token:
            monkeypatch.setenv("CRYODRGN_DASHBOARD_TOKEN", named_token)
        else:
            monkeypatch.delenv("CRYODRGN_DASHBOARD_TOKEN", raising=False)
        server: dict = {}
        monkeypatch.setattr(command, "run_server", lambda **kw: server.update(kw))
        parser = argparse.ArgumentParser()
        command.add_args(parser)
        with ports_in_a_row(PORT_LEFT_BY_A_DASHBOARD) as (port,):
            monkeypatch.setattr(dash_app, "DEFAULT_PORT", port)
            command.main(parser.parse_args([plain_run, "--no-browser", *option]))
        token = server["access_token"]
        link = f"cryoDRGN dashboard: http://127.0.0.1:{port}{page}?token={token}"
        assert capsys.readouterr().out.splitlines() == [link]
        assert token == named_token or (named_token is None and len(token) >= 24)


class TestLoadingARun:
    """What the server reads of a run folder, and when."""

    @pytest.mark.parametrize(
        "started_on, reason",
        [
            ("a folder that is not there", "No analyzed epochs under"),
            ("a run that was never analysed", "No analyzed epochs under"),
            ("a folder without analysed runs", "No cryoDRGN analyzed outputs found"),
        ],
    )
    def test_the_server_does_not_start_without_an_analysed_run(
        self, tmp_path, started_on, reason
    ) -> None:
        (tmp_path / "trained").mkdir()
        (tmp_path / "trained" / "z.1.pkl").write_bytes(b"")
        how = {
            "a folder that is not there": {"workdir": str(tmp_path / "missing")},
            "a run that was never analysed": {"workdir": str(tmp_path / "trained")},
            "a folder without analysed runs": {
                "workdir": None,
                "discovery_root": str(tmp_path),
            },
        }
        with pytest.raises(ValueError, match=reason):
            dash_app.create_app(**how[started_on])

    def test_a_k_means_that_was_not_computed_is_refused_at_the_start(
        self, plain_run
    ) -> None:
        """``cryodrgn dashboard <run> --kmeans K`` started for a K that ``cryodrgn
        analyze`` did not compute, and then answered every page with Internal Server
        Error: "No k-means results for k=K" reached the terminal only.
        """
        with pytest.raises(ValueError, match="No k-means results for k=7"):
            dash_app.create_app(workdir=plain_run, kmeans=7)

    def test_a_k_means_that_was_not_computed_is_refused_before_the_link_is_printed(
        self, plain_run, monkeypatch, capsys
    ) -> None:
        """The command printed the link, and asked a browser to open it a second later,
        before the server it starts refused to start.
        """
        import argparse

        from cryodrgn.commands import dashboard as command

        started: list = []
        monkeypatch.setattr(command, "run_server", lambda **kw: started.append(kw))
        parser = argparse.ArgumentParser()
        command.add_args(parser)
        asked = parser.parse_args([plain_run, "--kmeans", "7", "--no-browser"])
        with pytest.raises(ValueError, match="No k-means results for k=7"):
            command.main(asked)
        assert (capsys.readouterr().out, started) == ("", [])

    @pytest.mark.parametrize(
        "asked, warning",
        [
            (
                3,
                "The analysis of epoch 3 has no k-means outputs: the dashboard "
                f"opens on epoch {ANALYZE_EPOCH}, and its menu offers 3 once they "
                "are written.",
            ),
            (
                9,
                "Epoch 9 has no analysis: the dashboard opens on epoch "
                f"{ANALYZE_EPOCH}.",
            ),
        ],
        ids=["its analysis under way", "never analysed"],
    )
    def test_an_epoch_asked_for_that_cannot_be_opened_is_replaced_with_a_warning(
        self, dashboard_workdir, tmp_path, caplog, asked, warning
    ) -> None:
        """``cryodrgn dashboard <run> -e N`` opened on another epoch without a word."""
        run = linked_run(dashboard_workdir, tmp_path / "run")
        analysis_under_way(run, dashboard_workdir, 3)
        with caplog.at_level("WARNING", logger="cryodrgn.dashboard"):
            app = dash_app.create_app(workdir=run, epoch=asked)
        said = [r.getMessage() for r in caplog.records if r.name.startswith("cryodrgn")]
        assert (app.config["DASHBOARD_START_EPOCH"], said) == (ANALYZE_EPOCH, [warning])

    def test_an_epoch_is_offered_only_when_its_first_k_means_folder_has_labels(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """A run is loaded with the first folder named ``kmeans`` and a number that its
        analysis lists, here a ``kmeans20`` whose labels are not written yet, listed
        before a whole ``kmeans5``: the epoch is offered exactly when it can be loaded.
        """
        from cryodrgn.dashboard.data import load_experiment

        run = linked_run(dashboard_workdir, tmp_path / "run")
        analysis = os.path.join(run, f"analyze.{ANALYZE_EPOCH}")
        os.mkdir(os.path.join(analysis, "kmeans20"))
        listdir = os.listdir

        def kmeans20_first(path="."):
            names = listdir(path)

            return sorted(names) if str(path) == analysis else names

        monkeypatch.setattr(os, "listdir", kmeans20_first)
        store = experiment_store.ExperimentStore()
        offered = ANALYZE_EPOCH in store.epochs_for_workdir(run)
        try:
            load_experiment(run, epoch=ANALYZE_EPOCH)
        except FileNotFoundError:  # the labels of kmeans20
            loaded = False
        else:
            loaded = True

        assert (offered, loaded) == (False, False)

    def test_a_run_in_a_folder_whose_name_has_brackets_opens(
        self, dashboard_workdir, tmp_path
    ) -> None:
        """Its analyses are looked for under the folder's name as it is, not as a
        pattern, in which ``run[1]`` names ``run1``.
        """
        run = linked_run(dashboard_workdir, tmp_path / "run[1]")
        landing_page = dash_app.create_app(workdir=run).test_client().get("/")
        assert landing_page.status_code == 200

    def test_tilt_vae_load_skips_parsing_the_star_file(
        self, dashboard_workdir: str, tmp_path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        """Tilt-series VAE runs infer particle ids from ``z``, not the ``.star``; the
        landing page of such a run opens without reading it either."""
        from cryodrgn.dashboard.data import load_experiment
        from cryodrgn.dataset import TiltSeriesData

        with open(os.path.join(dashboard_workdir, "config.yaml")) as fh:
            cfg = yaml.safe_load(fh)
        data_dir = os.path.join(os.path.dirname(__file__), "..", "data")
        cfg["model_args"]["encode_mode"] = "tilt"
        cfg["dataset_args"]["particles"] = os.path.join(data_dir, "sta_testing.star")
        workdir = linked_run(
            dashboard_workdir,
            tmp_path / "cryo_out",
            own={"config.yaml": yaml.safe_dump(cfg)},
        )

        def _fail_parse(_path: str):
            raise AssertionError("parse_particle_tilt should not run on dashboard load")

        monkeypatch.setattr(TiltSeriesData, "parse_particle_tilt", _fail_parse)
        e = load_experiment(str(workdir))
        np.testing.assert_array_equal(e.all_indices, np.arange(e.z.shape[0]))
        # With a GPU the page also has to say whether volumes can be decoded, which
        # asks for the run's images: it has a star file to read, and that is the answer.
        monkeypatch.setattr(
            "cryodrgn.dashboard.particle_explorer.torch_cuda_available", lambda: True
        )
        landing = dash_app.create_app(workdir=workdir).test_client().get("/")
        assert landing.status_code == 200
        cards = re.findall(
            r'<a class="landing-card landing-card-link" href="([^"]+)"',
            landing.get_data(as_text=True),
        )
        assert "/trajectory" in cards, "the trajectory creator is offered"

    def test_a_run_analysed_without_umap_is_plotted_by_its_other_columns(
        self, dashboard_workdir, tmp_path
    ) -> None:
        without_umap = {f"analyze.{ANALYZE_EPOCH}/umap.pkl": None}
        run = linked_run(dashboard_workdir, tmp_path / "run", own=without_umap)
        client = dash_app.create_app(workdir=run).test_client()
        umap = client.get("/api/scatter?x=UMAP1&y=UMAP2")
        latent = figure_in(client.get("/api/scatter?x=z0&y=PC1"))
        pair = client.post(
            "/api/pairplot", json={"color_col": "labels", "diagonal_emb": "umap"}
        )
        assert (umap.status_code, umap.get_json()["error"]) == (400, "bad axis column")
        assert len(latent["data"][0]["customdata"]) == 100
        assert pair.get_json()["error"] == "UMAP is not available for this run."

    def test_a_run_without_ctf_parameters_whose_datadir_is_gone_opens(
        self, dashboard_workdir, tmp_path
    ) -> None:
        """A run without CTF parameters is loaded by counting its particles in their
        stacks. Its .star file lies beside its stack, which it names alone, where
        cryoDRGN looks without a datadir; the datadir it was trained with (a copy of the
        stacks) has been removed since.
        """
        with open(os.path.join(dashboard_workdir, "config.yaml")) as fh:
            dataset = yaml.safe_load(fh)["dataset_args"]
        (tmp_path / "data").mkdir()
        os.symlink(dataset["particles"], tmp_path / "data" / "hand.mrcs")
        star = write(
            tmp_path / "data" / "particles.star",
            "data_particles\n\nloop_\n_rlnImageName #1\n"
            + "".join(f"{i + 1}@hand.mrcs\n" for i in range(100)),
        )
        dataset.update(particles=star, ctf=None, datadir=str(tmp_path / "copy"))
        own = {"config.yaml": config_of(dashboard_workdir, dataset_args=dataset)}
        run = linked_run(dashboard_workdir, tmp_path / "run", own=own)
        client = dash_app.create_app(workdir=run).test_client()
        landing, explorer = client.get("/"), client.get("/explorer")
        counted = re.findall(r"totalParticles: (\d+)", explorer.get_data(as_text=True))

        assert {
            "the landing page": landing.status_code,
            "the explorer": explorer.status_code,
            "its particles": counted,
        } == {"the landing page": 200, "the explorer": 200, "its particles": ["100"]}

    def test_a_run_that_fails_to_load_is_tried_again_at_the_next_request(
        self, dashboard_workdir, tmp_path, monkeypatch
    ) -> None:
        """A failure must neither be kept as the run nor leave the loading locked."""
        # analyze writing the UMAP, after the k-means: the file is there, still empty
        umap = f"analyze.{ANALYZE_EPOCH}/umap.pkl"
        run = linked_run(dashboard_workdir, tmp_path / "run", own={umap: ""})
        app = dash_app.create_app(workdir=run)
        monkeypatch.setattr(app.logger, "disabled", True)  # no trace of the failure
        client = app.test_client()
        assert run_error_shown(client.get("/")) == "EOFError: Ran out of input"
        shutil.copyfile(os.path.join(dashboard_workdir, umap), os.path.join(run, umap))
        landing_page = client.get("/")
        assert (landing_page.status_code, run_error_shown(landing_page)) == (200, None)

    def test_requests_that_arrive_together_load_the_run_once(
        self, monkeypatch, plain_run
    ) -> None:
        """A page sends several requests at once and the server answers them in threads.
        Each used to read the run from disk and redo its PCA."""
        loaded = EXPERIMENT_STORE.get_experiment(plain_run, ANALYZE_EPOCH, -1)
        requests = 8
        asked = threading.Semaphore(0)
        loading, finish = threading.Event(), threading.Event()
        loads: list = []

        def slow_load(workdir, epoch=-1, kmeans=-1, start_folder=None):
            loads.append((workdir, epoch, kmeans))
            loading.set()
            finish.wait(timeout=60)
            return loaded

        monkeypatch.setattr(experiment_store, "load_experiment", slow_load)
        store = experiment_store.ExperimentStore()
        got: list = []

        def request() -> None:
            asked.release()
            got.append(store.get_experiment("/some/run", 3, -1))

        threads = [threading.Thread(target=request) for _ in range(requests)]
        for thread in threads:
            thread.start()
        # The load ends only once it has begun and every request has been made.
        assert loading.wait(timeout=60)
        for _ in range(requests):
            assert asked.acquire(timeout=60)
        finish.set()
        for thread in threads:
            thread.join(timeout=60)
        assert loads == [("/some/run", 3, -1)]
        assert len(got) == requests and all(run is loaded for run in got)


_LABELS = np.array(["open", "closed"] * 50, dtype=object)
# A file of values per particle: its name and content, then the columns the pages gain
# and which of them are labels rather than numbers.
COVARIATE_FILES = [
    ("occupancy.pkl", np.linspace(0.0, 1.0, 100), ["occupancy"], []),
    (
        "two scores.pkl",
        np.linspace(0.0, 1.0, 200).reshape(100, 2),
        ["two_scores_0", "two_scores_1"],
        [],
    ),
    ("state.pkl", _LABELS, ["state"], ["state"]),
    (
        "state pairs.pkl",
        np.column_stack([_LABELS, _LABELS[::-1]]),
        ["state_pairs_0", "state_pairs_1"],
        ["state_pairs_0", "state_pairs_1"],
    ),
    ("1st try.pkl", list(range(100)), ["cov_1st_try"], []),
    ("znorm.pkl", np.linspace(2.0, 3.0, 100), ["znorm_2"], []),
]
# A file that does not fit, and the reason given.
REFUSED_COVARIATE_FILES = [
    ("short.pkl", np.zeros(3), "Covariate length 3 does not match particle count 100"),
    ("mapping.pkl", {"a": 1}, "Expected an array"),
    ("a_number.pkl", 7, "Expected a numpy array"),
    ("cube.pkl", np.zeros((100, 2, 2)), "must be 1-D"),
    ("dates.pkl", np.zeros(100, dtype="datetime64[s]"), "numeric or text labels"),
    ("notes.txt", "one value per line", "Select a .pkl file"),
    ("missing.pkl", None, "File not found on server"),
    ("", None, "No file path provided"),
]


@pytest.fixture(scope="class")
def run_that_gains_columns(dashboard_workdir, tmp_path_factory) -> str:
    """A run of one class's own: its table of particles gains columns there."""
    return linked_run(dashboard_workdir, tmp_path_factory.mktemp("columns") / "run")


class TestCovariateFiles:
    """A ``.pkl`` file with a value per particle, read from wherever the user points:
    it becomes a column that the plots of every page can be coloured by."""

    @pytest.fixture
    def load(self, run_that_gains_columns, tmp_path):
        """Write a file (unless it is to be missing) and have the dashboard load it."""
        client = dash_app.create_app(workdir=run_that_gains_columns).test_client()

        def load(name: str, content):
            path = str(tmp_path / name) if name else ""
            if content is not None:
                write(path, content)
            return client, client.post("/api/load_covariate_pkl", json={"path": path})

        return load

    @pytest.mark.parametrize(
        "name, content, columns, labels",
        COVARIATE_FILES,
        ids=[row[0] for row in COVARIATE_FILES],
    )
    def test_a_file_becomes_columns_to_colour_by(
        self, load, name, content, columns, labels
    ) -> None:
        client, reply = load(name, content)
        said = reply.get_json()
        assert reply.status_code == 200, said
        gained = (said["columns"], said["discrete_columns"], said["primary_column"])
        assert gained == (columns, labels, columns[0])
        assert set(columns) <= set(said["color_cols"])
        assert set(labels) <= set(said["discrete_color_columns"])
        for column in columns:
            figure = figure_in(
                client.get(f"/api/scatter?x=UMAP1&y=UMAP2&color={column}")
            )
            legend = figure["layout"]["meta"]["cdrgn_color_legend"]
            kind = "discrete" if column in labels else "continuous"
            assert (legend["title"], legend["type"]) == (column, kind)
            if column in labels:
                counted = {item["label"]: item["count"] for item in legend["items"]}
                assert counted == {"closed": 50, "open": 50}

    @pytest.mark.parametrize(
        "name, content, reason",
        REFUSED_COVARIATE_FILES,
        ids=[row[0] or "no path" for row in REFUSED_COVARIATE_FILES],
    )
    def test_a_file_that_does_not_fit_the_particles_is_refused_with_the_reason(
        self, load, name, content, reason
    ) -> None:
        _client, reply = load(name, content)
        assert reply.status_code == 400
        assert reason in reply.get_json()["error"]

    def test_particles_above_a_level_of_a_loaded_column_are_saved_as_a_selection(
        self, load, tmp_path
    ) -> None:
        values = np.linspace(0.0, 1.0, 100)
        client, reply = load("score.pkl", values)
        assert reply.status_code == 200

        level = {"column": "score", "level": 0.5, "use_max": False}
        above = client.post("/api/covariate_threshold_rows", json=level).get_json()
        rows = above["rows"]
        assert rows == np.flatnonzero(values >= 0.5).tolist()

        chosen = {"rows": rows[:5], "basename": "high", "sel_dir": str(tmp_path)}
        saved = client.post("/api/save_selection", json=chosen).get_json()
        file = str(tmp_path / "high.pkl")
        assert saved == {"ok": True, "path": file, "n_selected": 5}
        with open(file, "rb") as fh:
            assert pickle.load(fh).tolist() == rows[:5]


class TestServerFileBrowser:
    """``/api/list_server_files``: the folders and files the file dialogs list."""

    @pytest.mark.parametrize(
        "kinds, files",
        [
            ("", ["notes.txt"]),
            ("kinds=pkl&", ["labels.pkl"]),
            ("kinds=pkl,txt&", ["labels.pkl", "notes.txt"]),
            ("kinds=png&", ["notes.txt"]),
        ],
    )
    def test_a_folder_lists_its_folders_and_the_kinds_of_file_asked_for(
        self, client, tmp_path, kinds, files
    ) -> None:
        for name in ("notes.txt", "labels.pkl", "figure.png"):
            (tmp_path / name).write_bytes(b"")
        (tmp_path / "older").mkdir()
        said = client.get(f"/api/list_server_files?{kinds}dir={tmp_path}").get_json()
        listed = [{"name": name, "type": "file"} for name in files]
        assert said == {
            "ok": True,
            "dir": str(tmp_path),
            "parent": str(tmp_path.parent),
            "entries": [*listed, {"name": "older", "type": "dir"}],
        }

    def test_it_opens_in_the_analysis_folder_of_the_epoch_shown(
        self, client, plain_run
    ) -> None:
        said = client.get("/api/list_server_files").get_json()
        assert said["dir"] == os.path.join(plain_run, f"analyze.{ANALYZE_EPOCH}")
        assert said["parent"] == plain_run
        assert {"name": "kmeans5", "type": "dir"} in said["entries"]


@pytest.fixture(scope="class")
def landscape_client(dashboard_workdir, tmp_path_factory):
    """Asks a dashboard on a run with every output of ``analyze_landscape_full``."""
    run = linked_run(dashboard_workdir, tmp_path_factory.mktemp("landscape") / "run")
    full = _dashboard_write_minimal_landscape_full(run)
    variance = types.SimpleNamespace(explained_variance_ratio_=[0.453, 0.12])
    os.makedirs(os.path.join(full, "full_clustering"))
    clusters = os.path.join(full, "full_clustering", "cluster_labels.pkl")
    write(os.path.join(os.path.dirname(full), "vol_pca_obj.pkl"), variance)
    write(os.path.join(full, "umap_vol_pca.pkl"), embedding(0, 0))
    write(clusters, np.arange(100) % 4)
    with dash_app.create_app(workdir=run).test_client() as client:
        yield client


class TestVolumeLandscapeColumnNames:
    """The columns that ``analyze_landscape_full`` adds, by the names a user reads on
    the axes and legends of the 3-D volume landscape."""

    def test_the_page_of_the_landscape_opens_for_such_a_run(
        self, landscape_client
    ) -> None:
        reply = landscape_client.get("/landscape-full-3d")
        assert reply.status_code == 200
        assert "Double-click a point to add or remove" in reply.get_data(as_text=True)

    def test_the_axes_give_the_share_of_variance_where_it_is_known(
        self, landscape_client
    ) -> None:
        figure = figure_in(landscape_client.get("/api/scatter3d_z_landscape_full"))
        scene = figure["layout"]["scene"]
        titles = [scene[axis]["title"]["text"] for axis in ("xaxis", "yaxis", "zaxis")]
        assert titles == ["Vol PC1 (45.3%)", "Vol PC2 (12.0%)", "Vol PC3"]

    @pytest.mark.parametrize(
        "column, name",
        [
            ("landscape_vol_PC2", "Vol PC2 (12.0%)"),
            ("landscape_vol_PC4", "Vol PC4"),
            ("landscape_vol_UMAP1", "Vol UMAP1"),
            ("landscape_vol_cluster", "Vol cluster"),
            ("labels", "k-means labels"),
            ("znorm", "znorm"),
        ],
    )
    def test_a_colour_legend_is_headed_by_the_name_of_its_column(
        self, landscape_client, column, name
    ) -> None:
        figure = figure_in(
            landscape_client.get(f"/api/scatter3d_z_landscape_full?color={column}")
        )
        assert figure["layout"]["meta"]["cdrgn_color_legend"]["title"] == name


@pytest.fixture
def temp_dir_of_its_own(tmp_path, monkeypatch: pytest.MonkeyPatch):
    """An empty system temp directory in which no dashboard has made its root yet.

    The root this test process already holds is only forgotten for the duration of the
    test, not deleted: other dashboard modules keep folders inside it.
    """
    tmp = tmp_path / "tmp"
    tmp.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(tmp))
    monkeypatch.setattr(tempdirs, "_root", None)
    monkeypatch.setattr(tempdirs, "_root_pid", None)
    return tmp


class TestTemporaryFolders:
    """Decoded volumes are written under one folder per dashboard process. It goes when
    the process ends; what a killed dashboard leaves is removed when the next one
    starts. (Processes that end are in ``TestTheDashboardProcess``.)"""

    def test_the_folders_of_a_process_share_one_root_that_only_it_removes(
        self, temp_dir_of_its_own, monkeypatch
    ) -> None:
        made = [
            tempdirs.make_tempdir("cryodrgn_explorer_mrc_"),
            tempdirs.make_tempdir("cryodrgn_trajectory_mrc_"),
        ]
        root = tempdirs.session_root()
        assert os.listdir(temp_dir_of_its_own) == [os.path.basename(root)]
        assert sorted(os.listdir(root)) == sorted(os.path.basename(f) for f in made)
        named = tempdirs._ROOT_RE.match(os.path.basename(root)).groupdict()
        assert named == {"host": tempdirs._host_tag(), "pid": str(os.getpid())}

        # A forked worker inherits the root, and leaves it to the process that made it.
        with monkeypatch.context() as as_a_forked_worker:
            as_a_forked_worker.setattr(tempdirs, "_root_pid", os.getpid() + 1)
            tempdirs.remove_session_root()
        assert os.path.isdir(made[0])

        tempdirs.remove_session_root()
        assert os.listdir(temp_dir_of_its_own) == []

        # A new root is made when one is needed again, also after someone deleted it.
        again = tempdirs.session_root()
        shutil.rmtree(again)
        assert os.path.isdir(tempdirs.make_tempdir("cryodrgn_explorer_mrc_"))
        assert tempdirs.session_root() not in (root, again)

    @pytest.mark.parametrize(
        "draw",
        [
            lambda volume, out: chimerax_animation.render_rotating_gif(
                volume, f"{out}/cell.gif", gif_frames=4
            ),
            lambda volume, out: chimerax_animation.render_landscape_rotate_gifs(
                [{"vol_key": 1, "mrc_path": volume, "out_gif": f"{out}/vol_001.gif"}],
                gif_frames=4,
                chimerax_cpus=1,
            ),
        ],
        ids=["a cell of the explorer", "a sketch volume of the landscape"],
    )
    def test_the_frames_of_a_rotating_gif_are_drawn_inside_the_root(
        self, temp_dir_of_its_own, tmp_path, draw
    ) -> None:
        """ChimeraX saves the frames of a rotating GIF that the dashboard's own process
        draws in a folder inside its root: what a killed dashboard leaves of them goes
        with the root. (They were saved in a folder of the system temp directory.)
        """
        volume = str(tmp_path / "vol_001.mrc")
        noise = np.random.default_rng(0).standard_normal((16, 16, 16))
        write_mrc(volume, noise.astype(np.float32), Apix=1.0)
        with fake_chimerax(8) as chimerax:
            draw(volume, str(tmp_path))
            saved = [path for start in chimerax.launches() for path in start["saved"]]

        root = tempdirs.session_root()
        assert len(saved) == 4
        assert {os.path.commonpath([root, path]) for path in saved} == {root}

    def test_a_starting_dashboard_removes_what_dead_ones_left_and_nothing_else(
        self, temp_dir_of_its_own, monkeypatch
    ) -> None:
        tmp, host, day = temp_dir_of_its_own, tempdirs._host_tag(), 24 * 3600.0
        dead, alive = pid_of_a_finished_process(), os.getpid()

        def folder(name: str, age_s: float = 0.0, file_age_s=None) -> str:
            """A folder with one file in it, last changed ``age_s`` seconds ago."""
            (tmp / name).mkdir()
            (tmp / name / "vol_000.mrc").write_bytes(b"volume")
            file_time = time.time() - (age_s if file_age_s is None else file_age_s)
            os.utime(tmp / name / "vol_000.mrc", (file_time, file_time))
            os.utime(tmp / name, (time.time() - age_s,) * 2)
            return name

        removed = [
            # The root of a dashboard that no longer runs, on this machine.
            folder(f"cryodrgn_dashboard_{host}_{dead}_k3x9"),
            # Volume folders of earlier releases, once nothing in them is recent.
            folder("cryodrgn_explorer_mrc_old", 2 * day),
            folder("cryodrgn_trajectory_mrc_old", 2 * day),
        ]
        kept = [
            # A dashboard that still runs (this process).
            folder(f"cryodrgn_dashboard_{host}_{alive}_k3x9"),
            # The same process number on another machine that shares the directory.
            folder(f"cryodrgn_dashboard_another-node_{dead}_k3x9"),
            # Volume folders of earlier releases that may still be in use.
            folder("cryodrgn_explorer_mrc_recent", 3600.0),
            folder("cryodrgn_explorer_mrc_busy", 2 * day, file_age_s=60.0),
            # Not the dashboard's.
            folder("cryodrgn_smoke_cache", 30 * day),
            folder("some_other_tool", 30 * day),
            # Named like a root, but a file.
            os.path.basename(
                write(tmp / f"cryodrgn_dashboard_{host}_{dead}_x", "text")
            ),
        ]

        # Another user's dashboard touches none of them, nor does a missing directory.
        with monkeypatch.context() as as_another_user:
            uid = os.getuid()
            as_another_user.setattr(tempdirs.os, "getuid", lambda: uid + 1)
            assert tempdirs.sweep_stale_tempdirs() == []
        assert tempdirs.sweep_stale_tempdirs(str(tmp / "missing")) == []
        assert sorted(os.listdir(tmp)) == sorted(removed + kept)

        swept = tempdirs.sweep_stale_tempdirs()
        assert sorted(swept) == sorted(str(tmp / name) for name in removed)
        assert sorted(os.listdir(tmp)) == sorted(kept)
        assert tempdirs.sweep_stale_tempdirs() == []


# ===========================================================================
# Tables: computations of the shared script modules, run in a blank page
# ===========================================================================


def plotly_packed(values, dtype: str = "f8", shape=None) -> dict:
    """An array as Plotly 6 sends it: ``{dtype, bdata[, shape]}``."""
    data = base64.b64encode(np.asarray(values, dtype=dtype).tobytes()).decode()
    return {"dtype": dtype, "bdata": data, **({"shape": shape} if shape else {})}


@pytest.mark.jsunit
class TestPackedPlotlyArrays:
    """``plotly_array_utils.js`` reads the arrays of a figure. Plotly 6 packs them as
    base64 bytes, for which ``Array.isArray`` and ``.length`` give the wrong answer: a
    length read as 0 once cut an image cache of 5,000 down to a single chunk."""

    TABLE = np.array([[7.0, 101.0], [8.0, 202.0], [9.0, 303.0]])

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load("plotly_array_utils.js")

    @pytest.mark.parametrize(
        "dtype, count",
        [(d, 4) for d in ("f8", "<f8", "f4", "i4", "u4", "i2", "u2", "i1", "u1", "i8")]
        + [("f8", 5000)],
    )
    def test_a_packed_column_reads_as_the_numbers_that_were_packed(
        self, dtype, count
    ) -> None:
        values = (np.arange(count) % 100 + 10).astype(dtype)
        read = self.js.evaluate(
            """(a) => {
              var P = window.CryoPlotlyArrays;
              return {
                is_array: P.isArray(a), length: P.length(a), values: P.slice(a),
                last: P.valueAt(a, P.length(a) - 1), beyond: P.valueAt(a, P.length(a))
              };
            }""",
            plotly_packed(values, dtype),
        )
        assert read == {
            "is_array": True,
            "length": count,
            "values": values.tolist(),
            "last": values[-1],
            "beyond": None,
        }

    @pytest.mark.parametrize(
        "rows, shape", [(3, "3, 2"), (3, "3,2"), (3, [3, 2]), (12, "12, 2")]
    )
    def test_a_packed_table_reads_row_by_row(self, rows, shape) -> None:
        """The rows of ``customdata``: particle index, table row. A shape may arrive as
        text, and its numbers are decimal: twelve rows are twelve."""
        table = np.arange(2.0 * rows).reshape(rows, 2) + 7
        read = self.js.evaluate(
            """([a, n]) => {
              var P = window.CryoPlotlyArrays;
              return {
                length: P.length(a), cell: P.rowValue(a, n - 1, 1),
                rows: Array.from({length: n}, function (_, i) { return P.rowAt(a, i); })
              };
            }""",
            [plotly_packed(table, shape=shape), rows],
        )
        assert read == {"length": rows, "cell": table[-1, 1], "rows": table.tolist()}

    def test_a_packed_table_has_no_row_beyond_its_last(self) -> None:
        read = self.js.evaluate(
            "(a) => window.CryoPlotlyArrays.rowAt(a, 3)",
            plotly_packed(self.TABLE, shape="3, 2"),
        )
        assert read == []


@pytest.mark.jsunit
class TestLegendNumbersAndColours:
    """``cryo_cc_legend_primitives.js``: the numbers a colour legend prints, and the
    colours of its swatches, which must be those of the points they stand for."""

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load("cryo_cc_legend_primitives.js")

    @pytest.mark.parametrize(
        "expression, result",
        [
            # A level in a caption: three decimals, or powers of ten when far from 1.
            ("P.formatThresholdValue(1.23456)", "1.235"),
            ("P.formatThresholdValue(0)", "0"),
            ("P.formatThresholdValue(-2.5)", "-2.5"),
            ("P.formatThresholdValue(12345)", "1.235e+4"),
            ("P.formatThresholdValue(0.00001)", "1.000e-5"),
            ("[NaN, Infinity, null, 'x'].map(P.formatThresholdValue)", [""] * 4),
            # A range, whichever handle was dragged past the other.
            ("P.rangeInequalityPhrase(1, 5, 'znorm')", "1 <= znorm <= 5"),
            ("P.rangeInequalityPhrase(5, 1, 'znorm')", "1 <= znorm <= 5"),
            # Quantiles of sorted values, between samples where needed.
            (
                "[0, 0.25, 0.5, 1].map(function (q) {"
                " return P.quantileSorted([0, 1, 2, 3, 4], q); })",
                [0, 1, 2, 4],
            ),
            ("P.quantileSorted([0, 10], 0.25)", 2.5),
            ("String(P.quantileSorted([], 0.5))", "NaN"),
            # A swatch colour typed by the user: six hex digits, or not a colour.
            (
                "['#AABBCC', 'AABBCC', '  #aabbcc ', '#abc', 'not a colour', null]"
                ".map(P.normalizeDiscreteLegendHex)",
                ["#aabbcc", "#aabbcc", "#aabbcc", "", "", ""],
            ),
            # A marker colour to its channels and back, byte for byte.
            ("P.parseMarkerHexRgb('#1d4ed8')", {"r": 29, "g": 78, "b": 216}),
            ("P.parseMarkerHexRgb('#abc')", {"r": 170, "g": 187, "b": 204}),
            (
                "['1d4ed8', '', 'rgb(1,2,3)', '#12'].map(P.parseMarkerHexRgb)",
                [None] * 4,
            ),
            ("P.rgbToHex6(29, 78, 216)", "#1d4ed8"),
            ("P.rgbToHex6(300, -5, 12.6)", "#ff000d"),
        ],
    )
    def test_what_a_legend_shows(self, expression, result) -> None:
        got = self.js.evaluate(
            f"() => {{ var P = window.CryoCcLegendPrimitives; return {expression}; }}"
        )
        assert got == result


@pytest.mark.jsunit
class TestVolumeNumbers:
    """``volume_3d_utils.js``: the density level a position of the level slider stands
    for, and the volume as the 3-D preview receives it."""

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load("volume_3d_utils.js")

    @pytest.mark.parametrize(
        "position, low, high, level, position_of_that_level",
        [
            (0, 0, 10, 0, 0),
            (25, 0, 10, 2.5, 25),
            (50, -1, 1, 0, 50),
            (100, 0, 10, 10, 100),
            (150, 0, 10, 10, 100),
            (-5, 0, 10, 0, 0),
            (40, 3, 3, 3, 0),
        ],
    )
    def test_a_slider_position_is_a_density_level_and_back(
        self, position, low, high, level, position_of_that_level
    ) -> None:
        got = self.js.evaluate(
            """([position, low, high]) => {
              var U = window.CryoVolume3dUtils;
              var level = U.isoSliderToDataValue(position, low, high);
              return [level, U.isoDataValueToSlider(level, low, high)];
            }""",
            [position, low, high],
        )
        assert got == pytest.approx([level, position_of_that_level])

    def test_a_volume_arrives_as_sent_and_is_halved_by_averaging(self) -> None:
        volume = np.arange(64, dtype=np.float32).reshape(4, 4, 4)
        got = self.js.evaluate(
            """(sent) => {
              var U = window.CryoVolume3dUtils;
              var volume = U.decodeFloat32Volume(sent, 4);
              return {
                received: Array.from(volume),
                halved: Array.from(U.downsampleVolumeBoxAverage(volume, 4, 2))
              };
            }""",
            base64.standard_b64encode(volume.tobytes()).decode("ascii"),
        )
        blocks = volume.reshape(2, 2, 2, 2, 2, 2).mean(axis=(1, 3, 5))
        assert got == {
            "received": volume.ravel().tolist(),
            "halved": blocks.ravel().tolist(),
        }

    def test_a_large_map_is_sampled_through_the_whole_box(self) -> None:
        """A map larger than the sample cap is subsampled, the same voxels in the page
        and on the server, and the default level and slider range of those samples
        are those of the whole map, even with the object far from the x = 0 face."""
        from cryodrgn.dashboard import chimerax_animation as cx

        size = 128
        rng = np.random.default_rng(0)
        volume = rng.normal(0.0, 0.01, (size,) * 3).astype(np.float32)
        x, y, z = np.ogrid[:size, :size, :size]
        blob = (x - 90) ** 2 + (y - 64) ** 2 + (z - 64) ** 2 < 20**2
        volume[blob] += 1.0

        samples = cx.volume_percentile_samples(volume)
        assert samples.size == cx._PERCENTILE_SAMPLES < volume.size
        whole = cx.volume_percentile_samples(volume, max_samples=volume.size)
        level = cx.suggest_iso_data_value(samples)
        assert level == pytest.approx(cx.suggest_iso_data_value(whole), rel=0.01)
        low, high = cx.iso_slider_data_range(samples)
        assert (low, high) == pytest.approx(cx.iso_slider_data_range(whole), abs=0.01)

        got = self.js.evaluate(
            """([sent, size]) => {
              var U = window.CryoVolume3dUtils;
              var samples = U.volumePercentileSamples(
                U.decodeFloat32Volume(sent, size)
              );
              var range = U.isoSliderDataRange(samples);
              return {
                count: samples.length,
                level: U.suggestIsoDataValue(samples),
                range: [range.min, range.max]
              };
            }""",
            [base64.standard_b64encode(volume.tobytes()).decode("ascii"), size],
        )
        assert got["count"] == samples.size
        assert got["level"] == pytest.approx(level, rel=1e-6)
        assert got["range"] == pytest.approx([low, high], rel=1e-6)


@pytest.mark.jsunit
class TestRenderedFrameCache:
    """``trajectory_rendering_heap.js`` keeps the ChimeraX pictures that left the volume
    slider, so that going back to a volume needs no new render. It has a budget in
    bytes; here two pictures fit and a third does not."""

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load("trajectory_rendering_heap.js").define(
            """function picturesKept(steps) {
              var cache = new window.CryoTrajectoryRenderingHeap({ maxBytes: 1 });
              var picture = new Array(500 * 1024).join('A');
              var stored = [];
              steps.split(', ').forEach(function (step) {
                var key = step.split(' ').pop(), what = step.slice(0, -key.length - 1);
                if (what === 'store') cache.put(key, picture);
                var tooLarge = picture + picture + picture;
                if (what === 'store too large a') cache.put(key, tooLarge);
                if (/^store/.test(what) && stored.indexOf(key) < 0) stored.push(key);
                if (what === 'show') cache.get(key);
                if (what === 'show any of volume') cache.getForVolume(key);
                if (what === 'drop') cache.remove(key);
                if (what === 'drop all of volume') cache.removeForVolume(key);
              });
              return stored.filter(function (key) { return cache.has(key); }).join(' ');
            }"""
        )

    @pytest.mark.parametrize(
        "steps, kept",
        [
            ("store a, store b, store c", "b c"),
            ("store a, store b, show a, store c", "a c"),
            ("store a, store b, store a, store c", "a c"),
            ("store a, store b, drop a, store c", "b c"),
            ("store a, store b, store too large a c", "a b"),
            (
                "store cx|1|x|2, store cx|2|x|2, show any of volume 1, store cx|3|x|2",
                "cx|1|x|2 cx|3|x|2",
            ),
            (
                "store cx|1|x|2, store cx|1|y|2, drop all of volume 1, "
                "store cx|2|x|2, store cx|3|x|2",
                "cx|2|x|2 cx|3|x|2",
            ),
        ],
        ids=[
            "the oldest goes first",
            "a picture shown again is the newest",
            "so is one stored again",
            "a dropped one frees its room",
            "one too large evicts nothing",
            "any view of a volume counts as showing it",
            "the views of a volume are dropped together",
        ],
    )
    def test_the_pictures_used_longest_ago_make_room(self, steps, kept) -> None:
        assert self.js.evaluate("(steps) => picturesKept(steps)", steps) == kept

    def test_a_picture_comes_back_as_stored_whether_sent_bare_or_as_a_data_url(
        self,
    ) -> None:
        got = self.js.evaluate(
            """() => {
              var cache = new window.CryoTrajectoryRenderingHeap({});
              var refused = [cache.put('', 'QUJD'), cache.put('empty', '')];
              cache.put('bare', 'QUJD');
              cache.put('url', 'data:image/png;base64,QUJD');
              var held = [cache.size(), cache.usedBytes() > 0];
              var back = [cache.get('bare'), cache.get('url'), cache.get('other')];
              cache.clear();
              return {
                refused: refused, held: held, back: back,
                after_clearing: [cache.size(), cache.usedBytes()]
              };
            }"""
        )
        assert got == {
            "refused": [False, False],
            "held": [2, True],
            "back": ["QUJD", "QUJD", None],
            "after_clearing": [0, 0],
        }


# ===========================================================================
# The browser the journeys run in
# ===========================================================================


@pytest.mark.browser
@pytest.mark.webgl
class TestHeadlessWebglCapability:
    """Journeys that need a 3-D scene skip without WebGL, and all of them skip without a
    browser: a suite that passes while it checks nothing. Where
    ``CRYODRGN_REQUIRE_WEBGL`` is set, as in CI, a browser that is missing or does not
    draw fails here instead."""

    def test_the_browser_runs_scripts_and_draws_with_webgl(self, request) -> None:
        try:
            browser = request.getfixturevalue("playwright_isolated_browser")
        except pytest.skip.Exception as no_browser:
            if webgl_is_required():
                pytest.fail(f"there is no browser to run the journeys in: {no_browser}")
            raise
        page = browser.new_page()
        assert page.evaluate("() => 6 * 7") == 42
        found = dashboard_webgl_report(page)
        page.close()
        renderer = found["unmaskedRenderer"] or found["renderer"]
        if not found["webgl1"]:
            skip_or_fail_without_webgl(f"the browser gives no WebGL context: {found}")
        if not found["webgl2"]:
            skip_or_fail_without_webgl(
                f"no WebGL 2, which the volume raycaster needs: {found}"
            )
        # A context that never draws is worse than none: nothing skips, nothing shows.
        assert (
            found["rasterised"] and renderer
        ), f"a canvas cleared to green read back as another colour: {found}"
        if webgl_is_required():
            # A renderer that is a stub still gives contexts, and behaves erratically.
            known = "swiftshader llvmpipe angle mesa metal apple nvidia".split()
            assert any(name in renderer.lower() for name in known), found

    def test_webgl_outlasts_three_crashes_of_the_gpu_process(
        self, playwright_instance
    ) -> None:
        """The software renderer's GPU process crashes now and then, the more often the
        busier the machine. After the third crash of a browser's GPU process Chromium
        would turn WebGL off for the rest of its life, unless started with
        ``BROWSER_KEEPS_WEBGL_ARGS`` (as the explorer's tests start it): here it is
        killed three times, which Chromium counts as it counts SwiftShader's crashes
        (SIGSEGV, which would leave core files), and the next page still draws with
        WebGL.
        """
        browser = _launch_playwright_chromium(
            playwright_instance, *BROWSER_KEEPS_WEBGL_ARGS
        )
        try:
            page = browser.new_page()
            if not dashboard_webgl_report(page)["webgl1"]:
                skip_or_fail_without_webgl("the browser gives no WebGL context")

            session = browser.new_browser_cdp_session()

            def crashes() -> int:
                gpu = session.send("SystemInfo.getInfo")["gpu"]
                return gpu["auxAttributes"]["processCrashCount"]

            for _ in range(3):
                before = crashes()
                processes = session.send("SystemInfo.getProcessInfo")["processInfo"]
                gpu = [p["id"] for p in processes if p["type"] == "GPU"]
                assert gpu, f"the browser has no GPU process: {processes}"
                os.kill(gpu[0], signal.SIGKILL)
                deadline = time.monotonic() + 30
                while crashes() == before:
                    assert time.monotonic() < deadline, "the crash was not noticed"
                    time.sleep(0.05)

            # A context asked for while the GPU process starts again can still fail.
            page.goto("about:blank")
            page.wait_for_function(
                "() => { var gl = document.createElement('canvas').getContext('webgl');"
                " return !!gl && !gl.isContextLost(); }",
                polling=200,
                timeout=30_000,
            )
            found = dashboard_webgl_report(page)
            assert found["webgl1"] and found["rasterised"], found
        finally:
            browser.close()


@pytest.mark.browser
@pytest.mark.webgl
class TestDashboardPagesKeepWebgl:
    """A page must not cost its document the WebGL it started with. Each page is opened
    in a browser process of its own: with the software renderer, what a browser still
    draws depends on the pages it has shown before."""

    @pytest.fixture
    def own_browser(self, playwright_instance):
        browser = _launch_playwright_chromium(playwright_instance)
        yield WatchedBrowser(browser)
        browser.close()

    @pytest.mark.parametrize(
        "address, plot, server",
        [
            ("/explorer", "scatter", "dashboard_live_url"),
            ("/latent-3d", "latent3d", "dashboard_live_url"),
            pytest.param(
                "/trajectory",
                "scatter",
                "dashboard_volumes_eligible_live_url",
                marks=pytest.mark.xfail(
                    # The crash is of SwiftShader on Linux: the macOS runners also
                    # draw with SwiftShader (arm64), and there this passes (CI at
                    # 4.3.2-b3).
                    condition=sys.platform != "darwin"
                    and not os.environ.get("CRYODRGN_TEST_BROWSER_ARGS"),
                    strict=False,
                    reason="with the software renderer (SwiftShader) the trajectory "
                    "creator crashes the browser's GPU process, in SwiftShader's own "
                    "compiled shader code; the document then gets no WebGL context "
                    "and every check of the VTK volume viewer skips. It does not "
                    "happen on a GPU (CRYODRGN_TEST_BROWSER_ARGS), where this passes.",
                ),
            ),
        ],
    )
    def test_a_page_leaves_the_document_its_webgl(
        self, request, own_browser, address, plot, server
    ) -> None:
        context = own_browser.new_context(viewport=VIEWPORT)
        try:
            page = DashboardPage(context.new_page(), request.getfixturevalue(server))
            playwright_route_volume_viewer_render_stub(page.page)
            page.plot_id = plot
            page.open(address)
            assert dashboard_page_webgl_alive(page.page)
        finally:
            context.close()
