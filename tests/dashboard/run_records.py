"""What a run of the tests leaves for whoever compares it with another run: a job of CI
that failed with one that passed, or CI with a developer's machine.

- The fingerprint of the fixture run (``fixture_run_fingerprint``). Every session trains
  its own run, with its own libraries on its own machine, and journeys name particles of
  it: two sessions whose fingerprints differ did not test the same data.
- The tests that were run again after they failed (``Reruns``), when
  ``CRYODRGN_TEST_RERUNS`` asks for reruns: the ledger of
  ``tests/dashboard/rerun_ledger.py``.

They are printed after the tests and kept in the folder ``CRYODRGN_TEST_RECORDS`` names
(``fixture-runs.jsonl``, a line for each session, and ``reruns.jsonl``). CI sets the
variable and uploads the folder from every job (``.github/workflows/tests.yml``);
without it nothing is written.

``tests/conftest.py`` loads this module as a plugin, because with pytest-xdist the main
process prints and writes, and it loads no conftest below that one. What a session holds
is kept in its own ``RunRecords``: a session of ``pytester`` runs in the process of the
session that tests it.
"""

import datetime
import functools
import hashlib
import importlib.metadata
import json
import os
import platform
import re

import pytest

from tests.dashboard.rerun_ledger import (
    BUDGET_ENV,
    DEFAULT_BUDGET,
    LEDGER,
    RERUNS_ENV,
    count_from_env,
    listed,
    tests_run_again,
)

# A folder: when set, a session leaves its records there.
RECORDS_ENV = "CRYODRGN_TEST_RECORDS"
FIXTURE_RUNS = "fixture-runs.jsonl"

PLUGIN = "cryodrgn-run-records"
# pytest-rerunfailures, by the names pytest may know it under.
RERUNFAILURES = ("rerunfailures", "pytest_rerunfailures")

# The tests a session may run again, as pytest names them from the repository's root.
DASHBOARD_TESTS = "tests/dashboard/"
# What a test that passed the limit of pytest-timeout (``--timeout``) fails with, as
# pytest-rerunfailures reads a failure: the exception's name, then its message.
TIMED_OUT = r"Failed: Timeout \(>.+\) from pytest-timeout"


def fixture_run_fingerprint(workdir: str, epoch: int) -> dict:
    """What tells one build of the fixture run in ``workdir`` from another, at the epoch
    that was analysed: a hash of the latent array, the particles at the k-means centres
    and the particle nearest each sample of a principal component (the particles the
    pages mark, which journeys name), and the libraries of this session.
    """
    import numpy as np

    from cryodrgn import analysis, utils

    z_file = os.path.join(workdir, f"z.{epoch}.pkl")
    z = np.ascontiguousarray(utils.load_pkl(z_file))
    analyze = os.path.join(workdir, f"analyze.{epoch}")
    centres, nearest = {}, {}
    # pc2 before pc10
    for name in sorted(os.listdir(analyze), key=lambda name: (len(name), name)):
        centres_file = os.path.join(analyze, name, "centers_ind.txt")
        samples_file = os.path.join(analyze, name, "z_values.txt")

        if re.fullmatch(r"kmeans\d+", name) and os.path.isfile(centres_file):
            centres[name] = [int(i) for i in np.atleast_1d(np.loadtxt(centres_file))]
        elif re.fullmatch(r"pc\d+", name) and os.path.isfile(samples_file):
            # As the dashboard finds the particle of a sample's marker
            # (cryodrgn/dashboard/volume_slice_viewer.py).
            samples = np.loadtxt(samples_file).reshape(-1, z.shape[1])
            _, rows = analysis.get_nearest_point(
                z.astype(np.float32), samples.astype(np.float32)
            )
            nearest[name] = [int(i) for i in rows]

    return {
        "workdir": workdir,
        "epoch": epoch,
        "z": {
            "shape": list(z.shape),
            "dtype": z.dtype.str,
            "sha256": hashlib.sha256(z.tobytes()).hexdigest(),
        },
        "kmeans_centres": centres,
        "nearest_to_pc_samples": nearest,
        # Of this session: a run kept from an earlier one may be of other libraries.
        "versions": {
            "python": platform.python_version(),
            **{name: _version(name) for name in ("torch", "numpy", "scikit-learn")},
        },
        "machine": f"{platform.system()} {platform.machine()}",
    }


def _version(package: str) -> str | None:
    try:
        return importlib.metadata.version(package)
    except importlib.metadata.PackageNotFoundError:
        return None


def note_fixture_run(config, workdir: str, epoch: int) -> None:
    """For the fixture that hands the tests their trained run: take the run's
    fingerprint for this session's records. It never fails the fixture.
    """
    records = config.pluginmanager.get_plugin(PLUGIN)

    if records is not None:
        records.note_fixture_run(workdir, epoch)


def pytest_configure(config) -> None:
    config.pluginmanager.register(RunRecords(config), PLUGIN)
    # The mark of pytest-rerunfailures, made known here too: a test that says it is
    # never to be run again (``Reruns``) carries it where the plugin is not installed.
    config.addinivalue_line(
        "markers", f"flaky(reruns=0): a test {RERUNS_ENV} does not have run again"
    )
    try:
        reruns = count_from_env(RERUNS_ENV, 0)
        budget = count_from_env(BUDGET_ENV, DEFAULT_BUDGET) if reruns else 0
    except ValueError as exc:
        raise pytest.UsageError(str(exc)) from None

    if not reruns:
        return

    if not any(map(config.pluginmanager.hasplugin, RERUNFAILURES)):
        raise pytest.UsageError(
            f"{RERUNS_ENV}={reruns} needs pytest-rerunfailures, which runs the tests"
            " again; it is among the dev extras, at the version pyproject.toml names"
        )

    # After the records above: what is registered later prints later, and the tests
    # that were run again are the last thing a log should say.
    config.pluginmanager.register(Reruns(config, reruns, budget), f"{PLUGIN}-reruns")


def _now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


class RunRecords:
    """The records of one session. With pytest-xdist each worker has one, which sends
    what it took to the main process on a report of a test; the main process's prints
    and writes.
    """

    def __init__(self, config) -> None:
        self.config = config
        self.in_a_worker = hasattr(config, "workerinput")
        self.fixture_run: dict | None = None
        self._to_send: str | None = None
        self._kept: str | None = None

    def note_fixture_run(self, workdir: str, epoch: int) -> None:
        try:
            fingerprint = fixture_run_fingerprint(workdir, epoch)
        except Exception as exc:  # a record must never break the run
            fingerprint = {"workdir": workdir, "error": f"{type(exc).__name__}: {exc}"}

        # As text: pytest-xdist sends plain values only, and numpy's are not.
        self._to_send = json.dumps(fingerprint)

    @pytest.hookimpl(hookwrapper=True)
    def pytest_runtest_makereport(self, item, call):
        report = (yield).get_result()

        if self._to_send is not None:
            report.fixture_run, self._to_send = self._to_send, None

    def pytest_runtest_logreport(self, report) -> None:
        sent = getattr(report, "fixture_run", None)

        # The first is kept: the workers of a session share one fixture run.
        if sent and not self.in_a_worker and self.fixture_run is None:
            self.fixture_run = json.loads(sent)

    def pytest_sessionfinish(self) -> None:
        folder = os.environ.get(RECORDS_ENV)

        if self.in_a_worker or not folder or self.fixture_run is None:
            return

        line = {
            "time": _now(),
            "pytest": [str(arg) for arg in self.config.invocation_params.args],
            **self.fixture_run,
        }
        path = os.path.join(folder, FIXTURE_RUNS)
        try:
            os.makedirs(folder, exist_ok=True)
            with open(path, "a") as out:
                out.write(json.dumps(line) + "\n")
        except OSError as exc:
            self._kept = f"not kept in {path}: {exc}"
        else:
            self._kept = f"kept in {path}"

    @pytest.hookimpl(hookwrapper=True, tryfirst=True)
    def pytest_terminal_summary(self, terminalreporter):
        """After pytest's own summary: with ``-rA``, as in CI, that lists every test,
        and what is printed before it is thousands of lines from the end.
        """
        yield
        run = self.fixture_run

        if run is None or self.in_a_worker:
            return

        terminalreporter.section("the dashboard tests' fixture run")

        if "error" in run:
            terminalreporter.write_line(
                f"{run['workdir']}: no fingerprint ({run['error']})"
            )

            return

        z = run["z"]
        lines = [
            f"{run['workdir']} (epoch {run['epoch']})",
            f"z: {' x '.join(map(str, z['shape']))} {z['dtype']}, sha256 {z['sha256']}",
            *(
                f"{name} centres: particles {' '.join(map(str, rows))}"
                for name, rows in run["kmeans_centres"].items()
            ),
            *(
                f"nearest to the samples of {name}: particles "
                f"{' '.join(map(str, rows))}"
                for name, rows in run["nearest_to_pc_samples"].items()
            ),
            "this session: "
            + ", ".join(
                f"{name} {version}" for name, version in run["versions"].items()
            )
            + f", {run['machine']}",
            *([self._kept] if self._kept else []),
        ]
        for line in lines:
            terminalreporter.write_line(line)


class Reruns:
    """With ``CRYODRGN_TEST_RERUNS=N`` a test of this folder that fails is run again, up
    to N times, by pytest-rerunfailures. This is what keeps a rerun from hiding a defect
    (``tests/dashboard/rerun_ledger.py``): every further attempt leaves a line in the
    ledger and is listed after the tests, below the failure before it in full; a session
    that ran more tests again than its budget fails; and a process that has done so runs
    no test again, as a commit that breaks many tests would else take three times as
    long to say so.

    A test that must not be run again says so: ``@pytest.mark.flaky(reruns=0)``. One
    that passed the limit of pytest-timeout (``--timeout``, which CI sets) is not run
    again either: it would wait as long once more, and with no limit at all, as that
    plugin sets its alarm once for a test and drops it at the test's first failure.
    """

    def __init__(self, config, reruns: int, budget: int) -> None:
        self.config = config
        self.in_a_worker = hasattr(config, "workerinput")
        self.reruns, self.budget = reruns, budget
        plugins = map(config.pluginmanager.get_plugin, RERUNFAILURES)
        self._rerunfailures = next(filter(None, plugins), None)
        # The tests this process ran again: a worker of pytest-xdist knows its own only.
        self._again_here: set[str] = set()
        # The main process's: the lines of the ledger, and for each test that is run
        # again the attempt whose reports are arriving.
        self.lines: list[dict] = []
        self._attempts: dict[str, dict] = {}
        self._ledger: str | None = None
        self._kept: str | None = None

    @pytest.hookimpl(tryfirst=True)
    def pytest_runtest_protocol(self, item, nextitem):
        """Before pytest-rerunfailures takes the test, which runs again those that carry
        its ``flaky`` mark: a test with a mark of its own keeps it.
        """
        if (
            item.nodeid.startswith(DASHBOARD_TESTS)
            and item.get_closest_marker("flaky") is None
            and len(self._again_here) <= self.budget
        ):
            item.add_marker(
                pytest.mark.flaky(reruns=self.reruns, rerun_except=TIMED_OUT)
            )

    @pytest.hookimpl(hookwrapper=True)
    def pytest_fixture_setup(self, fixturedef, request):
        """While it runs a test again, pytest-rerunfailures sets aside what tears down
        the test's class, module and session, and puts it back as the first attempt left
        it. A fixture of those that a later attempt is the first to set up, because the
        first failed in a set-up before it or before it asked for it, would so never be
        torn down, and the modules that follow would be handed it as it was left: its
        teardown is added here to what was set aside, and it ends with its scope.

        What was set aside is a dictionary of the plugin's module that the plugin does
        not document. Should a later version keep it otherwise, such a fixture is left
        as the plugin leaves it, and a test of ``test_dashboard_run_records.py`` fails.
        """
        yield
        set_aside = getattr(self._rerunfailures, "suspended_finalizers", {})
        of_its_scope = set_aside.get(request.node)

        if of_its_scope is not None:
            # As pytest keeps it for the scope (``FixtureDef.execute``).
            teardown = functools.partial(fixturedef.finish, request=request)
            of_its_scope[0].append(teardown)

    def pytest_sessionstart(self) -> None:
        folder = os.environ.get(RECORDS_ENV)

        if self.in_a_worker or not folder:
            return

        path = os.path.join(folder, LEDGER)
        try:
            os.makedirs(folder, exist_ok=True)
            # There and empty when no test is run again: without reruns there is none.
            open(path, "a").close()
        except OSError as exc:
            self._kept = f"not kept in {path}: {exc}"
        else:
            self._ledger, self._kept = path, f"kept in {path}"

    def pytest_runtest_logreport(self, report) -> None:
        if report.outcome == "rerun":
            self._again_here.add(report.nodeid)

        if not self.in_a_worker:
            self._follow(report)

    def _follow(self, report) -> None:
        """Take a report of a test into the ledger: one line for each attempt after the
        first, once the attempt's outcome is known. pytest-rerunfailures numbers the
        attempts before this one (``report.rerun``) and calls ``rerun`` the outcome of
        a phase that failed when the test is run again for it.
        """
        number = getattr(report, "rerun", 0) + 1
        again = report.outcome == "rerun"

        # Of a first attempt, the phase that failed. For good too: when a worker of
        # pytest-xdist dies in a test, the test fails and another worker runs it again.
        if number == 1 and not (again or report.failed):
            return

        attempt = self._attempts.get(report.nodeid)

        if attempt is None or attempt["attempt"] != number:
            follows = attempt is not None and attempt["attempt"] == number - 1
            attempt = self._attempts[report.nodeid] = {
                "attempt": number,
                "after": attempt["failure"] if follows else None,
                "failure": None,
                "outcome": "passed",
                "written": number == 1,
            }

        if again or report.failed:
            # The first phase that failed: a teardown that fails after it says less.
            attempt["failure"] = attempt["failure"] or _failure(report)
            attempt["outcome"] = "failed"
        else:
            attempt["outcome"] = max(attempt["outcome"], _outcome(report), key=_RANK)

        # An attempt that failed and is followed by another may send nothing more, and
        # one whose worker died sends nothing at all: that report is pytest-xdist's.
        ended = again or report.when not in ("setup", "call")

        if ended and not attempt["written"]:
            attempt["written"] = True
            self._write(
                {
                    "test": report.nodeid,
                    "attempt": number,
                    "outcome": attempt["outcome"],
                    **(attempt["after"] or {}),
                    "worker": getattr(report, "worker_id", "main"),
                    "time": _now(),
                }
            )

    def _write(self, line: dict) -> None:
        self.lines.append(line)

        if self._ledger is None:
            return

        try:
            with open(self._ledger, "a") as out:
                out.write(json.dumps(line) + "\n")
        except OSError as exc:
            self._ledger, self._kept = None, f"not kept in {self._ledger}: {exc}"

    @property
    def over_budget(self) -> bool:
        return len(tests_run_again(self.lines)) > self.budget

    @pytest.hookimpl(trylast=True)
    def pytest_sessionfinish(self, session) -> None:
        if self.over_budget and session.exitstatus == pytest.ExitCode.OK:
            session.exitstatus = pytest.ExitCode.TESTS_FAILED

    @pytest.hookimpl(hookwrapper=True, tryfirst=True)
    def pytest_terminal_summary(self, terminalreporter):
        """After pytest's own summary and the records, at the end of the log."""
        yield

        if self.in_a_worker:
            return

        say = terminalreporter.write_line
        terminalreporter.section("dashboard tests run again after they failed")
        tests = tests_run_again(self.lines)

        if not tests:
            say(f"none ({RERUNS_ENV}={self.reruns})")

            return

        for line in self.lines:
            if "text" in line:
                attempt = f"{line['test']}: attempt {line['attempt'] - 1}"
                terminalreporter.write_sep("_", attempt)
                say(line["text"])
                say("")

        say(
            f"Tests run again: {len(tests)}. A session may run again {self.budget}"
            f" ({BUDGET_ENV}), each up to {self.reruns} times ({RERUNS_ENV}). The"
            " failure before each further attempt is above, in full."
        )
        for text in listed(self.lines):
            say(text)

        if self._kept:
            say(self._kept)

        if self.over_budget:
            say(
                f"FAILED: {len(tests)} tests were run again, more than the"
                f" {self.budget} a session may. A process that is past the budget"
                " runs no test again.",
                red=True,
            )


_RANK = ["passed", "xpassed", "xfailed", "skipped", "failed"].index


def _outcome(report) -> str:
    """Of a phase that did not fail."""
    if hasattr(report, "wasxfail"):
        return "xfailed" if report.skipped else "xpassed"

    return "skipped" if report.skipped else "passed"


def _failure(report) -> dict:
    """What the ledger keeps of a failed phase: the phase, what it stopped with in a
    line (as pytest's short summary has it) and the whole of what pytest would print.
    """
    crash = getattr(report.longrepr, "reprcrash", None)
    # Not from ``longreprtext``, which with pytest-xdist begins with a line on the worker.
    said = crash.message if crash else str(report.longrepr)
    lines = [line.strip() for line in said.splitlines() if line.strip()]
    # "... reported problems it did not expect:" is said by the line after it.
    said = " ".join(lines[: 2 if lines and lines[0].endswith(":") else 1])

    # A worker that died in the test has no phase to name ("???", pytest-xdist says).
    phases = ("setup", "call", "teardown")

    return {
        "failed_in": report.when if report.when in phases else None,
        "failure": said[:300],
        "text": report.longreprtext,
    }
