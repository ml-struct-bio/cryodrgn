"""What a run of the tests leaves for whoever compares it with another
(``tests/dashboard/run_records.py``): the fingerprint of the fixture run its tests had,
and the ledger of the tests that were run again after they failed, with what it allows
(``tests/dashboard/rerun_ledger.py``). The sessions that leave them are run here on test
files of their own (``pytester``).
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from cryodrgn import utils
from cryodrgn.dashboard.data import load_experiment
from cryodrgn.dashboard.volume_slice_viewer import discover_analyze_volume_markers
from tests.dashboard import rerun_ledger
from tests.dashboard.conftest import DASHBOARD_ANALYZE_EPOCH, dashboard_linked_run
from tests.dashboard.rerun_ledger import BUDGET_ENV, LEDGER, RERUNS_ENV
from tests.dashboard.run_records import (
    FIXTURE_RUNS,
    RECORDS_ENV,
    fixture_run_fingerprint,
)

pytest_plugins = ["pytester"]

PLUGIN = "tests.dashboard.run_records"

# Tests on a run their session fixture hands them, as the dashboard tests are on theirs;
# with two workers each sets the fixture up.
ON_A_RUN = """
import os

import pytest

from tests.dashboard.run_records import note_fixture_run


@pytest.fixture(scope="session")
def run(request):
    note_fixture_run(request.config, os.environ["THE_RUN"], int(os.environ["EPOCH"]))


@pytest.mark.parametrize("n", range(6))
def test_on_the_run(run, n):
    pass
"""


@pytest.fixture
def session(pytester, monkeypatch: pytest.MonkeyPatch):
    """Run the tests of ``ON_A_RUN`` on a run folder, with the records kept in a folder
    of the test: ``session(run, *pytest_args)`` gives pytest's result and that folder.
    """

    def run(folder: str, *args):
        records = pytester.path / "records"
        monkeypatch.setenv(RECORDS_ENV, str(records))
        # A session run in this process is to run no test again (see ``failing``).
        monkeypatch.delenv(RERUNS_ENV, raising=False)
        monkeypatch.setenv("THE_RUN", str(folder))
        monkeypatch.setenv("EPOCH", str(DASHBOARD_ANALYZE_EPOCH))
        pytester.makepyfile(test_on_a_run=ON_A_RUN)

        return pytester.runpytest("-p", PLUGIN, *args), records

    return run


class TestTheFixtureRunsFingerprint:
    """Whoever compares two runs of the tests, two jobs of CI or CI and a developer's
    machine, reads in the output and in the records of each which fixture run its tests
    had: every session trains its own, and journeys name particles of it.
    """

    def test_it_names_the_particles_the_pages_mark(self, dashboard_workdir) -> None:
        fingerprint = fixture_run_fingerprint(
            dashboard_workdir, DASHBOARD_ANALYZE_EPOCH
        )
        run = load_experiment(dashboard_workdir, DASHBOARD_ANALYZE_EPOCH)
        marked: dict = {}
        for marker in discover_analyze_volume_markers(run):
            kind = marker["vol_id"].split(":")[0]
            marked.setdefault(kind, []).append(marker["plot_row"])
        centres = marked.pop("kmeans")
        assert {
            "k-means centres": list(fingerprint["kmeans_centres"].values()),
            "nearest to the PC samples": fingerprint["nearest_to_pc_samples"],
        } == {"k-means centres": [centres], "nearest to the PC samples": marked}

    def test_it_differs_for_a_run_whose_latents_differ_in_the_last_digit(
        self, dashboard_workdir, tmp_path
    ) -> None:
        z_file = f"z.{DASHBOARD_ANALYZE_EPOCH}.pkl"
        other = dashboard_linked_run(dashboard_workdir, tmp_path / "run", own=(z_file,))
        z = utils.load_pkl(f"{other}/{z_file}")
        z[0, 0] = np.nextafter(z[0, 0], np.float32(np.inf))
        utils.save_pkl(z, f"{other}/{z_file}")
        ours, theirs = (
            fixture_run_fingerprint(run, DASHBOARD_ANALYZE_EPOCH)
            for run in (dashboard_workdir, other)
        )
        differing = sorted(key for key in ours if ours[key] != theirs[key])
        assert differing == ["workdir", "z"] and ours["z"]["shape"] == list(z.shape)

    @pytest.mark.parametrize(
        "workers", [[], ["-n", "2"]], ids=["one process", "two workers"]
    )
    def test_a_session_prints_it_once_and_keeps_one_line_of_it(
        self, session, dashboard_workdir, workers
    ) -> None:
        fingerprint = fixture_run_fingerprint(
            dashboard_workdir, DASHBOARD_ANALYZE_EPOCH
        )
        result, records = session(dashboard_workdir, *workers)
        kept = (records / FIXTURE_RUNS).read_text().splitlines()
        hashes = [
            line for line in result.outlines if fingerprint["z"]["sha256"] in line
        ]
        assert {
            "status": result.ret,
            "printed": len(hashes),
            "kept": [
                {key: line[key] for key in fingerprint}
                for line in map(json.loads, kept)
            ],
        } == {"status": 0, "printed": 1, "kept": [fingerprint]}

    def test_a_run_it_cannot_read_fails_no_test(self, session, tmp_path) -> None:
        result, records = session(tmp_path / "no run here")
        (kept,) = map(json.loads, (records / FIXTURE_RUNS).read_text().splitlines())
        assert (result.ret, "error" in kept) == (0, True)
        result.assert_outcomes(passed=6)
        result.stdout.fnmatch_lines(["*no run here: no fingerprint (*"])


# Tests that fail their first attempt, or every one. The attempts are counted in a file
# beside the test file, as a later attempt may be made in another process.
FAILING = """
import os
import pathlib
import threading

import pytest


def attempt(name):
    seen = pathlib.Path(__file__).with_name(name + ".attempts")
    count = int(seen.read_text()) + 1 if seen.exists() else 1
    seen.write_text(str(count))

    return count


@pytest.mark.parametrize("name", ["a", "b", "c"])
def test_fails_once(name):
    assert attempt(name) > 1, f"{name}: the first attempt fails"


def test_fails_every_time():
    assert not attempt("every time"), "every attempt fails"


@pytest.mark.flaky(reruns=0)
def test_is_never_run_again():
    assert attempt("never again") > 1, "the first attempt fails"


@pytest.mark.xfail(strict=True, reason="a defect that does not always show")
def test_is_expected_to_fail_and_passes_once():
    assert attempt("expected") == 1


@pytest.mark.parametrize("times", [1, 2])
def test_ends_its_process(times):
    if attempt(f"ends its process {times}") <= times:
        os._exit(1)


def test_waits_for_ever_in_its_first_attempt():
    if attempt("waits") == 1:
        threading.Event().wait()
"""
HERE, ELSEWHERE = "tests/dashboard/test_failing.py", "tests/test_failing_elsewhere.py"

# Tests that share a fixture of their module, which the first of them does not come to
# set up in its first attempt: a set-up before it fails once, or the test fails once
# before it asks for it. What happens is listed, in its order, in a file beside them.
SHARING = """
import pathlib

import pytest


def attempt(name):
    seen = pathlib.Path(__file__).with_name(name + ".attempts")
    count = int(seen.read_text()) + 1 if seen.exists() else 1
    seen.write_text(str(count))

    return count


def say(event):
    with pathlib.Path(__file__).with_name("events").open("a") as events:
        events.write(event + "\\n")


@pytest.fixture(scope="module")
def fails_its_first_set_up():
    assert attempt("set-up") > 1, "the first set-up fails"


@pytest.fixture(scope="module")
def of_the_module():
    say("set up")
    yield
    say("torn down")


def test_after_a_set_up_that_fails_once(fails_its_first_set_up, of_the_module):
    say("first test")


def test_asks_for_it_once_it_has_failed_once(request):
    assert attempt("asks") > 1, "the first attempt fails"
    request.getfixturevalue("of_the_module")
    say("first test")


def test_next_in_the_module(of_the_module):
    say("next test")


def test_of_the_next_module():
    say("next module")
"""
MODULE, NEXT_MODULE = (
    f"tests/dashboard/test_sharing{name}.py" for name in ("", "_in_the_next_module")
)


@pytest.fixture
def failing(pytester, monkeypatch: pytest.MonkeyPatch):
    """Run tests of ``FAILING``, which lies in ``tests/dashboard`` and outside it, or of
    ``SHARING``, which is two modules of ``tests/dashboard``:
    ``failing(*tests, reruns=, budget=, args=)`` gives pytest's result and the lines of
    the session's ledger (the test, the attempt, its outcome, and of the failure before
    it the phase and the line), or ``None`` when it left no ledger.

    The session is run in a process of its own. pytest-rerunfailures keeps what it holds
    back for another attempt in its module, which a session run in this process would
    share with the session of this test, itself run again when it fails.
    """
    pytest.importorskip("pytest_rerunfailures")
    repository = Path(__file__).parents[2]

    def run(*tests: str, reruns=None, budget=None, args=()):
        records = pytester.path / "records"
        monkeypatch.setenv(RECORDS_ENV, str(records))
        for name, value in ((RERUNS_ENV, reruns), (BUDGET_ENV, budget)):
            if value is None:
                monkeypatch.delenv(name, raising=False)
            else:
                monkeypatch.setenv(name, str(value))
        # The session's plugin, from this repository.
        monkeypatch.setenv("PYTHONPATH", str(repository), prepend=os.pathsep)
        pytester.makeini("[pytest]")
        pytester.makepyfile(
            **{HERE[:-3]: FAILING, ELSEWHERE[:-3]: FAILING},
            **{MODULE[:-3]: SHARING, NEXT_MODULE[:-3]: SHARING},
        )
        result = pytester.runpytest_subprocess("-p", PLUGIN, *args, *tests)
        ledger = records / LEDGER

        if not ledger.exists():
            return result, None

        kept = ("test", "attempt", "outcome", "failed_in", "failure")

        return result, [
            tuple(line.get(key) for key in kept)
            for line in map(json.loads, ledger.read_text().splitlines())
        ]

    return run


class TestAFailedTestThatIsRunAgain:
    """With ``CRYODRGN_TEST_RERUNS`` set, as in CI, a test of ``tests/dashboard`` that
    fails is run again. Whoever reads the job afterwards finds that it was: in the
    output, in the ledger, and in a session that fails once it ran more tests again than
    its budget.
    """

    @pytest.mark.parametrize(
        "workers", [[], ["-n", "2"]], ids=["one process", "two workers"]
    )
    def test_it_passes_on_its_second_attempt_and_the_ledger_and_the_output_say_so(
        self, failing, workers
    ) -> None:
        test = f"{HERE}::test_fails_once[a]"
        failure = "AssertionError: a: the first attempt fails"
        result, ledger = failing(test, reruns=2, args=workers)
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "ledger": ledger,
        } == {
            "status": 0,
            "outcomes": {"passed": 1, "rerun": 1},
            "ledger": [(test, 2, "passed", "call", failure)],
        }
        named = test.replace("[", "[[]")
        result.stdout.fnmatch_lines(
            [
                "*dashboard tests run again after they failed*",
                f"*{named}: attempt 1*",
                f"E*{failure}",
                "Tests run again: 1. A session may run again 3 (*",
                named,
                f"  attempt 1 failed in call: {failure}",
                "  attempt 2 passed*",
                f"kept in *{LEDGER}",
            ]
        )

    def test_one_that_fails_every_time_fails_after_its_attempts(self, failing) -> None:
        test = f"{HERE}::test_fails_every_time"
        failure = "AssertionError: every attempt fails"
        result, ledger = failing(test, reruns=2)
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "ledger": ledger,
        } == {
            "status": 1,
            "outcomes": {"failed": 1, "rerun": 2},
            "ledger": [
                (test, 2, "failed", "call", failure),
                (test, 3, "failed", "call", failure),
            ],
        }

    def test_a_failure_that_is_no_exception_has_its_line_in_the_ledger_too(
        self, failing
    ) -> None:
        """A strict expected failure that passes, or a test that the problems guard
        fails, fails with a sentence, and pytest-xdist puts a line on the worker before
        the text of a failure.
        """
        test = f"{HERE}::test_is_expected_to_fail_and_passes_once"
        failure = "[XPASS(strict)] a defect that does not always show"
        result, ledger = failing(test, reruns=2, args=["-n", "2"])
        assert (result.ret, ledger) == (0, [(test, 2, "xfailed", "call", failure)])

    @pytest.mark.parametrize(
        "first",
        [
            "test_after_a_set_up_that_fails_once",
            "test_asks_for_it_once_it_has_failed_once",
        ],
        ids=["a set-up before it failed once", "the test failed once before it asked"],
    )
    def test_what_a_later_attempt_sets_up_for_its_module_is_torn_down_with_the_module(
        self, failing, pytester, first
    ) -> None:
        """pytest-rerunfailures puts back what tears a module down as the test's first
        attempt left it, without the fixtures only a later attempt set up: a browser or
        a dashboard of those would be left running and handed to the next module.
        """
        tests = [
            f"{MODULE}::{first}",
            f"{MODULE}::test_next_in_the_module",
            f"{NEXT_MODULE}::test_of_the_next_module",
        ]
        result, _ = failing(*tests, reruns=2)
        events = (pytester.path / MODULE).with_name("events").read_text().splitlines()
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "events": events,
        } == {
            "status": 0,
            "outcomes": {"passed": 3, "rerun": 1},
            "events": ["set up", "first test", "next test", "torn down", "next module"],
        }

    @pytest.mark.parametrize("times", [1, 2], ids=["once", "twice"])
    def test_one_whose_worker_died_fails_the_session_and_is_in_the_ledger(
        self, failing, times
    ) -> None:
        """Scheduled as in CI, pytest-xdist fails a test whose worker died in it and has
        another worker run it: no further attempt hides that, and the ledger tells
        each time the test ran again and what it followed.
        """
        test = f"{HERE}::test_ends_its_process[{times}]"
        result, ledger = failing(test, reruns=2, args=["-n", "2", "--dist=loadscope"])
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "ledger": [line[:4] for line in ledger],
            "each follows a worker's end": [test in line[4] for line in ledger],
        } == {
            "status": 1,
            "outcomes": {"failed": times, "passed": 1},
            "ledger": [
                (test, attempt, "failed" if attempt <= times else "passed", None)
                for attempt in range(2, times + 2)
            ],
            "each follows a worker's end": [True] * times,
        }

    @pytest.mark.parametrize(
        "workers", [[], ["-n", "2"]], ids=["one process", "two workers"]
    )
    def test_more_tests_run_again_than_the_budget_fail_a_session_whose_tests_passed(
        self, failing, workers
    ) -> None:
        tests = [f"{HERE}::test_fails_once[{name}]" for name in "ab"]
        result, ledger = failing(*tests, reruns=2, budget=1, args=workers)
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "run again": sorted(line[:3] for line in ledger),
        } == {
            "status": 1,
            "outcomes": {"passed": 2, "rerun": 2},
            "run again": [(test, 2, "passed") for test in tests],
        }
        result.stdout.fnmatch_lines(
            ["FAILED: 2 tests were run again, more than the 1 a session may.*"]
        )

    def test_past_its_budget_a_process_runs_no_test_again(self, failing) -> None:
        """A commit that breaks many tests does not take three times as long to say
        so: the session is failing by then.
        """
        tests = [f"{HERE}::test_fails_once[{name}]" for name in "abc"]
        result, ledger = failing(*tests, reruns=2, budget=1)
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "run again": [line[0] for line in ledger],
        } == {
            "status": 1,
            "outcomes": {"passed": 2, "failed": 1, "rerun": 2},
            "run again": tests[:2],
        }

    @pytest.mark.parametrize(
        "workers", [[], ["-n", "2"]], ids=["one process", "two workers"]
    )
    def test_one_that_passed_the_limit_of_pytest_timeout_is_not_run_again(
        self, failing, workers
    ) -> None:
        """As CI runs the tests (``--timeout``). A test that hung is likely to hang
        again, and pytest-timeout sets its alarm once for all the attempts of a test:
        a second attempt would wait with no limit at all.
        """
        pytest.importorskip("pytest_timeout")
        test = f"{HERE}::test_waits_for_ever_in_its_first_attempt"
        limit = ["--timeout=2", "--timeout-method=signal"]
        result, ledger = failing(test, reruns=2, args=[*limit, *workers])
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "ledger": ledger,
        } == {"status": 1, "outcomes": {"failed": 1}, "ledger": []}
        result.stdout.fnmatch_lines(["E*Failed: Timeout (>2.0s) from pytest-timeout."])

    def test_without_the_variable_no_test_is_run_again(self, failing) -> None:
        result, ledger = failing(f"{HERE}::test_fails_once[a]")
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "ledger": ledger,
            "said": [line for line in result.outlines if "run again" in line],
        } == {"status": 1, "outcomes": {"failed": 1}, "ledger": None, "said": []}

    def test_not_a_test_of_another_folder_nor_one_marked_never_to_be(
        self, failing
    ) -> None:
        tests = [f"{ELSEWHERE}::test_fails_once[a]", f"{HERE}::test_is_never_run_again"]
        result, ledger = failing(*tests, reruns=2)
        assert {
            "status": result.ret,
            "outcomes": result.parseoutcomes(),
            "ledger": ledger,
        } == {"status": 1, "outcomes": {"failed": 2}, "ledger": []}
        result.stdout.fnmatch_lines([f"none ({RERUNS_ENV}=2)"])

    @pytest.mark.parametrize(
        "reruns, args, said",
        [
            ("2", ["-p", "no:rerunfailures"], "*=2 needs pytest-rerunfailures*"),
            ("twice", [], "*='twice': a whole number, 0 or more, is needed"),
        ],
        ids=["without pytest-rerunfailures", "not a number"],
    )
    def test_a_variable_that_cannot_be_followed_stops_the_run(
        self, failing, reruns, args, said
    ) -> None:
        result, _ = failing(f"{HERE}::test_fails_once[a]", reruns=reruns, args=args)
        assert result.ret == pytest.ExitCode.USAGE_ERROR
        result.stderr.fnmatch_lines([f"ERROR: {RERUNS_ENV}{said}"])


def _line(test: str, attempt: int = 2, outcome: str = "passed") -> dict:
    return {
        "test": test,
        "attempt": attempt,
        "outcome": outcome,
        "failed_in": "call",
        "failure": "AssertionError: stand-in failure",
        "worker": "gw0",
    }


class TestTheLedgersOfTheJobsOfOneRun:
    """The last job of CI reads the ledgers its other jobs uploaded
    (``rerun_ledger.py FOLDER``, each job's ledger in a folder of its own). It lists the
    tests that were run again, and fails when one was in two jobs or a job ran again
    more tests than its budget: left to the reruns, a test that fails now and then
    would never be looked at.
    """

    @pytest.mark.parametrize(
        "ledgers, status, said",
        [
            ({}, 0, ["No ledger (reruns.jsonl) below *"]),
            (
                {"a": [], "b": []},
                0,
                [
                    "Jobs with a ledger: 2. Jobs that ran tests again: 0.",
                    "No test was*",
                ],
            ),
            (
                {"a": [_line("t.py::test_x[1]")], "b": []},
                0,
                [
                    "Jobs with a ledger: 2. Jobs that ran tests again: 1.",
                    "a: tests run again: 1",
                    "  t.py::test_x[[]1]",
                    "    attempt 1 failed in call: AssertionError: stand-in failure",
                    "    attempt 2 passed [[]gw0]",
                    "No test was run again in two jobs, and no job ran again more*",
                ],
            ),
            (
                {
                    "a": [_line("t.py::test_x[1]")],
                    "b": [_line("t.py::test_y")],
                    "c": [_line("t.py::test_x[2]", outcome="failed")],
                },
                1,
                ["FAILED.*", "  t.py::test_x: run again in a, c"],
            ),
            (
                {"a": [_line(f"t.py::test_x[{n}]") for n in range(4)], "b": []},
                1,
                ["FAILED.*", "  a: 4 tests run again, more than the 3 a job may"],
            ),
            (
                {"": [_line("t.py::test_x", 2, "failed"), _line("t.py::test_x", 3)]},
                0,
                ["    attempt 2 failed in call: *", "    attempt 3 passed [[]gw0]"],
            ),
            (
                {"a": [_line("t.py::test_x"), "cut sho"], "b": [_line("t.py::test_y")]},
                0,
                ["a: tests run again: 1", "b: tests run again: 1"],
            ),
        ],
        ids=[
            "no ledger",
            "no test run again",
            "one test in one job",
            "the cases of one test in two jobs",
            "more than the budget in one job",
            "the ledger of a single job, in the folder itself",
            "a line cut short",
        ],
    )
    def test_the_script_lists_the_reruns_and_fails_when_a_rule_is_broken(
        self, tmp_path, monkeypatch, ledgers, status, said
    ) -> None:
        monkeypatch.delenv(BUDGET_ENV, raising=False)
        for job, lines in ledgers.items():
            (tmp_path / job).mkdir(exist_ok=True)
            (tmp_path / job / LEDGER).write_text(
                "".join(
                    (line if isinstance(line, str) else json.dumps(line)) + "\n"
                    for line in lines
                )
            )
        script = subprocess.run(
            [sys.executable, rerun_ledger.__file__, str(tmp_path)],
            capture_output=True,
            text=True,
        )
        assert (script.returncode, script.stderr) == (status, "")
        pytest.LineMatcher(script.stdout.splitlines()).fnmatch_lines(said)
