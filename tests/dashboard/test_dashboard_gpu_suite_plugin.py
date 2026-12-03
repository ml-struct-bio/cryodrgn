"""The GPU suite's plugin, which ``gpu_suite.py`` loads with ``-p`` in its pytest and in
the workers of pytest-xdist: the tests each tier runs, what stops a run of the suite,
and the report of a run. The suite itself runs only by hand on a machine with GPUs; its
plugin imports no torch, so CI runs it here, on test files of its own (``pytester``).
"""

import json
import os
import re
import time
from types import SimpleNamespace

import pytest

from tests.dashboard.gpu_suite_plugin import (
    OTHER_FILES_ENV,
    TIER_ENV,
    TIERS,
    Report,
    projected,
)

pytest_plugins = ["pytester"]

PLUGIN = "tests.dashboard.gpu_suite_plugin"

# Tests put in their tiers by their own marks, by the marks of their parameters (which
# win over the function's), and by the table of the other files' tests (``TABLE``: the
# entry of a class, and of a parameter of one of its tests, which wins).
TIERED = """
import pytest


@pytest.mark.gpu_tier("fast")
def test_fast():
    pass


@pytest.mark.gpu_tier("long")
def test_long():
    pass


@pytest.mark.gpu_tier("long")
@pytest.mark.parametrize(
    "gpus",
    [
        pytest.param(1, marks=pytest.mark.gpu_tier("fast")),
        pytest.param(2, marks=pytest.mark.gpu_tier("normal")),
    ],
)
def test_counts(gpus):
    pass


class TestOfAnotherFile:
    def test_one(self):
        pass

    @pytest.mark.parametrize("n", [1, 2])
    def test_two(self, n):
        pass
"""
TABLE = {
    "test_tiered.py::TestOfAnotherFile": "long",
    "test_tiered.py::TestOfAnotherFile::test_two[1]": "normal",
}
RUN_IN = {
    "fast": ["test_counts[1]", "test_fast"],
    "normal": [
        "TestOfAnotherFile::test_two[1]",
        "test_counts[1]",
        "test_counts[2]",
        "test_fast",
    ],
    "long": [
        "TestOfAnotherFile::test_one",
        "TestOfAnotherFile::test_two[1]",
        "TestOfAnotherFile::test_two[2]",
        "test_counts[1]",
        "test_counts[2]",
        "test_fast",
        "test_long",
    ],
}

# A test in no tier, and an entry of the table that names no test (a test renamed).
UNTIERED = """
import pytest


@pytest.mark.gpu_tier("fast")
def test_in_a_tier():
    pass


def test_in_none():
    pass
"""


@pytest.fixture
def suite(pytester, monkeypatch: pytest.MonkeyPatch):
    """Run pytest in ``pytester``'s folder as the GPU suite runs it, in a tier and with
    a table of the other files' tests: ``suite(tier, table, *pytest_args)``.
    """

    def run(tier: str, table: dict, *args):
        monkeypatch.setenv(TIER_ENV, tier)
        monkeypatch.setenv(OTHER_FILES_ENV, json.dumps(table))

        return pytester.runpytest("-p", PLUGIN, "-rA", *args)

    return run


def passed(result) -> list:
    """The tests that passed in a run (``-rA``), by their node ids in their file."""
    prefix = "PASSED test_tiered.py::"

    return sorted(
        line[len(prefix) :] for line in result.outlines if line.startswith(prefix)
    )


class TestATierOfTheSuite:
    """The maintainer runs the GPU suite in a tier (``gpu_suite.py --fast``,
    ``--normal`` or ``--long``), in one pytest process or in pytest-xdist's workers.
    """

    @pytest.mark.parametrize(
        "tier, workers",
        [*((tier, []) for tier in TIERS), ("normal", ["-n", "2"])],
        ids=[*TIERS, "normal with two workers"],
    )
    def test_runs_its_tests_and_those_of_the_smaller_tiers(
        self, pytester, suite, tier, workers
    ):
        pytester.makepyfile(test_tiered=TIERED)
        result = suite(tier, TABLE, *workers)
        assert (result.ret, passed(result)) == (0, RUN_IN[tier])

    @pytest.mark.parametrize("workers", [[], ["-n", "2"]], ids=["one", "two workers"])
    def test_a_test_in_no_tier_or_an_entry_that_names_none_stops_it_at_once(
        self, pytester, suite, workers
    ):
        pytester.makepyfile(test_untiered=UNTIERED)
        result = suite("long", {"test_untiered.py::test_renamed": "fast"}, *workers)
        said = "\n".join(result.outlines + result.errlines)
        assert {
            "status": result.ret,
            "named": [
                name in said
                for name in ("test_untiered.py::test_in_none", "test_renamed")
            ],
            "ran": "PASSED" in said,
        } == {
            "status": pytest.ExitCode.USAGE_ERROR,
            "named": [True, True],
            "ran": False,
        }

    def test_outside_the_suite_every_test_runs(self, pytester, monkeypatch):
        """CI never loads the plugin; whoever does without the suite's script, and so
        without its tier, runs every test, in a tier or not.
        """
        pytester.makepyfile(test_tiered=TIERED, test_untiered=UNTIERED)
        monkeypatch.delenv(TIER_ENV, raising=False)
        result = pytester.runpytest("-p", PLUGIN)
        result.assert_outcomes(passed=len(RUN_IN["long"]) + 2)


def phase(nodeid: str, when: str, seconds: float, tier: str, at: float):
    """A report of one phase of a test, as pytest gives it to the report of a run."""
    return SimpleNamespace(
        nodeid=nodeid,
        when=when,
        duration=seconds,
        start=at,
        stop=at + seconds,
        user_properties=[("GPU suite: tier", tier)],
    )


class TestTheReportOfARun:
    """After the tests, the script prints how long the run took against its tier's time
    and keeps the report beside the fixture runs.
    """

    def test_a_run_is_compared_with_the_last_run_of_its_tier(self, tmp_path, capsys):
        """--fast, --long, then --fast again on one host, with as many GPUs and workers:
        the second --fast says what changed since the first, not since --long.
        """
        header = {"host": "della-rse", "versions": {"torch": "2.15.0"}}
        said = []
        for tier in ("fast", "long", "fast"):
            report = Report(
                header, str(tmp_path), tier=tier, gpus=2, workers=1, started=time.time()
            )
            at = time.time()
            report.pytest_runtest_logreport(phase("t.py::t", "call", 1.0, tier, at))
            report.close()
            said.append(capsys.readouterr().out.splitlines())
        kept = sorted(os.listdir(tmp_path))
        first_fast = [name for name in kept if "-fast-" in name][0]
        assert {
            "kept": [name.split("-n1-")[1].split("-")[0] for name in kept],
            "compared with": [
                [line for line in lines if line.startswith("since ")] for lines in said
            ],
            "last line": [
                re.fullmatch(
                    r"GPU suite tier: --(\w+) \d+ s of (\d+) s", lines[-1]
                ).groups()
                for lines in said
            ],
        } == {
            "kept": ["fast", "fast", "long"],
            "compared with": [[], [], [f"since {first_fast}:"]],
            "last line": [("fast", "60"), ("long", "600"), ("fast", "60")],
        }

    def test_a_long_run_projects_the_smaller_tiers_with_each_modules_set_up_once(
        self,
    ):
        """The first test of a module of the long run carries the module's set-up and
        its last the teardown: they count in a tier that runs others of the module.
        """
        phases = {
            "a.py::fast": {"setup": 5.0, "call": 1.0, "teardown": 0.0},
            "a.py::normal": {"setup": 0.1, "call": 2.0, "teardown": 0.0},
            "b.py::long": {"setup": 4.0, "call": 30.0, "teardown": 0.0},
            "b.py::normal": {"setup": 0.1, "call": 1.0, "teardown": 0.0},
            "b.py::long_too": {"setup": 0.1, "call": 9.0, "teardown": 2.0},
        }
        tiers = {
            "a.py::fast": "fast",
            "a.py::normal": "normal",
            "b.py::long": "long",
            "b.py::normal": "normal",
            "b.py::long_too": "long",
        }
        guess = projected(phases, tiers, fixed=10.0, gap=0.5)
        assert guess == pytest.approx(
            {
                "fast": 10.0 + 6.0 + 0.5,
                "normal": 10.0 + 6.0 + 2.1 + 1.1 + 3 * 0.5 + 4.0 + 2.0,
                "long": 10.0 + 6.0 + 2.1 + 34.0 + 1.1 + 11.1 + 5 * 0.5,
            }
        )
