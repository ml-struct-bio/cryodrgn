"""The GPU suite's plugin: ``gpu_suite.py`` loads it with ``-p``, so that the workers of
pytest-xdist load it too (they are not given the plugins passed to ``pytest.main``). It
imports no torch: CI tests it (``test_dashboard_gpu_suite_plugin.py``).

- Tiers: a run of the suite (``--fast``, ``--normal`` or ``--long``) runs the tests of
  its tier and of the smaller ones. A test of the suite's own files is put in its tier
  by the mark ``gpu_tier`` (a parameter's own mark wins over its function's), a test of
  another file by the suite's table ``OTHER_FILES``, which the script passes on in
  ``OTHER_FILES_ENV``. A test in no tier stops the run, before any test runs.
- The watchdog: a test that runs for longer than ``LIMIT_S`` ends the run, with every
  thread's traceback: pytest-timeout is not installed, and a decode or a ChimeraX that
  never ends would hold the suite for good (a test once waited 3.5 days).
- The report of a run (``Report``): what its tests recorded, how long each phase of each
  took, and the run's time against its tier's, kept as JSON and compared with the last
  run of the same tier on the same host, GPUs and workers. Times never fail a run.
- A test marked ``whole_gpu`` fills a GPU with a process of its own: with pytest-xdist
  it runs alone, while each other test holds the GPUs shared, so that no other test
  meets a full GPU.
"""

import datetime
import faulthandler
import json
import os
import time
from contextlib import contextmanager

import pytest

TIERS = ("fast", "normal", "long")

# The time of each tier (s): the wall time of the script with one pytest worker, the
# machine's GPUs (della-rse's two H100s) and the fixture run kept from an earlier run.
TIER_SECONDS = {"fast": 60, "normal": 180, "long": 600}

# Set by the script for its pytest and the workers: the tier of the run, and the tiers
# of the other files' tests (JSON of node id or prefix to tier). Unset, all tests run.
TIER_ENV = "CRYODRGN_GPU_SUITE_TIER"
OTHER_FILES_ENV = "CRYODRGN_GPU_SUITE_OTHER_FILES"

MARK = "gpu_tier"
STOPPED = "The GPU suite's tiers stop the run:"

# What a test's report carries to the report of the run (from its worker, with xdist).
TIER_PROPERTY = "GPU suite: tier"
WAITED_PROPERTY = "GPU suite: waited for the fixture run (s)"

# The tests' trained run, whose fixture waits for a build of it under way.
FIXTURE_RUN = "dashboard_workdir"

# Far beyond any test of the suite (its longest, a journey, takes about a minute).
LIMIT_S = 900

_TIER = pytest.StashKey[str]()

# The process's stderr, taken before pytest captures it (the plugin is imported first):
# the watchdog's tracebacks go there, as what pytest captured is lost when it ends the
# process.
try:
    _STDERR = os.dup(2)
except OSError:
    _STDERR = None


def tier_asked(argv: list) -> tuple:
    """The tier the arguments ask for (``--fast``, ``--normal`` or ``--long``; normal
    without one) and the arguments without them: ValueError for two different ones.
    """
    asked = [tier for tier in TIERS if f"--{tier}" in argv]

    if len(asked) > 1:
        given = " and ".join(f"--{tier}" for tier in asked)
        raise ValueError(f"The GPU suite runs one tier at a time: {given} were given.")

    flags = {f"--{tier}" for tier in TIERS}

    return (asked or ["normal"])[0], [arg for arg in argv if arg not in flags]


def names(entry: str, nodeid: str) -> bool:
    """Whether an entry of a table of tiers names a test: it is the test's node id, or a
    part of it up to a ``::`` or a ``[`` (its file, class, function or parameters).
    """
    return nodeid == entry or nodeid.startswith((f"{entry}::", f"{entry}["))


def tier_in_table(nodeid: str, table: dict) -> str | None:
    """The tier ``table`` gives a test: that of the longest entry that names it."""
    named = [entry for entry in table if names(entry, nodeid)]

    return table[max(named, key=len)] if named else None


def to_collect(table: dict) -> list:
    """The entries of ``table`` that pytest is to collect: those that no other entry
    names (an entry that a shorter one names only gives a few of its tests a tier).
    """
    return [
        entry
        for entry in table
        if not any(other != entry and names(other, entry) for other in table)
    ]


def tier_of(item, table: dict) -> str | None:
    """A collected test's tier: the ``gpu_tier`` mark of its parameters, else its
    closest one (its own, its class's or its module's), else ``table``'s.
    """
    callspec = getattr(item, "callspec", None)
    own = [mark for mark in getattr(callspec, "marks", ()) if mark.name == MARK]
    mark = own[-1] if own else item.get_closest_marker(MARK)

    if mark is None:
        return tier_in_table(item.nodeid, table)

    return mark.args[0] if mark.args else None


def pytest_configure(config) -> None:
    config.addinivalue_line(
        "markers",
        f"{MARK}(tier): the smallest tier of the GPU suite that runs the test "
        "(fast, normal or long)",
    )
    config.addinivalue_line(
        "markers", "whole_gpu: fills a GPU; runs alone among pytest-xdist's workers"
    )


@contextmanager
def _the_gpus_held(item):
    """The GPUs held for ``item``: alone for a test marked ``whole_gpu``, else shared
    with the tests of the other workers. A test waiting to be alone holds a gate that
    keeps later tests from taking them shared meanwhile. Without pytest-xdist, or
    outside the suite, there is nothing to share them with.
    """
    outdir = os.environ.get("CRYODRGN_DASHBOARD_TEST_OUTDIR")

    if not (outdir and os.environ.get("PYTEST_XDIST_WORKER")):
        yield

        return

    import fcntl  # the suite runs on Linux; CI imports this plugin anywhere

    lock = f"{os.path.normpath(outdir)}.gpus.lock"
    alone = item.get_closest_marker("whole_gpu") is not None
    with open(lock + ".gate", "a") as gate, open(lock, "a") as held:
        fcntl.flock(gate, fcntl.LOCK_EX)
        try:
            fcntl.flock(held, fcntl.LOCK_EX if alone else fcntl.LOCK_SH)
        finally:
            fcntl.flock(gate, fcntl.LOCK_UN)

        try:
            yield
        finally:
            fcntl.flock(held, fcntl.LOCK_UN)


@pytest.hookimpl(tryfirst=True)
def pytest_collection_modifyitems(session, config, items) -> None:
    """In a run of the suite, the tests of larger tiers are deselected. A test in no
    tier, or an entry of the table that names no test, stops the run: before ``-k`` and
    ``-m`` narrow it, so that every run finds them.
    """
    chosen = os.environ.get(TIER_ENV)

    if not chosen:
        return

    table = json.loads(os.environ.get(OTHER_FILES_ENV) or "{}")
    for item in items:
        item.stash[_TIER] = tier_of(item, table)
    untiered = [item.nodeid for item in items if item.stash[_TIER] not in TIERS]
    unused = [e for e in table if not any(names(e, item.nodeid) for item in items)]

    if untiered or unused:
        problems = [STOPPED]

        if untiered:
            problems += ["  tests in no tier (fast, normal or long):"]
            problems += [f"    {nodeid}" for nodeid in untiered]

        if unused:
            problems += ["  entries of OTHER_FILES that name no test:"]
            problems += [f"    {entry}" for entry in unused]

        _stop(config, items, "\n".join(problems))

        return

    wanted = TIERS[: TIERS.index(chosen) + 1]
    left = [item for item in items if item.stash[_TIER] not in wanted]

    if left:
        config.hook.pytest_deselected(items=left)
        items[:] = [item for item in items if item.stash[_TIER] in wanted]


def _stop(config, items: list, message: str) -> None:
    """Stop the run before its tests, saying why: a usage error. A worker of
    pytest-xdist cannot stop it so (the controller takes that for a crash): it fails
    its collection, which the controller shows, and runs nothing.
    """
    if not hasattr(config, "workerinput"):
        raise pytest.UsageError(message)

    config.hook.pytest_collectreport(
        report=pytest.CollectReport("", "failed", message, [])
    )
    config.hook.pytest_deselected(items=list(items))
    items[:] = []


@pytest.hookimpl(trylast=True)
def pytest_sessionfinish(session) -> None:
    """A test in no tier that the workers of pytest-xdist found (or an entry of the
    table that names none): a usage error, as without them.
    """
    reporter = session.config.pluginmanager.get_plugin("terminalreporter")
    errors = reporter.stats.get("error", []) if reporter else []

    if any(str(getattr(e, "longrepr", "")).startswith(STOPPED) for e in errors):
        session.exitstatus = pytest.ExitCode.USAGE_ERROR


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_protocol(item, nextitem):
    tier = item.stash.get(_TIER, None)

    if tier:
        item.user_properties.append((TIER_PROPERTY, tier))

    if _STDERR is not None:
        faulthandler.dump_traceback_later(LIMIT_S, exit=True, file=_STDERR)

    try:
        with _the_gpus_held(item):
            yield
    finally:
        faulthandler.cancel_dump_traceback_later()


@pytest.hookimpl(wrapper=True)
def pytest_fixture_setup(fixturedef, request):
    """How long the trained run's fixture took, which waits for a build of the run
    under way: the report leaves that wait out of the run's time.
    """
    if fixturedef.argname != FIXTURE_RUN:
        return (yield)

    started = time.monotonic()
    try:
        return (yield)
    finally:
        request._pyfuncitem.user_properties.append(
            (WAITED_PROPERTY, round(time.monotonic() - started, 2))
        )


class Report:
    """What the tests of a run record (``record_property``; pytest-xdist brings it from
    its workers), and how long each phase of each took: ``pytest_terminal_summary``
    prints the recorded values, and ``close()``, once pytest is done, the run's time
    against its tier's. It keeps all of it as JSON in ``folder`` and says what changed
    since the last run of the same tier on this host, on as many GPUs and workers.
    """

    def __init__(self, header, folder, *, tier, gpus, workers, started) -> None:
        self.header, self.folder, self.tier = header, folder, tier
        self.gpus, self.workers, self.started = gpus, workers, started
        self.recorded, self.phases, self.tiers = {}, {}, {}
        self.waited, self.first, self.last = 0.0, None, None

    def pytest_runtest_logreport(self, report) -> None:
        phases = self.phases.setdefault(report.nodeid, {})
        phases[report.when] = phases.get(report.when, 0.0) + float(report.duration)

        if getattr(report, "start", 0) and getattr(report, "stop", 0):
            self.first = min(self.first or report.start, report.start)
            self.last = max(self.last or report.stop, report.stop)

        properties = dict(report.user_properties)
        self.tiers[report.nodeid] = properties.pop(TIER_PROPERTY, None)
        self.waited = max(self.waited, properties.pop(WAITED_PROPERTY, 0.0))

        if report.when == "call":
            self.recorded.update(properties)

    def pytest_terminal_summary(self, terminalreporter) -> None:
        if not self.recorded:
            return

        terminalreporter.section("the GPU suite's report")
        for name, value in self.recorded.items():
            terminalreporter.write_line(f"{name}: {value}")

    def close(self, *, built=None, waited_after=0.0, apart=()) -> dict:
        """Print the run's time against its tier's, keep the report and say what
        changed since the last one: ``built`` is how long a build of the fixture run
        took in this run (None when it was kept), ``waited_after`` how long the script
        waited for it after the tests, and the tests whose node ids start with one of
        ``apart`` are timed apart. Neither they nor the waits for the build count.
        """
        now = time.time()
        took = now - self.started
        tests = (self.last - self.first) if self.first else 0.0
        startup = (self.first - self.started) if self.first else took
        set_apart = sum(
            sum(phases.values())
            for nodeid, phases in self.phases.items()
            if nodeid.startswith(tuple(apart))
        )
        times = {
            "took": took,
            "counted": took - self.waited - waited_after - set_apart,
            "start-up": startup,
            "tests": tests,
            "after the tests": took - startup - tests,
            "fixture build": built,
            "waited for the build": self.waited + waited_after,
            "tests set apart": set_apart,
        }
        record = {
            "header": self.header,
            "tier": self.tier,
            "GPUs": self.gpus,
            "workers": self.workers,
            "times": {k: v if v is None else round(v, 2) for k, v in times.items()},
            "recorded": self.recorded,
            "tiers": self.tiers,
            "phases": {
                nodeid: {when: round(s, 2) for when, s in phases.items()}
                for nodeid, phases in self.phases.items()
            },
            "seconds": {k: round(sum(v.values()), 2) for k, v in self.phases.items()},
        }
        print("\n".join(self._tier_lines(times) + self._keep(record)))
        print(
            f"GPU suite tier: --{self.tier} {times['counted']:.0f} s of "
            f"{TIER_SECONDS[self.tier]} s"
        )

        return record

    def _tier_lines(self, times: dict) -> list:
        counted, budget = times["counted"], TIER_SECONDS[self.tier]
        workers = f" (this run: {self.workers} workers)" if self.workers > 1 else ""
        lines = [
            "the GPU suite's tier",
            f"  --{self.tier}: {budget} s with one worker and the fixture run kept"
            + workers,
            f"  took {times['took']:.0f} s: start-up {times['start-up']:.0f} s, tests "
            f"{times['tests']:.0f} s, after them {times['after the tests']:.0f} s",
        ]

        if times["fixture build"] is not None:
            built, waited = times["fixture build"], times["waited for the build"]
            lines.append(
                f"  the fixture run was built in {built:.1f} s, and the suite waited "
                f"{waited:.1f} s for it (not counted)"
            )

        if times["tests set apart"]:
            lines.append(
                "  the tests of the runs given with --run took "
                f"{times['tests set apart']:.0f} s (not counted)"
            )

        if counted > budget:
            over = counted - budget
            lines.append(
                f"  WARNING: {counted:.0f} s counted, over the tier's {budget} s by "
                f"{over:.0f} s ({100 * over / budget:.0f} %); times never fail a run"
            )
        else:
            lines.append(f"  {counted:.0f} s counted: within the tier's {budget} s")

        lines.append("  the slowest tests (s: set-up, call, teardown)")
        slowest = sorted(self.phases.items(), key=lambda kv: -sum(kv[1].values()))
        for nodeid, phases in slowest[:5]:
            parts = ", ".join(
                f"{phases.get(when, 0.0):.1f}" for when in ("setup", "call", "teardown")
            )
            lines.append(f"    {sum(phases.values()):5.1f}  {nodeid} ({parts})")
        smaller = TIERS[: TIERS.index(self.tier)]

        if smaller and self.workers == 1 and self.phases:
            fixed = times["start-up"] + times["after the tests"]
            gaps = times["tests"] - sum(sum(p.values()) for p in self.phases.values())
            guess = projected(self.phases, self.tiers, fixed, gaps / len(self.phases))
            lines.append(
                "  projected from this run: "
                + ", ".join(
                    f"--{tier} {guess[tier]:.0f} s of {TIER_SECONDS[tier]}"
                    for tier in smaller
                )
            )

        return lines

    def _keep(self, record: dict) -> list:
        """Keep the report in ``folder``: the lines that say where, and what changed
        since the last report of the same tier on this host, GPUs and workers.
        """
        stem = f"{self.header['host']}-gpus{self.gpus}-n{self.workers}-{self.tier}-"
        os.makedirs(self.folder, exist_ok=True)
        earlier = sorted(n for n in os.listdir(self.folder) if n.startswith(stem))
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S-%f")
        path = os.path.join(self.folder, f"{stem}{stamp}.json")
        with open(path, "w") as fh:
            json.dump(record, fh, indent=1, default=str)
        lines = [f"kept in {path}"]

        if not earlier:
            return lines

        with open(os.path.join(self.folder, earlier[-1])) as fh:
            last = json.load(fh)
        now = json.loads(json.dumps(record, default=str))
        lines.append(f"since {earlier[-1]}:")

        return lines + [f"  {n}: {was} -> {is_}" for n, was, is_ in changes(last, now)]


def changes(last: dict, now: dict) -> list:
    """What differs between two reports: versions first, then the rest of the header,
    the recorded values and the times.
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
    counted = [r.get("times", {}).get("counted") for r in (last, now)]
    out.append(("seconds in all tests", *totals))
    out.append(("seconds counted", *counted))

    return out


def projected(phases: dict, tiers: dict, fixed: float, gap: float) -> dict:
    """What each tier would take, from the phases of a run of a larger one with one
    worker (in the order they ran): ``fixed`` (the run's start-up and end), and for each
    of its tests its phases and ``gap`` (pytest's time between two tests). A module's
    first test of the run carries its set-up and its last its teardown: when they are
    of a larger tier, the tier's own tests of the module would carry them.
    """
    modules = {}
    for nodeid in phases:
        modules.setdefault(nodeid.split("::")[0], []).append(nodeid)
    out = {}
    for tier in TIERS:
        inside = {n for n in phases if tiers.get(n) in TIERS[: TIERS.index(tier) + 1]}
        total = fixed + sum(sum(phases[n].values()) + gap for n in inside)
        for ids in modules.values():
            if not inside & set(ids):
                continue

            if ids[0] not in inside:
                total += phases[ids[0]].get("setup", 0.0)

            if ids[-1] not in inside:
                total += phases[ids[-1]].get("teardown", 0.0)
        out[tier] = total

    return out
