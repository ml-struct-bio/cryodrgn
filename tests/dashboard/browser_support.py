"""What the dashboard's browser tests share: the problems guard and held replies.

``BrowserProblems`` makes every test that opens a page fail when the page reports something
a user would call broken. ``HeldReplies`` lets a test decide when, and in which order, a
page's requests are answered. ``RequestActivity`` tells a test when a page's requests have
come to rest. A wait of theirs that runs out raises ``PageStuck``.

A failed test leaves a report where ``$CRYODRGN_TEST_BROWSER_REPORTS`` names a folder
(``report_failed_test``), with what the test handed over meanwhile to explain a failure
(``keep_for_the_report``).

Import this module as ``tests.dashboard.browser_support``, in ``conftest.py`` and in the test
files alike. The record of what the pages reported must exist once, and ``conftest.py``
itself is loaded twice: by pytest as ``conftest`` and by the test files as
``tests.dashboard.conftest``.
"""

import collections
import json
import os
import re
import time
from pathlib import Path

import pytest

BROWSER_FIXTURES = (
    "playwright_page",
    "playwright_isolated_browser",
    "playwright_browser",
)
JSUNIT_FIXTURES = ("dashboard_js", "dashboard_js_page")

# Logged by the tests' own browser although nothing is wrong with the dashboard. One narrow
# pattern per entry, with the reason; anything else must be allowed by the test that causes it.
BROWSER_NOISE: tuple[str, ...] = (
    # Software WebGL (SwiftShader) can lose its contexts within one or two page loads and
    # then gives none at all: Plotly's WebGL scatter is left without a scene, and selecting
    # points on it throws inside Plotly. A GPU-backed browser does not do this.
    r"page error: Cannot read properties of undefined \(reading 'apply'\)"
    r" \| at \S+ \[as selectPoints\] \(http://127\.0\.0\.1:\d+/vendor/plotly\.min\.js",
    # The VTK volume viewer's bundle, when the same browser has no WebGL context to give it.
    r"console error: no webgl context$",
)

# What the watched pages reported: kind, text, the browser context, time of arrival.
_browser_events: list[tuple[str, str, int, float]] = []
_watched_browser_contexts: list = []
# Every console message of each watched context, the last few hundred, for the report
# that ``report_failed_test`` writes.
_console_logs: dict[int, collections.deque] = {}

# Browser tests that have failed in this process. A watched browser compares it with the
# count it last saw and starts afresh when it has grown (see ``WatchedBrowser``).
_failed_browser_tests = 0

# A folder: when set, each failed test leaves there what explains it, and a browser test
# what its pages showed as well.
BROWSER_REPORTS_ENV = "CRYODRGN_TEST_BROWSER_REPORTS"

# What the running test has handed over for its report (``keep_for_the_report``), by the
# name of the file it becomes if the test fails.
_kept_for_the_report: dict[str, object] = {}

# The packages whose installed versions a report names: they draw, decode, serve and
# drive what the tests compare, and CI pins none of them but numpy and torch.
REPORTED_PACKAGES = (
    "matplotlib",
    "Pillow",
    "numpy",
    "torch",
    "plotly",
    "playwright",
    "joblib",
    "flask",
    "pytest",
    "pytest-xdist",
)

# A request the browser cancelled itself, as it does with those of a page that is left or
# closed. Kept only to explain what such a page may log about it; never reported.
_REQUEST_GIVEN_UP = "request given up"


class PageStuck(Exception):
    """The page did not come to what a wait was for: the requests a test holds or waits
    to see answered, or what a driver waits for the user to see. Not an
    ``AssertionError``: a test's own comparison is one, and a strict expected failure
    names that.
    """


def _is_dashboard_url(url: str) -> bool:
    return url.startswith(("http://127.0.0.1:", "http://localhost:"))


def watch_browser_context(context) -> None:
    """Record what the pages of ``context`` report as broken (see ``BrowserProblems``)."""
    from urllib.parse import urlsplit

    key = id(context)

    def record(kind: str, text: str) -> None:
        _browser_events.append((kind, text, key, time.monotonic()))

    def on_weberror(web_error) -> None:
        error = web_error.error
        where = [ln.strip() for ln in (error.stack or "").splitlines()[1:4]]
        record("page error", " | ".join([str(error)] + where))

    log = _console_logs[key] = collections.deque(maxlen=400)

    def on_console(msg) -> None:
        log.append(f"{time.strftime('%H:%M:%S')} {msg.type}: {msg.text}")
        # "Failed to load resource" repeats a reply or a failed request that is recorded
        # below, or belongs to another host (the web fonts), which is none of the dashboard's.
        if msg.type == "error" and not msg.text.startswith("Failed to load resource"):
            record("console error", msg.text)

    def on_response(response) -> None:
        if response.status >= 400 and _is_dashboard_url(response.url):
            path = urlsplit(response.url).path
            record("reply", f"HTTP {response.status} {response.request.method} {path}")

    def on_requestfailed(request) -> None:
        if not _is_dashboard_url(request.url):
            return
        failure = request.failure or "no reply"
        what = f"{failure} {request.method} {urlsplit(request.url).path}"
        record(
            _REQUEST_GIVEN_UP if failure == "net::ERR_ABORTED" else "request failed",
            what,
        )

    context.on("weberror", on_weberror)
    context.on("console", on_console)
    context.on("response", on_response)
    context.on("requestfailed", on_requestfailed)
    _watched_browser_contexts.append(context)


def _logged_on_leaving(index: int) -> bool:
    """Is this error a page's note that a request failed because the page was being left?

    The browser cancels the requests of a page that navigates away. Some Chromium builds
    still run that page's error handlers ("TypeError: Failed to fetch"), others do not.
    Either way it says nothing about the dashboard: the test moved on before the page
    had finished loading.
    """
    kind, text, context, when = _browser_events[index]
    if kind not in ("page error", "console error") or "Failed to fetch" not in text:
        return False
    near = _browser_events[max(0, index - 40) : index + 40]
    return any(
        k == _REQUEST_GIVEN_UP and c == context and abs(when - t) <= 1.0
        for k, _, c, t in near
    )


class WatchedBrowser:
    """A Playwright browser whose contexts are all watched for problems.

    Given ``launch``, a call that starts a new browser, it also starts afresh after a
    browser test has failed: the next context it is asked for is in a new browser. A
    browser that hangs (on CI, software WebGL's GPU process has been seen to) would
    otherwise fail every test left in the module. The old browser is closed at once
    when no context is left open in it, else when this one is closed.
    """

    def __init__(self, browser, launch=None) -> None:
        self._browser = browser
        self._launch = launch
        self._failures_seen = _failed_browser_tests
        self._retired: list = []

    def _fresh_after_a_failure(self) -> None:
        if self._launch is None or _failed_browser_tests == self._failures_seen:
            return
        self._failures_seen = _failed_browser_tests
        old, self._browser = self._browser, self._launch()
        if old.contexts:
            self._retired.append(old)
        else:
            _close_quietly(old)

    def new_context(self, *args, **kwargs):
        self._fresh_after_a_failure()
        context = self._browser.new_context(*args, **kwargs)
        watch_browser_context(context)
        return context

    def new_page(self, *args, **kwargs):
        self._fresh_after_a_failure()
        page = self._browser.new_page(*args, **kwargs)
        watch_browser_context(page.context)
        return page

    def close(self) -> None:
        for browser in self._retired:
            _close_quietly(browser)
        self._retired.clear()
        self._browser.close()

    def __getattr__(self, name: str):
        return getattr(self._browser, name)


def _close_quietly(browser) -> None:
    try:
        browser.close()
    except Exception:
        pass


def note_browser_test_outcome(item, report) -> None:
    """Count a failed browser test, so that the next page opens in a fresh browser.

    For ``pytest_runtest_makereport``, after ``fail_on_unexpected_problems``. A failure
    in set-up counts too: it is how a hung browser shows in the tests after the first.
    """
    global _failed_browser_tests

    if report.failed and report.when in ("setup", "call") and _is_a_browser_test(item):
        _failed_browser_tests += 1


def _is_a_browser_test(item) -> bool:
    return item.get_closest_marker("browser") is not None or bool(
        set(getattr(item, "fixturenames", ())) & set(BROWSER_FIXTURES)
    )


def keep_for_the_report(name: str, data) -> None:
    """Hand over what would explain a failure of the running test: bytes, text, or
    what ``json`` can write; or a function that returns one of these at once, for what
    is to be read when the test has failed and not before.

    If the test fails, ``report_failed_test`` writes it as ``evidence/<name>`` in the
    test's report folder (the name changed where no file could have it); if it passes,
    it is dropped. A later hand-over under the same name takes its place. Nothing is
    copied or written meanwhile: a test that passes pays for a reference.
    """
    _kept_for_the_report[str(name)] = data


def kept_for_the_report() -> dict:
    """What the running test has handed over so far, by name. A copy: a request the
    test makes on another thread may hand its reply over while this is looked through.
    """
    return dict(_kept_for_the_report)


def forget_what_was_kept(report) -> None:
    """Drop what a test handed over, once the last of its reports is made.

    For ``pytest_runtest_makereport``, after ``report_failed_test``.
    """
    if report.when == "teardown":
        _kept_for_the_report.clear()


def installed_versions() -> str:
    """Python, the platform, the CPUs this process may use and the installed version of
    each of ``REPORTED_PACKAGES``, a line each. A package that is not installed, or
    whose version cannot be read, says so on its line.
    """
    import platform
    import sys
    from importlib import metadata

    if hasattr(os, "sched_getaffinity"):
        cpus = len(os.sched_getaffinity(0))
    else:
        cpus = os.cpu_count()

    lines = [
        f"python {' '.join(sys.version.split())} ({sys.executable})",
        f"platform {platform.platform()}",
        f"cpus {cpus}",
    ]
    for name in REPORTED_PACKAGES:
        try:
            version = metadata.version(name)
        except metadata.PackageNotFoundError:
            version = "not installed"
        except Exception as exc:
            version = f"unknown ({type(exc).__name__}: {exc})"
        lines.append(f"{name} {version}")

    return "\n".join(lines) + "\n"


def report_failed_test(item, report) -> None:
    """Leave in ``$CRYODRGN_TEST_BROWSER_REPORTS`` what explains a failed test.

    For ``pytest_runtest_makereport``. One folder per failure: the failure itself, the
    stacks of this process's threads, the versions installed (``installed_versions``)
    and what the test handed over (``keep_for_the_report``); of a browser test also a
    screenshot and the console messages of every page still open and each browser's GPU
    report (its renderer, feature status and processes, from Chromium's ``SystemInfo``).
    Every step is bounded in time and none can change the test's outcome.
    """
    root = os.environ.get(BROWSER_REPORTS_ENV)
    if not root or not report.failed:
        return
    worker = os.environ.get("PYTEST_XDIST_WORKER", "main")
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", item.nodeid)[-150:]
    # A test that is run again (``CRYODRGN_TEST_RERUNS``) may fail twice within a second:
    # pytest-rerunfailures counts its attempts, and each that failed keeps its folder.
    attempt = getattr(item, "execution_count", 1)
    when = report.when if attempt < 2 else f"{report.when}-attempt{attempt}"
    folder = Path(root) / f"{worker}-{time.strftime('%H%M%S')}-{when}-{name}"
    try:
        folder.mkdir(parents=True, exist_ok=True)
        _write_report(folder, item, report)
    except Exception as exc:  # a report must never break the run
        try:
            (folder / "report-error.txt").write_text(f"{type(exc).__name__}: {exc}\n")
        except Exception:
            pass


def _write_what_was_kept(folder: Path) -> None:
    """Each thing the test handed over, in a file of its name. One that cannot be
    written leaves the reason in its place, and the others are written all the same.
    A file is there whole or not at all: it is written aside and then renamed, so
    that one cut short by the end of the run is not taken for what the test saw.
    """
    for name, data in kept_for_the_report().items():
        # A name that a file can have, whatever was handed over: one that cannot be
        # written would cost the report all that is written after it. Without the
        # dots at its ends it is not the folder itself or the one above, nor a hidden
        # file, which an upload of the reports may leave out.
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)[-100:].strip(".") or "unnamed"
        path = folder / name
        aside = path.with_name(path.name + ".part")
        try:
            folder.mkdir(exist_ok=True)
            if callable(data):
                data = data()
            if isinstance(data, (bytes, bytearray)):
                aside.write_bytes(data)
            elif isinstance(data, str):
                aside.write_text(data)
            else:
                aside.write_text(json.dumps(data, indent=1, default=repr) + "\n")
            os.replace(aside, path)
        except Exception as exc:
            why = f"{type(exc).__name__}: {exc}\n"
            path.with_name(path.name + "-error.txt").write_text(why)


def _write_report(folder: Path, item, report) -> None:
    import faulthandler

    (folder / "failure.txt").write_text(
        f"{item.nodeid}\n{report.when}\n\n{report.longreprtext}\n"
    )
    with open(folder / "threads.txt", "w") as out:
        faulthandler.dump_traceback(out, all_threads=True)
    (folder / "versions.txt").write_text(installed_versions())
    _write_what_was_kept(folder / "evidence")
    if not _is_a_browser_test(item):
        return

    browsers: list = []
    for n, context in enumerate(list(_watched_browser_contexts)):
        try:
            pages = list(context.pages)
            browser = context.browser
        except Exception:
            continue
        if not pages:  # closed, as are those of the tests before
            continue
        if browser is not None and browser not in browsers:
            browsers.append(browser)
        lines = list(_console_logs.get(id(context), ()))
        (folder / f"context{n}-console.txt").write_text("\n".join(lines) + "\n")
        for m, page in enumerate(pages):
            where = f"context{n}-page{m}"
            try:
                (folder / f"{where}-url.txt").write_text(page.url + "\n")
                page.screenshot(path=str(folder / f"{where}.png"), timeout=10_000)
            except Exception as exc:
                (folder / f"{where}-error.txt").write_text(
                    f"{type(exc).__name__}: {exc}\n"
                )
    for n, browser in enumerate(browsers):
        try:
            session = browser.new_browser_cdp_session()
            info = {
                "browser": browser.version,
                "system": session.send("SystemInfo.getInfo"),
                "processes": session.send("SystemInfo.getProcessInfo"),
            }
            session.detach()
        except Exception as exc:
            info = {"error": f"{type(exc).__name__}: {exc}"}
        (folder / f"browser{n}-gpu.json").write_text(json.dumps(info, indent=1))


def _flush_browser_events() -> None:
    """Let Playwright deliver the events its pages have already sent.

    The sync API hands events over while a call is in progress: one cheap call per open
    page brings in everything that happened up to now.
    """
    for context in list(_watched_browser_contexts):
        try:
            pages = context.pages
        except Exception:
            _watched_browser_contexts.remove(context)
            continue
        for page in pages:
            try:
                page.evaluate("0")
            except Exception:
                pass


class BrowserProblems:
    """Page errors, console errors and failed dashboard requests seen during one test.

    Every test that uses a browser fixture fails if any of these is left at its end: an
    uncaught script error, a ``console.error`` message, a reply of the dashboard with
    status 400 or above, or a request to it that got no reply. A test that causes one on
    purpose says so::

        def test_a_failed_request_shows_its_message(playwright_page, browser_problems):
            browser_problems.allow(r"HTTP 500 GET /api/volume_viewer/analyze_volumes")

    Patterns are regular expressions searched in lines such as ``page error: ...``,
    ``console error: ...``, ``reply: HTTP 404 GET /api/x`` and
    ``request failed: net::ERR_CONNECTION_REFUSED GET /api/x``. Three things do not
    count: other hosts (the web fonts), the entries of ``BROWSER_NOISE``, and what a page
    logs about requests the browser cancelled because the test left the page.
    """

    def __init__(self) -> None:
        self._start = len(_browser_events)
        self._allowed: list[re.Pattern] = [re.compile(p) for p in BROWSER_NOISE]

    def allow(self, *patterns: str) -> None:
        self._allowed.extend(re.compile(p) for p in patterns)

    def seen(self) -> list[str]:
        _flush_browser_events()
        return [
            f"{kind}: {text}"
            for i, (kind, text, _, _) in enumerate(_browser_events)
            if i >= self._start
            and kind != _REQUEST_GIVEN_UP
            and not _logged_on_leaving(i)
        ]

    def unexpected(self) -> list[str]:
        return [
            line
            for line in self.seen()
            if not any(p.search(line) for p in self._allowed)
        ]


def mark_browser_tests(items) -> None:
    """Mark every test by the browser fixture it takes: ``-m browser`` selects those that
    drive a dashboard page, ``-m jsunit`` those that run script modules in a blank page.

    For ``pytest_collection_modifyitems``.
    """
    for item in items:
        names = set(getattr(item, "fixturenames", ()))
        if names & set(JSUNIT_FIXTURES) and not names & {
            "playwright_page",
            "playwright_isolated_browser",
        }:
            if not item.get_closest_marker("jsunit"):
                item.add_marker(pytest.mark.jsunit)
        elif names & set(BROWSER_FIXTURES) and not item.get_closest_marker("browser"):
            item.add_marker(pytest.mark.browser)


def fail_on_unexpected_problems(item, report) -> None:
    """Fail a passing browser test whose pages reported problems it did not allow.

    For ``pytest_runtest_makereport``; ``item._browser_problems`` is set by the
    ``browser_problems`` fixture.
    """
    problems = getattr(item, "_browser_problems", None)
    if report.when != "call" or not report.passed or problems is None:
        return
    names = set(getattr(item, "fixturenames", ()))
    if not names & set(BROWSER_FIXTURES + JSUNIT_FIXTURES):
        return
    left = problems.unexpected()
    if left:
        shown = "\n  ".join(left[:25])
        more = f"\n  ... and {len(left) - 25} more" if len(left) > 25 else ""
        report.outcome = "failed"
        report.longrepr = (
            "The test passed, but its pages reported problems it did not expect:\n  "
            f"{shown}{more}\n"
            "If the test causes them on purpose, name them: browser_problems.allow(r'...')."
        )


class RequestActivity:
    """The dashboard requests of a page that are in flight, and when that last changed.

    For waiting until a page has received whatever it asked for, where a test would
    otherwise sleep for a fixed time and hope::

        requests = RequestActivity(page)      # before the page starts loading
        ...                                   # act on the page
        requests.wait_until_quiet()           # nothing in flight, nothing new for 0.5 s

    A request held by ``HeldReplies`` is in flight until it is released.
    """

    def __init__(self, page, contains: str = "/api/") -> None:
        self.page = page
        self.contains = contains
        self.in_flight: set = set()
        self.last_change = time.monotonic()
        page.on("request", self._started)
        page.on("requestfinished", self._ended)
        page.on("requestfailed", self._ended)

    def _started(self, request) -> None:
        if self.contains in request.url:
            self.in_flight.add(request)
            self.last_change = time.monotonic()

    def _ended(self, request) -> None:
        if request in self.in_flight:
            self.in_flight.discard(request)
            self.last_change = time.monotonic()

    def wait_until_quiet(
        self, quiet_ms: int = 500, *, timeout_ms: int = 30_000
    ) -> None:
        """Wait until no request has been in flight, or started, for ``quiet_ms``."""
        deadline = time.monotonic() + timeout_ms / 1000
        while time.monotonic() < deadline:
            quiet_for = (time.monotonic() - self.last_change) * 1000
            if not self.in_flight and quiet_for >= quiet_ms:
                return
            self.page.wait_for_timeout(50)
        urls = sorted(request.url for request in self.in_flight)
        raise PageStuck(
            f"the page's requests did not come to rest in {timeout_ms} ms; "
            f"in flight: {urls}"
        )


class HeldReplies:
    """Requests of a page that wait until the test lets them through.

    For tests of what a page does when replies arrive late, in another order than they
    were asked for, or not at all::

        with HeldReplies(page, "**/api/scatter?*", lambda r: "color=labels" in r.url) as held:
            page.select_option("#sc", "labels")
            held.wait_for(1)
            page.select_option("#sc", "znorm")   # passes: only the labels request is held
            ...
            held.release()                         # now the late reply arrives

    ``when`` picks the requests to hold (default: all that match ``url``); the others pass.
    ``answer`` replaces the server's reply for released requests (a function of the route
    that fulfils it), for tests that stub slow renders.
    """

    def __init__(self, page, url: str, when=None, *, answer=None) -> None:
        self.page = page
        self.url = url
        self.when = when or (lambda request: True)
        self.answer = answer
        self.routes: list = []
        self.requests: list = []
        self._holding = True
        page.route(url, self._on_route)

    def _on_route(self, route) -> None:
        if self._holding and self.when(route.request):
            self.routes.append(route)
            self.requests.append(route.request)
        else:
            self._pass(route)

    def _pass(self, route) -> None:
        try:
            if self.answer is not None and self.answer(route):
                return
            route.continue_()
        except Exception:
            pass  # the page gave the request up (aborted, or it navigated away)

    def wait_for(self, count: int, *, timeout_ms: int = 30_000) -> None:
        """Wait until ``count`` requests are held."""
        deadline = time.monotonic() + timeout_ms / 1000
        while len(self.requests) < count and time.monotonic() < deadline:
            self.page.wait_for_timeout(25)

        if len(self.requests) < count:
            raise PageStuck(
                f"{len(self.requests)} of {count} expected requests to {self.url} were "
                f"made in {timeout_ms} ms"
            )

    def release(self, *indices: int, settle_ms: int = 0) -> None:
        """Let held requests through, in the given order (default: all, oldest first)."""
        order = list(indices) if indices else list(range(len(self.routes)))
        for i in order:
            route = self.routes[i]
            if route is not None:
                self.routes[i] = None
                self._pass(route)
                if settle_ms:
                    self.page.wait_for_timeout(settle_ms)

    def fail(self, index: int, *, status: int = 500) -> None:
        """Answer a held request with an error instead of the server's reply."""
        route, self.routes[index] = self.routes[index], None
        try:
            route.fulfill(
                status=status,
                content_type="application/json",
                body='{"error": "simulated failure"}',
            )
        except Exception:
            pass

    def release_changed(self, index: int, change) -> None:
        """Let a held request through and answer it with the server's reply, its JSON
        changed by ``change`` (a function that changes it in place): a reply that says
        something else than the server's would have said by then.
        """
        route, self.routes[index] = self.routes[index], None
        response = route.fetch()
        body = response.json()
        change(body)
        route.fulfill(response=response, body=json.dumps(body))

    def stop(self) -> None:
        """Stop holding: release what is held and let later requests pass."""
        self._holding = False
        self.release()
        try:
            self.page.unroute(self.url, self._on_route)
        except Exception:
            pass

    def __enter__(self) -> "HeldReplies":
        return self

    def __exit__(self, *exc) -> None:
        self.stop()
