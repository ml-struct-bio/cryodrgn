"""The browser tests' own safety net: ``browser_problems``
(tests/dashboard/browser_support.py).

Every test that opens a page fails when the page reports something a user would call
broken. These tests check that the net catches what it should, and lets through the one
thing that looks like a failure and is none: a request cancelled because the test left
the page.
"""

import json
from types import SimpleNamespace

from tests.dashboard import browser_support
from tests.dashboard.browser_support import (
    BROWSER_REPORTS_ENV,
    HeldReplies,
    WatchedBrowser,
    note_browser_test_outcome,
    report_failed_browser_test,
)


class TestBrowserProblemsAreSeen:
    """A page that reports a problem: what ``browser_problems`` holds of it."""

    def test_a_console_error_a_script_error_and_an_error_reply(
        self, browser_page, dashboard_live_url, browser_problems
    ) -> None:
        page = browser_page
        page.goto(f"{dashboard_live_url}/", wait_until="load")
        status = page.evaluate(
            """() => {
              console.error('logged marker');
              setTimeout(function () { throw new Error('thrown marker'); }, 0);
              return fetch('/api/no_such_route').then(function (reply) {
                return reply.status;
              });
            }"""
        )
        # A timer set after the one that throws runs only once that one has.
        page.evaluate("() => new Promise(function (done) { setTimeout(done, 0); })")
        seen = {line.split(" | ")[0] for line in browser_problems.unexpected()}
        assert seen == {
            "console error: logged marker",
            "page error: thrown marker",
            f"reply: HTTP {status} GET /api/no_such_route",
        }
        browser_problems.allow(r"(logged|thrown) marker", r"GET /api/no_such_route$")
        assert browser_problems.unexpected() == []

    def test_a_request_that_gets_no_reply(
        self, browser_page, dashboard_live_url, browser_problems
    ) -> None:
        """The server stops answering: the request fails, and the page says so."""
        page = browser_page
        page.route("**/api/scatter?*", lambda route: route.abort("connectionrefused"))
        page.goto(f"{dashboard_live_url}/explorer", wait_until="load")
        page.wait_for_function(
            "() => /fetch/i.test("
            "document.getElementById('scatter-plot-status').textContent)"
        )
        seen = browser_problems.unexpected()
        failed = "request failed: net::ERR_CONNECTION_REFUSED GET /api/scatter"
        assert failed in seen, seen
        assert any("Failed to fetch" in line for line in seen), seen
        browser_problems.allow(failed, r"Failed to fetch")
        assert browser_problems.unexpected() == []

    def test_not_a_request_cancelled_by_leaving_the_page(
        self, browser_page, dashboard_live_url, browser_problems
    ) -> None:
        """Leaving the explorer while its plot is on the way cancels that request. Some
        Chromium builds still let the old page log "Failed to fetch"; that is not a
        fault of the dashboard, and no test should fail for it."""
        page = browser_page
        with HeldReplies(page, "**/api/scatter?*") as held:
            page.goto(f"{dashboard_live_url}/explorer", wait_until="load")
            held.wait_for(1)
            with page.expect_event(
                "requestfailed", lambda request: "/api/scatter" in request.url
            ):
                page.goto(f"{dashboard_live_url}/", wait_until="load")
            held.routes.clear()  # the request is gone with its page
        assert browser_problems.unexpected() == []


class _StandInBrowser:
    """What ``WatchedBrowser`` asks of a Playwright browser, without one."""

    def __init__(self) -> None:
        self.contexts: list = []
        self.closed = False

    def new_context(self, **kwargs):
        context = SimpleNamespace(on=lambda *args: None)
        self.contexts.append(context)
        return context

    def close(self) -> None:
        self.closed = True


def _test_item(*, browser: bool):
    marker = object() if browser else None
    return SimpleNamespace(
        nodeid="tests/dashboard/test_x.py::test_y",
        fixturenames=["browser_page"] if browser else ["tmp_path"],
        get_closest_marker=lambda name: marker if name == "browser" else None,
    )


def _report(when: str, outcome: str):
    return SimpleNamespace(
        when=when,
        failed=outcome == "failed",
        longreprtext="AssertionError: stand-in failure",
    )


class TestAFailedBrowserTestLeavesAFreshBrowser:
    """After a browser test fails, the next page opens in a new browser: one that hung
    must not take the rest of its module's tests with it."""

    def test_the_next_context_is_in_a_new_browser(self, monkeypatch) -> None:
        monkeypatch.setattr(browser_support, "_failed_browser_tests", 0)
        launched: list = []

        def launch():
            launched.append(_StandInBrowser())
            return launched[-1]

        watched = WatchedBrowser(launch(), launch)
        watched.new_context()
        note_browser_test_outcome(_test_item(browser=True), _report("call", "passed"))
        watched.new_context()
        assert len(launched) == 1
        note_browser_test_outcome(_test_item(browser=True), _report("setup", "failed"))
        watched.new_context()
        assert len(launched) == 2
        # The old browser keeps the context still open in it until the end of the module.
        assert not launched[0].closed
        watched.new_context()
        assert len(launched) == 2
        watched.close()
        assert launched[0].closed and launched[1].closed

    def test_an_old_browser_with_nothing_open_is_closed_at_once(
        self, monkeypatch
    ) -> None:
        monkeypatch.setattr(browser_support, "_failed_browser_tests", 0)
        launched: list = []

        def launch():
            launched.append(_StandInBrowser())
            return launched[-1]

        watched = WatchedBrowser(launch(), launch)
        note_browser_test_outcome(_test_item(browser=True), _report("call", "failed"))
        watched.new_context()
        assert len(launched) == 2 and launched[0].closed

    def test_not_after_a_failure_of_a_test_without_a_browser(self, monkeypatch) -> None:
        monkeypatch.setattr(browser_support, "_failed_browser_tests", 0)
        launched: list = []

        def launch():
            launched.append(_StandInBrowser())
            return launched[-1]

        watched = WatchedBrowser(launch(), launch)
        note_browser_test_outcome(_test_item(browser=False), _report("call", "failed"))
        note_browser_test_outcome(
            _test_item(browser=True), _report("teardown", "failed")
        )
        watched.new_context()
        assert len(launched) == 1


class TestAFailedBrowserTestsReport:
    """With ``CRYODRGN_TEST_BROWSER_REPORTS`` set, a failed browser test leaves there what
    its pages showed (CI uploads the folder)."""

    def test_screenshot_console_and_gpu_report(
        self, browser_page, dashboard_live_url, tmp_path, monkeypatch
    ) -> None:
        browser_page.goto(f"{dashboard_live_url}/", wait_until="load")
        browser_page.evaluate("() => console.log('report marker')")
        monkeypatch.setenv(BROWSER_REPORTS_ENV, str(tmp_path))
        report_failed_browser_test(_test_item(browser=True), _report("call", "passed"))
        assert list(tmp_path.iterdir()) == []
        report_failed_browser_test(_test_item(browser=True), _report("call", "failed"))
        (folder,) = tmp_path.iterdir()
        names = sorted(path.name for path in folder.iterdir())
        assert "report-error.txt" not in names, names
        assert "stand-in failure" in (folder / "failure.txt").read_text()
        assert any(name.endswith(".png") for name in names), names
        consoles = [folder / name for name in names if name.endswith("-console.txt")]
        assert any("log: report marker" in path.read_text() for path in consoles)
        gpu = json.loads((folder / "browser0-gpu.json").read_text())
        assert gpu["system"]["gpu"]["devices"], gpu
        assert any(p["type"] == "GPU" for p in gpu["processes"]["processInfo"]), gpu
