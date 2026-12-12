"""The browser tests' own safety net: ``browser_problems``
(tests/dashboard/browser_support.py).

Every test that opens a page fails when the page reports something a user would call
broken. These tests check that the net catches what it should, and lets through the one
thing that looks like a failure and is none: a request cancelled because the test left
the page. They also check what a failed test leaves behind for whoever reads its
failure: its report.
"""

import json
import shutil
import subprocess
from types import SimpleNamespace

import pytest

from tests.dashboard import browser_support
from tests.dashboard.browser_support import (
    BROWSER_REPORTS_ENV,
    HeldReplies,
    WatchedBrowser,
    forget_what_was_kept,
    installed_versions,
    keep_for_the_report,
    kept_for_the_report,
    note_browser_test_outcome,
    report_failed_test,
)
from tests.dashboard.stand_ins import (
    FakeChimeraX,
    read_render_frames,
    write_fake_chimerax,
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


class TestAFailedTestsReport:
    """With ``CRYODRGN_TEST_BROWSER_REPORTS`` set, a failed test leaves there what
    explains it, and a browser test what its pages showed as well (CI uploads the
    folder)."""

    def test_screenshot_console_and_gpu_report(
        self, browser_page, dashboard_live_url, tmp_path, monkeypatch
    ) -> None:
        browser_page.goto(f"{dashboard_live_url}/", wait_until="load")
        browser_page.evaluate("() => console.log('report marker')")
        monkeypatch.setenv(BROWSER_REPORTS_ENV, str(tmp_path))
        report_failed_test(_test_item(browser=True), _report("call", "passed"))
        assert list(tmp_path.iterdir()) == []
        report_failed_test(_test_item(browser=True), _report("call", "failed"))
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

    def test_without_a_browser_the_failure_the_threads_and_the_versions(
        self, tmp_path, monkeypatch
    ) -> None:
        """A test that opens no page can fail as unexplained as one that does: it
        leaves a folder too, without the pages."""
        monkeypatch.setenv(BROWSER_REPORTS_ENV, str(tmp_path))
        monkeypatch.setattr(browser_support, "_kept_for_the_report", {})
        report_failed_test(_test_item(browser=False), _report("call", "passed"))
        assert list(tmp_path.iterdir()) == []
        report_failed_test(_test_item(browser=False), _report("call", "failed"))
        (folder,) = tmp_path.iterdir()
        names = sorted(path.name for path in folder.iterdir())
        assert names == ["failure.txt", "threads.txt", "versions.txt"]
        assert "stand-in failure" in (folder / "failure.txt").read_text()
        assert "Current thread" in (folder / "threads.txt").read_text()
        assert (folder / "versions.txt").read_text() == installed_versions()

    def test_what_the_test_handed_over_if_it_fails_and_nothing_of_it_afterwards(
        self, tmp_path, monkeypatch
    ) -> None:
        """Bytes, text and what ``json`` can write, each in a file of its name (of a
        name that no file can have, what a file can), and what a function says once the
        test has failed. What cannot be written leaves the reason, and the rest is
        written all the same."""
        monkeypatch.setenv(BROWSER_REPORTS_ENV, str(tmp_path))
        monkeypatch.setattr(browser_support, "_kept_for_the_report", {})
        starts = [{"saved": 4}]
        keep_for_the_report("a/" * 200 + "long.txt", "named by its end")
        keep_for_the_report(404, "named by a number")
        keep_for_the_report("..", "named as the folder above")
        keep_for_the_report("render-001.gif", b"GIF89a, read first")
        keep_for_the_report("render-001.gif", b"GIF89a, read again")
        keep_for_the_report("what the page said.txt", "Finished animating")
        keep_for_the_report("../no json.json", {("a", "tuple"): "as a key"})
        keep_for_the_report("last-reply.json", {"status": 200, "image": b"GIF89a"})
        so_far = kept_for_the_report()
        keep_for_the_report("starts.json", lambda: starts)
        # What a request on another thread hands over meanwhile is not in a listing.
        assert "starts.json" not in so_far
        item = _test_item(browser=False)
        report_failed_test(item, _report("setup", "passed"))
        forget_what_was_kept(_report("setup", "passed"))
        assert list(tmp_path.iterdir()) == []

        starts.append({"saved": 0})
        report_failed_test(item, _report("call", "failed"))
        forget_what_was_kept(_report("call", "failed"))
        (folder,) = tmp_path.iterdir()
        # No name costs the report what is written after it, or lands outside.
        assert sorted(path.name for path in folder.iterdir()) == [
            "evidence",
            "failure.txt",
            "threads.txt",
            "versions.txt",
        ]
        written = {path.name: path.read_text() for path in folder.glob("evidence/*")}
        assert written.pop("_no_json.json-error.txt").startswith("TypeError: ")
        assert written == {
            "a_" * 46 + "long.txt": "named by its end",
            "404": "named by a number",
            "unnamed": "named as the folder above",
            "render-001.gif": "GIF89a, read again",
            "what_the_page_said.txt": "Finished animating",
            "last-reply.json": '{\n "status": 200,\n "image": "b\'GIF89a\'"\n}\n',
            "starts.json": '[\n {\n  "saved": 4\n },\n {\n  "saved": 0\n }\n]\n',
        }
        assert len(kept_for_the_report()) == 8

        # The last report of a test is that of its teardown.
        forget_what_was_kept(_report("teardown", "passed"))
        assert kept_for_the_report() == {}

    def test_what_its_fake_chimerax_was_started_for_by_the_time_it_failed(
        self, tmp_path, monkeypatch
    ) -> None:
        """The starts of a fake ChimeraX whose starts the test forgot or read, or one
        of whose pictures it read: as they are once it has failed, and as last read if
        the fake has gone with its block by then."""
        monkeypatch.setattr(browser_support, "_kept_for_the_report", {})
        fake = FakeChimeraX(write_fake_chimerax(str(tmp_path / "fake"), 4))

        def reported(root: str) -> list:
            monkeypatch.setenv(BROWSER_REPORTS_ENV, str(tmp_path / root))
            report_failed_test(_test_item(browser=False), _report("call", "failed"))
            (written,) = tmp_path.glob(f"{root}/*/evidence/chimerax-starts-fake.json")
            return json.loads(written.read_text())

        fake.forget()
        assert reported("forgotten") == []
        once = [fake.path, "--offscreen", "--exit", "--cmd", "close"]
        subprocess.run(once, timeout=60)
        (start,) = reported("started since")
        assert (start["commands"], start["status"]) == (["close"], 0)

        forget_what_was_kept(_report("teardown", "passed"))
        monkeypatch.setenv("CHIMERAX_PATH", fake.path)
        with pytest.raises(OSError):
            read_render_frames(b"no image at all")
        assert reported("a picture read") == [start]

        assert fake.launches() == [start]
        shutil.rmtree(tmp_path / "fake")
        assert reported("gone since") == [start]

    def test_the_versions_name_a_package_that_is_not_installed_as_such(
        self, monkeypatch
    ) -> None:
        packages = ("pytest", "no-such-package-of-the-dashboards")
        monkeypatch.setattr(browser_support, "REPORTED_PACKAGES", packages)
        lines = installed_versions().splitlines()
        assert [line.split()[0] for line in lines[:3]] == ["python", "platform", "cpus"]
        assert lines[3:] == [
            f"pytest {pytest.__version__}",
            "no-such-package-of-the-dashboards not installed",
        ]

    def test_a_later_attempt_that_fails_keeps_a_folder_of_its_own(
        self, tmp_path, monkeypatch
    ) -> None:
        """Of a test that is run again (``CRYODRGN_TEST_RERUNS``): two attempts may fail
        within a second, and the first is the one a rerun would otherwise hide.
        """
        monkeypatch.setenv(BROWSER_REPORTS_ENV, str(tmp_path))
        first, second = _test_item(browser=True), _test_item(browser=True)
        second.execution_count = 2
        for item in (first, second):
            report_failed_test(item, _report("call", "failed"))
        folders = [path.name for path in tmp_path.iterdir()]
        assert sorted("-call-attempt2-" in name for name in folders) == [False, True]
