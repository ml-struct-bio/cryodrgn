"""The browser tests' own safety net: ``browser_problems``
(tests/dashboard/browser_support.py).

Every test that opens a page fails when the page reports something a user would call
broken. These tests check that the net catches what it should, and lets through the one
thing that looks like a failure and is none: a request cancelled because the test left
the page.
"""

from tests.dashboard.browser_support import HeldReplies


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
