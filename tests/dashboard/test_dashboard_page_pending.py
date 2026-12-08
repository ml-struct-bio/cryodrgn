"""``cryo_page_pending.js``: the work a page has scheduled and not yet done.

The tests' drivers wait for its count to be 0 before they read a page, rather than for
a quiet time long enough (they hoped) for what was scheduled. Each helper holds the page
from the moment the work is scheduled until it has run, been cancelled or settled.
Loaded into a blank page: no dashboard server, no trained fixture.
"""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.dashboard

_FRAMES_JS = """(n) => new Promise(function (done) {
  (function next(k) { if (!k) done(); else requestAnimationFrame(function () { next(k - 1); }); })(n);
})"""


@pytest.fixture
def pending(dashboard_js):
    dashboard_js.load("cryo_page_pending.js")

    return dashboard_js


def owed(pending) -> dict:
    return pending.evaluate(
        "() => ({count: CryoPagePending.count(), reasons: CryoPagePending.reasons()})"
    )


def frames(pending, n: int) -> None:
    pending.evaluate(_FRAMES_JS, n)


def test_a_hold_counts_by_reason_until_released_once(pending):
    pending.evaluate(
        """() => {
          window.a = CryoPagePending.hold("redraw");
          window.b = CryoPagePending.hold("redraw");
          window.c = CryoPagePending.hold("camera restore");
        }"""
    )
    assert owed(pending) == {"count": 3, "reasons": ["camera restore", "redraw"]}

    pending.evaluate("() => { a(); a(); c(); }")
    assert owed(pending) == {"count": 1, "reasons": ["redraw"]}

    pending.evaluate("() => b()")
    assert owed(pending) == {"count": 0, "reasons": []}


def test_a_frame_holds_until_its_callback_has_run(pending):
    pending.evaluate(
        """() => {
          window.ran = 0;
          CryoPagePending.frame(function () { ran++; }, "markers", 2);
        }"""
    )
    assert owed(pending) == {"count": 1, "reasons": ["markers"]}
    assert pending.evaluate("() => ran") == 0

    frames(pending, 3)
    assert pending.evaluate("() => ran") == 1
    assert owed(pending)["count"] == 0


def test_a_timer_holds_until_it_runs_or_is_cancelled(pending):
    pending.evaluate(
        """() => {
          window.ran = [];
          window.kept = CryoPagePending.later(function () { ran.push("kept"); }, 30, "debounce");
          window.dropped = CryoPagePending.later(function () { ran.push("dropped"); }, 30, "debounce");
        }"""
    )
    assert owed(pending) == {"count": 2, "reasons": ["debounce"]}

    pending.evaluate("() => { dropped.cancel(); dropped.cancel(); }")
    assert owed(pending)["count"] == 1

    pending.evaluate("() => new Promise(function (done) { setTimeout(done, 80); })")
    assert pending.evaluate("() => ran") == ["kept"]
    assert owed(pending)["count"] == 0


@pytest.mark.parametrize("helper", ["frame", "later"])
def test_work_started_by_a_callback_is_held_until_its_promise_settles(pending, helper):
    """A debounced selection that then waits for the plot's restyle chain, say."""
    schedule = {
        "frame": "CryoPagePending.frame(start, 'selection')",
        "later": "CryoPagePending.later(start, 0, 'selection')",
    }[helper]
    pending.evaluate(
        f"""() => {{
          window.start = function () {{
            return new Promise(function (resolve) {{ window.finish = resolve; }});
          }};
          {schedule};
        }}"""
    )
    pending.evaluate(
        "() => new Promise(function (done) { (function wait() {"
        " if (window.finish) done(); else setTimeout(wait, 5); })(); })"
    )
    assert owed(pending) == {"count": 1, "reasons": ["selection"]}

    pending.evaluate("() => { finish(); return Promise.resolve(); }")
    assert owed(pending)["count"] == 0


@pytest.mark.parametrize("ends", ["resolve", "reject"])
def test_until_holds_while_a_promise_is_unsettled(pending, ends):
    pending.evaluate(
        """() => {
          window.p = new Promise(function (resolve, reject) {
            window.settle = {resolve: resolve, reject: reject};
          });
          CryoPagePending.until(p, "reply").catch(function () {});
        }"""
    )
    assert owed(pending)["count"] == 1

    pending.evaluate(
        f"() => {{ settle.{ends}(); return p.then(null, function () {{}}); }}"
    )
    assert owed(pending)["count"] == 0


def test_a_scattergl_paint_flush_holds_until_the_drag_mode_is_back(pending):
    """Two frames later, the drag mode off and back: the page is owed until then."""
    pending.define(
        """
        window.calls = [];
        window.Plotly = {
          relayout: function (gd, update) {
            calls.push(update.dragmode);
            gd.layout.dragmode = update.dragmode;
            return new Promise(function (resolve) { setTimeout(resolve, 10); });
          }
        };
        window.gd = {data: [{type: "scattergl"}], layout: {dragmode: "lasso"}};
        """
    )
    pending.evaluate(
        "() => { window.flushed = CryoPagePending.scatterglPaintFlush(gd); }"
    )
    assert owed(pending)["count"] >= 1
    assert pending.evaluate("() => calls") == []

    pending.evaluate("() => flushed")
    assert pending.evaluate("() => calls") == [False, "lasso"]
    assert owed(pending)["count"] == 0


def test_a_plot_not_drawn_by_webgl_needs_no_paint_flush(pending):
    pending.define("window.svgPlot = {data: [{type: 'scatter'}], layout: {}};")
    pending.evaluate("() => CryoPagePending.scatterglPaintFlush(svgPlot)")
    assert owed(pending)["count"] == 0
