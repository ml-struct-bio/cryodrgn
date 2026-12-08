/**
 * Work a page has scheduled and not yet finished: a callback waiting for an animation
 * frame or a timer, or a chain of them, that will change what the page shows.
 *
 * Requests and Plotly calls already in flight are seen from outside the page; work only
 * scheduled is not, and a page that looks at rest in between then changes. Each piece
 * of such work holds the page here until it has run; ``count()`` is 0 when nothing is
 * owed. The tests' drivers wait for that, rather than for a quiet time long enough
 * (they hope) for whatever was scheduled.
 *
 * Not for what never ends or only marks a window: an animation playing, the time in
 * which two clicks make a double click, a message cleared after a few seconds.
 */
(function(global) {
  "use strict";

  var total = 0;
  var byReason = {};

  /** Hold the page for ``reason``; returns the release (later calls do nothing). */
  function hold(reason) {
    reason = String(reason || "work");
    total++;
    byReason[reason] = (byReason[reason] || 0) + 1;
    var released = false;

    return function release() {
      if (released) return;
      released = true;
      total--;
      if (--byReason[reason] <= 0) delete byReason[reason];
    };
  }

  /**
   * ``requestAnimationFrame`` that holds the page until ``fn`` has run (or is
   * cancelled), and until the promise it returns, if any, settles. With ``n``, after
   * that many frames. Returns ``{cancel}``.
   */
  function frame(fn, reason, n) {
    reason = reason || "frame";
    var release = hold(reason);
    var left = Math.max(1, n | 0);
    var cancelled = false;
    var id = 0;
    function step() {
      if (cancelled) return;
      if (--left > 0) {
        id = global.requestAnimationFrame(step);
        return;
      }
      var out;
      try {
        if (typeof fn === "function") out = fn();
      } finally {
        if (out && typeof out.then === "function") until(out, reason);
        release();
      }
    }
    id = global.requestAnimationFrame(step);

    return {
      cancel: function() {
        cancelled = true;
        global.cancelAnimationFrame(id);
        release();
      }
    };
  }

  /**
   * ``setTimeout`` (same order of arguments) that holds the page until ``fn`` has run
   * or the timer is cancelled. Returns ``{cancel}``. A ``fn`` that starts more work it
   * does not hold itself can return a promise of it: the page is held until it settles.
   */
  function later(fn, ms, reason) {
    reason = reason || "timer";
    var release = hold(reason);
    var id = global.setTimeout(function() {
      var out;
      try {
        if (typeof fn === "function") out = fn();
      } finally {
        if (out && typeof out.then === "function") until(out, reason);
        release();
      }
    }, ms);

    return {
      cancel: function() {
        global.clearTimeout(id);
        release();
      }
    };
  }

  /** Hold the page until ``promise`` settles; returns it. */
  function until(promise, reason) {
    var release = hold(reason);
    Promise.resolve(promise).then(release, release);

    return promise;
  }

  /**
   * Scattergl may keep the old paint after a restyle until the drag mode is nudged:
   * two frames later, set it off and back. The markers drawn over the plot follow
   * that relayout, so the page is held from now until it is done.
   */
  function scatterglPaintFlush(gd, opts) {
    opts = opts || {};
    if (!gd || !gd.data || !gd.data[0] || gd.data[0].type !== "scattergl") {
      return Promise.resolve();
    }
    var fallback = opts.dragmode || "pan";
    var reason = opts.reason || "scatter paint";

    return until(new Promise(function(resolve) {
      frame(function() {
        var dm = gd.layout && gd.layout.dragmode != null ? gd.layout.dragmode : fallback;
        var Plotly = global.Plotly;
        var p;
        try {
          p = Plotly.relayout(gd, { dragmode: false });
          p = Promise.resolve(p).then(function() {
            return Plotly.relayout(gd, { dragmode: dm });
          });
        } catch (e) {
          try {
            Plotly.relayout(gd, { dragmode: "pan" });
            p = Plotly.relayout(gd, { dragmode: dm });
          } catch (e2) { /* ignore */ }
        }
        Promise.resolve(p).then(resolve, resolve);
      }, reason, 2);
    }), reason);
  }

  global.CryoPagePending = {
    hold: hold,
    frame: frame,
    later: later,
    until: until,
    scatterglPaintFlush: scatterglPaintFlush,
    count: function() { return total; },
    reasons: function() { return Object.keys(byReason).sort(); }
  };
})(typeof window !== "undefined" ? window : this);
