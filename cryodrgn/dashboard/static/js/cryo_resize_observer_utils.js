/**
 * Small shared utilities for ResizeObserver usage in the dashboard.
 *
 * Exposes `window.CryoResizeObserverUtils`:
 * - `create(callback)` -> ResizeObserver | null
 * - `observeResize(targets, callback)` -> ResizeObserver | null
 * - `observeMany(ro, targets)` -> observes elements into an existing observer
 * - `observePageShift(callback)` -> calls back when the page's content may have moved
 */
(function (global) {
  "use strict";

  function asArray(targets) {
    if (!targets) return [];
    if (Array.isArray(targets)) return targets;
    if (typeof targets.length === "number") {
      return Array.prototype.slice.call(targets);
    }
    return [targets];
  }

  function create(callback) {
    if (!global || typeof global.ResizeObserver === "undefined") return null;
    if (typeof callback !== "function") return null;
    return new global.ResizeObserver(function (entries, observer) {
      callback(entries, observer);
    });
  }

  function observeMany(ro, targets) {
    if (!ro || typeof ro.observe !== "function") return;
    var arr = asArray(targets);
    for (var i = 0; i < arr.length; i++) {
      var t = arr[i];
      if (!t || t.nodeType !== 1) continue; // only Elements
      try {
        ro.observe(t);
      } catch (e) {
        // Ignore non-observable elements.
      }
    }
  }

  function observeResize(targets, callback) {
    var ro = create(callback);
    if (!ro) return null;
    observeMany(ro, targets);
    return ro;
  }

  /**
   * Call `callback` when what a page shows may have moved although nothing the page
   * watches changed size: the header above it changed height, or web fonts finished
   * loading and text re-wrapped. For a position a script copies from one element to
   * another, which the browser does not keep in step by itself.
   */
  function observePageShift(callback) {
    if (typeof callback !== "function") return;
    var doc = global.document;
    // One cue for the caller, whichever of the two it was: no observer entries, no event.
    function shifted() {
      callback();
    }
    observeResize(doc.querySelector("header.nav"), shifted);
    if (doc.fonts && typeof doc.fonts.addEventListener === "function") {
      doc.fonts.addEventListener("loadingdone", shifted);
    }
  }

  global.CryoResizeObserverUtils = {
    create: create,
    observeMany: observeMany,
    observeResize: observeResize,
    observePageShift: observePageShift,
  };
})(typeof window !== "undefined" ? window : this);
