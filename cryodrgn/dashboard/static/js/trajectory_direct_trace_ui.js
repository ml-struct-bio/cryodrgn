/**
 * Direct-trace / nearest UI state for the trajectory creator.
 *
 * The pure helpers that keep Trajectory controls, path length, and volume chrome
 * aligned after path mutations. Page templates supply hooks for Session / slider
 * sync. It keeps nothing per point: which points owe their volumes again, and which
 * were moved off the samples their ids name, is TrajectoryVolumeState's
 * (``markStale``, ``markDetached``), kept with the points' ids.
 *
 * Hierarchy (with existing classes):
 *   DirectTracePath     — latent polyline geometry + endpoint catalog ids
 *   TrajectoryVolumeState / Session — decode/render + traj_xy / path_t identity
 *   DirectTraceUiState  — control ↔ path ↔ volume-chrome consistency
 */
(function (global) {
  "use strict";

  // (trajectory_volume_state.js loads first; looked up at call time.)
  function finiteInt(v, fallback) {
    return global.CryoTrajectoryVolumeStateUtils.finiteInt(v, fallback);
  }

  /** The number of places of the path's editable line, 0 for fewer than two. */
  function editableLength(ctx) {
    return (ctx.editableTrajXY && ctx.editableTrajXY.length >= 2)
      ? ctx.editableTrajXY.length
      : 0;
  }

  /**
   * The page's hook ``name`` called with ``arg``, where there is one: its value, or
   * undefined where it has none or it failed (which is logged).
   */
  function callHook(hooks, name, arg) {
    if (typeof hooks[name] !== "function") return undefined;
    try {
      return hooks[name](arg);
    } catch (err) {
      console.error("[cryodrgn] direct trace UI: " + name + " hook failed", err);
      return undefined;
    }
  }

  /**
   * @param {object} [opts]
   * @param {object} [opts.hooks] Page callbacks (syncVolumeChrome, …).
   */
  function DirectTraceUiState(opts) {
    opts = opts || {};
    this.hooks = opts.hooks || {};
  }

  /* ── Path ↔ controls alignment ─────────────────────────────────────── */

  /**
   * Resolve the authoritative live path length for direct-trace UI.
   * @param {object} ctx
   * @param {Array|null} ctx.editableTrajXY
   * @param {number} [ctx.controlNPoints]
   * @param {number} [ctx.latentCount]
   * @param {number} [ctx.displayCount]
   */
  DirectTraceUiState.prototype.resolvePathLength = function (ctx) {
    ctx = ctx || {};
    return Math.max(
      2,
      editableLength(ctx),
      finiteInt(ctx.controlNPoints, 0),
      finiteInt(ctx.latentCount, 0),
      finiteInt(ctx.displayCount, 0)
    );
  };

  /**
   * Whether volume display length disagrees with the live path.
   */
  DirectTraceUiState.prototype.pathDisplayLengthMismatch = function (pathN, displayN) {
    pathN = finiteInt(pathN, 0);
    displayN = finiteInt(displayN, 0);
    return pathN >= 2 && displayN >= 1 && pathN !== displayN;
  };

  /**
   * Align Trajectory-controls nPoints to the live editable path when the path
   * owns length (e.g. after double-click insert).
   *
   * Only bumps the control upward. Shrinking must come from Trajectory-controls
   * (nPoints); pulling the control down here raced applyResampled and left the
   * volume slider on the old tick count.
   *
   * @returns {{ pathN: number, controlUpdated: boolean }}
   */
  DirectTraceUiState.prototype.alignControlsToLivePath = function (ctx) {
    ctx = ctx || {};
    var pathN = this.resolvePathLength(ctx);
    var controlN = finiteInt(ctx.controlNPoints, 0);
    var controlUpdated = false;
    var editableN = editableLength(ctx);
    // Path-owned growth (insert): push the control up to match.
    if (editableN >= 2 && editableN > controlN && typeof ctx.setControlNPoints === "function") {
      ctx.setControlNPoints(editableN);
      controlUpdated = true;
      pathN = editableN;
    } else if (controlN >= 2 && controlN >= editableN) {
      // Control-owned length (nPoints change): path follows the control.
      pathN = Math.max(pathN, controlN);
    }
    return { pathN: pathN, controlUpdated: controlUpdated };
  };

  /**
   * Decide whether →direct should rebuild at live editable length vs control.
   */
  DirectTraceUiState.prototype.rebuildPointCountForDirectMode = function (ctx) {
    ctx = ctx || {};
    var controlN = Math.max(2, finiteInt(ctx.controlNPoints, 0));

    return Math.max(controlN, editableLength(ctx));
  };

  /**
   * Orchestrate UI sync after a direct-trace path mutation.
   * Hooks (all optional):
   *   alignControls(ctx) → { pathN, controlUpdated }
   *   ensureEndpointIds()
   *   syncVolumeChrome(opts)
   *   syncTickLabels()
   *   updateDebtLabels()
   *   syncOverlay()
   *   syncPendingOverlay()
   */
  DirectTraceUiState.prototype.afterPathMutation = function (opts) {
    opts = opts || {};
    var hooks = this.hooks || {};
    var align = { pathN: Math.max(0, finiteInt(opts.pathN, 0)), controlUpdated: false };
    // nPoints / control-owned mutations pass alignControls: false so we never
    // rewrite Trajectory-controls from a stale editable polyline.
    if (opts.alignControls !== false) align = callHook(hooks, "alignControls", opts) || align;
    if (opts.ensureEndpointIds !== false) callHook(hooks, "ensureEndpointIds");
    callHook(hooks, "syncVolumeChrome", {
      forceExpand: opts.forceExpand !== false,
      pathN: align.pathN || opts.pathN
    });
    if (opts.syncTicks !== false) callHook(hooks, "syncTickLabels");
    callHook(hooks, "updateDebtLabels");
    if (opts.redraw !== false) callHook(hooks, "syncOverlay");
    callHook(hooks, "syncPendingOverlay");

    return align;
  };

  global.CryoDirectTraceUiState = DirectTraceUiState;
})(typeof window !== "undefined" ? window : this);
