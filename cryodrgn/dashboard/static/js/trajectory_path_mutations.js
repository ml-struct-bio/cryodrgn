/**
 * Path mutation command objects for the trajectory creator.
 *
 * Each command changes the TrajectoryPath; the volume slider's slots are its points
 * (TrajectorySession._followPath), so none of them lays slots. Only Clear takes what the
 * volume state holds away with the path. TrajectorySession.dispatch runs them uniformly
 * so Reverse / visit-order / add-points share one post-mutation chrome path.
 */
(function (global) {
  "use strict";

  function cloneRows(rows) {
    return (rows || []).map(Number).filter(function (r) { return Number.isFinite(r); });
  }

  function PathMutation(name) {
    this.name = String(name || "mutation");
  }

  PathMutation.prototype.apply = function (/* session */) {
    return { ok: false, reason: "unimplemented" };
  };

  function ReverseMutation() {
    PathMutation.call(this, "reverse");
  }
  ReverseMutation.prototype = Object.create(PathMutation.prototype);
  ReverseMutation.prototype.constructor = ReverseMutation;
  ReverseMutation.prototype.apply = function (session) {
    var path = session.path();
    if (!path) return { ok: false, reason: "no-path" };
    var n = path.sampleCount();
    if (n < 2 && !(path.getSelectedVolumeIds && path.getSelectedVolumeIds().length >= 2)) {
      var rows = path.getAnchorRows();
      if (!(rows && rows.length >= 2)) return { ok: false, reason: "too-short" };
    }
    // The points turn, and each slot with its point.
    path.reverse();
    return { ok: true, mutation: this.name };
  };

  function VisitOrderMutation(order, orderedRows) {
    PathMutation.call(this, "visit-order");
    this.order = String(order || "preserve");
    this.orderedRows = cloneRows(orderedRows);
  }
  VisitOrderMutation.prototype = Object.create(PathMutation.prototype);
  VisitOrderMutation.prototype.constructor = VisitOrderMutation;
  VisitOrderMutation.prototype.apply = function (session) {
    var path = session.path();
    if (!path) return { ok: false, reason: "no-path" };
    var rows = this.orderedRows;
    if (rows.length < 2) {
      return { ok: true, mutation: this.name, order: this.order, noop: true };
    }
    // The selection follows the points (``choiceViews``). Do not rebuildFromSelection
    // here: that helper historically emitted catalog volumes then Other indices,
    // undoing an interleaved Exact / Inexact tour over PC1 + random waypoints.
    path.setAnchorsFromOrderedRows(rows);
    if (typeof session.hooks.setVisitOrderMode === "function") {
      session.hooks.setVisitOrderMode(this.order);
    }
    return { ok: true, mutation: this.name, order: this.order };
  };

  function AppendPlotRowsMutation(plotRows) {
    PathMutation.call(this, "append-plot-rows");
    this.plotRows = cloneRows(plotRows);
  }
  AppendPlotRowsMutation.prototype = Object.create(PathMutation.prototype);
  AppendPlotRowsMutation.prototype.constructor = AppendPlotRowsMutation;
  AppendPlotRowsMutation.prototype.apply = function (session) {
    var path = session.path();
    if (!path) return { ok: false, reason: "no-path" };
    if (!this.plotRows.length) return { ok: false, reason: "empty" };
    var hasAppendHook = typeof session.hooks.appendPlotRows === "function";
    if (hasAppendHook) {
      var ok = session.hooks.appendPlotRows(this.plotRows);
      if (!ok) return { ok: false, reason: "append-failed" };
    } else if (path.kind === "waypoint" && typeof path.addParticleRow === "function") {
      for (var i = 0; i < this.plotRows.length; i++) {
        path.addParticleRow(this.plotRows[i], { activate: true });
      }
    }
    // On the direct tab each goes where a double click on it puts it
    // (DirectTracePath.putParticleRowsOn).
    if (path.kind === "direct" && hasAppendHook
        && typeof path.putParticleRowsOn === "function") {
      var directAppend = path.putParticleRowsOn(this.plotRows);
      if (directAppend && directAppend.ok) {
        /* geometry extended in place */
      } else if (directAppend && directAppend.useRebuild) {
        if (typeof path.rebuildFromSelection === "function") {
          path.rebuildFromSelection({ force: true });
        }
      } else if (directAppend && !directAppend.useRebuild) {
        return { ok: false, reason: directAppend.reason || "append-failed" };
      }
    } else if (typeof path.rebuildFromSelection === "function"
        && path.kind === "waypoint") {
      path.rebuildFromSelection({ force: true });
    }
    // Particles put on the path are an edit like any other: laid in Original order,
    // then visited in the order chosen before (it was always Original order after).
    if (typeof session.hooks.keepVisitOrderAfterEdit === "function") {
      session.hooks.keepVisitOrderAfterEdit();
    }
    return { ok: true, mutation: this.name, added: this.plotRows.length };
  };

  function RebuildFromSelectionMutation(opts) {
    PathMutation.call(this, "rebuild-from-selection");
    this.opts = opts || {};
  }
  RebuildFromSelectionMutation.prototype = Object.create(PathMutation.prototype);
  RebuildFromSelectionMutation.prototype.constructor = RebuildFromSelectionMutation;
  RebuildFromSelectionMutation.prototype.apply = function (session) {
    var path = session.path();
    if (!path || typeof path.rebuildFromSelection !== "function") {
      return { ok: false, reason: "no-path" };
    }
    var result = path.rebuildFromSelection(this.opts);
    return Object.assign({ ok: true, mutation: this.name }, result || {});
  };

  /** The path goes. ``opts.keepDecoded``: its decode stays (see the volume state). */
  function ClearPathMutation(opts) {
    PathMutation.call(this, "clear");
    this.keepDecoded = !!(opts && opts.keepDecoded);
  }
  ClearPathMutation.prototype = Object.create(PathMutation.prototype);
  ClearPathMutation.prototype.constructor = ClearPathMutation;
  ClearPathMutation.prototype.apply = function (session) {
    var path = session.path();
    var volumes = session.volumes();
    if (path && typeof path.clearGeometry === "function") path.clearGeometry();
    if (volumes) volumes.clear({ keepDecoded: this.keepDecoded });
    return { ok: true, mutation: this.name };
  };

  global.CryoTrajectoryPathMutations = {
    PathMutation: PathMutation,
    ReverseMutation: ReverseMutation,
    VisitOrderMutation: VisitOrderMutation,
    AppendPlotRowsMutation: AppendPlotRowsMutation,
    RebuildFromSelectionMutation: RebuildFromSelectionMutation,
    ClearPathMutation: ClearPathMutation,
    reverse: function () { return new ReverseMutation(); },
    visitOrder: function (order, rows) { return new VisitOrderMutation(order, rows); },
    appendPlotRows: function (rows) { return new AppendPlotRowsMutation(rows); },
    rebuildFromSelection: function (opts) { return new RebuildFromSelectionMutation(opts); },
    clear: function (opts) { return new ClearPathMutation(opts); }
  };
})(typeof window !== "undefined" ? window : this);
