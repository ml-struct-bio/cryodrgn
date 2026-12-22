/**
 * TrajectorySession — facade owning path, volume state, and volume pipeline.
 *
 * Page controls should dispatch PathMutation commands through this object so
 * geometry and per-slot decode/render status stay aligned.
 *
 * Decode/Render button debts (by construction, not post-hoc clamps):
 *   - ``renderDebtCount()`` === inactive volume-slider ticks. A display hook
 *     wins, so the button cannot disagree with the slider.
 *   - With no hook, both counts come from VolumeState for ``volumeBackend()``
 *     (ChimeraX unless the page names another viewer).
 *   - ``decodeDebtIndices()`` ⊆ those inactive ticks, so
 *     ``decodeDebtCount() ≤ renderDebtCount()``.
 * Prefer ``decodeRenderDebts()`` for the button label — one joint read.
 *
 * ChimeraX view/iso for an in-flight render batch is frozen via
 * ``chimeraxViewSnapshot()`` / Display ``beginChimeraxViewBatch`` so every
 * frame in the batch shares one rotation.
 */
(function (global) {
  "use strict";

  function TrajectorySession(opts) {
    opts = opts || {};
    this.hooks = opts.hooks || {};
    // The path's state (CryoTrajectoryPath.newState): the page's own when it brings
    // one.
    this._pathState = opts.store || global.CryoTrajectoryPath.newState();
    this._pathHooks = opts.pathHooks || {};
    this._volumes = opts.volumes
      || (global.CryoTrajectoryVolumeState ? new global.CryoTrajectoryVolumeState() : null);
    this._pipeline = opts.pipeline
      || (global.CryoTrajectoryVolumePipeline
        ? new global.CryoTrajectoryVolumePipeline({
            volumes: this._volumes,
            hooks: opts.pipelineHooks || {}
          })
        : null);
    if (this._pipeline && this._volumes) this._pipeline.setVolumeState(this._volumes);
    // The volume slider's slots are the path's points.
    if (this._volumes) this._followPath();
    this._visitOrder = "preserve";
    this._listeners = [];
    if (this._volumes && typeof this._volumes.onChange === "function") {
      var self = this;
      this._volumes.onChange(function (state, reason) {
        self._emit("volumes", { reason: reason, state: state });
        if (typeof self.hooks.onVolumesChanged === "function") {
          self.hooks.onVolumesChanged(state, reason);
        }
      });
    }
  }

  TrajectorySession.prototype.on = function (fn) {
    if (typeof fn === "function") this._listeners.push(fn);
    return this;
  };

  TrajectorySession.prototype._emit = function (type, detail) {
    for (var i = 0; i < this._listeners.length; i++) {
      try {
        this._listeners[i](type, detail || {});
      } catch (err) {
        console.error("[cryodrgn] trajectory session: " + type + " listener failed", err);
      }
    }
  };

  /** The path's state: the one object the session's paths read and write. */
  TrajectorySession.prototype.pathState = function () {
    return this._pathState;
  };

  /** The path of the state's tab, made when the tab changes (``ensureCurrentPath``). */
  TrajectorySession.prototype.path = function () {
    return global.CryoTrajectoryPath.ensureCurrentPath(this._pathState, this._pathHooks);
  };

  TrajectorySession.prototype.volumes = function () {
    return this._volumes;
  };

  /**
   * Make the volume state's slots the points of the path, each known by the volume it
   * decodes (``CryoTrajectoryVolumeStateUtils.volumeKeys``): for the direct tab's
   * drawn line, the particle ``hooks.drawnLineParticleRule()`` names at each point;
   * for a point between waypoints, the latent line between them. The keys are worked
   * out again when the points change, and when ``hooks.volumeKeysVersion()`` does (the
   * page's plot and the particles its replies named).
   */
  TrajectorySession.prototype._followPath = function () {
    var self = this;
    var memo = null;
    this._volumes.followPoints(function () {
      var state = self._pathState;
      var hooks = self.hooks;
      var version = typeof hooks.volumeKeysVersion === "function"
        ? String(hooks.volumeKeysVersion())
        : "";
      if (!memo || memo.points !== state.points || memo.mode !== state.trajectoryMode
          || memo.line !== state.line || memo.version !== version) {
        var rule = typeof hooks.drawnLineParticleRule === "function"
          ? hooks.drawnLineParticleRule()
          : null;
        var points = state.points || [];
        memo = {
          points: state.points,
          mode: state.trajectoryMode,
          line: state.line,
          version: version,
          got: {
            points: points,
            keys: global.CryoTrajectoryVolumeStateUtils.volumeKeys(points, {
              particleAt: rule || null,
              between: true
            })
          }
        };
      }

      return memo.got;
    });
  };

  TrajectorySession.prototype.pipeline = function () {
    return this._pipeline;
  };

  /**
   * Viewer whose accepted-slot readiness the button and navigation share.
   * ChimeraX is the default, so a session with no hook keeps its old debts.
   */
  TrajectorySession.prototype.volumeBackend = function () {
    if (typeof this.hooks.volumeBackend === "function") {
      try {
        var backend = this.hooks.volumeBackend();
        if (backend) return String(backend).toLowerCase();
      } catch (errBackend) { /* fall through */ }
    }
    return "chimerax";
  };

  /**
   * Inactive volume-slider tick indices (render-debt set).
   * A display hook wins so the button and the slider stay one count.
   * With no hook, the count is the accepted slots of ``volumeBackend()``.
   */
  TrajectorySession.prototype.inactiveVolumeTickIndices = function () {
    if (typeof this.hooks.inactiveTickIndices === "function") {
      try {
        var hooked = this.hooks.inactiveTickIndices();
        if (Array.isArray(hooked)) {
          return hooked.map(function (i) { return Math.floor(Number(i)); })
            .filter(function (i) { return Number.isFinite(i) && i >= 0; });
        }
      } catch (errIdx) { /* fall through */ }
    }
    var vols = this._volumes;
    if (vols && typeof vols.inactiveTickIndices === "function") {
      return vols.inactiveTickIndices(this.volumeBackend());
    }
    var n = this.renderDebtCount();
    var fallback = [];
    for (var i = 0; i < n; i++) fallback.push(i);
    return fallback;
  };

  /**
   * Whether slot ``i`` already has decode material for the button / pipeline.
   * The page hook wins. Otherwise the accepted slot is read for this viewer.
   */
  TrajectorySession.prototype.isSlotDecoded = function (i) {
    i = Math.floor(Number(i));
    if (!Number.isFinite(i) || i < 0) return false;
    if (typeof this.hooks.isSlotDecoded === "function") {
      try {
        return !!this.hooks.isSlotDecoded(i);
      } catch (errDec) { /* fall through */ }
    }
    var vols = this._volumes;
    if (vols && typeof vols.slotDecodedForDebt === "function") {
      return vols.slotDecodedForDebt(i, this.volumeBackend());
    }
    return !!(vols && typeof vols.isDecoded === "function" && vols.isDecoded(i));
  };

  /**
   * Render debt for the Decode/Render button.
   * Equals inactive volume-slider ticks when a display is hooked; otherwise
   * the accepted slots of ``volumeBackend()``.
   */
  TrajectorySession.prototype.renderDebtCount = function () {
    if (typeof this.hooks.renderDebtCount === "function") {
      try {
        var hooked = this.hooks.renderDebtCount();
        if (Number.isFinite(hooked)) return Math.max(0, Math.floor(hooked));
      } catch (errHook) { /* fall through */ }
    }
    if (typeof this.hooks.inactiveTickCount === "function") {
      try {
        var inactive = this.hooks.inactiveTickCount();
        if (Number.isFinite(inactive)) return Math.max(0, Math.floor(inactive));
      } catch (errInactive) { /* fall through */ }
    }
    var indices = null;
    if (typeof this.hooks.inactiveTickIndices === "function") {
      try {
        indices = this.hooks.inactiveTickIndices();
      } catch (errIdx) { indices = null; }
    }
    if (Array.isArray(indices)) return indices.length;
    var vols = this._volumes;
    if (vols && typeof vols.inactiveTickCount === "function") {
      return vols.inactiveTickCount(this.volumeBackend());
    }
    return 0;
  };

  /**
   * Alias of renderDebtCount — documents the slider ↔ button invariant.
   */
  TrajectorySession.prototype.inactiveVolumeTickCount = function () {
    return this.renderDebtCount();
  };

  /**
   * Decode debt indices: inactive ticks that still need decode.
   * Always derived as a subset of ``inactiveVolumeTickIndices()`` so
   * ``decodeDebtCount() ≤ renderDebtCount()`` by set inclusion. Hooks may
   * supply the inactive set and per-slot decode readiness — not a separate
   * decode count that could exceed inactive ticks.
   */
  TrajectorySession.prototype.decodeDebtIndices = function () {
    var inactive = this.inactiveVolumeTickIndices();
    var out = [];
    for (var i = 0; i < inactive.length; i++) {
      var idx = inactive[i];
      if (!this.isSlotDecoded(idx)) out.push(idx);
    }
    return out;
  };

  TrajectorySession.prototype.decodeDebtCount = function () {
    return this.decodeDebtIndices().length;
  };

  /**
   * Joint Decode/Render button debts. ``decode ≤ render`` by set inclusion
   * (``decodeIndices`` is filtered from ``renderIndices``).
   */
  TrajectorySession.prototype.decodeRenderDebts = function () {
    var renderIndices = this.inactiveVolumeTickIndices();
    var decodeIndices = this.decodeDebtIndices();
    return {
      decode: decodeIndices.length,
      render: renderIndices.length,
      decodeIndices: decodeIndices,
      renderIndices: renderIndices
    };
  };

  /**
   * ChimeraX view/iso for renders. Prefers the frozen in-flight batch snapshot
   * from Display / page hooks so every frame shares one rotation.
   */
  TrajectorySession.prototype.chimeraxViewSnapshot = function () {
    if (typeof this.hooks.chimeraxViewSnapshot === "function") {
      try {
        var hooked = this.hooks.chimeraxViewSnapshot();
        if (hooked) return hooked;
      } catch (errSnap) { /* fall through */ }
    }
    return null;
  };

  /**
   * Freeze the current ChimeraX view/iso for the render batch about to start.
   */
  TrajectorySession.prototype.beginChimeraxViewBatch = function (snap) {
    if (typeof this.hooks.beginChimeraxViewBatch === "function") {
      try {
        return this.hooks.beginChimeraxViewBatch(snap) || snap || null;
      } catch (errBegin) { /* fall through */ }
    }
    return snap || this.chimeraxViewSnapshot();
  };

  TrajectorySession.prototype.endChimeraxViewBatch = function () {
    if (typeof this.hooks.endChimeraxViewBatch === "function") {
      try {
        this.hooks.endChimeraxViewBatch();
      } catch (errEnd) {
        console.error("[cryodrgn] trajectory session: endChimeraxViewBatch hook failed", errEnd);
      }
    }
    return this;
  };

  TrajectorySession.prototype.waypointRows = function () {
    var path = this.path();
    var rows = path.getAnchorRows();
    if (rows && rows.length >= 2) return rows.slice();
    var samples = path.getSamplePlotRows();
    if (samples && samples.length >= 2) return samples.slice();
    var selection = path.anchorRowsFromSelection({ includeCustom: true });
    if (selection && selection.rows && selection.rows.length) {
      return selection.rows.slice();
    }
    return [];
  };

  TrajectorySession.prototype.waypointCount = function () {
    var rows = this.waypointRows();
    if (rows && rows.length >= 2) return rows.length;
    var path = this.path();
    if (typeof path.getSelectedVolumeIds === "function") {
      var ids = path.getSelectedVolumeIds();
      if (ids && ids.length >= 2) return ids.length;
    }
    return rows ? rows.length : 0;
  };

  TrajectorySession.prototype.sampleCount = function () {
    var path = this.path();
    var hasSamples = path.hasInteriorSamples
      || (typeof path.interpolationArmed === "function" && path.interpolationArmed());
    if (hasSamples) {
      var n = Math.floor(Number(path.sampleCount()));
      if (Number.isFinite(n) && n >= 2) return n;
    }
    return this.waypointCount();
  };

  TrajectorySession.prototype.visitOrder = function () {
    return this._visitOrder;
  };

  TrajectorySession.prototype.setVisitOrder = function (order) {
    this._visitOrder = String(order || "preserve");
    return this;
  };

  TrajectorySession.prototype.setHooks = function (hooks) {
    this.hooks = Object.assign({}, this.hooks, hooks || {});
    return this;
  };

  /**
   * Apply a PathMutation (or any object with ``apply(session)``).
   */
  TrajectorySession.prototype.dispatch = function (mutation, opts) {
    opts = opts || {};
    if (!mutation || typeof mutation.apply !== "function") {
      return { ok: false, reason: "invalid-mutation" };
    }
    var result;
    try {
      result = mutation.apply(this) || { ok: false };
    } catch (err) {
      result = { ok: false, error: err, reason: "exception" };
    }
    if (result.ok && !opts.silent) {
      this._emit("mutation", { mutation: mutation.name || "mutation", result: result });
      if (typeof this.hooks.afterMutation === "function") {
        try {
          this.hooks.afterMutation(mutation, result);
        } catch (err2) {
          console.error("[cryodrgn] trajectory session: afterMutation hook failed", err2);
        }
      }
    }
    return result;
  };

  TrajectorySession.prototype.reverse = function () {
    var M = global.CryoTrajectoryPathMutations;
    if (!M) return { ok: false, reason: "no-mutations" };
    return this.dispatch(M.reverse());
  };

  TrajectorySession.prototype.setVisitOrderPath = function (order, orderedRows) {
    var M = global.CryoTrajectoryPathMutations;
    if (!M) return { ok: false, reason: "no-mutations" };
    this.setVisitOrder(order);
    return this.dispatch(M.visitOrder(order, orderedRows));
  };

  TrajectorySession.prototype.appendPlotRows = function (rows, opts) {
    var M = global.CryoTrajectoryPathMutations;
    if (!M) return { ok: false, reason: "no-mutations" };
    return this.dispatch(M.appendPlotRows(rows), opts || {});
  };

  TrajectorySession.prototype.rebuildFromSelection = function (opts) {
    var M = global.CryoTrajectoryPathMutations;
    if (!M) return { ok: false, reason: "no-mutations" };
    return this.dispatch(M.rebuildFromSelection(opts));
  };

  TrajectorySession.prototype.clear = function (opts) {
    var M = global.CryoTrajectoryPathMutations;
    if (!M) return { ok: false, reason: "no-mutations" };
    return this.dispatch(M.clear(opts));
  };

  TrajectorySession.prototype.decodeVolumes = function (opts) {
    if (!this._pipeline) return Promise.resolve({ ok: false, reason: "no-pipeline" });
    return this._pipeline.decode(opts || {});
  };

  /**
   * ChimeraX render for outstanding slots. Without explicit ``indices`` /
   * ``forceAll``, the batch is exactly ``inactiveVolumeTickIndices()`` — the
   * same set as Decode/Render button render debt — so progress totals and work
   * stay one number.
   */
  TrajectorySession.prototype.renderVolumes = function (opts) {
    if (!this._pipeline) return Promise.resolve({ ok: false, reason: "no-pipeline" });
    opts = opts || {};
    if (!opts.forceAll) {
      var batch = Array.isArray(opts.indices) ? opts.indices.slice() : null;
      if (!batch) {
        batch = this.inactiveVolumeTickIndices();
      }
      opts = Object.assign({}, opts, { indices: batch });
    }
    return this._pipeline.render(opts);
  };

  /**
   * Mirror VolumeState into the page cache.
   */
  TrajectorySession.prototype.syncVolumeCache = function () {
    if (!this._volumes || typeof this.hooks.syncVolumeCache !== "function") return this;
    try {
      this.hooks.syncVolumeCache(this._volumes.snapshot());
    } catch (err) {
      console.error("[cryodrgn] trajectory session: syncVolumeCache hook failed", err);
    }
    return this;
  };

  /**
   * Load a volume snapshot into VolumeState (bootstrap / external writes).
   */
  TrajectorySession.prototype.loadVolumeSnapshot = function (snap) {
    if (!this._volumes) return this;
    this._volumes.loadSnapshot(snap || {});
    return this;
  };

  /**
   * Catalog volumes ``slots`` of the volumes ``ids``, by place in that list: each is
   * noted for its id, and what has none keeps what it holds. The slots stay the
   * path's points.
   */
  TrajectorySession.prototype.acceptCatalogSlots = function (ids, slots) {
    this._volumes.noteVolumes(ids, ids.map(function (_id, i) {
      return slots[i] || undefined;
    }), null);
    return this._volumes.snapshot();
  };

  /**
   * Restore an existing decode only when its source ordinals still identify
   * the corresponding live slots. Attaching a cache does not load bytes or
   * make any frame visible.
   */
  TrajectorySession.prototype.restoreParkedDecode = function (cacheId, sourceIds, savedSlots) {
    var volumes = this._volumes;
    if (!volumes || !cacheId || !Array.isArray(sourceIds) || !sourceIds.length) return null;
    var liveIds = volumes.ids();
    var candidates = [savedSlots];
    if (sourceIds.length === liveIds.length) {
      candidates.push(liveIds.map(function (_id, i) { return i; }));
    }
    var slots = candidates.find(function (indices) {
      return Array.isArray(indices) && indices.length === sourceIds.length
        && new Set(indices).size === indices.length
        && indices.every(function (slot, ordinal) {
          return Number.isInteger(slot) && slot >= 0 && slot < liveIds.length
            && sourceIds[ordinal] != null && liveIds[slot] === sourceIds[ordinal];
        });
    });
    if (!slots) return null;
    volumes.attachDecodeCache(cacheId, slots);
    return slots.slice();
  };

  /**
   * Resolve a dense cache reply by its source ordinals. A known identity must
   * agree with the live slot, or resolve to a single live slot elsewhere.
   * Anonymous samples keep the mapping supplied by the cache/path adapter.
   */
  TrajectorySession.prototype.cachedVolumeSlots = function (sourceIds, destinations) {
    var liveIds = this._volumes ? this._volumes.ids() : [];
    var used = new Set();
    function sourceIdentity(ordinal) {
      var id = sourceIds && sourceIds[ordinal];
      return id != null && !String(id).startsWith("path:") ? id : null;
    }
    function take(slot) {
      if (!Number.isInteger(slot) || slot < 0 || slot >= liveIds.length || used.has(slot)) {
        return null;
      }
      used.add(slot);
      return slot;
    }
    // Reserve identity-backed matches before considering anonymous ordinals.
    var mapped = destinations.map(function (slot, ordinal) {
      var id = sourceIdentity(ordinal);
      if (id == null) return null;
      if (liveIds[slot] !== id) {
        slot = liveIds.indexOf(id);
        if (slot !== liveIds.lastIndexOf(id)) return null;
      }
      return take(slot);
    });
    return mapped.map(function (slot, ordinal) {
      return sourceIdentity(ordinal) == null ? take(destinations[ordinal]) : slot;
    });
  };

  /** Hydrate the already-resolved cache slots without treating them as a new decode. */
  TrajectorySession.prototype.acceptCachedVolumes = function (reply) {
    this._volumes.applyDecodeResult({
      volume_cache_id: reply.volume_cache_id,
      slot_indices: reply.slot_indices,
      volumes: reply.volumes,
      // keyed: each volume names its file, and stands at the slot it names.
      keyed: reply.keyed === true
    });
  };

  global.CryoTrajectorySession = TrajectorySession;
})(typeof window !== "undefined" ? window : this);
