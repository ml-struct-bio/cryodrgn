/**
 * Decode / render job orchestration for trajectory volumes.
 *
 * Owns generation counters, in-flight flags, and the request lifecycle.
 * Slot payloads are written into TrajectoryVolumeState; UI status is reported
 * via hooks so the page templates stay thin.
 */
(function (global) {
  "use strict";

  function VolumePipeline(opts) {
    opts = opts || {};
    this.hooks = opts.hooks || {};
    this.volumes = opts.volumes || null;
    this._decodeGen = 0;
    this._renderGen = 0;
    this._decodeInFlight = false;
    this._renderInFlight = false;
  }

  VolumePipeline.prototype.setVolumeState = function (volumes) {
    var next = volumes || null;
    if (this.volumes !== next && this.isBusy()) this.cancel();
    this.volumes = next;
    return this;
  };

  VolumePipeline.prototype.isBusy = function () {
    return this._decodeInFlight || this._renderInFlight;
  };

  VolumePipeline.prototype.isDecoding = function () {
    return this._decodeInFlight;
  };

  VolumePipeline.prototype.isRendering = function () {
    return this._renderInFlight;
  };

  VolumePipeline.prototype._notify = function (eventName, detail) {
    var fn = this.hooks[eventName];
    if (typeof fn === "function") {
      try {
        fn(detail || {});
      } catch (err) {
        console.error("[cryodrgn] trajectory volume pipeline: " + eventName + " hook failed", err);
      }
    }
  };

  VolumePipeline.prototype.cancel = function () {
    this._decodeGen++;
    this._renderGen++;
    this._decodeInFlight = false;
    this._renderInFlight = false;
    this._notify("onCancel", {});
    return this;
  };

  // Decode and render differ only in these names: what the page is asked for, what a
  // reply is committed with, which slots go when none are named, and the counter, flag
  // and notifications of each.
  var JOBS = {
    decode: {
      fetch: "fetchDecode", commit: "commitDecode", apply: "applyDecodeResult",
      owed: "decodeDebtIndices", gen: "_decodeGen", flag: "_decodeInFlight",
      start: "onDecodeStart", done: "onDecodeComplete", fail: "onDecodeError"
    },
    render: {
      fetch: "fetchRender", commit: "commitRender", apply: "applyRenderResult",
      owed: "missingRenderIndices", gen: "_renderGen", flag: "_renderInFlight",
      start: "onRenderStart", done: "onRenderComplete", fail: "onRenderError"
    }
  };

  /** One decode or render (``kind``) of the slots ``opts.indices``, else of the slots
   *  owed (every slot with ``opts.forceAll``). A reply that comes after a newer job of
   *  its kind, or after the volume state changed, is stale and changes nothing. */
  VolumePipeline.prototype._run = function (kind, opts) {
    var job = JOBS[kind];
    opts = opts || {};
    var self = this;
    var state = this.volumes;
    if (!state) return Promise.resolve({ ok: false, reason: "no-volumes" });
    if (typeof this.hooks[job.fetch] !== "function") {
      return Promise.resolve({ ok: false, reason: "no-fetch" });
    }
    var indices = opts.indices;
    if (indices == null) {
      indices = opts.forceAll
        ? state.ids().map(function (_, i) { return i; })
        : state[job.owed]();
    }
    if (!indices.length) return Promise.resolve({ ok: true, reason: "empty-batch" });
    var gen = ++this[job.gen];
    function isCurrent() {
      return gen === self[job.gen] && state === self.volumes;
    }
    this[job.flag] = true;
    var slotIds = indices.map(function (i) { return state.slotIdAt(i); });
    var ids = slotIds.filter(Boolean);
    this._notify(job.start, { indices: indices, ids: ids });
    return Promise.resolve(this.hooks[job.fetch]({
      indices: indices,
      ids: ids,
      slotIds: slotIds,
      isCurrent: isCurrent,
      forceAll: !!opts.forceAll
    })).then(function (res) {
      if (!isCurrent()) return { ok: false, reason: "stale" };
      // A decode's reply can wait to be taken (``accept``) until its job is the
      // current one, which it may no longer be once taken.
      if (kind === "decode" && res && res.ok && res.accept) {
        res = res.accept();
        if (!isCurrent()) return { ok: false, reason: "stale" };
      }
      self[job.flag] = false;
      if (res && res.reason === "stale") return res;
      if (!res || !res.ok) {
        self._notify(job.fail, res || {});
        return res || { ok: false };
      }
      if (self.hooks[job.commit]) self.hooks[job.commit](res);
      else state[job.apply](res);
      self._notify(job.done, res);
      return res;
    }).catch(function (err) {
      if (!isCurrent()) return { ok: false, reason: "stale" };
      self[job.flag] = false;
      self._notify(job.fail, { ok: false, error: err });
      return { ok: false, error: err };
    });
  };

  /**
   * Decode missing (or all) slots. ``fetchDecode`` must return a Promise that
   * resolves to ``{ ok, volumesById|volumesByIndex, cacheId?, jobId? }``.
   */
  VolumePipeline.prototype.decode = function (opts) {
    return this._run("decode", opts);
  };

  /** Render ChimeraX images for missing (or all) slots. */
  VolumePipeline.prototype.render = function (opts) {
    return this._run("render", opts);
  };

  global.CryoTrajectoryVolumePipeline = VolumePipeline;
})(typeof window !== "undefined" ? window : this);
