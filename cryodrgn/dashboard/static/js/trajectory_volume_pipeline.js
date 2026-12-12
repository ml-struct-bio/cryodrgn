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
    this._activeJobId = null;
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
    this._activeJobId = null;
    this._notify("onCancel", {});
    return this;
  };

  /**
   * Decode missing (or all) slots. ``fetchDecode`` must return a Promise that
   * resolves to ``{ ok, volumesById|volumesByIndex, cacheId?, jobId? }``.
   */
  VolumePipeline.prototype.decode = function (opts) {
    opts = opts || {};
    var self = this;
    if (!this.volumes) {
      return Promise.resolve({ ok: false, reason: "no-volumes" });
    }
    if (typeof this.hooks.fetchDecode !== "function") {
      return Promise.resolve({ ok: false, reason: "no-fetch" });
    }
    var indices = opts.indices;
    if (indices == null) {
      indices = opts.forceAll
        ? this.volumes.ids().map(function (_, i) { return i; })
        : (typeof this.volumes.decodeDebtIndices === "function"
          ? this.volumes.decodeDebtIndices()
          : this.volumes.missingDecodeIndices());
    }
    if (!indices.length) return Promise.resolve({ok: true, reason: "empty-batch"});
    var gen = ++this._decodeGen;
    var state = this.volumes;
    function isCurrent() {
      return gen === self._decodeGen && state === self.volumes;
    }
    this._decodeInFlight = true;
    var slotIds = indices.map(function (i) { return state.slotIdAt(i); });
    var ids = slotIds.filter(Boolean);
    this._notify("onDecodeStart", { indices: indices, ids: ids });
    return Promise.resolve(this.hooks.fetchDecode({
      indices: indices,
      ids: ids,
      slotIds: slotIds,
      isCurrent: isCurrent,
      forceAll: !!opts.forceAll
    })).then(function (res) {
      if (!isCurrent()) return { ok: false, reason: "stale" };
      if (res && res.ok && res.accept) res = res.accept();
      if (!isCurrent()) return { ok: false, reason: "stale" };
      self._decodeInFlight = false;
      if (res && res.reason === "stale") return res;
      if (!res || !res.ok) {
        self._notify("onDecodeError", res || {});
        return res || { ok: false };
      }
      if (res.jobId) self._activeJobId = res.jobId;
      if (self.hooks.commitDecode) {
        self.hooks.commitDecode(res);
      } else if (typeof self.volumes.applyDecodeResult === "function") {
        self.volumes.applyDecodeResult(res);
      } else {
        if (res.volumesByIndex) {
          Object.keys(res.volumesByIndex).forEach(function (key) {
            var idx = Math.floor(Number(key));
            if (Number.isFinite(idx)) self.volumes.setDecoded(idx, res.volumesByIndex[key]);
          });
        }
        if (res.volumesById) {
          var slotIds = self.volumes.ids();
          Object.keys(res.volumesById).forEach(function (id) {
            var idx = slotIds.indexOf(String(id));
            if (idx >= 0) self.volumes.setDecoded(idx, res.volumesById[id]);
          });
        }
        if (res.cacheId) self.volumes.setGenerated(true, res.cacheId);
        else if (self.volumes.decodedCount() >= 2) self.volumes.setGenerated(true, self.volumes.cacheId());
      }
      self._notify("onDecodeComplete", res);
      return res;
    }).catch(function (err) {
      if (!isCurrent()) return { ok: false, reason: "stale" };
      self._decodeInFlight = false;
      self._notify("onDecodeError", { ok: false, error: err });
      return { ok: false, error: err };
    });
  };

  /**
   * Render ChimeraX images for missing (or all) slots.
   */
  VolumePipeline.prototype.render = function (opts) {
    opts = opts || {};
    var self = this;
    if (!this.volumes) {
      return Promise.resolve({ ok: false, reason: "no-volumes" });
    }
    if (typeof this.hooks.fetchRender !== "function") {
      return Promise.resolve({ ok: false, reason: "no-fetch" });
    }
    var indices = opts.indices;
    if (indices == null) {
      indices = opts.forceAll
        ? this.volumes.ids().map(function (_, i) { return i; })
        : this.volumes.missingRenderIndices();
    }
    if (!indices.length) return Promise.resolve({ok: true, reason: "empty-batch"});
    var gen = ++this._renderGen;
    var state = this.volumes;
    function isCurrent() {
      return gen === self._renderGen && state === self.volumes;
    }
    this._renderInFlight = true;
    var slotIds = indices.map(function (i) { return state.slotIdAt(i); });
    var ids = slotIds.filter(Boolean);
    this._notify("onRenderStart", { indices: indices, ids: ids });
    return Promise.resolve(this.hooks.fetchRender({
      indices: indices,
      ids: ids,
      slotIds: slotIds,
      isCurrent: isCurrent,
      forceAll: !!opts.forceAll
    })).then(function (res) {
      if (!isCurrent()) return { ok: false, reason: "stale" };
      self._renderInFlight = false;
      if (res && res.reason === "stale") return res;
      if (!res || !res.ok) {
        self._notify("onRenderError", res || {});
        return res || { ok: false };
      }
      if (self.hooks.commitRender) {
        self.hooks.commitRender(res);
      } else if (typeof self.volumes.applyRenderResult === "function") {
        self.volumes.applyRenderResult(res);
      } else {
        if (res.imagesByIndex) {
          Object.keys(res.imagesByIndex).forEach(function (key) {
            var idx = Math.floor(Number(key));
            if (Number.isFinite(idx)) self.volumes.setRendered(idx, res.imagesByIndex[key]);
          });
        }
        if (res.imagesById) {
          var slotIds = self.volumes.ids();
          Object.keys(res.imagesById).forEach(function (id) {
            var idx = slotIds.indexOf(String(id));
            if (idx >= 0) self.volumes.setRendered(idx, res.imagesById[id]);
          });
        }
      }
      self._notify("onRenderComplete", res);
      return res;
    }).catch(function (err) {
      if (!isCurrent()) return { ok: false, reason: "stale" };
      self._renderInFlight = false;
      self._notify("onRenderError", { ok: false, error: err });
      return { ok: false, error: err };
    });
  };

  global.CryoTrajectoryVolumePipeline = VolumePipeline;
})(typeof window !== "undefined" ? window : this);
