/**
 * What the volume slider holds at each point of a trajectory path: the volume decoded
 * for the point, the ChimeraX picture drawn of it, what it owes, and the decode on its
 * way for it.
 *
 * The slots are the path's points, in its order: the state follows the points of the
 * page's path (``followPoints``), and has no slots before it is given them. Each point
 * has a key, the volume it decodes (``volumeKeys``): its id, which a catalog volume and a particle as
 * itself (``custom:<row>``) have; for a point of the direct tab's drawn line, the
 * particle it decodes, the one nearest it; for a point between two waypoints of a path
 * laid along the latent line between them, those waypoints and how far between them it
 * is; else its place on the plot, or for a point with none its place in the list. What
 * is decoded, drawn and owed is noted under the key, and each slot shows what is noted
 * under its point's key. There is no list of slots beside the points to keep in step
 * with them: two points that decode one volume show the one, a point taken off keeps
 * its volume for when it comes back, and a point that decodes something else (dragged,
 * given another id) has another key and owes its own. (The slots were a list of their
 * own, matched to the points after each change of the path by id, particle, place and
 * nearest point: a volume decoded at one place went to the point nearest it, which
 * decodes another.)
 *
 * Invariants (Decode/Render button):
 *   - ``renderDebtCount(backend)`` === ``inactiveTickCount(backend)``.
 *     The default backend is ``chimerax``.
 *   - ``decodeDebtIndices(backend)`` ⊆ ``inactiveTickIndices(backend)``, so
 *     decode debt is never larger than the inactive ticks of that viewer.
 *   - ChimeraX counts a server-side decode marker as decoded. VTK and slice
 *     ticks need ``volume_b64``. A stale slot still owes a decode.
 *
 * Which decoded file a volume is. A volume decoded into a server cache carries the
 * key of its file (``file_key``), and keeps it under its point's key wherever the path
 * puts the point, off the path and back. ``_cacheFiles`` lists, per cache id, the keys
 * of the files that cache holds, in the cache's order; a decode that keeps volumes of
 * the decode before it lists their keys again. The slot of each cache entry
 * (``subsetSlotIndices``) is read from these, never kept beside them: a list kept
 * beside the slots named other volumes after every slot change that did not also
 * rewrite it.
 *
 * Replies name volumes, not places. A picture drawn for a slot is a picture of the
 * volume that stood there when it was asked for (``slotIdentityAt``: the slot's id, the
 * key of its file and its point's key), and ``applyPictures`` puts it on the slots that
 * hold that volume when it arrives. Neither changes which slots there are or what they
 * hold. (A render asked for before a point was added put its whole request back, ids
 * and volumes by place, and every volume after the new point stood one place off.)
 *
 * A decode on its way. Each point a decode asks for is marked, under its key, with the
 * decode and the slot it had when asked (``markDecodeRequest``), and the reply puts
 * each volume under the keys that hold its mark (``placeDecoded``): wherever the path
 * has put their points, or off the path, for them to come back with it. A point whose
 * volume is taken away (it went stale, it was emptied) loses the mark with it, and owes
 * its volume again. (Replies were put on the slots they were asked for, by number: the
 * path could not change until they came.)
 */
(function (global) {
  "use strict";

  function asId(v) {
    if (v == null || v === "") return null;
    return String(v);
  }

  function cloneVol(vol) {
    if (!vol || typeof vol !== "object") return vol || null;
    return Object.assign({}, vol);
  }

  function cloneImage(img) {
    return img || null;
  }

  /** The key of a decoded file: the cache it was decoded into, and its place there. */
  function fileKey(cacheId, index) {
    return String(cacheId) + "#" + index;
  }

  function fileKeyOf(vol) {
    return vol && typeof vol === "object" && vol.file_key != null
      ? String(vol.file_key)
      : null;
  }

  /** A copy of the mark of a decode on its way (``markDecodeRequest``), or null. */
  function clonePending(mark) {
    if (!mark || typeof mark !== "object" || mark.job == null) return null;

    return { job: String(mark.job), slot: Math.floor(Number(mark.slot)) };
  }

  // The marks of a point, noted under its key wherever the path puts it: ``stale``, it
  // owes its volume again (``markStale``), and ``detached``, it was moved off the
  // sample its id names (``markDetached``).
  var POINT_MARKS = ["stale", "detached"];

  /** What is noted under a key: the volume, its picture, the marks of its points and the
   *  decode on its way for them. */
  function emptyRecord() {
    return {
      volume: null,
      image: null,
      imageOutdated: false,
      pending: null,
      stale: false,
      detached: false
    };
  }

  var NO_RECORD = Object.freeze(emptyRecord());

  function finitePlotRow(v) {
    if (v == null || v === "") return null;
    var n = Math.floor(Number(v));
    return Number.isFinite(n) && n >= 0 ? n : null;
  }

  function cloneMeta(meta, id, vol) {
    meta = meta || {};
    vol = vol || null;
    var membership = asId(
      meta.membership != null ? meta.membership
        : (meta.volId != null ? meta.volId
          : (meta.id != null ? meta.id
            : (id != null ? id
              : (vol && (vol.catalog_id || vol.vol_id || vol.id)))))
    );
    var plotRow = finitePlotRow(
      meta.plot_row != null ? meta.plot_row
        : (meta.plotRow != null ? meta.plotRow
          : (meta.particle_index != null ? meta.particle_index
            : (meta.particleIndex != null ? meta.particleIndex
              : (vol && (vol.plot_row != null ? vol.plot_row : vol.particle_index)))))
    );
    return {
      plot_row: plotRow,
      membership: membership
    };
  }

  function finiteInt(v, fallback) {
    var n = Math.floor(Number(v));
    return Number.isFinite(n) ? n : (fallback || 0);
  }

  function cloneXy(xy) {
    if (!xy || xy.length < 2) return null;
    var x = Number(xy[0]);
    var y = Number(xy[1]);
    if (!Number.isFinite(x) || !Number.isFinite(y)) return null;
    return [x, y];
  }

  function normalizePathXY(pathXY) {
    if (!pathXY || !pathXY.length) return [];
    var out = [];
    for (var i = 0; i < pathXY.length; i++) {
      var pt = cloneXy(pathXY[i]);
      if (pt) out.push(pt);
    }
    return out;
  }

  function pathParamT(index, n) {
    n = Math.max(0, finiteInt(n, 0));
    index = Math.max(0, finiteInt(index, 0));
    if (n <= 1) return 0;
    return index / (n - 1);
  }

  /**
   * Half-ulp absolute tolerance matching server ``_round_direct_mode_traj_xy``
   * (3 decimals below |v|=100, else 2).
   */
  function latentXyMatchAtol(a, b) {
    a = cloneXy(a);
    b = cloneXy(b);
    var maxAbs = 0;
    if (a) maxAbs = Math.max(maxAbs, Math.abs(a[0]), Math.abs(a[1]));
    if (b) maxAbs = Math.max(maxAbs, Math.abs(b[0]), Math.abs(b[1]));
    return maxAbs >= 100 ? 5e-3 : 5e-4;
  }

  function xyMatchesLatent(a, b) {
    a = cloneXy(a);
    b = cloneXy(b);
    if (!a || !b) return false;
    var atol = latentXyMatchAtol(a, b);
    return Math.abs(a[0] - b[0]) <= atol && Math.abs(a[1] - b[1]) <= atol;
  }

  /** The place ``xy`` as the server rounds a path's places (``_round_direct_mode_traj_xy``:
   *  three decimals, two where a coordinate reaches 100), or null. */
  function placeKey(xy) {
    var pt = cloneXy(xy);
    if (!pt) return null;
    var digits = Math.max(Math.abs(pt[0]), Math.abs(pt[1])) >= 100 ? 2 : 3;
    var fixed = function (v) {
      var s = v.toFixed(digits);
      return Number(s) === 0 ? (0).toFixed(digits) : s;
    };

    return fixed(pt[0]) + "," + fixed(pt[1]);
  }

  function gcd(a, b) {
    while (b) {
      var t = a % b;
      a = b;
      b = t;
    }

    return a;
  }

  /** What a waypoint decodes, for the points between it and the next: its volume's id,
   *  else its particle; null for neither. */
  function waypointName(p) {
    if (!p) return null;
    var id = asId(p.id);
    if (id) return id;
    return p.row != null ? "r" + p.row : null;
  }

  /**
   * The key of a point ``k`` steps of ``m`` along the latent line from waypoint ``a`` to
   * waypoint ``b``: the server decodes it between their latent vectors at ``k/m``, the
   * same from either end. Null when either names nothing (``waypointName``).
   */
  function betweenKey(a, b, k, m) {
    var lo = waypointName(a);
    var hi = waypointName(b);
    if (!lo || !hi || !(m > 0)) return null;
    if (hi < lo) {
      var t = lo;
      lo = hi;
      hi = t;
      k = m - k;
    }
    var g = gcd(k, m) || 1;

    return "between:" + lo + "~" + hi + "@" + (k / g) + "/" + (m / g);
  }

  /**
   * The key of the volume each of ``points`` ({id, row, xy, waypoint}) decodes, the name
   * its volume is noted under: its id; for a point without one, the particle
   * ``opts.particleAt(xy)`` names (the direct tab's drawn line, whose points the server
   * decodes at the particles nearest them), or for such a point with no place (the line
   * on its way to other axes) the particle it stands at, ``custom:<row>`` as the
   * particle itself is; for a point between two waypoints, the latent line between them
   * and how far along it (``opts.between``: a path laid along those lines); else its
   * place on the plot (``@x,y``), or for a point with none its place in the list
   * (``#i``).
   */
  function volumeKeys(points, opts) {
    opts = opts || {};
    points = points || [];
    var n = points.length;
    var keys = new Array(n);
    var next = new Array(n);
    var after = -1;
    for (var j = n - 1; j >= 0; j--) {
      next[j] = after;
      if (points[j] && points[j].waypoint) after = j;
    }
    var before = -1;
    for (var i = 0; i < n; i++) {
      var p = points[i] || {};
      var key = asId(p.id);
      if (!key && opts.particleAt) {
        var row = finitePlotRow(cloneXy(p.xy) ? opts.particleAt(p.xy) : p.row);
        if (row != null) key = "custom:" + row;
      }
      if (!key && opts.between && !p.waypoint && before >= 0 && next[i] >= 0) {
        key = betweenKey(points[before], points[next[i]], i - before, next[i] - before);
      }
      if (!key) {
        var place = placeKey(p.xy);
        key = place ? "@" + place : "#" + i;
      }
      keys[i] = key;
      if (p.waypoint) before = i;
    }

    return keys;
  }

  /** ``vol`` as decoded at a point at ``xy``, slot ``i`` of ``n``. */
  function stampVol(vol, xy, i, n) {
    if (!vol || typeof vol !== "object") return vol || null;
    var out = cloneVol(vol);
    var pt = cloneXy(xy) || cloneXy(out.traj_xy);
    if (pt) out.traj_xy = pt;
    out.path_t = pathParamT(i, n);
    return out;
  }

  function oneMark(name, value) {
    var out = {};
    out[name] = value;

    return out;
  }

  function slotIndex(i, n) {
    i = Math.floor(Number(i));
    return Number.isFinite(i) && i >= 0 && i < n ? i : -1;
  }

  function backendOf(backend) {
    return String(backend || "chimerax").toLowerCase();
  }

  // What a record holds, for the slots that show it.
  function recDecoded(rec) {
    var vol = rec.volume;
    // Full VTK blob, or cache-only Generate marker ({ decoded: true }).
    return !rec.stale && !!(vol && (vol.volume_b64 || vol.decoded === true));
  }

  function recVtk(rec) {
    return !!(rec.volume && rec.volume.volume_b64);
  }

  function recRendered(rec) {
    return !rec.stale && !!rec.image;
  }

  /** Whether the slider's tick of a slot that shows ``rec`` is active in ``backend``: a
   *  picture for ChimeraX; VTK and slice ticks need ``volume_b64``, which a bare
   *  ``{decoded: true}`` marker lacks. */
  function recTickReady(rec, backend) {
    if (rec.stale) return false;
    return backend === "chimerax" ? recRendered(rec) : recVtk(rec);
  }

  /** Whether a slot that shows ``rec`` has the decode ``backend`` needs: a server-side
   *  marker for ChimeraX, ``volume_b64`` for VTK and slice; none when stale. */
  function recDecodedFor(rec, backend) {
    if (rec.stale) return false;
    return backend === "chimerax" ? recDecoded(rec) : recVtk(rec);
  }

  // The points of a state that follows none.
  var NO_POINTS = Object.freeze({ points: Object.freeze([]), keys: Object.freeze([]) });

  function TrajectoryVolumeState() {
    // The points the slots are, as ``source()`` gives them (followPoints).
    this._source = null;
    // Per key (``volumeKeys``), what the volume of the points with that key has
    // (``emptyRecord``), on the path or off it.
    this._byKey = Object.create(null);
    this._generated = false;
    this._cacheId = "";
    // Per cache id, the keys of the files it holds, in its order. Kept through
    // clear(): the volumes of a tab the user left name files of caches still there.
    this._cacheFiles = Object.create(null);
    this._listeners = [];
  }

  TrajectoryVolumeState.prototype.onChange = function (fn) {
    if (typeof fn === "function") this._listeners.push(fn);
    return this;
  };

  TrajectoryVolumeState.prototype._emit = function (reason) {
    for (var i = 0; i < this._listeners.length; i++) {
      try {
        this._listeners[i](this, reason || "change");
      } catch (err) {
        console.error("[cryodrgn] trajectory volume state: listener failed", err);
      }
    }
  };

  /* ── The points ─────────────────────────────────────────────────────── */

  /**
   * Make the slots the points that ``source()`` gives at each look, as ``{points,
   * keys}``: the points of the page's path ({id, row, xy, waypoint}) and the key of
   * each (``volumeKeys``). The path's changes are the slots': no call lays them. Null:
   * no slots.
   */
  TrajectoryVolumeState.prototype.followPoints = function (source) {
    this._source = typeof source === "function" ? source : null;
    this._emit("follow");
    return this;
  };

  TrajectoryVolumeState.prototype._points = function () {
    var got = this._source ? this._source() : null;
    return got && got.points && got.keys ? got : NO_POINTS;
  };

  TrajectoryVolumeState.prototype._rec = function (key) {
    return (key != null && this._byKey[key]) || NO_RECORD;
  };

  /** What slot ``i`` shows (``NO_RECORD`` for none), or null for no such slot. */
  TrajectoryVolumeState.prototype._recAt = function (i) {
    var pts = this._points();
    i = slotIndex(i, pts.keys.length);
    return i < 0 ? null : this._rec(pts.keys[i]);
  };

  /** What each slot shows, in path order. */
  TrajectoryVolumeState.prototype._slotRecords = function () {
    var self = this;
    return this._points().keys.map(function (key) { return self._rec(key); });
  };

  /**
   * Note ``change`` under ``key``: ``volume``, ``image``, ``pending`` (the mark of a
   * decode on its way) and the marks ``stale`` and ``detached``. One left undefined
   * keeps what was noted; null takes it away.
   */
  TrajectoryVolumeState.prototype._note = function (key, change) {
    if (key == null) return null;
    var rec = this._byKey[key] || (this._byKey[key] = emptyRecord());
    if (change.volume !== undefined) rec.volume = change.volume ? cloneVol(change.volume) : null;
    if (change.image !== undefined) {
      rec.image = change.image || null;
      // A picture drawn since is the volume's (outdatePicturesOffPath).
      if (rec.image) rec.imageOutdated = false;
    }
    if (change.pending !== undefined) rec.pending = clonePending(change.pending);
    POINT_MARKS.forEach(function (name) {
      if (change[name] !== undefined) rec[name] = !!change[name];
    });
    return rec;
  };

  /**
   * Note, slot by slot of a list of ``ids`` (a page's list of the path), the
   * ``volumes`` and ``images`` there: under each id, or for a slot without one, under
   * its point's key when the list is of the path's points as they are (``aligned``).
   * An entry left undefined keeps what is noted, null takes it away; in the page's list
   * of the path (``ofPath``), an empty entry for an id the path has no point of says
   * nothing. Slots of one key are one volume: an empty one among them does not take
   * away what another holds. (Noted slot after slot, the last of them decided: with the
   * first moved away and emptied, the other lost its volume or kept it by their order.)
   */
  TrajectoryVolumeState.prototype._noteList = function (ids, volumes, images, aligned, ofPath) {
    var pts = this._points();
    var n = pts.keys.length;
    var onPath = Object.create(null);
    pts.keys.forEach(function (key) { onPath[key] = true; });
    var held = Object.create(null);
    var order = [];
    for (var i = 0; i < ids.length; i++) {
      var id = asId(ids[i]);
      var mine = aligned && i < n;
      var key = id || (mine && pts.points[i].id == null ? pts.keys[i] : null);
      if (key == null) continue;
      var entry = held[key];
      if (!entry) {
        entry = held[key] = {};
        order.push(key);
      }
      var vol = volumes ? volumes[i] : undefined;
      var img = images ? images[i] : undefined;
      if (ofPath && !onPath[key]) {
        if (!vol) vol = undefined;
        if (!img) img = undefined;
      }
      if (vol !== undefined && !entry.volume) {
        entry.volume = vol ? stampVol(vol, mine ? pts.points[i].xy : null, i, n) : null;
      }
      if (img !== undefined && !entry.image) entry.image = img || null;
    }
    order.forEach(function (key) { this._note(key, held[key]); }, this);
  };

  /**
   * Note the ``volumes`` and ``images`` of the volumes ``ids``, by place in that list (an
   * entry left undefined keeps what is noted; null takes it away), wherever the path
   * has their points or none. The slots stay the points they are.
   */
  TrajectoryVolumeState.prototype.noteVolumes = function (ids, volumes, images) {
    this._noteList((ids || []).map(asId), volumes, images, false);
    this._emit("note");
    return this;
  };

  /**
   * The pictures on the path are about to be drawn for another view, level or colours.
   * A picture noted for a volume that is off the path will not be among them, and is
   * of what is no longer shown: it is dropped, and back on the path the volume owes its
   * render. A mark says so until a picture is noted for the volume again, whatever its
   * bytes (a drawing at a level that changes no pixel gives the old ones): no frame
   * kept from before (the page's heap of frames) is to stand in for it.
   */
  TrajectoryVolumeState.prototype.outdatePicturesOffPath = function () {
    var onPath = Object.create(null);
    this._points().keys.forEach(function (key) { onPath[key] = true; });
    Object.keys(this._byKey).forEach(function (key) {
      var rec = this._byKey[key];
      if (onPath[key] || !rec.image) return;
      rec.image = null;
      rec.imageOutdated = true;
    }, this);
    return this;
  };

  /**
   * Whether the volume of ``id`` lost its picture to outdatePicturesOffPath and has had
   * none drawn since.
   */
  TrajectoryVolumeState.prototype.pictureOutdated = function (id) {
    var rec = this._byKey[asId(id)];
    return !!(rec && rec.imageOutdated);
  };

  TrajectoryVolumeState.prototype.slotCount = function () {
    return this._points().keys.length;
  };

  TrajectoryVolumeState.prototype.slotIdAt = function (i) {
    var pts = this._points();
    i = slotIndex(i, pts.keys.length);
    return i < 0 ? null : asId(pts.points[i].id);
  };

  /** The key of the volume that the point at slot ``i`` decodes (``volumeKeys``). */
  TrajectoryVolumeState.prototype.slotKeyAt = function (i) {
    var pts = this._points();
    i = slotIndex(i, pts.keys.length);
    return i < 0 ? null : pts.keys[i];
  };

  TrajectoryVolumeState.prototype.pathXy = function () {
    return this._points().points.map(function (p) { return cloneXy(p.xy); });
  };

  /**
   * The path laid on other axes, each point at the particle it decodes there (a drawn
   * line carried to them): the place each volume was decoded at moves with its point.
   * Kept, the old place stood where another particle is drawn on the new axes.
   */
  TrajectoryVolumeState.prototype.movePathXy = function (pathXY) {
    pathXY = normalizePathXY(pathXY);
    if (pathXY.length !== this.slotCount()) return this;
    var seen = Object.create(null);
    this._points().keys.forEach(function (key, i) {
      var rec = this._byKey[key];
      if (seen[key] || !rec || !rec.volume) return;
      seen[key] = true;
      rec.volume = stampVol(rec.volume, pathXY[i], i, pathXY.length);
    }, this);
    this._emit("stamp-xy");

    return this;
  };

  TrajectoryVolumeState.prototype.ids = function () {
    return this._points().points.map(function (p) { return asId(p.id); });
  };

  /**
   * The volume of each slot, saying the slot it stands at (``index``) and how far along
   * the path that is (``path_t``), wherever it was decoded. (A payload of these
   * volumes applied again by the number of the slot each was decoded at put each back
   * at its old slot: after the "Points" menu and a turn of the view, two positions
   * held one volume and the last a volume of the middle.)
   */
  TrajectoryVolumeState.prototype.volumes = function () {
    var pts = this._points();
    var n = pts.keys.length;
    return pts.keys.map(function (key, i) {
      var vol = this._rec(key).volume;
      if (!vol || typeof vol !== "object") return vol || null;
      var out = Object.assign({}, vol, { index: i, path_t: pathParamT(i, n) });
      if (!cloneXy(out.traj_xy)) {
        var xy = cloneXy(pts.points[i].xy);
        if (xy) out.traj_xy = xy;
      }
      return out;
    }, this);
  };

  TrajectoryVolumeState.prototype.images = function () {
    return this._slotRecords().map(function (rec) { return rec.image || null; });
  };

  TrajectoryVolumeState.prototype.meta = function () {
    var pts = this._points();
    return pts.keys.map(function (key, i) {
      var p = pts.points[i];
      return cloneMeta({ plot_row: p.row }, asId(p.id), this._rec(key).volume);
    }, this);
  };

  TrajectoryVolumeState.prototype.match = function () {
    var ids = this.ids();
    return this.meta().map(function (meta, i) {
      return {
        matched: true,
        labelId: meta.membership || ids[i] || null,
        plot_row: meta.plot_row
      };
    });
  };

  TrajectoryVolumeState.prototype.matchAt = function (i) {
    var n = this.slotCount();
    i = slotIndex(i, n);
    if (i < 0) return { matched: false, labelId: null, plot_row: null };
    return this.match()[i];
  };

  TrajectoryVolumeState.prototype.tickLabelAt = function (i) {
    var m = this.matchAt(i);
    return m.labelId || null;
  };

  TrajectoryVolumeState.prototype.isDecoded = function (i) {
    var rec = this._recAt(i);
    return !!rec && recDecoded(rec);
  };

  TrajectoryVolumeState.prototype.isVtkHydrated = function (i) {
    var rec = this._recAt(i);
    return !!rec && recVtk(rec);
  };

  TrajectoryVolumeState.prototype.isRendered = function (i) {
    var rec = this._recAt(i);
    return !!rec && recRendered(rec);
  };

  TrajectoryVolumeState.prototype.isReady = function (i, backend) {
    backend = backendOf(backend);
    if (backend === "chimerax") return this.isRendered(i);
    // VTK / 2D slice ticks need a real volume_b64. Bare {decoded:true} catalog
    // bookkeeping markers zero Decode debt but must not activate empty ticks.
    return this.isVtkHydrated(i);
  };

  TrajectoryVolumeState.prototype.tickReadyAt = function (i, backend) {
    var rec = this._recAt(i);
    return !!rec && recTickReady(rec, backendOf(backend));
  };

  /**
   * Indices whose slider ticks are inactive for ``backend``.
   * For ChimeraX this is the render-debt set (see class invariant).
   */
  TrajectoryVolumeState.prototype.inactiveTickIndices = function (backend) {
    backend = backendOf(backend);
    var out = [];
    this._slotRecords().forEach(function (rec, i) {
      if (!recTickReady(rec, backend)) out.push(i);
    });
    return out;
  };

  TrajectoryVolumeState.prototype.inactiveTickCount = function (backend) {
    return this.inactiveTickIndices(backend).length;
  };

  /**
   * Render debt for Decode/Render: inactive ticks of ``backend`` on this path.
   * Defaults to ChimeraX so existing callers keep the historical count.
   */
  TrajectoryVolumeState.prototype.renderDebtCount = function (backend) {
    return this.inactiveTickCount(backend || "chimerax");
  };

  /**
   * Whether slot ``i`` already satisfies decode for ``backend``.
   * ChimeraX accepts a server-side marker. VTK and slice need ``volume_b64``.
   * Stale slots owe a new decode even when old bytes remain.
   */
  TrajectoryVolumeState.prototype.slotDecodedForDebt = function (i, backend) {
    var rec = this._recAt(i);
    return !!rec && recDecodedFor(rec, backendOf(backend));
  };

  TrajectoryVolumeState.prototype.isStale = function (i) {
    var rec = this._recAt(i);
    return !!(rec && rec.stale);
  };

  TrajectoryVolumeState.prototype.decodedCount = function () {
    return this._slotRecords().filter(recDecoded).length;
  };

  TrajectoryVolumeState.prototype.renderedCount = function () {
    return this._slotRecords().filter(recRendered).length;
  };

  /**
   * Every slot lacking a decode blob, regardless of slider activity.
   * Prefer ``decodeDebtIndices`` for Decode/Render and the pipeline.
   */
  TrajectoryVolumeState.prototype.undecodedIndices = function () {
    var out = [];
    this._slotRecords().forEach(function (rec, i) {
      if (!recDecoded(rec)) out.push(i);
    });
    return out;
  };

  /**
   * Decode debt: inactive ticks of ``backend`` that still need a decode.
   * A subset of ``inactiveTickIndices(backend)``, so the decode count cannot
   * exceed that viewer's inactive ticks. The default backend is ChimeraX.
   */
  TrajectoryVolumeState.prototype.decodeDebtIndices = function (backend) {
    backend = backendOf(backend);
    var out = [];
    this._slotRecords().forEach(function (rec, i) {
      if (!recTickReady(rec, backend) && !recDecodedFor(rec, backend)) out.push(i);
    });
    return out;
  };

  TrajectoryVolumeState.prototype.decodeDebtCount = function (backend) {
    return this.decodeDebtIndices(backend).length;
  };

  /**
   * Decode/Render debts from this path alone.
   * ``decode ≤ render`` holds because decode indices ⊆ inactive indices.
   */
  TrajectoryVolumeState.prototype.decodeRenderDebts = function (backend) {
    backend = backendOf(backend);
    var renderIndices = this.inactiveTickIndices(backend);
    var decodeIndices = this.decodeDebtIndices(backend);
    return {
      decode: decodeIndices.length,
      render: renderIndices.length,
      decodeIndices: decodeIndices,
      renderIndices: renderIndices
    };
  };

  TrajectoryVolumeState.prototype.missingDecodeIndices = function () {
    // Pipeline / button: only inactive undecoded slots (class invariant).
    return this.decodeDebtIndices();
  };

  TrajectoryVolumeState.prototype.missingRenderIndices = function () {
    // Align with slider inactivity (tickReadyAt), not raw image presence alone.
    return this.inactiveTickIndices("chimerax");
  };

  TrajectoryVolumeState.prototype.hasGeneratedTrajectory = function () {
    return !!this._generated && (this.decodedCount() >= 2 || !!this._cacheId);
  };

  TrajectoryVolumeState.prototype.setGenerated = function (on, cacheId) {
    this._generated = !!on;
    this._cacheId = on ? String(cacheId || this._cacheId || "") : "";
    this._emit("generated");
  };

  TrajectoryVolumeState.prototype.cacheId = function () {
    return this._cacheId || "";
  };

  TrajectoryVolumeState.prototype.attachDecodeCache = function (cacheId, slots) {
    this._generated = true;
    this._cacheId = String(cacheId || "");
    this.setSubsetSlotIndices(slots, this._cacheId);
    this._emit("attach-cache");
  };

  /**
   * A decode ended: the files its cache ``cacheId`` holds. First the volumes it kept
   * of the cache ``opts.keptFrom`` (``opts.keptCacheIndices``, their places there),
   * under the keys they have; then the ``opts.decoded`` volumes it decoded, under
   * new keys, which are returned in the order of the decode for their volumes to
   * carry.
   */
  TrajectoryVolumeState.prototype.registerDecodeCache = function (cacheId, opts) {
    opts = opts || {};
    cacheId = String(cacheId || "");
    if (!cacheId) return [];
    var from = this._cacheFiles[String(opts.keptFrom || "")] || [];
    var keys = (opts.keptCacheIndices || []).map(function (k) {
      k = Math.floor(Number(k));
      // A kept volume this page knows no key of is a file of the new cache's own.
      return k >= 0 && k < from.length ? from[k] : null;
    });
    var fresh = [];
    var n = Math.max(0, finiteInt(opts.decoded, 0));
    for (var i = 0; i < n; i++) fresh.push(fileKey(cacheId, keys.length + i));
    keys = keys.map(function (key, k) { return key || fileKey(cacheId, k); });
    this._cacheFiles[cacheId] = keys.concat(fresh);
    return fresh;
  };

  /** How many volumes the cache holds, as far as this page was told (0: not told). */
  TrajectoryVolumeState.prototype.cacheSize = function (cacheId) {
    var keys = this._cacheFiles[String(cacheId || this._cacheId || "")];
    return keys ? keys.length : 0;
  };

  /** The place in the cache of the file that ``vol`` is, or -1. */
  TrajectoryVolumeState.prototype.cacheIndexOfVolume = function (vol, cacheId) {
    var keys = this._cacheFiles[String(cacheId || this._cacheId || "")];
    var key = fileKeyOf(vol);
    return keys && key != null ? keys.indexOf(key) : -1;
  };

  /** The place in the cache of the file that the volume at slot ``i`` is, or -1. */
  TrajectoryVolumeState.prototype.cacheIndexAt = function (i, cacheId) {
    var rec = this._recAt(i);
    return rec ? this.cacheIndexOfVolume(rec.volume, cacheId) : -1;
  };

  /**
   * The place in the cache of the file of the volume noted under ``id``, on the path
   * or off it (a particle taken off, which comes back with its volume), or -1.
   */
  TrajectoryVolumeState.prototype.cacheIndexOfId = function (id, cacheId) {
    var rec = this._byKey[asId(id)];
    return rec ? this.cacheIndexOfVolume(rec.volume, cacheId) : -1;
  };

  /**
   * A copy of the decoded volume noted under ``id``, or null: what a slot that takes
   * the id again holds (a particle put back on the path comes back with the volume
   * decoded for it). Not its image, which may be of a view no longer shown.
   */
  TrajectoryVolumeState.prototype.rememberedVolume = function (id) {
    var rec = this._byKey[asId(id)];
    var vol = rec && !rec.stale ? rec.volume : null;
    if (!vol || !(vol.volume_b64 || vol.decoded === true)) return null;

    return cloneVol(vol);
  };

  /** The key of the file at place ``k`` of the cache, or null. */
  TrajectoryVolumeState.prototype.cacheFileKey = function (k, cacheId) {
    var keys = this._cacheFiles[String(cacheId || this._cacheId || "")];
    k = Math.floor(Number(k));
    return keys && Number.isFinite(k) && k >= 0 && k < keys.length ? keys[k] : null;
  };

  /** The slots whose volume is the file at place ``k`` of the cache, in path order. */
  TrajectoryVolumeState.prototype.slotsOfCacheIndex = function (k, cacheId) {
    var key = this.cacheFileKey(k, cacheId);
    var slots = [];
    if (key == null) return slots;
    this._slotRecords().forEach(function (rec, i) {
      if (fileKeyOf(rec.volume) === key) slots.push(i);
    });
    return slots;
  };

  /**
   * How many slots of the path hold a volume of the decode whose cache is
   * ``cacheId``: a file of the cache (one whose point owes it again too), or a
   * volume decoded here that is no file of it (a volume file of cryodrgn analyze).
   * The count stops at ``atLeast`` if given.
   */
  TrajectoryVolumeState.prototype.decodeVolumeCount = function (cacheId, atLeast) {
    var files = Object.create(null);
    (this._cacheFiles[String(cacheId || this._cacheId || "")] || []).forEach(function (key) {
      files[key] = true;
    });
    var n = 0;
    var recs = this._slotRecords();
    for (var i = 0; i < recs.length && !(atLeast && n >= atLeast); i++) {
      var key = fileKeyOf(recs[i].volume);
      if ((key != null && files[key]) || recDecoded(recs[i])) n++;
    }
    return n;
  };

  /**
   * Per volume of the cache, in the cache's order, the slot its volume stands at, or
   * -1 for one that is on no slot (taken off the path, or its point moved away). A
   * volume at several slots (a path through one particle twice) is named at the
   * first. ``null`` for a cache this page was not told the files of.
   */
  TrajectoryVolumeState.prototype.subsetSlotIndices = function (cacheId) {
    var keys = this._cacheFiles[String(cacheId || this._cacheId || "")];
    if (!keys || !keys.length) return null;
    var slotOf = Object.create(null);
    var recs = this._slotRecords();
    for (var i = recs.length - 1; i >= 0; i--) {
      var key = fileKeyOf(recs[i].volume);
      if (key != null) slotOf[key] = i;
    }
    return keys.map(function (key) {
      return slotOf[key] != null ? slotOf[key] : -1;
    });
  };

  /**
   * For a decode that keeps this cache's volumes: the volumes still wanted, by their
   * place in the cache, and the slot of each. Wanted are the volumes on a slot, and
   * those noted under the key of a point that is off the path (-1), which come back
   * with it.
   */
  TrajectoryVolumeState.prototype.keptCacheVolumes = function (cacheId) {
    var keys = this._cacheFiles[String(cacheId || this._cacheId || "")];
    var slots = this.subsetSlotIndices(cacheId);
    if (!keys || !slots) return null;
    var remembered = Object.create(null);
    Object.keys(this._byKey).forEach(function (key) {
      var file = fileKeyOf(this._byKey[key].volume);
      if (file != null) remembered[file] = true;
    }, this);
    var kept = { cacheIndices: [], slotIndices: [] };
    for (var k = 0; k < keys.length; k++) {
      if (slots[k] < 0 && !remembered[keys[k]]) continue;
      kept.cacheIndices.push(k);
      kept.slotIndices.push(slots[k]);
    }
    return kept;
  };

  /**
   * Say which slot each volume of the cache stands at (``indices``, in the cache's
   * order; -1 for none): the volume there becomes that file, a slot with no volume
   * gets the marker of one, and a volume of the cache that no slot the list names
   * shows is no longer a file of it. For a decode put back as a whole (a particle set
   * taken back, a load of the cache): slot changes need no call, the volumes carry
   * their keys.
   */
  TrajectoryVolumeState.prototype.setSubsetSlotIndices = function (indices, cacheId) {
    cacheId = String(cacheId || this._cacheId || "");
    if (!cacheId || !indices || !indices.length) {
      this._emit("subset");
      return this;
    }
    var keys = this._cacheFiles[cacheId];
    if (!keys || keys.length !== indices.length) {
      keys = indices.map(function (_slot, k) { return fileKey(cacheId, k); });
      this._cacheFiles[cacheId] = keys;
    }
    var pts = this._points();
    var n = pts.keys.length;
    var wanted = Object.create(null);
    indices.forEach(function (slot, k) {
      slot = slotIndex(slot, n);
      if (slot >= 0 && !wanted[pts.keys[slot]]) {
        wanted[pts.keys[slot]] = { file: keys[k], slot: slot };
      }
    });
    var seen = Object.create(null);
    pts.keys.forEach(function (key) {
      if (seen[key]) return;
      seen[key] = true;
      var vol = this._rec(key).volume;
      var has = fileKeyOf(vol);
      var want = wanted[key];
      if (want) {
        if (has === want.file) return;
        this._note(key, {
          volume: Object.assign(
            vol ? cloneVol(vol) : { index: want.slot, decoded: true },
            { file_key: want.file }
          )
        });
      } else if (has != null && keys.indexOf(has) >= 0) {
        var bare = cloneVol(vol);
        delete bare.file_key;
        this._note(key, { volume: bare });
      }
    }, this);
    this._emit("subset");
    return this;
  };

  TrajectoryVolumeState.prototype.toPayload = function () {
    var n = this.slotCount();
    var vols = this.volumes();
    return {
      volumes: vols,
      slots: vols.slice(),
      images: this.images(),
      ids: this.ids(),
      meta: this.meta(),
      match: this.match(),
      expectedVolumeCount: n,
      expected_volume_count: n,
      volume_cache_id: this._cacheId || undefined,
      slot_indices: this.subsetSlotIndices() || undefined
    };
  };

  /**
   * The page's list of the path's slots: ``ids``, ``volumes`` and ``images``, slot by
   * slot. The slots stay the path's points: what the list holds is noted under its
   * ids, and for the slots without one under their points' keys if the list is of the
   * path's points as they are; an entry the list leaves out, or an empty one for an id
   * the path has no point of, says nothing. (Read as empty, the page's list of the path
   * as it was about to be, with a particle the path had taken off a moment to put
   * back, took the particle's volume away.)
   */
  TrajectoryVolumeState.prototype.replaceSlots = function (ids, volumes, images) {
    ids = (ids || []).map(asId);
    var n = ids.length;
    var pts = this._points();
    var samePoints = pts.keys.length === n && ids.every(function (id, i) {
      return id === asId(pts.points[i].id);
    });
    this._noteList(ids, (volumes || []).slice(0, n), (images || []).slice(0, n), samePoints,
      true);
    this._emit("replace");
    return this;
  };

  /** The volume of slot ``i``'s point is ``vol`` (null: none). */
  TrajectoryVolumeState.prototype.setDecoded = function (i, vol) {
    i = Math.floor(Number(i));
    if (!Number.isFinite(i) || i < 0 || i >= this.slotCount()) return this;
    var pts = this._points();
    var n = pts.keys.length;
    var stamped = vol ? stampVol(vol, pts.points[i].xy, i, n) : null;
    if (stamped && typeof stamped === "object") stamped.index = i;
    // Never clear stale on decode alone. A point moved by hand stays in ChimeraX render
    // debt until setRendered writes a frame at the new XY. (Clearing stale here let
    // catalog seeding put old endpoint pictures back and zero Decode/Render debt while
    // the page display still nulled invalidated ticks.) The point has its volume, or
    // has lost it: a decode on its way for it is no longer awaited.
    this._note(pts.keys[i], { volume: stamped, pending: null });
    this._emit("decode");
    return this;
  };

  /** The picture of slot ``i``'s volume is ``imageB64`` (null: none); a picture makes its
   *  point owe nothing more for having moved. */
  TrajectoryVolumeState.prototype.setRendered = function (i, imageB64) {
    i = Math.floor(Number(i));
    if (!Number.isFinite(i) || i < 0 || i >= this.slotCount()) return this;
    var key = this._points().keys[i];
    this._note(key, imageB64 ? { image: imageB64, stale: false } : { image: null });
    this._emit("render");
    return this;
  };

  /**
   * The volume at slot ``i`` as a reply names it: ``{id, file, key}``, the slot's id, the
   * key of its decoded file (either may be null) and its point's key. Null for no such
   * slot.
   */
  TrajectoryVolumeState.prototype.slotIdentityAt = function (i) {
    var pts = this._points();
    i = slotIndex(i, pts.keys.length);
    if (i < 0) return null;
    var key = pts.keys[i];

    return { id: asId(pts.points[i].id), file: fileKeyOf(this._rec(key).volume), key: key };
  };

  /** ``slotIdentityAt`` for every slot, in path order. */
  TrajectoryVolumeState.prototype.slotIdentities = function () {
    var out = [];
    for (var i = 0; i < this.slotCount(); i++) out.push(this.slotIdentityAt(i));
    return out;
  };

  /**
   * Pictures of volumes, each ``{id, file, key, image}`` with the volume named as
   * ``slotIdentityAt`` named it when the picture was asked for. Each goes to every slot
   * that shows that volume now: the volume of that id or key (and that file, where
   * both name one), or, for a volume named by neither, the one that is that file.
   * Slots, their ids and their volumes stay as they are. Returns the slots that got a
   * picture.
   */
  TrajectoryVolumeState.prototype.applyPictures = function (pictures) {
    var set = [];
    (pictures || []).forEach(function (pic) {
      if (!pic || !pic.image) return;
      var name = asId(pic.id) || asId(pic.key);
      var file = pic.file != null ? String(pic.file) : null;
      if (!name && !file) return;
      var pts = this._points();
      for (var i = 0; i < pts.keys.length; i++) {
        var key = pts.keys[i];
        var now = fileKeyOf(this._rec(key).volume);
        var same = name ? key === name && !(file && now && now !== file) : now === file;
        if (!same) continue;
        this.setRendered(i, pic.image);
        set.push(i);
      }
    }, this);
    return set;
  };

  /** The volume at slot ``i`` is no longer of its point: owed again, and a decode on
   *  its way for the point as it was is not awaited there. */
  TrajectoryVolumeState.prototype.markStale = function (i) {
    var key = this.slotKeyAt(i);
    if (key != null) this._note(key, { stale: true, pending: null });
    this._emit("stale");
    return this;
  };

  /** The point at slot ``i`` owes nothing for having moved: its volume is its own. */
  TrajectoryVolumeState.prototype.clearStaleAt = function (i) {
    var key = this.slotKeyAt(i);
    if (key != null && this._rec(key).stale) {
      this._note(key, { stale: false });
      this._emit("stale");
    }
    return this;
  };

  /** No point owes anything for having moved, on the path or off it. */
  TrajectoryVolumeState.prototype.clearStale = function () {
    this._clearMark("stale");
    this._emit("stale");
    return this;
  };

  /** The slots whose points owe their volumes again (``markStale``), in path order. */
  TrajectoryVolumeState.prototype.staleIndices = function () {
    return this._markedIndices("stale");
  };

  /**
   * The point at slot ``i`` was moved off the sample its id names (an end of the
   * direct tab's line dragged off its catalog volume): its tick reads as a volume of
   * the path, and no volume or frame of that sample stands for its own. The mark stays
   * through its decode and render, and goes with the point wherever the path puts it.
   */
  TrajectoryVolumeState.prototype.markDetached = function (i) {
    var key = this.slotKeyAt(i);
    if (key != null) this._note(key, { detached: true });
    this._emit("detached");
    return this;
  };

  /** Whether the point at slot ``i`` was moved off its sample (``markDetached``). */
  TrajectoryVolumeState.prototype.isDetached = function (i) {
    var rec = this._recAt(i);
    return !!(rec && rec.detached);
  };

  /** No point is off its sample any more, on the path or off it (a new path). */
  TrajectoryVolumeState.prototype.clearDetached = function () {
    this._clearMark("detached");
    this._emit("detached");
    return this;
  };

  /** The slots whose points were moved off their samples, in path order. */
  TrajectoryVolumeState.prototype.detachedIndices = function () {
    return this._markedIndices("detached");
  };

  TrajectoryVolumeState.prototype._clearMark = function (name) {
    Object.keys(this._byKey).forEach(function (key) {
      this._byKey[key][name] = false;
    }, this);
  };

  TrajectoryVolumeState.prototype._markedIndices = function (name) {
    var out = [];
    this._slotRecords().forEach(function (rec, i) {
      if (rec[name]) out.push(i);
    });
    return out;
  };

  /**
   * The decode ``job`` asks for the volumes of the slots ``indices``: each point is
   * marked with the decode and the slot it has now, and the mark follows the point
   * until the reply (``placeDecoded``). One decode at a time: the marks of any other go.
   */
  TrajectoryVolumeState.prototype.markDecodeRequest = function (job, indices) {
    this.dropDecodeMarks();
    job = String(job == null ? "" : job);
    var keys = this._points().keys;
    (indices || []).forEach(function (slot) {
      slot = slotIndex(slot, keys.length);
      if (slot >= 0) this._note(keys[slot], { pending: { job: job, slot: slot } });
    }, this);
    return this;
  };

  /** The marks of the decode ``job`` go (of every decode, with no ``job``): it failed,
   *  or the path it was for is gone. */
  TrajectoryVolumeState.prototype.dropDecodeMarks = function (job) {
    var every = job == null;
    job = String(job);
    Object.keys(this._byKey).forEach(function (key) {
      var mark = this._byKey[key].pending;
      if (mark && (every || mark.job === job)) this._byKey[key].pending = null;
    }, this);
    return this;
  };

  /** Whether a decode on its way is for the point at slot ``i``. */
  TrajectoryVolumeState.prototype.decodeAwaitedAt = function (i) {
    var rec = this._recAt(i);
    return !!(rec && rec.pending);
  };

  /** Whether a decode on its way is for any point, on the path or taken off it: what
   *  the points hold then includes volumes still to come, which go where they go. */
  TrajectoryVolumeState.prototype.awaitsDecode = function () {
    return Object.keys(this._byKey).some(function (key) {
      return !!this._byKey[key].pending;
    }, this);
  };

  /**
   * The slots marked by the decode ``job`` now, each with the slot it had when the
   * decode asked for it: ``[[slot now, slot asked], ...]`` in path order.
   */
  TrajectoryVolumeState.prototype.decodeMarks = function (job) {
    job = String(job == null ? "" : job);
    var out = [];
    this._slotRecords().forEach(function (rec, i) {
      if (rec.pending && rec.pending.job === job) out.push([i, rec.pending.slot]);
    });
    return out;
  };

  /**
   * The reply of the decode ``job``: ``volumes`` by the slot each was asked for at.
   * Each goes under every key that holds its mark now: to the slots that show it,
   * wherever the path has put their points, and for a point taken off the path
   * meanwhile, to wait for it to come back. Marks the reply has no volume for go.
   * Returns the slots that got a volume.
   */
  TrajectoryVolumeState.prototype.placeDecoded = function (job, volumes) {
    job = String(job == null ? "" : job);
    volumes = volumes || {};
    var pts = this._points();
    var n = pts.keys.length;
    var placed = [];
    var got = Object.create(null);
    pts.keys.forEach(function (key, i) {
      var rec = this._byKey[key];
      if (!(key in got)) {
        if (!rec || !rec.pending || rec.pending.job !== job) return;
        var vol = volumes[rec.pending.slot] || null;
        got[key] = !!vol;
        this._note(key, vol ? { volume: stampVol(vol, pts.points[i].xy, i, n), pending: null }
          : { pending: null });
      }
      if (got[key]) placed.push(i);
    }, this);
    Object.keys(this._byKey).forEach(function (key) {
      var rec = this._byKey[key];
      var mark = rec.pending;
      if (!mark || mark.job !== job) return;
      rec.pending = null;
      var vol = volumes[mark.slot];
      if (vol) {
        rec.volume = cloneVol(vol);
        rec.stale = false;
      }
    }, this);
    this._emit("decode-result");

    return placed;
  };

  /**
   * Forget what is noted for the volumes off the path whose ids are not in ``keepIds``,
   * so that a mode handoff cannot bring their old frames back onto points that come to
   * take those ids.
   */
  TrajectoryVolumeState.prototype.forgetIdsExcept = function (keepIds) {
    var keep = Object.create(null);
    (keepIds || []).forEach(function (id) {
      id = asId(id);
      if (id) keep[id] = true;
    });
    this._points().keys.forEach(function (key) { keep[key] = true; });
    Object.keys(this._byKey).forEach(function (key) {
      if (!keep[key]) delete this._byKey[key];
    }, this);
    return this;
  };

  TrajectoryVolumeState.prototype.applyDecodeResult = function (res) {
    res = res || {};
    if (res.cacheId || res.volume_cache_id) {
      this._cacheId = String(res.cacheId || res.volume_cache_id || "");
      this._generated = true;
    }
    var slotIndices = res.slot_indices || res.slotIndices || null;
    // The volumes of a cache this page was told the files of say which file each is,
    // and a reply's list is then of the volumes it brings (those decoded now, those
    // drawn again), not of the cache. Only for a cache not known here does the list
    // say which slot each of its volumes stands at (below, once they stand there).
    var listNamesTheFiles = !!(slotIndices && slotIndices.length && !res.keyed
      && !(this.cacheSize(this._cacheId) > 0));
    var entries = [];
    if (res.volumesByIndex) {
      Object.keys(res.volumesByIndex).forEach(function (key) {
        var idx = finiteInt(key, -1);
        if (idx >= 0) entries.push([idx, res.volumesByIndex[key]]);
      });
    }
    if (res.volumesById) {
      var ids = this.ids();
      Object.keys(res.volumesById).forEach(function (id) {
        var idx = ids.indexOf(String(id));
        if (idx >= 0) entries.push([idx, res.volumesById[id]]);
      });
    }
    var vols = res.volumes || null;
    if (Array.isArray(vols)) {
      // slot_indices maps a *compact* volumes list onto path slots. A full-path
      // (or otherwise length-mismatched) array must stay positional — otherwise
      // toPayload()'s leftover subset slot_indices remaps volumes[0] onto slot 1.
      var useVolSlotMap = Array.isArray(slotIndices)
        && slotIndices.length > 0
        && slotIndices.length === vols.length;
      for (var i = 0; i < vols.length; i++) {
        var vol = vols[i];
        if (!vol) continue;
        var idx = vol.index != null ? finiteInt(vol.index, i) : (
          useVolSlotMap ? finiteInt(slotIndices[i], i) : i
        );
        if (idx >= 0) entries.push([idx, vol]);
      }
    }
    // Slots of one key are one volume: of those the reply gives them, the one decoded
    // now, a file of its cache, is the key's. Put on slot after slot, the last would
    // decide, and a slot still showing an older decode's volume would put it back.
    var mine = this._cacheId ? this._cacheId + "#" : null;
    var decodedNow = function (entry) {
      var key = fileKeyOf(entry[1]);
      return !!(mine && key && key.indexOf(mine) === 0);
    };
    entries.filter(function (e) { return !decodedNow(e); })
      .concat(entries.filter(decodedNow))
      .forEach(function (e) { this.setDecoded(e[0], e[1]); }, this);
    // After the volumes: one put on a slot takes the place of what stood there, the
    // name of its file included.
    if (listNamesTheFiles) this.setSubsetSlotIndices(slotIndices);
    if (this.decodedCount() >= 2 || this._cacheId) this._generated = true;
    this._emit("decode-result");
    return this;
  };

  TrajectoryVolumeState.prototype.applyRenderResult = function (res) {
    res = res || {};
    var slotIndices = res.slot_indices || res.slotIndices || null;
    var pathSlots = this.slotCount();
    if (res.imagesByIndex) {
      Object.keys(res.imagesByIndex).forEach(function (key) {
        var idx = finiteInt(key, -1);
        if (idx < 0) return;
        if (pathSlots >= 2 && idx >= pathSlots) return;
        this.setRendered(idx, res.imagesByIndex[key]);
      }, this);
    }
    if (res.imagesById) {
      var ids = this.ids();
      Object.keys(res.imagesById).forEach(function (id) {
        var idx = ids.indexOf(String(id));
        if (idx >= 0) this.setRendered(idx, res.imagesById[id]);
      }, this);
    }
    var imgs = res.images || null;
    if (Array.isArray(imgs)) {
      // Compact PNG lists align with slot_indices 1:1. Full-path image arrays
      // (length === path, or any length mismatch) are positional — reusing a
      // stale subset slot_indices list would copy images[0] onto slot 1 and
      // make adjacent direct-trace ticks show the same ChimeraX frame.
      var useImgSlotMap = Array.isArray(slotIndices)
        && slotIndices.length > 0
        && slotIndices.length === imgs.length;
      for (var i = 0; i < imgs.length; i++) {
        var img = cloneImage(imgs[i]);
        if (!img) continue;
        var idx = useImgSlotMap ? finiteInt(slotIndices[i], i) : i;
        if (idx < 0) continue;
        // Positional dense arrays must not grow past the current path (stale
        // PC1×10 finishes after nPoints shrink).
        if (pathSlots >= 2 && idx >= pathSlots) continue;
        this.setRendered(idx, img);
      }
    }
    this._emit("render-result");
    return this;
  };

  /**
   * The path is gone, and what is noted for its volumes. With ``opts.keepDecoded`` its decode stays (Reset on the waypoint tab,
   * back to the volumes the decode is of): each decoded file stays noted under the key
   * of its volume, for the point that has the key again. Not its image, which the page
   * gives back when it is of the view shown. (The files were only told by the slots:
   * emptied, they were all owed again in the slice and 3-D viewers, which load them
   * from the cache by their slots.)
   */
  TrajectoryVolumeState.prototype.clear = function (opts) {
    var kept = Object.create(null);
    if (opts && opts.keepDecoded) {
      Object.keys(this._byKey).forEach(function (key) {
        var rec = this._byKey[key];
        if (fileKeyOf(rec.volume) == null) return;
        kept[key] = emptyRecord();
        kept[key].volume = rec.volume;
        POINT_MARKS.forEach(function (name) { kept[key][name] = !!rec[name]; });
      }, this);
    }
    this._byKey = kept;
    this._generated = false;
    this._cacheId = "";
    this._emit("clear");
    return this;
  };

  /**
   * Snapshot for bridging legacy page globals.
   */
  TrajectoryVolumeState.prototype.snapshot = function () {
    var marks = { stale: {}, detached: {} };
    this._slotRecords().forEach(function (rec, i) {
      POINT_MARKS.forEach(function (name) {
        if (rec[name]) marks[name][i] = true;
      });
    });
    return {
      ids: this.ids(),
      volumes: this.volumes(),
      images: this.images(),
      xy: this.pathXy(),
      meta: this.meta(),
      match: this.match(),
      stale: marks.stale,
      detached: marks.detached,
      generated: this._generated,
      cacheId: this._cacheId,
      subsetSlotIndices: this.subsetSlotIndices(),
      ready: this.decodedCount() > 0 || this.renderedCount() > 0
    };
  };

  TrajectoryVolumeState.prototype.loadSnapshot = function (snap) {
    if (!snap) return this.clear();
    this.replaceSlots(snap.ids, snap.volumes, snap.images);
    var pts = this._points();
    var ids = (snap.ids || []).map(asId);
    var aligned = ids.length === pts.keys.length && ids.every(function (id, i) {
      return id === asId(pts.points[i].id);
    });
    // A snapshot that gives a kind of mark (``stale``, ``detached``) sets it for the
    // points of its slots; one that does not keeps the marks noted for them.
    POINT_MARKS.forEach(function (name) {
      if (snap[name] === undefined || !aligned) return;
      var given = snap[name] || {};
      pts.keys.forEach(function (key, i) { this._note(key, oneMark(name, !!given[i])); }, this);
    }, this);
    this._generated = !!snap.generated;
    this._cacheId = String(snap.cacheId || "");
    // The volumes say which file each is. A snapshot of volumes that name no file of
    // the cache (built from a reply, or kept from before the files had keys) comes
    // with the list of their slots instead.
    if (this._cacheId && Array.isArray(snap.subsetSlotIndices)
        && snap.subsetSlotIndices.length) {
      var named = false;
      for (var ki = 0; ki < pts.keys.length && !named; ki++) {
        named = this.cacheIndexAt(ki, this._cacheId) >= 0;
      }
      if (!named) this.setSubsetSlotIndices(snap.subsetSlotIndices, this._cacheId);
    }
    this._emit("load");
    return this;
  };

  global.CryoTrajectoryVolumeState = TrajectoryVolumeState;
  global.CryoTrajectoryVolumeStateUtils = {
    pathParamT: pathParamT,
    normalizePathXY: normalizePathXY,
    latentXyMatchAtol: latentXyMatchAtol,
    xyMatchesLatent: xyMatchesLatent,
    finiteInt: finiteInt,
    placeKey: placeKey,
    volumeKeys: volumeKeys
  };
})(typeof window !== "undefined" ? window : this);
