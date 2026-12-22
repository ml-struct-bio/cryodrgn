/**
 * Trajectory path model for the cryoDRGN trajectory creator.
 *
 * Path geometry and mode-specific mutation live here. Every path reads and writes one
 * plain state object, its ``store`` (``newState``): the session holds it, and the page
 * reads it as ``pathState``. The path itself is one list of points (``makePoint``),
 * changed only through ``setPoints``; the lists the page reads of it (its waypoints'
 * rows, its points' places, rows and colours) are drawn from that list.
 *
 * Hierarchy:
 *   TrajectoryPath
 *     ├── DirectTracePath  — latent-space polyline (start/end + editable samples)
 *     └── WaypointPath     — particle / catalog volume waypoints
 */
(function (global) {
  "use strict";

  function asFiniteNumber(v) {
    var n = Number(v);
    return Number.isFinite(n) ? n : NaN;
  }

  function cloneXY(pt) {
    if (!pt || pt.length < 2) return null;
    var x = asFiniteNumber(pt[0]);
    var y = asFiniteNumber(pt[1]);
    if (!Number.isFinite(x) || !Number.isFinite(y)) return null;
    return [x, y];
  }

  function cloneXYList(list) {
    if (!list || !list.length) return null;
    var out = [];
    for (var i = 0; i < list.length; i++) {
      var pt = cloneXY(list[i]);
      if (!pt) return null;
      out.push(pt);
    }
    return out;
  }

  function cloneRowList(list) {
    if (!list || !list.length) return null;
    return list.map(function (r) { return Number(r); }).filter(function (r) {
      return Number.isFinite(r);
    });
  }

  function linearXYFromEndpoints(start, end, nPoints) {
    start = cloneXY(start);
    end = cloneXY(end);
    if (!start || !end) return null;
    nPoints = Math.max(2, parseInt(nPoints, 10) || 2);
    var out = [];
    for (var i = 0; i < nPoints - 1; i++) {
      var t = i / (nPoints - 1);
      out.push([
        start[0] + t * (end[0] - start[0]),
        start[1] + t * (end[1] - start[1])
      ]);
    }
    // The last point is the end itself. (Worked out, it was off it by a rounding, and
    // the line's end was not its last point.)
    out.push(end);
    return out;
  }

  /* ── The path's points ─────────────────────────────────────────────── */

  /**
   * A point of the path: the particle it stands on (``row``, a plot row; null for a
   * point of a line between particles), where it is on the plot's axes (``xy``; null
   * until it is known there), whether it is a waypoint (a point the path was asked to
   * go through; the points between waypoints are samples, which a reply or a line put
   * there), the colour of its marker (``color``; null where none was given) and the id
   * of its volume (``id``: a catalog volume's id, ``custom:<row>`` for a particle as
   * itself, null for a point of a line known by its place alone). A point of a line
   * snapped to particles also keeps where the line put it before the snap (``drawn``;
   * null where that is ``xy``): the line is laid again from there (``drawnXY``). A
   * point is never changed: an edit makes a new one.
   */
  function makePoint(row, xy, waypoint, color, id, drawn) {
    var r = row == null || row === "" ? NaN : Number(row);
    var pt = cloneXY(xy);
    var at = pt ? cloneXY(drawn) : null;

    return Object.freeze({
      row: Number.isFinite(r) ? r : null,
      xy: pt ? Object.freeze(pt) : null,
      waypoint: !!waypoint,
      color: color == null || color === "" ? null : String(color),
      id: id == null || id === "" ? null : String(id),
      drawn: at ? Object.freeze(at) : null
    });
  }

  /**
   * The point ``p`` with the fields of ``change`` in place of its own. One put at
   * another place (``xy``: a drag, other axes) is drawn there.
   */
  function withPoint(p, change) {
    var moved = "xy" in change;

    return makePoint(
      "row" in change ? change.row : p.row,
      moved ? change.xy : p.xy,
      "waypoint" in change ? change.waypoint : p.waypoint,
      "color" in change ? change.color : p.color,
      "id" in change ? change.id : p.id,
      moved ? null : p.drawn
    );
  }

  /** The particles of ``points``, one per point, or null where one stands on none. */
  function rowsOfPoints(points) {
    var rows = [];
    for (var i = 0; i < points.length; i++) {
      if (points[i].row == null) return null;
      rows.push(points[i].row);
    }

    return rows;
  }

  /**
   * The points of a path given as parallel lists: ``waypoints`` (the plot rows it goes
   * through, in order), ``rows``, ``xy`` and ``drawn`` (of all its points, waypoints and
   * samples alike), ``colors``, ``ids`` (of all its points, or of its waypoints), and
   * ``line`` (the direct tab's line: its points are samples). A waypoint is the first
   * point at its particle after the one before; on a path without rows (a line laid
   * through its waypoints) the waypoints are its points at equal steps, as the line was
   * made. Lists that do not fit together give the waypoints alone, which their samples
   * are then made anew between.
   */
  function pointsFrom(spec) {
    spec = spec || {};
    var waypoints = spec.line ? [] : cloneRowList(spec.waypoints) || [];
    var rows = cloneRowList(spec.rows);
    var xy = spec.xy && spec.xy.length ? spec.xy : null;
    var colors = spec.colors || [];
    var ids = spec.ids || [];
    if (rows && xy && xy.length !== rows.length) xy = null;
    var n = rows ? rows.length : xy ? xy.length : waypoints.length;
    var drawn = xy && spec.drawn && spec.drawn.length === n ? spec.drawn : [];
    var waypointIds = ids.length === waypoints.length ? ids : [];
    var pointIds = ids.length === n ? ids : [];
    var isWaypoint = [];
    var i;
    if (waypoints.length && n !== waypoints.length) {
      var found = 0;
      if (rows) {
        for (i = 0; i < n; i++) {
          isWaypoint.push(found < waypoints.length && rows[i] === waypoints[found]);
          if (isWaypoint[i]) found++;
        }
      } else if (waypoints.length >= 2 && (n - 1) % (waypoints.length - 1) === 0) {
        var step = (n - 1) / (waypoints.length - 1);
        for (i = 0; i < n; i++) isWaypoint.push(i % step === 0);
        found = waypoints.length;
      }
      if (found !== waypoints.length) {
        return waypoints.map(function (row, k) {
          return makePoint(row, null, true, null, waypointIds[k]);
        });
      }
    }
    var out = [];
    var w = 0;
    for (i = 0; i < n; i++) {
      var waypoint = n === waypoints.length || !!isWaypoint[i];
      var row = waypoint ? waypoints[w] : rows ? rows[i] : null;
      var id = pointIds.length ? pointIds[i] : waypoint ? waypointIds[w] : null;
      if (waypoint) w++;
      out.push(makePoint(row, xy ? xy[i] : null, waypoint, colors[i], id, drawn[i]));
    }

    return out;
  }

  /**
   * The lists the page reads, drawn from a state's points and made again only when they
   * change: the waypoints' rows (``anchorIndicesActive``), the rows of a path with
   * samples where every point stands on a particle (``trajPlotRows``), the points'
   * places on a path through particles (``anchorTrajXY``) or on the direct tab's line
   * (``editableTrajXY``), and their colours (``trajMarkerColors``). A path is at least
   * two points, and its places are known at all of them or none.
   */
  function pointViews(state) {
    var memo = state._pointViews;
    if (memo && memo.points === state.points && memo.line === state.line) return memo;
    var points = state.points || [];
    var line = !!state.line;
    var n = points.length;
    var waypointRows = [];
    var xy = [];
    var colors = [];
    var anyColor = false;
    var anySample = false;
    for (var i = 0; i < n; i++) {
      var p = points[i];
      if (p.waypoint) waypointRows.push(p.row);
      else anySample = true;
      if (xy && p.xy) xy.push(p.xy);
      else xy = null;
      colors.push(p.color);
      if (p.color != null) anyColor = true;
    }
    var rows = rowsOfPoints(points);
    var frozen = function (list) { return list ? Object.freeze(list) : null; };
    memo = {
      points: state.points,
      line: line,
      anchorIndicesActive: frozen(waypointRows.length ? waypointRows : null),
      trajPlotRows: frozen(anySample && rows && n >= 2 ? rows : null),
      anchorTrajXY: frozen(!line && xy && n >= 2 ? xy : null),
      editableTrajXY: frozen(line && xy && n >= 2 ? xy : null),
      trajMarkerColors: frozen(anyColor ? colors : null)
    };
    Object.defineProperty(state, "_pointViews", {
      value: memo, configurable: true, enumerable: false, writable: true
    });

    return memo;
  }

  var POINT_VIEWS = ["anchorIndicesActive", "trajPlotRows", "anchorTrajXY",
    "editableTrajXY", "trajMarkerColors"];

  /** Give ``state`` the read-only lists drawn from its points (``pointViews``). */
  function definePointViews(state) {
    POINT_VIEWS.forEach(function (name) {
      Object.defineProperty(state, name, {
        configurable: true,
        enumerable: true,
        get: function () { return pointViews(this)[name]; },
        set: function () {
          throw new Error("The path's " + name + " is drawn from its points: change those.");
        }
      });
    });

    return state;
  }

  /**
   * The waypoint selection, in the order of the path: the members with a waypoint of
   * their own (a catalog volume by its id, an Other particle by ``custom:<row>``) where
   * it is; after them the rest (a volume with no particle, an Other particle at a
   * k-means volume's waypoint, one not yet put on, all on a line) in the order they
   * were chosen. Only the members are stored.
   */
  function choiceViews(state) {
    var memo = state._choiceViews;
    if (memo && memo.points === state.points && memo.volIds === state._chosenVolIds
        && memo.rows === state._chosenRows) {
      return memo;
    }
    var at = Object.create(null);
    (state.points || []).filter(function (p) { return p.waypoint; }).forEach(function (p, i) {
      if (p.id != null && !(p.id in at)) at[p.id] = i;
    });
    function inPathOrder(members, idOf) {
      var placed = [];
      var rest = [];
      members.forEach(function (m) {
        (idOf(m) in at ? placed : rest).push(m);
      });
      placed.sort(function (a, b) { return at[idOf(a)] - at[idOf(b)]; });

      return Object.freeze(placed.concat(rest));
    }
    memo = {
      points: state.points,
      volIds: state._chosenVolIds,
      rows: state._chosenRows,
      manualSelectedVolIds: inPathOrder(state._chosenVolIds, String),
      manualActiveCustomPlotRows: inPathOrder(state._chosenRows, function (row) {
        return "custom:" + row;
      })
    };
    Object.defineProperty(state, "_choiceViews", {
      value: memo, configurable: true, enumerable: false, writable: true
    });

    return memo;
  }

  var CHOICE_VIEWS = {
    manualSelectedVolIds: "_chosenVolIds",
    manualActiveCustomPlotRows: "_chosenRows"
  };

  /**
   * Give ``state`` the waypoint selection's lists (``choiceViews``): a write sets which
   * members there are; their order is the path's.
   */
  function defineChoiceViews(state) {
    Object.keys(CHOICE_VIEWS).forEach(function (name) {
      var stored = CHOICE_VIEWS[name];
      Object.defineProperty(state, stored, {
        value: Object.freeze([]), configurable: true, enumerable: false, writable: true
      });
      Object.defineProperty(state, name, {
        configurable: true,
        enumerable: true,
        get: function () { return choiceViews(this)[name]; },
        set: function (members) {
          this[stored] = Object.freeze((members || []).slice());
        }
      });
    });

    return state;
  }

  /**
   * Make ``points`` the points of the path of ``state``; ``line``: they are the direct
   * tab's line, whose ends are then its first and last. The one place they change.
   */
  function setPoints(state, points, line) {
    state.points = Object.freeze((points || []).map(function (p) {
      return Object.isFrozen(p)
        ? p
        : makePoint(p.row, p.xy, p.waypoint, p.color, p.id, p.drawn);
    }));
    state.line = !!line;
    var n = state.points.length;
    if (state.line && n >= 2 && state.points[0].xy && state.points[n - 1].xy) {
      state.startXY = state.points[0].xy.slice();
      state.endXY = state.points[n - 1].xy.slice();
    }

    return state.points;
  }

  /**
   * The state of a page's path, as one plain object: the tab, the path's points and
   * the waypoints chosen for them. Paths (``store``) and the page read and write its
   * fields in place.
   */
  function newState() {
    return defineChoiceViews(definePointViews({
      // The tab and its line: "manual" is the waypoint tab; "direct" (a straight line
      // in latent space) and "nearest" (that line snapped to particles) the direct tab.
      trajectoryMode: "manual",
      // The waypoint tab's "Add points using graph traversal" and "Add points along
      // direct line": at most one is on.
      graphTraversalActive: false,
      manualVolumeSnapActive: false,
      // The path's points (``makePoint``), and whether they are the direct tab's line;
      // the lists drawn from them (``pointViews``) are read as fields of their own.
      points: Object.freeze([]),
      line: false,
      // The direct tab's line's two ends: its first and last points, and where it is
      // drawn again from while there is no line.
      startXY: null,
      endXY: null,
      // The k-means volumes at the path's anchors, as the coordinates reply gave them.
      anchorKmeansVolumeIds: [],
      // The waypoint tab's choice: the particles it lists (by plot row); its catalog
      // volumes (``manualSelectedVolIds``, by id) and listed particles on the path
      // (``manualActiveCustomPlotRows``), in the path's order (``choiceViews``); and
      // each catalog volume's marker on the plot, by id.
      manualCustomPlotRows: [],
      manualMarkersByVolId: {},
      // The volume ids of the path last laid by a coordinates reply (its analyze
      // volumes), and the ids of the direct tab's line's two ends.
      manualTrajectoryVolumeIds: [],
      directEndpointVolumeIds: [],
      // The path made on this state for its tab (``ensureCurrentPath``).
      currentPath: null
    }));
  }

  /**
   * @param {object} store  The path's state (``newState``), read and written in place.
   * @param {object} [hooks] Optional UI/API callbacks supplied by the page.
   */
  function TrajectoryPath(store, hooks) {
    this.store = store || {};
    this.hooks = hooks || {};
  }

  TrajectoryPath.prototype.kind = "base";

  TrajectoryPath.prototype.getMode = function () {
    return String(this.store.trajectoryMode || "manual");
  };

  TrajectoryPath.prototype.getAnchorRows = function () {
    return this.store.anchorIndicesActive || null;
  };

  TrajectoryPath.prototype.getPathXY = function () {
    var anchors = this.store.anchorTrajXY;
    if (anchors && anchors.length >= 2) return anchors;
    var editable = this.store.editableTrajXY;
    if (editable && editable.length >= 2) return editable;
    return null;
  };

  TrajectoryPath.prototype.getSamplePlotRows = function () {
    return this.store.trajPlotRows || null;
  };

  TrajectoryPath.prototype.getEditableXY = function () {
    return this.store.editableTrajXY || null;
  };

  TrajectoryPath.prototype.getStart = function () {
    return cloneXY(this.store.startXY);
  };

  TrajectoryPath.prototype.getEnd = function () {
    return cloneXY(this.store.endXY);
  };

  TrajectoryPath.prototype.setEndpoints = function (start, end) {
    this.store.startXY = cloneXY(start);
    this.store.endXY = cloneXY(end);
  };

  /** The path's points, in order (``makePoint``). */
  TrajectoryPath.prototype.points = function () {
    return this.store.points || [];
  };

  /** The particle of each of the path's points, or null where one stands on none. */
  TrajectoryPath.prototype.pointRows = function () {
    return rowsOfPoints(this.points());
  };

  /**
   * The path's points for a path through their particles in a new order: ``take(row,
   * id)`` gives its point at that particle that is the volume ``id``, or with no ``id``
   * its first waypoint there, else its first other point there; each once, and null
   * where none is left.
   */
  function pointsByRow(points) {
    var at = {};
    var used = {};
    points.forEach(function (p, i) {
      if (p.row != null) (at[p.row] = at[p.row] || []).push(i);
    });

    return function take(row, id) {
      var list = at[Number(row)] || [];
      var pick = -1;
      for (var k = 0; k < list.length; k++) {
        var i = list[k];
        if (used[i]) continue;
        if (id != null ? points[i].id === String(id)
          : pick < 0 || (points[i].waypoint && !points[pick].waypoint)) {
          pick = i;
          if (id != null) break;
        }
      }
      if (pick < 0) return null;
      used[pick] = true;

      return points[pick];
    };
  }

  /**
   * Make ``points``, new to the path, its points (``setPoints``), each with the id of
   * its volume: one that has none is told it where it can be. A particle's is the
   * page's for it (``hooks.slotIdForRow``; else the particle itself), on the waypoint
   * tab and on a line snapped to particles; the ends of the direct tab's line between
   * catalog volumes are those volumes (``directEndpointVolumeIds``); a point of a line
   * between them is known by its place alone.
   */
  TrajectoryPath.prototype._put = function (points, line) {
    var self = this;
    var byRow = this._namedByRow(line);
    var ends = line ? this.store.directEndpointVolumeIds || [] : [];
    var last = points.length - 1;

    return setPoints(this.store, points.map(function (p, i) {
      if (p.id != null) return p;
      var id = null;
      if (p.row != null && byRow) {
        id = self._idForRow(p.row);
      } else if (ends.length >= 2 && (i === 0 || i === last)) {
        id = ends[i === 0 ? 0 : ends.length - 1];
      }

      return id == null ? p : withPoint(p, { id: id });
    }), line);
  };

  /** Whether a point of the path (``line``: of the direct tab's line) is its particle. */
  TrajectoryPath.prototype._namedByRow = function (line) {
    return !line || this.getMode() === "nearest";
  };

  /** The id of the volume of a point at the particle ``row`` (``_put``). */
  TrajectoryPath.prototype._idForRow = function (row) {
    var rule = this.hooks.slotIdForRow;

    return typeof rule === "function" ? rule(row) : "custom:" + String(row);
  };

  /** The ids of the path's points, in order (null for a point known by its place). */
  TrajectoryPath.prototype.pointIds = function () {
    return this.points().map(function (p) { return p.id; });
  };

  /**
   * Each point known by its place alone takes the id ``ids`` gives at its place in the
   * list (null: none): a point of a line at a catalog volume, which it then shows and
   * decodes. Returns whether any did.
   */
  TrajectoryPath.prototype.namePoints = function (ids) {
    var points = this.points();
    if (!ids || ids.length !== points.length) return false;
    var named = false;
    var out = points.map(function (p, i) {
      var id = ids[i] == null || ids[i] === "" ? null : String(ids[i]);
      if (p.id != null || id == null) return p;
      named = true;

      return withPoint(p, { id: id });
    });
    if (named) setPoints(this.store, out, this.store.line);

    return named;
  };

  /**
   * Lay the path anew from parallel lists (``pointsFrom``). A waypoint at a particle the
   * path had a point at keeps that point's volume, unless ``ids`` says which it is.
   */
  TrajectoryPath.prototype.lay = function (spec) {
    spec = spec || {};
    var line = !!spec.line;
    if (!line && !spec.ids && spec.waypoints && spec.waypoints.length) {
      spec = Object.assign({}, spec, { ids: this.idsForRows(spec.waypoints) });
    }

    return this._put(pointsFrom(spec), line);
  };

  /**
   * The volumes the particles ``rows`` are as points new to the path, as the page names
   * them (``_idForRow``): a typed particle is itself, also where a PC sample's point is
   * at its particle.
   */
  TrajectoryPath.prototype.particleIds = function (rows) {
    var self = this;

    return (cloneRowList(rows) || []).map(function (row) { return self._idForRow(row); });
  };

  /**
   * The volumes a path through the particles ``rows``, in that order, takes of this
   * one's points (``pointsByRow``): where two of its volumes share a particle, the first
   * on the path comes first. Null for a particle the path has no point at.
   */
  TrajectoryPath.prototype.idsForRows = function (rows) {
    var take = pointsByRow(this.points());

    return (cloneRowList(rows) || []).map(function (row) {
      var was = take(row);

      return was ? was.id : null;
    });
  };

  /**
   * Lay the direct tab's line at ``xy``; its points keep their particles where they are
   * as many as before (a line snapped to particles, moved or laid again).
   */
  TrajectoryPath.prototype.layLine = function (xy) {
    var rows = this.pointRows();

    return this.lay({
      line: true,
      xy: xy,
      rows: rows && xy && rows.length === xy.length ? rows : null
    });
  };

  /**
   * The path goes through the waypoints ``rows``, in that order, each the volume
   * ``ids`` says (where given) or the one the path had at that particle: a path of
   * waypoints alone, each where it was on the plot (unknown for a new one). Samples
   * between them stay only while the waypoints do; others are made anew.
   */
  TrajectoryPath.prototype.setWaypoints = function (rows, ids) {
    rows = cloneRowList(rows) || [];
    ids = ids && ids.length === rows.length ? ids : null;
    var now = this.points().filter(function (p) { return p.waypoint; });
    var same = !this.store.line && rows.length === now.length
      && rows.every(function (row, i) {
        return row === now[i].row && (!ids || ids[i] == null || String(ids[i]) === now[i].id);
      });
    if (same) return this.points();
    var take = pointsByRow(this.points());
    var points = rows.map(function (row, k) {
      var id = ids ? ids[k] : null;
      var was = take(row, id);

      return was ? withPoint(was, { waypoint: true }) : makePoint(row, null, true, null, id);
    });

    return this._put(points, false);
  };

  /**
   * The path's points at ``indices`` (in that order) become its waypoints, each still
   * the volume it was, at ``xy`` where given: a densified path made a path of
   * waypoints, its samples particles chosen now. Laid again by their particles
   * (``lay``), a sample at the particle of a waypoint further on would take that
   * waypoint's volume, and the waypoint the sample's.
   */
  TrajectoryPath.prototype.keepAsWaypoints = function (indices, xy) {
    var points = this.points();
    var kept = (indices || []).map(function (i, k) {
      var p = points[i];
      var at = xy && xy[k] ? xy[k] : p && p.xy;

      return p ? withPoint(p, { waypoint: true, xy: at }) : null;
    });
    if (kept.indexOf(null) >= 0) return null;

    return this._put(kept, false);
  };

  /** Put the points at ``xy`` (one place per point); ``line`` as for ``setPoints``. */
  TrajectoryPath.prototype.setPlaces = function (xy, line) {
    var points = this.points();
    if (!xy || xy.length !== points.length) return false;
    setPoints(this.store, points.map(function (p, i) {
      return withPoint(p, { xy: xy[i] });
    }), line === undefined ? this.store.line : line);

    return true;
  };

  /**
   * Colour the points' markers: ``colors`` has one colour per point, or one per
   * waypoint; none (null) takes the colours off.
   */
  TrajectoryPath.prototype.setColors = function (colors) {
    var points = this.points();
    var list = colors || [];
    var nWaypoints = points.filter(function (p) { return p.waypoint; }).length;
    var byWaypoint = list.length !== points.length && list.length === nWaypoints;
    var w = 0;
    setPoints(this.store, points.map(function (p, i) {
      var color = byWaypoint ? (p.waypoint ? list[w++] : null) : list[i];

      return withPoint(p, { color: color });
    }), this.store.line);
  };

  /**
   * The plot's axes are about to change: the points' places and colours are not known
   * on the new ones. ``keepSamples``: a path whose every point stands on a particle
   * keeps them all; else its waypoints stay, without their samples.
   */
  TrajectoryPath.prototype.forgetPlaces = function (keepSamples) {
    var points = this.points();
    if (!(keepSamples && this.pointRows())) {
      points = points.filter(function (p) { return p.waypoint; });
    }
    setPoints(this.store, points.map(function (p) {
      return withPoint(p, { xy: null, color: null });
    }), this.store.line);
  };

  /** Put the point ``p`` ({row, xy, waypoint, color, id}) on at ``index``. */
  TrajectoryPath.prototype.insertPoint = function (index, p) {
    var points = this.points();
    index = Math.max(0, Math.min(points.length, Math.floor(Number(index)) || 0));
    var point = makePoint(p.row, p.xy, p.waypoint, p.color, p.id);
    if (point.id == null && point.row != null && this._namedByRow(this.store.line)) {
      point = withPoint(point, { id: this._idForRow(point.row) });
    }

    return setPoints(this.store, points.slice(0, index).concat([point], points.slice(index)),
      this.store.line);
  };

  /** Take off the points at ``indices``. */
  TrajectoryPath.prototype.removePointsAt = function (indices) {
    var off = {};
    (indices || []).forEach(function (i) { off[Math.floor(Number(i))] = true; });

    return setPoints(this.store, this.points().filter(function (p, i) {
      return !off[i];
    }), this.store.line);
  };

  /**
   * Move the point at ``index`` to ``xy`` (a drag): it is no longer its volume, which
   * it owes until a reply snaps it again. It keeps its particle meanwhile.
   */
  TrajectoryPath.prototype.movePoint = function (index, xy) {
    var points = this.points().slice();
    if (!(index >= 0 && index < points.length) || !cloneXY(xy)) return false;
    points[index] = withPoint(points[index], { xy: xy, id: null });
    setPoints(this.store, points, this.store.line);

    return true;
  };

  TrajectoryPath.prototype.hasAnchors = function () {
    var rows = this.getAnchorRows();
    return !!(rows && rows.length >= 2);
  };

  TrajectoryPath.prototype.anchorCount = function () {
    var rows = this.getAnchorRows();
    return rows && rows.length ? rows.length : 0;
  };

  TrajectoryPath.prototype.sampleCount = function () {
    var samples = this.getSamplePlotRows();
    if (samples && samples.length) return samples.length;
    var xy = this.getPathXY();

    return xy && xy.length ? xy.length : 0;
  };

  /**
   * True when the path has samples denser than its defining anchors
   * (snap / graph / interpolated interiors).
   */
  Object.defineProperty(TrajectoryPath.prototype, "hasInteriorSamples", {
    configurable: true,
    enumerable: true,
    get: function () {
      if (this.anchorCount() < 2) {
        // Endpoint-only editable polylines are not "interior relative to anchors".
        return false;
      }
      return this.points().some(function (p) { return !p.waypoint; });
    }
  });

  TrajectoryPath.prototype.isDirectTraceMode = function () {
    var mode = this.getMode();
    return mode === "direct" || mode === "nearest";
  };

  TrajectoryPath.prototype.endpoints = function () {
    var xy = this.getPathXY();
    if (xy && xy.length >= 2) {
      return { start: xy[0].slice(), end: xy[xy.length - 1].slice() };
    }
    var start = this.getStart();
    var end = this.getEnd();
    if (start && end) return { start: start, end: end };
    return null;
  };

  /**
   * Where the points of the direct tab's line were drawn: a point of a line snapped to
   * particles where the line put it before the snap, any other where it is. Null
   * unless every point's place is known.
   */
  TrajectoryPath.prototype.drawnXY = function () {
    var points = this.points();
    if (!this.store.line || points.length < 2) return null;
    var out = [];
    for (var i = 0; i < points.length; i++) {
      var at = points[i].drawn || points[i].xy;
      if (!at) return null;
      out.push(at.slice());
    }

    return out;
  };

  /**
   * Where the ``n`` points of a reply that snaps the direct tab's line to particles were
   * drawn: where the line's points were (``before``), which the request sent; a request
   * sends none for a line whose places are not all known, and the reply then laid it
   * between the ends. Null for a line not snapped, or a reply for other points.
   */
  TrajectoryPath.prototype._drawnBeforeSnap = function (before, n) {
    if (this.getMode() !== "nearest") return null;
    var sent = this.store.line && before.length >= 2
      && before.every(function (p) { return !!p.xy; });
    if (!sent) return linearXYFromEndpoints(this.getStart(), this.getEnd(), n);

    return before.length === n ? before.map(function (p) { return p.drawn || p.xy; }) : null;
  };

  /** The path has no points (the ends of its line stay, to draw it again from). */
  TrajectoryPath.prototype.clearPoints = function () {
    setPoints(this.store, [], false);
  };

  TrajectoryPath.prototype.clearGeometry = function () {
    this.clearPoints();
    this.setEndpoints(null, null);
  };

  /**
   * Lay the path a coordinates reply describes: its points' rows, places and colours,
   * through the waypoints it names (or the path's own); a path without waypoints is the
   * direct tab's line. ``preserveWaypointGeometry``: only its colours and k-means
   * volumes are taken. A reply without colours leaves each point the colour it had,
   * where the same particle is at the same place in the path.
   */
  TrajectoryPath.prototype.applyCoordsPayload = function (payload, opts) {
    payload = payload || {};
    opts = opts || {};
    var colors = payload.traj_marker_colors && payload.traj_marker_colors.length
      ? payload.traj_marker_colors
      : null;
    var kmeansIds = payload.kmeans_volume_ids && payload.kmeans_volume_ids.length >= 2
      ? payload.kmeans_volume_ids.slice()
      : null;
    if (opts.preserveWaypointGeometry) {
      if (colors) this.setColors(colors);
      if (kmeansIds) this.store.anchorKmeansVolumeIds = kmeansIds;
      return;
    }
    var before = this.points();
    var waypoints = payload.anchor_indices && payload.anchor_indices.length >= 2
      ? payload.anchor_indices
      : this.getAnchorRows();
    var anchored = this.hasAnchors() || !!(waypoints && waypoints.length >= 2);
    var rows = payload.traj_rows && payload.traj_rows.length ? payload.traj_rows : null;
    var xy = payload.traj_xy && payload.traj_xy.length ? payload.traj_xy : null;
    if (!rows && this.getMode() === "nearest") {
      // A line snapped to particles keeps its particles when a reply names none.
      var kept = this.pointRows();
      if (kept && xy && kept.length === xy.length) rows = kept;
    }
    if (anchored && xy && rows && rows.length >= 2 && xy.length !== rows.length
        && typeof this.hooks.trajXYFromPlotRows === "function") {
      var rebuilt = this.hooks.trajXYFromPlotRows(rows);
      if (rebuilt && rebuilt.length === rows.length) xy = rebuilt;
    }
    if (xy) {
      this.lay({
        waypoints: anchored ? waypoints : null,
        line: !anchored,
        rows: rows,
        xy: xy,
        drawn: anchored ? null : this._drawnBeforeSnap(before, xy.length)
      });
    } else if (waypoints && waypoints.length >= 2) {
      this.setWaypoints(waypoints);
    }
    if (colors) {
      this.setColors(colors);
    } else {
      this.setColors(this.points().map(function (p, i) {
        var was = before[i];
        return was && was.row === p.row ? was.color : null;
      }));
    }
    if (kmeansIds) this.store.anchorKmeansVolumeIds = kmeansIds;
  };

  TrajectoryPath.prototype.reverse = function () {
    var start = this.getStart();
    var end = this.getEnd();
    setPoints(this.store, this.points().slice().reverse(), this.store.line);
    if (!this.getEditableXY() && start && end) this.setEndpoints(end, start);
    var ids = this.store.anchorKmeansVolumeIds;
    if (ids && ids.length >= 2) {
      this.store.anchorKmeansVolumeIds = ids.slice().reverse();
    }
    var directIds = this.store.directEndpointVolumeIds;
    if (directIds && directIds.length >= 2) {
      this.store.directEndpointVolumeIds = directIds.slice().reverse();
    }
  };

  function rowMultisetKey(rows) {
    return (rows || []).map(Number).filter(function (r) {
      return Number.isFinite(r);
    }).slice().sort(function (a, b) { return a - b; }).join(",");
  }

  function sameRowMultiset(a, b) {
    if (!a || !b || a.length !== b.length) return false;
    return rowMultisetKey(a) === rowMultisetKey(b);
  }

  TrajectoryPath.prototype.anchorRowsFromSelection = function (opts) {
    opts = opts || {};
    var includeCustom = opts.includeCustom !== false;
    var rowXY = this.hooks.rowXYForPlotRow;
    var slotIdsAtShared = this.hooks.slotIdsAtSharedParticles;
    var markersByVolId = this.store.manualMarkersByVolId || {};
    var selected = this.store.manualSelectedVolIds || [];
    var activeCustom = this.store.manualActiveCustomPlotRows || [];
    var rows = [];
    var ids = [];
    var xy = [];
    var particleRows = [];
    var i;

    function markerXY(marker, plotRow) {
      if (!marker) return null;
      if (marker.xy && marker.xy.length === 2) {
        var mx = Number(marker.xy[0]);
        var my = Number(marker.xy[1]);
        if (Number.isFinite(mx) && Number.isFinite(my)) return [mx, my];
      }
      if (!Number.isFinite(plotRow) || typeof rowXY !== "function") return null;
      var pt = rowXY(plotRow);
      return pt ? pt.slice() : null;
    }

    function placesForRowList(rowList) {
      // One slot per selected catalog volume (queue by plot_row), matching the
      // catalog loop below. Reusing the first marker for a shared plot_row would
      // collapse distinct PC sample positions onto one particle (e.g. 3 under 4).
      var volsByRow = {};
      for (var si = 0; si < selected.length; si++) {
        var mk = markersByVolId[selected[si]];
        if (!mk || mk.plot_row == null) continue;
        var pr = Number(mk.plot_row);
        if (!Number.isFinite(pr)) continue;
        if (!volsByRow[pr]) volsByRow[pr] = [];
        volsByRow[pr].push(String(selected[si]));
      }
      // Where waypoints share a particle, the page says which position is which:
      // after a Reverse they are not in the order of the selection there.
      var told = typeof slotIdsAtShared === "function" ? slotIdsAtShared(rowList) : null;
      var out = [];
      var outIds = [];
      for (var ri = 0; ri < rowList.length; ri++) {
        var want = Number(rowList[ri]);
        if (!Number.isFinite(want)) return null;
        var list = volsByRow[want];
        var found = null;
        var id = told && told.length === rowList.length ? told[ri] : null;
        var volId = null;
        if (id != null && selected.indexOf(id) >= 0) {
          volId = String(id);
          found = markerXY(markersByVolId[id], want);
        } else if (id == null && list && list.length) {
          volId = list.shift();
          found = markerXY(markersByVolId[volId], want);
        } else if (typeof rowXY === "function") {
          found = rowXY(want);
          if (found) found = found.slice();
        }
        if (!found) return null;
        out.push(found);
        outIds.push(volId);
      }
      return { xy: out, ids: outIds };
    }

    for (i = 0; i < selected.length; i++) {
      var marker = markersByVolId[selected[i]];
      // Trajectory APIs require real dataset plot rows. Do not invent negative
      // indices for latent-only markers — those cannot densify via anchors.
      if (!marker || marker.plot_row == null) continue;
      var pr = Number(marker.plot_row);
      if (!Number.isFinite(pr)) continue;
      // Keep one path slot per selected volume, even when two volumes share a
      // nearest-particle plot_row (common for dense PC samples).
      rows.push(pr);
      ids.push(String(selected[i]));
      // A k-means volume is its particle: an Other particle there is the same
      // waypoint. A PC sample's plot_row is only the particle nearest it.
      if (marker.kind !== "pc") particleRows.push(pr);
      var pt = markerXY(marker, pr);
      if (pt) xy.push(pt);
    }
    if (includeCustom) {
      var customRows = [];
      for (i = 0; i < activeCustom.length; i++) {
        var crow = Number(activeCustom[i]);
        if (!Number.isFinite(crow)
            || particleRows.indexOf(crow) >= 0
            || customRows.indexOf(crow) >= 0) {
          continue;
        }
        customRows.push(crow);
        rows.push(crow);
        ids.push(null);
        if (typeof rowXY === "function") {
          var cpt = rowXY(crow);
          if (cpt) xy.push(cpt.slice());
        }
      }
      // So do the particles of the path that no button stands for (the direct tab's
      // line passes them at catalog volumes' markers), while they are on it.
      var unlisted = typeof this.hooks.particlesWithoutButtons === "function"
        ? this.hooks.particlesWithoutButtons() || []
        : [];
      for (i = 0; i < unlisted.length; i++) {
        var urow = Number(unlisted[i]);
        if (!Number.isFinite(urow) || particleRows.indexOf(urow) >= 0
            || customRows.indexOf(urow) >= 0) {
          continue;
        }
        customRows.push(urow);
        rows.push(urow);
        ids.push(null);
        if (typeof rowXY === "function") {
          var upt = rowXY(urow);
          if (upt) xy.push(upt.slice());
        }
      }
      // Exact / Inexact visit order interleaves catalog + Other waypoints.
      // Prefer the live anchor permutation when it covers the same multiset;
      // otherwise rebuildFromSelection would collapse back to catalog-then-custom.
      var active = this.store.anchorIndicesActive;
      if (opts.preferActiveOrder !== false
          && active && active.length >= 2
          && sameRowMultiset(active, rows)) {
        var ordered = active.map(Number).filter(function (r) {
          return Number.isFinite(r);
        });
        if (ordered.length === rows.length) {
          var orderedPlaces = placesForRowList(ordered);
          return {
            rows: ordered,
            ids: orderedPlaces ? orderedPlaces.ids : null,
            xy: orderedPlaces ? orderedPlaces.xy : null
          };
        }
      }
    }
    return {
      rows: rows,
      ids: ids,
      xy: xy.length === rows.length ? xy : null
    };
  };

  /**
   * Install an explicit waypoint order (e.g. Exact / Inexact tour) without
   * regrouping catalog volumes ahead of Other / random indices.
   */
  TrajectoryPath.prototype.setAnchorsFromOrderedRows = function (rows) {
    rows = cloneRowList(rows).map(Number).filter(function (r) {
      return Number.isFinite(r);
    });
    if (rows.length < 2) {
      setPoints(this.store, [], false);
      this.store.manualTrajectoryVolumeIds = [];
      return { ok: true, cleared: true, rows: [] };
    }
    var xy = null;
    // Prefer catalog marker.xy (true PC / kmeans latent coords) when the page
    // supplies pathXYForOrderedRows — trajXYFromPlotRows alone snaps to nearest
    // particles and misplaces PC samples after Original-order rewrites.
    if (typeof this.hooks.pathXYForOrderedRows === "function") {
      xy = this.hooks.pathXYForOrderedRows(rows);
    }
    if ((!xy || xy.length !== rows.length)
        && typeof this.hooks.trajXYFromPlotRows === "function") {
      xy = this.hooks.trajXYFromPlotRows(rows);
    } else if ((!xy || xy.length !== rows.length)
        && typeof this.hooks.rowXYForPlotRow === "function") {
      xy = [];
      for (var i = 0; i < rows.length; i++) {
        var pt = this.hooks.rowXYForPlotRow(rows[i]);
        if (!pt) {
          xy = null;
          break;
        }
        xy.push(pt.slice());
      }
    }
    this.lay({ waypoints: rows, xy: xy && xy.length === rows.length ? xy : null });
    this.store.manualTrajectoryVolumeIds = [];
    return { ok: true, rows: rows.slice(), xy: this.store.anchorTrajXY };
  };

  /**
   * Rebuild anchors from currently selected catalog volumes + active custom rows.
   * Used in waypoint mode and when direct-trace mode is driven by particle sets.
   */
  TrajectoryPath.prototype.rebuildFromSelection = function (opts) {
    opts = opts || {};
    if (this.kind === "waypoint" && this.interpolationArmed && this.interpolationArmed() && !opts.force) {
      return { ok: true, preserved: true };
    }
    var selection = this.anchorRowsFromSelection({
      includeCustom: true,
      preferActiveOrder: opts.preferActiveOrder
    });
    var rows = selection.rows;
    var xy = selection.xy || [];
    if (rows.length < 2) {
      this.store.anchorKmeansVolumeIds = [];
      this.store.manualTrajectoryVolumeIds = [];
      // The direct tab's line, with no waypoints, is no path of the selection's: it
      // stays, with what was decoded for it. (Taken off, the line was laid again from
      // its ends a reply later; in between the slider had no volumes, and the decode
      // was forgotten.)
      if (this.kind === "direct" && !this.hasAnchors() && this.points().length >= 2) {
        return { ok: true, kept: true, rows: rows };
      }
      setPoints(this.store, [], false);
      return { ok: true, cleared: true, rows: rows };
    }
    var nextXY = null;
    if (xy.length === rows.length) {
      nextXY = xy;
    }
    // Prefer catalog marker.xy (true PC / kmeans latent coords) when available —
    // trajXYFromPlotRows alone snaps to nearest particles and also fails for
    // plot rows absent from the scatter subsample (common after Add-random).
    if ((!nextXY || nextXY.length !== rows.length)
        && typeof this.hooks.pathXYForOrderedRows === "function") {
      nextXY = this.hooks.pathXYForOrderedRows(rows);
    }
    if ((!nextXY || nextXY.length !== rows.length)
        && typeof this.hooks.trajXYFromPlotRows === "function") {
      nextXY = this.hooks.trajXYFromPlotRows(rows);
    }
    this.lay({
      waypoints: rows,
      ids: selection.ids,
      xy: nextXY && nextXY.length === rows.length ? nextXY : null
    });
    this.store.manualTrajectoryVolumeIds = [];
    return { ok: true, rows: rows.slice(), xy: this.store.anchorTrajXY };
  };

  /* ── Direct latent-space trace ─────────────────────────────────────── */

  function DirectTracePath(store, hooks) {
    TrajectoryPath.call(this, store, hooks);
  }

  DirectTracePath.prototype = Object.create(TrajectoryPath.prototype);
  DirectTracePath.prototype.constructor = DirectTracePath;
  DirectTracePath.prototype.kind = "direct";

  DirectTracePath.prototype.ensureEditablePolyline = function (nPoints) {
    nPoints = Math.max(2, parseInt(nPoints, 10) || 2);
    var editable = this.getEditableXY();
    if (editable && editable.length >= 2) return editable;
    var out = linearXYFromEndpoints(this.getStart(), this.getEnd(), nPoints);
    if (!out) return null;
    this.layLine(out);
    return this.getEditableXY();
  };

  DirectTracePath.prototype.buildLinearPath = function (nPoints) {
    var out = linearXYFromEndpoints(this.getStart(), this.getEnd(), nPoints);
    if (!out) return false;
    this.lay({ line: true, xy: out });
    return true;
  };

  /**
   * The catalog volumes at the ends of the direct tab's line, ``ids`` (none: null); a
   * line between them up now has them at its ends.
   */
  DirectTracePath.prototype.setEndpointVolumeIds = function (ids) {
    ids = (ids && ids.length >= 2) ? ids.slice() : [];
    this.store.directEndpointVolumeIds = ids;
    var points = this.points().slice();
    var last = points.length - 1;
    if (!this.store.line || last < 1 || (this.getMode() === "nearest" && this.pointRows())) {
      return;
    }
    points[0] = withPoint(points[0], { id: ids.length ? ids[0] : null });
    points[last] = withPoint(points[last], { id: ids.length ? ids[ids.length - 1] : null });
    this._put(points, true);
  };

  DirectTracePath.prototype.getEndpointVolumeIds = function () {
    return this.store.directEndpointVolumeIds || [];
  };

  /**
   * The particles of a line snapped to particles, one per point; null for any other
   * path (a line between its ends has no particle at its points, and a path of
   * particles has them as its anchors).
   */
  DirectTracePath.prototype.snappedParticleRows = function () {
    if (this.getMode() !== "nearest" || this.hasAnchors()) return null;
    var rows = this.getSamplePlotRows();
    if (!rows || rows.length < 2) return null;
    for (var i = 0; i < rows.length; i++) {
      var row = Number(rows[i]);
      if (!Number.isFinite(row) || row < 0) return null;
    }
    return rows;
  };

  /**
   * The volume ids of the path's ``pathN`` points: the points' own where any is named
   * (a line snapped to particles names each point by its particle, ``_put``); else the
   * line's ends are its catalog volumes, and the points between them have none.
   */
  DirectTracePath.prototype.getVolumeSlotIds = function (pathN) {
    pathN = Math.max(
      0,
      Math.floor(Number(pathN)) || 0,
      this.sampleCount() || 0
    );
    var ids = this.pointIds();
    var named = ids.some(function (id) { return id != null; });
    if (ids.length >= 2 && ids.length === pathN && named) return ids;
    var endpoints = this.getEndpointVolumeIds();
    if (!endpoints || endpoints.length < 2) return [];
    if (pathN < 2) pathN = 2;
    var out = new Array(pathN);
    for (var i = 0; i < pathN; i++) out[i] = null;
    out[0] = String(endpoints[0]);
    out[pathN - 1] = String(endpoints[1]);
    return out;
  };

  /**
   * The catalog ids of the line's two ends.
   */
  DirectTracePath.prototype.getSelectedVolumeIds = function () {
    return this.getEndpointVolumeIds().map(String);
  };

  /**
   * Insert a free latent-space coordinate (double-click in tracing mode).
   * - No endpoints yet → becomes start
   * - Start only → becomes end and builds a 2-point path
   * - Existing polyline → inserts before the end endpoint, or with ``nearestSegment``
   *   where the line passes nearest it, between its ends (placeAlongPath)
   *
   * A path of particles (typed, random, or a snapped line that a particle was taken
   * off) has no line to insert into: nothing changes here, and the page puts a
   * particle on such a path as an Other particle, where the path passes nearest it.
   * (It was made a line of its anchors, which left the slots, the ticks and the points
   * drawn three different counts.) On a line snapped to particles the new point is at
   * the particle nearest
   * it until the server snaps it, so that the line keeps a particle at every point:
   * with one point more than particles, every point between the ends lost its name and
   * its volume until the reply. (Where two stretches of the line meet, rounding chose
   * the stretch a point went into: a line had a rule of its own.)
   */
  DirectTracePath.prototype.addCoordinate = function (xy, opts) {
    opts = opts || {};
    var pt = cloneXY(xy);
    if (!pt) return { ok: false, reason: "invalid_xy" };
    var start = this.getStart();
    var end = this.getEnd();
    if (!start) {
      this.setEndpoints(pt, null);
      return { ok: true, action: "set_start" };
    }
    if (!end) {
      this.setEndpoints(start, pt);
      var n = Math.max(2, parseInt(opts.nPoints, 10) || 2);
      this.buildLinearPath(n);
      return { ok: true, action: "set_end" };
    }
    if (this.hasAnchors()) return { ok: false, reason: "path_of_particles" };
    var rows = this.snappedParticleRows();
    var poly = this.ensureEditablePolyline(opts.nPoints || (this.getEditableXY() || []).length || 4);
    if (!poly || poly.length < 2) return { ok: false, reason: "no_polyline" };
    var insertAt = poly.length - 1;
    if (opts.insertIndex != null && Number.isFinite(Number(opts.insertIndex))) {
      insertAt = Math.max(1, Math.min(poly.length - 1, Math.floor(Number(opts.insertIndex))));
    } else if (opts.nearestSegment) {
      insertAt = placeAlongPath(poly, pt, true);
    }
    var row = rows && rows.length === poly.length ? this._nearestPlotRow(pt) : null;
    this.insertPoint(insertAt, { row: row, xy: pt, waypoint: false });
    // Keep endpoint catalog ids — insert changes interiors only; clearing ids
    // dropped PC1 tick identity and broke Decode/Render debt accounting.
    return { ok: true, action: "insert", index: insertAt, pathN: this.points().length };
  };

  /**
   * The particle each point of the line stands on, for a double click on the particle
   * ``row`` (doubleClickEdit): on a line snapped to particles its particles; on a drawn
   * line ``row`` at a point between its ends that stands on that particle (a point a
   * double click put there, kept to three decimals), else null. The ends of a drawn
   * line are at its catalog volumes, never at a particle.
   */
  DirectTracePath.prototype.particleRowsOnLine = function (row) {
    var rows = this.snappedParticleRows();
    if (rows) return rows.slice();
    var poly = this.getEditableXY();
    if (!poly || poly.length < 2) return [];
    var at = this._xyForPlotRow(row);
    var last = poly.length - 1;

    return poly.map(function (pt, i) {
      if (!at || i === 0 || i === last) return null;
      var near = Math.abs(Number(pt[0]) - at[0]) <= 6e-4
        && Math.abs(Number(pt[1]) - at[1]) <= 6e-4;
      return near ? Number(row) : null;
    });
  };

  /**
   * Take the point ``index`` off a drawn line: the double click on the particle a point
   * between its ends stands on. Its ends and their catalog volumes stay.
   */
  DirectTracePath.prototype.removeCoordinateAt = function (index) {
    var poly = this.getEditableXY();
    index = Math.floor(Number(index));
    if (!poly || poly.length <= 2 || !(index > 0 && index < poly.length - 1)) {
      return { ok: false, reason: "not_between_the_ends" };
    }
    this.removePointsAt([index]);

    return { ok: true, action: "remove", index: index, pathN: this.points().length };
  };

  /** The particle of the plot nearest ``pt``, or null where the page cannot tell. */
  DirectTracePath.prototype._nearestPlotRow = function (pt) {
    var hooks = this.hooks || {};
    if (typeof hooks.nearestPlotRowForXY !== "function") return null;
    var row = Number(hooks.nearestPlotRowForXY(Number(pt[0]), Number(pt[1])));

    return Number.isFinite(row) && row >= 0 ? row : null;
  };

  DirectTracePath.prototype._xyForPlotRow = function (row) {
    var hooks = this.hooks || {};
    if (typeof hooks.rowXYForPlotRow === "function") {
      var direct = hooks.rowXYForPlotRow(row);
      if (direct) {
        var pt = cloneXY(direct);
        if (pt) return pt;
      }
    }
    if (typeof hooks.trajXYFromPlotRows === "function") {
      var rebuilt = hooks.trajXYFromPlotRows([row]);
      if (rebuilt && rebuilt[0]) return cloneXY(rebuilt[0]);
    }
    return null;
  };

  /**
   * Map a direct-trace latent polyline to dataset plot rows when only XY is
   * stored (e.g. endpoint line before densify row materialization).
   */
  DirectTracePath.prototype._derivePlotRowsForXY = function (xy) {
    xy = cloneXYList(xy);
    if (!xy || xy.length < 2) return null;
    var hooks = this.hooks || {};
    if (typeof hooks.plotRowsForPathXY === "function") {
      var batch = hooks.plotRowsForPathXY(xy);
      if (batch && batch.length === xy.length) {
        return cloneRowList(batch).map(Number).filter(function (r) {
          return Number.isFinite(r) && r >= 0;
        }).length === xy.length ? cloneRowList(batch) : null;
      }
    }
    if (typeof hooks.nearestPlotRowForXY === "function") {
      var rows = [];
      for (var i = 0; i < xy.length; i++) {
        var pt = xy[i];
        if (!pt || pt.length < 2) return null;
        var row = Number(hooks.nearestPlotRowForXY(Number(pt[0]), Number(pt[1])));
        if (!Number.isFinite(row) || row < 0) return null;
        rows.push(row);
      }
      return rows;
    }
    return null;
  };

  /**
   * The rows and places of the path's points: places worked out from the rows where
   * they are not known, and rows from the places (the particles nearest them) where the
   * points stand on none (a line between its ends).
   */
  DirectTracePath.prototype._livePathRowsAndXY = function () {
    var points = this.points();
    if (points.length < 2) return null;
    var rows = this.pointRows();
    var xy = points.every(function (p) { return !!p.xy; })
      ? points.map(function (p) { return p.xy.slice(); })
      : null;
    if (!xy && rows && typeof this.hooks.trajXYFromPlotRows === "function") {
      xy = cloneXYList(this.hooks.trajXYFromPlotRows(rows));
    }
    if (!xy || xy.length !== points.length) return null;

    return { rows: rows || this._derivePlotRowsForXY(xy), xy: xy };
  };

  /**
   * Put particle rows (random particles) on the direct tab's path, each where a double
   * click on it puts it: where the path, with the ones before it, passes nearest it
   * (placeAlongPath), in turn; on a line between its ends, as there. The line then
   * becomes the path of its particles, as before, without collapsing densified geometry
   * back to catalog anchors. (They went after the path's last point, wherever they
   * lay.)
   */
  DirectTracePath.prototype.putParticleRowsOn = function (plotRows) {
    plotRows = cloneRowList(plotRows).map(Number).filter(function (r) {
      return Number.isFinite(r) && r >= 0;
    });
    if (!plotRows.length) return { ok: false, reason: "empty" };

    // A line keeps its ends, as a double click on it does (addCoordinate).
    var keepEnds = !this.hasAnchors();
    var live = this._livePathRowsAndXY();
    if (!live || !live.xy || live.xy.length < 2) {
      return { ok: false, reason: "no-path", useRebuild: true };
    }

    var rows = live.rows ? live.rows.slice() : null;
    var xy = live.xy.slice();
    if (!rows || rows.length !== xy.length) {
      return { ok: false, reason: "no-row-map", useRebuild: true };
    }

    var seen = {};
    for (var i = 0; i < rows.length; i++) seen[rows[i]] = true;

    var added = 0;
    for (var j = 0; j < plotRows.length; j++) {
      var row = plotRows[j];
      if (seen[row]) continue;
      var pt = this._xyForPlotRow(row);
      if (!pt) continue;
      var at = placeAlongPath(xy, pt, keepEnds);
      rows.splice(at, 0, row);
      xy.splice(at, 0, pt);
      seen[row] = true;
      added++;
    }

    if (!added) return { ok: false, reason: "no-new-rows" };
    if (rows.length < 2) return { ok: false, reason: "too-few" };

    // A path of particles has no line of its own to edit: its places are its
    // particles'. (Put on a line, the particles left it drawn as a line, and with the
    // places twice.)
    this.lay({ waypoints: rows, xy: xy });
    this.setEndpoints(xy[0], xy[xy.length - 1]);

    return { ok: true, added: added, pathN: rows.length };
  };

  /* ── Waypoint / particle-set path ──────────────────────────────────── */

  function WaypointPath(store, hooks) {
    TrajectoryPath.call(this, store, hooks);
  }

  WaypointPath.prototype = Object.create(TrajectoryPath.prototype);
  WaypointPath.prototype.constructor = WaypointPath;
  WaypointPath.prototype.kind = "waypoint";

  WaypointPath.prototype.getSelectedVolumeIds = function () {
    return this.store.manualSelectedVolIds || [];
  };

  WaypointPath.prototype.interpolationArmed = function () {
    return !!(this.store.manualVolumeSnapActive
      || this.store.graphTraversalActive);
  };

  WaypointPath.prototype.armInterpolation = function (kind) {
    // "volume" / direct-line: densify along the current waypoint polyline.
    var volume = kind === "volume";
    this.store.manualVolumeSnapActive = volume;
    this.store.graphTraversalActive = !volume;
    if (this.store.line) setPoints(this.store, [], false);
  };

  WaypointPath.prototype.disarmInterpolation = function () {
    this.store.manualVolumeSnapActive = false;
    this.store.graphTraversalActive = false;
    // Clear dense geometry so scatter/preview rebuild from the current selection
    // rather than treating a stale longer polyline as still-valid interiors.
    this.lay({ waypoints: this.getAnchorRows() });
  };

  /**
   * Add the hover / clicked particle as a custom waypoint (double-click in
   * choosing-waypoints mode).
   */
  WaypointPath.prototype.addParticleRow = function (plotRow, opts) {
    opts = opts || {};
    plotRow = Number(plotRow);
    if (!Number.isFinite(plotRow) || plotRow < 0) {
      return { ok: false, reason: "invalid_row" };
    }
    if (typeof this.hooks.registerCustomPlotRows === "function") {
      var changed = this.hooks.registerCustomPlotRows([plotRow], opts.activate !== false);
      return { ok: !!changed, action: "register_custom", plotRow: plotRow };
    }
    var custom = this.store.manualCustomPlotRows || [];
    var active = this.store.manualActiveCustomPlotRows || [];
    if (custom.indexOf(plotRow) < 0) {
      custom = custom.concat([plotRow]).sort(function (a, b) { return a - b; });
      this.store.manualCustomPlotRows = custom;
    }
    if (active.indexOf(plotRow) < 0) {
      active = active.concat([plotRow]).sort(function (a, b) { return a - b; });
      this.store.manualActiveCustomPlotRows = active;
    }
    this.disarmInterpolation();
    return this.rebuildFromSelection();
  };

  /* ── helpers ───────────────────────────────────────────────────────── */

  /**
   * Build the appropriate path instance for the current store mode.
   */
  function createForStore(store, hooks) {
    store = store || {};
    var mode = String(store.trajectoryMode || "manual");
    if (mode === "manual") return new WaypointPath(store, hooks);
    return new DirectTracePath(store, hooks);
  }

  /**
   * Ensure ``host.currentPath`` matches ``host`` store mode, recreating when
   * the mode family changes (waypoint ↔ direct).
   */
  function ensureCurrentPath(host, hooks) {
    if (!host) return null;
    var mode = String(host.trajectoryMode || "manual");
    var wantWaypoint = mode === "manual";
    var cur = host.currentPath;
    if (cur) {
      var isWaypoint = cur.kind === "waypoint";
      if (wantWaypoint === isWaypoint) {
        cur.hooks = hooks || cur.hooks || {};
        return cur;
      }
    }
    host.currentPath = createForStore(host, hooks || (cur && cur.hooks) || {});
    return host.currentPath;
  }

  /**
   * Subset key for catalog volumes (PC1 / PC2 / kmeans). Returns null for
   * Other / unknown ids so Original-order sorting can ignore them.
   */
  function catalogVolumeSubsetKey(volId, catalogById) {
    volId = String(volId || "");
    var entry = catalogById && catalogById[volId];
    if (entry) {
      if (entry.kind === "kmeans") return "kmeans";
      if (entry.kind === "pc") return "pc" + String(entry.pc);
      return null;
    }
    if (/^kmeans:/.test(volId)) return "kmeans";
    var pc = /^pc(\d+):/.exec(volId);
    return pc ? ("pc" + pc[1]) : null;
  }

  /**
   * Native catalog index used by Original order: sample_index for PC volumes,
   * cluster_label for kmeans.
   */
  function catalogVolumeOriginalIndex(volId, catalogById) {
    volId = String(volId || "");
    var entry = catalogById && catalogById[volId];
    if (entry) {
      if (entry.kind === "kmeans") return Number(entry.cluster_label);
      if (entry.kind === "pc") return Number(entry.sample_index);
      return Infinity;
    }
    var km = /^kmeans:(\d+)$/.exec(volId);
    if (km) return Number(km[1]);
    var pc = /^pc(\d+):(\d+)$/.exec(volId);
    if (pc) return Number(pc[2]);
    return Infinity;
  }

  function catalogVolumeSubsetRank(volId, catalogById) {
    var key = catalogVolumeSubsetKey(volId, catalogById);
    if (key === "kmeans") return 0;
    if (key === "pc1") return 1;
    if (key === "pc2") return 2;
    return 9;
  }

  /**
   * Sort selected catalog volume ids by subset then native index. Non-catalog
   * ids keep relative order at the end (Original order ignores them as keys).
   */
  function sortCatalogVolumeIdsByOriginalIndex(ids, catalogById) {
    var catalog = [];
    var other = [];
    (ids || []).forEach(function (id) {
      id = String(id);
      if (catalogVolumeSubsetKey(id, catalogById)) catalog.push(id);
      else other.push(id);
    });
    catalog.sort(function (a, b) {
      var ra = catalogVolumeSubsetRank(a, catalogById);
      var rb = catalogVolumeSubsetRank(b, catalogById);
      if (ra !== rb) return ra - rb;
      return catalogVolumeOriginalIndex(a, catalogById)
        - catalogVolumeOriginalIndex(b, catalogById);
    });
    return catalog.concat(other);
  }

  /**
   * Original-order path rewrite: within each PC1 / PC2 / kmeans subset, replace
   * catalog slots so those volumes appear in native index order. Other / custom
   * slots keep their path positions and are ignored when ordering subsets.
   *
   * ``slots`` entries are ``{ kind: "catalog", volId }`` or ``{ kind: "custom", row }``.
   * Returns ``{ slots, volIds, customRows }`` with catalog slots rewritten.
   */
  function reorderSlotsByOriginalCatalogIndex(slots, catalogById) {
    slots = (slots || []).map(function (slot) {
      return slot && typeof slot === "object" ? Object.assign({}, slot) : slot;
    });
    var bySubset = {};
    var i;
    for (i = 0; i < slots.length; i++) {
      var slot = slots[i];
      if (!slot || slot.kind !== "catalog") continue;
      var key = catalogVolumeSubsetKey(slot.volId, catalogById);
      if (!key) continue;
      if (!bySubset[key]) bySubset[key] = [];
      bySubset[key].push(String(slot.volId));
    }
    Object.keys(bySubset).forEach(function (key) {
      bySubset[key].sort(function (a, b) {
        return catalogVolumeOriginalIndex(a, catalogById)
          - catalogVolumeOriginalIndex(b, catalogById);
      });
    });
    var cursors = {};
    var volIds = [];
    var customRows = [];
    for (i = 0; i < slots.length; i++) {
      slot = slots[i];
      if (!slot) continue;
      if (slot.kind === "custom") {
        customRows.push(Number(slot.row));
        continue;
      }
      if (slot.kind !== "catalog") continue;
      var subset = catalogVolumeSubsetKey(slot.volId, catalogById);
      if (!subset || !bySubset[subset]) {
        volIds.push(String(slot.volId));
        continue;
      }
      if (cursors[subset] == null) cursors[subset] = 0;
      var nextId = bySubset[subset][cursors[subset]++];
      slot.volId = nextId;
      volIds.push(nextId);
    }
    return { slots: slots, volIds: volIds, customRows: customRows };
  }

  /* ── What is on a path, kept apart from how it is visited ─────────────
   *
   * A path is the waypoints put on it, each where it was put on (its Original order),
   * and the order it visits them in: Original order, Inexact or Exact, forwards or
   * reversed. Putting a waypoint on or taking one off changes the first only; a visit
   * order and Reverse change the second only, and the path shown is always the second
   * applied to the first. So an edit does the same to a path however the path was
   * reached: what came before it plays no part. A waypoint goes on where a double
   * click on it puts it, however it is put on (originalPlaceForWaypoint).
   *
   * A waypoint is named by a key: "vol:<id>" for a catalog volume, "row:<n>" for a
   * particle (an Other particle, a typed or random one).
   */

  function waypointKeyForVolume(volId) {
    return "vol:" + String(volId);
  }

  function waypointKeyForRow(row) {
    return "row:" + String(Number(row));
  }

  function volumeIdOfWaypointKey(key) {
    key = String(key);
    return key.indexOf("vol:") === 0 ? key.slice(4) : null;
  }

  function rowOfWaypointKey(key) {
    key = String(key);
    if (key.indexOf("row:") !== 0) return null;
    var row = Number(key.slice(4));
    return Number.isFinite(row) ? row : null;
  }

  /**
   * Where a waypoint put on a path goes, ``keys`` the path's waypoints in Original
   * order: where a double click on its particle puts it. Every way of putting it on
   * gives it this place: a double click, its button in Particle Sets, and its set's
   * button, which puts the set's volumes on one by one in index order, as double
   * clicks on them in turn would.
   *
   * On the waypoint tab that is last; a catalog volume of a set (PC1, PC2 or k-means)
   * that has a volume on the path goes beside the volumes of its set, in index order:
   * after the one with the next lower index, or else before the one with the next
   * higher. On the direct tab (``xyOfKey(key)`` gives a waypoint's point on the plot,
   * null for none) it is where the path passes nearest it (placeAlongPath), a volume
   * too, and between the ends of the line (``keepEnds``), as a double click on the line
   * puts it. (A set's first volume went by set, k-means before PC1 before PC2, first
   * where no other catalog volume was on the path: a set chosen beside particles went
   * in front of them, where double clicks put them after them or among them.)
   */
  function originalPlaceForWaypoint(keys, key, catalogById, xyOfKey, keepEnds) {
    keys = keys || [];
    if (xyOfKey) {
      var at = xyOfKey(key);
      var places = [];
      var stretch = [];
      keys.forEach(function (other, i) {
        var pt = at ? xyOfKey(other) : null;
        if (!pt) return;
        places.push(i);
        stretch.push(pt);
      });
      if (!stretch.length) return keys.length;
      var k = placeAlongPath(stretch, at, keepEnds);

      return k === 0 ? places[0] : places[k - 1] + 1;
    }
    var volId = volumeIdOfWaypointKey(key);
    var subset = volId == null ? null : catalogVolumeSubsetKey(volId, catalogById);
    if (!subset) return keys.length;
    var index = catalogVolumeOriginalIndex(volId, catalogById);
    var after = -1;
    var afterIndex = -Infinity;
    var before = -1;
    var beforeIndex = Infinity;
    for (var i = 0; i < keys.length; i++) {
      var other = volumeIdOfWaypointKey(keys[i]);
      if (other == null || catalogVolumeSubsetKey(other, catalogById) !== subset) continue;
      var otherIndex = catalogVolumeOriginalIndex(other, catalogById);
      if (otherIndex < index && otherIndex >= afterIndex) {
        after = i;
        afterIndex = otherIndex;
      }
      if (otherIndex > index && otherIndex < beforeIndex) {
        before = i;
        beforeIndex = otherIndex;
      }
    }
    if (after >= 0) return after + 1;

    return before >= 0 ? before : keys.length;
  }

  /**
   * The Original order of a path after an edit. ``sequence`` is the Original order
   * before it, ``chosen`` the waypoints chosen after it, the new ones in the order
   * they were put on (a set's volumes in index order, random particles as drawn). A
   * waypoint still chosen keeps its place and one no longer chosen goes. The new ones
   * go on in that order, each where originalPlaceForWaypoint puts it on the path the
   * ones before it left (``xyOfKey`` on the direct tab), as double clicks on them in
   * turn would put them; on a path laid anew, where none is kept, in that order (a set
   * chosen alone: its index order). A waypoint ``sameWaypoint`` names two ways (a
   * k-means volume and its particle, which is the volume's waypoint while the volume
   * is chosen: each key maps to the other) keeps its place under the name chosen now:
   * a particle on the path stays where it is when its volume is chosen, and the
   * volume's other set volumes go beside it. ``keepEnds``: the path is the direct tab's
   * line, whose ends stay where they are. (A particle put back took the place it
   * had first been typed at, so that the same path answered the same double click in
   * two ways; a particle put on a path whose particles lay between its catalog volumes
   * moved all those particles after the volumes; and random particles went after the
   * last point shown, wherever they lay.)
   */
  function keepOriginalOrder(sequence, chosen, catalogById, xyOfKey, sameWaypoint, keepEnds) {
    var wanted = {};
    (chosen || []).forEach(function (key) {
      wanted[String(key)] = true;
    });
    var out = [];
    var seen = {};
    (sequence || []).forEach(function (key) {
      key = String(key);
      var other = sameWaypoint ? sameWaypoint[key] : null;
      if (!wanted[key] && other != null && wanted[String(other)]) key = String(other);
      if (!wanted[key] || seen[key]) return;
      seen[key] = true;
      out.push(key);
    });
    var anew = !out.length;
    (chosen || []).forEach(function (key) {
      key = String(key);
      if (seen[key]) return;
      seen[key] = true;
      var at = anew
        ? out.length
        : originalPlaceForWaypoint(out, key, catalogById, xyOfKey, keepEnds);
      out.splice(at, 0, key);
    });

    return out;
  }

  /**
   * Where a particle goes on a path drawn through the points ``pathXY``: at the place
   * along it nearest the particle's point ``xy`` (before the first point or after the
   * last where it lies beyond an end). Nearest a point where two stretches of the path
   * meet, it goes into the one it lengthens least. With ``keepEnds``, on a line, whose
   * ends stay where they were put, it goes between the ends: into the stretch nearest
   * it. The direct tab puts a particle on its line, and on its path of particles,
   * there. (Nearest such a point it went into the stretch before it, whichever side it
   * lay on: a k-means volume taken off and put back went before the particle that had
   * followed it.)
   */
  function placeAlongPath(pathXY, xy, keepEnds) {
    if (!pathXY || !pathXY.length || !xy) return pathXY ? pathXY.length : 0;
    var n = pathXY.length;
    if (n === 1) return 1;
    function gap(p, q) {
      var gx = p[0] - q[0];
      var gy = p[1] - q[1];

      return Math.sqrt(gx * gx + gy * gy);
    }
    // How much longer the path is with the particle put in at ``place``.
    function detour(place) {
      if (place === 0) return gap(xy, pathXY[0]);
      if (place === n) return gap(pathXY[n - 1], xy);

      return gap(pathXY[place - 1], xy) + gap(xy, pathXY[place])
        - gap(pathXY[place - 1], pathXY[place]);
    }
    var best = null;
    for (var seg = 0; seg < n - 1; seg++) {
      var a = pathXY[seg];
      var b = pathXY[seg + 1];
      var dx = b[0] - a[0];
      var dy = b[1] - a[1];
      var len2 = dx * dx + dy * dy;
      var t = len2 > 0 ? ((xy[0] - a[0]) * dx + (xy[1] - a[1]) * dy) / len2 : 0;
      // The stretch's point nearest the particle: where that is an end, the end itself,
      // so that two stretches meeting there tie exactly.
      var near = t <= 0 ? a : t >= 1 ? b : [a[0] + t * dx, a[1] + t * dy];
      var ex = xy[0] - near[0];
      var ey = xy[1] - near[1];
      var dist = ex * ex + ey * ey;
      var place = keepEnds ? seg + 1
        : seg === 0 && t <= 0 ? 0 : seg === n - 2 && t >= 1 ? n : seg + 1;
      if (best && dist > best.dist) continue;
      var cost = detour(place);
      if (best && dist === best.dist && cost >= best.cost) continue;
      best = { dist: dist, cost: cost, place: place };
    }

    return best.place;
  }

  /**
   * The one rule of a double click on the particle ``row``, on every path whose points
   * stand on the particles ``rows`` (null where a point stands on none): on a point at
   * that particle it takes the particle off ({ action: "remove", index }), anywhere
   * else it puts the particle on ({ action: "insert" }). Never nothing. (Typed, random
   * and snapped-less-a-particle paths ignored it, and a snapped line took a particle
   * already on it a second time.)
   */
  function doubleClickEdit(rows, row) {
    row = Number(row);
    var list = rows || [];
    for (var i = 0; i < list.length; i++) {
      if (list[i] != null && Number(list[i]) === row) {
        return { action: "remove", index: i, row: row };
      }
    }

    return { action: "insert", row: row };
  }

  global.CryoTrajectoryPath = {
    newState: newState,
    makePoint: makePoint,
    pointsFrom: pointsFrom,
    TrajectoryPath: TrajectoryPath,
    DirectTracePath: DirectTracePath,
    WaypointPath: WaypointPath,
    linearXYFromEndpoints: linearXYFromEndpoints,
    createForStore: createForStore,
    ensureCurrentPath: ensureCurrentPath,
    catalogVolumeSubsetKey: catalogVolumeSubsetKey,
    catalogVolumeOriginalIndex: catalogVolumeOriginalIndex,
    sortCatalogVolumeIdsByOriginalIndex: sortCatalogVolumeIdsByOriginalIndex,
    reorderSlotsByOriginalCatalogIndex: reorderSlotsByOriginalCatalogIndex,
    waypointKeyForVolume: waypointKeyForVolume,
    waypointKeyForRow: waypointKeyForRow,
    volumeIdOfWaypointKey: volumeIdOfWaypointKey,
    rowOfWaypointKey: rowOfWaypointKey,
    originalPlaceForWaypoint: originalPlaceForWaypoint,
    keepOriginalOrder: keepOriginalOrder,
    placeAlongPath: placeAlongPath,
    doubleClickEdit: doubleClickEdit
  };
})(typeof window !== "undefined" ? window : this);
