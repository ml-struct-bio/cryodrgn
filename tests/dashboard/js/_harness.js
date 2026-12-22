/**
 * Shared setup for the trajectory scenario scripts in this directory.
 *
 * Loads the dashboard's IIFE modules into one sandbox and hands back their
 * constructors, so each scenario file can open with a single ``require`` and get
 * straight to the behaviour it is describing.
 *
 * The scenario files are run by ``TestTrajectoryScenarioScripts`` in
 * ``tests/dashboard/test_dashboard_trajectory_slots.py``, which evaluates them in a real browser
 * realm. They also run under Node directly where it is available:
 *   node tests/dashboard/js/<name>.js
 */
"use strict";

const fs = require("fs");
const pathModule = require("path");
const vm = require("vm");

const dir = pathModule.join(
  __dirname, "..", "..", "..", "cryodrgn", "dashboard", "static", "js"
);
const files = [
  "trajectory_volume_state.js",
  "trajectory_volume_display.js",
  "trajectory_path.js",
  "trajectory_path_mutations.js",
  "trajectory_volume_pipeline.js",
  "trajectory_session.js",
  "trajectory_direct_trace_ui.js"
];

const sandbox = { console, window: {} };
sandbox.window = sandbox;
vm.createContext(sandbox);

for (const f of files) {
  const src = fs.readFileSync(pathModule.join(dir, f), "utf8");
  vm.runInContext(src, sandbox, { filename: f });
}

function assert(cond, msg) {
  if (!cond) throw new Error(msg || "assertion failed");
}

// The lists the page reads of a path, drawn from its points (CryoTrajectoryPath).
const POINT_LISTS = [
  "anchorIndicesActive", "anchorTrajXY", "trajPlotRows", "editableTrajXY", "trajMarkerColors"
];
/**
 * A path's state (``Path.newState``) with ``fields`` in it. Its points are laid from the
 * lists the page reads of them, given as fields: the waypoints' rows, the rows and places
 * of all its points and their colours. Places given only as ``editableTrajXY`` are those
 * of the direct tab's line, or of a path through the waypoints given.
 */
function pathStore(fields) {
  const store = sandbox.CryoTrajectoryPath.newState();
  const lists = {};
  Object.keys(fields || {}).forEach(function (key) {
    if (POINT_LISTS.indexOf(key) >= 0) lists[key] = fields[key];
    else store[key] = fields[key];
  });
  const given = function (list) { return !!(list && list.length); };
  const line = given(lists.editableTrajXY) && !given(lists.anchorTrajXY)
    && !given(lists.anchorIndicesActive);
  sandbox.CryoTrajectoryPath.ensureCurrentPath(store, {}).lay({
    waypoints: lists.anchorIndicesActive,
    rows: lists.trajPlotRows,
    xy: given(lists.anchorTrajXY) ? lists.anchorTrajXY : lists.editableTrajXY,
    colors: lists.trajMarkerColors,
    line: line
  });
  store.currentPath = null;
  return store;
}
/**
 * A volume state whose slots are ``points`` (``{id, row, xy, waypoint}``, or ids alone),
 * as a session's are its path's points; ``state.lay(points)`` puts others in their place
 * and ``state.points()`` gives them. ``vols`` and ``imgs`` are noted for them, slot by
 * slot, as the page's list of the path.
 */
function followedState(points, vols, imgs) {
  const state = new sandbox.CryoTrajectoryVolumeState();
  let laid = { points: [], keys: [] };
  state.lay = function (next) {
    const pts = (next || []).map(function (p) {
      const given = p && typeof p === "object" ? p : { id: p };
      return {
        id: given.id == null ? null : String(given.id),
        row: given.row == null ? null : given.row,
        xy: given.xy || null,
        waypoint: !!given.waypoint
      };
    });
    laid = {
      points: pts,
      keys: sandbox.CryoTrajectoryVolumeStateUtils.volumeKeys(pts, { between: true })
    };
    return state;
  };
  state.points = function () { return laid.points.slice(); };
  state.followPoints(function () { return laid; });
  state.lay(points);
  if (vols || imgs) state.replaceSlots(state.ids(), vols || [], imgs || []);
  return state;
}
/** The fields of a path's state, its points as the lists the page reads of them. */
function pathFields(store) {
  const fields = {};
  Object.keys(store).forEach(function (key) {
    if (key !== "points" && key !== "line" && key !== "currentPath") fields[key] = store[key];
  });
  return fields;
}
/** Plain object with the DOM listener surface TrajectoryVolumeDisplay wires up. */
function elStub(props) {
  const el = props || {};
  if (typeof el.addEventListener !== "function") el.addEventListener = function () {};
  if (typeof el.removeEventListener !== "function") el.removeEventListener = function () {};
  return el;
}

module.exports = {
  sandbox: sandbox,
  VolumeState: sandbox.CryoTrajectoryVolumeState,
  VolumeStateUtils: sandbox.CryoTrajectoryVolumeStateUtils,
  Session: sandbox.CryoTrajectorySession,
  Mutations: sandbox.CryoTrajectoryPathMutations,
  Path: sandbox.CryoTrajectoryPath,
  Display: sandbox.CryoTrajectoryVolumeDisplay,
  DirectTraceUiState: sandbox.CryoDirectTraceUiState,
  assert: assert,
  elStub: elStub,
  followedState: followedState,
  pathStore: pathStore,
  pathFields: pathFields
};
