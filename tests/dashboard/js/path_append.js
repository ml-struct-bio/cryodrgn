/**
 * Appending random waypoints to an existing path, for waypoint mode, direct
 * tracing, and editable polylines.
 *
 * Run by ``TestTrajectoryScenarioScripts`` in
 * ``tests/dashboard/test_dashboard_trajectory_slots.py``.
 */
"use strict";

const {
  VolumeState, Session, Path, assert, pathStore
} = require("./_harness.js");

// Add-random must append waypoints, not splice into a stale densified polyline.
const appendIds = Array.from({ length: 10 }, (_, i) => "pc1:" + i);
const appendStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: appendIds,
  manualMarkersByVolId: appendIds.reduce((acc, id, i) => {
    acc[id] = { plot_row: i };
    return acc;
  }, {}),
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: appendIds.map((_, i) => i),
  anchorTrajXY: Array.from({ length: 19 }, (_, i) => [i, i]),
  trajPlotRows: Array.from({ length: 19 }, (_, i) => i),
  manualVolumeSnapActive: true,
  graphTraversalActive: false,
  currentPath: null
});
const appendSession = new Session({
  store: appendStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  hooks: {
    appendPlotRows: rows => {
      rows.forEach(row => {
        row = Number(row);
        if (!Number.isFinite(row)) return;
        if (!appendStore.manualCustomPlotRows.includes(row)) {
          appendStore.manualCustomPlotRows.push(row);
        }
        if (!appendStore.manualActiveCustomPlotRows.includes(row)) {
          appendStore.manualActiveCustomPlotRows =
            appendStore.manualActiveCustomPlotRows.concat([row]);
        }
      });
      return true;
    }
  },
  volumes: new VolumeState()
});
const appendRows = Array.from({ length: 10 }, (_, i) => 100 + i);
const appendResult = appendSession.appendPlotRows(appendRows);
assert(appendResult.ok, "append random waypoints ok");
assert(appendStore.manualActiveCustomPlotRows.length === 10, "ten random rows active");
assert(appendStore.anchorIndicesActive.length === 20, "10 catalog + 10 random waypoints");
assert(appendStore.trajPlotRows === null, "append rebuild clears stale densified samples");
assert(appendSession.path().sampleCount() === 20, "append sample count is waypoint count");

// Path-only anchors (live path without catalog/custom selection) must survive append.
const pathOnlyStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: [],
  manualMarkersByVolId: {},
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: [1, 5, 10, 20, 30],
  anchorTrajXY: [[1, 1], [5, 5], [10, 10], [20, 20], [30, 30]],
  trajPlotRows: null,
  manualVolumeSnapActive: false,
  graphTraversalActive: false,
  currentPath: null
});
const pathOnlySession = new Session({
  store: pathOnlyStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  hooks: {
    appendPlotRows: rows => {
      rows.forEach(row => {
        row = Number(row);
        if (!Number.isFinite(row)) return;
        if (!pathOnlyStore.manualCustomPlotRows.includes(row)) {
          pathOnlyStore.manualCustomPlotRows.push(row);
        }
        if (!pathOnlyStore.manualActiveCustomPlotRows.includes(row)) {
          pathOnlyStore.manualActiveCustomPlotRows =
            pathOnlyStore.manualActiveCustomPlotRows.concat([row]);
        }
      });
      return true;
    }
  },
  volumes: new VolumeState()
});
const pathOnlyAppend = Array.from({ length: 10 }, (_, i) => 100 + i);
// Simulate ensureExistingWaypointsTrackedBeforeRandomAppend (template layer).
(pathOnlyStore.anchorIndicesActive || []).forEach(row => {
  row = Number(row);
  if (!Number.isFinite(row)) return;
  if (!pathOnlyStore.manualCustomPlotRows.includes(row)) {
    pathOnlyStore.manualCustomPlotRows.push(row);
  }
  if (!pathOnlyStore.manualActiveCustomPlotRows.includes(row)) {
    pathOnlyStore.manualActiveCustomPlotRows =
      pathOnlyStore.manualActiveCustomPlotRows.concat([row]);
  }
});
const pathOnlyResult = pathOnlySession.appendPlotRows(pathOnlyAppend);
assert(pathOnlyResult.ok, "path-only append ok");
assert(
  pathOnlyStore.anchorIndicesActive.length === 15,
  "path-only append keeps prior anchors + random"
);

// Direct-trace Add-random must use the same Session append + rebuild path as waypoints.
const directAppendIds = Array.from({ length: 10 }, (_, i) => "pc1:" + i);
const directAppendStore = pathStore({
  trajectoryMode: "direct",
  manualSelectedVolIds: directAppendIds,
  manualMarkersByVolId: directAppendIds.reduce((acc, id, i) => {
    acc[id] = { plot_row: i };
    return acc;
  }, {}),
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: directAppendIds.map((_, i) => i),
  anchorTrajXY: Array.from({ length: 19 }, (_, i) => [i, i]),
  trajPlotRows: Array.from({ length: 19 }, (_, i) => i),
  editableTrajXY: Array.from({ length: 19 }, (_, i) => [i, i]),
  startXY: [0, 0],
  endXY: [9, 9],
  directEndpointVolumeIds: [],
  currentPath: null
});
const directAppendSession = new Session({
  store: directAppendStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  hooks: {
    appendPlotRows: rows => {
      rows.forEach(row => {
        row = Number(row);
        if (!Number.isFinite(row)) return;
        if (!directAppendStore.manualCustomPlotRows.includes(row)) {
          directAppendStore.manualCustomPlotRows.push(row);
        }
        if (!directAppendStore.manualActiveCustomPlotRows.includes(row)) {
          directAppendStore.manualActiveCustomPlotRows =
            directAppendStore.manualActiveCustomPlotRows.concat([row]);
        }
      });
      return true;
    }
  },
  volumes: new VolumeState()
});
const directAppendRows = Array.from({ length: 10 }, (_, i) => 200 + i);
const directAppendResult = directAppendSession.appendPlotRows(directAppendRows);
assert(directAppendResult.ok, "direct-trace append random waypoints ok");
assert(directAppendStore.manualActiveCustomPlotRows.length === 10, "direct-trace ten random rows active");
assert(directAppendStore.anchorIndicesActive.length === 29, "direct-trace append extends anchor rows");
assert((directAppendSession.path().pointRows() || []).length === 29,
  "direct-trace append puts each particle on, at its particle");
assert((directAppendSession.path().getPathXY() || []).length === 29
    && !directAppendStore.editableTrajXY,
  "direct-trace append gives a path of particles, each at its place, with no line of its own");
assert(directAppendSession.path().kind === "direct", "direct-trace append keeps direct path kind");
assert(directAppendSession.path().sampleCount() === 29, "direct-trace append sample count grows");

// Direct-trace editable polyline without pre-materialized plot rows must append.
const directEditableOnlyStore = pathStore({
  trajectoryMode: "direct",
  manualSelectedVolIds: [],
  manualMarkersByVolId: {},
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  editableTrajXY: Array.from({ length: 10 }, (_, i) => [i, i * 0.5]),
  startXY: [0, 0],
  endXY: [9, 4.5],
  directEndpointVolumeIds: [],
  currentPath: null
});
const directEditableOnlySession = new Session({
  store: directEditableOnlyStore,
  pathHooks: {
    rowXYForPlotRow: row => [Number(row), Number(row) * 0.5],
    nearestPlotRowForXY: x => Math.round(Number(x)),
    plotRowsForPathXY: xy => xy.map((_, i) => i)
  },
  hooks: {
    appendPlotRows: rows => {
      rows.forEach(row => {
        row = Number(row);
        if (!Number.isFinite(row)) return;
        if (!directEditableOnlyStore.manualCustomPlotRows.includes(row)) {
          directEditableOnlyStore.manualCustomPlotRows.push(row);
        }
        if (!directEditableOnlyStore.manualActiveCustomPlotRows.includes(row)) {
          directEditableOnlyStore.manualActiveCustomPlotRows =
            directEditableOnlyStore.manualActiveCustomPlotRows.concat([row]);
        }
      });
      return true;
    }
  },
  volumes: new VolumeState()
});
const editableOnlyAppend = Array.from({ length: 5 }, (_, i) => 500 + i);
const editableOnlyResult = directEditableOnlySession.appendPlotRows(editableOnlyAppend);
assert(editableOnlyResult.ok, "direct editable-only append ok");
const editableOnlyXY = directEditableOnlySession.path().getPathXY() || [];
const editableOnlyRows = directEditableOnlySession.path().pointRows() || [];
assert(editableOnlyXY.length === 15, "direct editable-only append extends the line's points");
assert(editableOnlyRows.length === 15, "direct editable-only append materializes plot rows");
// Random particles go on a line where double clicks on them would, between its ends,
// which stay: these lie beyond its end. (They went after its last point, wherever they
// lay.)
assert(
  JSON.stringify(editableOnlyXY[0]) === "[0,0]"
    && JSON.stringify(editableOnlyXY[14]) === "[9,4.5]"
    && editableOnlyRows[0] === 0
    && editableOnlyRows[14] === 9,
  "random particles put on a line leave its ends where they were"
);

// Direct-trace with no live geometry still rebuilds from catalog + custom selection.
const directRebuildStore = pathStore({
  trajectoryMode: "direct",
  manualSelectedVolIds: directAppendIds,
  manualMarkersByVolId: directAppendIds.reduce((acc, id, i) => {
    acc[id] = { plot_row: i };
    return acc;
  }, {}),
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  editableTrajXY: null,
  startXY: null,
  endXY: null,
  directEndpointVolumeIds: [],
  currentPath: null
});
const directRebuildSession = new Session({
  store: directRebuildStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  hooks: {
    appendPlotRows: rows => {
      rows.forEach(row => {
        row = Number(row);
        if (!Number.isFinite(row)) return;
        if (!directRebuildStore.manualCustomPlotRows.includes(row)) {
          directRebuildStore.manualCustomPlotRows.push(row);
        }
        if (!directRebuildStore.manualActiveCustomPlotRows.includes(row)) {
          directRebuildStore.manualActiveCustomPlotRows =
            directRebuildStore.manualActiveCustomPlotRows.concat([row]);
        }
      });
      return true;
    }
  },
  volumes: new VolumeState()
});
const directRebuildRows = Array.from({ length: 10 }, (_, i) => 300 + i);
const directRebuildResult = directRebuildSession.appendPlotRows(directRebuildRows);
assert(directRebuildResult.ok, "direct-trace rebuild append ok");
assert(directRebuildStore.anchorIndicesActive.length === 20,
  "direct-trace rebuild uses catalog + random waypoints");
assert(directRebuildSession.path().sampleCount() === 20,
  "direct-trace rebuild sample count is waypoint count");

console.log("path_append: ok");
