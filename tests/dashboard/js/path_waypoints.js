/**
 * Waypoint selection and visit order: one anchor per selected volume, marker
 * coordinates, and tours that interleave catalogue and custom rows.
 *
 * Run by ``TestTrajectoryScenarioScripts`` in
 * ``tests/dashboard/test_dashboard_trajectory_slots.py``.
 */
"use strict";

const {
  VolumeState, Session, Path, assert, pathStore
} = require("./_harness.js");

// Waypoint rebuild keeps one anchor per selected volume, even when two volumes
// snap to the same scatter particle.
const duplicateStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["v1", "v2"],
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  manualVolumeSnapActive: false,
  graphTraversalActive: false,
  manualMarkersByVolId: {
    v1: { plot_row: 7 },
    v2: { plot_row: 7 }
  },
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorKmeansVolumeIds: [],
  currentPath: null
});
const duplicatePath = Path.ensureCurrentPath(duplicateStore, {
  rowXYForPlotRow: row => [Number(row), Number(row) + 0.5]
});
const duplicateResult = duplicatePath.rebuildFromSelection({ force: true });
assert(duplicateResult.rows.join(",") === "7,7", "duplicate selected rows preserved");
assert(duplicateStore.anchorTrajXY.length === 2, "duplicate rows keep duplicate XY samples");
assert(duplicatePath.sampleCount() === 2, "duplicate rows count as two samples");

duplicateStore.manualActiveCustomPlotRows = [7, 8];
const customResult = duplicatePath.rebuildFromSelection({ force: true });
assert(customResult.rows.join(",") === "7,7,8", "custom row appends only when distinct");
assert(duplicateStore.anchorTrajXY.length === 3, "distinct custom row adds XY sample");

// plot_row alone is enough for densify APIs — do not require marker.xy / rowXY.
const plotRowOnlyStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["v1", "v2", "v3"],
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  manualVolumeSnapActive: false,
  graphTraversalActive: false,
  manualMarkersByVolId: {
    v1: { plot_row: 1 },
    v2: { plot_row: 2 },
    v3: { plot_row: 3 }
  },
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorKmeansVolumeIds: [],
  currentPath: null
});
const plotRowOnlyPath = Path.ensureCurrentPath(plotRowOnlyStore, {});
const plotRowOnlySel = plotRowOnlyPath.anchorRowsFromSelection({ includeCustom: false });
assert(plotRowOnlySel.rows.join(",") === "1,2,3", "plot_row-only markers resolve without xy");
assert(plotRowOnlySel.xy === null, "xy omitted when coordinates are unavailable");
plotRowOnlyPath.armInterpolation("volume");
assert(plotRowOnlyStore.manualVolumeSnapActive === true, "direct-line arm sets volume snap");
assert(plotRowOnlyStore.graphTraversalActive === false, "direct-line arm clears graph");

// Latent-only markers (xy, no plot_row) must not invent negative dataset indices.
const latentOnlyStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["pc:a", "pc:b"],
  manualMarkersByVolId: {
    "pc:a": { xy: [0, 0] },
    "pc:b": { xy: [1, 1] }
  },
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  currentPath: null
});
const latentOnlyPath = Path.ensureCurrentPath(latentOnlyStore, {});
const latentOnlySel = latentOnlyPath.anchorRowsFromSelection({ includeCustom: false });
assert(latentOnlySel.rows.length === 0, "xy-only markers are not fake plot rows");

// Visit-order waypoints must include Other / random indices with catalog vols.
const visitStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["pc2:0", "pc2:1", "pc2:2"],
  manualMarkersByVolId: {
    "pc2:0": { plot_row: 10 },
    "pc2:1": { plot_row: 20 },
    "pc2:2": { plot_row: 30 }
  },
  manualActiveCustomPlotRows: [101, 102, 103],
  manualCustomPlotRows: [101, 102, 103],
  currentPath: null
});
const visitPath = Path.ensureCurrentPath(visitStore, {
  rowXYForPlotRow: row => [Number(row), Number(row)]
});
const visitSel = visitPath.anchorRowsFromSelection({ includeCustom: true });
assert(
  visitSel.rows.join(",") === "10,20,30,101,102,103",
  "visit-order selection includes PC + random indices"
);
const catalogOnly = visitPath.anchorRowsFromSelection({ includeCustom: false });
assert(catalogOnly.rows.join(",") === "10,20,30", "catalog-only excludes random indices");
visitPath.rebuildFromSelection({ force: true });
assert(
  visitStore.anchorIndicesActive.join(",") === "10,20,30,101,102,103",
  "rebuildFromSelection keeps random indices on the path"
);

// Exact / Inexact must keep an interleaved catalog + Other tour (not regroup
// to catalog-then-custom).
const visitOrderRows = [101, 10, 102, 20, 103, 30];
visitStore.manualSelectedVolIds = ["pc2:0", "pc2:1", "pc2:2"];
visitStore.manualActiveCustomPlotRows = [101, 102, 103];
const visitOrderSession = new Session({
  store: visitStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  hooks: {},
  volumes: new VolumeState()
});
const visitOrderResult = visitOrderSession.setVisitOrderPath("exact", visitOrderRows);
assert(visitOrderResult.ok, "visit-order mutation ok");
assert(
  visitStore.anchorIndicesActive.join(",") === visitOrderRows.join(","),
  "visit-order keeps interleaved PC + random tour"
);
const afterVisitSel = visitOrderSession.path().anchorRowsFromSelection({ includeCustom: true });
assert(
  afterVisitSel.rows.join(",") === visitOrderRows.join(","),
  "selection helper preserves interleaved visit order"
);
visitOrderSession.rebuildFromSelection({ force: true });
assert(
  visitStore.anchorIndicesActive.join(",") === visitOrderRows.join(","),
  "rebuild after visit-order does not regroup catalog-then-custom"
);

// A visit order moves the points, and each slot is its point: the Other particles keep
// their volumes and pictures as the catalog volumes do.
const visitDecodeStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["pc3:0", "pc3:1", "pc3:2"],
  manualMarkersByVolId: {
    "pc3:0": { plot_row: 40 },
    "pc3:1": { plot_row: 50 },
    "pc3:2": { plot_row: 60 }
  },
  manualActiveCustomPlotRows: [201, 202, 203],
  manualCustomPlotRows: [201, 202, 203],
  currentPath: null
});
const visitDecodeVolumes = new VolumeState();
const visitDecodeSession = new Session({
  store: visitDecodeStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  hooks: {},
  volumes: visitDecodeVolumes
});
visitDecodeSession.rebuildFromSelection({ force: true });
const visitDecodeInitialIds = visitDecodeVolumes.ids();
visitDecodeVolumes.replaceSlots(
  visitDecodeInitialIds,
  visitDecodeInitialIds.map(id => ({ volume_b64: "V-" + id })),
  visitDecodeInitialIds.map(id => "img-" + id)
);
assert(visitDecodeVolumes.decodedCount() === 6 && visitDecodeVolumes.renderedCount() === 6,
  "visit-order fixture starts fully decoded and rendered");
const visitDecodeNewOrder = [201, 40, 202, 50, 203, 60];
const visitDecodeResult = visitDecodeSession.setVisitOrderPath("exact", visitDecodeNewOrder);
assert(visitDecodeResult.ok, "visit-order dispatch ok");
assert(
  visitDecodeVolumes.volumes().map(v => v.volume_b64).join(",")
    === "V-custom:201,V-pc3:0,V-custom:202,V-pc3:1,V-custom:203,V-pc3:2",
  "each point of the new order shows its own volume"
);
assert(visitDecodeVolumes.renderedCount() === 6,
  "the Other particles keep their pictures through the visit order");
var visitDecodeDebts = visitDecodeVolumes.decodeRenderDebts();
assert(visitDecodeDebts.decode === 0 && visitDecodeDebts.render === 0,
  "visit-order alone must never reintroduce Decode/Render debt on an already-ready path");

// Shared plot_row catalog volumes must keep distinct marker XY when rebuilding
// (Reset after visit-order must not hide point 3 under point 4).
const dupStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["pc1:0", "pc1:1", "pc1:2", "pc1:3"],
  manualMarkersByVolId: {
    "pc1:0": { plot_row: 10, xy: [0, 0] },
    "pc1:1": { plot_row: 20, xy: [1, 0] },
    // Two PC samples share a nearest-particle row but keep distinct latent XY.
    "pc1:2": { plot_row: 30, xy: [2, 0] },
    "pc1:3": { plot_row: 30, xy: [3, 0] }
  },
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: [30, 10, 30, 20],
  currentPath: null
});
const dupPath = Path.ensureCurrentPath(dupStore, {
  rowXYForPlotRow: row => [Number(row), Number(row)]
});
const dupSel = dupPath.anchorRowsFromSelection({ includeCustom: true });
assert(dupSel.rows.join(",") === "30,10,30,20", "prefer active order with duplicate plot rows");
assert(dupSel.xy && dupSel.xy.length === 4, "duplicate plot_row selection has xy");
assert(
  dupSel.xy[0][0] === 2 && dupSel.xy[2][0] === 3,
  "duplicate plot_row slots keep distinct catalog marker XY"
);
dupPath.rebuildFromSelection({ force: true, preferActiveOrder: false });
assert(
  dupStore.anchorIndicesActive.join(",") === "10,20,30,30",
  "preferActiveOrder:false restores catalog volume order"
);
assert(
  dupStore.anchorTrajXY[2][0] === 2 && dupStore.anchorTrajXY[3][0] === 3,
  "catalog rebuild keeps distinct XY for shared plot_row volumes"
);

// What is on a path is kept apart from how it is visited: an edit keeps the Original
// order of the waypoints still chosen and puts a new one where a double click on it
// puts it, whatever came before. On the waypoint tab a particle goes last, also one
// put back after it was taken off (it took the place it had first been typed at).
const keep = (sequence, chosen) => Path.keepOriginalOrder(sequence, chosen, {}).join(" ");
const pc1 = [0, 1, 2, 3].map(i => `vol:pc1:${i}`);
assert(
  keep([...pc1, "row:52", "row:89"], [...pc1, "row:89", "row:52", "row:88"])
    === "vol:pc1:0 vol:pc1:1 vol:pc1:2 vol:pc1:3 row:52 row:89 row:88",
  "waypoints still chosen keep their places, whatever order the selection lists"
);
assert(
  keep([...pc1, "row:89"], [...pc1, "row:52", "row:89"])
    === "vol:pc1:0 vol:pc1:1 vol:pc1:2 vol:pc1:3 row:89 row:52",
  "a particle put back goes last, not where it was first typed"
);
assert(
  keep(["vol:pc1:0", "row:65", "vol:pc1:1", "row:4", "vol:pc1:3"],
    ["vol:pc1:0", "vol:pc1:1", "vol:pc1:2", "vol:pc1:3", "row:65", "row:4", "row:88"])
    === "vol:pc1:0 row:65 vol:pc1:1 vol:pc1:2 row:4 vol:pc1:3 row:88",
  "particles between catalog volumes stay there; a volume goes beside its neighbours"
);
assert(
  keep(["vol:pc1:1", "vol:pc1:2", "row:7"], ["vol:pc1:0", "vol:pc1:1", "vol:pc1:2", "row:7"])
    === "vol:pc1:0 vol:pc1:1 vol:pc1:2 row:7",
  "the lowest volume of a set goes before the next higher one"
);
assert(
  keep([...pc1, "row:7"], [...pc1, "row:7", "vol:pc2:1", "vol:kmeans:2"])
    === "vol:pc1:0 vol:pc1:1 vol:pc1:2 vol:pc1:3 row:7 vol:pc2:1 vol:kmeans:2",
  "a set new to the path goes last, as a double click puts a particle (it went by set)"
);
const kmeans = [0, 1, 2, 3, 4].map(i => `vol:kmeans:${i}`);
assert(
  keep(["row:29", "row:50"], [...kmeans, "row:50"]) === `row:50 ${kmeans.join(" ")}`
    && keep(["vol:pc1:0", "row:50", "vol:pc1:1"], [...kmeans, "row:50"])
      === `row:50 ${kmeans.join(" ")}`,
  "a set chosen beside particles goes after them, as double clicks on its volumes would"
);
assert(
  keep([...pc1, "row:7", "row:8"], [...pc1, "row:8"]) === `${pc1.join(" ")} row:8`
    && keep([...pc1, "row:8"], [...pc1, "row:8", "row:7"]) === `${pc1.join(" ")} row:8 row:7`,
  "taking off and putting back is an edit of the path as it stands"
);
// A particle at a k-means volume is that volume's waypoint while the volume is chosen:
// named anew it keeps its place, and the set's other volumes go beside it.
const named = {
  "row:29": "vol:kmeans:4", "vol:kmeans:4": "row:29", "row:46": "vol:kmeans:1", "vol:kmeans:1": "row:46"
};
const keepNamed = (sequence, chosen) =>
  Path.keepOriginalOrder(sequence, chosen, {}, null, named).join(" ");
assert(
  keepNamed(["vol:pc1:0", "row:29", "row:50"], [...kmeans, "row:50"]) === `${kmeans.join(" ")} row:50`
    && keepNamed(["row:50", "row:29"], [...kmeans, "row:50"]) === `row:50 ${kmeans.join(" ")}`,
  "a particle at a volume of a set chosen stays as that volume, the set beside it (it went last)"
);
assert(
  keepNamed(["vol:kmeans:0", "vol:kmeans:4", "row:50"], ["vol:kmeans:0", "row:29", "row:50"])
    === "vol:kmeans:0 row:29 row:50",
  "a volume taken off whose particle stays chosen leaves the particle in its place"
);

// The direct tab puts a particle where its path passes nearest it, beyond an end
// where it lies past that end; nearest a point of the path, into the stretch beside it
// that it lengthens least.
const line = [[0, 0], [1, 0], [2, 0], [3, 0]];
assert(
  Path.placeAlongPath(line, [1.4, 0.3]) === 2 && Path.placeAlongPath(line, [-1, 0]) === 0
    && Path.placeAlongPath(line, [4, 0.1]) === 4 && Path.placeAlongPath(line, [0.2, -1]) === 1,
  "a particle goes where the path passes nearest it"
);
assert(
  Path.placeAlongPath([[0, 0], [1, 0], [1, 1]], [2, 0]) === 2,
  "nearest a point of the path, a particle goes on the side it lengthens least (not before)"
);
// A line keeps its ends, where they were put: on it a particle goes into the stretch
// nearest it, as a double click on it does (addCoordinate) and Random does.
assert(
  Path.placeAlongPath(line, [-1, 0], true) === 1 && Path.placeAlongPath(line, [4, 0.1], true) === 3
    && Path.placeAlongPath(line, [1.4, 0.3], true) === 2
    && Path.placeAlongPath([[0, 0], [1, 0], [1, 1]], [2, 0], true) === 2,
  "on a line a particle goes between its ends"
);

// Its path of a particle set too: each waypoint put on where the path passes nearest
// it, a set's volumes one by one in index order, as double clicks on the particles
// they stand on would put those; a set chosen alone in its index order.
const spot = {
  "vol:kmeans:0": [0, 0], "vol:kmeans:1": [1, 0], "vol:kmeans:2": [2, 0], "vol:kmeans:3": [3, 0],
  "row:5": [0.5, 0.3], "row:7": [-1, 0], "row:8": [4, 0.1], "row:9": [0.7, 0.1]
};
const kline = kmeans.slice(0, 4);
const centre = {};
kline.forEach((vol, i) => {
  centre[vol] = `row:${10 + i}`;
  spot[centre[vol]] = spot[vol];
});
const direct = (sequence, chosen) =>
  Path.keepOriginalOrder(sequence, chosen, {}, key => spot[key] || null);
const parts = ["row:8", "row:7", "row:5"];
let clicked = parts;
kline.forEach(vol => { clicked = direct(clicked, [...clicked, centre[vol]]); });
const bySet = direct(parts, [...kline, ...parts]);
assert(
  bySet.join(" ") === "row:8 vol:kmeans:3 vol:kmeans:2 vol:kmeans:1 vol:kmeans:0 row:7 row:5"
    && bySet.map(key => centre[key] || key).join(" ") === clicked.join(" "),
  "a set chosen beside particles goes where double clicks on its particles put them"
);
let laid = direct([], kline);
assert(laid.join(" ") === kline.join(" "), "a set chosen alone lays the path in index order");
["row:9", "row:5"].forEach(key => { laid = direct(laid, [...laid, key]); });
assert(
  laid.join(" ") === "vol:kmeans:0 row:5 row:9 vol:kmeans:1 vol:kmeans:2 vol:kmeans:3",
  "a particle goes where the path passes nearest it"
);
const offK1 = laid.filter(key => key !== "vol:kmeans:1");
assert(
  direct(offK1, [...offK1, "vol:kmeans:1"]).join(" ") === laid.join(" "),
  "a volume taken off and put back takes its place again"
);
const corner = { "vol:kmeans:0": [0, 0], "row:5": [1, 0], "vol:kmeans:1": [2, 0], "vol:kmeans:2": [1, 1] };
const around = (sequence, chosen) =>
  Path.keepOriginalOrder(sequence, chosen, {}, key => corner[key] || null).join(" ");
assert(
  around(["vol:kmeans:0", "row:5", "vol:kmeans:2"], ["vol:kmeans:0", "row:5", "vol:kmeans:2", "vol:kmeans:1"])
    === "vol:kmeans:0 row:5 vol:kmeans:1 vol:kmeans:2",
  "a volume put back nearest the particle beside it goes on the side it lengthens least"
);
const twoWays = {};
kline.forEach(vol => {
  twoWays[vol] = centre[vol];
  twoWays[centre[vol]] = vol;
});
const onLine = ["row:8", centre["vol:kmeans:1"], "row:7"];
let onLineClicked = onLine;
kline.filter(vol => !onLine.includes(centre[vol])).forEach(vol => {
  onLineClicked = direct(onLineClicked, [...onLineClicked, centre[vol]]);
});
const setOnLine = Path.keepOriginalOrder(
  onLine, [...kline, "row:8", "row:7"], {}, key => spot[key] || null, twoWays
);
assert(
  setOnLine.join(" ") === "row:8 vol:kmeans:3 vol:kmeans:2 vol:kmeans:1 vol:kmeans:0 row:7"
    && setOnLine.map(key => centre[key] || key).join(" ") === onLineClicked.join(" "),
  "a particle on the direct path at a volume of a set chosen stays there as that volume"
);
// Beside the direct tab's line (``keepEnds``) a set's volumes go between its ends, as
// double clicks on the line put them: one past an end goes in beside that end.
const besideLine = (sequence, chosen) => Path.keepOriginalOrder(
  sequence, chosen, {}, key => spot[key] || null, null, true
).join(" ");
assert(
  besideLine(["row:5", "row:9"], ["vol:kmeans:0", "row:5", "row:9"]) === "row:5 vol:kmeans:0 row:9"
    && direct(["row:5", "row:9"], ["vol:kmeans:0", "row:5", "row:9"]).join(" ")
      === "vol:kmeans:0 row:5 row:9",
  "beside the direct tab's line a set's volumes go between its ends"
);
const drawn = ["row:7", "row:9", "row:8"];
let oneByOne = ["vol:kmeans:0", "row:5"];
drawn.forEach(key => { oneByOne = direct(oneByOne, [...oneByOne, key]); });
assert(
  direct(["vol:kmeans:0", "row:5"], ["vol:kmeans:0", "row:5", ...drawn]).join(" ")
    === "row:7 vol:kmeans:0 row:5 row:9 row:8"
    && oneByOne.join(" ") === "row:7 vol:kmeans:0 row:5 row:9 row:8",
  "random particles go where double clicks on them in turn put them (after the last point)"
);

// A densified path made a path of waypoints keeps the volume of each point: a sample
// at the particle of a waypoint further on (3) stays a particle of its own, where laid
// again by particle it took that waypoint's volume, and the waypoint the sample's.
const densePath = Path.ensureCurrentPath(Path.newState(), {});
const denseRows = [1, 9, 3, 8, 2, 7, 3];
densePath.lay({
  waypoints: [1, 2, 3],
  ids: ["v1", "v2", "v3"],
  rows: denseRows,
  xy: denseRows.map((row, i) => [i, 0])
});
const byParticle = densePath.idsForRows(denseRows);
densePath.keepAsWaypoints([0, 1, 2, 3, 4, 5, 6], denseRows.map((row, i) => [i, 1]));
assert(
  densePath.pointIds().join(" ") === "v1 custom:9 custom:3 custom:8 v2 custom:7 v3"
    && densePath.points().every(p => p.waypoint && p.xy[1] === 1)
    && byParticle.join(" ") === "v1 custom:9 v3 custom:8 v2 custom:7 custom:3",
  "a densified path made a path of waypoints keeps each point's volume"
);

// The one rule of a double click on a particle, on every path: off where a point of
// the path stands on it, else on.
assert(
  JSON.stringify(Path.doubleClickEdit([15, 53, null, 67], 53))
    === JSON.stringify({ action: "remove", index: 1, row: 53 })
    && Path.doubleClickEdit([15, 53, null, 67], 88).action === "insert"
    && Path.doubleClickEdit([], 88).action === "insert",
  "a double click takes a particle of the path off and puts any other on"
);

console.log("path_waypoints: ok");
