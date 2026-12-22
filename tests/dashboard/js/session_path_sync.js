/**
 * Volume slots that are the points of a mixed catalogue/custom path, across densify,
 * deselection, append, restore, and reverse: each shows what is noted for its point.
 *
 * Run by ``TestTrajectoryScenarioScripts`` in
 * ``tests/dashboard/test_dashboard_trajectory_slots.py``.
 */
"use strict";

const {
  VolumeState, Session, Path, DirectTraceUiState, assert, followedState, pathStore, pathFields
} = require("./_harness.js");

// Mixed PC + Other waypoints: a slot for each of the 20 points, not a densified
// 10-anchor layout that leaves half the ticks inactive.
const mixedIds = Array.from({ length: 10 }, (_, i) => "pc1:" + i)
  .concat(Array.from({ length: 10 }, (_, i) => "custom:" + (100 + i)));
const mixedVolumes = new VolumeState();
mixedVolumes.replaceSlots(
  mixedIds.slice(0, 10),
  mixedIds.slice(0, 10).map((_, i) => ({ volume_b64: "V" + i })),
  []
);
const mixedSession = new Session({
  store: pathStore({
    trajectoryMode: "manual",
    manualSelectedVolIds: mixedIds.slice(0, 10),
    manualMarkersByVolId: mixedIds.slice(0, 10).reduce((acc, id, i) => {
      acc[id] = { plot_row: i };
      return acc;
    }, {}),
    manualActiveCustomPlotRows: Array.from({ length: 10 }, (_, i) => 100 + i),
    manualCustomPlotRows: Array.from({ length: 10 }, (_, i) => 100 + i),
    anchorIndicesActive: Array.from({ length: 20 }, (_, i) => (i < 10 ? i : 100 + (i - 10))),
    currentPath: null
  }),
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  volumes: mixedVolumes
});
mixedSession.path().lay({
  waypoints: Array.from({ length: 20 }, (_, i) => (i < 10 ? i : 100 + (i - 10))),
  ids: mixedIds.slice()
});
assert(mixedVolumes.slotCount() === 20, "mixed path has 20 slots");
assert(mixedVolumes.slotIdAt(0) === "pc1:0", "mixed path keeps catalog slot 0");
assert(mixedVolumes.slotIdAt(10) === "custom:100", "mixed path keeps custom slot 10");
assert(mixedVolumes.isDecoded(0), "catalog slot shows the volume noted for it");
assert(!mixedVolumes.isDecoded(10), "custom slot starts undecoded");

const mixedPath = mixedSession.path();
const mixedRows = Array.from({ length: 20 }, (_, i) => (i < 10 ? i : 100 + (i - 10)));
const inflatedXY = Array.from({ length: 39 }, (_, i) => [i, -i]);
mixedPath.applyCoordsPayload({
  anchor_indices: mixedRows.slice(),
  traj_xy: inflatedXY,
  z_traj: inflatedXY
}, { preserveWaypointGeometry: true });
assert(mixedSession.sampleCount() === 20, "undensified decode apply keeps 20 waypoint samples");
assert(!mixedSession.path().hasInteriorSamples, "undensified decode apply does not create interiors");

mixedPath.applyCoordsPayload({
  anchor_indices: mixedRows.slice(),
  traj_xy: inflatedXY,
  z_traj: inflatedXY
});
assert(mixedSession.path().sampleCount() === 39, "densify-armed decode apply may grow samples");
assert(mixedSession.path().hasInteriorSamples, "densified decode apply records interiors");

// After Decode/Render of an interleaved PC+Other path, deselecting Other leaves the PC
// points, each with its ChimeraX frame (by its id, not its index).
const rematchIds = [];
const rematchVols = [];
const rematchImgs = [];
for (let i = 0; i < 10; i++) {
  rematchIds.push("pc1:" + i);
  rematchVols.push({ volume_b64: "PC" + i });
  rematchImgs.push("img-pc-" + i);
  rematchIds.push("custom:" + (100 + i));
  rematchVols.push({ volume_b64: "CU" + i });
  rematchImgs.push("img-cu-" + i);
}
const rematchState = followedState(rematchIds, rematchVols, rematchImgs);
rematchState.setGenerated(true, "cache-rematch");
const catalogOnlyIds = Array.from({ length: 10 }, (_, i) => "pc1:" + i);
rematchState.lay(catalogOnlyIds);
assert(rematchState.slotCount() === 10, "deselect Other shrinks to catalog slots");
assert(rematchState.slotIdAt(0) === "pc1:0", "catalog slot 0 kept after Other deselection");
assert(rematchState.images()[0] === "img-pc-0", "catalog image 0 rematched by id");
assert(rematchState.images()[3] === "img-pc-3", "catalog image 3 rematched by id");
assert(rematchState.volumes()[3].volume_b64 === "PC3", "catalog volume 3 rematched by id");
assert(!rematchState.images().some((img) => String(img || "").indexOf("img-cu-") === 0),
  "custom images dropped after Other deselection");

// Visit order of a catalog-only path: selection order differs from path order.
const visitOrderIds = ["pc1:2", "pc1:0", "pc1:1"];
const visitOrderState = followedState(
  ["pc1:0", "pc1:1", "pc1:2"],
  [{ volume_b64: "A" }, { volume_b64: "B" }, { volume_b64: "C" }],
  ["imgA", "imgB", "imgC"]
);
visitOrderState.lay(visitOrderIds);
assert(visitOrderState.images().join(",") === "imgC,imgA,imgB",
  "visit-order realign rematches images by id");
assert(visitOrderState.volumes().map(v => v.volume_b64).join(",") === "C,A,B",
  "visit-order realign rematches volumes by id");

// Points taken off take no frame of the others with them: an interleaved path shrunk
// to its catalog points keeps their renders.
const preserveState = followedState(rematchIds, rematchVols, rematchImgs);
preserveState.setGenerated(true, "cache-preserve");
const beforeRendered = preserveState.renderedCount();
assert(beforeRendered === 20, "interleaved path starts fully rendered");
preserveState.lay(catalogOnlyIds);
assert(preserveState.renderedCount() === 10, "catalog-only shrink keeps all PC renders");
assert(preserveState.missingRenderIndices().length === 0, "no render debt after Other deselection");

// Path-slot authority after Other deselection: the retained PC rows must follow
// the live path order, not manualSelectedVolIds / picker order.
const afterOtherStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: ["pc1:0", "pc1:1", "pc1:2"],
  manualMarkersByVolId: {
    "pc1:0": { plot_row: 0 },
    "pc1:1": { plot_row: 1 },
    "pc1:2": { plot_row: 2 }
  },
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [100, 101],
  // This is the filtered path after an Exact / Inexact interleaving such as
  // [100, 2, 101, 0, 1] followed by deselecting Other.
  anchorIndicesActive: [2, 0, 1],
  anchorTrajXY: [[2, 2], [0, 0], [1, 1]],
  trajPlotRows: null,
  currentPath: null
});
const afterOtherSession = new Session({
  store: afterOtherStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  volumes: new VolumeState()
});
assert(
  afterOtherSession.waypointRows().join(",") === "2,0,1",
  "session waypointRows prefer filtered live path order after Other deselection"
);
const afterOtherIds = afterOtherSession.waypointRows().map(row => "pc1:" + row);
const afterOtherVolumes = followedState(
  ["custom:100", "pc1:2", "custom:101", "pc1:0", "pc1:1"],
  [
    { volume_b64: "CU100" },
    { volume_b64: "PC2" },
    { volume_b64: "CU101" },
    { volume_b64: "PC0" },
    { volume_b64: "PC1" }
  ],
  ["imgCU100", "imgPC2", "imgCU101", "imgPC0", "imgPC1"]
);
afterOtherVolumes.lay(afterOtherIds);
assert(afterOtherVolumes.ids().join(",") === "pc1:2,pc1:0,pc1:1",
  "slider ids follow path-derived PC order after Other deselection");
assert(afterOtherVolumes.images().join(",") === "imgPC2,imgPC0,imgPC1",
  "PC images remain attached to path-derived ids after Other deselection");
assert(afterOtherVolumes.missingRenderIndices().length === 0,
  "path-derived catalog-only slider has no false render debt");

// Densify / interpolate / snap must commit new samples as active Other waypoints
// (same path model as Add-random): path length === waypoint count, no interior layer.
const densifyPromoteStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: Array.from({ length: 3 }, (_, i) => "pc1:" + i),
  manualMarkersByVolId: Object.fromEntries(
    Array.from({ length: 3 }, (_, i) => ["pc1:" + i, { plot_row: i }])
  ),
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  manualVolumeSnapActive: true,
  graphTraversalActive: false,
  // Simulated densify result: 3 anchors + 1 interior per segment → 5 samples.
  // Interiors are particle rows 100, 101 (to be promoted to Other).
  anchorIndicesActive: [0, 1, 2],
  trajPlotRows: [0, 100, 1, 101, 2],
  anchorTrajXY: [[0, 0], [100, 100], [1, 1], [101, 101], [2, 2]],
  currentPath: null
});
const densifyPromoteSession = new Session({
  store: densifyPromoteStore,
  pathHooks: { rowXYForPlotRow: row => [Number(row), Number(row)] },
  volumes: new VolumeState()
});
const densifyPromotePath = densifyPromoteSession.path();
assert(densifyPromotePath.hasInteriorSamples, "pre-promote densify has sample interiors");
// Promote: activate interiors as Other and install full ordered waypoints.
densifyPromoteStore.manualActiveCustomPlotRows = [100, 101];
densifyPromoteStore.manualCustomPlotRows = [100, 101];
densifyPromoteStore.manualVolumeSnapActive = false;
densifyPromotePath.lay({
  waypoints: [0, 100, 1, 101, 2],
  xy: [[0, 0], [100, 100], [1, 1], [101, 101], [2, 2]]
});
assert(!densifyPromotePath.hasInteriorSamples,
  "after densify→Other promote, path length equals waypoints (no interior layer)");
assert(densifyPromoteSession.waypointCount() === 5,
  "densify interiors become waypoints like Add-random");
assert(densifyPromoteSession.sampleCount() === 5,
  "sampleCount matches waypoint count after densify promote");
assert(
  densifyPromoteStore.manualActiveCustomPlotRows.join(",") === "100,101",
  "densify interiors are active Other rows"
);
assert(densifyPromoteSession.volumes().slotCount() === 5,
  "densify-as-Other has one slot per waypoint");

// Add-random onto a loaded PC1 catalog: the PC points stay decoded; only the Other
// points owe decode (Decode 10, not Decode 20).
const appendDecodeStoreIds = Array.from({ length: 10 }, (_, i) => "pc1:" + i);
const appendDecodeVols = appendDecodeStoreIds.map((_, i) => ({ volume_b64: "PC" + i }));
const appendDecodeImgs = appendDecodeStoreIds.map((_, i) => "img-pc-" + i);
const appendDecodeState = followedState(appendDecodeStoreIds, appendDecodeVols, appendDecodeImgs);
const appendMixedIds = [];
for (let i = 0; i < 10; i++) {
  appendMixedIds.push("pc1:" + i);
  appendMixedIds.push("custom:" + (200 + i));
}
appendDecodeState.lay(appendMixedIds);
assert(appendDecodeState.slotCount() === 20, "append expands to PC + Other slots");
assert(appendDecodeState.decodedCount() === 10, "PC catalog volumes stay decoded after append");
assert(appendDecodeState.missingDecodeIndices().length === 10,
  "only Other / random slots owe decode after append");
assert(
  appendDecodeState.missingDecodeIndices().every((idx) => idx % 2 === 1),
  "missing decode indices are the Other slots"
);

// Path grow (PC1×10 + 10 Other): the catalog points keep their ChimeraX frames, by id.
const growPcIds = Array.from({ length: 10 }, (_, i) => "pc1:" + i);
const growPcImgs = growPcIds.map((_, i) => "img-pc-" + i);
const growState = followedState(
  growPcIds,
  growPcIds.map((_, i) => ({ volume_b64: "PC" + i })),
  growPcImgs
);
const grownMixedIds = growPcIds.concat(
  Array.from({ length: 10 }, (_, i) => "custom:" + (300 + i))
);
growState.lay(grownMixedIds);
assert(growState.slotCount() === 20, "the path grows to PC + Other slots");
assert(growState.renderedCount() === 10, "catalog ChimeraX survives path grow");
for (let gpi = 0; gpi < 10; gpi++) {
  assert(growState.isRendered(gpi), "PC slot keeps ChimeraX after grow");
}

// Add-random → clear Other must restore undensified catalog waypoints (PC1 × 10),
// not a densified (nAnchors-1)*(nInterp+1)+1 path such as 19.
const restoreStore = pathStore({
  trajectoryMode: "manual",
  manualSelectedVolIds: Array.from({ length: 10 }, (_, i) => "pc1:" + i),
  manualMarkersByVolId: Object.fromEntries(
    Array.from({ length: 10 }, (_, i) => ["pc1:" + i, { plot_row: i }])
  ),
  manualActiveCustomPlotRows: Array.from({ length: 10 }, (_, i) => 1000 + i),
  manualCustomPlotRows: Array.from({ length: 10 }, (_, i) => 1000 + i),
  manualVolumeSnapActive: false,
  graphTraversalActive: false,
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  currentPath: null
});
const restoreSession = new Session({
  store: restoreStore,
  pathHooks: {
    rowXYForPlotRow: row => [Number(row), Number(row)]
  },
  volumes: new VolumeState()
});
const restorePath = restoreSession.path();
assert(restorePath && restorePath.kind === "waypoint", "restore path is waypoint mode");
const rebuiltMixed = restorePath.rebuildFromSelection({ force: true });
assert(rebuiltMixed.ok && rebuiltMixed.rows.length === 20,
  "PC1 + 10 random rebuilds to 20 undensified waypoints");
assert(!restorePath.hasInteriorSamples, "mixed append path is not densified");
assert(restoreSession.waypointCount() === 20, "session reports 20 mixed waypoints");

// Simulate deselecting Other: clear active customs, rebuild from catalog selection.
restoreStore.manualActiveCustomPlotRows = [];
const rebuiltCatalog = restorePath.rebuildFromSelection({ force: true, preferActiveOrder: false });
assert(rebuiltCatalog.ok && rebuiltCatalog.rows.length === 10,
  "clearing Other restores 10 catalog waypoints");
assert(rebuiltCatalog.rows.join(",") === "0,1,2,3,4,5,6,7,8,9",
  "restored catalog order matches PC1 selection");
assert(!restorePath.hasInteriorSamples, "restored catalog path has no interiors");
assert(restoreSession.waypointCount() === 10, "session reports compact PC1 after clearing Other");
assert(restoreSession.sampleCount() === 10, "sampleCount stays compact after clearing Other");
// Path length equals anchors — no denser geometry is left to claim densify.
assert(
  !(restoreStore.anchorTrajXY && restoreStore.anchorTrajXY.length > 10),
  "no densified geometry remains after clearing Other"
);

// Reverse keeps decode/render readiness with each point (not its index).
const reverseReady = followedState(
  ["pc1:0", "custom:1", "pc1:2", "custom:3"],
  [
    { volume_b64: "A" },
    null,
    { volume_b64: "C" },
    null
  ],
  ["imgA", null, "imgC", null]
);
assert(reverseReady.missingDecodeIndices().length === 2, "two Other slots owe decode");
assert(reverseReady.missingRenderIndices().length === 2, "two Other slots owe render");
reverseReady.lay(reverseReady.points().reverse());
assert(reverseReady.ids().join(",") === "custom:3,pc1:2,custom:1,pc1:0",
  "reverse turns the ids with the path");
assert(reverseReady.isDecoded(1) && reverseReady.isRendered(1),
  "PC media stays ready after reverse (by identity)");
assert(reverseReady.isDecoded(3) && reverseReady.isRendered(3),
  "other PC media stays ready after reverse");
assert(reverseReady.missingDecodeIndices().length === 2,
  "decode debt unchanged by reverse");
assert(reverseReady.missingRenderIndices().length === 2,
  "render debt unchanged by reverse");

// Reverse keeps null-id interior media with its place (not flip XY alone).
const revPath = [[0, 0], [1, 0], [2, 0], [3, 0]];
const reverseGeom = followedState(
  ["pc1:0", null, null, "pc1:9"].map((id, i) => ({ id: id, xy: revPath[i] })),
  [
    { volume_b64: "E0", decoded: true },
    { volume_b64: "I1", decoded: true },
    { volume_b64: "I2", decoded: true },
    { volume_b64: "E1", decoded: true }
  ],
  ["p0", "p1", "p2", "p3"]
);
const i1Before = reverseGeom.volumes()[1].volume_b64;
const i1T = Number(reverseGeom.volumes()[1].path_t);
reverseGeom.lay(reverseGeom.points().reverse());
assert(reverseGeom.slotIdAt(0) === "pc1:9" && reverseGeom.slotIdAt(3) === "pc1:0",
  "reverse swaps endpoint catalog ids");
assert(reverseGeom.volumes()[2].volume_b64 === i1Before,
  "interior that was at index 1 moves to index 2 under reverse");
assert(Number(reverseGeom.volumes()[2].path_t).toFixed(3) === "0.667",
  "path_t is restamped to the new slot index after reverse");
assert(Number(reverseGeom.volumes()[1].path_t).toFixed(3) === "0.333",
  "other interior path_t restamped");
assert(
  reverseGeom.pathXy()[0][0] === 3 && reverseGeom.volumes()[0].volume_b64 === "E1",
  "endpoint media stays paired with reversed XY"
);
assert(i1T.toFixed(3) === "0.333", "precondition: interior started at t=1/3");

// Original order: PC1 / PC2 / kmeans subsets sort by native index; Other ignored.
const catalogMeta = {
  "pc1:2": { kind: "pc", pc: 1, sample_index: 2 },
  "pc1:0": { kind: "pc", pc: 1, sample_index: 0 },
  "pc1:1": { kind: "pc", pc: 1, sample_index: 1 },
  "pc2:1": { kind: "pc", pc: 2, sample_index: 1 },
  "pc2:0": { kind: "pc", pc: 2, sample_index: 0 },
  "kmeans:2": { kind: "kmeans", cluster_label: 2 },
  "kmeans:0": { kind: "kmeans", cluster_label: 0 },
  "kmeans:1": { kind: "kmeans", cluster_label: 1 }
};
assert(
  Path.sortCatalogVolumeIdsByOriginalIndex(
    ["pc1:2", "pc1:0", "pc1:1"],
    catalogMeta
  ).join(",") === "pc1:0,pc1:1,pc1:2",
  "PC1 original order is sample_index ascending"
);
assert(
  Path.sortCatalogVolumeIdsByOriginalIndex(
    ["kmeans:2", "kmeans:0", "kmeans:1"],
    catalogMeta
  ).join(",") === "kmeans:0,kmeans:1,kmeans:2",
  "kmeans original order is cluster_label ascending"
);
assert(
  Path.sortCatalogVolumeIdsByOriginalIndex(
    ["pc2:1", "pc1:2", "kmeans:1", "pc1:0", "pc2:0", "kmeans:0"],
    catalogMeta
  ).join(",") === "kmeans:0,kmeans:1,pc1:0,pc1:2,pc2:0,pc2:1",
  "mixed catalog sorts by subset then native index"
);

const interleavedSlots = [
  { kind: "custom", row: 101 },
  { kind: "catalog", volId: "pc1:2" },
  { kind: "custom", row: 102 },
  { kind: "catalog", volId: "pc1:0" },
  { kind: "catalog", volId: "pc1:1" },
  { kind: "custom", row: 103 }
];
const interleavedOrig = Path.reorderSlotsByOriginalCatalogIndex(
  interleavedSlots,
  catalogMeta
);
assert(
  interleavedOrig.volIds.join(",") === "pc1:0,pc1:1,pc1:2",
  "Original order rewrites PC1 slots by sample_index"
);
assert(
  interleavedOrig.customRows.join(",") === "101,102,103",
  "Original order leaves Other slots in place"
);
assert(
  interleavedOrig.slots.map(s => s.kind === "custom" ? ("c:" + s.row) : s.volId)
    .join(",") === "c:101,pc1:0,c:102,pc1:1,pc1:2,c:103",
  "Other positions are ignored when ordering the PC1 subset"
);

const kmSlots = [
  { kind: "catalog", volId: "kmeans:2" },
  { kind: "custom", row: 50 },
  { kind: "catalog", volId: "kmeans:0" },
  { kind: "catalog", volId: "kmeans:1" }
];
const kmOrig = Path.reorderSlotsByOriginalCatalogIndex(kmSlots, catalogMeta);
assert(
  kmOrig.slots.map(s => s.kind === "custom" ? ("c:" + s.row) : s.volId)
    .join(",") === "kmeans:0,c:50,kmeans:1,kmeans:2",
  "kmeans subset is index-ordered while Other stays put"
);

// Direct-trace densify: two endpoint catalog ids on a 3-point path (Decode 1).
const DirectTraceCtor = Path.DirectTracePath;
assert(DirectTraceCtor, "DirectTracePath is exported");
const directTraceStore = pathStore({
  trajectoryMode: "direct",
  directEndpointVolumeIds: ["pc1:0", "pc1:9"],
  editableTrajXY: [[0, 0], [0.5, 0.5], [1, 1]],
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  startXY: [0, 0],
  endXY: [1, 1],
  manualSelectedVolIds: [],
  manualTrajectoryVolumeIds: [],
  anchorKmeansVolumeIds: [],
  manualMarkersByVolId: {},
  manualCustomPlotRows: [],
  manualActiveCustomPlotRows: [],
  currentPath: null
});
const directTracePath = new DirectTraceCtor(directTraceStore, {});
assert(directTracePath.isDirectTraceMode(), "direct path reports direct-trace mode");
assert(
  directTracePath.getVolumeSlotIds(3).join(",") === "pc1:0,,pc1:9",
  "direct densify places endpoints at 0 and N-1"
);
const insertRes = directTracePath.addCoordinate([0.25, 0.25], { nearestSegment: true });
assert(insertRes && insertRes.ok && insertRes.action === "insert", "insert adds an interior point");
assert(
  directTracePath.getEndpointVolumeIds().join(",") === "pc1:0,pc1:9",
  "insert preserves endpoint catalog ids"
);
assert(directTracePath.sampleCount() === 4, "insert grows path to 4 samples");

// A point added to a line snapped to particles is at its nearest particle until the
// server snaps it: the line keeps a particle, and each slot its name, at every point.
// (With a point more than particles, the slots between the ends lost their names.)
const snappedStore = pathStore(Object.assign(pathFields(directTraceStore), {
  trajectoryMode: "nearest",
  editableTrajXY: [[0, 0], [0.5, 0.5], [1, 1]],
  trajPlotRows: [10, 20, 30]
}));
const snappedLine = new DirectTraceCtor(snappedStore, { nearestPlotRowForXY: () => 77 });
const snappedInsert = snappedLine.addCoordinate([0.25, 0.25], { nearestSegment: true });
assert(
  snappedInsert.ok && snappedInsert.index === 1
    && snappedLine.getVolumeSlotIds(4).join(",")
      === "custom:10,custom:77,custom:20,custom:30",
  "a point added to a snapped line is named by its nearest particle"
);

// A path of particles (typed, random, or a snapped line a particle was taken off) has
// no line to put a point on: the page puts the particle on as an Other particle.
const particlesStore = pathStore(Object.assign(pathFields(snappedStore), {
  editableTrajXY: [[0, 0], [0.5, 0.5], [1, 1]],
  trajPlotRows: [10, 20, 30],
  anchorIndicesActive: [10, 20, 30]
}));
const particlesPath = new DirectTraceCtor(particlesStore, { nearestPlotRowForXY: () => 77 });
const particlesInsert = particlesPath.addCoordinate([0.25, 0.25], { nearestSegment: true });
assert(
  !particlesInsert.ok && particlesInsert.reason === "path_of_particles"
    && (particlesPath.getPathXY() || []).length === 3
    && particlesPath.pointRows().join(",") === "10,20,30",
  "a path of particles takes no point of a line"
);

// A double click on the particle a point of a line stands on takes that point off
// (doubleClickEdit): a snapped line stands on its particles, a drawn line on the
// particle a double click put a point between its ends on. Its ends are at catalog
// volumes and stay.
assert(
  snappedLine.particleRowsOnLine(77).join(",") === snappedStore.trajPlotRows.join(",")
    && snappedStore.trajPlotRows.indexOf(77) === 1,
  "a snapped line stands on its particles"
);
const drawnStore = pathStore(Object.assign(pathFields(directTraceStore), {
  editableTrajXY: [[0, 0], [0.25, 0.25], [0.5, 0.5], [1, 1]]
}));
const drawnLine = new DirectTraceCtor(drawnStore, {
  rowXYForPlotRow: row => ({ 7: [0.2503, 0.2497], 8: [0.75, 0.75] })[Number(row)] || [0, 0]
});
assert(
  drawnLine.particleRowsOnLine(7).join(",") === ",7,,"
    && drawnLine.particleRowsOnLine(3).join(",") === ",,,",
  "a drawn line stands on a particle only where a point between its ends was put on it"
);
const drawnEnd = drawnLine.removeCoordinateAt(0);
assert(
  !drawnEnd.ok && drawnStore.editableTrajXY.length === 4,
  "a drawn line keeps its ends"
);
const drawnBefore = JSON.stringify(drawnStore.editableTrajXY);
const drawnPut = drawnLine.addCoordinate([0.75, 0.75], { nearestSegment: true });
assert(
  drawnPut.ok && drawnLine.particleRowsOnLine(8)[drawnPut.index] === 8,
  "a particle double clicked onto a drawn line is where its point stands"
);
const drawnOff = drawnLine.removeCoordinateAt(drawnPut.index);
assert(
  drawnOff.ok && JSON.stringify(drawnStore.editableTrajXY) === drawnBefore
    && drawnLine.sampleCount() === 4,
  "a second double click on that particle gives the drawn line back"
);
// A 3-point direct line between two catalog volumes: the ends are theirs, and the
// point between them owes its decode.
directTracePath.layLine([[0, 0], [0.5, 0.5], [1, 1]]);
directTracePath.setEndpointVolumeIds(["pc1:0", "pc1:9"]);
assert(
  directTracePath.getSelectedVolumeIds().join(",") === "pc1:0,pc1:9",
  "direct compact ids are the two endpoints"
);
const directTraceVolumes = followedState(directTracePath.points());
assert(directTraceVolumes.slotCount() === 3, "a slot for each point of the direct line");
assert(
  directTraceVolumes.ids().join(",") === "pc1:0,,pc1:9",
  "the ends are the catalog volumes, the point between them has no id"
);
directTraceVolumes.setDecoded(0, { decoded: true, catalog_id: "pc1:0" });
directTraceVolumes.setDecoded(2, { decoded: true, catalog_id: "pc1:9" });
assert(
  directTraceVolumes.missingDecodeIndices().join(",") === "1",
  "catalog endpoints do not inflate Decode debt on a 3-point direct path"
);
// A volume decoded for a moved end leaves it owed to ChimeraX until its frame lands.
directTraceVolumes.markStale(2);
directTraceVolumes.setRendered(2, null);
directTraceVolumes.setDecoded(2, { volume_b64: "vtk-end-2", catalog_id: "pc1:9" });
assert(directTraceVolumes.isStale(2), "setDecoded keeps stale until ChimeraX");
directTraceVolumes.setRendered(2, "fresh-cx-end");
assert(!directTraceVolumes.isStale(2), "setRendered clears stale after ChimeraX");
assert(
  directTraceVolumes.images()[2] === "fresh-cx-end",
  "ChimeraX frame lands on previously stale endpoint"
);

// An end moved off its catalog volume keeps its mark wherever the path puts it.
const endPoints = (xs) => xs.map((x, i) => ({
  id: i === 0 ? "pc1:0" : (i === xs.length - 1 ? "pc1:9" : null),
  xy: [x, 0]
}));
const movedEnd = followedState(
  endPoints([0, 1, 2, 3]),
  [{ volume_b64: "E0" }, { volume_b64: "I1" }, { volume_b64: "I2" }, { volume_b64: "W9" }],
  ["f0", "f1", "f2", "g9"]
);
movedEnd.markDetached(3);
movedEnd.markStale(3);
movedEnd.lay(endPoints([0, 0.6, 1.2, 1.8, 2.4, 3]));
assert(movedEnd.detachedIndices().join() === "5", "more points: the moved end keeps its mark");
movedEnd.lay(movedEnd.points().reverse());
assert(movedEnd.detachedIndices().join() === "0", "reversed: the mark goes with the end");
movedEnd.clearStaleAt(0);
assert(movedEnd.isDetached(0), "the volume owed landing keeps the end off its catalog volume");
movedEnd.clearDetached();
assert(!movedEnd.detachedIndices().length, "a new path: no point is off its sample");

// DirectTraceUiState: controls alignment.
const DirectUi = DirectTraceUiState;
assert(DirectUi, "CryoDirectTraceUiState is exported");
const ui = new DirectUi();
let controlN = 3;
const aligned = ui.alignControlsToLivePath({
  editableTrajXY: [[0, 0], [0.3, 0.3], [0.6, 0.6], [1, 1]],
  controlNPoints: controlN,
  setControlNPoints: function (n) { controlN = n; }
});
assert(aligned.pathN === 4 && controlN === 4 && aligned.controlUpdated,
  "insert-grown path bumps Trajectory-controls nPoints");
let controlKeep = 8;
const noShrink = ui.alignControlsToLivePath({
  editableTrajXY: [[0, 0], [0.5, 0.5], [1, 1]],
  controlNPoints: controlKeep,
  setControlNPoints: function (n) { controlKeep = n; }
});
assert(controlKeep === 8 && noShrink.pathN === 8 && !noShrink.controlUpdated,
  "nPoints control is not pulled down to a shorter editable path");
assert(
  ui.rebuildPointCountForDirectMode({
    editableTrajXY: [[0, 0], [0.5, 0.5], [1, 1], [1.5, 1.5]],
    controlNPoints: 3
  }) === 4,
  "→direct rebuild uses max(control, editable) length"
);
assert(ui.pathDisplayLengthMismatch(5, 3), "detects path vs slider length mismatch");
assert(!ui.pathDisplayLengthMismatch(4, 4), "matching lengths are not a mismatch");

// Nearest snap: a point the server snaps away from its place has no volume there, and
// one that drifts by less than the server's rounding of places keeps its own.
const freePath = [[0, 0], [0.5, 0.25], [1, 1]];
const snapPoints = (xy) => ["pc1:0", null, "pc1:9"].map((id, i) => ({ id: id, xy: xy[i] }));
const nearestSnap = followedState(
  snapPoints(freePath),
  [
    { volume_b64: "E0", decoded: true },
    { volume_b64: "FREE", decoded: true },
    { volume_b64: "E1", decoded: true }
  ],
  ["p0", "p1", "p2"]
);
nearestSnap.lay(snapPoints([[0, 0], [0.5004, 0.2504], [1, 1]]));
assert(
  nearestSnap.missingDecodeIndices().length === 0,
  "sub-rounding drift on both axes keeps every volume"
);
nearestSnap.lay(snapPoints([[0, 0], [0.7, 0.7], [1, 1]]));
assert(
  nearestSnap.missingDecodeIndices().join(",") === "1",
  "only the snapped-away interior owes a decode"
);
nearestSnap.lay(snapPoints(freePath));
assert(
  nearestSnap.isDecoded(1) && nearestSnap.volumes()[1].volume_b64 === "FREE",
  "back at its place, the interior shows its volume again"
);

// Choose-waypoints: endpoint displacement vs default PC1 vol 1 / vol 10 pair.
function selftestPathEndpointIdsFromRows(rows, selectedIds, markersByVolId) {
  if (!rows || rows.length < 2) return [];
  const volsByRow = {};
  (selectedIds || []).forEach((id) => {
    const marker = markersByVolId[id];
    if (!marker || marker.plot_row == null) return;
    const pr = Number(marker.plot_row);
    if (!Number.isFinite(pr)) return;
    if (!volsByRow[pr]) volsByRow[pr] = [];
    volsByRow[pr].push(String(id));
  });
  const firstList = volsByRow[rows[0]];
  const lastList = volsByRow[rows[rows.length - 1]];
  const firstId = firstList && firstList.length ? firstList[0] : null;
  const lastId = lastList && lastList.length ? lastList[lastList.length - 1] : null;
  return firstId && lastId ? [firstId, lastId] : [];
}
function selftestEndpointsDisplaced(endpoints, defaults) {
  return endpoints.length >= 2 && defaults.length >= 2
    && (endpoints[0] !== defaults[0] || endpoints[1] !== defaults[1]);
}
const pc10Rows = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
const pc10Ids = Array.from({ length: 10 }, (_, i) => "pc1:" + i);
const pc10Markers = Object.fromEntries(
  pc10Ids.map((id, i) => [id, { plot_row: i }])
);
const defaultPc1Endpoints = ["pc1:0", "pc1:9"];
const intactEndpoints = selftestPathEndpointIdsFromRows(pc10Rows, pc10Ids, pc10Markers);
assert(
  !selftestEndpointsDisplaced(intactEndpoints, defaultPc1Endpoints),
  "default PC1×10 path endpoints match vol 1 / vol 10"
);
const reversedPc10Rows = pc10Rows.slice().reverse();
const reversedEndpoints = selftestPathEndpointIdsFromRows(
  reversedPc10Rows,
  pc10Ids,
  pc10Markers
);
assert(
  selftestEndpointsDisplaced(reversedEndpoints, defaultPc1Endpoints),
  "reversed PC1×10 path endpoints are displaced from defaults"
);
assert(
  reversedEndpoints.join(",") === "pc1:9,pc1:0",
  "reversed path reports swapped endpoint catalog ids"
);

// Direct-trace particle-set selection: rebuildFromSelection places one point
// per catalog volume at marker XY (choose-waypoints parity) — never densify.
const directPcStore = pathStore({
  trajectoryMode: "direct",
  startXY: [0, 0],
  endXY: [1, 1],
  editableTrajXY: [[0, 0], [0.33, 0.33], [0.66, 0.66], [1, 1]],
  directEndpointVolumeIds: ["pc1:0", "pc1:9"],
  manualSelectedVolIds: Array.from({ length: 10 }, (_, i) => "pc1:" + i),
  manualMarkersByVolId: Object.fromEntries(
    Array.from({ length: 10 }, (_, i) => [
      "pc1:" + i,
      { plot_row: 100 + i, xy: [i * 0.1, i * 0.2], vol_id: "pc1:" + i }
    ])
  ),
  manualActiveCustomPlotRows: [],
  manualCustomPlotRows: [],
  anchorIndicesActive: null,
  anchorTrajXY: null,
  trajPlotRows: null,
  currentPath: null
});
const directPcPath = new DirectTraceCtor(directPcStore, {});
assert(directPcPath.isDirectTraceMode(), "particle-set direct path stays direct");
const directPcRebuild = directPcPath.rebuildFromSelection({ force: true });
assert(directPcRebuild.ok, "direct-trace particle-set rebuild ok");
assert(directPcRebuild.rows && directPcRebuild.rows.length === 10,
  "direct-trace particle-set path has one point per PC1 volume");
assert(
  directPcRebuild.xy
    && directPcRebuild.xy.length === 10
    && Math.abs(directPcRebuild.xy[0][0] - 0) < 1e-9
    && Math.abs(directPcRebuild.xy[9][0] - 0.9) < 1e-9
    && Math.abs(directPcRebuild.xy[9][1] - 1.8) < 1e-9,
  "direct-trace particle-set points use catalog marker XY"
);
assert(!directPcStore.editableTrajXY, "particle-set rebuild clears editable polyline");
assert(directPcPath.sampleCount() === 10 && !directPcPath.hasInteriorSamples,
  "particle-set rebuild leaves no densified samples");

// The path is one list of points: a waypoint is the first point at its particle after
// the one before, the lists the page reads are drawn from the points, and an edit moves
// a point's particle, place and colour together.
const listStore = Path.newState();
const listPath = Path.ensureCurrentPath(listStore, {});
const placesOf = path => (path.getPathXY() || []).map(pt => pt[0]).join(",");
listPath.lay({
  waypoints: [5, 9],
  rows: [5, 7, 7, 9],
  xy: [[0, 0], [1, 0], [2, 0], [3, 0]],
  colors: ["red", null, null, "blue"]
});
assert(
  listStore.anchorIndicesActive.join(",") === "5,9"
    && listStore.trajPlotRows.join(",") === "5,7,7,9"
    && placesOf(listPath) === "0,1,2,3" && !listStore.editableTrajXY,
  "a path through two waypoints and two samples reads as its waypoints, rows and places"
);
let viewWritten = null;
try {
  listStore.trajPlotRows = [1, 2];
} catch (err) {
  viewWritten = err;
}
assert(viewWritten && listStore.trajPlotRows.length === 4,
  "the lists the page reads of a path cannot be written over its points");
listPath.setWaypoints([9, 5]);
assert(
  listPath.points().map(p => p.row + "@" + p.xy[0] + ":" + p.color).join(" ")
    === "9@3:blue 5@0:red"
    && !listStore.trajPlotRows,
  "waypoints in a new order keep their places and colours; the samples between them go"
);
listPath.lay({ waypoints: [5, 8, 9], rows: [5, 7, 8, 9] });
listPath.removePointsAt([2]);
assert(
  listStore.anchorIndicesActive.join(",") === "5,9"
    && listStore.trajPlotRows.join(",") === "5,7,9",
  "a waypoint taken off the path is off its waypoints too"
);
listPath.lay({ waypoints: [5, 9], rows: [5, 7, 8] });
assert(
  listPath.pointRows().join(",") === "5,9" && listPath.points().every(p => p.waypoint),
  "rows that miss a waypoint give the waypoints alone, to be filled in again"
);
listPath.lay({ waypoints: [5, 9], rows: [5, 7, 9], xy: [[0, 0], [1, 0], [3, 0]] });
listPath.forgetPlaces(true);
assert(listPath.pointRows().join(",") === "5,7,9" && !listPath.getPathXY(),
  "a path of particles keeps its points when the axes change, but not their places");
listPath.lay({ waypoints: [5, 9], rows: [5, 7, 9], xy: [[0, 0], [1, 0], [3, 0]] });
listPath.forgetPlaces(false);
assert(listPath.pointRows().join(",") === "5,9" && !listPath.getPathXY(),
  "else only its waypoints stay when the axes change");
listPath.lay({ line: true, rows: [3, 4, 6], xy: [[0, 0], [1, 1], [2, 2]] });
listPath.layLine([[0, 0], [1, 2], [2, 2]]);
listPath.movePoint(2, [4, 4]);
assert(
  listPath.pointRows().join(",") === "3,4,6" && placesOf(listPath) === "0,1,4"
    && listStore.editableTrajXY && !listStore.anchorIndicesActive
    && listPath.getEnd().join(",") === "4,4",
  "a snapped line laid again keeps its particles, and ends where its last point is dragged"
);

// Each point carries the id of its volume: a waypoint at a particle the path had a point
// at keeps that volume, a particle new to the path takes the page's id for it, the
// points of a snapped line are their particles, and a drawn line's ends are its catalog
// volumes, with the points between them known by their places.
const idsOf = path => path.pointIds().map(String).join(" ");
const idStore = Path.newState();
const idPath = Path.ensureCurrentPath(idStore, {
  slotIdForRow: row => (row === 9 ? "kmeans20:3" : "custom:" + row)
});
idPath.lay({ waypoints: [5, 7, 9], ids: ["pc1:0", null, null] });
assert(idsOf(idPath) === "pc1:0 custom:7 kmeans20:3",
  "a waypoint path's points are its catalog volume and the particles as the page names them");
idPath.setWaypoints([9, 5, 7]);
idPath.lay({ waypoints: [9, 5, 7], rows: [9, 6, 5, 7] });
assert(idsOf(idPath) === "kmeans20:3 custom:6 pc1:0 custom:7",
  "waypoints in a new order keep their volumes, and a reply's samples are their particles");
idPath.lay({
  waypoints: [5, 5, 7], ids: ["pc1:0", "custom:5", null], xy: [[0, 0], [1, 1], [2, 2]]
});
idPath.setWaypoints([7, 5, 5]);
assert(idsOf(idPath) === "custom:7 pc1:0 custom:5",
  "two volumes at one particle stay apart, in their order, when the path is reordered");
idPath.setWaypoints([5, 7, 5], ["custom:5", "custom:7", "pc1:0"]);
assert(
  idsOf(idPath) === "custom:5 custom:7 pc1:0"
    && placesOf(idPath) === "1,2,0"
    && idPath.idsForRows([5, 5]).join(" ") === "custom:5 pc1:0",
  "an order that names its waypoints' volumes puts each, with its place, where it says"
);
idPath.lay({ waypoints: [5, 7], ids: ["pc1:0", null] });
idPath.lay({ waypoints: [5, 9], ids: idPath.particleIds([5, 9]) });
assert(idsOf(idPath) === "custom:5 kmeans20:3",
  "particles typed in place of the path are themselves, also at a PC sample's particle");
const lineIdStore = Path.newState();
lineIdStore.trajectoryMode = "direct";
const lineIdPath = Path.ensureCurrentPath(lineIdStore, {});
lineIdPath.setEndpointVolumeIds(["pc1:0", "pc1:9"]);
lineIdPath.lay({ line: true, xy: [[0, 0], [1, 1], [2, 2]] });
lineIdPath.setEndpointVolumeIds(["pc2:0", "pc2:9"]);
assert(idsOf(lineIdPath) === "pc2:0 null pc2:9",
  "a drawn line's ends are its catalog volumes, which it takes as they come");
lineIdStore.trajectoryMode = "nearest";
lineIdPath.lay({ line: true, rows: [3, 4, 6], xy: [[0, 0], [1, 1], [2, 2]] });
assert(idsOf(lineIdPath) === "custom:3 custom:4 custom:6",
  "the points of a line snapped to particles are those particles, its ends too");

// A line snapped to particles keeps where each point was drawn, to be laid again from
// there ("Points") as a line not snapped is: a reply snaps the places sent, or, sent
// none, the line between the ends; a point dragged is drawn where it is dropped.
const snapStore = Path.newState();
snapStore.trajectoryMode = "nearest";
const snapPath = Path.ensureCurrentPath(snapStore, {});
snapPath.setEndpoints([0, 0], [4, 0]);
snapPath.applyCoordsPayload({ traj_rows: [1, 2, 3], traj_xy: [[0, 1], [2.5, 1], [4, -1]] });
assert(
  JSON.stringify(snapPath.drawnXY()) === "[[0,0],[2,0],[4,0]]"
    && JSON.stringify(snapPath.getPathXY()) === "[[0,1],[2.5,1],[4,-1]]",
  "a line the reply laid between the ends and snapped was drawn between them"
);
snapPath.layLine([[0, 0], [1, 0], [3, 0], [4, 0]]);
snapPath.applyCoordsPayload({
  traj_rows: [1, 5, 6, 3], traj_xy: [[0, 1], [1, 2], [3, 2], [4, -1]]
});
snapPath.movePoint(1, [1, 3]);
snapPath.applyCoordsPayload({
  traj_rows: [1, 7, 6, 3], traj_xy: [[0, 1], [1, 4], [3, 2], [4, -1]]
});
assert(
  JSON.stringify(snapPath.drawnXY()) === "[[0,0],[1,3],[3,0],[4,0]]"
    && snapPath.pointRows().join(",") === "1,7,6,3",
  "snapped again, a line keeps where its points were drawn, a dragged one where dropped"
);

// The waypoint selection keeps which volumes and Other particles are chosen; their order
// is the path's: a Reverse, a visit order or Original order turns or reorders the
// points alone. Those chosen with no point of their own follow, as they were chosen.
const choiceStore = Path.newState();
const choicePath = Path.ensureCurrentPath(choiceStore, {
  slotIdForRow: row => "custom:" + row
});
choiceStore.manualSelectedVolIds = ["pc1:0", "pc1:1", "kmeans20:2", "pc1:2"];
choiceStore.manualActiveCustomPlotRows = [7, 8, 3];
choicePath.lay({ waypoints: [5, 7, 6, 3, 4], ids: ["pc1:0", null, "pc1:1", null, "pc1:2"] });
const chosenOf = store => store.manualSelectedVolIds.join(" ")
  + " | " + store.manualActiveCustomPlotRows.join(" ");
assert(chosenOf(choiceStore) === "pc1:0 pc1:1 pc1:2 kmeans20:2 | 7 3 8",
  "the chosen are in the path's order, those with no point of their own after");
choicePath.reverse();
assert(chosenOf(choiceStore) === "pc1:2 pc1:1 pc1:0 kmeans20:2 | 3 7 8",
  "a Reverse turns the selection with its points");
choicePath.setWaypoints([6, 3, 5, 7, 4]);
assert(chosenOf(choiceStore) === "pc1:1 pc1:0 pc1:2 kmeans20:2 | 3 7 8",
  "a visit order reorders it with them");
let frozenChoice = false;
try {
  choiceStore.manualSelectedVolIds.push("pc1:3");
} catch (e) {
  frozenChoice = e.name === "TypeError";
}
choiceStore.manualSelectedVolIds = choiceStore.manualSelectedVolIds.concat(["pc1:3"]);
assert(frozenChoice && chosenOf(choiceStore) === "pc1:1 pc1:0 pc1:2 kmeans20:2 pc1:3 | 3 7 8",
  "a volume is chosen by naming the chosen anew, never in place");

console.log("session_path_sync: ok");
