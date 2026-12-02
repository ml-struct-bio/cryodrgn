/* Trajectory page script. Values come from window.CRYO_TRAJECTORY_CFG. */

(function() {
  var pageCfg = window.CRYO_TRAJECTORY_CFG;

  var trajAxisCols = pageCfg.trajAxisCols;
  var colorCols = pageCfg.numericCols;
  var covariateDisplayMap = pageCfg.covariateDisplayMap;
  var discreteColorCols = pageCfg.discreteColorColumns;
  var dx = pageCfg.defaultX;
  var dy = pageCfg.defaultY;
  var expWorkdir = pageCfg.expWorkdir;
  var trajKmeansK = pageCfg.expKmeans;
  var trajPrefetchCpus = pageCfg.preloadCpus;
  var trajChimeraxCpus = pageCfg.chimeraxCpusDefault;
  var trajDecodeGpuCount = pageCfg.trajDecodeGpuCount;
  var TRAJ_VTK_BUNDLE_URL = pageCfg.urls.volumeRaycastVtkBundle;
  var TRAJ_DECODE_PROGRESS_URL = pageCfg.urls.apiTrajectoryVolumesDecodeProgress;
  var TRAJ_GIF_ASSEMBLE_URL = pageCfg.urls.apiLatent3dPlotGifFromPngFrames;

  /** A fetch reply as ``{ ok, j }``: whether it succeeded, and its JSON body. */
  function jsonReply(r) {
    return r.json().then(function(j) { return { ok: r.ok, j: j }; });
  }

  var trajectoryMode = "manual";
  var graphTraversalActive = false;
  var manualVolumeSnapActive = false;
  var manualParticleSnapPathActive = false;
  var manualInterpTrajectoryCount = 0;
  // Snapshot used to remap decoded volume slots onto a rebuilt traj_rows path
  // after catalog-anchor deselection while interpolation remains armed.
  var pendingDecodedVolumeRemap = null;
  var manualInterpolatedVolumeReversePending = false;
  var DEFAULT_DIRECT_TRAJ_N_POINTS = 4;
  var DEFAULT_MANUAL_TRAJ_N_POINTS = 1;
  var anchorIndicesActive = null;
  var anchorTrajXY = null;
  var editableTrajXY = null;
  var trajPlotRows = null;
  var trajMarkerColors = null;
  var startXY = null;
  var endXY = null;
  /** Shared mutable store + active TrajectoryPath instance (DirectTracePath | WaypointPath). */
  var trajPathStore = null;
  var currentPath = null;
  var trajScatterHoverPlotRow = null;
  var trajScatterLastClickAt = 0;
  var trajScatterLastClickRow = NaN;
  var TRAJ_SCATTER_DOUBLE_CLICK_MS = 350;
  var scatterLoadGeneration = 0;
  var pendingTrajScatterAfterPlot = null;
  var trajScatterPlotWatchdog = null;
  var TRAJ_SCATTER_PLOT_TIMEOUT_MS = 90000;
  var volumeGeneration = 0;
  var volumeCacheFetchGen = 0;
  var trajectoryVolumeFetchInFlight = false;
  var trajectoryChimeraxViewRerenderInFlight = false;
  var activeVolumeJobId = null;
  var lastLatentTrajectoryPointCount = 0;
  var dragEndpoint = null;
  var dragPointIndex = -1;
  var dragListenersWired = false;
  var manualScatterPickWired = false;
  var trajOutlineHookWired = false;
  var trajGlyphOverlayRaf = 0;
  /** Live axis ranges from plotly_relayouting while scattergl pan/zoom is in progress. */
  var trajGlyphPanAxisRanges = null;
  var manualInterpScatterVisualSyncRaf = 0;
  var manualInterpScatterTrajectorySyncGen = 0;

  var gd = document.getElementById("scatter");
  var trajGlyphOverlayEl = document.getElementById("traj-glyph-overlay");
  var trajScatterColorLegendEl = document.getElementById("traj-scatter-color-legend");
  var trajScatterLegendUi = {
    xNorm: null,
    yNorm: null,
    titleOverride: null,
    discreteLabels: Object.create(null),
    continuousMinLabel: null,
    continuousMaxLabel: null
  };
  var lastTrajScatterLegendColorCol = null;
  var trajScatterLegendInteractionWired = false;
  var trajScatterLegendPendingDrag = null;
  var TRAJ_SCATTER_LEGEND_SCALE_MIN = 0.75;
  var TRAJ_SCATTER_LEGEND_SCALE_MAX = 1.75;
  var TRAJ_SCATTER_LEGEND_SCALE_STEP = 0.1;
  var TRAJ_SCATTER_LEGEND_SCALE_STORAGE = "cryo-traj-scatter-legend-scale";
  var trajScatterLegendScale = 1;
  var overlay = document.getElementById("scatter-rendering-overlay");
  var vsliceRenderingOverlayEl = document.getElementById("vslice-rendering-overlay");
  var trajScatterRenderingEverCompleted = false;
  var trajColorControlsFieldset = document.getElementById("traj-color-controls");
  var trajColorContinuousWrap = document.getElementById("traj-color-continuous-wrap");
  var trajColorLegendPanel = document.getElementById("traj-color-legend-panel");
  var trajColorDiscreteWrap = document.getElementById("traj-color-discrete-wrap");
  var trajPaletteSelect = document.getElementById("traj-palette-select");
  var trajPaletteToggle = document.getElementById("traj-palette-toggle");
  var trajPaletteOptions = document.getElementById("traj-palette-options");
  var legendContextUrl = pageCfg.urls.apiCovariateLegendContext;
  var trajDiscreteColorOverrides = {};
  var lastTrajColorColumn = "";
  var trajColorLegend = null;
  var plotStatusEl = document.getElementById("scatter-plot-status");
  // The trajectory creator keeps the scatter's progress messages out of view (readiness
  // shows elsewhere). Messages that report a failure go to the visible error line.
  var plotStatus = null;
  plotStatusEl.textContent = "";
  plotStatusEl.style.display = "none";
  plotStatus = {
    parentElement: plotStatusEl.parentElement,
    get textContent() { return ""; },
    set textContent(msg) { showTrajError(msg); }
  };

  /**
   * Show ``msg`` in ``#traj-error-status`` when it reports a failure; a later non-empty
   * message that does not (progress, readiness) clears the line. Both
   * :func:`setTrajStatus` and the scatter's status messages come through here.
   * ``failed`` marks the message of a request that failed (its HTTP status, an ``error``
   * field or a rejected promise said so): it is shown whatever its words.
   */
  function showTrajError(msg, failed) {
    var el = document.getElementById("traj-error-status");
    var s = msg == null ? "" : String(msg).trim();
    if (!el || !s) return;
    var isErr = !!failed
      || (typeof window.cryoIsErrorMessage === "function" && window.cryoIsErrorMessage(s));
    el.textContent = isErr ? s : "";
    el.hidden = !isErr;
    // The warning of white frames still shown comes back.
    if (!isErr) refreshChimeraxWarning();
  }
  var trajVolColumn = document.getElementById("traj-vol-column");
  var trajModeDirectRadio = document.getElementById("traj-mode-direct");
  var trajModeManualRadio = document.getElementById("traj-mode-manual");
  var trajModeDirectLabel = document.getElementById("traj-mode-direct-label");
  var trajScatterInterpFieldset = document.getElementById("traj-scatter-interp-fieldset");
  var trajScatterInterpNearestRadio = document.getElementById("traj-scatter-interp-nearest");
  var trajScatterInterpDirectRadio = document.getElementById("traj-scatter-interp-direct");
  var trajScatterInterpDirectLabel = document.getElementById("traj-scatter-interp-direct-label");
  var trajManualInterpStack = document.getElementById("traj-manual-interp-stack");
  var btnTrajManualVolume = document.getElementById("btn-traj-manual-volume");
  var btnTrajManualGraph = document.getElementById("btn-traj-manual-graph");
  var manualSnapNPointsEl = document.getElementById("manual-snap-n-points");
  var manualGraphNPointsEl = document.getElementById("manual-graph-n-points");
  var btnGenerateVolumesEl = document.getElementById("btn-generate-volumes");
  var btnSaveVolumesEl = document.getElementById("btn-save-volumes");
  var pendingCombinedRenderAfterDecode = false;
  /**
   * Frozen ChimeraX batch size for the in-flight Decode+Render click. Matches the
   * Decode/Render button's render debt at arm time so the volume-viewer loading
   * message cannot shrink to just-decoded cache slots (e.g. "Rendering 2" when
   * the button said render 4). Cleared with ``pendingCombinedRenderAfterDecode``.
   */
  var pendingCombinedRenderBatchTotal = 0;

  function armPendingCombinedRenderAfterDecode(renderN) {
    pendingCombinedRenderAfterDecode = true;
    pendingCombinedRenderBatchTotal = Math.max(0, Math.floor(Number(renderN)) || 0);
  }

  function clearPendingCombinedRenderAfterDecode() {
    pendingCombinedRenderAfterDecode = false;
    pendingCombinedRenderBatchTotal = 0;
  }

  /** False until scatter first paint + analyze catalog are ready for numbered Decode/Render labels. */
  var trajDecodeRenderChromeReady = false;
  var btnResetEl = document.getElementById("btn-reset");
  var btnReverseTraj = document.getElementById("btn-reverse-traj");
  var nPointsEl = document.getElementById("n-points");
  /** Why the direct-tab Points menu is disabled: "path" (set by the path code) and/or
   *  "busy" (a path, decode or render in flight, when a change would be dropped). */
  var nPointsDisabledReasons = {};
  /** The menu's value before the change being handled (see the Points change handler). */
  var nPointsValueBeforeChange = null;
  var trajPointsRowEl = document.getElementById("traj-points-row");
  var maxNeighborsEl = document.getElementById("max-neighbors");
  var avgNeighborsEl = document.getElementById("avg-neighbors");
  var trajPointsLabelEl = document.getElementById("traj-points-label");
  var trajZPanel = document.getElementById("traj-z-panel");
  var trajZNums = document.getElementById("traj-z-nums");
  var trajZPre = document.getElementById("traj-z-pre");
  var btnSaveZpathWorkdir = document.getElementById("btn-save-zpath-workdir");
  var btnSaveZpathAs = document.getElementById("btn-save-zpath-as");
  var trajAnchorManualModal = document.getElementById("traj-anchor-manual-modal");
  var btnAnchorManualOpen = document.getElementById("btn-anchor-manual-open");
  var btnAnchorImportPkl = document.getElementById("btn-anchor-import-pkl");
  var btnAnchorRandom = document.getElementById("btn-anchor-random");
  var anchorIndicesManualEl = document.getElementById("anchor-indices-manual");
  var btnAnchorManualLoad = document.getElementById("btn-anchor-manual-load");
  var btnAnchorRemove = document.getElementById("btn-anchor-remove");
  var trajAnchorPathOrderControls = document.getElementById("traj-anchor-path-order-controls");
  var trajAnchorPathPreserveRadio = document.getElementById("traj-anchor-path-preserve");
  var trajAnchorPathHeuristicRadio = document.getElementById("traj-anchor-path-heuristic");
  var trajAnchorPathExactRadio = document.getElementById("traj-anchor-path-exact");
  var anchorPathOrderActive = "preserve";
  var pendingAnchorPathOrder = null;
  var pendingOriginalCatalogIndexReorder = false;
  var trajFileBrowserPanel = document.getElementById("traj-file-browser-panel");
  var fbList = document.getElementById("fb-list");
  var fbPath = document.getElementById("fb-path");
  var fbUp = document.getElementById("fb-up");
  var fbCancel = document.getElementById("fb-cancel");
  var fbSaveRow = document.getElementById("fb-save-row");
  var fbSaveName = document.getElementById("fb-save-name");
  var fbSaveBtn = document.getElementById("fb-save-btn");
  var fbCurrentDir = null;
  var fbMode = "import";
  var btnRecordTrajGif = document.getElementById("btn-record-traj-gif");
  var trajGifRecordModal = document.getElementById("traj-gif-record-modal");
  var trajGifFpsEl = document.getElementById("traj-gif-fps");
  var trajGifFbList = document.getElementById("traj-gif-fb-list");
  var trajGifFbPath = document.getElementById("traj-gif-fb-path");
  var trajGifFbUp = document.getElementById("traj-gif-fb-up");
  var trajGifSaveName = document.getElementById("traj-gif-save-name");
  var trajGifSaveBtn = document.getElementById("traj-gif-save-btn");
  var trajGifIncludeScatterEl = document.getElementById("traj-gif-include-scatter");
  var trajGifIncludeScatterWrap = document.getElementById("traj-gif-include-scatter-wrap");
  var trajGifPreviewImg = document.getElementById("traj-gif-preview-img");
  var trajGifPreviewStatus = document.getElementById("traj-gif-preview-status");
  var trajGifMainVeil = document.getElementById("traj-gif-main-veil");
  var trajGifFbCurrentDir = null;
  var trajGifSaveInFlight = false;
  var trajGifPreviewGen = 0;
  var trajGifPreviewDebounceTimer = 0;
  var trajGifGenerationDepth = 0;
  var lastTrajGifPreviewB64 = null;
  var lastTrajGifPreviewFrames = null;
  var lastTrajGifPreviewKey = "";
  var lastTrajGifPreviewScatterKey = "";
  var TRAJ_GIF_PLOT_IMAGE_SCALE = 3;
  var TRAJ_GIF_PANEL_SCALE = 1.0;
  /** White border around volume content as a fraction of the panel edge. */
  var TRAJ_GIF_VOLUME_PADDING = 0.07;
  var TRAJ_GIF_AXIS_FONT_MULT = 1.6;
  var TRAJ_GIF_BG_RGB = [250, 248, 244];
  var trajGifLockedScatterSize = null;
  var trajGifPlotStackMap = null;
  var trajGifLockedVolumeFrameBounds = null;
  var trajGifLockedVolumeContentScale = null;
  var trajGifScatterCaptureChain = Promise.resolve();
  var trajGifLiveLayoutBaseline = null;
  var lastZPathTxt = null;
  var holdTrajectoryZPanel = false;
  var coordsRequestId = 0;
  var zPanelRequestId = 0;
  var coordsDragTimer = 0;
  var lastTrajectoryVolumeCacheId = "";
  var generatedTrajectoryVolumeCount = 0;
  // When ChimeraX re-render is driven by a *partial decode* cache token, the
  // backend returns dense PNG images for only the newly-decoded subset.
  // We must remember which trajectory slot indices those cached PNGs map to.
  var lastTrajectoryVolumeCacheSlotIndices = null;
  // Per cache id, which volume each entry of that decode's cache is, by id, as the decode
  // ended (the slot numbers above follow the path, and a path change can leave them
  // pointing at other volumes; the waypoint tab gets its cache back after the direct tab
  // decoded), and the slot ids of the path at the start of the decode.
  var decodedCacheVolumes = Object.create(null);
  var decodeStartSlotIds = [];
  // Decodes a particle set took off the path, by cache id, for the set chosen again to
  // take back (parkDecodeOfReplacedSet).
  var parkedSetDecodes = Object.create(null);
  // The order the user typed or imported, kept beside the active list so
  // Original order can restore it after Inexact or Exact replaces that list.
  var typedAnchorOrder = null;

  /**
   * Slot numbers for a cache reply, in the reply's image order.
   * The page's list is the current order (remapped when the path was reordered).
   * The reply's slot_indices are the slots recorded at decode time.
   */
  function cacheReplySlotIndices(j, n) {
    n = Math.floor(Number(n)) || 0;
    if (n < 1) return null;
    var pageSlots = lastTrajectoryVolumeCacheSlotIndices;
    var sameCache = !j || j.volume_cache_id == null || !lastTrajectoryVolumeCacheId
      || String(j.volume_cache_id) === String(lastTrajectoryVolumeCacheId);
    if (sameCache && Array.isArray(pageSlots) && pageSlots.length === n) {
      return pageSlots.map(function(si) { return Math.floor(Number(si)); });
    }
    if (j && Array.isArray(j.slot_indices) && j.slot_indices.length === n) {
      return j.slot_indices.map(function(si) { return Math.floor(Number(si)); });
    }
    return null;
  }
  var manualChimeraxLoadGeneration = 0;
  var manualVolumeLoadGeneration = 0;
  var volumeBackendUserSet = false;
  var manualVolumePrefetchGeneration = 0;
  var manualCatalog = [];
  var manualCatalogById = {};
  var manualMarkersByVolId = {};
  var manualMarkersByPlotRow = {};
  var manualCustomPlotRows = [];
  var manualActiveCustomPlotRows = [];
  /** plot_row → [x,y] for waypoints outside the scatter subsample (Add-random). */
  var plotRowXYOverride = {};
  // Stable Other-cell menu order. Updated only when on-path custom visit order
  // changes — not when Other cells are merely deselected.
  var manualCustomPlotRowsDisplayOrder = [];
  var lastOnPathCustomOrderList = [];
  var manualCustomPlotRowsRegisterPending = false;
  var manualSelectedVolIds = [];
  var manualTrajectoryVolumeIds = [];
  var anchorKmeansVolumeIds = [];
  var lastManualSelectedVolIds = [];
  var lastManualWaypointSession = null;
  // The waypoint tab's rendering heap frames of volumes no file draws, as it was left
  // (when the session kept for the return holds the decode the tab leaves with, or
  // neither holds one).
  var waypointHeapFramesAtLeave = [];
  var manualCatalogLoaded = false;
  var manualCatalogLoading = false;
  var manualDefaultSelectionApplied = false;
  var manualCoordsInFlight = false;
  var manualCoordsFlightGen = 0;
  var trajectoryCoordsInFlight = 0;
  var TRAJECTORY_PATH_BUSY_MESSAGE = "Generating trajectory\u2026";
  var manualBootstrapPending = false;
  var manualBootstrapDone = false;
  var manualPickerDetailExpanded = false;
  var directEndpointVolumeIds = [];
  var directModeSetupPending = false;
  var pendingDirectEndpointSnapshot = null;
  var pendingDirectModeHandoff = null;
  var directTraceUi = new CryoDirectTraceUiState();
  // Alias of the DirectTraceUiState stale map (rebound after replace/clear).
  var trajVolumeStaleAt = {};
  // Pre-snap polyline for nearest mode: invalidate ticks only when a sample
  // actually moved onto a new particle (not when decode XY ≈ particle XY).
  var pendingNearestSnapPreXy = null;

  function clonePathXySnapshot(pathXY) {
    if (!pathXY || pathXY.length < 2) return null;
    var out = [];
    for (var i = 0; i < pathXY.length; i++) {
      var p = pathXY[i];
      if (!p || p.length < 2) {
        out.push(null);
        continue;
      }
      var x = Number(p[0]);
      var y = Number(p[1]);
      out.push(Number.isFinite(x) && Number.isFinite(y) ? [x, y] : null);
    }
    return out.length >= 2 ? out : null;
  }

  function armNearestSnapVolumeReconcile(pathXY) {
    pathXY = pathXY || editableTrajXY || null;
    pendingNearestSnapPreXy = clonePathXySnapshot(pathXY);
  }

  function clearNearestSnapVolumeReconcile() {
    pendingNearestSnapPreXy = null;
  }

  function latentXyPointsMatch(a, b) {
    return CryoTrajectoryVolumeStateUtils.xyMatchesLatent(a, b);
  }

  function bindDirectTraceInvalidationAliases() {
    trajVolumeStaleAt = directTraceUi.staleAt();
  }
  bindDirectTraceInvalidationAliases();

  function ensureDirectTraceUiHooks() {
    directTraceUi.setHooks({
      alignControls: function() {
        return directTraceUi.alignControlsToLivePath({
          editableTrajXY: editableTrajXY,
          controlNPoints: currentNPoints(),
          latentCount: latentTrajectoryPointCount(),
          displayCount: (trajVolDisplay.expectedVolumeCount != null)
            ? trajVolDisplay.expectedVolumeCount
            : 0,
          setControlNPoints: function(n) {
            nPointsEl.value = String(Math.max(2, Math.floor(Number(n)) || 2));
            syncPointsSelectorRange();
          }
        });
      },
      ensureEndpointIds: function() {
        ensureDirectEndpointVolumeIds();
      },
      syncVolumeChrome: function(opts) {
        opts = opts || {};
        if (directTraceHasInvalidatedVolumeSlots()) {
          syncDirectTraceEndpointVolumesInViewer({
            pathN: opts.pathN
          });
        }
        syncManualInterpolatedVolumeCatalogForCount({
          forceExpand: opts.forceExpand !== false,
          pathN: opts.pathN
        });
        if (manualVolumeSelectionActive()) {
          scheduleManualParticleSetPickerRefresh();
        }
      },
      syncTickLabels: function() {
        syncManualVolumeSliderTickLabels();
      },
      updateDebtLabels: function() {
        updateGenerateVolumesButtonLabel();
      },
      syncOverlay: function() {
        redrawTrajectoryOverlay();
        scheduleTrajGlyphOverlaySync();
      },
      syncPendingOverlay: function() {
        syncDirectModeVolumePendingOverlay();
      }
    });
    return directTraceUi;
  }

  /**
   * Shared direct-trace / nearest chrome sync after Trajectory-controls or
   * scatter path mutations (nPoints, insert, mode switch, coords, reverse).
   */
  function syncDirectTraceVolumeChromeAfterPathMutation(opts) {
    opts = opts || {};
    if (!isScatterDirectOrNearestMode()) {
      return false;
    }
    if (hasAnchorIndices()) return false;
    var ui = ensureDirectTraceUiHooks();
    if (ui && typeof ui.afterPathMutation === "function") {
      return ui.afterPathMutation(opts);
    }
    // Fallback without the class module.
    ensureDirectEndpointVolumeIds();
    syncManualInterpolatedVolumeCatalogForCount({ forceExpand: true });
    updateGenerateVolumesButtonLabel();
    return true;
  }

  /**
   * Live path / Trajectory-controls slot count. Stale ChimeraX responses
   * (e.g. PC1×10 finishing after nPoints→4) must not expand past this.
   */
  function liveTrajectoryDisplaySlotCount() {
    var editableN = (editableTrajXY && editableTrajXY.length >= 2)
      ? editableTrajXY.length
      : 0;
    var controlN = 0;
    if (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())) {
      controlN = Math.max(0, Math.floor(Number(currentNPoints())) || 0);
    }
    var latentN = Math.max(0, Math.floor(Number(latentTrajectoryPointCount())) || 0);
    return Math.max(editableN, controlN, latentN);
  }

  /** Cap a candidate slot count to the live path (never expand from stale media). */
  function clampVolumeCountToLivePath(candidate) {
    candidate = Math.max(0, Math.floor(Number(candidate)) || 0);
    var liveN = liveTrajectoryDisplaySlotCount();
    if (liveN >= 2 && candidate > liveN) return liveN;
    if (liveN >= 2 && candidate < 2) return liveN;
    return candidate >= 2 ? candidate : (liveN >= 2 ? liveN : candidate);
  }

  function trajectoryTickIsDetachedFromParticle(index) {
    return directTraceUi.isDetached(index);
  }

  function markTrajectoryTickDetachedFromParticle(index) {
    directTraceUi.markDetached(index);
    bindDirectTraceInvalidationAliases();
    syncManualVolumeSliderTickLabels();
  }

  function clearTrajectoryTickDetachedFromParticle() {
    directTraceUi.clearDetached();
    bindDirectTraceInvalidationAliases();
    syncManualVolumeSliderTickLabels();
  }

  /**
   * After a successful decode/render, clear page-level invalidation so debt
   * labels match the media that was just written (moved direct-trace ticks
   * otherwise stay "Decode N / Render N" forever).
   */
  function clearTrajectoryVolumeInvalidationAtIndices(indices) {
    if (!indices || !indices.length) return;
    var session = activeTrajectorySession();
    var volumes = session && session.volumes ? session.volumes() : null;
    if (volumes) {
      for (var vi = 0; vi < indices.length; vi++) {
        volumes.clearStaleAt(indices[vi]);
      }
    }
    var before = JSON.stringify([
      directTraceUi.staleAt(),
      directTraceUi.detachedAt(),
      directTraceUi.dragInvalidated()
    ]);
    directTraceUi.clearInvalidationAtIndices(indices);
    bindDirectTraceInvalidationAliases();
    var after = JSON.stringify([
      directTraceUi.staleAt(),
      directTraceUi.detachedAt(),
      directTraceUi.dragInvalidated()
    ]);
    if (before !== after) {
      syncManualVolumeSliderTickLabels();
    }
  }

  function clearTrajectoryVolumeInvalidationForPayload(payload, pathN) {
    payload = payload || {};
    pathN = Math.max(0, Math.floor(Number(pathN)) || 0);
    var indices = [];
    var seen = {};
    function addIdx(idx) {
      idx = Math.floor(Number(idx));
      if (!Number.isFinite(idx) || idx < 0) return;
      if (seen[idx]) return;
      seen[idx] = true;
      indices.push(idx);
    }
    var slotIndices = payload.slot_indices || payload.slotIndices || null;
    if (Array.isArray(slotIndices) && slotIndices.length) {
      for (var si = 0; si < slotIndices.length; si++) addIdx(slotIndices[si]);
    }
    if (payload.volumesByIndex) {
      Object.keys(payload.volumesByIndex).forEach(function(key) { addIdx(key); });
    }
    if (payload.imagesByIndex) {
      Object.keys(payload.imagesByIndex).forEach(function(key) { addIdx(key); });
    }
    if (Array.isArray(payload.volumes)) {
      for (var vi = 0; vi < payload.volumes.length; vi++) {
        var vol = payload.volumes[vi];
        if (!vol) continue;
        addIdx(vol.index != null ? vol.index : vi);
      }
    }
    if (Array.isArray(payload.images)) {
      for (var ii = 0; ii < payload.images.length; ii++) {
        if (payload.images[ii]) addIdx(ii);
      }
    }
    if (!indices.length && pathN >= 2) {
      for (var pi = 0; pi < pathN; pi++) addIdx(pi);
    }
    clearTrajectoryVolumeInvalidationAtIndices(indices);
  }

  function reverseDirectTraceInvalidationMaps(n) {
    n = Math.max(0, Math.floor(Number(n)) || 0);
    directTraceUi.reverseInvalidationMaps(n);
    bindDirectTraceInvalidationAliases();
    syncManualVolumeSliderTickLabels();
  }

  function replaceTrajVolumeStaleMap(map) {
    directTraceUi.replaceStaleMap(map || {});
    bindDirectTraceInvalidationAliases();
  }

  function clearDirectTraceDragInvalidation() {
    directTraceUi.clearDragInvalidated();
    bindDirectTraceInvalidationAliases();
  }
  var btnTrajVolPickerExpand = document.getElementById("btn-traj-vol-picker-expand");
  var VTK_TRANSFER_TARGET_D = 128;
  var MANUAL_VOLUME_PREFETCH_CHUNK = Math.max(1, Number(trajPrefetchCpus) || 4);

  /**
   * Adapter mirroring legacy path globals for CryoTrajectoryPath instances.
   * Path methods mutate these fields; existing call sites keep using the vars.
   */
  trajPathStore = {
    get trajectoryMode() { return trajectoryMode; },
    set trajectoryMode(v) { trajectoryMode = v; },
    get anchorIndicesActive() { return anchorIndicesActive; },
    set anchorIndicesActive(v) { anchorIndicesActive = v; },
    get anchorTrajXY() { return anchorTrajXY; },
    set anchorTrajXY(v) { anchorTrajXY = v; },
    get editableTrajXY() { return editableTrajXY; },
    set editableTrajXY(v) { editableTrajXY = v; },
    get trajPlotRows() { return trajPlotRows; },
    set trajPlotRows(v) { trajPlotRows = v; },
    get trajMarkerColors() { return trajMarkerColors; },
    set trajMarkerColors(v) { trajMarkerColors = v; },
    get startXY() { return startXY; },
    set startXY(v) { startXY = v; },
    get endXY() { return endXY; },
    set endXY(v) { endXY = v; },
    get manualInterpTrajectoryCount() { return manualInterpTrajectoryCount; },
    set manualInterpTrajectoryCount(v) { manualInterpTrajectoryCount = v; },
    get manualVolumeSnapActive() { return manualVolumeSnapActive; },
    set manualVolumeSnapActive(v) { manualVolumeSnapActive = v; },
    get manualParticleSnapPathActive() { return manualParticleSnapPathActive; },
    set manualParticleSnapPathActive(v) { manualParticleSnapPathActive = v; },
    get graphTraversalActive() { return graphTraversalActive; },
    set graphTraversalActive(v) { graphTraversalActive = v; },
    get manualSelectedVolIds() { return manualSelectedVolIds; },
    set manualSelectedVolIds(v) { manualSelectedVolIds = v; },
    get manualTrajectoryVolumeIds() { return manualTrajectoryVolumeIds; },
    set manualTrajectoryVolumeIds(v) { manualTrajectoryVolumeIds = v; },
    get anchorKmeansVolumeIds() { return anchorKmeansVolumeIds; },
    set anchorKmeansVolumeIds(v) { anchorKmeansVolumeIds = v; },
    get directEndpointVolumeIds() { return directEndpointVolumeIds; },
    set directEndpointVolumeIds(v) { directEndpointVolumeIds = v; },
    get manualMarkersByVolId() { return manualMarkersByVolId; },
    get manualCustomPlotRows() { return manualCustomPlotRows; },
    set manualCustomPlotRows(v) { manualCustomPlotRows = v; },
    get manualActiveCustomPlotRows() { return manualActiveCustomPlotRows; },
    set manualActiveCustomPlotRows(v) { manualActiveCustomPlotRows = v; },
    get currentPath() { return currentPath; },
    set currentPath(v) { currentPath = v; }
  };

  function trajectoryPathHooks() {
    return {
      rowXYForPlotRow: function(row) {
        return scatterXYForPlotRow(row);
      },
      trajXYFromPlotRows: function(rows) {
        return trajXYFromPlotRows(rows);
      },
      pathXYForOrderedRows: function(rows) {
        return manualPathXYForOrderedAnchorRows(rows);
      },
      registerCustomPlotRows: function(rows, activate) {
        return registerManualCustomPlotRows(rows, activate);
      },
      nearestPlotRowForXY: function(x, y) {
        return nearestPlotRowForXY(Number(x), Number(y));
      },
      plotRowsForPathXY: function(xy) {
        var anchors = anchorIndicesActive && anchorIndicesActive.length >= 2
          ? anchorIndicesActive.slice()
          : [];
        return plotRowsForDensifiedPathXY(xy, anchors, 0);
      }
    };
  }

  function ensureCurrentTrajectoryPath() {
    return CryoTrajectoryPath.ensureCurrentPath(trajPathStore, trajectoryPathHooks());
  }

  function activeTrajectoryPath() {
    return ensureCurrentTrajectoryPath();
  }

  // Instantiate the initial WaypointPath (default trajectoryMode === "manual").
  ensureCurrentTrajectoryPath();

  var trajSession = null;

  function volumeState() {
    var session = trajSession || (ensureTrajectorySession());
    return session && session.volumes ? session.volumes() : null;
  }

  function volumeSnapshot() {
    var vs = volumeState();
    return vs ? vs.snapshot() : null;
  }

  function volumePayload() {
    var vs = volumeState();
    return vs ? vs.toPayload() : null;
  }

  function volumeDisplayIds() {
    var snap = volumeSnapshot();
    return snap && snap.ids ? snap.ids.slice() : [];
  }

  function volumeSlots() {
    var snap = volumeSnapshot();
    return snap && snap.volumes ? snap.volumes.slice() : [];
  }

  function volumeImages() {
    var snap = volumeSnapshot();
    return snap && snap.images ? snap.images.slice() : [];
  }

  function volumeExpectedCount() {
    var p = volumePayload();
    if (!p) return 0;
    return p.expectedVolumeCount != null
      ? p.expectedVolumeCount
      : (p.expected_volume_count != null ? p.expected_volume_count : 0);
  }

  function volumesDisplayReady() {
    var snap = volumeSnapshot();
    if (!snap) return false;
    if (snap.ready) return true;
    var vs = volumeState();
    if (vs && vs.decodedCount() > 0) return true;
    if (vs && vs.renderedCount() > 0) return true;
    return volumeSlots().some(function(v) { return !!(v && v.volume_b64); })
      || volumeImages().some(function(img) {
        if (!img) return false;
        return !!normalizeChimeraxImageB64(img);
      });
  }

  function trajectoryVolumesGeneratedOnPage() {
    return hasGeneratedTrajectoryVolumes();
  }

  function normalizeVolumePayloadFields(payload) {
    payload = payload || {};
    var vols = (payload.volumes || payload.slots || []).slice();
    var ids = (payload.ids || []).slice();
    var imgs = (payload.images || []).slice();
    var expectedN = Math.max(
      payload.expectedVolumeCount || 0,
      vols.length,
      ids.length,
      imgs.length
    );
    if (expectedN < 2 && vols.length) expectedN = vols.length;
    while (ids.length < expectedN) ids.push(null);
    if (ids.length > expectedN) ids = ids.slice(0, expectedN);
    while (vols.length < expectedN) vols.push(null);
    if (vols.length > expectedN) vols = vols.slice(0, expectedN);
    while (imgs.length < expectedN) imgs.push(null);
    if (imgs.length > expectedN) imgs = imgs.slice(0, expectedN);
    return {
      volumes: vols,
      ids: ids,
      images: imgs,
      expectedVolumeCount: expectedN
    };
  }

  function assignLastVolumePayloadFromSession(payload) {
    if (!payload) return;
    var prevImages = lastVolumePayload && lastVolumePayload.images;
    var imagesOmitted = !Object.prototype.hasOwnProperty.call(payload, "images");
    lastVolumePayload = Object.assign(lastVolumePayload || {}, payload);
    if (imagesOmitted && prevImages && prevImages.length) {
      lastVolumePayload.images = prevImages;
    }
  }

  var _syncVolumeCacheDepth = 0;

  function syncVolumeCacheFromSession(snap, opts) {
    opts = opts || {};
    if (!snap) return;
    if (_syncVolumeCacheDepth > 0) return;
    _syncVolumeCacheDepth++;
    try {
    replaceTrajVolumeStaleMap(snap.stale || {});
    if (opts.skipLastPayload) return;
    var payload = null;
    var vs = volumeState();
    if (vs) {
      payload = vs.toPayload();
    } else {
      payload = {
        volumes: (snap.volumes || []).slice(),
        slots: (snap.volumes || []).slice(),
        ids: (snap.ids || []).slice(),
        images: (snap.images || []).slice(),
        expectedVolumeCount: Math.max(
          (snap.ids || []).length,
          (snap.volumes || []).length,
          (snap.images || []).length
        )
      };
    }
    if (snap.generated) {
      lastTrajectoryVolumeCacheId = String(snap.cacheId || lastTrajectoryVolumeCacheId || "");
      if (Array.isArray(snap.subsetSlotIndices) && snap.subsetSlotIndices.length) {
        lastTrajectoryVolumeCacheSlotIndices = snap.subsetSlotIndices.slice();
      }
      generatedTrajectoryVolumeCount = Math.max(
        generatedTrajectoryVolumeCount,
        volumeSlots().filter(function(v) {
          return v && (v.volume_b64 || v.decoded === true);
        }).length
      );
      assignLastVolumePayloadFromSession(payload);
    } else if (!hasGeneratedTrajectoryVolumes()) {
      assignLastVolumePayloadFromSession(payload);
    }
    } finally {
      _syncVolumeCacheDepth--;
    }
  }

  function clearVolumeState(opts) {
    opts = opts || {};
    var vs = volumeState();
    if (vs && !opts.keepGeneratedPayload) {
      vs.clear();
      syncVolumeCacheFromSession(vs.snapshot());
    }
    if (!opts.keepGeneratedPayload) {
      lastVolumePayload = null;
    }
  }

  function commitVolumePayload(payload, opts) {
    opts = opts || {};
    if (opts.clear) {
      clearVolumeState(opts);
      return;
    }
    if (!payload) return;
    var norm = normalizeVolumePayloadFields(payload);
    var vs = volumeState();
    if (!vs) return;
    var prev = vs.snapshot();
    var loadSnap = {
      ids: norm.ids,
      volumes: norm.volumes,
      images: norm.images,
      stale: opts.clearStale ? {} : Object.assign({}, prev.stale || {}, trajVolumeStaleAt),
      generated: opts.generated != null ? !!opts.generated : !!prev.generated,
      cacheId: opts.cacheId != null ? String(opts.cacheId || "") : String(prev.cacheId || ""),
      subsetSlotIndices: opts.subsetSlotIndices != null
        ? opts.subsetSlotIndices
        : prev.subsetSlotIndices,
      layout: opts.layout || prev.layout || sessionVolumePathLayout(norm.expectedVolumeCount),
      ready: opts.ready
    };
    vs.loadSnapshot(loadSnap);
    if (opts.generated != null) {
      vs.setGenerated(!!opts.generated, loadSnap.cacheId);
    }
    if (opts.subsetSlotIndices) {
      vs.setSubsetSlotIndices(opts.subsetSlotIndices);
    }
    syncVolumeCacheFromSession(vs.snapshot(), opts);
    if (opts.clearStale) {
      replaceTrajVolumeStaleMap({});
    }
  }

  function patchVolumePayload(patch, opts) {
    opts = opts || {};
    patch = patch || {};
    var cur = volumePayload() || {};
    commitVolumePayload({
      volumes: patch.volumes != null
        ? patch.volumes
        : (patch.slots != null ? patch.slots : (cur.volumes || cur.slots || [])),
      ids: patch.ids != null ? patch.ids : (cur.ids || []),
      images: patch.images != null ? patch.images : (cur.images || []),
      expectedVolumeCount: patch.expectedVolumeCount != null
        ? patch.expectedVolumeCount
        : (cur.expectedVolumeCount || 0)
    }, opts);
  }

  function hydrateVolumeStateFromPage() {
    if (!trajSession) return;
    var vols = volumeSlots();
    var imgs = volumeImages();
    var ids = volumeDisplayIds();
    if (lastVolumePayload) {
      if ((!vols.length || !vols.some(Boolean)) && lastVolumePayload.volumes && lastVolumePayload.volumes.length) {
        vols = lastVolumePayload.volumes.slice();
      }
      if ((!imgs.length || !imgs.some(Boolean)) && lastVolumePayload.images && lastVolumePayload.images.length) {
        imgs = lastVolumePayload.images.slice();
      }
      if ((!ids.length || !ids.some(Boolean)) && lastVolumePayload.ids && lastVolumePayload.ids.length) {
        ids = lastVolumePayload.ids.slice();
      }
    }
    if (trajectoryVolumesGeneratedOnPage() && lastVolumePayload) {
      if (lastVolumePayload.volumes && lastVolumePayload.volumes.length) {
        vols = lastVolumePayload.volumes.slice();
      }
      if (lastVolumePayload.images && lastVolumePayload.images.length) {
        imgs = lastVolumePayload.images.slice();
      }
      if (lastVolumePayload.ids && lastVolumePayload.ids.length) {
        ids = lastVolumePayload.ids.slice();
      }
    }
    var pathN = latentTrajectoryPointCount();
    var authoritativeLen = Math.max(ids.length, vols.length, imgs.length);
    if (pathN >= 2) authoritativeLen = Math.min(authoritativeLen || pathN, pathN);
    // Prefer live viewer arrays only when they match the current path length.
    // A longer post-deselection display (e.g. 20 frames after Other → 10 path)
    // must never overwrite the spliced payload — that breaks id ↔ image pairing.
    if (Array.isArray(trajVolDisplay.volumes)
        && trajVolDisplay.volumes.length >= 2
        && trajVolDisplay.volumes.length === authoritativeLen) {
      var displayVols = trajVolDisplay.volumes.slice();
      var mergedVols = displayVols.slice();
      for (var vi = 0; vi < mergedVols.length; vi++) {
        if (mergedVols[vi] && mergedVols[vi].volume_b64) continue;
        if (vi < vols.length && vols[vi]) mergedVols[vi] = vols[vi];
      }
      vols = mergedVols;
    }
    if (Array.isArray(trajVolDisplay.chimeraxImages)
        && trajVolDisplay.chimeraxImages.length === authoritativeLen
        && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages)
          >= countNonemptyChimeraxSlots(imgs)) {
      imgs = trajVolDisplay.chimeraxImages.slice();
    } else if ((!imgs.length || !imgs.some(Boolean))
        && Array.isArray(trajVolDisplay.chimeraxImages)
        && trajVolDisplay.chimeraxImages.length === authoritativeLen) {
      imgs = trajVolDisplay.chimeraxImages.slice();
    }
    // Prefer stable path slot ids over sparse / null placeholders.
    var pathIds = slotIdsForActivePath();
    var idsNeedRematch = pathIds.length >= 2 && (
      ids.length !== pathIds.length
      || ids.some(function(id, i) {
        return String(id || "") !== String(pathIds[i] || "");
      })
    );
    if (idsNeedRematch) {
      // Rematch existing media onto path ids by identity before replacing the
      // id list — never pair selection-order ids with visit-order images.
      if (ids.length >= 2 && (vols.some(Boolean) || imgs.some(Boolean))) {
        var byIdVol = {};
        var byIdImg = {};
        for (var oi = 0; oi < ids.length; oi++) {
          if (!ids[oi]) continue;
          var key = String(ids[oi]);
          if (vols[oi] && !byIdVol[key]) byIdVol[key] = vols[oi];
          if (imgs[oi] && !byIdImg[key]) byIdImg[key] = imgs[oi];
        }
        vols = pathIds.map(function(id) {
          return id && byIdVol[String(id)] ? byIdVol[String(id)] : null;
        });
        imgs = pathIds.map(function(id) {
          return id && byIdImg[String(id)] ? byIdImg[String(id)] : null;
        });
      }
      ids = pathIds.slice();
    }
    while (ids.length < vols.length) ids.push(pathIds[ids.length] || ("path:" + ids.length));
    while (imgs.length < vols.length) imgs.push(null);
    while (vols.length < ids.length) vols.push(null);
    while (imgs.length < ids.length) imgs.push(null);
    trajSession.loadVolumeSnapshot({
      ids: ids.slice(0, Math.max(ids.length, vols.length, imgs.length)),
      volumes: vols,
      images: imgs,
      stale: Object.assign({}, trajVolumeStaleAt),
      generated: trajectoryVolumesGeneratedOnPage(),
      cacheId: lastTrajectoryVolumeCacheId || "",
      subsetSlotIndices: Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        ? lastTrajectoryVolumeCacheSlotIndices.slice()
        : null,
      layout: sessionVolumePathLayout(ids.length),
      ready: volumesDisplayReady()
        || vols.some(function(v) { return v && (v.volume_b64 || v.decoded === true); })
        || imgs.some(function(img) { return !!img; })
    });
  }

  /**
   * Push a Session-dispatched mutation's already-aligned volume state
   * straight to the viewer (Reverse / visit-order / rebuild-from-selection).
   * These mutations align VolumeState themselves via their own
   * ``syncVolumesToPath()`` call before ``afterMutation`` runs — recomputing
   * an independent id list here and realigning a second time only adds a
   * chance for that recomputation to disagree with what the mutation already
   * (correctly) applied, up to and including wiping active/inactive decode +
   * render readiness. Session is the sole source of truth post-mutation.
   */
  function syncVolumeDisplayFromMutatedSession() {
    var session = ensureTrajectorySession();
    if (!session || !session.volumes()) return;
    session.syncVolumeCache();
    var snap = session.volumes().snapshot();
    var n = Math.max(
      snap.ids.length,
      (snap.volumes && snap.volumes.length) || 0,
      (snap.images && snap.images.length) || 0
    );
    // Do not rewrite lastTrajectoryVolumeCacheSlotIndices by index — readiness
    // is id-keyed; index remapping invents false Decode/Render debt.
    var payload = session.volumes().toPayload();
    if (snap.generated || hasGeneratedTrajectoryVolumes()) {
      assignLastVolumePayloadFromSession(Object.assign({}, lastVolumePayload || {}, payload, {
        volume_cache_id: lastTrajectoryVolumeCacheId || payload.volume_cache_id,
        expected_volume_count: n
      }));
    }
    var backend = currentVolumeRenderBackend();
    trajVolDisplay.loadPayload({
      volumes: (snap.volumes || []).slice(),
      images: (snap.images || []).slice(),
      expectedVolumeCount: n
    }, { deferRender: true });
    trajVolDisplay.setBackend(backend);
    trajVolDisplay._syncVolumeNavChrome();
    updateGenerateVolumesButtonLabel();
    syncManualVolumeSliderTickLabels();
  }

  function slotIdsForActivePath(pathN) {
    // Direct-trace: densified endpoint catalog ids (never leftover waypoint
    // selection ids — those falsely inflate Session to a dense PC path).
    var explicitN = Math.max(0, Math.floor(Number(pathN)) || 0);
    var scatterDirect = isScatterDirectOrNearestMode()
      && !(hasAnchorIndices());
    var path = activeTrajectoryPath();
    var pathSaysDirect = !!(path && typeof path.isDirectTraceMode === "function"
      && path.isDirectTraceMode()
      && !(hasAnchorIndices()));
    if (scatterDirect || pathSaysDirect) {
      var directN = explicitN;
      if (directN < 2 && editableTrajXY && editableTrajXY.length >= 2) {
        directN = editableTrajXY.length;
      }
      if (directN < 2) {
        directN = Math.max(0, Math.floor(Number(currentNPoints())) || 0);
      }
      if (directN < 2) {
        directN = latentTrajectoryPointCount();
      }
      if (directN < 2) directN = currentVolumeCount() || 2;
      if (path && typeof path.getVolumeSlotIds === "function") {
        var directIds = path.getVolumeSlotIds(directN);
        if (directIds && directIds.length === directN) return directIds;
      }
      if (directEndpointVolumeIds && directEndpointVolumeIds.length >= 2) {
        return buildDirectEndpointSparseArray(
          directEndpointVolumeIds[0],
          directEndpointVolumeIds[1],
          directN
        );
      }
      return [];
    }
    return manualVolumeDisplayIdsForCurrentPath();
  }

  function manualPathRowsForCurrentVolumeSlots() {
    var rows = null;
    if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
      rows = anchorIndicesActive;
    } else if (trajPlotRows && trajPlotRows.length >= 2) {
      rows = trajPlotRows;
    }
    if (!rows || rows.length < 2) return [];
    return rows.map(function(row) {
      return Number(row);
    }).filter(function(row) {
      return isFinite(row);
    });
  }

  function buildTrajectoryPathSamplesForSession(layout, pathXY) {
    layout = layout || {};
    var n = Math.max(0, Math.floor(Number(layout.pathN)) || 0);
    pathXY = (pathXY && pathXY.length) ? pathXY : [];
    if (n < 2 && pathXY.length >= 2) n = pathXY.length;
    if (n < 2) return [];
    var ids = [];
    if (layout.ids && layout.ids.length === n) {
      ids = layout.ids.slice();
    } else {
      ids = slotIdsForActivePath() || [];
    }
    if (ids.length !== n) {
      ids = new Array(n);
      for (var ii = 0; ii < n; ii++) ids[ii] = null;
      if (layout.compactIds && layout.compactIds.length >= 2) {
        var slots = manualAnchorSlotsOnInterpolatedPath(layout.compactIds.length, layout.nInterp || 0);
        if (slots.length < layout.compactIds.length && layout.compactIds.length === 2) {
          slots = [0, n - 1];
        }
        for (var ci = 0; ci < layout.compactIds.length && ci < slots.length; ci++) {
          var slot = Math.floor(Number(slots[ci]));
          if (Number.isFinite(slot) && slot >= 0 && slot < n) {
            ids[slot] = layout.compactIds[ci];
          }
        }
      }
    }
    var rows = (trajPlotRows && trajPlotRows.length === n)
      ? trajPlotRows.slice()
      : [];
    var samples = [];
    for (var i = 0; i < n; i++) {
      var row = rows.length === n ? Number(rows[i]) : null;
      if (!Number.isFinite(row)) row = null;
      var membership = ids[i] != null && String(ids[i]) !== "" ? String(ids[i]) : null;
      if (!membership && row != null) {
        membership = manualVolumeSlotIdForPlotRow(row);
      }
      samples.push({
        xy: i < pathXY.length ? pathXY[i] : null,
        plot_row: row,
        membership: membership
      });
    }
    return samples;
  }

  /**
   * First/last catalog volume ids along the live choose-waypoints path (visit
   * order). Uses path rows / Session ids directly — never selection-order fallbacks.
   */
  function manualPathEndpointVolumeIds() {
    if (!isManualTraversalMode()) return [];
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes()) {
      var vs = session.volumes();
      var n = vs.slotCount();
      if (n >= 2 && typeof vs.ids === "function") {
        var sessIds = vs.ids();
        if (sessIds.length >= n && sessIds[0] != null && sessIds[n - 1] != null) {
          return [String(sessIds[0]), String(sessIds[n - 1])];
        }
      }
    }
    var rows = manualPathRowsForCurrentVolumeSlots();
    if (rows.length >= 2) {
      var volsByRow = {};
      (manualSelectedVolIds || []).forEach(function(id) {
        var marker = manualMarkersByVolId[id];
        if (!marker || marker.plot_row == null) return;
        var pr = Number(marker.plot_row);
        if (!isFinite(pr)) return;
        if (!volsByRow[pr]) volsByRow[pr] = [];
        volsByRow[pr].push(String(id));
      });
      var firstRow = rows[0];
      var lastRow = rows[rows.length - 1];
      var firstId = null;
      var lastId = null;
      var firstList = volsByRow[firstRow];
      var lastList = volsByRow[lastRow];
      if (firstList && firstList.length) firstId = firstList[0];
      if (lastList && lastList.length) lastId = lastList[lastList.length - 1];
      if (!firstId) {
        firstId = manualVolumeSlotIdForPlotRow(firstRow);
      }
      if (!lastId) {
        lastId = manualVolumeSlotIdForPlotRow(lastRow);
      }
      if (firstId && lastId) return [String(firstId), String(lastId)];
    }
    if (volumeDisplayIds() && volumeDisplayIds().length >= 2) {
      var d0 = volumeDisplayIds()[0];
      var dL = volumeDisplayIds()[volumeDisplayIds().length - 1];
      if (d0 != null && d0 !== "" && dL != null && dL !== "") {
        return [String(d0), String(dL)];
      }
    }
    return [];
  }

  /** Default PC1 endpoint pair at page load (sample_index first / last). */
  function manualDefaultPathEndpointVolumeIds() {
    var defaults = pc1EndpointVolumeIdPair();
    if (defaults.length >= 2) return defaults.slice();
    if (manualSelectedVolIds && manualSelectedVolIds.length >= 2) {
      return [
        String(manualSelectedVolIds[0]),
        String(manualSelectedVolIds[manualSelectedVolIds.length - 1])
      ];
    }
    return [];
  }

  /**
   * True when live path endpoints differ from the default PC1 vol 1 / vol 10
   * pair (reverse, visit-order, waypoint edits). Endpoint catalog stickiness
   * applies only on choose-waypoints → direct-trace handoff, not here.
   */
  function manualPathEndpointsDisplacedFromDefaults() {
    if (!isManualTraversalMode() || hasGeneratedTrajectoryVolumes()) return false;
    if (manualVolumeSnapActive || manualParticleSnapPathActive || graphTraversalActive) {
      return false;
    }
    if (manualWaypointDecodePathActive()) {
      return false;
    }
    if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.length > 0) {
      return false;
    }
    var endpoints = manualPathEndpointVolumeIds();
    if (endpoints.length < 2) return false;
    // PC1 / PC2 / kmeans switches change endpoint ids by design — not scatter
    // displacement. While path ends match the active catalog selection, keep
    // compact catalog mode (Decode/Render must stay enabled after PC1→PC2).
    if (manualSelectedVolIds.length >= 2) {
      var selectionEnds = [
        String(manualSelectedVolIds[0]),
        String(manualSelectedVolIds[manualSelectedVolIds.length - 1])
      ];
      if (endpoints[0] === selectionEnds[0] && endpoints[1] === selectionEnds[1]) {
        return false;
      }
    }
    var defaults = manualDefaultPathEndpointVolumeIds();
    if (defaults.length < 2) return false;
    return endpoints[0] !== defaults[0] || endpoints[1] !== defaults[1];
  }

  /**
   * Pure catalog particle-set path (PC1×10 / PC2×10 / kmeans): no Other
   * waypoints, densify, or Generate. Does not consult PC1 default endpoints.
   */
  function manualCompactCatalogSelectionActive() {
    if (!isManualTraversalMode() || hasGeneratedTrajectoryVolumes()) return false;
    if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.length > 0) {
      return false;
    }
    if (manualVolumeSnapActive || manualParticleSnapPathActive || graphTraversalActive) {
      return false;
    }
    if (manualInterpolationArmed()
        || (manualInterpolatedCatalogActive())
        || (manualTrajectoryHasInteriorSamples())) {
      return false;
    }
    if (!manualSelectedVolIds || manualSelectedVolIds.length < 2) return false;
    var pathN = latentTrajectoryPointCount();
    if (pathN > manualSelectedVolIds.length) return false;
    return true;
  }

  /**
   * Compact catalog slider (e.g. default PC1 × 10) before Other / random
   * waypoints or densify expand the path. Mixed visit-ordered paths must use
   * one slot per waypoint — never invent densify interiors from catalog count.
   */
  function manualCompactCatalogVolumePathActive() {
    if (!manualCompactCatalogSelectionActive()) return false;
    if (manualPathEndpointsDisplacedFromDefaults()) return false;
    return true;
  }

  /**
   * Manual paths that need trajectory decode (Other / random waypoints and/or
   * densified interiors), not only analyze-catalog volume loads.
   */
  function manualWaypointDecodePathActive() {
    if (directTraceMixedWaypointPathActive()) {
      return true;
    }
    if (!isManualTraversalMode()) return false;
    if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.length > 0) {
      return true;
    }
    if (manualInterpolatedCatalogActive()) {
      return true;
    }
    if (manualInterpolationArmed()
        || (manualTrajectoryHasInteriorSamples())) {
      return true;
    }
    return !!(graphTraversalActive && hasAnchorIndices());
  }

  function sessionVolumePathLayout(pathN) {
    var explicitPathN = Math.max(0, Math.floor(Number(pathN)) || 0);
    pathN = explicitPathN;
    var livePathN = latentTrajectoryPointCount();
    // Explicit pathN (Trajectory-controls) is authoritative for shrink. Only
    // raise to livePathN when the caller did not request a concrete length.
    if (explicitPathN >= 2) {
      pathN = explicitPathN;
    } else if (livePathN >= 2) {
      pathN = livePathN;
    }
    if (pathN < 2) {
      var expected = manualInterpolatedCatalogExpectedCount();
      if (expected >= 2) pathN = expected;
    }

    var pathIds = slotIdsForActivePath(pathN);
    var explicitDensifyArmed = !!(manualVolumeSnapActive || manualParticleSnapPathActive
      || graphTraversalActive
      || (manualInterpolationArmed()));
    var directTraceDensify = !!(isScatterDirectOrNearestMode()
      && !(hasAnchorIndices())
      && directEndpointVolumeIds && directEndpointVolumeIds.length >= 2);
    // Sparse densified layouts (null interiors) must not take the dense-path
    // early return — that treats nulls as anchors and breaks Decode debt.
    var pathIdsFullyPopulated = !!(pathIds && pathIds.length >= 2
      && pathIds.every(function(id) { return id != null && String(id) !== ""; }));
    // Undensified path with Other / random waypoints (or any path longer than
    // the catalog selection): one volume slot per waypoint id.
    // Never take this when Trajectory-controls supplied an explicit pathN
    // (4→12 densify must keep pathN=12). Never take leftover PC1×10 selection
    // ids as the direct-trace path (that yields Decode 6 then Decode 2 and
    // labels an interior tick "PC1 vol10").
    if (!explicitDensifyArmed && !directTraceDensify
        && explicitPathN < 2
        && pathIdsFullyPopulated
        && !manualCompactCatalogVolumePathActive()) {
      return {
        pathN: pathIds.length,
        nAnchors: pathIds.length,
        nInterp: 0,
        ids: pathIds.slice(),
        compactIds: pathIds.slice()
      };
    }

    var compactIds = [];
    if (directTraceDensify) {
      compactIds = directEndpointVolumeIds.map(String);
    } else if (isManualTraversalMode()
        && manualSelectedVolIds && manualSelectedVolIds.length >= 2) {
      compactIds = manualSelectedVolIds.map(String);
    } else if (directEndpointVolumeIds && directEndpointVolumeIds.length >= 2
        && isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())) {
      compactIds = directEndpointVolumeIds.map(String);
    }
    var nAnchors = compactIds.length;
    if (pathN < 2 && nAnchors >= 2) pathN = nAnchors;
    var nInterp = 0;
    if (isManualTraversalMode()
        && (manualVolumeSnapActive || manualParticleSnapPathActive
          || (manualInterpolatedCatalogActive()))) {
      nInterp = readManualSnapNPoints();
    } else if (!(isManualTraversalMode())
        && pathN > nAnchors && nAnchors >= 2) {
      nInterp = Math.max(0, Math.round((pathN - 1) / (nAnchors - 1)) - 1);
    }
    var layoutOut = {
      pathN: pathN,
      nAnchors: nAnchors,
      nInterp: nInterp,
      compactIds: compactIds
    };
    // Direct-trace densify: expose sparse endpoint ids so rematch / labels never
    // inherit a leftover dense PC1 selection.
    if (directTraceDensify && compactIds.length === 2 && pathN >= 2) {
      layoutOut.ids = buildDirectEndpointSparseArray(compactIds[0], compactIds[1], pathN);
    }
    return layoutOut;
  }

  function compactCatalogMediaForSession(pathN) {
    var layout = sessionVolumePathLayout(pathN);
    var vols = [];
    var imgs = [];
    if (volumePayload()) {
      vols = (volumeSlots() || []).slice();
      imgs = (volumeImages() || []).slice();
    }
    if ((!vols.length || !vols.some(function(v) { return !!v; }))
        && Array.isArray(trajVolDisplay.volumes)) {
      vols = trajVolDisplay.volumes.slice();
    }
    if (Array.isArray(trajVolDisplay.chimeraxImages)
        && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages)
          >= countNonemptyChimeraxSlots(imgs)) {
      imgs = trajVolDisplay.chimeraxImages.slice();
    }
    // Direct-trace: two endpoints must be first/last path media. Never treat a
    // dense rendered PC1 array as a packed prefix of length 2 (that seeds the
    // second frame onto the path end).
    if (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())
        && layout.nAnchors === 2) {
      return {
        ids: layout.compactIds.slice(),
        volumes: [
          firstReadyVolumeInArray(vols),
          lastReadyVolumeInArray(vols)
        ],
        images: [
          firstReadyVolumeInArray(imgs),
          lastReadyVolumeInArray(imgs)
        ],
        layout: layout
      };
    }
    if (layout.nAnchors >= 2) {
      var compact = compactManualAnchorVolumesAndImages(
        vols,
        imgs,
        layout.nAnchors,
        layout.nInterp,
        layout.pathN
      );
      vols = compact.volumes || [];
      imgs = compact.images || [];
    }
    return {
      ids: layout.compactIds.slice(),
      volumes: vols,
      images: imgs,
      layout: layout
    };
  }

  /**
   * Choose-waypoints densify and direct-trace endpoints share the same Session
   * seed: compact catalog ids placed on densified path ticks (anchors / ends).
   */
  function maySeedCatalogVolumesOntoPath() {
    if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.length) return false;
    if (isManualTraversalMode()
        && manualInterpolatedCatalogActive()) {
      return true;
    }
    // Direct-trace: two endpoint catalog ids densified onto the path.
    if (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())
        && directEndpointVolumeIds && directEndpointVolumeIds.length >= 2) {
      return true;
    }
    return false;
  }

  /**
   * When Session has catalog slot ids but no VTK blob yet, mark those slots
   * decoded so VolumeState debt matches trajectorySlotCatalogVtkAvailable
   * (endpoints / anchors do not inflate Decode N).
   */
  function markCatalogAvailableSlotsDecodedInSession() {
    var session = ensureTrajectorySession();
    var volumes = session && session.volumes && session.volumes();
    if (!volumes || typeof volumes.ids !== "function") return false;
    var ids = volumes.ids() || [];
    if (ids.length < 2) return false;
    var changed = false;
    for (var i = 0; i < ids.length; i++) {
      if (!ids[i]) continue;
      // Direct-trace interiors must never receive catalog decoded:true markers —
      // that creates Render-only debt without ChimeraX media.
      if (directTraceInteriorSlotIndex(i)) {
        continue;
      }
      // Freely moved / stale endpoints still owe Decode+Render at the new XY.
      if (trajectorySlotVolumeInvalidated(i)) {
        continue;
      }
      if (trajectoryTickIsDetachedFromParticle(i)
          && isScatterDirectOrNearestMode()
          && !(hasAnchorIndices())) {
        continue;
      }
      if (volumes.isDecoded(i)) continue;
      var volId = String(ids[i]);
      if (!(manualCatalogById && manualCatalogById[volId])) continue;
      if (!catalogVolumeFileAvailable(volId)) continue;
      var blob = null;
      if (volumeSlots() && i < volumeSlots().length && volumeSlots()[i]
          && volumeSlots()[i].volume_b64) {
        blob = volumeSlots()[i];
      } else if (volumePayload()) {
        var slots = volumeSlots() || [];
        if (i < slots.length && slots[i] && slots[i].volume_b64) blob = slots[i];
      }
      volumes.setDecoded(i, blob || { decoded: true, catalog_id: volId, index: i });
      changed = true;
    }
    if (changed) {
      session.syncVolumeCache();
    }
    return changed;
  }

  function syncSessionVolumesToPath(opts) {
    opts = opts || {};
    var session = ensureTrajectorySession();
    if (!session || !session.volumes()) return null;
    var layout = sessionVolumePathLayout(opts.pathN);
    var pathXY = opts.pathXY;
    if ((!pathXY || pathXY.length < 2) && editableTrajXY && editableTrajXY.length >= 2) {
      pathXY = editableTrajXY;
    }
    if ((!pathXY || pathXY.length < 2) && anchorTrajXY && anchorTrajXY.length >= 2) {
      pathXY = anchorTrajXY;
    }
    if (opts.ids && opts.ids.length >= 2) {
      layout.ids = opts.ids.map(function(id) {
        return id != null && String(id) !== "" ? String(id) : null;
      });
      layout.pathN = Math.max(layout.pathN || 0, layout.ids.length);
      if (!layout.compactIds || layout.compactIds.length < 2) {
        var first = null;
        var last = null;
        for (var idI = 0; idI < layout.ids.length; idI++) {
          if (!layout.ids[idI]) continue;
          if (first == null) first = layout.ids[idI];
          last = layout.ids[idI];
        }
        if (first && last) layout.compactIds = [first, last];
      }
    }
    if (pathXY && pathXY.length >= 2) {
      layout.pathXY = pathXY;
      layout.pathSamples = buildTrajectoryPathSamplesForSession(layout, pathXY);
      // Remap by geometry when path length changes (densify / shrink). Same-length
      // mutations (reverse) already permute slots in lockstep — forcing remap
      // here can re-pair interiors incorrectly if path_t is briefly stale.
      var curSlots = session.volumes().slotCount();
      var lengthChanged = curSlots >= 2 && layout.pathN >= 2 && curSlots !== layout.pathN;
      if (opts.remapByPathXy === true) {
        layout.remapByPathXy = true;
      } else if (opts.remapByPathXy === false) {
        layout.remapByPathXy = false;
      } else {
        layout.remapByPathXy = lengthChanged;
      }
    }
    session.syncVolumesToPath(Object.assign({}, layout, {
      pathN: layout.pathN,
      pathXY: pathXY,
      pathSamples: layout.pathSamples,
      remapByPathXy: layout.remapByPathXy,
      rematchPath: !!opts.rematchPath
    }));
    // Densify/shrink rematches media by XY; keep detached/stale flags on the
    // new indices so endpoint traj-vol labels survive Trajectory-controls growth.
    if (layout && layout.remapByPathXy
        && session.volumes() && typeof session.volumes().lastRematchMap === "function") {
      var rematchMap = session.volumes().lastRematchMap();
      if (rematchMap && Object.keys(rematchMap).length) {
        directTraceUi.remapFlagsBySlotMap(rematchMap);
        bindDirectTraceInvalidationAliases();
      }
    }
    // Seed packed catalog media onto densified anchor ticks only — never onto a
    // mixed PC + Other waypoint path (that invents false densify interiors).
    var maySeed = !!opts.seedCatalog
      && maySeedCatalogVolumesOntoPath()
      && layout.compactIds.length >= 2
      && layout.pathN > layout.nAnchors;
    if (maySeed && typeof session.volumes().seedCompactCatalog === "function") {
      var media = compactCatalogMediaForSession(layout.pathN);
      session.volumes().seedCompactCatalog(
        media.ids,
        media.volumes,
        media.images,
        Object.assign({}, media.layout, {
          pathSamples: layout.pathSamples
        })
      );
    }
    if (opts.markCatalogDecoded !== false) {
      markCatalogAvailableSlotsDecodedInSession();
    }
    if (pathXY && pathXY.length === session.volumes().slotCount()
        && typeof session.volumes().stampPathXy === "function") {
      session.volumes().stampPathXy(pathXY);
      if (layout.pathSamples && layout.pathSamples.length === session.volumes().slotCount()
          && (opts.rematchPath || layout.remapByPathXy)
          && typeof session.volumes().rematchToPath === "function") {
        session.volumes().rematchToPath(layout.pathSamples, {
          ids: layout.ids || null,
          compactIds: layout.compactIds || null
        });
      }
    }
    if (opts.syncCache !== false) session.syncVolumeCache();
    return session.volumes().snapshot();
  }

  /**
   * Write live polyline geometry onto VolumeState slots and legacy volume
   * objects (traj_xy / path_t) so densify can remap by geometry.
   * Does not rebind ``traj_xy`` on volumes whose decode identity already
   * differs from the live sample (nearest snap / drag).
   */
  function stampTrajectoryVolumeGeometryOntoPath(pathXY) {
    if (!pathXY || pathXY.length < 2) return;
    var session = activeTrajectorySession();
    if (session && session.volumes && typeof session.volumes().stampPathXy === "function") {
      session.volumes().stampPathXy(pathXY);
    }
    function xyClose(a, b) {
      if (!a || !b || a.length < 2 || b.length < 2) return false;
      var maxAbs = Math.max(
        Math.abs(Number(a[0])), Math.abs(Number(a[1])),
        Math.abs(Number(b[0])), Math.abs(Number(b[1])),
        0
      );
      var atol = maxAbs >= 100 ? 5e-3 : 5e-4;
      return Math.abs(Number(a[0]) - Number(b[0])) <= atol
        && Math.abs(Number(a[1]) - Number(b[1])) <= atol;
    }
    function stampArr(arr) {
      if (!arr || !arr.length) return;
      var n = Math.min(arr.length, pathXY.length);
      for (var i = 0; i < n; i++) {
        if (!arr[i] || typeof arr[i] !== "object") continue;
        var existing = arr[i].traj_xy;
        if (existing && !xyClose(existing, pathXY[i])) continue;
        arr[i] = Object.assign({}, arr[i], {
          traj_xy: [Number(pathXY[i][0]), Number(pathXY[i][1])],
          path_t: arr.length <= 1 ? 0 : i / (arr.length - 1)
        });
      }
    }
    stampArr(volumeSlots());
    if (volumePayload() && volumeSlots()) {
      stampArr(volumeSlots());
    }
    if (lastVolumePayload && lastVolumePayload.volumes) {
      stampArr(lastVolumePayload.volumes);
    }
  }

  /**
   * After nearest-particle snap: rebind Session / endpoint slot ids to the live
   * trajPlotRows particle keys (custom:<row>). Leftover direct-trace catalog
   * stamps (pc1:0 / pc1:9) must not keep PC1 labels or catalog VTK as if they
   * were the snapped dataset particles — Decode/Render then targets those rows.
   */
  function restampNearestSnapSlotIdsFromParticleRows() {
    if (String(trajectoryMode || "") !== "nearest") return false;
    if (hasAnchorIndices()) return false;
    if (!trajPlotRows || trajPlotRows.length < 2) return false;
    var n = trajPlotRows.length;
    var ids = [];
    for (var i = 0; i < n; i++) {
      var row = Number(trajPlotRows[i]);
      ids.push(Number.isFinite(row) && row >= 0 ? ("custom:" + String(row)) : null);
    }
    if (!ids[0] || !ids[n - 1]) return false;

    directEndpointVolumeIds = [String(ids[0]), String(ids[n - 1])];
    var path = activeTrajectoryPath();
    if (path && typeof path.setEndpointVolumeIds === "function") {
      path.setEndpointVolumeIds(directEndpointVolumeIds);
    }

    var session = activeTrajectorySession();
    var vols = session && session.volumes ? session.volumes() : null;
    var prevIds = (vols && typeof vols.ids === "function") ? vols.ids().slice() : [];
    if (vols) {
      vols.alignToIds(ids);
      for (var j = 0; j < n; j++) {
        var before = prevIds[j] != null ? String(prevIds[j]) : "";
        var after = ids[j] != null ? String(ids[j]) : "";
        if (before && after && before !== after) {
          vols.setDecoded(j, null);
          vols.setRendered(j, null);
          vols.markStale(j);
          trajVolDisplay.clearVolumeAt(j);
        }
      }
      if (editableTrajXY && editableTrajXY.length === n) {
        vols.stampPathXy(editableTrajXY);
      }
    }
    return true;
  }

  /**
   * After nearest-particle snap: deactivate slider ticks only for samples that
   * actually moved. Points already on a particle (pre ≈ post) keep decoded /
   * rendered status even when decode ``traj_xy`` and particle coords differ by
   * rounding.
   */
  function reconcileDecodedVolumesToLivePathXY(pathXY, opts) {
    opts = opts || {};
    pathXY = pathXY || editableTrajXY || [];
    if (!pathXY || pathXY.length < 2) {
      pendingNearestSnapPreXy = null;
      return [];
    }
    var preSnapXY = opts.preSnapXY || pendingNearestSnapPreXy;
    pendingNearestSnapPreXy = null;
    var session = activeTrajectorySession();
    var vols = session && session.volumes ? session.volumes() : null;

    function slotHasMedia(i) {
      if (vols) {
        if (vols.isDecoded(i)) return true;
        if (vols.isRendered(i)) return true;
        var snap = typeof vols.volumes === "function" ? vols.volumes() : null;
        var imgs = typeof vols.images === "function" ? vols.images() : null;
        if (snap && snap[i]) return true;
        if (imgs && imgs[i]) return true;
      }
      if (trajVolDisplay.volumes && trajVolDisplay.volumes[i]) return true;
      if (trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages[i]) return true;
      if (volumeSlots() && volumeSlots()[i]) return true;
      if (lastVolumePayload && lastVolumePayload.volumes && lastVolumePayload.volumes[i]) {
        return true;
      }
      return false;
    }

    var off = [];
    if (preSnapXY && preSnapXY.length >= 2) {
      // Movement-owned invalidation: only samples that had to snap.
      if (vols && vols.slotCount() >= 2) {
        off = vols.indicesMovedBetweenPaths(preSnapXY, pathXY);
      } else {
        var nMove = Math.max(pathXY.length, preSnapXY.length);
        for (var i = 0; i < nMove; i++) {
          if (!slotHasMedia(i)) continue;
          var pre = i < preSnapXY.length ? preSnapXY[i] : null;
          var post = i < pathXY.length ? pathXY[i] : null;
          if (!pre || !post || !latentXyPointsMatch(pre, post)) {
            off.push(i);
          }
        }
      }
    } else if (vols) {
      // Fallback when no pre-snap snapshot (legacy / partial flows).
      off = vols.indicesOffDecodedPath(pathXY);
    }

    for (var oi = 0; oi < off.length; oi++) {
      invalidateTrajectoryVolumeAtIndex(off[oi], {
        preserveGenerateToken: true,
        markDetached: false
      });
    }
    // Restamp unmoved decoded slots onto the live (particle) polyline.
    stampTrajectoryVolumeGeometryOntoPath(pathXY);
    // Bind slot identity to snapped dataset particles before clearing detached
    // so labels / Decode debt follow custom:<row>, not leftover pc1:* stamps.
    restampNearestSnapSlotIdsFromParticleRows();
    clearTrajectoryTickDetachedFromParticle();
    updateGenerateVolumesButtonLabel();
    syncDirectModeVolumePendingOverlay();
    return off;
  }

  function clearSessionVolumeSlotsOnly() {
    var session = ensureTrajectorySession();
    if (!session || !session.volumes()) return;
    // Slider-preview clears should not discard the path geometry itself.
    session.volumes().clear();
    session.syncVolumeCache();
  }

  function alignSessionVolumeSlotsToIds(ids, opts) {
    opts = opts || {};
    ids = (ids || []).slice();
    var session = ensureTrajectorySession();
    if (!session || !session.volumes()) return null;
    if (ids.length < 2) {
      clearSessionVolumeSlotsOnly();
      return session.volumes().snapshot();
    }
    session.dispatch(CryoTrajectoryPathMutations.alignVolumes(ids), { silent: true });
    if (opts.syncCache !== false) session.syncVolumeCache();
    return session.volumes().snapshot();
  }

  function syncPathOwnedVolumeSlots(opts) {
    opts = opts || {};
    var rows = opts.rows && opts.rows.length
      ? opts.rows.map(Number).filter(function(row) { return isFinite(row); })
      : manualPathRowsForCurrentVolumeSlots();
    var ids = opts.ids && opts.ids.length
      ? opts.ids.map(function(id) { return id != null && id !== "" ? String(id) : null; })
      : rows.map(function(row) {
        return manualVolumeSlotIdForPlotRow(row);
      });
    if (!ids || ids.length < 2) return null;

    var session = ensureTrajectorySession();
    if (!session || !session.volumes()) return null;
    var volumes = session.volumes();
    if (opts.replace === true) {
      volumes.replaceSlots(ids, opts.volumes || [], opts.images || []);
    } else {
      volumes.alignToIds(ids);
    }
    if (hasGeneratedTrajectoryVolumes()) {
      volumes.setGenerated(true, lastTrajectoryVolumeCacheId || "");
    }
    if (opts.syncCache !== false) {
      session.syncVolumeCache();
    }
    if (opts.preview !== false) {
      syncManualVolumeSliderPreview({ fromSession: true });
    }
    if (opts.restoreHeap !== false) {
      restoreChimeraxRenderingsFromHeap({
        total: ids.length,
        ids: ids,
        allowViewFallback: true
      });
    }
    syncManualVolumeSliderTickLabels();
    return volumes.snapshot();
  }

  /** Context shared between Generate prep and trajSessionDecodeFetch. */
  var trajDecodeFetchContext = null;
  var trajRenderFetchContext = null;

  function ensureSessionSlotsAlignedToPath(pathN) {
    var session = ensureTrajectorySession();
    if (!session || !session.volumes()) return;
    pathN = Math.max(0, Math.floor(Number(pathN)) || 0);
    syncSessionVolumesToPath({
      pathN: pathN,
      seedCatalog: maySeedCatalogVolumesOntoPath()
    });
  }

  function buildTrajectoryVolumesApiPayload(opts) {
    opts = opts || {};
    var useAnchors = hasAnchorIndices();
    var anchorMode = isManualTraversalMode()
      ? (isGraphTraversalActive() ? "graph" : "direct")
      : currentAnchorTraversalMode();
    var payload = useAnchors
      ? Object.assign({
          anchor_indices: anchorIndicesActive,
          mode: anchorMode,
          n_points: requestedAnchorNPoints(anchorMode),
          max_neighbors: currentMaxNeighbors(),
          avg_neighbors: currentAvgNeighbors(),
          x: sx.value,
          y: sy.value
        }, trajColorPayloadFields(), trajAnchorPathOrderFields(), manualTrajectorySnapFields())
      : Object.assign({
          mode: trajectoryMode,
          start: startXY,
          end: endXY,
          x: sx.value,
          y: sy.value,
          n_points: currentNPoints()
        }, trajColorPayloadFields());
    if (!useAnchors && editableTrajXY && editableTrajXY.length >= 2) {
      payload.traj_xy = editableTrajXY;
    }
    // Keep densified PC/catalog polyline available to the volume API (display /
    // colour refresh). Without snap, the server still returns particle-based
    // traj_xy for anchors — client preserve restores this geometry after apply.
    var retainedManualDirectLine = false;
    if (useAnchors
        && isManualTraversalMode()
        && !isGraphTraversalActive()
        && !manualParticleSnapPathActive
        && anchorTrajXY && anchorTrajXY.length >= 2
        && anchorIndicesActive && anchorIndicesActive.length >= 2) {
      var retainedDirectLineN = readManualSnapNPoints();
      var retainedExpectedN = (anchorIndicesActive.length - 1)
        * (retainedDirectLineN + 1) + 1;
      retainedManualDirectLine = anchorTrajXY.length === retainedExpectedN;
      if (retainedManualDirectLine) {
        // Promotion clears the arm flags but retains the direct-line geometry.
        // The server must still interpolate the ten anchor latents to the same
        // 19 path slots before applying partial-decode indices.
        payload.n_points = retainedDirectLineN;
      }
    }
    if (useAnchors
        && (manualDirectLineDensifyActive() || retainedManualDirectLine)
        && anchorTrajXY && anchorTrajXY.length >= 2) {
      payload.traj_xy = anchorTrajXY.map(function(p) {
        return [Number(p[0]), Number(p[1])];
      });
    }
    // A PC volume of the analyze catalog is a latent sample, not a particle: its
    // anchor is only the nearest particle. When the path is one point per anchor,
    // name those volumes so the server decodes the vectors the list shows.
    if (useAnchors && payload.mode === "direct" && !Number(payload.n_points)
        && payload.anchor_path_order === "preserve"
        && !payload.snap_to_nearest_particles) {
      var slotVolIds = manualVolumeDisplayIdsForCurrentPath();
      var pcVolIds = slotVolIds.map(function(id) {
        return catalogVolumeKindForId(id) === "pc" ? String(id) : null;
      });
      if (pcVolIds.length === anchorIndicesActive.length
          && pcVolIds.some(function(id) { return id !== null; })) {
        payload.catalog_volume_ids = pcVolIds;
      }
    }
    if (opts.decodeIndices && opts.decodeIndices.length) {
      payload.decode_indices = opts.decodeIndices.slice();
    }
    if (opts.decodeJobTotal != null) payload.decode_job_total = opts.decodeJobTotal;
    if (opts.decodeJobId) payload.decode_job_id = opts.decodeJobId;
    payload.chimerax_cpus = trajChimeraxCpus;
    payload.render_backend = opts.renderBackend || "vtk";
    if (opts.omitVolumeTransfer !== false) payload.omit_volume_transfer = true;
    return payload;
  }

  function mapSparseVolumesToByIndex(vols, indices) {
    var volumesByIndex = {};
    if (!Array.isArray(vols)) return volumesByIndex;
    for (var i = 0; i < vols.length; i++) {
      var vol = vols[i];
      if (!vol) continue;
      var idx = vol.index != null ? Math.floor(Number(vol.index)) : (
        indices && i < indices.length ? Math.floor(Number(indices[i])) : i
      );
      if (!Number.isFinite(idx) || idx < 0) continue;
      volumesByIndex[idx] = vol;
    }
    return volumesByIndex;
  }

  function mapSparseImagesToByIndex(imgs, slotIndices) {
    var imagesByIndex = {};
    if (!Array.isArray(imgs)) return imagesByIndex;
    var useSlotMap = Array.isArray(slotIndices)
      && slotIndices.length > 0
      && slotIndices.length === imgs.length;
    for (var i = 0; i < imgs.length; i++) {
      var img = normalizeChimeraxImageB64(imgs[i]);
      if (!img) continue;
      var idx = useSlotMap
        ? Math.floor(Number(slotIndices[i]))
        : i;
      if (!Number.isFinite(idx) || idx < 0) continue;
      imagesByIndex[idx] = img;
    }
    return imagesByIndex;
  }

  function applySessionVolumeDisplay(backend, opts) {
    opts = opts || {};
    var session = activeTrajectorySession();
    if (!session || !session.volumes()) return;
    backend = String(backend || currentVolumeRenderBackend() || "vtk").toLowerCase();
    var payload = session.volumes().toPayload();
    if (opts.coords) {
      payload = Object.assign({}, opts.coords, payload, {
        volumes: payload.volumes,
        images: payload.images,
        expected_volume_count: payload.expectedVolumeCount,
        volume_cache_id: payload.volume_cache_id || opts.coords.volume_cache_id
      });
    }
    applyVolumePayloadDisplay(payload, backend);
  }

  /**
   * Pipeline decode fetch — owns POST /api/trajectory_volumes for Generate.
   */
  function trajSessionDecodeFetch(req) {
    req = req || {};
    var ctx = trajDecodeFetchContext || {};
    var indices = Array.isArray(req.indices) ? req.indices.slice() : [];
    var decodeJobId = ctx.decodeJobId || newDecodeJobId();
    var decodeCount = ctx.decodeCount != null ? ctx.decodeCount : indices.length;
    var partialDecode = !!ctx.partialDecode;
    var renderBackend = "vtk";
    var payload = buildTrajectoryVolumesApiPayload({
      decodeIndices: partialDecode ? indices : null,
      decodeJobTotal: decodeCount,
      decodeJobId: decodeJobId,
      renderBackend: renderBackend,
      omitVolumeTransfer: true
    });
    activeVolumeJobId = decodeJobId;
    trajectoryVolumeFetchInFlight = true;
    syncTrajectoryUiBusy();
    updateGenerateVolumesButtonLabel();
    startVolumeJobProgressPoll(decodeJobId, {
      nVolumes: decodeCount,
      nGpus: trajDecodeGpuCount,
      nCpus: trajChimeraxCpus,
      rerender: false,
      initialPhase: "decode"
    });
    trajVolDisplay.setChimeraxRendering(false);
    setVolumeViewerJobStatus(
      decodingVolumesBusyMessage(decodeCount),
      true
    );
    syncGenerateVolumesButtonVisibility();
    redrawTrajectoryOverlay();

    return fetch(pageCfg.urls.apiTrajectoryVolumes, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload)
    })
      .then(jsonReply)
      .then(function(res) {
        finishTrajectoryVolumeJob(decodeJobId);
        // Keep trajectoryVolumeFetchInFlight true on success so Decode/Render
        // stays on "Decoding…" until onDecodeComplete starts VTK/slice cache
        // hydrate (or clears the flag). Clearing here flashed residual debt
        // labels such as "Decode and render 4 volumes" mid-hydrate.
        if (!res.ok || !res.j || res.j.ok === false) {
          trajectoryVolumeFetchInFlight = false;
        }
        syncTrajectoryUiBusy();
        finishActiveTrajectoryVolumeJobUI();
        if (ctx.myGen != null && ctx.myGen !== volumeGeneration) {
          trajectoryVolumeFetchInFlight = false;
          return { ok: false, reason: "stale" };
        }
        if (!res.ok || !res.j || res.j.ok === false) {
          if (res.j && res.j.need_chimerax) {
            window.alert(res.j.error || "Set CHIMERAX_PATH and try again.");
          }
          var errMsg = (res.j && res.j.error) || "Volume generation failed.";
          setTrajFailure(errMsg);
          trajVolDisplay.setChimeraxRendering(false);
          clearVolumeViewerJobStatus();
          if (plotStatus) plotStatus.textContent = "Volume generation failed.";
          return { ok: false, error: errMsg, j: res.j };
        }
        var rewriteDecodePathGeometry = !isManualTraversalMode()
          || manualInterpolationArmed()
          || (manualTrajectoryHasInteriorSamples());
        applyTrajectoryCoordsPayload(res.j, {
          preserveDirectLineXY: true,
          preserveWaypointGeometry: !rewriteDecodePathGeometry
        });
        var responsePathN = latentTrajectoryPointCount();
        var endpointSeeds = ctx.endpointSeeds;
        var displayPayload = res.j;
        if (partialDecode) {
          displayPayload = mergeTrajectoryVolumeResponseWithSeeds(
            res.j,
            endpointSeeds,
            responsePathN,
            renderBackend
          );
        }
        if (Array.isArray(res.j.slot_indices) && res.j.slot_indices.length) {
          lastTrajectoryVolumeCacheSlotIndices = res.j.slot_indices.map(function(si) {
            return Math.floor(Number(si));
          }).filter(function(si) { return Number.isFinite(si) && si >= 0; });
        } else {
          lastTrajectoryVolumeCacheSlotIndices = partialDecode ? indices.slice() : null;
        }
        setGeneratedVolumesState(String(res.j.volume_cache_id || ""), responsePathN, {
          partialDecode: partialDecode
        });

        var volumesByIndex = mapSparseVolumesToByIndex(
          displayPayload.volumes || res.j.volumes || [],
          indices
        );
        // Ensure every requested index has at least a cache-decoded marker.
        for (var mi = 0; mi < indices.length; mi++) {
          var mIdx = Math.floor(Number(indices[mi]));
          if (!Number.isFinite(mIdx) || mIdx < 0) continue;
          if (!volumesByIndex[mIdx]) {
            volumesByIndex[mIdx] = { index: mIdx, decoded: true };
          } else if (!volumesByIndex[mIdx].volume_b64 && volumesByIndex[mIdx].decoded == null) {
            volumesByIndex[mIdx] = Object.assign({}, volumesByIndex[mIdx], {
              index: mIdx,
              decoded: true
            });
          }
        }
        // Preserve prior ChimeraX images in volume state via images on display payload.
        if (partialDecode && Array.isArray(ctx.preDecodeChimeraxImagesSnapshot)) {
          var preImgs = ctx.preDecodeChimeraxImagesSnapshot;
          if (!Array.isArray(displayPayload.images)) {
            displayPayload.images = new Array(responsePathN);
            for (var zi = 0; zi < responsePathN; zi++) displayPayload.images[zi] = null;
          }
          for (var pi = 0; pi < responsePathN && pi < preImgs.length; pi++) {
            if (preImgs[pi] && !displayPayload.images[pi]) {
              displayPayload.images[pi] = preImgs[pi];
            }
          }
        }

        return {
          ok: true,
          volumesByIndex: volumesByIndex,
          cacheId: String(res.j.volume_cache_id || ""),
          jobId: decodeJobId,
          displayPayload: displayPayload,
          coords: res.j,
          slot_indices: Array.isArray(res.j.slot_indices)
            ? res.j.slot_indices.slice()
            : (partialDecode ? indices.slice() : null),
          responsePathN: responsePathN,
          partialDecode: partialDecode,
          missingIndices: indices.slice(),
          preDecodeChimeraxImagesSnapshot: ctx.preDecodeChimeraxImagesSnapshot || null
        };
      })
      .catch(function(err) {
        finishTrajectoryVolumeJob(decodeJobId);
        trajectoryVolumeFetchInFlight = false;
        syncTrajectoryUiBusy();
        updateGenerateVolumesButtonLabel();
        console.error(err);
        setTrajStatus("Request failed.", false);
        trajVolDisplay.setChimeraxRendering(false);
        clearVolumeViewerJobStatus();
        if (plotStatus) plotStatus.textContent = "Request failed.";
        // The error (logged above) is the browser's, such as the parse error of a page
        // that is not JSON (a server that fell over): the user is told the request failed.
        return { ok: false, error: "Request failed." };
      })
      .finally(function() {
        trajDecodeFetchContext = null;
      });
  }

  /**
   * Pipeline render fetch — ChimeraX from MRC cache or catalog batch.
   */
  function trajSessionRenderFetch(req) {
    req = req || {};
    var userInitiated = !!(req.userInitiated
      || (trajRenderFetchContext && trajRenderFetchContext.userInitiated));
    if (!userInitiated) {
      restoreChimeraxRenderingsFromHeap();
    }
    // Heap may have satisfied the outstanding render set.
    if (!userInitiated
        && trajectoryVolumesToRenderCount() < 1) {
      var imgs = Array.isArray(trajVolDisplay.chimeraxImages)
        ? trajVolDisplay.chimeraxImages
        : [];
      var imagesByIndex = {};
      for (var hi = 0; hi < imgs.length; hi++) {
        var hb = normalizeChimeraxImageB64(imgs[hi]);
        if (hb) imagesByIndex[hi] = hb;
      }
      return Promise.resolve({
        ok: Object.keys(imagesByIndex).length > 0,
        imagesByIndex: imagesByIndex,
        fromHeap: true
      });
    }
    var ctx = trajRenderFetchContext || {};
    if (ctx.mode === "catalog" || catalogAnchorRenderModeActive() || directEndpointAnchorRenderModeActive()) {
      return trajSessionRenderCatalogFetch(req);
    }
    // After Generate on an interpolated catalog path (or direct-trace with
    // catalog endpoints), cache-only would paint interiors and leave catalog
    // anchors/endpoints blank ("Render 10" after a claimed Render 19). Prefer
    // catalog batch + cache bridge so every slot is filled.
    if (hasGeneratedTrajectoryVolumes() && lastTrajectoryVolumeCacheId) {
      if (ctx.mode !== "cache-only"
          && (analyzeVolumeCatalogSelectionActive()
            || (manualSelectedVolIds && manualSelectedVolIds.length >= 2)
            || directTraceCatalogCacheRenderBridgeActive()
            || typedAnchorsNeedKmeansCatalogRender())) {
        return trajSessionRenderCatalogFetch(req);
      }
      return trajSessionRenderCacheFetch(req);
    }
    // Fall back to catalog when waypoints are selected but Generate has not run.
    if (analyzeVolumeCatalogSelectionActive()) {
      return trajSessionRenderCatalogFetch(req);
    }
    return Promise.resolve({ ok: false, reason: "no-render-source" });
  }

  function trajSessionRenderCacheFetch(req) {
    req = req || {};
    var renderJobId = newDecodeJobId();
    var pathN = Math.max(
      trajectoryDebtPathLength(),
      liveTrajectoryDisplaySlotCount(),
      latentTrajectoryPointCount(),
      trajectoryVolumeExpectedCount(),
      generatedTrajectoryVolumeCount || 0,
      currentVolumeCount() || 0
    );
    var progressN = Array.isArray(req.indices) && req.indices.length
      ? req.indices.length
      : (activeVolumeJobTotal("chimerax") > 0
        ? activeVolumeJobTotal("chimerax")
        : trajectoryRenderProgressVolumeCount({
            indices: req.indices,
            nVolumes: req.nVolumes
          }));
    if (progressN < 1 && req.forceAll) {
      progressN = pathN;
    }
    if (activeVolumeJobTotal("chimerax") < 1 && progressN > 0) {
      beginActiveVolumeJob("chimerax", progressN);
    }
    progressN = activeVolumeJobTotal("chimerax") > 0
      ? activeVolumeJobTotal("chimerax")
      : progressN;
    var viewSnap = activeRenderViewBatch();
    if (!viewSnap) {
      viewSnap = beginActiveRenderViewBatch();
    }
    return fetchTrajectoryCacheChimeraxRerender({
      trackJob: true,
      startProgress: true,
      decodeJobId: renderJobId,
      indices: req.indices,
      nVolumes: progressN,
      forceAll: !!req.forceAll,
      viewSnapshot: viewSnap
    }).then(function(res) {
      if (!res.ok || !res.j || !res.j.ok) {
        var errText = (res.j && res.j.error) || "ChimeraX rendering failed.";
        if (res.j && res.j.need_chimerax) {
          window.alert(res.j.error || "Set CHIMERAX_PATH and try again.");
        }
        setTrajFailure(errText);
        forgetDecodeWhoseCacheIsGone(res.j, res.cacheId);
        return { ok: false, error: errText, j: res.j };
      }
      applyChimeraxIsoMetadata(res.j);
      noteChimeraxRenderViewTurns(res.j.view_turns || []);
      var denseImgs = Array.isArray(res.j.images) ? res.j.images : [];
      var slotIndices = cacheReplySlotIndices(res.j, denseImgs.length);
      if (!slotIndices && Array.isArray(req.indices) && req.indices.length === denseImgs.length) {
        slotIndices = req.indices;
      }
      // The reply reports the camera of the first volume it drew. It sets the field
      // only when it drew the path's first volume: a render of the volumes added to a
      // path leaves the field (no slot list: the reply is the whole path).
      if (!slotIndices || slotIndices.indexOf(0) !== -1) {
        noteChimeraxRenderViewMatrix(res.j.view_matrix || "");
      }
      var imagesByIndex = mapSparseImagesToByIndex(denseImgs, slotIndices);
      // If dense and no slot map, treat as full path.
      if (!slotIndices && denseImgs.length) {
        imagesByIndex = {};
        for (var i = 0; i < denseImgs.length; i++) {
          var nb = normalizeChimeraxImageB64(denseImgs[i]);
          if (nb) imagesByIndex[i] = nb;
        }
      }
      // Merge subset cache PNGs into the live densified slider so prior anchor
      // frames remain and all 19 ticks can become active.
      var existingImgs = [];
      if (Array.isArray(trajVolDisplay.chimeraxImages)) {
        existingImgs = trajVolDisplay.chimeraxImages.slice();
      } else if (volumePayload() && Array.isArray(volumeImages())) {
        existingImgs = volumeImages().slice();
      } else if (lastVolumePayload && Array.isArray(lastVolumePayload.images)) {
        existingImgs = lastVolumePayload.images.slice();
      }
      if (pathN < 2) {
        pathN = Math.max(
          pathN,
          existingImgs.length,
          denseImgs.length,
          slotIndices ? (Math.max.apply(null, slotIndices.map(Number)) + 1) : 0
        );
      }
      var mergedImgs = (pathN >= 2 && (slotIndices || denseImgs.length < pathN))
        ? mergeChimeraxRerenderIntoSparseSlots(
            existingImgs,
            denseImgs,
            pathN,
            null,
            null,
            slotIndices
          )
        : (denseImgs.length >= pathN ? denseImgs.slice() : existingImgs);
      if ((!mergedImgs || !countNonemptyChimeraxSlots(mergedImgs)) && denseImgs.length) {
        mergedImgs = denseImgs.slice();
      }
      while (mergedImgs.length < pathN) mergedImgs.push(null);
      var displayPayload = Object.assign({}, res.j, {
        images: mergedImgs.slice(),
        expected_volume_count: Math.max(pathN, mergedImgs.length)
      });
      // Drop subset slot_indices so applyVolumePayloadDisplay does not treat
      // the merged full-path images as another compact remap.
      delete displayPayload.slot_indices;
      return {
        ok: true,
        imagesByIndex: imagesByIndex,
        jobId: renderJobId,
        coords: res.j,
        displayPayload: displayPayload
      };
    }).catch(function(err) {
      console.error(err);
      setTrajStatus("ChimeraX rendering request failed.", false);
      return { ok: false, error: "ChimeraX rendering request failed." };
    }).finally(function() {
      trajRenderFetchContext = null;
    });
  }

  function trajSessionRenderCatalogFetch(req) {
    req = req || {};
    return new Promise(function(resolve) {
      var finished = false;
      var pollTimer = null;
      var loadGenAtStart = manualChimeraxLoadGeneration;
      function clearPoll() {
        if (pollTimer) {
          clearInterval(pollTimer);
          pollTimer = null;
        }
      }
      function finish(result) {
        if (finished) return;
        finished = true;
        clearPoll();
        trajRenderFetchContext = null;
        // Do NOT clear chimeraxRendering here: an aborted older fetch must not
        // tear down a newer in-flight catalog/cache job's chrome. Pipeline
        // onRenderComplete / onRenderError / sync finally own that flag.
        // Only clear status when this fetch still owns the active load gen.
        if (manualChimeraxLoadGeneration === loadGenAtStart) {
          clearVolumeViewerJobStatus();
        }
        resolve(result || { ok: false });
      }
      function bestEffortImages() {
        var live = Array.isArray(trajVolDisplay.chimeraxImages)
          ? trajVolDisplay.chimeraxImages
          : [];
        var payloadImgs = (volumePayload() && Array.isArray(volumeImages()))
          ? volumeImages()
          : [];
        var lastImgs = (lastVolumePayload && Array.isArray(lastVolumePayload.images))
          ? lastVolumePayload.images
          : [];
        if (countNonemptyChimeraxSlots(live) > 0) return live;
        if (countNonemptyChimeraxSlots(payloadImgs) > 0) return payloadImgs;
        if (countNonemptyChimeraxSlots(lastImgs) > 0) return lastImgs;
        if (countNonemptyChimeraxSlots(beforeImgs) > 0) return beforeImgs;
        return live.length ? live : (payloadImgs.length ? payloadImgs : beforeImgs);
      }
      function finishFromImages(imgs, reason) {
        imgs = imgs || [];
        var imagesByIndex = {};
        for (var i = 0; i < imgs.length; i++) {
          var nb = normalizeChimeraxImageB64(imgs[i]);
          if (nb) imagesByIndex[i] = nb;
        }
        var nonempty = countNonemptyChimeraxSlots(imgs);
        var pathN = liveTrajectoryDisplaySlotCount();
        if (pathN < 2) {
          pathN = latentTrajectoryPointCount();
        }
        if (pathN < 2) pathN = imgs.length;
        pathN = clampVolumeCountToLivePath(Math.max(pathN, imgs.length > 0 ? pathN : 0));
        finish({
          ok: nonempty > 0,
          reason: reason || null,
          imagesByIndex: imagesByIndex,
          displayPayload: nonempty > 0 ? {
            images: imgs.slice(0, Math.max(pathN, imgs.length)),
            expectedVolumeCount: pathN,
            expected_volume_count: pathN,
            ids: (volumeDisplayIds() || []).slice(0, pathN)
          } : null
        });
      }
      // Snapshot images before sync so we can map what changed.
      var beforeImgs = Array.isArray(trajVolDisplay.chimeraxImages)
        ? trajVolDisplay.chimeraxImages.slice()
        : ((volumePayload() && volumeImages())
          ? volumeImages().slice()
          : []);
      var started = syncManualChimeraxDisplay({
        userInitiated: true,
        includeCacheRerender: !!(hasGeneratedTrajectoryVolumes() && lastTrajectoryVolumeCacheId),
        renderIndices: Array.isArray(req.indices) ? req.indices.slice() : null,
        onPipelineComplete: function(mergedPayload) {
          var imgs = (mergedPayload && mergedPayload.images) || [];
          var imagesByIndex = {};
          for (var i = 0; i < imgs.length; i++) {
            var nb = normalizeChimeraxImageB64(imgs[i]);
            if (nb) imagesByIndex[i] = nb;
          }
          finish({
            ok: !mergedPayload.aborted && countNonemptyChimeraxSlots(imgs) > 0,
            error: mergedPayload.error,
            imagesByIndex: imagesByIndex,
            displayPayload: Object.assign({}, mergedPayload || {}, {
              images: imgs.slice(),
              expectedVolumeCount: mergedPayload && mergedPayload.expectedVolumeCount,
              expected_volume_count: mergedPayload
                && (mergedPayload.expected_volume_count != null
                  ? mergedPayload.expected_volume_count
                  : mergedPayload.expectedVolumeCount)
            })
          });
        }
      });
      // Capture gen after sync bumps manualChimeraxLoadGeneration.
      loadGenAtStart = manualChimeraxLoadGeneration;
      if (!started) {
        if (lastTrajectoryVolumeCacheId) {
          trajSessionRenderCacheFetch({
            indices: Array.isArray(req.indices) ? req.indices.slice() : null
          }).then(finish);
          return;
        }
        finish({ ok: false, reason: "catalog-not-started" });
        return;
      }
      // Timeout only — do not settle on idle chrome. applyChimeraxBatchDisplay
      // clears chimeraxRendering before onPipelineComplete in the same turn is
      // fine, but a superseded fetch clearing chrome must not let this waiter
      // resolve empty and ignore the real merged frames.
      var polls = 0;
      pollTimer = setInterval(function() {
        polls++;
        if (finished) {
          clearPoll();
          return;
        }
        if (polls > 600) {
          finishFromImages(bestEffortImages(), "catalog-timeout");
        }
      }, 250);
    });
  }

  function ensureTrajectorySession() {
    if (trajSession) return trajSession;
    trajSession = new CryoTrajectorySession({
      store: trajPathStore,
      pathHooks: trajectoryPathHooks(),
      hooks: {
        slotIdsForPath: function() { return slotIdsForActivePath(); },
        volumePathLayout: function(_path, opts) {
          opts = opts || {};
          return sessionVolumePathLayout(opts.pathN);
        },
        reorderSelectionFromRows: function(rows) {
          reorderManualSelectionFromAnchorRows(rows);
        },
        appendPlotRows: function(rows) {
          var before = manualActiveCustomPlotRows ? manualActiveCustomPlotRows.length : 0;
          var changed = mergeManualCustomPlotRows(rows, {
            activate: true,
            activateNewOnly: true,
            // Caller refreshes the picker once after append chrome settles.
            skipPickerRebuild: true
          });
          var after = manualActiveCustomPlotRows ? manualActiveCustomPlotRows.length : 0;
          return !!changed || after > before;
        },
        resetVisitOrderToOriginal: function() {
          resetAnchorPathOrderToDefault();
        },
        setVisitOrderMode: function(order) {
          finishAnchorPathOrderRequest(order);
        },
        syncVolumeCache: syncVolumeCacheFromSession,
        cacheSlotIndices: function() {
          return Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
            ? lastTrajectoryVolumeCacheSlotIndices.slice()
            : null;
        },
        shouldReverseCompactCatalog: function() {
          return manualInterpolatedCatalogActive()
            && !hasGeneratedTrajectoryVolumes()
            && !!anchorPathOrderVolumeSnapshot;
        },
        reverseCompactCatalogVolumes: function(session) {
          var snap = anchorPathOrderVolumeSnapshot;
          if (!snap) return false;
          var volumes = session.volumes();
          if (!volumes || typeof volumes.reverseCompactCatalog !== "function") return false;
          var nAnchors = snap.volIds ? snap.volIds.length : 0;
          if (nAnchors < 2) return false;
          var nInterp = currentNPoints();
          var snapPayload = snap.displayPayload || volumePayload();
          var pathLen = volumeDisplaySlotCount(snapPayload);
          if (pathLen < 2) return false;
          volumes.reverseCompactCatalog({
            nAnchors: nAnchors,
            nInterp: nInterp,
            pathN: pathLen,
            snapshot: snapPayload
          });
          anchorPathOrderVolumeSnapshot = null;
          trajectoryVolumeDisplayReorderPending = false;
          manualInterpolatedVolumeReversePending = true;
          return true;
        },
        // Decode/Render debts: render ≡ inactive ticks; decode ⊆ inactive ticks.
        // On VTK / 2D, use the volume slider's volume_b64 readiness — not compact
        // catalog ChimeraX-missing counts (those zero debt after PNGs land while
        // interiors still lack VTK blobs).
        renderDebtCount: function() {
          if (isInteractiveVolumeBackend()) {
            return trajVolDisplay.inactiveTickCount();
          }
          if (manualCompactCatalogDebtModeActive()) {
            var catalogN = catalogAnchorsMissingChimeraxCount();
            if (Number.isFinite(catalogN)) return Math.max(0, Math.floor(catalogN));
          }
          return trajVolDisplay.renderDebtCount();
        },
        inactiveTickCount: function() {
          if (isInteractiveVolumeBackend()) {
            return trajVolDisplay.inactiveTickCount();
          }
          if (manualCompactCatalogDebtModeActive()) {
            var catalogCount = catalogAnchorsMissingChimeraxCount();
            if (Number.isFinite(catalogCount)) return Math.max(0, Math.floor(catalogCount));
          }
          return trajVolDisplay.inactiveTickCount();
        },
        inactiveTickIndices: function() {
          if (isInteractiveVolumeBackend()) {
            return trajVolDisplay.inactiveTickIndices();
          }
          var catalogIdx = catalogAnchorInactiveTickIndices();
          if (catalogIdx && catalogIdx.length) return catalogIdx.slice();
          return trajVolDisplay.inactiveTickIndices();
        },
        isSlotDecoded: function(i) {
          // VTK / 2D: tick readiness is volume_b64 only. Cache-only / bare
          // {decoded:true} markers (left after densify rematch) must not zero
          // Decode while Render still counts inactive ticks — that produced
          // "Decode 5 and render 9" after PC1×10 densify.
          if (isInteractiveVolumeBackend()) {
            return !!trajectorySlotHasVolumeB64(i);
          }
          return !!trajectorySlotVtkDecoded(i);
        },
        chimeraxViewSnapshot: function() {
          var batch = activeRenderViewBatch();
          if (batch) return batch;
          return trajVolDisplay.chimeraxViewSnapshot();
        },
        beginChimeraxViewBatch: function(snap) {
          return trajVolDisplay.beginChimeraxViewBatch(snap || null);
        },
        endChimeraxViewBatch: function() {
          trajVolDisplay.endChimeraxViewBatch();
          // Clear page freeze without re-entering Display (already cleared).
          activeRenderViewSnapshot = null;
        },
        afterMutation: function(mutation, result) {
          trajSession.syncVolumeCache();
          var mutationName = (mutation && mutation.name) || (result && result.mutation) || "";
          if (mutationName === "reverse"
              || mutationName === "visit-order"
              || mutationName === "rebuild-from-selection") {
            // These mutations already align volume slots themselves (in
            // place for reverse, by durable id for visit-order / rebuild)
            // before afterMutation runs. Mirror that result directly —
            // recomputing ids independently here can only disagree with it.
            syncVolumeDisplayFromMutatedSession();
          } else if (mutationName === "append-plot-rows") {
            // Append already aligned empty slots. Remounting the full volume
            // payload re-decodes iso samples; tick/chrome refresh is enough
            // when the caller does not request a full preview remount.
            syncManualVolumeSliderTickLabels();
          } else {
            syncPathOwnedVolumeSlots();
          }
          syncTrajReverseButton();
          updateGenerateVolumesButtonLabel();
          redrawTrajectoryOverlay();
          scheduleTrajGlyphOverlaySync();
        },
        onVolumesChanged: function() {
          trajSession.syncVolumeCache();
        }
      },
      pipelineHooks: {
        onDecodeStart: function() {
          decodeStartSlotIds = volumeDisplayIds();
          var n = activeVolumeJobTotal("decode");
          setVolumeViewerJobStatus(
            decodingVolumesBusyMessage(n),
            true
          );
        },
        onDecodeComplete: function(res) {
          rememberDecodedCacheVolumes(decodeStartSlotIds);
          var backend = currentVolumeRenderBackend();
          // The render of Decode and render is ChimeraX's: it is dropped when another
          // viewer is selected as the decode ends (it would select ChimeraX again).
          if (backend !== "chimerax") clearPendingCombinedRenderAfterDecode();
          var pathN = (res && res.responsePathN) || latentTrajectoryPointCount();
          syncSessionVolumesToPath({
            pathN: pathN,
            seedCatalog: maySeedCatalogVolumesOntoPath(),
            syncCache: false
          });
          var volumeState = trajSession.volumes && trajSession.volumes();
          if (volumeState && res && res.displayPayload) {
            volumeState.applyDecodeResult(res.displayPayload);
            if (res.displayPayload.images) {
              volumeState.applyRenderResult(res.displayPayload);
            }
          }
          if (editableTrajXY && editableTrajXY.length >= 2) {
            stampTrajectoryVolumeGeometryOntoPath(editableTrajXY);
          }
          // Restore prior ChimeraX PNGs after VTK-only Generate so Render
          // counts only newly decoded interiors.
          if (res && res.partialDecode
              && Array.isArray(res.preDecodeChimeraxImagesSnapshot)
              && volumeState) {
            var preImgs = res.preDecodeChimeraxImagesSnapshot;
            var targetLen = Math.max(pathN, preImgs.length);
            var skipPreRestore = {};
            if (Array.isArray(res.missingIndices)) {
              for (var msi = 0; msi < res.missingIndices.length; msi++) {
                var missIdx = Math.floor(Number(res.missingIndices[msi]));
                if (Number.isFinite(missIdx) && missIdx >= 0) skipPreRestore[missIdx] = true;
              }
            }
            var decodedSlots = res.slot_indices || (res.displayPayload
              && (res.displayPayload.slot_indices || res.displayPayload.slotIndices)) || null;
            if (Array.isArray(decodedSlots)) {
              for (var dsi = 0; dsi < decodedSlots.length; dsi++) {
                var decIdx = Math.floor(Number(decodedSlots[dsi]));
                if (Number.isFinite(decIdx) && decIdx >= 0) skipPreRestore[decIdx] = true;
              }
            }
            for (var ri = 0; ri < targetLen && ri < preImgs.length; ri++) {
              if (skipPreRestore[ri]) continue;
              if (trajectorySlotVolumeInvalidated(ri)) {
                continue;
              }
              if (preImgs[ri] && !volumeState.isRendered(ri)) {
                volumeState.setRendered(ri, preImgs[ri]);
              }
            }
          }
          trajSession.syncVolumeCache();
          if (!pendingCombinedRenderAfterDecode) {
            clearTrajectoryVolumeInvalidationForPayload(res && res.displayPayload, pathN);
          }
          if (volumeState) {
            var decodedClear = [];
            for (var dci = 0; dci < volumeState.slotCount(); dci++) {
              if (volumeState.isRendered(dci)
                  || (volumeState.isDecoded(dci) && !pendingCombinedRenderAfterDecode)) {
                decodedClear.push(dci);
              }
            }
            if (decodedClear.length && !pendingCombinedRenderAfterDecode) {
              clearTrajectoryVolumeInvalidationAtIndices(decodedClear);
            }
          }
          applySessionVolumeDisplay(backend, { coords: res && res.coords });
          syncDirectTraceEndpointVolumesInViewer({ userInitiated: true });
          // The viewer selected now: another may have been chosen during the decode.
          finalizeTrajectoryVolumeChromeAfterGenerate(pathN, {
            intendedRenderBackend: currentVolumeRenderBackend()
          });
          syncTrajChimeraxViewControls();
          redrawTrajectoryOverlay();
          engageVolumeDisplayFocus();
          syncManualVolumeScatterHighlight();
          syncTrajGlyphOverlay();
          var count = pathN;
          setTrajStatus(count + " volumes generated"
            + (trajectoryVolumesToRenderCount() > 0
              ? (pendingCombinedRenderAfterDecode
                ? " — rendering ChimeraX images\u2026"
                : " — ChimeraX images still needed.")
              : "."), false);
          updateTrajectoryScatterPlotStatus();
          syncDirectModeVolumePendingOverlay();
          // VTK / 2D: keep the loading chrome up and hydrate every decoded slot
          // from the MRC cache (path-aligned), then paint — same role as the
          // ChimeraX PNG pass after Decode+Render. Start hydrate before the
          // label refresh so residual debt cannot flash (e.g. "… 4 volumes").
          var liveBackend = currentVolumeRenderBackend();
          var hydrateInteractive = (liveBackend === "vtk" || liveBackend === "slice")
            && res && res.cacheId;
          var hydrateStarted = false;
          if (hydrateInteractive) {
            hydrateStarted = !!fetchTrajectoryVolumesFromCache(liveBackend);
          }
          if (!hydrateStarted) {
            trajectoryVolumeFetchInFlight = false;
            clearVolumeViewerJobStatus();
          }
          updateGenerateVolumesButtonLabel();
          // Combined Decode+Render: start ChimeraX immediately after decode so
          // the user never lands on an intermediate "Render 19 volumes" state.
          if (pendingCombinedRenderAfterDecode) {
            setTimeout(function() {
              if (!pendingCombinedRenderAfterDecode) return;
              var startedRender = currentVolumeRenderBackend() === "chimerax"
                && requestManualWaypointVolumeRerender({ force: true });
              if (!startedRender) {
                clearPendingCombinedRenderAfterDecode();
              }
              updateGenerateVolumesButtonLabel();
            }, 0);
          }
        },
        onDecodeError: function(res) {
          clearPendingCombinedRenderAfterDecode();
          setTrajFailure((res && res.error) || "Volume decode failed.");
          var errorLine = document.getElementById("traj-error-status");
          decodeFailureText = errorLine && !errorLine.hidden ? errorLine.firstChild : null;
          // The decode's flags are all down now; the viewer's badge must see that
          // before it is cleared, or it stays up as "Rendering…".
          syncTrajectoryUiBusy();
          clearVolumeViewerJobStatus();
          updateGenerateVolumesButtonLabel();
        },
        onRenderStart: function(detail) {
          detail = detail || {};
          // One number: the indices this pipeline batch will render, never
          // smaller than the Decode/Render button debt frozen at click.
          var renderN = beginActiveVolumeJob("chimerax", detail.indices || []);
          if (pendingCombinedRenderBatchTotal > renderN) {
            renderN = beginActiveVolumeJob(
              "chimerax",
              pendingCombinedRenderBatchTotal
            );
          }
          trajVolDisplay.setChimeraxRendering(true);
          if (currentVolumeRenderBackend() !== "chimerax") {
            selectTrajVolumeBackend("chimerax");
          }
          setVolumeViewerJobStatus(
            renderingVolumesBusyMessage(renderN),
            true
          );
          updateGenerateVolumesButtonLabel();
        },
        onRenderComplete: function(res) {
          clearPendingCombinedRenderAfterDecode();
          endActiveVolumeJob();
          trajVolDisplay.setChimeraxRendering(false);
          var pathN = liveTrajectoryDisplaySlotCount();
          if (pathN < 2) {
            pathN = latentTrajectoryPointCount();
          }
          if (pathN < 2) {
            pathN = trajectoryVolumeExpectedCount();
          }
          var payload = res && res.displayPayload;
          var volumeState = trajSession.volumes && trajSession.volumes();
          if (volumeState && payload) {
            // Live path owns length — never reinflate from a longer stale
            // response (PC1×10 ChimeraX finishing after nPoints→4).
            if (pathN < 2) {
              pathN = Math.max(
                Math.floor(Number(payload.expectedVolumeCount)) || 0,
                Math.floor(Number(payload.expected_volume_count)) || 0,
                Array.isArray(payload.images) ? payload.images.length : 0
              );
            }
            if (pathN >= 2) {
              syncSessionVolumesToPath({
                pathN: pathN,
                seedCatalog: isManualTraversalMode() && manualInterpolatedCatalogActive(),
                syncCache: false
              });
            }
            if (payload.volumes) {
              volumeState.applyDecodeResult(payload);
            }
            if (payload.images) {
              volumeState.applyRenderResult(payload);
            }
            // applyRenderResult can grow arrays via setRendered — re-clamp.
            if (pathN >= 2) {
              syncSessionVolumesToPath({
                pathN: pathN,
                seedCatalog: false,
                syncCache: false
              });
            }
          }
          trajSession.syncVolumeCache();
          clearTrajectoryVolumeInvalidationForPayload(payload, pathN);
          if (volumeState) {
            var renderedClear = [];
            for (var rci = 0; rci < volumeState.slotCount(); rci++) {
              if (volumeState.isRendered(rci)) renderedClear.push(rci);
            }
            if (renderedClear.length) {
              clearTrajectoryVolumeInvalidationAtIndices(renderedClear);
            }
          }
          applySessionVolumeDisplay("chimerax", { coords: res && res.coords });
          syncDirectTraceEndpointVolumesInViewer({ userInitiated: true });
          syncManualVolumeSliderTickLabels();
          stashActiveChimeraxRenderingsToHeap();
          syncTrajChimeraxViewControls();
          syncTrajGlyphOverlay();
          var shown = trajSession.volumes() ? trajSession.volumes().renderedCount() : 0;
          if (shown > 0) {
            setManualInterpolatedTrajectoryStatus({ chimeraxReady: shown });
          }
          updateGenerateVolumesButtonLabel();
          clearVolumeViewerJobStatus();
          updateGenerateVolumesButtonLabel();
          refreshChimeraxWarning();
        },
        onRenderError: function(res) {
          clearPendingCombinedRenderAfterDecode();
          endActiveVolumeJob();
          trajVolDisplay.setChimeraxRendering(false);
          syncTrajectoryUiBusy();
          clearVolumeViewerJobStatus();
          // The default PC1 path can be selected before its volumes exist.
          // That is a decode, so it must not surface as a ChimeraX error.
          if (ungeneratedCatalogVolumeSelection()) {
            updateGenerateVolumesButtonLabel();
            return;
          }
          // Nor a render dropped, without a failure of its own, for the path of another
          // particle set chosen during it: its volumes are no longer shown.
          var payload = res && res.displayPayload;
          if (payload && payload.aborted && !res.error
              && String(payload.ids) !== String(volumeDisplayIds())) {
            updateGenerateVolumesButtonLabel();
            return;
          }
          var errMsg = (res && (res.error || res.reason))
            ? String(res.error || res.reason)
            : "ChimeraX rendering failed.";
          if (/No volume file/.test(errMsg)) {
            updateGenerateVolumesButtonLabel();
            return;
          }
          setTrajStatus(errMsg, false, !!(res && res.error));
          updateGenerateVolumesButtonLabel();
        },
        fetchDecode: function(req) {
          return trajSessionDecodeFetch(req);
        },
        fetchRender: function(req) {
          req = req || {};
          if (trajRenderFetchContext && trajRenderFetchContext.userInitiated) {
            req.userInitiated = true;
          }
          return trajSessionRenderFetch(req);
        }
      }
    });
    hydrateVolumeStateFromPage();
    return trajSession;
  }

  function activeTrajectorySession() {
    return ensureTrajectorySession();
  }

  function directTraceTraversalMode() {
    return !isManualTraversalMode()
      && (trajectoryMode === "direct" || trajectoryMode === "nearest");
  }

  /**
   * Catalog particle-set picker (PC1 / PC2 / kmeans) is driving the path in
   * direct-trace. Membership chrome matches choose-waypoints: no densify fetch,
   * no "Remove indices" button.
   */
  function particleSetCatalogSelectionActive() {
    return !!(manualSelectedVolIds && manualSelectedVolIds.length > 0);
  }

  function particleSetDrivenDirectPath() {
    return directTraceTraversalMode() && particleSetCatalogSelectionActive();
  }

  /**
   * Direct-trace path with both catalog particle-set volumes and active Other
   * waypoints (e.g. snap-to-nearest then re-select PC1). Must use full waypoint
   * geometry and decode/render debts — not sparse endpoint catalog mode.
   */
  function directTraceMixedWaypointPathActive() {
    return directTraceTraversalMode()
      && manualActiveCustomPlotRows && manualActiveCustomPlotRows.length > 0
      && manualSelectedVolIds && manualSelectedVolIds.length > 0;
  }

  function manualVolumeSelectionActive() {
    return (isManualTraversalMode() || directTraceTraversalMode())
      && manualSelectedVolIds.length > 0;
  }

  function directEndpointPathConfigured() {
    return isScatterDirectOrNearestMode()
      && directEndpointVolumeIds.length >= 2
      && !hasAnchorIndices();
  }

  function buildDirectEndpointSparseArray(firstItem, lastItem, total) {
    total = Math.max(0, Math.floor(Number(total)));
    var arr = new Array(total);
    for (var i = 0; i < total; i++) arr[i] = null;
    if (total > 0 && firstItem != null) arr[0] = firstItem;
    if (total > 1 && lastItem != null) arr[total - 1] = lastItem;
    return arr;
  }

  function currentPathEndpointVolumeIds() {
    function firstLastNonempty(ids) {
      if (!ids || !ids.length) return [];
      var first = null;
      var last = null;
      for (var i = 0; i < ids.length; i++) {
        var id = ids[i];
        if (id == null || String(id) === "") continue;
        id = String(id);
        if (first == null) first = id;
        last = id;
      }
      return (first && last) ? [first, last] : [];
    }
    var fromLivePath = manualPathEndpointVolumeIds();
    if (fromLivePath.length >= 2) return fromLivePath;
    if (manualTrajectoryVolumeIds.length >= 2) {
      return [
        String(manualTrajectoryVolumeIds[0]),
        String(manualTrajectoryVolumeIds[manualTrajectoryVolumeIds.length - 1])
      ];
    }
    var displayIds = null;
    if (volumePayload() && Array.isArray(volumeDisplayIds())
        && volumeDisplayIds().length) {
      displayIds = volumeDisplayIds();
    } else if (volumeDisplayIds().length) {
      displayIds = volumeDisplayIds();
    }
    var fromDisplay = firstLastNonempty(displayIds);
    if (fromDisplay.length >= 2) return fromDisplay;
    if (manualSelectedVolIds.length >= 2) {
      return [
        String(manualSelectedVolIds[0]),
        String(manualSelectedVolIds[manualSelectedVolIds.length - 1])
      ];
    }
    return pc1EndpointVolumeIdPair();
  }

  function snapshotDirectEndpointCatalogDisplay() {
    var endpointIds = currentPathEndpointVolumeIds();
    if (endpointIds.length < 2) return null;
    if (!volumePayload() && !trajVolDisplay) return null;
    var payloadIds = (volumePayload() && volumeDisplayIds())
      ? volumeDisplayIds().slice()
      : (volumeDisplayIds().length
        ? volumeDisplayIds().slice()
        : manualSelectedVolIds.slice());
    if (!payloadIds.length) return null;
    var pathN = latentTrajectoryPointCount();
    var total = Math.max(2, pathN || currentVolumeCount());
    var slots = (volumePayload()
      && (volumeSlots()))
      || volumeSlots()
      || [];
    var cxImages = trajVolDisplay.chimeraxImages
      ? trajVolDisplay.chimeraxImages.slice()
      : [];
    var payloadImages = volumePayload() && volumeImages();
    var pathXY = null;
    if (anchorTrajXY && anchorTrajXY.length >= 2) {
      pathXY = anchorTrajXY.map(function(p) { return p && p.slice ? p.slice() : p; });
    } else if (editableTrajXY && editableTrajXY.length >= 2) {
      pathXY = editableTrajXY.map(function(p) { return p && p.slice ? p.slice() : p; });
    }
    function slotData(idx) {
      if (idx < 0) return null;
      var vol = (idx < slots.length) ? (slots[idx] || null) : null;
      var img = null;
      if (payloadImages && Array.isArray(payloadImages) && payloadImages[idx]) {
        img = payloadImages[idx];
      } else if (cxImages.length > idx && cxImages[idx]) {
        img = cxImages[idx];
      }
      var hasVol = !!(vol && vol.volume_b64);
      var hasImg = !!normalizeChimeraxImageB64(img);
      if (!hasVol && !hasImg) return null;
      return { volume: hasVol ? vol : null, image: hasImg ? img : null };
    }
    function slotVolId(idx) {
      if (!payloadIds || idx < 0 || idx >= payloadIds.length) return null;
      var id = payloadIds[idx];
      return (id != null && String(id) !== "") ? String(id) : null;
    }
    function findSlotForVolId(volId) {
      volId = String(volId || "");
      if (!volId) return -1;
      for (var i = 0; i < payloadIds.length; i++) {
        if (String(payloadIds[i] || "") === volId && slotData(i)) return i;
      }
      return -1;
    }
    var slot0 = 0;
    var slot1 = total > 1 ? Math.min(total, Math.max(payloadIds.length, slots.length, cxImages.length)) - 1 : 0;
    if (slot1 < 0) slot1 = 0;
    // Prefer slots that actually carry rendered content for the path endpoints.
    var byFirst = findSlotForVolId(endpointIds[0]);
    var byLast = findSlotForVolId(endpointIds[1]);
    if (byFirst >= 0) slot0 = byFirst;
    if (byLast >= 0) slot1 = byLast;
    var first = slotData(slot0) || (byFirst >= 0 ? null : slotData(0));
    var last = slotData(slot1);
    if (!last && total > 1) last = slotData(total - 1);
    if (!first && !last) return null;
    return {
      ids: [
        slotVolId(slot0) || endpointIds[0],
        slotVolId(slot1) || endpointIds[1]
      ],
      first: first,
      last: last,
      allIds: payloadIds.slice(),
      allVolumes: slots.slice(),
      allImages: (payloadImages && Array.isArray(payloadImages))
        ? payloadImages.slice()
        : cxImages.slice(),
      pathXY: pathXY,
      backend: currentVolumeRenderBackend(),
      expectedCount: total
    };
  }

  function directEndpointCatalogDisplayActive() {
    return directEndpointPathConfigured()
      && !hasGeneratedTrajectoryVolumes()
      && volumesDisplayReady()
      && !!volumePayload()
      && Number(volumeExpectedCount()) === currentVolumeCount();
  }

  function trajectoryHasDisplayableVolumes() {
    if (trajVolDisplay.backend === "chimerax") {
      return !!trajVolDisplay.hasChimeraxImages();
    }
    return !!trajVolDisplay.hasInteractiveVolumes();
  }

  function syncDirectModeVolumePendingOverlay() {
    trajVolDisplay.setIncompleteVolumeOverlay(false);
    if (!trajectoryVolumeFetchInFlight
        && !(trajectoryInteractiveVolumeLoadInFlight())
        && trajectoryHasDisplayableVolumes()) {
      clearVolumeViewerJobStatus();
    }
  }

  function applyDirectEndpointCatalogDisplay(snapshot) {
    if (!snapshot || !snapshot.ids || snapshot.ids.length < 2) return false;
    directEndpointVolumeIds = snapshot.ids.slice();
    var total = currentVolumeCount();
    if (total < 2 && snapshot.expectedCount != null) {
      total = Math.max(2, parseInt(snapshot.expectedCount, 10) || 0);
    }
    if (total < 2) total = 2;
    var vols = buildDirectEndpointSparseArray(
      snapshot.first && snapshot.first.volume,
      snapshot.last && snapshot.last.volume,
      total
    );
    var imgs = buildDirectEndpointSparseArray(
      snapshot.first && snapshot.first.image,
      snapshot.last && snapshot.last.image,
      total
    );
    var displayIds = buildDirectEndpointSparseArray(
      snapshot.ids[0],
      snapshot.ids[1],
      total
    );
    var directPathXY = (editableTrajXY && editableTrajXY.length === total)
      ? editableTrajXY
      : null;
    if (directPathXY && snapshot.pathXY && snapshot.pathXY.length
        && (snapshot.allImages || snapshot.allVolumes || snapshot.allIds)) {
      var srcIds = snapshot.allIds || [];
      var srcVols = snapshot.allVolumes || [];
      var srcImgs = snapshot.allImages || [];
      for (var di = 0; di < total; di++) {
        if (di === 0 || di === total - 1) continue;
        var live = directPathXY[di];
        if (!live) continue;
        var matchIdx = -1;
        for (var si = 0; si < snapshot.pathXY.length; si++) {
          if (latentXyPointsMatch(snapshot.pathXY[si], live)) {
            matchIdx = si;
            break;
          }
        }
        if (matchIdx < 0) continue;
        var matchedImg = matchIdx < srcImgs.length ? srcImgs[matchIdx] : null;
        // Interpolated direct-trace interiors must not inherit decoded-only PC
        // state. If exact PC media is rendered, keep both decode/render;
        // otherwise the slot owes a fresh Decode+Render at the new sample.
        if (!normalizeChimeraxImageB64(matchedImg)) continue;
        imgs[di] = matchedImg;
        vols[di] = matchIdx < srcVols.length ? (srcVols[matchIdx] || null) : null;
        if (srcIds[matchIdx] != null && String(srcIds[matchIdx]) !== "") {
          displayIds[di] = String(srcIds[matchIdx]);
        }
      }
    }
    var hasVtk = loadedManualVolumeCount(vols) > 0;
    var hasCx = countNonemptyChimeraxSlots(imgs) > 0;
    if (!hasVtk && !hasCx) return false;
    commitVolumePayload({
      volumes: vols.slice(),
      images: imgs.slice(),
      ids: displayIds.slice(),
      expectedVolumeCount: total
    }, { ready: true });
    // Own layout in Session / VolumeState (same as choose-waypoints densify).
    syncSessionVolumesToPath({
      pathN: total,
      ids: displayIds.slice(),
      seedCatalog: true,
      rematchPath: true
    });
    var handoffSession = activeTrajectorySession();
    var handoffVolumes = handoffSession && handoffSession.volumes
      ? handoffSession.volumes()
      : null;
    if (handoffVolumes) {
      handoffVolumes.replaceSlots(
        displayIds.slice(),
        vols.slice(),
        imgs.slice(),
        directPathXY || null
      );
      // Drop durable PC1 id→media leftovers so later align/seed cannot
      // rematerialize decoded-only interiors without ChimeraX frames.
      handoffVolumes.forgetIdsExcept(displayIds);
      handoffVolumes.setGenerated(false, "");
      if (directPathXY && directPathXY.length === total) {
        handoffVolumes.rematchToPath(
          buildTrajectoryPathSamplesForSession({
            pathN: total,
            ids: displayIds.slice(),
            compactIds: directEndpointVolumeIds.slice()
          }, directPathXY),
          { ids: displayIds.slice(), compactIds: directEndpointVolumeIds.slice() }
        );
      }
      if (handoffSession) {
        handoffSession.syncVolumeCache();
      }
    }
    var backend = snapshot.backend || preferredManualVolumeBackend();
    if (hasCx
        && !isInteractiveVolumeBackend(backend)) {
      backend = "chimerax";
    }
    selectTrajVolumeBackend(backend);
    trajVolDisplay.loadPayload({
      volumes: vols.slice(),
      images: imgs.slice(),
      expectedVolumeCount: total
    });
    trajVolDisplay.setBackend(backend);
    trajVolDisplay.setChimeraxRendering(false);
    assignLastVolumePayloadFromSession(volumePayload());
    engageVolumeDisplayFocus();
    syncTrajVolBackendChrome();
    // Restore existing frames only. Do not auto-start ChimeraX (or fetch) on
    // mode switch — Decode/Render stays user-initiated, as with waypoints defer.
    if (hasCx && !isInteractiveVolumeBackend(backend)) {
      selectTrajVolumeBackend("chimerax");
      applyVolumePayloadDisplay(volumePayload(), "chimerax");
    } else if (hasVtk && isInteractiveVolumeBackend(backend)) {
      selectTrajVolumeBackend(backend);
      applyVolumePayloadDisplay(volumePayload(), backend);
    } else {
      selectTrajVolumeBackend(backend);
    }
    snapVolumeFocusToActiveTick(0);
    trajVolDisplay._syncVolumeNavChrome();
    syncManualVolumeScatterHighlight();
    syncDirectModeVolumePendingOverlay();
    updateGenerateVolumesButtonLabel();

    return true;
  }

  function firstReadyVolumeInArray(arr) {
    if (!arr || !arr.length) return null;
    for (var i = 0; i < arr.length; i++) {
      if (arr[i]) return arr[i];
    }
    return null;
  }

  function lastReadyVolumeInArray(arr) {
    if (!arr || !arr.length) return null;
    for (var j = arr.length - 1; j >= 0; j--) {
      if (arr[j]) return arr[j];
    }
    return null;
  }

  function endpointSeedFromSparseArrays(vols, imgs, n) {
    n = Math.max(0, Math.floor(Number(n)));
    vols = vols || [];
    imgs = imgs || [];
    var v0 = null;
    var vL = null;
    var i0 = null;
    var iL = null;
    if (vols.length >= n && n > 0) {
      v0 = vols[0];
      if (n > 1) vL = vols[n - 1];
    } else {
      v0 = firstReadyVolumeInArray(vols);
      vL = lastReadyVolumeInArray(vols);
    }
    if (imgs.length >= n && n > 0) {
      i0 = imgs[0];
      if (n > 1) iL = imgs[n - 1];
    } else {
      i0 = firstReadyVolumeInArray(imgs);
      iL = lastReadyVolumeInArray(imgs);
    }
    if (n > 0 && trajectorySlotVolumeInvalidated(0)) {
      v0 = null;
      i0 = null;
    }
    if (n > 1 && trajectorySlotVolumeInvalidated(n - 1)) {
      vL = null;
      iL = null;
    }
    return {
      volumes: buildDirectEndpointSparseArray(v0, vL, n),
      images: buildDirectEndpointSparseArray(i0, iL, n)
    };
  }

  function sparsePathSeedsFromArrays(vols, imgs, n) {
    n = Math.max(0, Math.floor(Number(n)));
    var outVols = new Array(n);
    var outImgs = new Array(n);
    vols = vols || [];
    imgs = imgs || [];
    for (var i = 0; i < n; i++) {
      outVols[i] = i < vols.length ? vols[i] : null;
      outImgs[i] = i < imgs.length ? imgs[i] : null;
    }
    return { volumes: outVols, images: outImgs };
  }

  function trajectorySeedsForGeneration(vols, imgs, n) {
    n = Math.max(0, Math.floor(Number(n)));
    vols = vols || [];
    imgs = imgs || [];
    if (isManualTraversalMode()
        && manualInterpolatedCatalogActive()
        && (vols.length !== n
          || imgs.length !== n
          || catalogChimeraXImagesArePackedPrefix(imgs, n, manualSelectedVolIds.length))) {
      var expanded = expandCatalogMediaToDensifiedPath(vols, imgs, n);
      return {
        volumes: expanded.volumes,
        images: expanded.images
      };
    }
    if (vols.length === n) return sparsePathSeedsFromArrays(vols, imgs, n);
    return endpointSeedFromSparseArrays(vols, imgs, n);
  }

  function trajectoryMissingVolumeIndices(total) {
    total = Math.max(0, Math.floor(Number(total)));
    var missing = [];
    var interactive = isInteractiveVolumeBackend();
    for (var i = 0; i < total; i++) {
      // VTK / 2D: match slider inactivity (no volume_b64). Do not skip slots
      // that only have cache / {decoded:true} bookkeeping after densify.
      if (interactive) {
        if (trajectorySlotHasVolumeB64(i)) {
          continue;
        }
        missing.push(i);
        continue;
      }
      if (!trajectorySlotVtkDecoded(i)) missing.push(i);
    }
    return missing;
  }

  function manualInterpolatedAnchorSlotIndices(total) {
    total = Math.max(0, Math.floor(Number(total)));
    var nAnchors = manualSelectedVolIds.length;
    if (nAnchors < 2 || total < 2) {
      if (manualSnappedDecodePathActive()) {
        var readySlots = [];
        for (var ri = 0; ri < total; ri++) {
          if (trajectorySlotVtkDecoded(ri)) readySlots.push(ri);
        }
        return readySlots;
      }
      return [];
    }
    if (trajPlotRows && trajPlotRows.length === total
        && anchorIndicesActive && anchorIndicesActive.length >= 2) {
      var anchorRows = {};
      for (var a = 0; a < anchorIndicesActive.length; a++) {
        anchorRows[Number(anchorIndicesActive[a])] = true;
      }
      var snapped = [];
      for (var i = 0; i < total; i++) {
        if (anchorRows[Number(trajPlotRows[i])]) snapped.push(i);
      }
      if (snapped.length >= 2) return snapped;
    }
    return manualAnchorSlotsOnInterpolatedPath(nAnchors, currentNPoints()).filter(function(slot) {
      return slot >= 0 && slot < total;
    });
  }

  function trajectoryDecodeVolumeIndices(total) {
    total = Math.max(0, Math.floor(Number(total)));
    if (total < 1) return [];
    // Every path slot lacking VTK/catalog decode — including catalog anchors
    // that were never loaded into the trajectory slider after interpolation.
    return trajectoryMissingVolumeIndices(total);
  }

  function manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints) {
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)));
    nPoints = Math.max(0, parseInt(nPoints, 10) || 0);
    if (nAnchors < 2) return [];
    if (nPoints <= 0) {
      var only = [];
      for (var a = 0; a < nAnchors; a++) only.push(a);
      return only;
    }
    var perSeg = nPoints + 1;
    var slots = [];
    for (var seg = 0; seg < nAnchors; seg++) slots.push(seg * perSeg);
    return slots;
  }

  function buildManualInterpolatedPathSeeds(vols, imgs, nAnchors, nPoints) {
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)));
    nPoints = Math.max(0, parseInt(nPoints, 10) || 0);
    var n = nAnchors < 2 ? 0 : ((nAnchors - 1) * (nPoints + 1) + 1);
    var outVols = new Array(n);
    var outImgs = new Array(n);
    for (var zi = 0; zi < n; zi++) {
      outVols[zi] = null;
      outImgs[zi] = null;
    }
    var anchorSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
    vols = vols || [];
    imgs = imgs || [];
    for (var i = 0; i < anchorSlots.length && i < vols.length; i++) {
      var slot = anchorSlots[i];
      if (slot < 0 || slot >= n) continue;
      if (vols[i]) outVols[slot] = vols[i];
      if (imgs[i]) outImgs[slot] = imgs[i];
    }
    return { volumes: outVols, images: outImgs, expectedVolumeCount: n };
  }

  function buildExpandedManualVolumeDisplayIds(nAnchors, nPoints) {
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)));
    nPoints = Math.max(0, parseInt(nPoints, 10) || 0);
    var n = nAnchors < 2 ? 0 : ((nAnchors - 1) * (nPoints + 1) + 1);
    var displayIds = new Array(n);
    for (var di = 0; di < n; di++) displayIds[di] = null;
    var anchorSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
    for (var ai = 0; ai < anchorSlots.length && ai < manualSelectedVolIds.length; ai++) {
      displayIds[anchorSlots[ai]] = manualSelectedVolIds[ai];
    }
    return displayIds;
  }

  function countNonemptyChimeraxSlots(images) {
    if (!images || !Array.isArray(images)) return 0;
    var n = 0;
    for (var i = 0; i < images.length; i++) {
      if (normalizeChimeraxImageB64(images[i])) n++;
    }
    return n;
  }

  function manualCatalogSelectedPlotRows() {
    var path = activeTrajectoryPath();
    if (path && typeof path.anchorRowsFromSelection === "function") {
      return path.anchorRowsFromSelection({ includeCustom: false }).rows.slice();
    }
    return manualSelectedVolIds.map(function(volId) {
      var marker = manualMarkersByVolId[volId];
      return marker && marker.plot_row != null ? Number(marker.plot_row) : NaN;
    }).filter(function(row) {
      return isFinite(row);
    });
  }

  function syncManualAnchorIndicesToVolIdOrder() {
    if (!isManualTraversalMode()) return false;
    // Prefer the live reversed / visit-ordered path when it already covers the
    // current catalog + Other multiset. Rebuilding from selection would discard
    // Reverse and Exact/Inexact order.
    var selectionRows = manualAnchorPlotRowsFromSelection();
    if (anchorIndicesActive && anchorIndicesActive.length >= 2
        && selectionRows && selectionRows.length >= 2
        && anchorIndicesActive.length === selectionRows.length) {
      var liveKey = anchorIndicesActive.map(Number).slice().sort(function(a, b) {
        return a - b;
      }).join(",");
      var selKey = selectionRows.map(Number).slice().sort(function(a, b) {
        return a - b;
      }).join(",");
      if (liveKey === selKey) return true;
    }
    // Include Other / random indices — visit order and densify must see every
    // current waypoint, not only catalog (e.g. PC2) plot rows.
    var rows = selectionRows;
    if (rows.length >= 2) {
      anchorIndicesActive = rows.slice();
      return true;
    }
    if (anchorIndicesActive && anchorIndicesActive.length >= 2
        && anchorIndicesActive.length === manualSelectedVolIds.length) {
      anchorIndicesActive.reverse();
      return true;
    }
    return false;
  }

  function removeCustomVolIdsForPlotRows(plotRows) {
    var removed = false;
    (plotRows || []).forEach(function(row) {
      row = Number(row);
      if (!isFinite(row)) return;
      var marker = manualMarkersByPlotRow[row];
      if (!marker || marker.vol_id == null) return;
      var volId = String(marker.vol_id);
      var idx = manualSelectedVolIds.indexOf(volId);
      if (idx >= 0) {
        manualSelectedVolIds.splice(idx, 1);
        removed = true;
      }
    });
    return removed;
  }


  function manualCatalogAnchorVolIdCount() {
    // Compact catalog mode: keep slider / Generate counts tied to selected
    // catalog volumes (one slot per volume), not unique plot_row geometry.
    // Avoid calling deferManualWaypointVolumeRerender() here — that helper
    // consults manualInterpolatedCatalogActive(), which calls this count.
    if (!(manualVolumeSnapActive || manualParticleSnapPathActive || graphTraversalActive)
        && !hasGeneratedTrajectoryVolumes()
        && isManualTraversalMode()
        && !manualTrajectoryHasInteriorSamples()
        && manualSelectedVolIds.length >= 2) {
      return manualSelectedVolIds.length;
    }
    var n = manualCatalogSelectedPlotRows().length;
    return n >= 2 ? n : manualSelectedVolIds.length;
  }

  function manualRetainedSnappedPathLength() {
    if (trajPlotRows && trajPlotRows.length >= 2) return trajPlotRows.length;
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY.length;
    var n = parseInt(manualInterpTrajectoryCount, 10);
    return isFinite(n) && n >= 2 ? n : 0;
  }

  function manualSnappedDecodePathActive() {
    if (!isManualTraversalMode() || hasGeneratedTrajectoryVolumes() || isGraphTraversalActive()) {
      return false;
    }
    var pathLen = manualRetainedSnappedPathLength();
    if (pathLen < 2) return false;
    // Explicit snap / direct-line densify still armed.
    if (manualVolumeSnapActive || manualParticleSnapPathActive) return true;
    // Retained densified geometry after disarm: path must be denser than the
    // catalog (or live) anchors. Do NOT treat a plain undensified waypoint
    // path length (e.g. PC1 × 10 after clearing Other) as snapped densify —
    // that falsely invents "Decode 9 / Render 19" from the nPoints formula.
    var nAnchors = 0;
    if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
      nAnchors = anchorIndicesActive.length;
    } else {
      nAnchors = manualCatalogAnchorVolIdCount();
    }
    if (nAnchors < 2) return false;
    return pathLen > nAnchors
      && (manualInterpTrajectoryCount > nAnchors
        || (trajPlotRows && trajPlotRows.length > nAnchors)
        || (anchorTrajXY && anchorTrajXY.length > nAnchors));
  }

  function buildPathVolumeDisplayIds(pathLen) {
    pathLen = Math.max(0, Math.floor(Number(pathLen)));
    var ids = new Array(pathLen);
    for (var i = 0; i < pathLen; i++) ids[i] = null;
    return ids;
  }

  function preserveManualSnappedDecodeVolumeCatalog() {
    if (!manualSnappedDecodePathActive()) return false;
    var pathLen = manualRetainedSnappedPathLength();
    if (pathLen < 2) return false;
    var vols = [];
    var imgs = [];
    if (volumePayload()) {
      vols = (volumeSlots() || []).slice();
      imgs = (volumeImages() || []).slice();
    } else {
      vols = (volumeSlots() || []).slice();
      imgs = trajVolDisplay.chimeraxImages ? trajVolDisplay.chimeraxImages.slice() : [];
    }
    var resized = sparsePathSeedsFromArrays(vols, imgs, pathLen);
    commitVolumePayload({
      volumes: resized.volumes,
      images: resized.images,
      ids: buildPathVolumeDisplayIds(pathLen),
      expectedVolumeCount: pathLen
    }, {
      ready: resized.volumes.some(function(v) { return !!v; })
        || resized.images.some(function(img) { return !!img; })
    });
    applyManualInterpolatedVolumeSliderDisplay();
    syncTrajVolBackendChrome();
    syncDirectModeVolumePendingOverlay();
    updateGenerateVolumesButtonLabel();
    setManualInterpolatedTrajectoryStatus();
    return true;
  }

  function manualInterpolatedCatalogActive() {
    if (!isManualTraversalMode() || isGraphTraversalActive()) return false;
    // Use selection length directly — do not call manualCatalogAnchorVolIdCount()
    // here (that helper used to call defer → this function → stack overflow when
    // direct-line / particle-snap mode was armed).
    if ((manualVolumeSnapActive || manualParticleSnapPathActive)
        && manualSelectedVolIds.length >= 2) {
      return true;
    }
    return manualSnappedDecodePathActive();
  }

  function manualInterpolatedCatalogExpectedCount() {
    if (!manualInterpolatedCatalogActive()) return 0;
    var snappedLen = manualRetainedSnappedPathLength();
    if (snappedLen >= 2) return snappedLen;
    if (!snappedLen && anchorTrajXY && anchorTrajXY.length >= 2) {
      snappedLen = anchorTrajXY.length;
    }
    if (!snappedLen && trajPlotRows && trajPlotRows.length >= 2) {
      snappedLen = trajPlotRows.length;
    }
    if (snappedLen >= 2) return snappedLen;
    var nAnchors = manualCatalogAnchorVolIdCount();
    var nPoints = currentNPoints();
    return (nAnchors - 1) * (nPoints + 1) + 1;
  }

  function compactManualAnchorVolumesAndImages(vols, imgs, nAnchors, nPoints, pathLen) {
    vols = vols || [];
    imgs = imgs || [];
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)));
    nPoints = Math.max(0, parseInt(nPoints, 10) || 0);
    if (imgs && imgs.length === nAnchors) {
      var compactVols;
      if (vols.length === nAnchors) {
        compactVols = vols.slice();
      } else if (vols.length > nAnchors) {
        var vSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
        compactVols = [];
        for (var vi = 0; vi < vSlots.length && vi < nAnchors; vi++) {
          var vslot = vSlots[vi];
          compactVols.push(vslot >= 0 && vslot < vols.length ? vols[vslot] : null);
        }
        if (!compactVols.some(Boolean)) compactVols = vols.slice(0, nAnchors);
      } else {
        compactVols = vols.slice();
      }
      return { volumes: compactVols, images: imgs.slice(0, nAnchors) };
    }
    if (vols.length === nAnchors) {
      return { volumes: vols.slice(), images: (imgs || []).slice(0, nAnchors) };
    }
    if (!pathLen) {
      pathLen = vols.length > nAnchors ? vols.length : 0;
      if (!pathLen && imgs && imgs.length > nAnchors) pathLen = imgs.length;
    }
    pathLen = Math.max(0, Math.floor(Number(pathLen)));
    var formulaN = nAnchors < 2 ? 0 : ((nAnchors - 1) * (nPoints + 1) + 1);
    // Densified length with catalog frames still packed into 0..nAnchors-1.
    // Extracting via geometric anchor ticks would keep only the first half.
    // Pass ``nPoints`` (interp count), not ``currentNPoints()`` — after
    // choose-waypoints → direct-trace the control is path length and would
    // false-positive packed prefix, seeding frames 0 and 1 onto the ends.
    if (pathLen > nAnchors && nAnchors >= 2
        && catalogChimeraXImagesArePackedPrefix(
          imgs, Math.max(pathLen, imgs.length), nAnchors, nPoints
        )) {
      return {
        volumes: vols.length >= nAnchors ? vols.slice(0, nAnchors) : vols.slice(),
        images: imgs.slice(0, nAnchors)
      };
    }
    if (pathLen > nAnchors && (vols.length === pathLen || (imgs && imgs.length === pathLen))) {
      var anchorSlots = manualInterpolatedAnchorSlotIndices(pathLen);
      if (!anchorSlots.length || anchorSlots.length < nAnchors) {
        anchorSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
      }
      var cv = [];
      var ci = [];
      for (var ai = 0; ai < anchorSlots.length && ai < nAnchors; ai++) {
        var slot = anchorSlots[ai];
        cv.push(slot >= 0 && slot < vols.length ? vols[slot] : null);
        ci.push(imgs && slot >= 0 && slot < imgs.length ? imgs[slot] : null);
      }
      return { volumes: cv, images: ci };
    }
    if (vols.length === formulaN || (imgs && imgs.length === formulaN)) {
      var formulaSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
      var formulaVols = [];
      var formulaImgs = [];
      for (var fi = 0; fi < formulaSlots.length && fi < nAnchors; fi++) {
        var formulaSlot = formulaSlots[fi];
        formulaVols.push(formulaSlot >= 0 && formulaSlot < vols.length ? vols[formulaSlot] : null);
        formulaImgs.push(imgs && formulaSlot >= 0 && formulaSlot < imgs.length ? imgs[formulaSlot] : null);
      }
      return { volumes: formulaVols, images: formulaImgs };
    }
    return { volumes: vols.slice(), images: (imgs || []).slice() };
  }

  /**
   * True when densified-path images still sit in slots 0..nAnchors-1 instead of
   * geometric anchor ticks (0,2,…,18). That packing leaves the upper PC1 anchors
   * blank after Decode+Render fills interior slots only.
   *
   * ``nInterp`` must be the choose-waypoints interpolation count (or the
   * Session-derived equivalent), not the direct-trace path-length control.
   */
  function catalogChimeraXImagesArePackedPrefix(imgs, pathN, nAnchors, nInterp) {
    imgs = imgs || [];
    pathN = Math.max(0, Math.floor(Number(pathN)) || 0);
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)) || 0);
    if (nAnchors < 2 || pathN <= nAnchors || !imgs.length) return false;
    if (imgs.length === nAnchors) return false;
    var nPoints = arguments.length >= 4
      ? Math.max(0, parseInt(nInterp, 10) || 0)
      : currentNPoints();
    var slots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
    if (slots.length < nAnchors) return false;
    var prefixReady = 0;
    for (var i = 0; i < nAnchors && i < imgs.length; i++) {
      if (normalizeChimeraxImageB64(imgs[i])) prefixReady++;
    }
    var upperTotal = 0;
    var upperReady = 0;
    for (var s = 0; s < slots.length; s++) {
      if (slots[s] < nAnchors) continue;
      upperTotal++;
      if (slots[s] < imgs.length && normalizeChimeraxImageB64(imgs[slots[s]])) {
        upperReady++;
      }
    }
    return prefixReady >= 2 && upperTotal > 0 && upperReady === 0;
  }

  function expandCatalogMediaToDensifiedPath(vols, imgs, pathN) {
    var nAnchors = manualCatalogAnchorVolIdCount();
    pathN = Math.max(0, Math.floor(Number(pathN)) || 0);
    if (nAnchors < 2 || pathN < 2) {
      return {
        volumes: (vols || []).slice(),
        images: (imgs || []).slice(),
        ids: (volumeDisplayIds() || []).slice(),
        expectedVolumeCount: pathN || ((vols && vols.length) || 0)
      };
    }
    var nPoints = currentNPoints();
    if (pathN < nAnchors) pathN = nAnchors;
    return seedManualSnappedPathDisplaySlots(vols, imgs, nAnchors, nPoints, pathN);
  }

  function seedManualInterpolatedDisplaySlots(vols, imgs, nAnchors, nPoints, pathLen) {
    var compact = compactManualAnchorVolumesAndImages(vols, imgs, nAnchors, nPoints, pathLen);
    return buildManualInterpolatedPathSeeds(
      compact.volumes,
      compact.images,
      nAnchors,
      nPoints
    );
  }

  function seedManualSnappedPathDisplaySlots(vols, imgs, nAnchors, nPoints, pathLen) {
    pathLen = Math.max(0, parseInt(pathLen, 10) || 0);
    nAnchors = Math.max(0, parseInt(nAnchors, 10) || 0);
    nPoints = Math.max(0, parseInt(nPoints, 10) || 0);
    var formulaN = nAnchors < 2 ? 0 : ((nAnchors - 1) * (nPoints + 1) + 1);
    if (!pathLen || pathLen === formulaN) {
      return seedManualInterpolatedDisplaySlots(vols, imgs, nAnchors, nPoints, pathLen);
    }
    var compact = compactManualAnchorVolumesAndImages(vols, imgs, nAnchors, nPoints, pathLen);
    vols = compact.volumes;
    imgs = compact.images;
    var outVols = new Array(pathLen);
    var outImgs = new Array(pathLen);
    var outIds = new Array(pathLen);
    for (var zi = 0; zi < pathLen; zi++) {
      outVols[zi] = null;
      outImgs[zi] = null;
      outIds[zi] = null;
    }
    if (trajPlotRows && trajPlotRows.length === pathLen
        && anchorIndicesActive && anchorIndicesActive.length >= 2) {
      var anchorRowToOrd = {};
      for (var ai = 0; ai < anchorIndicesActive.length; ai++) {
        anchorRowToOrd[Number(anchorIndicesActive[ai])] = ai;
      }
      for (var pi = 0; pi < pathLen; pi++) {
        var ord = anchorRowToOrd[Number(trajPlotRows[pi])];
        if (ord == null || ord < 0 || ord >= nAnchors) continue;
        if (vols[ord]) outVols[pi] = vols[ord];
        if (imgs[ord]) outImgs[pi] = imgs[ord];
        if (manualSelectedVolIds[ord]) outIds[pi] = manualSelectedVolIds[ord];
      }
      return {
        volumes: outVols,
        images: outImgs,
        ids: outIds,
        expectedVolumeCount: pathLen
      };
    }
    return seedManualInterpolatedDisplaySlots(vols, imgs, nAnchors, nPoints);
  }

  function setManualInterpolatedTrajectoryStatus(opts) {
    // Ready-state messages are shown on the volume viewer overlay only, not in the menu panel.
  }

  function directTraceHasInvalidatedVolumeSlots() {
    if (directTraceUi.hasAnyStale()) {
      return true;
    }
    var total = currentVolumeCount();
    for (var i = 0; i < total; i++) {
      if (trajectorySlotVolumeInvalidated(i)) {
        return true;
      }
    }
    return false;
  }

  function volumeArraysWithInvalidatedSlotsNulled(vols, imgs, n) {
    vols = (vols || []).slice();
    imgs = (imgs || []).slice();
    n = Math.max(n, vols.length, imgs.length, 0);
    while (vols.length < n) vols.push(null);
    while (imgs.length < n) imgs.push(null);
    for (var i = 0; i < n; i++) {
      if (trajectorySlotVolumeInvalidated(i)) {
        vols[i] = null;
        imgs[i] = null;
      }
    }
    return { volumes: vols, images: imgs };
  }

  /**
   * Keep the volume viewer aligned with direct-trace endpoint invalidation:
   * cleared endpoint ticks, interiors preserved, or all-disabled catalog chrome
   * when nothing displayable remains.
   */
  function syncDirectTraceEndpointVolumesInViewer(opts) {
    opts = opts || {};
    if (!isScatterDirectOrNearestMode()) {
      return false;
    }
    if (hasAnchorIndices()) return false;

    var n = Math.max(
      currentVolumeCount() || 0,
      Number(volumeExpectedCount()) || 0,
      (trajVolDisplay.expectedVolumeCount != null)
        ? Math.floor(Number(trajVolDisplay.expectedVolumeCount)) || 0
        : 0
    );
    if (opts.pathN != null) {
      n = Math.max(n, Math.floor(Number(opts.pathN)) || 0);
    }
    if (n < 1) return false;

    var sanitized = volumeArraysWithInvalidatedSlotsNulled(
      volumeSlots() || [],
      volumeImages() || [],
      n
    );
    var vols = sanitized.volumes;
    var imgs = sanitized.images;
    if (directTraceHasInvalidatedVolumeSlots()) {
      patchVolumePayload({
        volumes: vols,
        images: imgs,
        expectedVolumeCount: n
      });
    }

    var hasDisplayable = false;
    for (var ri = 0; ri < n; ri++) {
      if (trajectorySlotVolumeInvalidated(ri)) {
        continue;
      }
      if ((vols[ri] && vols[ri].volume_b64)
          || (normalizeChimeraxImageB64(imgs[ri]))) {
        hasDisplayable = true;
        break;
      }
    }

    if (!hasDisplayable && !hasGeneratedTrajectoryVolumes() && !opts.userInitiated) {
      return prepareDirectEndpointCatalogSlots();
    }

    if (!volumePayload()) return false;
    var deferViewerRender = directTraceBlocksCatalogAutoRender();
    trajVolDisplay.loadPayload({
      volumes: vols,
      images: imgs,
      expectedVolumeCount: n
    }, { deferRender: deferViewerRender || trajVolDisplay.backend !== "chimerax" });
    if (!deferViewerRender && trajVolDisplay.backend === "chimerax") {
      trajVolDisplay._renderCurrent();
    }
    snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    trajVolDisplay._syncVolumeNavChrome();
    if (!trajectoryVolumeFetchInFlight
        && !(trajectoryInteractiveVolumeLoadInFlight())
        && trajectoryHasDisplayableVolumes()) {
      clearVolumeViewerJobStatus();
    }
    syncDirectModeVolumePendingOverlay();
    return true;
  }

  function applyManualInterpolatedVolumeSliderDisplay() {
    if (!volumePayload()) return;
    var n = Number(volumeExpectedCount()) || currentVolumeCount();
    if (n < 1) return;
    var sanitized = volumeArraysWithInvalidatedSlotsNulled(
      volumeSlots() || [],
      volumeImages() || [],
      n
    );
    var vols = sanitized.volumes;
    var imgs = sanitized.images;
    var deferViewerRender = directTraceBlocksCatalogAutoRender();
    trajVolDisplay.loadPayload({
      volumes: vols,
      images: imgs,
      expectedVolumeCount: n
    }, { deferRender: deferViewerRender || trajVolDisplay.backend !== "chimerax" });
    if (!deferViewerRender && trajVolDisplay.backend === "chimerax") {
      trajVolDisplay._renderCurrent();
    }
    // Newly inserted interior samples are inactive until decoded — keep the
    // slider on a ready (active) tick nearest the previous focus.
    snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    trajVolDisplay._syncVolumeNavChrome();
    if (!trajectoryVolumeFetchInFlight
        && !(trajectoryInteractiveVolumeLoadInFlight())
        && trajectoryHasDisplayableVolumes()) {
      clearVolumeViewerJobStatus();
    }
  }

  function manualCompactAnchorImagesForExpansion() {
    var nAnchors = manualSelectedVolIds.length;
    if (nAnchors < 1) return [];
    var imgs = (volumePayload() && volumeImages()) || [];
    if (imgs.length === nAnchors) return imgs.slice();
    if (imgs.length > nAnchors && manualInterpolatedCatalogActive()) {
      var anchorSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, currentNPoints());
      var compact = new Array(nAnchors);
      for (var ai = 0; ai < anchorSlots.length && ai < nAnchors; ai++) {
        compact[ai] = imgs[anchorSlots[ai]] || null;
      }
      return compact;
    }
    if (trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages.length) {
      var cx = trajVolDisplay.chimeraxImages.slice();
      if (cx.length === nAnchors) return cx;
      if (cx.length > nAnchors && manualInterpolatedCatalogActive()) {
        var slots = manualAnchorSlotsOnInterpolatedPath(nAnchors, currentNPoints());
        var fromDisplay = new Array(nAnchors);
        for (var di = 0; di < slots.length && di < nAnchors; di++) {
          fromDisplay[di] = cx[slots[di]] || null;
        }
        return fromDisplay;
      }
      if (cx.length > 0 && cx.length < nAnchors) return cx;
      if (cx.length > nAnchors) return cx.slice(0, nAnchors);
    }
    return imgs.slice();
  }

  function ensureCatalogAnchorSparsePathChrome() {
    // Pre-Generate after interpolate: densified slider with catalog ids only on
    // PC1/kmeans anchor ticks (not packed into slots 0..nAnchors-1).
    var nAnchors = manualCatalogAnchorVolIdCount();
    if (nAnchors < 2) return false;
    var pathN = latentTrajectoryPointCount();
    if (pathN < 2) pathN = manualInterpolatedCatalogExpectedCount();
    if (pathN < 2) pathN = nAnchors;
    var nPoints = currentNPoints();
    var anchorSlots = manualInterpolatedAnchorSlotIndices(pathN);
    if (!anchorSlots.length || anchorSlots.length < nAnchors) {
      anchorSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
    }
    function displayIdsMatchAnchors(ids) {
      if (!ids || ids.length !== pathN) return false;
      for (var a = 0; a < anchorSlots.length && a < manualSelectedVolIds.length; a++) {
        var slot = anchorSlots[a];
        if (slot < 0 || slot >= pathN) return false;
        if (String(ids[slot] || "") !== String(manualSelectedVolIds[a])) return false;
      }
      return true;
    }
    if (volumePayload()
        && Number(volumeExpectedCount()) === pathN
        && displayIdsMatchAnchors(volumeDisplayIds())
        && !catalogChimeraXImagesArePackedPrefix(
          (volumeImages() || []), pathN, nAnchors
        )) {
      return true;
    }
    var vols = (volumePayload() && volumeSlots()) || [];
    var imgs = (volumePayload() && volumeImages()) || [];
    var seeded = seedManualSnappedPathDisplaySlots(vols, imgs, nAnchors, nPoints, pathN);
    var displayIds = (seeded.ids && seeded.ids.length === pathN && displayIdsMatchAnchors(seeded.ids))
      ? seeded.ids.slice()
      : null;
    if (!displayIds) {
      displayIds = new Array(pathN);
      for (var di = 0; di < pathN; di++) displayIds[di] = null;
      for (var ai = 0; ai < anchorSlots.length && ai < manualSelectedVolIds.length; ai++) {
        var as = anchorSlots[ai];
        if (as >= 0 && as < pathN) displayIds[as] = manualSelectedVolIds[ai];
      }
    }
    var outVols = seeded.volumes && seeded.volumes.length === pathN
      ? seeded.volumes.slice()
      : new Array(pathN);
    var outImgs = seeded.images && seeded.images.length === pathN
      ? seeded.images.slice()
      : new Array(pathN);
    for (var zi = 0; zi < pathN; zi++) {
      if (outVols[zi] === undefined) outVols[zi] = null;
      if (outImgs[zi] === undefined) outImgs[zi] = null;
    }
    // Remap compact CX images (length === nAnchors) onto anchor slots.
    if (imgs.length === nAnchors && countNonemptyChimeraxSlots(outImgs) === 0) {
      for (var ci = 0; ci < anchorSlots.length && ci < imgs.length; ci++) {
        var cs = anchorSlots[ci];
        if (cs >= 0 && cs < pathN && imgs[ci]) outImgs[cs] = imgs[ci];
      }
    }
    commitVolumePayload({
      volumes: outVols,
      images: outImgs,
      ids: displayIds,
      expectedVolumeCount: pathN
    }, {
      ready: loadedManualVolumeCount(outVols) > 0
        || countNonemptyChimeraxSlots(outImgs) > 0
    });
    syncSessionVolumesToPath({ pathN: pathN, seedCatalog: true, syncCache: false });
    applyManualInterpolatedVolumeSliderDisplay();
    syncTrajVolBackendChrome();
    syncDirectModeVolumePendingOverlay();
    scheduleTrajGlyphOverlaySync();
    return true;
  }

  function syncManualInterpolatedVolumeCatalogForCount(opts) {
    opts = opts || {};
    // Direct-trace endpoints: densify catalog ids onto the path via Session —
    // same seedCompactCatalog path as choose-waypoints (no separate sync helper).
    if (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())
        && !isManualTraversalMode()) {
      if (hasGeneratedTrajectoryVolumes() && !opts.forceExpand) return false;
      if (directEndpointVolumeIds.length < 2) {
        ensureDirectEndpointVolumeIds();
      }
      if (directEndpointVolumeIds.length < 2) return false;
      var requestedN = Math.floor(Number(opts.pathN)) || 0;
      var controlN = currentNPoints();
      var editableN = (editableTrajXY && editableTrajXY.length) || 0;
      var latentN = latentTrajectoryPointCount();
      // Explicit / control-owned length must win on shrink (10→4). Taking
      // max(..., currentVolumeCount()) ratcheted the slider at the old payload.
      var directN;
      if (requestedN >= 2) {
        directN = requestedN;
      } else if (opts.forceExpand) {
        directN = Math.max(2, controlN, editableN, latentN);
      } else {
        directN = Math.max(
          2,
          controlN,
          editableN,
          latentN,
          currentVolumeCount() || 0
        );
      }
      var prevVols = (volumePayload() && volumeSlots())
        || volumeSlots()
        || [];
      var prevImgs = (volumePayload() && volumeImages()) || [];
      if (Array.isArray(trajVolDisplay.chimeraxImages)
          && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages)
            >= countNonemptyChimeraxSlots(prevImgs)) {
        prevImgs = trajVolDisplay.chimeraxImages.slice();
      }
      if (Array.isArray(trajVolDisplay.volumes)
          && loadedManualVolumeCount(trajVolDisplay.volumes) > loadedManualVolumeCount(prevVols)) {
        prevVols = trajVolDisplay.volumes.slice();
      }
      var displayN = (trajVolDisplay.expectedVolumeCount != null)
        ? Math.floor(Number(trajVolDisplay.expectedVolumeCount)) || 0
        : 0;
      var hasLiveMedia = hasGeneratedTrajectoryVolumes()
        || loadedManualVolumeCount(prevVols) >= 2
        || countNonemptyChimeraxSlots(prevImgs) >= 2
        || (
          loadedManualVolumeCount(trajVolDisplay.volumes || []) >= 2
          || countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages || []) >= 2
        );
      // Same path length with live media: do not reseat the slider via
      // loadPayload (nearest↔direct mode switch was wiping rendered interiors).
      if (hasLiveMedia && displayN === directN && directN >= 2
          && opts.forceExpand && !opts.forceRealign) {
        if (editableTrajXY && editableTrajXY.length === directN) {
          stampTrajectoryVolumeGeometryOntoPath(editableTrajXY);
        }
        if (directTraceHasInvalidatedVolumeSlots()) {
          syncDirectTraceEndpointVolumesInViewer({ pathN: directN });
        }
        trajVolDisplay._syncVolumeNavChrome();
        syncTrajVolBackendChrome();
        snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
        syncDirectModeVolumePendingOverlay();
        updateGenerateVolumesButtonLabel();
        syncManualVolumeSliderTickLabels();
        scheduleTrajGlyphOverlaySync();
        return true;
      }
      // When decoded/generated media exists, Session remaps by latent XY
      // (exact, then nearest within half local spacing). endpointSeedFromSparseArrays
      // only keeps endpoints and would drop interiors under densify.
      var useGeomRemap = hasGeneratedTrajectoryVolumes()
        || loadedManualVolumeCount(prevVols) > 2
        || countNonemptyChimeraxSlots(prevImgs) > 2;
      if (useGeomRemap) {
        // Prefer Session media already stamped with path_t; avoid ingest wiping
        // geometry. Ingest only when the session has no slots yet.
        var geomSession = activeTrajectorySession();
        if (!geomSession || !geomSession.volumes
            || geomSession.volumes().slotCount() < 2) {
          hydrateVolumeStateFromPage();
        }
        syncSessionVolumesToPath({
          pathN: directN,
          pathXY: editableTrajXY,
          seedCatalog: true
        });
        applyManualInterpolatedVolumeSliderDisplay();
        syncTrajVolBackendChrome();
        snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
        syncDirectModeVolumePendingOverlay();
        updateGenerateVolumesButtonLabel();
        scheduleTrajGlyphOverlaySync();
        return true;
      }
      var resized = endpointSeedFromSparseArrays(prevVols, prevImgs, directN);
      var sparseIds = buildDirectEndpointSparseArray(
        directEndpointVolumeIds[0],
        directEndpointVolumeIds[1],
        directN
      );
      commitVolumePayload({
        volumes: resized.volumes.slice(),
        images: resized.images.slice(),
        ids: sparseIds.slice(),
        expectedVolumeCount: directN
      }, {
        ready: loadedManualVolumeCount(resized.volumes) > 0
          || countNonemptyChimeraxSlots(resized.images) > 0
      });
      syncSessionVolumesToPath({
        pathN: directN,
        pathXY: editableTrajXY,
        seedCatalog: true
      });
      // Resize the volume slider to the new path length (choose-waypoints parity).
      // Prefer slider chrome over applyManualAnalyzeVolumeDisplay so ChimeraX
      // is not auto-started on nPoints / mode sync.
      applyManualInterpolatedVolumeSliderDisplay();
      syncTrajVolBackendChrome();
      snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
      syncDirectModeVolumePendingOverlay();
      updateGenerateVolumesButtonLabel();
      scheduleTrajGlyphOverlaySync();
      return true;
    }
    if (!manualInterpolatedCatalogActive() || hasGeneratedTrajectoryVolumes()) {
      return false;
    }
    // Pre-Generate: keep a densified slider with catalog ids only on anchor
    // ticks so Render 10 activates the PC1 set (not slots 0..9).
    if (!opts.forceExpand && catalogAnchorRenderModeActive()) {
      var nAnchorsKeep = manualCatalogAnchorVolIdCount();
      var pathKeep = latentTrajectoryPointCount();
      if (pathKeep < 2) pathKeep = manualInterpolatedCatalogExpectedCount();
      if (nAnchorsKeep >= 2 && pathKeep > nAnchorsKeep) {
        ensureCatalogAnchorSparsePathChrome();
        updateGenerateVolumesButtonLabel();

        return false;
      }
    }
    if (manualSnappedDecodePathActive() && manualCatalogAnchorVolIdCount() < 2) {
      return preserveManualSnappedDecodeVolumeCatalog();
    }
    var nAnchors = manualCatalogAnchorVolIdCount();
    var n = manualInterpolatedCatalogExpectedCount();
    if (!n || n < 2) {
      n = latentTrajectoryPointCount();
    }
    if (n < 2) return false;
    if (!volumePayload()) {
      var seedVols = (volumeSlots() && volumeSlots().length)
        ? volumeSlots().slice()
        : (nAnchors >= 2 ? manualSelectedVolIds.map(function() { return null; }) : []);
      commitVolumePayload({
        volumes: seedVols.slice(),
        images: [],
        ids: (volumeDisplayIds() && volumeDisplayIds().length)
          ? volumeDisplayIds().slice()
          : (nAnchors >= 2 ? manualSelectedVolIds.slice() : []),
        expectedVolumeCount: seedVols.length || nAnchors
      }, { skipLastPayload: true });
    }
    if (nAnchors < 2) {
      // Path-only / custom-heavy interp: expand sparse payload to path length.
      var curPayload = volumePayload() || {};
      var resized = sparsePathSeedsFromArrays(
        curPayload.volumes || [],
        curPayload.images || [],
        n
      );
      commitVolumePayload({
        volumes: resized.volumes,
        images: resized.images,
        ids: buildPathVolumeDisplayIds(n),
        expectedVolumeCount: n
      });
      applyManualInterpolatedVolumeSliderDisplay();
      syncTrajVolBackendChrome();
      syncDirectModeVolumePendingOverlay();
      updateGenerateVolumesButtonLabel();
      scheduleTrajGlyphOverlaySync();
      return true;
    }
    var nPoints = currentNPoints();
    if (n < 2) return false;
    if (n <= nAnchors) {
      // Live snapped path can collapse back to the anchor count. Still resize any
      // stale denser / shorter payload so Generate/Render counts track pathN.
      if (Number(volumeExpectedCount()) === n
          && (volumeSlots() || []).length === n) {
        updateGenerateVolumesButtonLabel();
        return false;
      }
      var compactOnly = sparsePathSeedsFromArrays(
        volumeSlots() || [],
        volumeImages() || [],
        n
      );
      var compactIds = (volumeDisplayIds() && volumeDisplayIds().length === nAnchors)
        ? manualSelectedVolIds.slice()
        : buildPathVolumeDisplayIds(n);
      if (n === nAnchors && manualSelectedVolIds.length === n) {
        compactIds = manualSelectedVolIds.slice();
      }
      commitVolumePayload({
        volumes: compactOnly.volumes,
        images: compactOnly.images,
        ids: compactIds,
        expectedVolumeCount: n
      });
      applyManualInterpolatedVolumeSliderDisplay();
      syncTrajVolBackendChrome();
      syncDirectModeVolumePendingOverlay();
      updateGenerateVolumesButtonLabel();
      scheduleTrajGlyphOverlaySync();
      return true;
    }
    var compactVols = volumeSlots() || [];
    var compactImgs = manualCompactAnchorImagesForExpansion();
    var compact = compactManualAnchorVolumesAndImages(compactVols, compactImgs, nAnchors, nPoints, n);
    var seeded = seedManualSnappedPathDisplaySlots(
      compact.volumes,
      compact.images,
      nAnchors,
      nPoints,
      n
    );
    compactVols = seeded.volumes;
    // Preserve any already-rendered ChimeraX images on catalog anchors so
    // Render after Generate only targets newly decoded interiors.
    compactImgs = seeded.images;
    commitVolumePayload({
      volumes: compactVols.slice(),
      images: compactImgs.slice(),
      ids: seeded.ids && seeded.ids.length === n
        ? seeded.ids.slice()
        : buildExpandedManualVolumeDisplayIds(nAnchors, nPoints),
      expectedVolumeCount: n
    }, {
      ready: loadedManualVolumeCount(compactVols) > 0
        || compactImgs.some(function(img) { return !!img; })
    });
    syncSessionVolumesToPath({ pathN: n, seedCatalog: true, syncCache: false });
    applyManualInterpolatedVolumeSliderDisplay();
    syncTrajVolBackendChrome();
    syncDirectModeVolumePendingOverlay();
    updateGenerateVolumesButtonLabel();
    scheduleTrajGlyphOverlaySync();
    setManualInterpolatedTrajectoryStatus();
    return true;
  }

  function finalizeTrajectoryVolumeChromeAfterGenerate(pathN, opts) {
    // Align the volume slider + Generate/Render chrome after VTK Generate with
    // choose-waypoints behaviour: full path length, previously rendered ticks
    // stay active, newly decoded interiors stay inactive until Render.
    opts = opts || {};
    pathN = Math.max(0, Math.floor(Number(pathN)) || 0);
    if (pathN < 1) return false;
    // Direct-trace: reseeds endpoint catalog ids onto the densified path via
    // Session (same seedCatalog path as choose-waypoints after Generate).
    if (isScatterDirectOrNearestMode() && !hasAnchorIndices()
        && directEndpointVolumeIds.length >= 2) {
      if (Array.isArray(trajVolDisplay.volumes)) {
        var displayVols = trajVolDisplay.volumes.slice();
      while (displayVols.length < pathN) displayVols.push(null);
      var displayImgs = Array.isArray(trajVolDisplay.chimeraxImages)
        ? trajVolDisplay.chimeraxImages.slice()
        : [];
      while (displayImgs.length < pathN) displayImgs.push(null);
      patchVolumePayload({
        volumes: displayVols,
        images: displayImgs,
        expectedVolumeCount: pathN
      }, { skipLastPayload: true });
      syncSessionVolumesToPath({ pathN: pathN, seedCatalog: true });
      }
    }
    if (lastVolumePayload) {
      lastVolumePayload.expected_volume_count = pathN;
      if (Array.isArray(trajVolDisplay.chimeraxImages)) {
        lastVolumePayload.images = trajVolDisplay.chimeraxImages.slice();
        while (lastVolumePayload.images.length < pathN) lastVolumePayload.images.push(null);
      }
      if (Array.isArray(trajVolDisplay.volumes)) {
        lastVolumePayload.volumes = trajVolDisplay.volumes.slice();
        while (lastVolumePayload.volumes.length < pathN) lastVolumePayload.volumes.push(null);
      }
    }
    trajVolDisplay.expectedVolumeCount = pathN;
    var hasCx = Array.isArray(trajVolDisplay.chimeraxImages)
      && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages) > 0;
    var wantCx = hasCx && (
      opts.intendedRenderBackend === "chimerax"
      || preferredVolumeBackend() === "chimerax"
      || opts.preferChimerax
    );
    if (wantCx) {
      selectTrajVolumeBackend("chimerax");
      trajVolDisplay.setBackend("chimerax");
      trajVolDisplay.setChimeraxRendering(false);
    }
    trajVolDisplay._syncChrome();
    trajVolDisplay._syncVolumeNavChrome();
    trajVolDisplay._renderCurrent();
    snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    syncManualVolumeSliderTickLabels();
    syncDirectModeVolumePendingOverlay();
    updateGenerateVolumesButtonLabel();

    return true;
  }

  function mergeTrajectoryVolumeResponseWithSeeds(j, seeds, n, backend) {
    j = j || {};
    seeds = seeds || { volumes: [], images: [] };
    n = Math.max(0, Math.floor(Number(n)));
    var resizedSeeds = (seeds.volumes && seeds.volumes.length === n)
      ? seeds
      : endpointSeedFromSparseArrays(seeds.volumes, seeds.images, n);
    var vols = resizedSeeds.volumes;
    var imgs = resizedSeeds.images;
    backend = String(backend || "slice").toLowerCase();
    if (backend === "chimerax") {
      var rawImgs = Array.isArray(j.images) ? j.images : [];
      // `j.images` is sparse-but-aligned for partial decode responses:
      // it's length `n` with `null`/empty for already-ready slots.
      // Overlay by index so PNGs are written back to the correct slots.
      if (rawImgs.length === n) {
        var outImgs = new Array(n);
        // Prefer the live slot-aligned baseline from the integrated viewer.
        // The caller-provided `seeds.images` can be compact/endpoint-only
        // depending on which internal payload representation was last
        // synchronised.
        // However, during a partial decode it is possible for
        // `trajVolDisplay.chimeraxImages` to be temporarily cleared/trimmed
        // while the baseline we actually need is the *slot-aligned seed*
        // snapshot passed in via `seeds.images` (constructed before starting
        // the decode job).
        var baseImgs = null;
        if (Array.isArray(imgs) && imgs.length >= n) {
          baseImgs = imgs;
        } else if (Array.isArray(trajVolDisplay.chimeraxImages)) {
          baseImgs = trajVolDisplay.chimeraxImages;
        } else if (lastVolumePayload && Array.isArray(lastVolumePayload.images)) {
          baseImgs = lastVolumePayload.images;
        } else if (Array.isArray(imgs)) {
          baseImgs = imgs;
        }
        baseImgs = Array.isArray(baseImgs) ? baseImgs : [];
        for (var i = 0; i < n; i++) {
          var b = i < baseImgs.length ? baseImgs[i] : null;
          outImgs[i] = normalizeChimeraxImageB64(b) || null;
        }
        for (var ri = 0; ri < n; ri++) {
          var nb = normalizeChimeraxImageB64(rawImgs[ri]);
          if (nb) outImgs[ri] = nb;
        }
        imgs = outImgs;
      } else {
        // For rerender-only responses, `j.images` is dense and shorter than
        // `n`; keep the existing mapping behaviour.
        imgs = mergeChimeraxRerenderIntoSparseSlots(imgs, rawImgs, n);
      }
    } else {
      var newVols = j.volumes || [];
      for (var vi = 0; vi < newVols.length; vi++) {
        var entry = newVols[vi];
        if (!entry || !entry.volume_b64) continue;
        var idx = entry.index != null ? Number(entry.index) : vi;
        if (idx >= 0 && idx < n) vols[idx] = entry;
      }
    }
    return Object.assign({}, j, {
      volumes: vols,
      images: imgs,
      expected_volume_count: n
    });
  }

  function prepareDirectEndpointCatalogSlots() {
    if (!isScatterDirectOrNearestMode() || hasGeneratedTrajectoryVolumes()) return false;
    var endpointIds = directEndpointVolumeIds.length >= 2
      ? directEndpointVolumeIds.slice()
      : pc1EndpointVolumeIdPair();
    if (endpointIds.length < 2) return false;
    directEndpointVolumeIds = endpointIds.slice();
    var path = activeTrajectoryPath();
    if (path && typeof path.setEndpointVolumeIds === "function") {
      path.setEndpointVolumeIds(endpointIds);
    }
    var total = latentTrajectoryPointCount();
    if (total < 2) total = currentVolumeCount();
    if (total < 1) return false;
    var sparseVols = buildDirectEndpointSparseArray(null, null, total);
    var sparseImgs = buildDirectEndpointSparseArray(null, null, total);
    var sparseIds = (path && typeof path.getVolumeSlotIds === "function")
      ? path.getVolumeSlotIds(total)
      : buildDirectEndpointSparseArray(endpointIds[0], endpointIds[1], total);
    commitVolumePayload({
      volumes: sparseVols.slice(),
      images: sparseImgs.slice(),
      ids: sparseIds.slice(),
      expectedVolumeCount: total
    }, { ready: false });
    // Session owns densified endpoint layout (choose-waypoints densify parity).
    syncSessionVolumesToPath({ pathN: total, seedCatalog: true });
    var backend = preferredManualVolumeBackend();
    selectTrajVolumeBackend(backend);
    trajVolDisplay.loadPayload({
      volumes: (volumeSlots() || sparseVols).slice(),
      images: sparseImgs.slice(),
      expectedVolumeCount: total
    }, { deferRender: true });
    trajVolDisplay.setBackend(backend);
    trajVolDisplay.setChimeraxRendering(false);
    syncDirectModeVolumePendingOverlay();
    updateGenerateVolumesButtonLabel();
    return true;
  }

  function fetchDirectEndpointCatalogVolumes() {
    if (!prepareDirectEndpointCatalogSlots()) return false;
    var backend = preferredManualVolumeBackend();
    if (payloadHasVolumeB64(volumePayload() || {})) {
      applyInteractiveCatalogVolumeDisplay(backend, directEndpointVolumeIds, volumeSlots());
      engageVolumeDisplayFocus();
      return true;
    }
    var endpointIds = directEndpointVolumeIds.slice();
    var total = currentVolumeCount();
    var loadSeq = beginInteractiveVolumeLoad();
    updateGenerateVolumesButtonLabel();
    var sparseMerged = buildDirectEndpointSparseArray(null, null, total);

    function applyEndpointChunk(batchVolumes, endpointIndex, volId) {
      // A Reverse while a reply was out swapped the path's ends: what is in goes with its
      // end, as the Reverse turned the slots, and so does this reply (filed by the ends
      // from before, it put the path from before back in the viewer).
      if (String(directEndpointVolumeIds[0]) === String(endpointIds[1])
          && String(directEndpointVolumeIds[1]) === String(endpointIds[0])
          && String(endpointIds[0]) !== String(endpointIds[1])) {
        endpointIds.reverse();
        sparseMerged.reverse();
      }
      if (endpointIds[endpointIndex] !== volId) endpointIndex = 1 - endpointIndex;
      if (!volId || !batchVolumes || !batchVolumes[volId]) return;
      var slotIndex = endpointIndex === 0 ? 0 : (total > 1 ? total - 1 : 0);
      var entry = batchVolumes[volId];
      if (entry && entry.volume_b64) {
        sparseMerged[slotIndex] = volumeObjectFromBatchEntry(volId, entry, slotIndex);
      }
    }

    // Concurrent endpoint requests so status can advance as each lands while
    // still using multiple request threads (dashboard is threaded=True).
    setInteractiveVolumeLoadStatus(0, endpointIds.length);
    var endpointConcurrency = Math.max(1, Math.min(
      endpointIds.length,
      Math.max(1, Number(MANUAL_VOLUME_PREFETCH_CHUNK) || 4)
    ));
    var nextEndpoint = 0;
    var endpointInFlight = 0;
    var endpointDone = 0;
    var endpointFailed = false;

    function finishEndpoints() {
      if (loadSeq !== interactiveVolumeLoadSeq) return;
      endInteractiveVolumeLoad(loadSeq);
    }

    function onEndpointSettled() {
      endpointInFlight--;
      endpointDone++;
      if (loadSeq !== interactiveVolumeLoadSeq) {
        if (endpointInFlight === 0) finishEndpoints();
        return;
      }
      setInteractiveVolumeLoadStatus(
        loadedManualVolumeCount(sparseMerged),
        endpointIds.length
      );
      if (endpointFailed || endpointDone >= endpointIds.length) {
        if (endpointInFlight === 0) finishEndpoints();
        return;
      }
      pumpEndpoints();
    }

    function pumpEndpoints() {
      if (loadSeq !== interactiveVolumeLoadSeq || endpointFailed) {
        if (endpointInFlight === 0) finishEndpoints();
        return;
      }
      while (endpointInFlight < endpointConcurrency && nextEndpoint < endpointIds.length) {
        (function(endpointIndex) {
          var volId = endpointIds[endpointIndex];
          endpointInFlight++;
          fetchAnalyzeVolumesBatch([volId])
            .then(function(res) {
              if (loadSeq !== interactiveVolumeLoadSeq) return;
              if (!res.ok || !res.j || !res.j.ok) return;
              applyEndpointChunk(res.j.volumes || {}, endpointIndex, volId);
              if (loadedManualVolumeCount(sparseMerged) > 0) {
                // In the viewer selected now (as a load from the cache is).
                backend = currentVolumeRenderBackend();
                applyDirectEndpointCatalogDisplay({
                  ids: endpointIds.slice(),
                  first: sparseMerged[0] ? { volume: sparseMerged[0], image: null } : null,
                  last: sparseMerged[total > 1 ? total - 1 : 0]
                    ? { volume: sparseMerged[total > 1 ? total - 1 : 0], image: null }
                    : null,
                  backend: backend
                });
                if (isInteractiveVolumeBackend(backend)) {
                  applyInteractiveCatalogVolumeDisplay(
                    backend, volumeDisplayIds(), sparseMerged
                  );
                }
              }
            })
            .catch(function(err) { console.error("[cryodrgn] endpoint volume request failed", err); endpointFailed = true; })
            .then(onEndpointSettled);
        })(nextEndpoint++);
      }
      if (endpointIds.length < 1 && endpointInFlight === 0) finishEndpoints();
    }

    pumpEndpoints();
    return true;
  }

  function analyzeVolumeCatalogSelectionActive() {
    return manualVolumeSelectionActive()
      || anchorKmeansVolumeIds.length >= 2
      || (directEndpointPathConfigured() && !hasGeneratedTrajectoryVolumes());
  }

  function manualInterpolationArmed() {
    return manualVolumeSnapActive || manualParticleSnapPathActive || graphTraversalActive;
  }

  function manualDirectSnapActive() {
    return isManualTraversalMode()
      && (manualVolumeSnapActive || manualParticleSnapPathActive)
      && !isGraphTraversalActive()
      && hasAnchorIndices();
  }

  function readManualSnapNPoints() {
    // UI "Points" value is the number of interior points to insert between each
    // consecutive anchor pair (after snapping to nearest particles).
    // - n = 1  => 1 interior point
    // - n = 20 => 20 interior points
    var uiN = parseInt(manualSnapNPointsEl.value, 10);
    if (!Number.isFinite(uiN)) uiN = DEFAULT_MANUAL_TRAJ_N_POINTS;
    uiN = Math.max(1, Math.min(20, uiN));
    return uiN;
  }

  function manualTrajectoryHasInteriorSamples() {
    var path = activeTrajectoryPath();
    if (path && typeof path.hasInteriorSamples === "boolean") {
      // Prefer the path-instance property; fall through for snapped-decode edge cases.
      if (path.hasInteriorSamples) return true;
    }
    // Snapped decode retention still needs the legacy length check when interp
    // flags were cleared but a denser path was kept on purpose.
    function pathAnchorCount() {
      if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
        return anchorIndicesActive.length;
      }
      return manualCatalogAnchorVolIdCount();
    }
    if (manualSnappedDecodePathActive()) {
      var pathLen = manualRetainedSnappedPathLength();
      var nSnapAnchors = pathAnchorCount();
      if (nSnapAnchors >= 2 && pathLen > nSnapAnchors) return true;
      if (pathLen > 2 && pathLen > nSnapAnchors) return true;
      return false;
    }
    if (path) return !!path.hasInteriorSamples;
    var nAnchors = pathAnchorCount();
    if (nAnchors < 2) return false;
    if (trajPlotRows && trajPlotRows.length > nAnchors) return true;
    if (anchorTrajXY && anchorTrajXY.length > nAnchors) return true;
    if (manualInterpTrajectoryCount > nAnchors) return true;
    return false;
  }

  function manualTrajectorySnapFields() {
    if (!isManualTraversalMode() || isGraphTraversalActive()) {
      return {};
    }
    // Only midpoint particle-snap requests carry this flag. Direct-line densify
    // keeps waypoint coordinates and uses continuous latent interpolation.
    if (!manualParticleSnapPathActive) {
      return {};
    }
    return { snap_to_nearest_particles: true };
  }

  function intendedManualAnalyzeVolumeIds() {
    if (!isManualTraversalMode()) {
      if (manualSelectedVolIds.length >= 2) return manualSelectedVolIds.slice();
      if (anchorKmeansVolumeIds.length >= 2) return anchorKmeansVolumeIds.slice();
      return [];
    }
    if (deferManualWaypointVolumeRerender() && !manualInterpolatedCatalogActive()) {
      if (catalogAnchorRenderModeActive()
          && manualSelectedVolIds.length >= 2) {
        return manualSelectedVolIds.slice();
      }
      var pathIds = manualVolumeDisplayIdsForCurrentPath();
      if (pathIds.length >= 2) return pathIds;
      return manualSelectedVolIds.slice();
    }
    if (manualTrajectoryVolumeIds.length >= 2) {
      return manualTrajectoryVolumeIds.slice();
    }
    return manualSelectedVolIds.slice();
  }

  /**
   * Slot identity for a particle plot row: catalog vol id when known, else
   * a stable custom:* key so random / Other points expand the volume slider.
   */
  function manualVolumeSlotIdForPlotRow(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow) || plotRow < 0) return null;
    var byRow = manualMarkersByPlotRow && manualMarkersByPlotRow[plotRow];
    if (byRow && byRow.vol_id && byRow.kind !== "pc") {
      return String(byRow.vol_id);
    }
    for (var i = 0; i < manualSelectedVolIds.length; i++) {
      var marker = manualMarkersByVolId[manualSelectedVolIds[i]];
      if (!marker || marker.kind === "pc") continue;
      if (marker.plot_row != null && Number(marker.plot_row) === plotRow) {
        return String(manualSelectedVolIds[i]);
      }
    }
    return "custom:" + String(plotRow);
  }

  /**
   * True for analyze-catalog volume ids that the ChimeraX batch endpoint accepts.
   * Path / interior slot keys (custom:*, path:*) must use the MRC cache bridge.
   */
  function isAnalyzeCatalogVolumeId(vid) {
    if (vid == null || vid === "") return false;
    var key = String(vid);
    if (key.indexOf("custom:") === 0 || key.indexOf("path:") === 0) return false;
    if (manualMarkersByVolId && manualMarkersByVolId[key]) return true;
    if (manualSelectedVolIds && manualSelectedVolIds.length) {
      for (var i = 0; i < manualSelectedVolIds.length; i++) {
        if (String(manualSelectedVolIds[i]) === key) return true;
      }
    }
    if (anchorKmeansVolumeIds && anchorKmeansVolumeIds.length) {
      for (var ai = 0; ai < anchorKmeansVolumeIds.length; ai++) {
        if (String(anchorKmeansVolumeIds[ai]) === key) return true;
      }
    }
    // Numeric / vol_* style ids from analyze catalogs when markers are not yet
    // hydrated — still reject synthetic path keys above.
    return true;
  }

  /** Ordered volume-slot IDs for the current trajectory path (visit order). */
  function manualVolumeDisplayIdsForCurrentPath() {
    var rows = manualPathRowsForCurrentVolumeSlots();
    if (!rows.length) {
      rows = manualAnchorPlotRowsFromSelection();
    }
    if (!rows || rows.length < 2) {
      // Compact catalog slider only before a live path exists (default PC1 × 10
      // bootstrap). Once path rows exist, slider ticks must follow them.
      var compactCatalogFallback = manualCompactCatalogVolumePathActive();
      if (compactCatalogFallback) {
        return manualSelectedVolIds.map(String);
      }
      return manualSelectedVolIds.length >= 2
        ? manualSelectedVolIds.map(String)
        : [];
    }
    // Prefer selection order only when duplicate plot_rows require one slot per
    // selected volume. Otherwise always follow the live path row order so visit
    // order / Other deselection rematch images by stable slot id.
    var rowsHaveDup = false;
    if (rows && rows.length >= 2) {
      var seenRow = {};
      for (var di = 0; di < rows.length; di++) {
        var rk = String(rows[di]);
        if (seenRow[rk]) { rowsHaveDup = true; break; }
        seenRow[rk] = true;
      }
    }
    if (manualSelectedVolIds.length === rows.length
        && (!manualActiveCustomPlotRows || !manualActiveCustomPlotRows.length)
        && rowsHaveDup) {
      return manualSelectedVolIds.map(String);
    }
    var volsByRow = {};
    manualSelectedVolIds.forEach(function(id) {
      var marker = manualMarkersByVolId[id];
      if (!marker || marker.plot_row == null) return;
      var pr = Number(marker.plot_row);
      if (!isFinite(pr)) return;
      if (!volsByRow[pr]) volsByRow[pr] = [];
      volsByRow[pr].push(String(id));
    });
    var ids = [];
    for (var i = 0; i < rows.length; i++) {
      var row = Number(rows[i]);
      var list = volsByRow[row];
      if (list && list.length) {
        ids.push(list.shift());
      } else {
        ids.push(manualVolumeSlotIdForPlotRow(rows[i]));
      }
    }
    return ids;
  }

  /**
   * Remap existing volume/image slots onto targetIds by identity. Unmatched
   * targets stay null (inactive ticks); previously rendered IDs stay ready.
   */
  function remapManualVolumeSlotsToIds(targetIds) {
    targetIds = (targetIds || []).map(function(id) {
      return id != null && id !== "" ? String(id) : null;
    });
    var oldIds = (volumeDisplayIds() || []).slice();
    var oldVols = (volumeSlots() || []).slice();
    var oldImgs = [];
    if (volumePayload() && Array.isArray(volumeImages())) {
      oldImgs = volumeImages().slice();
    } else if (Array.isArray(trajVolDisplay.chimeraxImages)) {
      oldImgs = trajVolDisplay.chimeraxImages.slice();
    }
    if (volumePayload() && Array.isArray(volumeSlots())
        && (!oldVols.length || !oldVols.some(function(v) { return !!v; }))) {
      oldVols = volumeSlots().slice();
    }
    if (Array.isArray(trajVolDisplay.volumes)
        && (!oldVols.length || !oldVols.some(function(v) { return !!v; }))) {
      oldVols = trajVolDisplay.volumes.slice();
    }
    var used = {};
    var vols = [];
    var imgs = [];
    for (var i = 0; i < targetIds.length; i++) {
      var want = targetIds[i];
      var src = -1;
      if (want) {
        for (var j = 0; j < oldIds.length; j++) {
          if (used[j]) continue;
          if (oldIds[j] != null && String(oldIds[j]) === want) {
            src = j;
            break;
          }
        }
      }
      if (src >= 0) {
        used[src] = true;
        vols.push(oldVols[src] || null);
        imgs.push(oldImgs[src] || null);
      } else {
        vols.push(null);
        imgs.push(null);
      }
    }
    return { volumes: vols, images: imgs, ids: targetIds.slice() };
  }

  function activeAnalyzeVolumeIds() {
    if (isManualTraversalMode()) {
      var expectedSparse = manualInterpolatedCatalogExpectedCount();
      if (expectedSparse > manualSelectedVolIds.length
          && volumeDisplayIds().length === expectedSparse
          && manualInterpolatedCatalogActive()) {
        return volumeDisplayIds().slice();
      }
      if (volumeDisplayIds().length >= 2 && !manualAnalyzeVolumeIdsMismatch()) {
        return volumeDisplayIds().slice();
      }
      if (manualTrajectoryVolumeIds.length >= 2) {
        return manualTrajectoryVolumeIds.slice();
      }
      if (manualSelectedVolIds.length) {
        return manualSelectedVolIds.slice();
      }
    }
    if (directEndpointPathConfigured() && directEndpointVolumeIds.length >= 2) {
      var endpointTotal = currentVolumeCount();
      if (volumeDisplayIds().length === endpointTotal && endpointTotal >= 2) {
        return volumeDisplayIds().slice();
      }
      if (volumePayload() && Array.isArray(volumeDisplayIds())
          && volumeDisplayIds().length === endpointTotal) {
        return volumeDisplayIds().slice();
      }
      return buildDirectEndpointSparseArray(
        directEndpointVolumeIds[0],
        directEndpointVolumeIds[1],
        Math.max(2, endpointTotal)
      );
    }
    if (manualSelectedVolIds.length >= 2) {
      return manualSelectedVolIds.slice();
    }
    if (anchorKmeansVolumeIds.length >= 2) {
      return anchorKmeansVolumeIds.slice();
    }
    return [];
  }

  function manualAnalyzeVolumeIdsMismatch() {
    if (isManualTraversalMode() && manualInterpolatedCatalogActive()) {
      return volumeDisplayIds().length !== manualInterpolatedCatalogExpectedCount();
    }
    var target = intendedManualAnalyzeVolumeIds();
    if (target.length < 2) return volumeDisplayIds().length > 0;
    if (!volumeDisplayIds().length) return true;
    if (target.length !== volumeDisplayIds().length) return true;
    for (var i = 0; i < target.length; i++) {
      if (String(target[i]) !== String(volumeDisplayIds()[i])) return true;
    }
    return false;
  }

  /**
   * After appending waypoints: grow slider slots and rematch existing catalog
   * media by id so PC / kmeans volumes stay decoded. Only new Other / random
   * slots should appear as outstanding decode work.
   */
  function expandManualVolumeDisplayAfterWaypointAppend(opts) {
    opts = opts || {};
    if (expandManualVolumeDisplayAfterWaypointAppend._busy) return;
    expandManualVolumeDisplayAfterWaypointAppend._busy = true;
    try {
    var ids = manualVolumeDisplayIdsForCurrentPath();
    if (ids.length < 2) {
      syncManualVolumeSliderTickLabels();
      return;
    }

    // Capture media BEFORE any Session → legacy sync can overwrite compact
    // catalog arrays with empty expanded slots from appendPlotRows.
    var priorIds = (volumeDisplayIds() || []).slice();
    var priorVols = (volumeSlots() || []).slice();
    var priorImgs = [];
    if (opts.priorSnapshot) {
      if (Array.isArray(opts.priorSnapshot.ids) && opts.priorSnapshot.ids.length) {
        priorIds = opts.priorSnapshot.ids.slice();
      }
      if (Array.isArray(opts.priorSnapshot.vols)) {
        priorVols = opts.priorSnapshot.vols.slice();
      }
      if (Array.isArray(opts.priorSnapshot.imgs)) {
        priorImgs = opts.priorSnapshot.imgs.slice();
      }
    }
    if (!priorImgs.length && volumePayload() && Array.isArray(volumeImages())) {
      priorImgs = volumeImages().slice();
    } else if (!priorImgs.length && Array.isArray(trajVolDisplay.chimeraxImages)) {
      priorImgs = trajVolDisplay.chimeraxImages.slice();
    }
    if (volumePayload() && Array.isArray(volumeSlots())) {
      var payloadVols = volumeSlots();
      for (var pi = 0; pi < payloadVols.length; pi++) {
        if (payloadVols[pi] && !(priorVols[pi] && (priorVols[pi].volume_b64 || priorVols[pi].decoded))) {
          priorVols[pi] = payloadVols[pi];
        }
      }
      if (priorIds.length < 2 && Array.isArray(volumeDisplayIds())
          && volumeDisplayIds().length >= 2) {
        priorIds = volumeDisplayIds().map(String);
      }
    }
    if (priorIds.length < 2 && manualSelectedVolIds && manualSelectedVolIds.length >= 2) {
      priorIds = manualSelectedVolIds.map(String);
    }

    var byIdVol = {};
    var byIdImg = {};
    function remember(id, vol, img) {
      if (id == null || id === "") return;
      var key = String(id);
      if (vol && (vol.volume_b64 || vol.decoded === true) && !byIdVol[key]) {
        byIdVol[key] = vol;
      }
      if (img && !byIdImg[key]) byIdImg[key] = img;
    }
    for (var oi = 0; oi < priorIds.length; oi++) {
      remember(priorIds[oi], priorVols[oi], priorImgs[oi]);
    }
    // Selection-order catalog fallback when display ids drifted.
    if (manualSelectedVolIds && manualSelectedVolIds.length
        && priorVols.some(function(v) { return !!(v && (v.volume_b64 || v.decoded)); })) {
      for (var ci = 0; ci < manualSelectedVolIds.length && ci < priorVols.length; ci++) {
        remember(manualSelectedVolIds[ci], priorVols[ci], priorImgs[ci]);
      }
    }

    var session = ensureTrajectorySession();
    if (session && session.volumes && session.volumes()) {
      var snap = session.volumes().snapshot();
      for (var si = 0; si < (snap.ids || []).length; si++) {
        remember(
          snap.ids[si],
          snap.volumes ? snap.volumes[si] : null,
          snap.images ? snap.images[si] : null
        );
      }
    }

    var vols = ids.map(function(id) {
      return id && byIdVol[String(id)] ? byIdVol[String(id)] : null;
    });
    var imgs = ids.map(function(id) {
      return id && byIdImg[String(id)] ? byIdImg[String(id)] : null;
    });
    // Appended direct-trace points keep the volumes and renders they already
    // had. Those slots often change id, so an id lookup misses them.
    if (opts.priorSnapshot && opts.priorSnapshot.preservePrefix
        && ids.length > priorIds.length && priorIds.length >= 2) {
      var prefixN = priorIds.length;
      for (var px = 0; px < prefixN && px < vols.length; px++) {
        var keptVol = priorVols[px];
        var keptImg = priorImgs[px];
        if (!vols[px] && keptVol && (keptVol.volume_b64 || keptVol.decoded === true)) {
          vols[px] = keptVol;
        }
        if (!imgs[px] && keptImg) imgs[px] = keptImg;
      }
    }

    if (session && session.volumes && session.volumes()
        && typeof session.volumes().replaceSlots === "function") {
      session.volumes().replaceSlots(ids, vols, imgs);
      session.syncVolumeCache();
      snap = session.volumes().snapshot();
      vols = (snap.volumes || vols).slice();
      imgs = (snap.images || imgs).slice();
      ids = (snap.ids && snap.ids.length >= 2) ? snap.ids.slice() : ids;
    } else {
      writeManualTrajectoryVolumeArrays(vols, imgs, ids, ids.length);
    }

    restoreChimeraxRenderingsFromHeap({
      total: ids.length,
      ids: ids,
      allowViewFallback: true
    });
    trajVolDisplay.volumes = vols.slice();
    trajVolDisplay.chimeraxImages = imgs.slice();
    trajVolDisplay.expectedVolumeCount = ids.length;
    while (trajVolDisplay.volumes.length < ids.length) trajVolDisplay.volumes.push(null);
    while (trajVolDisplay.chimeraxImages.length < ids.length) {
      trajVolDisplay.chimeraxImages.push(null);
    }
    // Re-read images after heap restore.
      if (Array.isArray(trajVolDisplay.chimeraxImages)) {
        imgs = trajVolDisplay.chimeraxImages.slice();
        patchVolumePayload({ images: imgs.slice() }, { skipLastPayload: true });
        if (session && session.volumes && session.volumes()
            && typeof session.volumes().replaceSlots === "function") {
          session.volumes().replaceSlots(ids, vols, imgs);
          session.syncVolumeCache();
        }
      }
    syncManualVolumeSliderTickLabels();
    if (!opts.quiet) {
      updateGenerateVolumesButtonLabel();
    }
    } finally {
      expandManualVolumeDisplayAfterWaypointAppend._busy = false;
    }
  }

  function syncManualVolumeSliderTickLabels() {
    trajVolDisplay._syncVolumeNavChrome();
  }

  function volumeCountNoun(n) {
    n = Math.max(0, Math.floor(Number(n)) || 0);
    return n === 1 ? "volume" : "volumes";
  }

  function decodingVolumesBusyMessage(n) {
    n = Math.max(0, Math.floor(Number(n)) || 0);
    if (n > 0) return "Decoding " + n + " " + volumeCountNoun(n) + "\u2026";
    return "Decoding volumes\u2026";
  }

  function renderingVolumesBusyMessage(n) {
    n = Math.max(0, Math.floor(Number(n)) || 0);
    if (n > 0) return "Rendering " + n + " " + volumeCountNoun(n) + "\u2026";
    return "Rendering volumes\u2026";
  }

  function analyzeVolumeChimeraxRenderingStatusMessage(done, total, cpus) {
    done = Math.max(0, parseInt(done, 10) || 0);
    total = Math.max(0, parseInt(total, 10) || 0);
    cpus = Math.max(1, parseInt(cpus, 10) || trajChimeraxCpus || 1);
    var cpuWord = cpus === 1 ? "CPU" : "CPUs";
    return "Rendering " + done + "/" + total + " analyze " + volumeCountNoun(total)
      + " with " + cpus + " " + cpuWord + " using ChimeraX\u2026";
  }

  function trajectoryVolumeChimeraxRenderingStatusMessage(done, total, cpus) {
    done = Math.max(0, parseInt(done, 10) || 0);
    total = Math.max(0, parseInt(total, 10) || 0);
    cpus = Math.max(1, parseInt(cpus, 10) || trajChimeraxCpus || 1);
    var cpuWord = cpus === 1 ? "CPU" : "CPUs";
    return "Rendering " + done + "/" + total + " " + volumeCountNoun(total)
      + " with " + cpus + " " + cpuWord + " using ChimeraX\u2026";
  }

  function syncAnalyzeVolumeChimeraxLoadProgress(done, total, opts) {
    opts = opts || {};
    done = Math.max(0, parseInt(done, 10) || 0);
    total = Math.max(0, parseInt(total, 10) || 0);
    // Active Decode/Render batch size wins over any smaller caller total.
    var batch = activeVolumeJobTotal("chimerax");
    if (batch > 0) total = batch;
    else if (total > 0) setActiveVolumeJobTotal("chimerax", total);
    if (total > 0) done = Math.min(done, total);
    setAnalyzeVolumeLoadStatus(true, {
      done: done,
      total: total,
      cpus: trajChimeraxCpus,
      trajectory: !!opts.trajectory
    });
  }

  function setVolumeViewerJobStatus(msg, busy) {
    // Never suppress an in-flight ChimeraX render status just because VTK
    // volumes are already on the slider (post-Decode). That made Render look
    // like a no-op and raced with progress updates. Same for interactive
    // catalog loads (2D slice / VTK) that stream volumes after the first paint.
    var interactiveLoadBusy = trajectoryInteractiveVolumeLoadInFlight();
    // VTK focus change: a prior slot may still be displayable while the new
    // focused catalog volume is fetching — do not swallow that status.
    var vtkFocusPending = false;
    if (busy && trajVolDisplay.backend === "vtk") {
      var focusIdx = trajVolDisplay.getFocusIndex();
      vtkFocusPending = !trajVolDisplay._volumeReadyAt(focusIdx);
    }
    if (busy && !trajectoryDecodeJobInFlight() && trajectoryHasDisplayableVolumes()
        && !trajectoryChimeraxPipelineInFlight()
        && !trajVolDisplay.chimeraxRendering
        && !interactiveLoadBusy
        && !vtkFocusPending) {
      busy = false;
      msg = "";
    }
    trajVolDisplay.setJobStatus(msg || "", !!busy);
    syncTrajectoryUiBusy();
  }

  function clearVolumeViewerJobStatus() {
    setVolumeViewerJobStatus("", false);
  }

  function setAnalyzeVolumeLoadStatus(on, progress) {
    var msg = "";
    var busy = false;
    if (on) {
      busy = true;
      if (progress && progress.total > 0) {
        msg = progress.trajectory
          ? trajectoryVolumeChimeraxRenderingStatusMessage(
              progress.done, progress.total, progress.cpus
            )
          : analyzeVolumeChimeraxRenderingStatusMessage(
              progress.done, progress.total, progress.cpus
            );
      } else {
        msg = progress && progress.trajectory
          ? renderingVolumesBusyMessage(progress.total || activeVolumeJobTotal("chimerax") || 0)
          : "Loading analyze volumes\u2026";
      }
    }
    setVolumeViewerJobStatus(msg, busy);
  }

  function clearAnalyzeVolumeLoadStatusIfCurrent(gen) {
    if (gen != null && gen !== manualVolumeLoadGeneration) return false;
    setAnalyzeVolumeLoadStatus(false);
    return true;
  }

  function failAnalyzeVolumeLoad(gen, msg) {
    if (gen != null && gen !== manualVolumeLoadGeneration) return;
    setAnalyzeVolumeLoadStatus(false);
    if (msg) setTrajStatus(msg, false);
  }

  function directTraceEndpointCatalogDeferActive() {
    if (!isScatterDirectOrNearestMode() || hasGeneratedTrajectoryVolumes()) return false;
    if (!scatterTrajectoryPathReady() || hasAnchorIndices()) return false;
    return true;
  }

  /**
   * Direct-trace catalog chrome must not auto-start decode/render on mode
   * switch, coords refresh, or backend sync — only the Decode+Render button.
   */
  function directTraceBlocksCatalogAutoRender(opts) {
    opts = opts || {};
    if (opts.force || opts.userInitiated) return false;
    if (!isScatterDirectOrNearestMode()) {
      return false;
    }
    if (hasAnchorIndices()) return false;
    if (hasGeneratedTrajectoryVolumes()) {
      return false;
    }
    if (trajectoryDecodeJobInFlight()) return false;
    if (pendingCombinedRenderAfterDecode) {
      return false;
    }
    if (trajectoryChimeraxJobInFlight()) return false;
    return true;
  }

  function applyDirectTraceCatalogChromeWithoutAutoRender() {
    prepareDirectEndpointCatalogSlots();
    return true;
  }

  /**
   * Direct-trace catalog chrome without discarding volumes already on screen
   * (e.g. endpoint frames carried over from choose-waypoints).
   */
  function applyDirectTraceCatalogChromePreservingDisplay() {
    if (trajectoryHasDisplayableVolumes()
        && syncDirectTraceEndpointVolumesInViewer()) {
      return true;
    }
    return applyDirectTraceCatalogChromeWithoutAutoRender();
  }

  function ensureDirectEndpointVolumeIds() {
    if (directEndpointVolumeIds.length >= 2) return true;
    if (!manualCatalogLoaded) return false;
    var ids = pc1EndpointVolumeIdPair();
    if (ids.length < 2) return false;
    directEndpointVolumeIds = ids.slice();
    return true;
  }

  function prepareDeferredCatalogVolumeChrome() {
    if (isManualTraversalMode()) {
      syncManualVolumeSliderPreview();
      return;
    }
    if (isScatterDirectOrNearestMode() && !hasAnchorIndices()) {
      prepareDirectEndpointCatalogSlots();
      return;
    }
    var ids = activeAnalyzeVolumeIds();
    if (ids.length < 2) return;
    commitVolumePayload({
      volumes: ids.map(function() { return null; }),
      ids: ids.slice(),
      images: ids.map(function() { return null; }),
      expectedVolumeCount: ids.length
    }, { ready: false, skipLastPayload: true });
    var backend = preferredManualVolumeBackend();
    selectTrajVolumeBackend(backend);
    trajVolDisplay.loadPayload({
      volumes: volumeSlots().slice(),
      images: [],
      expectedVolumeCount: ids.length
    }, { deferRender: true });
    trajVolDisplay.setBackend(backend);
    trajVolDisplay.setChimeraxRendering(false);
    syncDirectModeVolumePendingOverlay();
  }

  function syncDirectTraceDeferredVolumeChrome() {
    if (!directTraceEndpointCatalogDeferActive() && !deferManualWaypointVolumeRerender()) return;
    if (directTraceEndpointCatalogDeferActive()) {
      prepareDirectEndpointCatalogSlots();
    } else {
      prepareDeferredCatalogVolumeChrome();
    }
    syncTrajectoryVolumeChrome();
    syncTrajVolBackendChrome();
    updateGenerateVolumesButtonLabel();
  }

  function directTraceCatalogHasInteriorSamples() {
    if (!hasAnchorIndices()) return false;
    var nAnchors = anchorIndicesActive.length;
    if (trajPlotRows && trajPlotRows.length > nAnchors) return true;
    if (anchorTrajXY && anchorTrajXY.length > nAnchors) return true;
    return false;
  }

  function deferManualWaypointVolumeRerender() {
    if (hasGeneratedTrajectoryVolumes()) return false;
    if (isManualTraversalMode()) {
      // Snap / graph armed: never defer. Check these before catalog-active so
      // we cannot recurse through manualCatalogAnchorVolIdCount.
      if (manualVolumeSnapActive || manualParticleSnapPathActive || graphTraversalActive) {
        return false;
      }
      if (manualInterpolatedCatalogActive()) return false;
      if (manualTrajectoryHasInteriorSamples()) return false;
      if (manualPathEndpointsDisplacedFromDefaults()) {
        return false;
      }
      return true;
    }
    if (hasAnchorIndices()
        && (anchorKmeansVolumeIds.length >= 2 || manualSelectedVolIds.length >= 2)) {
      if (directTraceMixedWaypointPathActive()) {
        return false;
      }
      if (directTraceCatalogHasInteriorSamples()) return false;
      return true;
    }
    return false;
  }

  function manualCatalogSelectionDiffersFromDisplay() {
    if (!manualSelectedVolIds || manualSelectedVolIds.length < 2) return false;
    var disp = volumeDisplayIds();
    if (!disp || disp.length !== manualSelectedVolIds.length) return true;
    for (var i = 0; i < manualSelectedVolIds.length; i++) {
      if (String(disp[i]) !== String(manualSelectedVolIds[i])) return true;
    }
    return false;
  }

  function invalidateManualVolumeDisplayForSelectionChangeForce() {
    if (!manualAnalyzeVolumeIdsMismatch() && volumesDisplayReady()
        && !manualCatalogSelectionDiffersFromDisplay()) {
      syncManualVolumeSliderTickLabels();
      return;
    }
    manualVolumeLoadGeneration++;
    manualVolumePrefetchGeneration++;
    manualChimeraxLoadGeneration++;
    setAnalyzeVolumeLoadStatus(false);
    clearVolumeState({ keepGeneratedPayload: hasGeneratedTrajectoryVolumes() });
    if (!hasGeneratedTrajectoryVolumes()) {
      trajVolDisplay.setChimeraxRendering(false);
      syncManualVolumeSliderPreview();
      syncManualVolumeSliderTickLabels();
    }
    if (!hasGeneratedTrajectoryVolumes()
        && isManualTraversalMode()
        && manualSelectedVolIds.length >= 2) {
      alignSessionVolumeSlotsToIds(manualSelectedVolIds.slice());
    }
  }

  function invalidateManualVolumeDisplayForSelectionChange() {
    if (deferManualWaypointVolumeRerender()) {
      if (manualCatalogSelectionDiffersFromDisplay()
          || (manualAnalyzeVolumeIdsMismatch())) {
        invalidateManualVolumeDisplayForSelectionChangeForce();
        syncGenerateVolumesButtonVisibility();
        return;
      }
      clearManualVolumeViewerIfSelectionEmpty();
      ensureManualVolumeViewerOrRenderOption();
      return;
    }
    invalidateManualVolumeDisplayForSelectionChangeForce();
  }

  function preferredAnalyzeVolumeBackend() {
    if (isManualTraversalMode()) return preferredManualVolumeBackend();
    return preferredVolumeBackend();
  }

  function directEndpointTickLabels(total) {
    total = Number(total);
    if (!isFinite(total) || total < 1) return [];
    var labels = [];
    for (var i = 0; i < total; i++) {
      if (trajectoryTickIsDetachedFromParticle(i)
          || (trajectoryMode === "direct"
            && trajectorySlotVolumeInvalidated(i))) {
        labels.push(volumeSliderTrajTickLabel(i));
        continue;
      }
      if (i === 0 && directEndpointVolumeIds.length) {
        labels.push(volumeSliderTickLabelFromVolId(directEndpointVolumeIds[0]) || volumeSliderTrajTickLabel(i));
      } else if (i === total - 1 && directEndpointVolumeIds.length >= 2) {
        labels.push(volumeSliderTickLabelFromVolId(directEndpointVolumeIds[1]) || volumeSliderTrajTickLabel(i));
      } else {
        labels.push(volumeSliderTrajTickLabel(i));
      }
    }
    return labels;
  }

  /**
   * Endpoint catalog ids / PC tick labels are stamped only on direct-trace
   * handoff or trajectory reset — not on coords refresh or volume jobs.
   */
  function shouldRestampDirectTraceEndpointCatalog(opts) {
    opts = opts || {};
    return opts.handoffOrReset === true;
  }

  /**
   * After direct-trace handoff or reset, restamp endpoint catalog ids from the
   * live particle rows at path ends.
   */
  function syncDirectTraceEndpointCatalogFromPath(opts) {
    opts = opts || {};
    if (!shouldRestampDirectTraceEndpointCatalog(opts)) return false;
    if (!isScatterDirectOrNearestMode()) {
      return false;
    }
    if (hasAnchorIndices()) return false;
    var total = currentVolumeCount();
    if (total < 2) return false;
    var rows = trajPlotRows;
    if (!rows || rows.length < total) return false;
    var id0 = manualVolumeSlotIdForPlotRow(rows[0]);
    var idL = manualVolumeSlotIdForPlotRow(rows[total - 1]);
    if (!id0 || !idL) return false;
    directEndpointVolumeIds = [String(id0), String(idL)];
    var path = activeTrajectoryPath();
    if (path && typeof path.setEndpointVolumeIds === "function") {
      path.setEndpointVolumeIds(directEndpointVolumeIds);
    }
    var displayIds = (volumeDisplayIds() || []).slice();
    while (displayIds.length < total) displayIds.push(null);
    displayIds[0] = directEndpointVolumeIds[0];
    displayIds[total - 1] = directEndpointVolumeIds[1];
    patchVolumePayload({
      ids: displayIds,
      expectedVolumeCount: total
    });
    if (opts.syncSession !== false) {
      syncSessionVolumesToPath({
        pathN: total,
        pathXY: editableTrajXY,
        ids: displayIds.slice(),
        seedCatalog: true,
        rematchPath: true
      });
    }
    syncManualVolumeSliderTickLabels();
    return true;
  }

  function trajectoryVolumeExpectedCount() {
    var session = activeTrajectorySession();
    if (session && isManualTraversalMode()) {
      var sessionN = (manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples())
        ? session.sampleCount()
        : session.waypointCount();
      if (Number.isFinite(sessionN) && sessionN >= 2) return sessionN;
    }
    // Mixed PC + Other / random waypoint paths: prefer live polyline length so
    // catalog-only expected counts cannot claim the path is fully covered.
    if (isManualTraversalMode()
        && manualActiveCustomPlotRows
        && manualActiveCustomPlotRows.length > 0) {
      var mixedPathN = latentTrajectoryPointCount();
      if (mixedPathN >= 2) return mixedPathN;
      var mixedIds = slotIdsForActivePath();
      if (mixedIds && mixedIds.length >= 2) return mixedIds.length;
    }
    // Interpolated / snapped paths: always prefer the live polyline length over
    // formula densification or a stale pre-interp catalog slider.
    if (isManualTraversalMode()
        && (manualInterpolatedCatalogActive()
          || manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples())) {
      var livePathN = latentTrajectoryPointCount();
      if (livePathN >= 2) return livePathN;
    }
    if (directEndpointPathConfigured() && !hasGeneratedTrajectoryVolumes()) {
      return currentVolumeCount();
    }
    if (isManualTraversalMode() && manualInterpolatedCatalogActive()) {
      return currentVolumeCount();
    }
    if (volumePayload() && volumeExpectedCount() != null) {
      var fromPayload = Number(volumeExpectedCount());
      if (Number.isFinite(fromPayload) && fromPayload > 0) return Math.floor(fromPayload);
    }
    if (trajVolDisplay.expectedVolumeCount != null) {
      var fromDisplay = Number(trajVolDisplay.expectedVolumeCount);
      if (Number.isFinite(fromDisplay) && fromDisplay > 0) return Math.floor(fromDisplay);
    }
    return currentVolumeCount();
  }

  function volumeSlotImagesFromPayload(payload) {
    payload = payload || {};
    if (Array.isArray(payload.images)) return payload.images.slice();
    if (volumePayload() && payload !== volumePayload()
        && Array.isArray(volumeImages())) {
      return volumeImages().slice();
    }
    if (lastVolumePayload && payload !== lastVolumePayload
        && Array.isArray(lastVolumePayload.images)) {
      return lastVolumePayload.images.slice();
    }
    return [];
  }

  function trajectorySliderSlotCount() {
    var nav = trajVolDisplay._volumeNavCount();
    return Number.isFinite(nav) && nav > 0 ? Math.floor(nav) : 0;
  }

  /**
   * Authoritative path length for Decode/Render debt: prefer the live volume
   * slider tick count so densify (4→12) cannot under-count against inactive ticks.
   */
  function trajectoryDebtPathLength() {
    var sliderN = trajectorySliderSlotCount();
    if (sliderN >= 2) return sliderN;
    // Waypoint tab without two waypoints: no path. (The counts below end in its
    // menu of points to add between two waypoints, and owed that many volumes.)
    if (isManualTraversalMode() && !hasAnchorIndices()
        && manualSelectedVolIds.length
          + (manualActiveCustomPlotRows ? manualActiveCustomPlotRows.length : 0) < 2) {
      return 0;
    }
    var liveN = liveTrajectoryDisplaySlotCount();
    if (liveN >= 2) return liveN;
    var editableN = (editableTrajXY && editableTrajXY.length >= 2)
      ? editableTrajXY.length
      : 0;
    if (editableN >= 2) return editableN;
    var controlN = (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices()))
      ? Math.max(0, Math.floor(Number(currentNPoints())) || 0)
      : 0;
    if (controlN >= 2) return controlN;
    var latentN = latentTrajectoryPointCount();
    if (latentN >= 2) return latentN;
    return Math.max(0, currentVolumeCount() || 0);
  }

  /**
   * Inactive volume-slider ticks. Delegates to Session / Display class invariant:
   * Decode/Render button render count === inactive ticks.
   */
  function trajectoryVolumesInactiveTickCount() {
    var session = activeTrajectorySession();
    if (session) {
      var sessionN = session.renderDebtCount();
      if (Number.isFinite(sessionN)) return Math.max(0, Math.floor(sessionN));
    }
    return trajVolDisplay.inactiveTickCount();
  }

  function catalogAnchorRenderModeActive() {
    // Compact catalog only (e.g. PC1 × 10 before densify / Other). Densify and
    // snap now promote interiors to Other waypoints, so Decode/Render uses the
    // same full-path model as Add-random — never Generate-interiors / Render-anchors.
    if (!isManualTraversalMode() || hasGeneratedTrajectoryVolumes()) return false;
    if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.length > 0) {
      return false;
    }
    if (manualCatalogAnchorVolIdCount() < 2) return false;
    if (manualInterpolationArmed()
        || (manualTrajectoryHasInteriorSamples())) {
      return false;
    }
    return !!(manualCompactCatalogVolumePathActive());
  }

  function directEndpointAnchorRenderModeActive() {
    // Direct-trace counterpart of catalogAnchorRenderModeActive: before Generate,
    // Render targets the two endpoint catalog volumes; Generate covers interiors.
    if (!isScatterDirectOrNearestMode() || hasGeneratedTrajectoryVolumes()) return false;
    if (directTraceMixedWaypointPathActive()) {
      return false;
    }
    if (hasAnchorIndices()) return false;
    if (!directEndpointPathConfigured() && !directTraceEndpointCatalogDeferActive()) {
      return false;
    }
    var pathN = latentTrajectoryPointCount();
    if (pathN < 2) pathN = currentVolumeCount();
    return pathN >= 2;
  }

  /**
   * After Generate on a direct-trace path, interiors live in the MRC cache while
   * endpoints remain analyze-catalog volumes. Cache-only ChimeraX would paint
   * interiors and leave the two endpoint ticks blank — same failure mode as
   * densified waypoints ("Render 10" after a claimed Render 19). Prefer the
   * catalog batch + cache bridge so every slot is filled.
   */
  function directTraceCatalogCacheRenderBridgeActive() {
    if (!isScatterDirectOrNearestMode() || hasAnchorIndices()) return false;
    if (!(hasGeneratedTrajectoryVolumes() && lastTrajectoryVolumeCacheId)) return false;
    return Array.isArray(directEndpointVolumeIds) && directEndpointVolumeIds.length >= 2;
  }

  /**
   * A typed direct-tab anchor that is a k-means centre already has a catalog
   * volume. The decode skips it; the render must still fetch that catalog image
   * and bridge the decoded neighbours from the cache.
   */
  function typedAnchorsNeedKmeansCatalogRender() {
    if (!hasAnchorIndices() || isManualTraversalMode()) return false;
    if (manualSelectedVolIds && manualSelectedVolIds.length) return false;
    if (!anchorIndicesActive || anchorIndicesActive.length < 2) return false;
    var imgs = Array.isArray(trajVolDisplay.chimeraxImages)
      ? trajVolDisplay.chimeraxImages
      : [];
    var pathN = latentTrajectoryPointCount();
    if (!(pathN >= 2)) pathN = anchorIndicesActive.length;
    for (var i = 0; i < pathN; i++) {
      if (!kmeansVolumeIdForPlotRow(anchorRowAtDirectPathSlot(i))) continue;
      var img = i < imgs.length ? imgs[i] : null;
      if (!normalizeChimeraxImageB64(img)) return true;
    }
    return false;
  }

  /**
   * Inactive tick indices for compact catalog (PC1×10) render batches. Keeps
   * Session render indices aligned with catalogAnchorsMissingChimeraxCount when
   * the volume slider has not mounted ticks yet on first paint.
   */
  function manualCompactCatalogDebtModeActive() {
    if (catalogAnchorRenderModeActive()) {
      return true;
    }
    return manualCompactCatalogSelectionActive();
  }

  function catalogAnchorInactiveTickIndices() {
    if (!manualCompactCatalogDebtModeActive()) {
      return null;
    }
    var n = manualSelectedVolIds ? manualSelectedVolIds.length : 0;
    if (n < 2) return null;
    var out = [];
    for (var i = 0; i < n; i++) {
      if (!catalogVolumeChimeraxReadyForId(manualSelectedVolIds[i], i)) out.push(i);
    }
    return out.length ? out : null;
  }

  function catalogVolumeChimeraxReadyForId(volId, slotIndex) {
    if (volId == null || volId === "") return false;
    volId = String(volId);
    slotIndex = Math.floor(Number(slotIndex));
    // Compact catalog: readiness is per slot index, not "this id rendered anywhere".
    if (manualCompactCatalogDebtModeActive()) {
      if (manualSelectedVolIds && slotIndex >= 0 && slotIndex < manualSelectedVolIds.length
          && String(manualSelectedVolIds[slotIndex]) !== volId) {
        return false;
      }
      return trajectorySlotChimeraxReady(slotIndex);
    }
    var dispIds = volumeDisplayIds();
    var imgs = volumeImages() || [];
    if (slotIndex >= 0 && slotIndex < dispIds.length
        && String(dispIds[slotIndex]) === volId) {
      if (imgs[slotIndex]) return true;
      if (trajVolDisplay._chimeraxImageReadyAt(slotIndex)) {
        return true;
      }
    }
    for (var di = 0; di < dispIds.length; di++) {
      if (String(dispIds[di]) !== volId) continue;
      if (imgs[di]) return true;
      if (trajVolDisplay._chimeraxImageReadyAt(di)) {
        return true;
      }
    }
    var session = activeTrajectorySession();
    var vols = session && session.volumes ? session.volumes() : null;
    if (vols && typeof vols.ids === "function") {
      var sessIds = vols.ids() || [];
      for (var si = 0; si < sessIds.length; si++) {
        if (String(sessIds[si]) !== volId) continue;
        if (vols.tickReadyAt(si, "chimerax")) {
          return true;
        }
        if (vols.isRendered(si)) {
          return true;
        }
      }
    }
    var heapKey = chimeraxRenderingHeapKeyForSlot(slotIndex >= 0 ? slotIndex : 0);
    if (heapKey && trajRenderingHeap.getForVolume(volId, heapKey)) return true;
    return false;
  }

  function catalogAnchorsMissingChimeraxCount() {
    var ids = manualSelectedVolIds || [];
    var n = ids.length;
    if (n < 1) return 0;
    if (manualCompactCatalogDebtModeActive()) {
      if (manualCatalogSelectionDiffersFromDisplay()) {
        return n;
      }
      var missingCompact = 0;
      for (var ci = 0; ci < n; ci++) {
        if (!catalogVolumeChimeraxReadyForId(ids[ci], ci)) missingCompact++;
      }
      return missingCompact;
    }
    if (manualCatalogSelectionDiffersFromDisplay()) {
      return n;
    }
    if (manualAnalyzeVolumeIdsMismatch()) {
      return n;
    }
    var pathN = latentTrajectoryPointCount();
    // Densified path with catalog ids on anchor ticks only.
    if (pathN > n && volumeDisplayIds().length === pathN) {
      var missingSparse = 0;
      for (var si = 0; si < pathN; si++) {
        if (!volumeDisplayIds()[si]) continue;
        if (!trajectorySlotChimeraxReady(si)) missingSparse++;
      }
      return missingSparse;
    }
    // Compact catalog slider aligned with selection.
    if (volumeDisplayIds().length === n) {
      var missing = 0;
      for (var i = 0; i < n; i++) {
        if (!trajectorySlotChimeraxReady(i)) missing++;
      }
      return missing;
    }
    // Expanded / mismatched display: none of the catalog anchors have been
    // activated yet on a compact slider — report the full selection.
    if (!volumesDisplayReady()) return n;
    var readyById = {};
    var imgs = (volumePayload() && volumeImages()) || [];
    var dispIds = volumeDisplayIds() || [];
    for (var j = 0; j < dispIds.length; j++) {
      if (dispIds[j] && imgs[j]) readyById[String(dispIds[j])] = true;
    }
    var need = 0;
    for (var k = 0; k < n; k++) {
      if (!readyById[String(ids[k])]) need++;
    }
    return need;
  }

  function prepareCompactCatalogVolumeChromeForRender() {
    var ids = manualSelectedVolIds.slice();
    if (ids.length < 2) return false;
    var pathN = latentTrajectoryPointCount();
    if (pathN < 2) pathN = manualInterpolatedCatalogExpectedCount();
    if (pathN > ids.length && catalogAnchorRenderModeActive()) {
      return ensureCatalogAnchorSparsePathChrome();
    }
    if (volumeDisplayIds().length === ids.length
        && volumePayload()
        && Number(volumeExpectedCount()) === ids.length) {
      return true;
    }
    syncManualVolumeSliderPreview();
    return volumeDisplayIds().length === ids.length;
  }

  function interpolatedInteriorGenerateCount() {
    // Interiors between catalog anchors on the densified path (e.g. 19 − 10 = 9).
    // Only invent the nPoints formula when densify is actually armed / retained;
    // an undensified catalog path (PC1 × 10 after clearing Other) must stay at 0.
    var nAnchors = manualCatalogAnchorVolIdCount();
    if (nAnchors < 2) return 0;
    var pathN = latentTrajectoryPointCount();
    var densifyArmed = !!(manualVolumeSnapActive || manualParticleSnapPathActive
      || (manualInterpolationArmed())
      || (manualTrajectoryHasInteriorSamples()));
    var formulaN = 0;
    formulaN = expectedManualSnapPointCount(nAnchors, readManualSnapNPoints());
    if (densifyArmed && (!pathN || pathN <= nAnchors) && formulaN > nAnchors) {
      pathN = formulaN;
    }
    if (pathN < 2) {
      pathN = densifyArmed ? formulaN : nAnchors;
    }
    if (!densifyArmed && pathN <= nAnchors) return 0;
    return Math.max(0, pathN - nAnchors);
  }

  function trajectoryVolumesToGenerateCount() {
    // Catalog densify used to split Generate (interiors) vs Render (anchors).
    // Densify now promotes interiors to Other waypoints, so outstanding work is
    // always counted on the full path — same as Add-random.
    if (catalogAnchorRenderModeActive()
        && (manualInterpolationArmed()
          || manualInterpolatedCatalogActive()
          || manualTrajectoryHasInteriorSamples())) {
      // Still bound by inactive ticks (Session invariant) when chrome exists.
      var interiorN = interpolatedInteriorGenerateCount();
      var interiorInactive = trajectoryVolumesInactiveTickCount();
      if (interiorInactive > 0) return Math.min(interiorN, interiorInactive);
      return interiorN;
    }
    var pathN = trajectoryDebtPathLength();
    // Direct-trace and choose-waypoints: align Session before reading debt so
    // densified catalog endpoints / anchors count as already decoded.
    if (directEndpointAnchorRenderModeActive()) {
      if (pathN < 2) return 0;
      ensureDirectEndpointVolumeIds();
      var directSession = ensureTrajectorySession();
      var directVols = directSession && directSession.volumes && directSession.volumes();
      var needAlign = !directVols || directVols.slotCount() !== pathN;
      if (!needAlign && directEndpointVolumeIds.length >= 2 && typeof directVols.ids === "function") {
        var liveIds = directVols.ids() || [];
        needAlign = String(liveIds[0] || "") !== String(directEndpointVolumeIds[0])
          || String(liveIds[pathN - 1] || "") !== String(directEndpointVolumeIds[1]);
      }
      if (needAlign) {
        ensureSessionSlotsAlignedToPath(pathN);
      } else {
        markCatalogAvailableSlotsDecodedInSession();
      }
    } else {
      var session = activeTrajectorySession();
      // Align slot count once if needed — never rematch/expand as a side effect of
      // reading the Decode/Render label (that disturbed counts after Reverse).
      if (session && session.volumes && session.volumes()
          && pathN >= 2
          && session.volumes().slotCount() < pathN) {
        ensureSessionSlotsAlignedToPath(pathN);
      }
      if (pathN < 2 && isManualTraversalMode()
          && (manualInterpolatedCatalogActive() || manualInterpolationArmed()
            || manualTrajectoryHasInteriorSamples())) {
        pathN = manualInterpolatedCatalogExpectedCount();
      }
    }
    // Prefer Session joint debt: decode ⊆ inactive ticks by construction.
    var debtSession = activeTrajectorySession();
    if (debtSession
        && trajVolDisplay.tickCount() >= 2) {
      return debtSession.decodeDebtCount();
    }
    if (pathN < 1) return 0;
    // Fallback before display chrome exists: raw missing, then bound by inactive.
    var rawDecode = trajectoryDecodeVolumeIndices(pathN).length;
    var inactiveN = trajectoryVolumesInactiveTickCount();
    if (inactiveN > 0) return Math.min(rawDecode, inactiveN);
    return rawDecode;
  }

  /**
   * Joint Decode/Render button debts from Session (decode ≤ render by construction).
   */
  function trajectoryDecodeRenderDebts() {
    var session = activeTrajectorySession();
    if (session
        && trajVolDisplay.tickCount() >= 2) {
      return session.decodeRenderDebts();
    }
    var decodeN = trajectoryVolumesToGenerateCount();
    var renderN = trajectoryVolumesOutstandingRenderCount();
    if (decodeN == null || !Number.isFinite(decodeN)) decodeN = 0;
    if (renderN == null || !Number.isFinite(renderN)) renderN = 0;
    decodeN = Math.max(0, Math.floor(decodeN));
    renderN = Math.max(0, Math.floor(renderN));
    // Last-resort bound when Session chrome is not ready yet.
    if (decodeN > renderN && renderN > 0) decodeN = renderN;
    return { decode: decodeN, render: renderN };
  }

  function trajectoryVolumesToRenderCount() {
    // Pre-Generate: ChimeraX for catalog waypoints only (PC1 × 10) when the
    // slider is still the compact catalog set.
    if (manualCompactCatalogDebtModeActive()) {
      return catalogAnchorsMissingChimeraxCount();
    }
    // Invariant: render debt matches inactive volume-slider ticks.
    return trajectoryVolumesInactiveTickCount();
  }

  /**
   * Render debt for the combined Decode/Render button. Always equals the
   * number of inactive volume-slider ticks (same readiness chrome).
   */
  function trajectoryVolumesOutstandingRenderCount() {
    return trajectoryVolumesToRenderCount();
  }

  function volumeSliderTrajTickLabel(index) {
    return "traj\nvol" + String(Number(index) + 1);
  }

  function volumeSliderTickLabelFromEntry(entry) {
    if (!entry) return "";
    if (entry.kind === "kmeans") {
      return "Kmeans\nvol" + String(Number(entry.cluster_label) + 1);
    }
    if (entry.kind === "pc") {
      return "PC" + String(entry.pc) + "\nvol" + String(Number(entry.sample_index) + 1);
    }
    return String(entry.id || "");
  }

  function volumeSliderTickLabelFromVolId(volId) {
    var entry = manualCatalogById[volId];
    if (entry) return volumeSliderTickLabelFromEntry(entry);
    var km = /^kmeans:(\d+)$/.exec(String(volId));
    if (km) return "Kmeans\nvol" + String(Number(km[1]) + 1);
    var pc = /^pc(\d+):(\d+)$/.exec(String(volId));
    if (pc) return "PC" + pc[1] + "\nvol" + String(Number(pc[2]) + 1);
    return "";
  }

  var lastVolumePayload = null;
  var bottomVolExpanded = false;
  var _trajVolPopoutSyncLock = false;
  var trajVolPopoutModal = document.getElementById("traj-vol-popout-modal");
  var trajVolExpandedHost = document.getElementById("traj-vol-expanded-host");
  var btnTrajVolDockBelow = document.getElementById("btn-traj-vol-dock-below");

  function hasGeneratedTrajectoryVolumes() {
    return !!lastTrajectoryVolumeCacheId && generatedTrajectoryVolumeCount > 0;
  }

  function decodedTrajectoryVolumesVisible() {
    if (!hasVolumeFocusDisplay()) return false;
    if (hasGeneratedTrajectoryVolumes()) return true;
    if (!scatterTrajectoryPathReady() && !hasAnchorIndices()) return false;
    var expected = Number(trajVolDisplay.expectedVolumeCount);
    if (!Number.isFinite(expected) || expected < 1) {
      expected = currentVolumeCount();
    }
    if (expected < 1) return false;
    var backend = volumeDisplayBackendActive();
    if (backend === "chimerax") {
      return !!trajVolDisplay.hasChimeraxImages();
    }
    if (backend === "vtk") {
      return !!trajVolDisplay.hasInteractiveVolumes();
    }
    return false;
  }

  function updateTrajectoryScatterPlotStatus(opts) {
    opts = opts || {};
    if (!plotStatus) return;
    if (trajectoryVolumeFetchInFlight && !opts.forceClearGenerating) return;
    if (hasAnchorIndices() || isManualTraversalMode()) {
      if (decodedTrajectoryVolumesVisible() || hasGeneratedTrajectoryVolumes()) {
        plotStatus.textContent = "Index trajectory — adjust selection or change axes to edit.";
      }
      return;
    }
    if (decodedTrajectoryVolumesVisible() || hasGeneratedTrajectoryVolumes()) {
      if (startXY && endXY) {
        plotStatus.textContent = "Showing trajectory between "
          + fmtXY(startXY) + " and " + fmtXY(endXY)
          + " — drag the Start / End handles to adjust.";
      } else {
        plotStatus.textContent = "";
      }
      return;
    }
    if (scatterTrajectoryPathReady() && isScatterDirectOrNearestMode()) {
      plotStatus.textContent = "Latent z ready — press Generate to decode volumes.";
    }
  }

  // --- Volume job busy state (single source of truth) -----------------------

  function _trajectorySessionPipeline() {
    var session = activeTrajectorySession();
    return session && session._pipeline ? session._pipeline : null;
  }

  /** VTK / generate decode step in flight. */
  function trajectoryDecodeJobInFlight() {
    if (trajectoryVolumeFetchInFlight) return true;
    var pipe = _trajectorySessionPipeline();
    return !!(pipe && pipe.isDecoding && pipe.isDecoding());
  }

  /** Live ChimeraX render pipeline (session / view-rerender), not display flags. */
  function trajectoryChimeraxPipelineInFlight() {
    if (trajectoryChimeraxViewRerenderInFlight) return true;
    var pipe = _trajectorySessionPipeline();
    return !!(pipe && pipe.isRendering && pipe.isRendering());
  }

  /** ChimeraX render, catalog gallery, or view-rerender in flight. */
  function trajectoryChimeraxJobInFlight() {
    return trajectoryChimeraxPipelineInFlight()
      || !!trajVolDisplay.chimeraxRendering;
  }

  /** Any volume decode or ChimeraX job in flight. */
  function trajectoryVolumeJobInFlight() {
    return trajectoryDecodeJobInFlight() || trajectoryChimeraxJobInFlight();
  }

  /** Decode/Render action must stay blocked (includes pending combined render). */
  function trajectoryVolumeActionBusy() {
    return trajectoryVolumeJobInFlight()
      || !!pendingCombinedRenderAfterDecode
      || (trajectoryInteractiveVolumeLoadInFlight());
  }

  /** Drop orphaned ``chimeraxRendering`` when no backing job exists. */
  function reconcileChimeraxRenderingFlag() {
    if (trajVolDisplay.chimeraxRendering
        && !trajectoryChimeraxPipelineInFlight()) {
      trajVolDisplay.setChimeraxRendering(false);
      clearVolumeViewerJobStatus();
    }
    // Catalog gallery prefetch uses setActiveVolumeJobTotal for progress only —
    // clear a stale chimerax batch so it cannot block Decode/Render.
    if (!trajectoryChimeraxPipelineInFlight()
        && !trajVolDisplay.chimeraxRendering
        && activeVolumeJobTotal("chimerax") > 0
        && activeVolumeJob
        && activeVolumeJob.phase === "chimerax") {
      endActiveVolumeJob();
    }
  }

  function finishActiveTrajectoryVolumeJobUI(opts) {
    opts = opts || {};
    updateTrajectoryScatterPlotStatus(opts);
    syncGenerateVolumesButtonVisibility();
  }

  function canUseVtkOrChimeraxBackend() {
    return hasGeneratedTrajectoryVolumes()
      || volumesDisplayReady()
      || analyzeVolumeCatalogSelectionActive()
      || scatterTrajectoryPathReady();
  }

  function defaultVolumeBackend() {
    return "chimerax";
  }

  function preferredVolumeBackend() {
    if (volumeBackendUserSet) {
      return currentVolumeRenderBackend();
    }
    return defaultVolumeBackend();
  }

  function preferredManualVolumeBackend() {
    return preferredVolumeBackend();
  }

  function scatterTrajectoryPathReady() {
    if (isManualTraversalMode()) return false;
    if (hasAnchorIndices()) return true;
    return !!(startXY && endXY);
  }

  function isScatterDirectOrNearestMode() {
    if (isManualTraversalMode() || hasAnchorIndices()) return false;
    return trajectoryMode === "direct" || trajectoryMode === "nearest";
  }

  function shouldAutoGenerateTrajectoryVolumes() {
    if (isManualTraversalMode()) return false;
    if (isScatterDirectOrNearestMode()) return false;
    if (hasAnchorIndices()) return false;
    if (!scatterTrajectoryPathReady()) return false;
    if (volumeBackendUserSet && currentVolumeRenderBackend() === "slice") return false;
    var backend = preferredVolumeBackend();
    return backend === "chimerax" || backend === "vtk";
  }

  function shouldTriggerVolumeGenerationOnBackendSwitch() {
    if (analyzeVolumeCatalogSelectionActive()) return false;
    if (lastTrajectoryVolumeCacheId) return false;
    if (isScatterDirectOrNearestMode()) return false;
    return scatterTrajectoryPathReady();
  }

  function payloadHasVolumeB64(payload) {
    var vols = payload && payload.volumes;
    if (!vols || !vols.length) return false;
    for (var i = 0; i < vols.length; i++) {
      if (vols[i] && vols[i].volume_b64) return true;
    }
    return false;
  }

  function resetVtkNavigationCamera() {
    trajVolDisplay.resetVtkNavigationCamera();
  }

  var volumeCacheFetchInFlight = false;

  function fetchTrajectoryVolumesFromCache(backend) {
    if (!lastTrajectoryVolumeCacheId) return false;
    backend = String(backend || currentVolumeRenderBackend()).toLowerCase();
    if (backend !== "vtk" && backend !== "slice") return false;
    var myCacheFetch = ++volumeCacheFetchGen;
    volumeCacheFetchInFlight = true;
    // Hold Decode/Render on "Decoding…" while MRC blobs hydrate — otherwise
    // residual inactive ticks flash as "Decode and render N volumes".
    trajectoryVolumeFetchInFlight = true;
    syncTrajectoryUiBusy();
    updateGenerateVolumesButtonLabel();
    var cacheN = generatedTrajectoryVolumeCount > 0
      ? generatedTrajectoryVolumeCount
      : (latentTrajectoryPointCount());
    setVolumeViewerJobStatus(
      cacheN === 1
        ? "Loading volume from cache\u2026"
        : "Loading volumes from cache\u2026",
      true
    );
    function finishCacheFetchBusy() {
      if (myCacheFetch !== volumeCacheFetchGen) return;
      volumeCacheFetchInFlight = false;
      trajectoryVolumeFetchInFlight = false;
      syncTrajectoryUiBusy();
      updateGenerateVolumesButtonLabel();
    }
    // A reply carries the volumes that fit one string of the browser's: the rest are
    // asked for from where it ends ("next"), one reply after the other, and put
    // together. The first request names no "first".
    var cacheId = lastTrajectoryVolumeCacheId;
    function cachedVolumesFrom(first, got) {
      var body = {
        volume_cache_id: cacheId,
        volumes_from_cache: true,
        render_backend: backend
      };
      if (first > 0) body.first = first;
      return fetch(pageCfg.urls.apiTrajectoryVolumes, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body)
      })
        .then(jsonReply)
        .then(function(res) {
          if (myCacheFetch !== volumeCacheFetchGen) return res;
          if (!res.ok || !res.j || !res.j.ok) return res;
          var volumes = got.volumes.concat(res.j.volumes || []);
          var slots = (got.slots && Array.isArray(res.j.slot_indices))
            ? got.slots.concat(res.j.slot_indices)
            : null;
          var next = Math.floor(Number(res.j.next));
          if (res.j.next != null && Number.isFinite(next) && next > first) {
            setVolumeViewerJobStatus(
              "Loading volumes from cache\u2026 " + volumes.length + "/" + res.j.total,
              true
            );
            return cachedVolumesFrom(next, { volumes: volumes, slots: slots });
          }
          res.j.volumes = volumes;
          if (slots) {
            res.j.slot_indices = slots;
          } else {
            delete res.j.slot_indices;
          }
          return res;
        });
    }
    cachedVolumesFrom(0, { volumes: [], slots: [] })
      .then(function(res) {
        if (myCacheFetch !== volumeCacheFetchGen) return;
        // Shown in the viewer selected now: the slice and 3-D viewers show the same
        // volumes, ChimeraX none of them.
        backend = currentVolumeRenderBackend();
        if (!isInteractiveVolumeBackend(backend)) {
          cancelTrajectoryVolumeCacheFetch();
          return;
        }
        if (!res.ok || !res.j || !res.j.ok) {
          var errText = (res.j && res.j.error) || "Could not load cached volumes.";
          setTrajFailure(errText);
          // The load's flag goes down before the badge is cleared (which reads it), and
          // the panel goes to the viewer chosen, with what the page has: a viewer switch
          // left the previous viewer there, waiting for these volumes.
          finishCacheFetchBusy();
          applySessionVolumeDisplay();
          clearVolumeViewerJobStatus();
          // The load asked for the decode attached: a load of one taken off since is
          // dropped (above) or was cancelled.
          forgetDecodeWhoseCacheIsGone(res.j, lastTrajectoryVolumeCacheId);
          return;
        }
        // Partial-decode caches are dense; remap onto path slots via API
        // slot_indices or the decode job's remembered subset indices.
        var cacheVols = Array.isArray(res.j.volumes) ? res.j.volumes : [];
        var slotMap = cacheReplySlotIndices(res.j, cacheVols.length);
        if (slotMap) res.j.slot_indices = slotMap;
        if (slotMap && slotMap.length === cacheVols.length) {
          for (var cvi = 0; cvi < cacheVols.length; cvi++) {
            if (!cacheVols[cvi]) continue;
            var mappedSlot = Math.floor(Number(slotMap[cvi]));
            if (Number.isFinite(mappedSlot) && mappedSlot >= 0) {
              cacheVols[cvi].index = mappedSlot;
            }
          }
        }
        applyVolumePayloadDisplay(res.j, backend);
        var pathReadyN = (latentTrajectoryPointCount()) || (res.j.volumes || []).length;
        setGeneratedVolumesState(
          String(res.j.volume_cache_id || lastTrajectoryVolumeCacheId),
          pathReadyN
        );
        var displayReady = 0;
        if (Array.isArray(trajVolDisplay.volumes)) {
          for (var dri = 0; dri < trajVolDisplay.volumes.length; dri++) {
            if (trajVolDisplay.volumes[dri] && trajVolDisplay.volumes[dri].volume_b64) {
              displayReady++;
            }
          }
        }
        setTrajStatus(
          (displayReady || (res.j.volumes || []).length) + " volumes ready.",
          false
        );
        clearVolumeViewerJobStatus();
        finishCacheFetchBusy();
        if (backend === "vtk"
            && Array.isArray(trajVolDisplay.volumes)) {
          CryoVolume3dUtils.prewarmPlot3dVolumes(trajVolDisplay.volumes);
        }
      })
      .catch(function(err) {
        if (myCacheFetch !== volumeCacheFetchGen) return;
        console.error("[cryodrgn] cached volume request failed", err);
        setTrajStatus("Cached volume request failed.", false);
        finishCacheFetchBusy();
        applySessionVolumeDisplay();
        clearVolumeViewerJobStatus();
      });
    return true;
  }

  /** Stop the load from the cache in progress: its reply is dropped, and its busy state
   * and "Loading volumes from cache…" end now instead of at the reply. */
  function cancelTrajectoryVolumeCacheFetch() {
    if (!volumeCacheFetchInFlight) return false;
    volumeCacheFetchGen++;
    volumeCacheFetchInFlight = false;
    trajectoryVolumeFetchInFlight = false;
    clearVolumeViewerJobStatus();
    syncTrajectoryUiBusy();
    updateGenerateVolumesButtonLabel();
    return true;
  }

  function syncTrajectoryVolumeChrome() {
    if (trajectoryVolumeFetchInFlight) return;
    if (hasGeneratedTrajectoryVolumes() && lastVolumePayload) {
      applyVolumePayloadDisplay(lastVolumePayload, currentVolumeRenderBackend());
      return;
    }
    if (shouldPreserveAnalyzeVolumeDisplayOnCoordsRefresh()) {
      var preserveCount = volumeNavDisplayCount();
      if (directEndpointPathConfigured() && !hasGeneratedTrajectoryVolumes()) {
        preserveCount = currentVolumeCount();
      }
      var catalogPayload = volumePayload();
      if (catalogPayload && catalogPayload.expectedVolumeCount !== preserveCount) {
        patchVolumePayload({ expectedVolumeCount: preserveCount }, { skipLastPayload: true });
      }
      if (directEndpointPathConfigured() && !hasGeneratedTrajectoryVolumes()) {
        syncManualInterpolatedVolumeCatalogForCount({ forceExpand: true });
      }
      if (trajectoryChimeraxJobInFlight()) return;
      if (directEndpointCatalogDisplayActive()) {
        if (directTraceBlocksCatalogAutoRender()) {
          applyDirectTraceCatalogChromePreservingDisplay();
          syncDirectModeVolumePendingOverlay();
          return;
        }
        applyManualAnalyzeVolumeDisplay(currentVolumeRenderBackend());
        syncDirectModeVolumePendingOverlay();
        return;
      }
      trajVolDisplay.setChimeraxRendering(false);
      trajVolDisplay.setIncompleteVolumeOverlay(false);
      clearVolumeViewerJobStatus();
      return;
    }
    var backend = preferredVolumeBackend();
    var expectedCount = currentVolumeCount();
    if (isManualTraversalMode()) {
      var selN = manualAnchorPlotRowsFromSelection().length;
      if (selN < 2) {
        if (!hasGeneratedTrajectoryVolumes()) clearManualAnalyzeVolumeDisplay();
        return;
      }
      expectedCount = selN;
    } else if (anchorKmeansVolumeIds.length >= 2) {
      expectedCount = anchorKmeansVolumeIds.length;
    } else if (!scatterTrajectoryPathReady()) {
      return;
    }
    if (isScatterDirectOrNearestMode() && !hasGeneratedTrajectoryVolumes()) {
      if (directEndpointCatalogDisplayActive()) {
        if (directTraceBlocksCatalogAutoRender()) {
          applyDirectTraceCatalogChromePreservingDisplay();
          syncDirectModeVolumePendingOverlay();
          return;
        }
        applyManualAnalyzeVolumeDisplay(currentVolumeRenderBackend());
        syncDirectModeVolumePendingOverlay();
        return;
      }
      selectTrajVolumeBackend(backend);
      trajVolDisplay.loadPayload({
        volumes: [],
        images: [],
        expectedVolumeCount: expectedCount
      }, { deferRender: true });
      trajVolDisplay.setBackend(backend);
      trajVolDisplay.setChimeraxRendering(false);
      syncDirectModeVolumePendingOverlay();
      return;
    }
    selectTrajVolumeBackend(backend);
    trajVolDisplay.loadPayload({
      volumes: [],
      images: [],
      expectedVolumeCount: expectedCount
    }, { deferRender: true });
    trajVolDisplay.setBackend(backend);
    trajVolDisplay.setChimeraxRendering(false);
    // Nothing is decoded from here: "Decoding…" is said by a decode when it starts.
    clearVolumeViewerJobStatus();
  }


  function maybeAutoGenerateTrajectoryVolumes() {
    if (!shouldAutoGenerateTrajectoryVolumes()) return;
    if (currentVolumeRenderBackend() !== preferredVolumeBackend()) {
      selectTrajVolumeBackend(preferredVolumeBackend());
    }
    generateTrajectory();
  }

  function finishTrajectoryVolumeJob(jobId) {
    if (jobId && jobId === activeVolumeJobId) {
      stopDecodeProgressPoll();
      stopVolumePartialPoll();
      activeVolumeJobId = null;
      endActiveVolumeJob();
      clearVolumeViewerJobStatus();
    }
  }

  /**
   * Sole in-flight volume-job batch size, keyed by phase ("decode" for the
   * VTK decode step, "chimerax" for the render step). Every "N volumes"
   * progress / loading message for a phase must read this one frozen number
   * for that phase — never recompute it from catalog ids, live Session debt,
   * or missing-path scans while the job is active. Replaces three previously
   * separate, always-identically-assigned decode counters plus the earlier
   * render-only batch counter (activeDecodeJobVolumeCount /
   * activeVolumeJobDecodeScope / activeRenderBatchCount).
   */
  var activeVolumeJob = null;

  function activeRenderBatchIndices() {
    if (activeVolumeJob && activeVolumeJob.phase === "chimerax"
        && Array.isArray(activeVolumeJob.indices)) {
      return activeVolumeJob.indices.slice();
    }
    return null;
  }

  /**
   * True when the in-flight batch re-renders slots that already have ChimeraX
   * frames (view/iso/full-path). First-pass renders of new inactive ticks
   * stay "Rendering", not "Re-rendering".
   */
  function chimeraxProgressSaysRerender(opts, batchIndices, existingImages) {
    opts = opts || {};
    if (opts.rerenderAll || opts.forceAll) return true;
    batchIndices = batchIndices
      || (opts.indices && opts.indices.length ? opts.indices : null)
      || (activeRenderBatchIndices())
      || [];
    if (!Array.isArray(batchIndices)) batchIndices = [];
    if (!batchIndices.length) return false;
    existingImages = existingImages || [];
    if (Array.isArray(trajVolDisplay.chimeraxImages)
        && !existingImages.length) {
      existingImages = trajVolDisplay.chimeraxImages;
    } else if (!existingImages.length && volumePayload() && volumeImages()) {
      existingImages = volumeImages();
    }
    for (var i = 0; i < batchIndices.length; i++) {
      var idx = Math.floor(Number(batchIndices[i]));
      if (!Number.isFinite(idx) || idx < 0) continue;
      if (normalizeChimeraxImageB64(
          idx < existingImages.length ? existingImages[idx] : null
        )) {
        return true;
      }
    }
    return false;
  }

  function beginActiveVolumeJob(phase, nOrIndices, viewSnap) {
    var indices = Array.isArray(nOrIndices) ? nOrIndices.slice() : null;
    var n = indices
      ? indices.length
      : Math.max(0, Math.floor(Number(nOrIndices)) || 0);
    phase = String(phase || "decode");
    if (activeVolumeJob && activeVolumeJob.phase === phase) {
      n = Math.max(n, activeVolumeJob.total);
      if (!indices && Array.isArray(activeVolumeJob.indices)) {
        indices = activeVolumeJob.indices.slice();
      }
    }
    activeVolumeJob = { phase: phase, total: n };
    if (indices && indices.length) activeVolumeJob.indices = indices;
    if (phase === "chimerax") {
      // Freeze view/iso with the batch so catalog chunks and the cache bridge
      // cannot pick up mid-flight rotation changes. Pass viewSnap to force a
      // fresh capture (user-driven rotate / matrix apply).
      beginActiveRenderViewBatch(viewSnap || null);
    }
    return n;
  }

  /** Batch total for ``phase`` (any active job when ``phase`` is omitted). */
  function activeVolumeJobTotal(phase) {
    if (!activeVolumeJob) return 0;
    if (phase && activeVolumeJob.phase !== phase) return 0;
    return activeVolumeJob.total;
  }

  /**
   * Adopt ``total`` for ``phase`` without the view/iso freeze side effect of
   * ``beginActiveVolumeJob``. For callers (e.g. analyze-catalog gallery load
   * progress) that only need the shared batch-size bookkeeping and have no
   * matching "job ended" call to release a freeze — starting one here would
   * leak into the next real render batch.
   */
  function setActiveVolumeJobTotal(phase, total) {
    total = Math.max(0, Math.floor(Number(total)) || 0);
    if (total < 1) return 0;
    activeVolumeJob = { phase: String(phase || "decode"), total: total };
    return total;
  }

  function endActiveVolumeJob() {
    activeVolumeJob = null;
    endActiveRenderViewBatch();
  }

  /**
   * Frozen ChimeraX view/iso for the in-flight render batch. All frames in the
   * batch must use this snapshot (Session / Display ownership).
   */
  var activeRenderViewSnapshot = null;

  function captureChimeraxViewSnapshot(firstAsked) {
    var vm = (chimeraxViewMatrixForRender() || "");
    var turns = (chimeraxViewTurnsForRender() || []);
    // A render's level follows the path's first point as it is now: the page can change
    // its path after the slots it loaded last (a Reverse turns the selection after them).
    // firstAsked: the volume the render's first request begins with, for a catalog render.
    trajVolDisplay.refreshIsoSamplesFromVolumes(true, firstAsked);
    var iso = chimeraxIsoLevelForRender();
    var viewKey = "default";
    if (vm) {
      var mk = normalizeChimeraxViewMatrixKey(vm);
      if (mk) viewKey = "m:" + mk;
    } else if (turns && turns.length) {
      viewKey = "t:" + normalizeViewTurnsKey(turns);
    }
    var isoKey = "iso:auto";
    if (iso != null && Number.isFinite(Number(iso))) {
      isoKey = "iso:" + Number(iso).toFixed(4);
    }
    return {
      view_matrix: vm ? String(vm) : "",
      view_turns: Array.isArray(turns) ? turns.slice() : [],
      viewKey: viewKey,
      isoKey: isoKey,
      iso_level: iso != null && Number.isFinite(Number(iso)) ? Number(iso) : null
    };
  }

  function beginActiveRenderViewBatch(snap) {
    // Keep an already-frozen batch unless the caller supplies an explicit snap
    // (e.g. user-driven rotate re-render).
    if (!snap && activeRenderViewSnapshot) return activeRenderViewSnapshot;
    activeRenderViewSnapshot = snap || captureChimeraxViewSnapshot();
    trajVolDisplay.beginChimeraxViewBatch(activeRenderViewSnapshot);
    syncTrajChimeraxViewControls();
    return activeRenderViewSnapshot;
  }

  function activeRenderViewBatch() {
    if (activeRenderViewSnapshot) return activeRenderViewSnapshot;
    var fromDisplay = trajVolDisplay.chimeraxViewBatchSnapshot();
    if (fromDisplay) return fromDisplay;
    return null;
  }

  function endActiveRenderViewBatch() {
    activeRenderViewSnapshot = null;
    trajVolDisplay.endChimeraxViewBatch();
    syncTrajChimeraxViewControls();
  }

  function appendChimeraxViewPayloadFields(payload, snap) {
    payload = payload || {};
    snap = snap || activeRenderViewBatch();
    if (!snap) snap = captureChimeraxViewSnapshot();
    return trajVolDisplay.applyChimeraxViewToPayload(payload, snap);
  }

  function trajectoryRenderProgressVolumeCount(opts) {
    opts = opts || {};
    var active = activeVolumeJobTotal("chimerax");
    if (active > 0) return active;
    // Combined Decode+Render: keep the button's render debt even before
    // onRenderStart freezes activeVolumeJob (and after heap fills some slots).
    if (typeof pendingCombinedRenderBatchTotal === "number"
        && pendingCombinedRenderBatchTotal > 0) {
      return pendingCombinedRenderBatchTotal;
    }
    if (Array.isArray(opts.indices) && opts.indices.length) {
      return opts.indices.length;
    }
    if (opts.nVolumes != null) {
      var explicit = Math.max(0, Math.floor(Number(opts.nVolumes)) || 0);
      if (explicit > 0) return explicit;
    }
    var session = activeTrajectorySession();
    if (session) {
      var debt = session.renderDebtCount();
      if (Number.isFinite(debt) && debt > 0) return Math.floor(debt);
    }
    var renderN = trajectoryVolumesToRenderCount();
    if (Number.isFinite(renderN) && renderN > 0) return Math.floor(renderN);
    return 0;
  }

  /**
   * Total for the volume job's progress message. ``phase`` (the server's own
   * live-reported phase for this poll tick, when known) decides which of the
   * decode/render batch totals applies — never the poll's frozen start-time
   * ``defaults`` alone, so a total can't disagree with the phase the message
   * text was just formatted for.
   */
  function volumeJobScopedTotal(defaults, phase) {
    defaults = defaults || {};
    var renderPhase = phase
      ? (phase === "chimerax" || phase === "pipeline")
      : (defaults.initialPhase === "chimerax" || !!defaults.rerender);
    if (renderPhase) {
      var active = activeVolumeJobTotal("chimerax");
      if (active > 0) return active;
      if (Array.isArray(defaults.indices) && defaults.indices.length) {
        return defaults.indices.length;
      }
      if (defaults.nVolumes != null) {
        var renderDefault = Math.max(0, parseInt(defaults.nVolumes, 10) || 0);
        if (renderDefault > 0) return renderDefault;
      }
      return trajectoryRenderProgressVolumeCount({});
    }
    var decodeTotal = activeVolumeJobTotal("decode");
    if (decodeTotal > 0) return decodeTotal;
    if (defaults.nVolumes != null) {
      var scoped = Math.max(0, parseInt(defaults.nVolumes, 10) || 0);
      if (scoped > 0) return scoped;
    }
    if (trajectoryVolumeFetchInFlight) {
      var tickCount = trajectoryVolumesToGenerateCount();
      if (Number.isFinite(tickCount) && tickCount > 0) return tickCount;
    }
    return 0;
  }

  function onTrajectoryPathCoordsReady() {
    try {
    if (isManualTraversalMode()) return;
    if (finishAnchorPathOrderVolumePreserveIfPending()) {
      if (hasAnchorIndices() && analyzeVolumeCatalogFullyCoversPath()) {
        setTrajStatus("Anchor path and volumes ready.", false);
      } else {
        setTrajStatus("Selection and volumes ready.", false);
      }
      return;
    }
    if (refreshPreservedAnalyzeVolumeDisplay()) {
      if (hasAnchorIndices() && analyzeVolumeCatalogFullyCoversPath()) {
        setTrajStatus("Anchor path and volumes ready.", false);
      } else {
        setTrajStatus("Selection and volumes ready.", false);
      }
      return;
    }
    if (trajectoryVolumeFetchInFlight) return;
    if (hasGeneratedTrajectoryVolumes()) {
      // Path length may have changed (insert / nPoints) while volumes exist —
      // keep the slider aligned even though decode cache is preserved.
      if (isScatterDirectOrNearestMode()) {
        var liveN = latentTrajectoryPointCount();
        var controlN = currentNPoints();
        var displayN = (trajVolDisplay.expectedVolumeCount != null)
          ? Math.floor(Number(trajVolDisplay.expectedVolumeCount)) || 0
          : 0;
        var targetN = Math.max(liveN, controlN);
        var mismatch = directTraceUi.pathDisplayLengthMismatch(targetN, displayN);
        if (mismatch || (targetN >= 2 && displayN >= 1 && targetN !== displayN)) {
          syncDirectTraceVolumeChromeAfterPathMutation({
            forceExpand: true,
            alignControls: false,
            pathN: targetN,
            redraw: false
          });
        } else if (directTraceHasInvalidatedVolumeSlots()) {
          syncDirectTraceEndpointVolumesInViewer({ pathN: targetN });
          syncManualVolumeSliderTickLabels();
        } else {
          // Counts match — still refresh labels (nearest particle rows, etc.).
          syncManualVolumeSliderTickLabels();
        }
      }
      syncTrajVolBackendChrome();
      syncGenerateVolumesButtonVisibility();
      return;
    }
    syncTrajectoryVolumeChrome();
    syncTrajVolBackendChrome();
    syncGenerateVolumesButtonVisibility();
    syncDirectModeVolumePendingOverlay();
    if (shouldAutoGenerateTrajectoryVolumes()) {
      maybeAutoGenerateTrajectoryVolumes();
      return;
    }
    if (hasAnchorIndices()) {
      if (deferManualWaypointVolumeRerender()) {
        prepareDeferredCatalogVolumeChrome();
      }
      if (analyzeVolumeCatalogFullyCoversPath()) {
        setTrajStatus("Anchor path and volumes ready.", false);
      } else {
        setTrajStatus("Anchor path ready — press Generate to load volumes.", false);
      }
      updateGenerateVolumesButtonLabel();
      return;
    }
    if (isScatterDirectOrNearestMode()) {
      // Do not forceExpand when volumes are already on the slider (nearest↔direct
      // mode switch). Reseating Session→loadPayload cleared rendered interiors.
      if (hasGeneratedTrajectoryVolumes()
          || (decodedTrajectoryVolumesVisible())
          || (trajectoryHasDisplayableVolumes())) {
        if (directTraceHasInvalidatedVolumeSlots()) {
          syncDirectTraceEndpointVolumesInViewer();
        } else {
          rehydrateTrajectoryVolumeDisplayFromSession({ forceSync: true });
        }
        syncManualVolumeSliderTickLabels();
        syncTrajVolBackendChrome();
        syncGenerateVolumesButtonVisibility();
        syncDirectModeVolumePendingOverlay();
        updateGenerateVolumesButtonLabel();
        return;
      }
      syncDirectTraceVolumeChromeAfterPathMutation({
        forceExpand: true,
        redraw: false
      });
      setTrajStatus("Latent z ready — press Generate to decode volumes.", false);
      updateGenerateVolumesButtonLabel();
      return;
    }
    setTrajStatus("Latent z ready.", false);
    } finally {
      replayAnchorPathOrderVolumeRestore();
    }
  }

  function volumeDisplayBackendHint() {
    if (trajVolDisplay.backend === "chimerax") return "chimerax";
    return currentVolumeRenderBackend();
  }

  function selectTrajVolumeBackend(backend, opts) {
    opts = opts || {};
    backend = String(backend || "slice").toLowerCase();
    if (backend !== "vtk" && backend !== "slice" && backend !== "chimerax") backend = "slice";
    var el = document.getElementById("traj-vol-backend-" + backend);
    if (el) el.checked = true;
    trajVolDisplay.setBackend(backend);
    if (opts.userInitiated) {
      volumeBackendUserSet = true;
    }
  }

  function activeVolumePayload() {
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes()) {
      return session.volumes().toPayload();
    }
    if (hasGeneratedTrajectoryVolumes() && lastVolumePayload) return lastVolumePayload;
    return volumePayload() || lastVolumePayload || null;
  }

  function normalizeChimeraxImageB64(b64) {
    if (!b64 || typeof b64 !== "string") return "";
    var one = b64.trim();
    if (!one) return "";
    if (one.indexOf("data:image") === 0) {
      one = one.replace(/^data:image\/[a-z+]+;base64,/, "");
    }
    return one;
  }

  var trajRenderingHeap = new CryoTrajectoryRenderingHeap({ maxBytes: 100 * 1024 * 1024 });

  function chimeraxRenderingHeapViewKey(snap) {
    snap = snap || (activeRenderViewBatch());
    if (snap && snap.viewKey) return String(snap.viewKey);
    if (snap && snap.view_matrix) {
      var mkSnap = normalizeChimeraxViewMatrixKey(snap.view_matrix);
      if (mkSnap) return "m:" + mkSnap;
    }
    if (snap && snap.view_turns && snap.view_turns.length) {
      return "t:" + normalizeViewTurnsKey(snap.view_turns);
    }
    var vm = "";
    vm = chimeraxViewMatrixForRender() || "";
    if (vm) {
      return "m:" + normalizeChimeraxViewMatrixKey(vm);
    }
    var turns = chimeraxViewTurnsForRender();
    if (turns && turns.length) {
      return "t:" + normalizeViewTurnsKey(turns);
    }
    return "default";
  }

  function chimeraxRenderingHeapIsoKey(snap) {
    snap = snap || (activeRenderViewBatch());
    if (snap && snap.isoKey) return String(snap.isoKey);
    var lvl = snap && snap.iso_level != null
      ? snap.iso_level
      : (chimeraxIsoLevelForRender());
    if (lvl == null || !Number.isFinite(Number(lvl))) return "iso:auto";
    return "iso:" + Number(lvl).toFixed(4);
  }

  function chimeraxRenderingHeapVolumeIdAt(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return null;
    // Only stable identities — never slot:/xy: fallbacks (those collide after
    // visit-order changes and falsely satisfy later Render counts).
    if (volumeDisplayIds() && index < volumeDisplayIds().length
        && volumeDisplayIds()[index]) {
      return "id:" + String(volumeDisplayIds()[index]);
    }
    var catId = trajectorySlotCatalogVolumeId(index);
    if (catId) return "id:" + String(catId);
    if (lastTrajectoryVolumeCacheId) {
      return "cache:" + String(lastTrajectoryVolumeCacheId) + ":" + index;
    }
    if (trajPlotRows && index < trajPlotRows.length && trajPlotRows[index] != null) {
      return "row:" + String(trajPlotRows[index]);
    }
    return null;
  }

  function chimeraxRenderingHeapKeyForSlot(index, snap) {
    var volId = chimeraxRenderingHeapVolumeIdAt(index);
    if (!volId) return null;
    snap = snap || (activeRenderViewBatch());
    return "cx|" + volId + "|" + chimeraxRenderingHeapViewKey(snap)
      + "|" + chimeraxRenderingHeapIsoKey(snap);
  }

  function stashChimeraxImageToHeap(index, imageB64) {
    var key = chimeraxRenderingHeapKeyForSlot(index);
    var b64 = normalizeChimeraxImageB64(imageB64);
    if (!key || !b64) return false;
    return trajRenderingHeap.put(key, b64);
  }

  /**
   * Drop heap frames for the current slot identity so a freely dragged sample
   * cannot be treated as already rendered from a prior latent coordinate.
   */
  function forgetChimeraxHeapForSlot(index) {
    var n = 0;
    var key = chimeraxRenderingHeapKeyForSlot(index);
    if (key && trajRenderingHeap.remove(key)) {
      n++;
    }
    var volId = chimeraxRenderingHeapVolumeIdAt(index);
    if (volId) {
      n += trajRenderingHeap.removeForVolume(volId) || 0;
    }
    return n;
  }

  function stashActiveChimeraxRenderingsToHeap(opts) {
    opts = opts || {};
    var imgs = null;
    if (Array.isArray(opts.images)) {
      imgs = opts.images;
    } else if (Array.isArray(trajVolDisplay.chimeraxImages)) {
      imgs = trajVolDisplay.chimeraxImages;
    } else if (volumePayload() && Array.isArray(volumeImages())) {
      imgs = volumeImages();
    } else if (lastVolumePayload && Array.isArray(lastVolumePayload.images)) {
      imgs = lastVolumePayload.images;
    }
    if (!imgs || !imgs.length) return 0;
    var n = 0;
    for (var i = 0; i < imgs.length; i++) {
      if (stashChimeraxImageToHeap(i, imgs[i])) n++;
    }
    return n;
  }

  /**
   * Push Session / payload media onto the slider when debt accounting says a
   * tick is ready but ``trajVolDisplay`` slots were cleared (nearest↔direct).
   */
  function rehydrateTrajectoryVolumeDisplayFromSession(opts) {
    opts = opts || {};
    var session = activeTrajectorySession();
    var volsState = session && session.volumes ? session.volumes() : null;
    var snapImgs = (volsState && typeof volsState.images === "function")
      ? volsState.images()
      : [];
    var snapVols = (volsState && typeof volsState.volumes === "function")
      ? volsState.volumes()
      : [];
    if (lastVolumePayload) {
      if ((!snapImgs || !snapImgs.some(Boolean)) && lastVolumePayload.images) {
        snapImgs = lastVolumePayload.images.slice();
      }
      if ((!snapVols || !snapVols.some(function(v) {
        return !!(v && v.volume_b64);
      })) && lastVolumePayload.volumes) {
        snapVols = lastVolumePayload.volumes.slice();
      }
    }
    if (volumePayload()) {
      if ((!snapImgs || !snapImgs.some(Boolean)) && volumeImages()) {
        snapImgs = volumeImages().slice();
      }
      if ((!snapVols || !snapVols.some(function(v) {
        return !!(v && v.volume_b64);
      })) && volumeSlots()) {
        snapVols = volumeSlots().slice();
      }
    }
    var n = Math.max(
      (snapImgs && snapImgs.length) || 0,
      (snapVols && snapVols.length) || 0,
      trajVolDisplay.expectedVolumeCount || 0,
      (trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages.length) || 0,
      (trajVolDisplay.volumes && trajVolDisplay.volumes.length) || 0,
      latentTrajectoryPointCount());
    if (n < 2) return false;
    while (trajVolDisplay.chimeraxImages.length < n) trajVolDisplay.chimeraxImages.push(null);
    while (trajVolDisplay.volumes.length < n) trajVolDisplay.volumes.push(null);
    var changed = false;
    for (var i = 0; i < n; i++) {
      if (trajectorySlotVolumeInvalidated(i)) {
        if (trajVolDisplay.chimeraxImages[i]) {
          trajVolDisplay.chimeraxImages[i] = null;
          changed = true;
        }
        if (trajVolDisplay.volumes[i]) {
          trajVolDisplay.volumes[i] = null;
          changed = true;
        }
        continue;
      }
      if (!trajVolDisplay.chimeraxImages[i] && snapImgs && snapImgs[i]) {
        trajVolDisplay.chimeraxImages[i] = snapImgs[i];
        changed = true;
      }
      if (!(trajVolDisplay.volumes[i] && trajVolDisplay.volumes[i].volume_b64)
          && snapVols && snapVols[i]
          && (snapVols[i].volume_b64 || snapVols[i].decoded === true)) {
        trajVolDisplay.volumes[i] = snapVols[i];
        changed = true;
      }
    }
    if (trajVolDisplay.expectedVolumeCount == null
        || trajVolDisplay.expectedVolumeCount < n) {
      trajVolDisplay.expectedVolumeCount = n;
      changed = true;
    }
    if (opts.restoreHeap !== false) {
      if (restoreChimeraxRenderingsFromHeap({ total: n }) > 0) changed = true;
    }
    if (changed || opts.forceSync) {
      trajVolDisplay._renderCurrent();
      trajVolDisplay._syncVolumeNavChrome();
    }
    return changed;
  }

  /**
   * Pull heap frames into live slot arrays for the current path / view / iso.
   * Returns how many slots were filled from the heap.
   */
  function restoreChimeraxRenderingsFromHeap(opts) {
    opts = opts || {};
    var total = opts.total != null
      ? Math.max(0, Math.floor(Number(opts.total)) || 0)
      : (trajectoryVolumeExpectedCount());
    if (total < 1 && Array.isArray(opts.ids) && opts.ids.length) {
      total = opts.ids.length;
    }
    if (total < 1 && volumeDisplayIds() && volumeDisplayIds().length) {
      total = volumeDisplayIds().length;
    }
    if (total < 1) {
      total = trajVolDisplay._volumeNavCount();
    }
    if (total < 1) return 0;
    if (Array.isArray(opts.ids) && opts.ids.length === total
        && (!volumeDisplayIds() || volumeDisplayIds().length !== total)) {
      patchVolumePayload({
        ids: opts.ids.map(function(id) {
          return id != null && id !== "" ? String(id) : null;
        }),
        expectedVolumeCount: total
      }, { skipLastPayload: true });
    }
    var imgs = Array.isArray(trajVolDisplay.chimeraxImages)
      ? trajVolDisplay.chimeraxImages.slice()
      : [];
    if ((!imgs.length || !countNonemptyChimeraxSlots(imgs))
        && volumePayload() && Array.isArray(volumeImages())) {
      imgs = volumeImages().slice();
    }
    while (imgs.length < total) imgs.push(null);
    var restored = 0;
    var skipAt = {};
    if (Array.isArray(opts.skipIndices)) {
      for (var sxi = 0; sxi < opts.skipIndices.length; sxi++) {
        var sx = Math.floor(Number(opts.skipIndices[sxi]));
        if (Number.isFinite(sx) && sx >= 0) skipAt[sx] = true;
      }
    }
    // During an active Decode/Render view batch, never revive frames from a
    // different rotation/iso — that caused inconsistent orientation across ticks.
    var batchActive = !!activeRenderViewBatch();
    var allowViewFallback = batchActive
      ? opts.allowViewFallback === true
      : opts.allowViewFallback !== false;
    var viewSnap = activeRenderViewBatch();
    var session = activeTrajectorySession();
    var sessionImgs = (session && session.volumes && session.volumes()
        && typeof session.volumes().images === "function")
      ? session.volumes().images()
      : null;
    for (var i = 0; i < total; i++) {
      if (normalizeChimeraxImageB64(imgs[i])) continue;
      // Freely dragged / stale slots must re-render — never revive old frames.
      if (trajectorySlotVolumeInvalidated(i)) {
        continue;
      }
      if (skipAt[i]) continue;
      // Prefer Session media when the slider slot is empty but debt accounting
      // still treats the tick as rendered (nearest↔direct mode switch).
      var hit = null;
      var wantId = null;
      if (Array.isArray(opts.ids) && opts.ids[i] != null && opts.ids[i] !== "") {
        wantId = String(opts.ids[i]);
      } else if (volumeDisplayIds()[i]) {
        wantId = String(volumeDisplayIds()[i]);
      }
      if (sessionImgs && normalizeChimeraxImageB64(sessionImgs[i])) {
        var sessIds = (session && session.volumes && session.volumes()
            && typeof session.volumes().ids === "function")
          ? session.volumes().ids()
          : null;
        if (!wantId || (sessIds && i < sessIds.length && String(sessIds[i]) === wantId)) {
          hit = sessionImgs[i];
        }
      }
      if (!hit) {
        var key = chimeraxRenderingHeapKeyForSlot(i, viewSnap);
        var volId = chimeraxRenderingHeapVolumeIdAt(i);
        if (wantId) volId = wantId;
        if (allowViewFallback && volId) {
          hit = trajRenderingHeap.getForVolume(volId, key);
        } else if (key) {
          hit = trajRenderingHeap.get(key);
        }
      }
      if (!hit) continue;
      imgs[i] = hit;
      restored++;
      trajVolDisplay.setChimeraxImageAt(i, hit);
      if (session && session.volumes && session.volumes()
          && typeof session.volumes().setRendered === "function"
          && !session.volumes().isRendered(i)) {
        session.volumes().setRendered(i, hit);
      }
    }
    if (restored > 0) {
      var vols = (volumeSnapshot())
        ? (volumeSnapshot().volumes || []).slice()
        : ((volumeSlots() && volumeSlots().length)
          ? volumeSlots().slice()
          : (volumePayload()
            ? (volumePayload().volumes || []).slice()
            : []));
      while (vols.length < total) vols.push(null);
      patchVolumePayload({
        volumes: vols,
        images: imgs.slice(),
        ids: (volumeDisplayIds() || []).slice(),
        expectedVolumeCount: total
      }, {
        ready: countNonemptyChimeraxSlots(imgs) > 0,
        skipLastPayload: true
      });
      if (lastVolumePayload) {
        lastVolumePayload.images = imgs.slice();
        lastVolumePayload.expected_volume_count = Math.max(
          Number(lastVolumePayload.expected_volume_count) || 0,
          total
        );
      } else if (!hasGeneratedTrajectoryVolumes()) {
        assignLastVolumePayloadFromSession(volumePayload());
      }
      if ((!trajVolDisplay.chimeraxImages
            || trajVolDisplay.chimeraxImages.length < total
            || countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages) < restored)) {
        trajVolDisplay.loadPayload({
          volumes: vols.slice(),
          images: imgs.slice(),
          expectedVolumeCount: total
        }, { deferRender: true });
      }
      trajVolDisplay._syncChrome();
      if (currentVolumeRenderBackend() === "chimerax") {
        trajVolDisplay._renderCurrent();
      }
      updateGenerateVolumesButtonLabel();
      updateGenerateVolumesButtonLabel();
      syncTrajChimeraxViewControls();
    }
    return restored;
  }

  function normalizeChimeraxImageList(images) {
    if (!images) return [];
    if (typeof images === "string") {
      var one = normalizeChimeraxImageB64(images);
      return one ? [one] : [];
    }
    if (!Array.isArray(images)) return [];
    var out = [];
    for (var i = 0; i < images.length; i++) {
      var b = normalizeChimeraxImageB64(images[i]);
      if (b) out.push(b);
    }
    return out;
  }

  function mergeChimeraxRerenderByVolId(snapshotImages, snapshotIds, compactImages, compactVolIds) {
    snapshotImages = snapshotImages || [];
    snapshotIds = snapshotIds || [];
    compactImages = compactImages || [];
    compactVolIds = compactVolIds || [];
    var expectedCount = Math.max(snapshotImages.length, snapshotIds.length, 1);
    if (volumePayload() && volumeExpectedCount() != null) {
      expectedCount = Math.max(
        expectedCount,
        Math.max(0, parseInt(volumeExpectedCount(), 10) || 0)
      );
    }
    if (trajVolDisplay.expectedVolumeCount != null) {
      expectedCount = Math.max(
        expectedCount,
        Math.max(0, parseInt(trajVolDisplay.expectedVolumeCount, 10) || 0)
      );
    }
    var out = new Array(expectedCount);
    var outIds = new Array(expectedCount);
    for (var i = 0; i < expectedCount; i++) {
      out[i] = i < snapshotImages.length ? snapshotImages[i] : null;
      outIds[i] = i < snapshotIds.length ? snapshotIds[i] : null;
    }
    var imgByVolId = {};
    for (var ci = 0; ci < compactVolIds.length && ci < compactImages.length; ci++) {
      var img = normalizeChimeraxImageB64(compactImages[ci]);
      if (img) imgByVolId[String(compactVolIds[ci])] = img;
    }
    for (var si = 0; si < expectedCount; si++) {
      var volId = outIds[si];
      if (!volId) continue;
      var refreshed = imgByVolId[String(volId)];
      if (refreshed) out[si] = refreshed;
    }
    return {
      images: out,
      ids: outIds,
      expectedVolumeCount: expectedCount
    };
  }

  function chimeraxCatalogRerenderSnapshot() {
    var snapshotExpected = 1;
    // Compact catalog Render (PC1 × 10) only while the path is still undensified
    // catalog-only. Other / random waypoints expand to full path slots.
    var compactCatalogOnly = manualCompactCatalogVolumePathActive();
    if (compactCatalogOnly) {
      snapshotExpected = manualSelectedVolIds.length;
    } else if (volumePayload() && volumeExpectedCount() != null) {
      snapshotExpected = Math.max(
        snapshotExpected,
        Math.max(0, parseInt(volumeExpectedCount(), 10) || 0)
      );
    }
    if (!compactCatalogOnly) {
      if (manualInterpolatedCatalogActive()) {
        snapshotExpected = Math.max(snapshotExpected, manualInterpolatedCatalogExpectedCount());
      }
      if (trajVolDisplay.expectedVolumeCount != null) {
        snapshotExpected = Math.max(
          snapshotExpected,
          Math.max(0, parseInt(trajVolDisplay.expectedVolumeCount, 10) || 0)
        );
      }
      // Guard: never let a stale densified length inflate a pure compact
      // catalog selection when anchors have not been interpolated.
      if (catalogAnchorRenderModeActive()
          && !manualInterpolatedCatalogActive()
          && !manualInterpolationArmed()
          && !manualTrajectoryHasInteriorSamples()
          && manualSelectedVolIds.length >= 2
          && snapshotExpected > manualSelectedVolIds.length) {
        snapshotExpected = manualSelectedVolIds.length;
      }
    }
    var snapshotIds = [];
    if (compactCatalogOnly) {
      snapshotIds = manualSelectedVolIds.map(String);
    } else if (volumeDisplayIds().length === snapshotExpected) {
      snapshotIds = volumeDisplayIds().slice();
    } else if ((catalogAnchorRenderModeActive() || manualInterpolatedCatalogActive())
        && manualSelectedVolIds.length >= 2
        && snapshotExpected > manualSelectedVolIds.length) {
      // Never pack compact selection into slots 0..nAnchors-1 on a densified
      // path — place catalog ids on the true anchor ticks.
      var nAnchorsSnap = manualCatalogAnchorVolIdCount();
      var nPointsSnap = currentNPoints();
      snapshotIds = buildExpandedManualVolumeDisplayIds(nAnchorsSnap, nPointsSnap);
      if (snapshotIds.length !== snapshotExpected) {
        snapshotIds = new Array(snapshotExpected);
        for (var zi = 0; zi < snapshotExpected; zi++) snapshotIds[zi] = null;
        var snapSlots = manualInterpolatedAnchorSlotIndices(snapshotExpected);
        if (!snapSlots.length) {
          snapSlots = manualAnchorSlotsOnInterpolatedPath(nAnchorsSnap, nPointsSnap);
        }
        for (var sai = 0; sai < snapSlots.length && sai < manualSelectedVolIds.length; sai++) {
          var ss = snapSlots[sai];
          if (ss >= 0 && ss < snapshotExpected) snapshotIds[ss] = manualSelectedVolIds[sai];
        }
      }
    } else {
      snapshotIds = activeAnalyzeVolumeIds().slice();
    }
    while (snapshotIds.length < snapshotExpected) snapshotIds.push(null);
    if (snapshotIds.length > snapshotExpected) snapshotIds = snapshotIds.slice(0, snapshotExpected);
    var payloadImages = (volumePayload() && volumeImages())
      ? volumeImages().slice()
      : [];
    var displayImages = trajVolDisplay.chimeraxImages
      ? trajVolDisplay.chimeraxImages.slice()
      : [];
    var srcIdsForImages = volumeDisplayIds().length
      ? volumeDisplayIds()
      : ((volumePayload() && volumeDisplayIds()) || []);
    var snapshotImages = new Array(snapshotExpected);
    for (var siImg = 0; siImg < snapshotExpected; siImg++) snapshotImages[siImg] = null;
    function imageForVolId(volId) {
      if (!volId) return null;
      var key = String(volId);
      for (var di = 0; di < srcIdsForImages.length; di++) {
        if (String(srcIdsForImages[di]) !== key) continue;
        var fromDisplay = di < displayImages.length ? normalizeChimeraxImageB64(displayImages[di]) : null;
        if (fromDisplay) return fromDisplay;
        var fromPayload = di < payloadImages.length ? normalizeChimeraxImageB64(payloadImages[di]) : null;
        if (fromPayload) return fromPayload;
      }
      return null;
    }
    if (snapshotExpected === manualSelectedVolIds.length
        && volumeDisplayIds().length === snapshotExpected
        && (countNonemptyChimeraxSlots(displayImages) > 0
          || countNonemptyChimeraxSlots(payloadImages) > 0)) {
      var aligned = countNonemptyChimeraxSlots(displayImages) >= countNonemptyChimeraxSlots(payloadImages)
        ? displayImages
        : payloadImages;
      for (var ai = 0; ai < snapshotExpected; ai++) {
        snapshotImages[ai] = normalizeChimeraxImageB64(aligned[ai]);
      }
    } else if (compactCatalogOnly
        || (snapshotExpected === manualSelectedVolIds.length
          && countNonemptyChimeraxSlots(displayImages) === 0
          && countNonemptyChimeraxSlots(payloadImages) === 0)) {
      for (var emptyI = 0; emptyI < snapshotExpected; emptyI++) snapshotImages[emptyI] = null;
    } else {
      for (var riMap = 0; riMap < snapshotExpected; riMap++) {
        var mapped = imageForVolId(snapshotIds[riMap]);
        if (mapped) {
          snapshotImages[riMap] = mapped;
        } else if (riMap < displayImages.length && normalizeChimeraxImageB64(displayImages[riMap])) {
          snapshotImages[riMap] = normalizeChimeraxImageB64(displayImages[riMap]);
        } else if (riMap < payloadImages.length && normalizeChimeraxImageB64(payloadImages[riMap])) {
          snapshotImages[riMap] = normalizeChimeraxImageB64(payloadImages[riMap]);
        }
      }
    }
    var payloadVols = (volumePayload() && volumeSlots())
      ? volumeSlots().slice()
      : [];
    var displayVols = trajVolDisplay.volumes
      ? trajVolDisplay.volumes.slice()
      : [];
    var snapshotVols = displayVols.length >= payloadVols.length ? displayVols : payloadVols;
    while (snapshotVols.length < snapshotExpected) snapshotVols.push(null);
    if (snapshotVols.length > snapshotExpected) snapshotVols = snapshotVols.slice(0, snapshotExpected);
    var renderIds = [];
    var seen = {};
    function addRenderId(vid) {
      if (!vid) return;
      if (!isAnalyzeCatalogVolumeId(vid)) {
        return;
      }
      var key = String(vid);
      // No ``vol_*.mrc`` yet: Decode must create the volume before ChimeraX.
      if (!catalogVolumeFileAvailable(key)) return;
      if (seen[key]) return;
      seen[key] = true;
      renderIds.push(key);
    }
    // Target catalog slots that still need ChimeraX frames. Densified interiors
    // use custom:*/null ids and are filled by Generate + cache, never this batch.
    var densifiedPath = snapshotExpected > Math.max(manualSelectedVolIds.length, 1);
    for (var ri = 0; ri < snapshotExpected; ri++) {
      if (normalizeChimeraxImageB64(snapshotImages[ri])) continue;
      // Freely dragged / stale path slots must come from the MRC cache after
      // Decode — never re-fetch the old catalog particle frame onto that tick.
      if (trajectorySlotVolumeInvalidated(ri)) {
        continue;
      }
      if (trajectoryTickIsDetachedFromParticle(ri)
          && isScatterDirectOrNearestMode()
          && !(hasAnchorIndices())) {
        continue;
      }
      var slotVid = snapshotIds[ri];
      if (slotVid && String(slotVid).indexOf("custom:") === 0) {
        var promotedKm = kmeansVolumeIdForPlotRow(
          Number(String(slotVid).slice("custom:".length))
        );
        if (promotedKm) {
          slotVid = promotedKm;
          snapshotIds[ri] = promotedKm;
        }
      } else if (hasAnchorIndices() && !isManualTraversalMode()
          && !(manualSelectedVolIds && manualSelectedVolIds.length)
          && (!slotVid || !isAnalyzeCatalogVolumeId(slotVid))) {
        var kmForAnchor = kmeansVolumeIdForPlotRow(anchorRowAtDirectPathSlot(ri));
        if (kmForAnchor) {
          slotVid = kmForAnchor;
          snapshotIds[ri] = kmForAnchor;
        }
      }
      if (densifiedPath && !slotVid) continue;
      if (densifiedPath && !isAnalyzeCatalogVolumeId(slotVid)) continue;
      addRenderId(slotVid);
    }
    if (isManualTraversalMode() && manualSelectedVolIds.length) {
      var readyById = {};
      for (var rj = 0; rj < snapshotExpected; rj++) {
        if (!snapshotIds[rj] || !normalizeChimeraxImageB64(snapshotImages[rj])) continue;
        if (!isAnalyzeCatalogVolumeId(snapshotIds[rj])) continue;
        readyById[String(snapshotIds[rj])] = true;
      }
      if (volumeDisplayIds().length === manualSelectedVolIds.length
          && snapshotExpected === manualSelectedVolIds.length) {
        for (var ci = 0; ci < manualSelectedVolIds.length; ci++) {
          if (normalizeChimeraxImageB64(snapshotImages[ci])) {
            readyById[String(manualSelectedVolIds[ci])] = true;
          }
        }
      }
      for (var mi = 0; mi < manualSelectedVolIds.length; mi++) {
        var mid = String(manualSelectedVolIds[mi]);
        if (!readyById[mid]) addRenderId(mid);
      }
    }
    // Full catalog rerender only when every path slot already has a frame
    // (view / iso change). If missing slots were skipped as stale/detached,
    // leave renderIds empty so the cache bridge can fill them — do not
    // re-queue old pc1:* endpoints onto freely moved ticks.
    if (!renderIds.length) {
      var anyMissingFrame = false;
      for (var miFrame = 0; miFrame < snapshotExpected; miFrame++) {
        if (!normalizeChimeraxImageB64(
            miFrame < snapshotImages.length ? snapshotImages[miFrame] : null
          )) {
          anyMissingFrame = true;
          break;
        }
      }
      if (!anyMissingFrame) {
        if (isManualTraversalMode() && manualSelectedVolIds.length) {
          for (var alli = 0; alli < manualSelectedVolIds.length; alli++) {
            addRenderId(manualSelectedVolIds[alli]);
          }
        }
        if (!renderIds.length) {
          for (var fi = 0; fi < snapshotIds.length; fi++) {
            addRenderId(snapshotIds[fi]);
          }
        }
      }
    }
    return {
      expectedCount: snapshotExpected,
      ids: snapshotIds,
      images: snapshotImages,
      volumes: snapshotVols,
      renderIds: renderIds
    };
  }

  function trajectoryCacheBackedSlotIndices(total, existingImages) {
    total = Math.max(0, Math.floor(Number(total)));
    existingImages = existingImages || [];
    // Authoritative slot list from the last Generate / decode cache token.
    if (Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        && lastTrajectoryVolumeCacheSlotIndices.length) {
      var fromCache = [];
      for (var ci = 0; ci < lastTrajectoryVolumeCacheSlotIndices.length; ci++) {
        var slot = Math.floor(Number(lastTrajectoryVolumeCacheSlotIndices[ci]));
        if (Number.isFinite(slot) && slot >= 0 && slot < total) fromCache.push(slot);
      }
      if (fromCache.length) return fromCache;
    }
    var anchorAt = {};
    if (manualInterpolatedCatalogActive()) {
      var anchorSlots = manualInterpolatedAnchorSlotIndices(total);
      for (var a = 0; a < anchorSlots.length; a++) {
        anchorAt[anchorSlots[a]] = true;
      }
    }
    var imaged = [];
    var missing = [];
    for (var i = 0; i < total; i++) {
      if (anchorAt[i]) continue;
      if (normalizeChimeraxImageB64(i < existingImages.length ? existingImages[i] : null)) {
        imaged.push(i);
      } else {
        missing.push(i);
      }
    }
    // Prefer missing interiors for the first post-Generate ChimeraX pass so
    // dense cache PNGs land on undecoded ticks. Only remap onto already-imaged
    // interiors when every cache-backed interior already has a frame (view/iso
    // rerender).
    if (missing.length) return missing;
    return imaged;
  }

  function mergeChimeraxRerenderIntoSparseSlots(
    existingImages,
    denseNewImages,
    expectedCount,
    slotIds,
    compactVolIds,
    targetSlotIndices
  ) {
    if (slotIds && slotIds.length && compactVolIds && compactVolIds.length) {
      return mergeChimeraxRerenderByVolId(
        existingImages, slotIds, denseNewImages, compactVolIds
      ).images;
    }
    expectedCount = Math.max(0, Math.floor(Number(expectedCount)));
    denseNewImages = denseNewImages || [];
    var out = new Array(expectedCount);
    for (var i = 0; i < expectedCount; i++) {
      out[i] = existingImages && i < existingImages.length ? existingImages[i] : null;
    }
    // When `denseNewImages` is actually an index-aligned sparse array (e.g.
    // partial decode responses serialized as `null` for already-ready slots),
    // sequentially mapping images into `readyIndices` will mis-shift.
    // Detect explicit null placeholders and overlay by index.
    if (denseNewImages.length > 0) {
      var hasExplicitNullSlots = false;
      var scanLimit = Math.min(denseNewImages.length, expectedCount);
      for (var si = 0; si < scanLimit; si++) {
        if (denseNewImages[si] == null) {
          hasExplicitNullSlots = true;
          break;
        }
      }
      if (hasExplicitNullSlots) {
        var overlayLimit = Math.min(denseNewImages.length, expectedCount);
        for (var oi = 0; oi < overlayLimit; oi++) {
          var nb = normalizeChimeraxImageB64(denseNewImages[oi]);
          if (nb) out[oi] = nb;
        }
        return out;
      }
    }
    // Full-path dense cache rerender (4 PNGs for a 4-slot trajectory): map by
    // index. Never squeeze dense[0..1] into interior-only targetSlotIndices [1,2].
    if (denseNewImages.length === expectedCount && expectedCount > 0) {
      for (var fi = 0; fi < expectedCount; fi++) {
        var fullB = normalizeChimeraxImageB64(denseNewImages[fi]);
        if (fullB) out[fi] = fullB;
      }
      return out;
    }
    // Server slot_indices aligned with dense PNG list (partial or full cache).
    if (Array.isArray(targetSlotIndices)
        && targetSlotIndices.length === denseNewImages.length
        && denseNewImages.length > 0) {
      for (var pi = 0; pi < denseNewImages.length; pi++) {
        var slotIdx = Math.floor(Number(targetSlotIndices[pi]));
        var pairB = normalizeChimeraxImageB64(denseNewImages[pi]);
        if (Number.isFinite(slotIdx) && slotIdx >= 0 && slotIdx < expectedCount && pairB) {
          out[slotIdx] = pairB;
        }
      }
      return out;
    }
    var readyIndices = [];
    if (Array.isArray(targetSlotIndices)) {
      readyIndices = targetSlotIndices.slice();
    } else {
      for (var j = 0; j < expectedCount; j++) {
        if (normalizeChimeraxImageB64(out[j])) readyIndices.push(j);
      }
    }
    if (!readyIndices.length) {
      for (var k = 0; k < denseNewImages.length && k < expectedCount; k++) {
        var nb = normalizeChimeraxImageB64(denseNewImages[k]);
        if (nb) out[k] = nb;
      }
      return out;
    }
    var di = 0;
    for (var ri = 0; ri < readyIndices.length && di < denseNewImages.length; ri++) {
      var b = normalizeChimeraxImageB64(denseNewImages[di++]);
      if (b) out[readyIndices[ri]] = b;
    }
    return out;
  }

  function chimeraxImagesFromPayload(payload) {
    payload = payload || {};
    var images = normalizeChimeraxImageList(payload.images);
    if (images.length) return images;
    if (trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages.length) {
      return normalizeChimeraxImageList(trajVolDisplay.chimeraxImages);
    }
    if (volumePayload() && payload !== volumePayload()) {
      images = normalizeChimeraxImageList(volumeImages());
      if (images.length) return images;
    }
    if (lastVolumePayload && payload !== lastVolumePayload) {
      images = normalizeChimeraxImageList(lastVolumePayload.images);
      if (images.length) return images;
    }
    return [];
  }

  function chimeraxDataUrl(b64) {
    return "data:image/png;base64," + b64;
  }

  // The level is the display's alone (setChimeraxIsoRange says when a reply's level is
  // taken: a reply gives back the level its request carried); firstId is the request's
  // first volume, whose level the server suggests to a request that carried none.
  function applyChimeraxIsoMetadata(j, firstId) {
    if (!j) return;
    if (j.iso_range) {
      trajVolDisplay.setChimeraxIsoRange(
        j.iso_range.min,
        j.iso_range.max,
        j.iso_level,
        firstId
      );
    }
  }

  function chimeraxIsoLevelForRender() {
    var lvl = trajVolDisplay.getChimeraxIsoLevel();
    if (lvl != null && isFinite(lvl)) return lvl;
    return null;
  }

  function appendChimeraxIsoPayloadFields(payload, snap) {
    snap = snap || (activeRenderViewBatch());
    var lvl = snap && snap.iso_level != null
      ? snap.iso_level
      : chimeraxIsoLevelForRender();
    if (lvl != null && isFinite(lvl)) payload.iso_level = lvl;
    return payload;
  }

  var trajVolColorCovariateEl = document.getElementById("traj-vol-color-covariate");
  var trajVolColorCovariateWrap = document.getElementById("traj-vol-color-covariate-wrap");
  var trajVolumeCovariateColorRerenderTimer = null;
  var trajVolumeCovariateColorSignature = "";

  function trajVolumeCovariateColorStateSignature() {
    var colorCol = (sc && sc.value) ? String(sc.value) : "none";
    var enabled = trajVolumeCovariateColoringEnabled();
    var pal = selectedTrajPalette();
    var overrides = "";
    if (trajDiscreteColorOverridesActive()
        && trajDiscreteColorOverrides) {
      try {
        overrides = JSON.stringify(trajDiscreteColorOverrides);
      } catch (errSig) {
        overrides = String(Object.keys(trajDiscreteColorOverrides).length);
      }
    }
    return [enabled ? "1" : "0", colorCol, pal, overrides].join("|");
  }

  function noteTrajVolumeCovariateColorSignatureApplied() {
    trajVolumeCovariateColorSignature = trajVolumeCovariateColorStateSignature();
  }

  function syncTrajVolumeColorCovariateControl() {
    var hasCovariate = !!(sc && sc.value && sc.value !== "none");
    var backend = currentVolumeRenderBackend();
    var chimeraxActive = backend === "chimerax";
    trajVolColorCovariateEl.disabled = !chimeraxActive;
    trajVolColorCovariateWrap.classList.toggle("is-disabled", !chimeraxActive);
    trajVolColorCovariateWrap.title = !chimeraxActive
      ? "Switch to the ChimeraX backend to colour volumes by the scatterplot covariate."
      : (hasCovariate
        ? "Colour ChimeraX volumes using the scatterplot colour covariate."
        : "No colour covariate selected — ChimeraX will use its default colour.");
  }

  function scheduleTrajVolumeCovariateColorRerender() {
    syncTrajVolumeColorCovariateControl();
    var nextSig = trajVolumeCovariateColorStateSignature();
    if (nextSig === trajVolumeCovariateColorSignature) return;
    if (trajVolumeCovariateColorRerenderTimer != null) {
      window.clearTimeout(trajVolumeCovariateColorRerenderTimer);
      trajVolumeCovariateColorRerenderTimer = null;
    }
    trajVolumeCovariateColorRerenderTimer = window.setTimeout(function() {
      trajVolumeCovariateColorRerenderTimer = null;
      maybeRerenderTrajVolumesForCovariateColor(nextSig);
    }, 180);
  }

  function maybeRerenderTrajVolumesForCovariateColor(pendingSig) {
    syncTrajVolumeColorCovariateControl();
    var sig = pendingSig || trajVolumeCovariateColorStateSignature();
    if (sig === trajVolumeCovariateColorSignature) return;
    var backend = currentVolumeRenderBackend();
    if (backend !== "chimerax") {
      trajVolumeCovariateColorSignature = sig;
      return;
    }
    var hasCache = !!lastTrajectoryVolumeCacheId;
    var hasCatalog = !!(isManualTraversalMode()
      && manualSelectedVolIds
      && manualSelectedVolIds.length >= 1
      && catalogAnchorRenderModeActive());
    if (!hasCache && !hasCatalog) {
      trajVolumeCovariateColorSignature = sig;
      return;
    }
    if (trajectoryChimeraxViewRerenderInFlight) {
      scheduleTrajVolumeCovariateColorRerender();
      return;
    }
    trajVolumeCovariateColorSignature = sig;
    if (hasCache) {
      rerenderTrajectoryChimeraxViews(
        "Updating ChimeraX volume colours\u2026"
      );
      return;
    }
    if (hasCatalog) {
      syncManualChimeraxDisplay({ force: true, userInitiated: true });
    }
  }

  trajVolColorCovariateEl.addEventListener("change", function() {
    scheduleTrajVolumeCovariateColorRerender();
  });
  syncTrajVolumeColorCovariateControl();

  var chimeraxGalleryObjectUrls = [];
  var lastChimeraxRenderViewMatrix = "";
  var lastChimeraxRenderViewTurns = [];
  var trajChimeraxViewRotations = { x: 0, y: 0, z: 0 };
  var trajChimeraxAppliedViewMatrix = "";
  /** Full view_turns for render (may include custom ``ax,ay,az`` axis-angle). */
  var trajChimeraxAppliedViewTurns = null;
  var lastChimeraxViewMatrix = "";
  var trajChimeraxViewMatrixUnavailable = false;
  var trajChimeraxViewMatrixInputDirty = false;
  var trajChimeraxViewMatrixFieldFocused = false;
  var trajChimeraxViewRotateRow = document.getElementById("traj-chimerax-view-rotate-row");
  var trajChimeraxViewRotateAngleEl = document.getElementById("traj-chimerax-view-rotate-angle");
  var trajChimeraxViewRotateBtns = Array.prototype.slice.call(
    document.querySelectorAll("[data-traj-chimerax-view-axis]")
  );
  var trajChimeraxViewMatrixInputEl = document.getElementById("traj-chimerax-view-matrix-input");
  var trajChimeraxViewMatrixApplyBtn = document.getElementById("traj-chimerax-view-matrix-apply");

  function normalizeViewDegrees(degrees) {
    var d = Number(degrees);
    if (!isFinite(d)) return 0;
    d = d % 360;
    if (Math.abs(d) < 1e-9) return 0;
    return d;
  }

  function trajChimeraxViewRotationsAreActive() {
    var r = trajChimeraxViewRotationPayload();
    return Math.abs(r.x) > 1e-9 || Math.abs(r.y) > 1e-9 || Math.abs(r.z) > 1e-9;
  }

  function mat3Identity() {
    return [1, 0, 0, 0, 1, 0, 0, 0, 1];
  }

  function mat3Mul(a, b) {
    return [
      a[0] * b[0] + a[1] * b[3] + a[2] * b[6],
      a[0] * b[1] + a[1] * b[4] + a[2] * b[7],
      a[0] * b[2] + a[1] * b[5] + a[2] * b[8],
      a[3] * b[0] + a[4] * b[3] + a[5] * b[6],
      a[3] * b[1] + a[4] * b[4] + a[5] * b[7],
      a[3] * b[2] + a[4] * b[5] + a[5] * b[8],
      a[6] * b[0] + a[7] * b[3] + a[8] * b[6],
      a[6] * b[1] + a[7] * b[4] + a[8] * b[7],
      a[6] * b[2] + a[7] * b[5] + a[8] * b[8],
    ];
  }

  function mat3ForAxisTurn(axis, degrees) {
    var rad = (degrees * Math.PI) / 180;
    var c = Math.cos(rad);
    var s = Math.sin(rad);
    if (axis === "x") return [1, 0, 0, 0, c, -s, 0, s, c];
    if (axis === "y") return [c, 0, s, 0, 1, 0, -s, 0, c];
    return [c, -s, 0, s, c, 0, 0, 0, 1];
  }

  function estimatedTrajChimeraxViewMatrixText() {
    // Match ``chimeraxViewTurnsForRender`` / VTK: turn y, then x, then z
    // (R = Rz·Rx·Ry for column vectors).
    var m = mat3Identity();
    ["y", "x", "z"].forEach(function(axis) {
      var deg = normalizeViewDegrees(trajChimeraxViewRotations[axis] || 0);
      if (Math.abs(deg) > 1e-9) {
        m = mat3Mul(mat3ForAxisTurn(axis, deg), m);
      }
    });
    var nums = [
      m[0], m[1], m[2], 0,
      m[3], m[4], m[5], 0,
      m[6], m[7], m[8], 0,
    ];
    return "camera " + nums.map(function(n) {
      return Number(n).toFixed(6);
    }).join(",");
  }

  function trajChimeraxViewRotationPayload() {
    return {
      x: normalizeViewDegrees(trajChimeraxViewRotations.x),
      y: normalizeViewDegrees(trajChimeraxViewRotations.y),
      z: normalizeViewDegrees(trajChimeraxViewRotations.z),
    };
  }

  function trajChimeraxViewRotationSummary() {
    var r = trajChimeraxViewRotationPayload();
    return "view turns X " + r.x.toFixed(1)
      + "°, Y " + r.y.toFixed(1)
      + "°, Z " + r.z.toFixed(1) + "°";
  }

  function currentTrajChimeraxViewMatrixDisplayText() {
    if (lastChimeraxViewMatrix) return lastChimeraxViewMatrix;
    if (trajChimeraxViewRotationsAreActive()) return estimatedTrajChimeraxViewMatrixText();
    return "";
  }

  function syncTrajChimeraxViewMatrixField() {
    if (trajChimeraxViewMatrixFieldFocused || trajChimeraxViewMatrixInputDirty) return;
    var text = currentTrajChimeraxViewMatrixDisplayText();
    if (trajChimeraxViewMatrixUnavailable && !text) {
      trajChimeraxViewMatrixInputEl.placeholder =
        "ChimeraX view matrix not reported for this render.";
    } else if (!text) {
      trajChimeraxViewMatrixInputEl.placeholder =
        "camera n1,n2,... (12 numbers; available after ChimeraX renders)";
    } else {
      trajChimeraxViewMatrixInputEl.placeholder = "";
    }
    trajChimeraxViewMatrixInputEl.value = text;
  }

  function validateTrajChimeraxViewMatrixText(text) {
    var raw = String(text || "").trim();
    if (!raw) {
      return { ok: false, msg: "Enter a ChimeraX view matrix (12 numbers)." };
    }
    var body = raw.toLowerCase().indexOf("camera") === 0 ? raw.slice(6).trim() : raw;
    var nums = body.match(/[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?/g);
    if (!nums || nums.length < 12) {
      return {
        ok: false,
        msg: "View matrix must contain 12 numbers (optionally prefixed with camera).",
      };
    }
    return { ok: true, text: raw };
  }

  function clearTrajChimeraxAppliedViewMatrix() {
    trajChimeraxAppliedViewMatrix = "";
  }

  function clearTrajChimeraxAppliedViewTurns() {
    trajChimeraxAppliedViewTurns = null;
  }

  /**
   * Adopt a live VTK camera when switching VTK → ChimeraX with a volume on screen.
   * Prefer exact axis-angle (or y/x) turns; absolute rotation-only matrices are a
   * last resort and often mismatch after volume center.
   */
  function applyVtkViewSyncToChimerax(snap) {
    snap = snap || {};
    var vm = snap.view_matrix ? String(snap.view_matrix).trim() : "";
    var turns = Array.isArray(snap.view_turns) ? snap.view_turns : [];
    if (turns.length) {
      clearTrajChimeraxAppliedViewMatrix();
      trajChimeraxViewRotations = { x: 0, y: 0, z: 0 };
      trajChimeraxAppliedViewTurns = turns.map(function (t) {
        return {
          axis: String((t && t.axis) || ""),
          degrees: Number(t && t.degrees),
        };
      }).filter(function (t) {
        return t.axis && isFinite(t.degrees) && Math.abs(t.degrees) > 1e-9;
      });
      for (var ti = 0; ti < trajChimeraxAppliedViewTurns.length; ti++) {
        var t = trajChimeraxAppliedViewTurns[ti];
        var axis = String(t.axis || "").toLowerCase();
        if (axis === "x" || axis === "y" || axis === "z") {
          trajChimeraxViewRotations[axis] = normalizeViewDegrees(t.degrees);
        }
      }
      trajChimeraxViewMatrixInputDirty = false;
      syncTrajChimeraxViewMatrixField();
    } else if (vm && isValidChimeraxViewMatrixText(vm)) {
      clearTrajChimeraxAppliedViewTurns();
      trajChimeraxViewRotations = { x: 0, y: 0, z: 0 };
      trajChimeraxAppliedViewMatrix = vm.toLowerCase().indexOf("camera") === 0
        ? vm
        : ("camera " + vm);
      trajChimeraxViewMatrixInputDirty = false;
      syncTrajChimeraxViewMatrixField();
    } else {
      trajChimeraxViewRotations = { x: 0, y: 0, z: 0 };
      clearTrajChimeraxAppliedViewMatrix();
      clearTrajChimeraxAppliedViewTurns();
      trajChimeraxViewMatrixInputDirty = false;
      syncTrajChimeraxViewMatrixField();
    }
    return true;
  }

  function resetTrajChimeraxViewState() {
    trajChimeraxViewRotations = { x: 0, y: 0, z: 0 };
    clearTrajChimeraxAppliedViewMatrix();
    clearTrajChimeraxAppliedViewTurns();
    lastChimeraxViewMatrix = "";
    trajChimeraxViewMatrixUnavailable = false;
    trajChimeraxViewMatrixInputDirty = false;
    lastChimeraxRenderViewMatrix = "";
    lastChimeraxRenderViewTurns = [];
    syncTrajChimeraxViewMatrixField();
  }

  function trajChimeraxViewControlsReady() {
    if (currentVolumeRenderBackend() !== "chimerax") return false;
    // Lock rotate / matrix apply for the whole in-flight batch so frames share
    // one frozen view snapshot (Session / Display ownership).
    if (trajVolDisplay.chimeraxRendering) return false;
    if (activeRenderViewBatch()) return false;
    if (trajectoryChimeraxViewRerenderInFlight) return false;
    return hasVolumeDisplayContent("chimerax");
  }

  function syncTrajChimeraxViewControls() {
    var ready = trajChimeraxViewControlsReady();
    var hint = ready
      ? "Rotate the loaded ChimeraX preview by the entered angle."
      : "Render ChimeraX images before adjusting the viewing angle.";
    trajChimeraxViewRotateRow.classList.toggle("is-disabled", !ready);
    trajChimeraxViewRotateRow.title = hint;
    trajChimeraxViewRotateAngleEl.disabled = !ready;
    trajChimeraxViewRotateAngleEl.title = hint;
    trajChimeraxViewRotateBtns.forEach(function(btn) {
      btn.disabled = !ready;
      btn.title = hint;
    });
    trajChimeraxViewMatrixApplyBtn.disabled = !ready;
    trajChimeraxViewMatrixApplyBtn.title = ready
      ? "Re-render using the view matrix in the field."
      : hint;
    trajChimeraxViewMatrixInputEl.disabled = !ready;
    trajChimeraxViewMatrixInputEl.title = hint;
    trajVolDisplay.syncResetViewButton();
  }

  function resetTrajectoryVolumeView() {
    var backend = currentVolumeRenderBackend();
    if (backend === "chimerax") {
      if (!trajChimeraxViewControlsReady()) return;
      var viewBefore = chimeraxViewBeforeRedraw();
      resetTrajChimeraxViewState();
      trajVolDisplay.setChimeraxRendering(true, { rerender: true, viewBefore: viewBefore });
      requestTrajChimeraxViewRerender("Resetting view…", viewBefore);
      return;
    }
    trajVolDisplay.resetInteractiveView();
  }

  function trajectoryResetViewEnabled() {
    if (currentVolumeRenderBackend() === "chimerax") {
      return trajChimeraxViewControlsReady();
    }
    return !!trajVolDisplay.canResetInteractiveView();
  }

  function requestTrajChimeraxViewRerender(statusMsg, viewBefore) {
    if (!trajChimeraxViewControlsReady() && !trajVolDisplay) return;
    if (statusMsg) setVolumeViewerJobStatus(statusMsg, true);
    if (analyzeVolumeCatalogSelectionActive() && volumesDisplayReady()) {
      if (syncManualChimeraxDisplay({
        userInitiated: true,
        includeCacheRerender: hasGeneratedTrajectoryVolumes() && !!lastTrajectoryVolumeCacheId,
        viewBefore: viewBefore
      })) return;
    }
    if (lastTrajectoryVolumeCacheId && currentVolumeRenderBackend() === "chimerax") {
      rerenderTrajectoryChimeraxViews(statusMsg, viewBefore);
      return;
    }
    if (lastTrajectoryVolumeCacheId || hasAnchorIndices()) {
      generateTrajectory();
      return;
    }
    syncTrajChimeraxViewControls();
    trajVolDisplay.setChimeraxRendering(false);
  }

  function fetchTrajectoryCacheChimeraxRerender(opts) {
    opts = opts || {};
    var cacheToken = opts.cacheToken != null ? String(opts.cacheToken || "") : lastTrajectoryVolumeCacheId;
    if (!cacheToken) {
      return Promise.resolve({ ok: false, j: null });
    }
    var renderJobId = opts.decodeJobId || newDecodeJobId();
    if (opts.trackJob !== false) {
      activeVolumeJobId = renderJobId;
    }
    var viewSnap = opts.viewSnapshot
      || (activeRenderViewBatch());
    if (!viewSnap) {
      viewSnap = beginActiveRenderViewBatch(opts.viewSnapshot || null);
    }
    if (opts.startProgress !== false) {
      var progressTotal = activeVolumeJobTotal("chimerax");
      if (progressTotal < 1) {
        progressTotal = opts.nVolumes != null
          ? Math.max(0, Math.floor(Number(opts.nVolumes)) || 0)
          : (opts.rerenderAll
            ? (generatedTrajectoryVolumeCount > 0
              ? generatedTrajectoryVolumeCount
              : currentVolumeCount())
            : trajectoryRenderProgressVolumeCount({ indices: opts.indices }));
        if (progressTotal < 1) {
          progressTotal = trajectoryRenderProgressVolumeCount({});
        }
        if (progressTotal > 0) {
          beginActiveVolumeJob(
            "chimerax",
            Array.isArray(opts.indices) && opts.indices.length
              ? opts.indices
              : progressTotal
          );
          // beginActiveVolumeJob already froze view; keep an explicit override.
          if (opts.viewSnapshot) {
            beginActiveRenderViewBatch(opts.viewSnapshot);
          }
          progressTotal = activeVolumeJobTotal("chimerax");
        }
      }
      startVolumeJobProgressPoll(renderJobId, {
        nVolumes: progressTotal,
        nCpus: trajChimeraxCpus,
        rerender: chimeraxProgressSaysRerender(opts, opts.indices),
        initialPhase: "chimerax",
        indices: opts.indices,
        rerenderAll: !!opts.rerenderAll,
        forceAll: !!opts.forceAll
      });
    }
    viewSnap = viewSnap
      || (activeRenderViewBatch())
      || captureChimeraxViewSnapshot();
    var payload = {
      volume_cache_id: cacheToken,
      chimerax_rerender_only: true,
      chimerax_cpus: trajChimeraxCpus,
      render_backend: "chimerax",
      decode_job_id: renderJobId
    };
    appendChimeraxIsoPayloadFields(payload, viewSnap);
    appendChimeraxViewPayloadFields(payload, viewSnap);
    appendTrajVolumeColorPayloadFields(payload, {
      slotIndices: (opts && opts.slotIndices) || null
    });
    return fetch(pageCfg.urls.apiTrajectoryVolumes, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload)
    })
      .then(jsonReply)
      .then(function(res) {
        if (opts.trackJob !== false) {
          finishTrajectoryVolumeJob(renderJobId);
        }
        // The decode asked for, for a reply that says the server no longer has it.
        res.cacheId = cacheToken;
        return res;
      })
      .catch(function(err) {
        if (opts.trackJob !== false) {
          finishTrajectoryVolumeJob(renderJobId);
        }
        return Promise.reject(err);
      });
  }

  /**
   * The view of the images on screen: the one asked for, and the one recorded as drawn
   * from the renders' replies. A press that changes the view takes it first, for
   * endFailedChimeraxRedraw.
   */
  function chimeraxViewBeforeRedraw() {
    return {
      rotations: Object.assign({}, trajChimeraxViewRotations),
      matrix: trajChimeraxAppliedViewMatrix,
      turns: trajChimeraxAppliedViewTurns,
      drawnMatrix: lastChimeraxRenderViewMatrix,
      drawnTurns: lastChimeraxRenderViewTurns,
      fieldMatrix: lastChimeraxViewMatrix,
      matrixUnavailable: trajChimeraxViewMatrixUnavailable
    };
  }

  // The failure a ChimeraX redraw left on the error line, as the text node the line
  // shows: the next redraw that succeeds takes it away, unless a later message (each
  // writes a node of its own, in whatever words) is there by then.
  var chimeraxRedrawFailureText = null;

  function clearChimeraxRedrawFailure() {
    var el = document.getElementById("traj-error-status");
    if (chimeraxRedrawFailureText && el && el.firstChild === chimeraxRedrawFailureText) {
      el.textContent = "";
      el.hidden = true;
    }
    chimeraxRedrawFailureText = null;
  }

  // The server's mark in a ChimeraX image (a PNG's text) whose volume shows nothing at
  // the contour level: ChimeraX drew its frame white.
  var CHIMERAX_NOTHING_SHOWN = "cryodrgn: the volume shows nothing at this contour level";

  function chimeraxImageShowsNothing(src) {
    if (!src) return false;
    var b64 = String(src);
    if (b64.slice(0, 5) === "data:") b64 = b64.slice(b64.indexOf(",") + 1);
    try {
      return atob(b64).indexOf(CHIMERAX_NOTHING_SHOWN) !== -1;
    } catch (err) {
      return false;
    }
  }

  // What chimeraxImageShowsNothing found, for the images shown last only: the viewer
  // asks again at each step of its slider.
  var chimeraxNothingShownSeen = new Map();

  function listedNames(names) {
    if (names.length < 2) return names.join("");
    return names.slice(0, -1).join(", ") + " and " + names[names.length - 1];
  }

  /**
   * What the error line says of the white ChimeraX frames at the slider's ready ticks:
   * by the labels the ticks show ("PC1 vol2"), else by place ("Volume 3").
   */
  function chimeraxWhiteFramesWarning(images) {
    var labels = trajVolDisplay._volumeNavLabels();
    var seen = new Map();
    var names = [];
    (images || []).forEach(function(img, i) {
      if (!img) return;
      var white = chimeraxNothingShownSeen.has(img)
        ? chimeraxNothingShownSeen.get(img)
        : chimeraxImageShowsNothing(img);
      seen.set(img, white);
      if (!white || !trajVolDisplay._slotTickReadyAt(i)) return;
      names.push(String(labels[i] || i + 1).replace(/\s+/g, " ").trim());
    });
    chimeraxNothingShownSeen = seen;
    if (!names.length) return "";
    var places = names.every(function(name) { return /^\d+$/.test(name); });
    var listed = places
      ? (names.length === 1 ? "Volume " : "Volumes ") + listedNames(names)
      : listedNames(names.map(function(name) {
        return /^\d+$/.test(name) ? "volume " + name : name;
      }));
    listed = listed.charAt(0).toUpperCase() + listed.slice(1);
    return names.length === 1
      ? listed + " shows nothing at this contour level: its frame is white."
      : listed + " show nothing at this contour level: their frames are white.";
  }

  // The text node of the error line that holds the warning of the white frames shown.
  var chimeraxWarningText = null;

  /**
   * The error line names the ChimeraX frames shown that are white (volumes that show
   * nothing at the contour level), as the slider's ticks name them: each time the
   * viewer shows its frames (a drawing, a reorder of the path, a step of the slider), at
   * a change of viewer, and after a message that reports no failure (it clears the line).
   * The warning takes the place of no other message, a failure among them, and goes when
   * no frame shown is white.
   */
  function refreshChimeraxWarning() {
    var el = document.getElementById("traj-error-status");
    if (!el || !trajVolDisplay) return;
    var ours = !!chimeraxWarningText && el.firstChild === chimeraxWarningText;
    var words = currentVolumeRenderBackend() === "chimerax"
      ? chimeraxWhiteFramesWarning(trajVolDisplay.chimeraxImages)
      : "";
    if (words && ours && el.textContent === words) return;
    if (words && (ours || el.hidden || !el.textContent)) {
      showTrajError(words, true);
      chimeraxWarningText = el.firstChild;
      return;
    }
    if (ours) {
      el.textContent = "";
      el.hidden = true;
    }
    chimeraxWarningText = null;
  }

  /**
   * A ChimeraX redraw that failed: the viewer shows again the images the redraw took off
   * it, as they were shown (whatever the session holds by now); its badge goes, the
   * Decode/Render button stops saying it renders (a Reverse during the redraw set that)
   * and the view controls are free again. A press that changed the view passes
   * ``viewBefore`` (chimeraxViewBeforeRedraw), and keeps it with the images it takes off:
   * the view is that of the images given back again, also where a part of the redraw
   * that succeeded recorded its own, or where a redraw drawn in the press's stead (a
   * colour) fails, so that the field shows their camera and pressing again asks for
   * what failed. ``named``: the caller put the failure on the error line, for the next
   * redraw that succeeds to take away. A failure it does not name (a catalog volume
   * file gone owes a decode) leaves the line, and whatever another request put there,
   * as it is.
   */
  function endFailedChimeraxRedraw(viewBefore, named) {
    trajVolDisplay.setChimeraxRendering(false);
    viewBefore = trajVolDisplay.giveBackChimeraxImagesHeldForRerender() || viewBefore;
    if (viewBefore) {
      trajChimeraxViewRotations = viewBefore.rotations;
      trajChimeraxAppliedViewMatrix = viewBefore.matrix;
      trajChimeraxAppliedViewTurns = viewBefore.turns;
      lastChimeraxViewMatrix = viewBefore.fieldMatrix;
      trajChimeraxViewMatrixUnavailable = viewBefore.matrixUnavailable;
      lastChimeraxRenderViewMatrix = viewBefore.drawnMatrix;
      trajVolDisplay.setChimeraxRenderedViewMatrix(lastChimeraxRenderViewMatrix);
      noteChimeraxRenderViewTurns(viewBefore.drawnTurns);
      syncTrajChimeraxViewMatrixField();
    }
    updateGenerateVolumesButtonLabel();
    if (named) {
      var errorLine = document.getElementById("traj-error-status");
      chimeraxRedrawFailureText = errorLine && !errorLine.hidden ? errorLine.firstChild : null;
    }
    syncTrajectoryUiBusy();
    clearVolumeViewerJobStatus();
    syncTrajChimeraxViewControls();
  }

  /**
   * The newest redraw of the cache, whose reply comes after the path was drawn anew
   * (Reset and Remove indices: the default line's reply makes it stale; new axes):
   * nothing of it is shown, and the page lets go of it. A redraw that a newer redraw of
   * the cache replaced does not come here: its reply leaves the page to the newer one
   * (cacheRedrawSeq). A decode raises volumeGeneration too; this does not look for one
   * in flight. When the viewer still says it renders, no catalog render began since
   * (``catalogGen``: a catalog render's generation when the redraw began) and the
   * session's pipeline renders nothing, it ends as a failed redraw does, without a
   * word: the viewer gets back what the redraw took off it, if it still shows that
   * path, with its view. Otherwise the render begun since holds the viewer, and the
   * busy state and the button are read again: a render that ended meanwhile read them
   * while this redraw still held them. Kept, 'Rendering…' stayed up for good.
   */
  function endSupersededChimeraxRedraw(catalogGen, viewBefore) {
    if (trajVolDisplay.chimeraxRendering && !trajectoryChimeraxPipelineInFlight()
        && catalogGen === manualChimeraxLoadGeneration) {
      endFailedChimeraxRedraw(viewBefore, false);
      return;
    }
    updateGenerateVolumesButtonLabel();
    syncTrajectoryUiBusy();
    syncTrajChimeraxViewControls();
  }

  // The redraws of the cache asked for: only the newest one's reply ends the redraw state.
  var cacheRedrawSeq = 0;
  // The view from before the redraws in flight (a press's viewBefore). A redraw asked
  // while another is out and with no view of its own (a viewer chosen again, the level)
  // takes it over, to end with it if it fails or goes stale: the press's hold keeps it
  // with the images too, but a load for another viewer lets go of that hold.
  var cacheRedrawViewBefore;

  function rerenderTrajectoryChimeraxViews(statusMsg, viewBefore) {
    if (!lastTrajectoryVolumeCacheId) return;
    if (!viewBefore && trajectoryChimeraxViewRerenderInFlight) viewBefore = cacheRedrawViewBefore;
    cacheRedrawViewBefore = viewBefore;
    var myGen = ++volumeGeneration;
    var myRedraw = ++cacheRedrawSeq;
    var catalogGen = manualChimeraxLoadGeneration;
    trajectoryChimeraxViewRerenderInFlight = true;
    trajVolDisplay.setChimeraxRendering(true, { rerender: true });
    // User-driven rotate / matrix: force a fresh view freeze for this batch.
    var viewSnap = captureChimeraxViewSnapshot();
    beginActiveRenderViewBatch(viewSnap);
    var nAll = generatedTrajectoryVolumeCount > 0
      ? generatedTrajectoryVolumeCount
      : currentVolumeCount();
    beginActiveVolumeJob("chimerax", nAll, viewSnap);
    // Show the caller's context-specific message (e.g. "Updating ChimeraX
    // isosurface…") if given, else fall back to the generic batch-size one —
    // some callers reach this function directly without setting status first.
    setVolumeViewerJobStatus(
      statusMsg || (renderingVolumesBusyMessage(nAll)),
      true
    );
    fetchTrajectoryCacheChimeraxRerender({
      nVolumes: nAll,
      rerenderAll: true,
      viewSnapshot: viewSnap
    })
      .then(function(res) {
        // A newer redraw was asked for: the flag, the job and the viewer are its to end.
        if (myRedraw !== cacheRedrawSeq) return;
        trajectoryChimeraxViewRerenderInFlight = false;
        endActiveVolumeJob();
        if (myGen !== volumeGeneration) {
          endSupersededChimeraxRedraw(catalogGen, viewBefore);
          return;
        }
        if (!res.ok || !res.j || !res.j.ok) {
          if (res.j && res.j.need_chimerax) {
            window.alert(res.j.error || "Set CHIMERAX_PATH and try again.");
          }
          setTrajFailure((res.j && res.j.error) || "ChimeraX re-render failed.");
          endFailedChimeraxRedraw(viewBefore, true);
          forgetDecodeWhoseCacheIsGone(res.j, res.cacheId);
          return;
        }
        applyVolumePayloadDisplay(res.j, "chimerax");
        clearChimeraxRedrawFailure();
        applyChimeraxIsoMetadata(res.j);
        noteChimeraxRenderViewMatrix(res.j.view_matrix || "");
        noteChimeraxRenderViewTurns(res.j.view_turns || []);
        syncTrajChimeraxViewControls();
        syncTrajGlyphOverlay();
        var cxShown = chimeraxImagesFromPayload(res.j).length;
        if (cxShown > 0) {
          setManualInterpolatedTrajectoryStatus({ chimeraxReady: cxShown });
        } else {
          setTrajStatus("ChimeraX returned no displayable images.", false);
        }
        refreshChimeraxWarning();
      })
      .catch(function(err) {
        if (myRedraw !== cacheRedrawSeq) return;
        trajectoryChimeraxViewRerenderInFlight = false;
        endActiveVolumeJob();
        if (myGen !== volumeGeneration) {
          endSupersededChimeraxRedraw(catalogGen, viewBefore);
          return;
        }
        console.error(err);
        setTrajStatus("ChimeraX re-render failed.", false);
        endFailedChimeraxRedraw(viewBefore, true);
      });
  }

  function applyTrajChimeraxViewMatrixFromField() {
    if (!trajChimeraxViewControlsReady()) {
      setTrajStatus("Render ChimeraX images before applying a view matrix.", false);
      return;
    }
    var check = validateTrajChimeraxViewMatrixText(trajChimeraxViewMatrixInputEl.value);
    if (!check.ok) {
      setTrajStatus(check.msg, false);
      return;
    }
    var viewBefore = chimeraxViewBeforeRedraw();
    trajChimeraxAppliedViewMatrix = check.text;
    clearTrajChimeraxAppliedViewTurns();
    trajChimeraxViewMatrixInputDirty = false;
    syncTrajChimeraxViewMatrixField();
    trajVolDisplay.setChimeraxRendering(true, { rerender: true, viewBefore: viewBefore });
    requestTrajChimeraxViewRerender("Applying custom ChimeraX view matrix…", viewBefore);
  }

  function applyTrajChimeraxViewRotation(axis) {
    if (!trajChimeraxViewControlsReady()) {
      setTrajStatus("Render ChimeraX images before rotating the view.", false);
      return;
    }
    var deg = Number(trajChimeraxViewRotateAngleEl.value);
    if (!isFinite(deg)) {
      setTrajStatus("Enter a finite rotation angle in degrees.", false);
      return;
    }
    var viewBefore = chimeraxViewBeforeRedraw();
    clearTrajChimeraxAppliedViewMatrix();
    clearTrajChimeraxAppliedViewTurns();
    trajChimeraxViewMatrixInputDirty = false;
    trajChimeraxViewRotations[axis] = normalizeViewDegrees(
      Number(trajChimeraxViewRotations[axis] || 0) + deg
    );
    syncTrajChimeraxViewMatrixField();
    trajVolDisplay.setChimeraxRendering(true, { rerender: true, viewBefore: viewBefore });
    requestTrajChimeraxViewRerender(
      "Updated " + trajChimeraxViewRotationSummary() + " — re-rendering…", viewBefore
    );
  }

  function normalizeViewTurnsKey(turns) {
    if (!turns || !turns.length) return "";
    var parts = [];
    for (var ti = 0; ti < turns.length; ti++) {
      var t = turns[ti] || {};
      parts.push(
        String(t.axis || "").toLowerCase() + ":"
        + Number(t.degrees).toFixed(3)
      );
    }
    return parts.join("|");
  }

  function chimeraxViewTurnsForRender() {
    if (trajChimeraxAppliedViewMatrix) return [];
    if (trajChimeraxAppliedViewTurns && trajChimeraxAppliedViewTurns.length) {
      return trajChimeraxAppliedViewTurns.slice();
    }
    var r = trajChimeraxViewRotationPayload();
    var out = [];
    // Manual Rotate X/Y/Z: emit y then x then z (ChimeraX scene turns).
    ["y", "x", "z"].forEach(function(axis) {
      var deg = r[axis];
      if (Math.abs(deg) > 1e-9) out.push({ axis: axis, degrees: deg });
    });
    return out;
  }

  function noteChimeraxRenderViewTurns(turns) {
    lastChimeraxRenderViewTurns = (turns && turns.length) ? turns.slice() : [];
    trajVolDisplay.setChimeraxRenderedViewTurns(lastChimeraxRenderViewTurns);
  }

  function isValidChimeraxViewMatrixText(vm) {
    if (!vm) return false;
    var raw = String(vm).trim();
    if (!raw) return false;
    if (raw.toLowerCase().indexOf("camera") === 0) raw = raw.slice(6).trim();
    var nums = raw.match(/[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?/g);
    if (!nums || nums.length < 12) return false;
    for (var ni = 0; ni < 12; ni++) {
      if (!isFinite(Number(nums[ni]))) return false;
    }
    return true;
  }

  function normalizeChimeraxViewMatrixKey(vm) {
    if (!isValidChimeraxViewMatrixText(vm)) return "";
    var raw = String(vm).trim();
    if (raw.toLowerCase().indexOf("camera") === 0) raw = raw.slice(6).trim();
    var nums = raw.match(/[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?/g);
    if (!nums || nums.length < 12) return "";
    var out = [];
    for (var ni = 0; ni < 12; ni++) {
      out.push(Number(nums[ni]).toPrecision(6));
    }
    return out.join(",");
  }

  function chimeraxViewMatrixForRender() {
    return trajChimeraxAppliedViewMatrix || "";
  }

  function noteChimeraxRenderViewMatrix(vm) {
    if (!isValidChimeraxViewMatrixText(vm)) {
      lastChimeraxViewMatrix = "";
      lastChimeraxRenderViewMatrix = "";
      trajChimeraxViewMatrixUnavailable = true;
    } else {
      lastChimeraxViewMatrix = String(vm).trim();
      lastChimeraxRenderViewMatrix = lastChimeraxViewMatrix;
      trajChimeraxViewMatrixUnavailable = false;
    }
    trajVolDisplay.setChimeraxRenderedViewMatrix(lastChimeraxRenderViewMatrix);
    trajChimeraxViewMatrixInputDirty = false;
    syncTrajChimeraxViewMatrixField();
  }

  function chimeraXViewNeedsRerender() {
    var vm = chimeraxViewMatrixForRender();
    if (vm) {
      return normalizeChimeraxViewMatrixKey(vm)
        !== normalizeChimeraxViewMatrixKey(lastChimeraxRenderViewMatrix);
    }
    var turns = chimeraxViewTurnsForRender();
    if (turns.length) {
      return normalizeViewTurnsKey(turns)
        !== normalizeViewTurnsKey(lastChimeraxRenderViewTurns);
    }
    return false;
  }

  function revokeChimeraxGalleryObjectUrls() {
    for (var ui = 0; ui < chimeraxGalleryObjectUrls.length; ui++) {
      try { URL.revokeObjectURL(chimeraxGalleryObjectUrls[ui]); } catch (e) { /* ignore */ }
    }
    chimeraxGalleryObjectUrls = [];
  }

  function chimeraxImageSrc(b64) {
    if (!b64) return "";
    try {
      var bin = atob(b64);
      var bytes = new Uint8Array(bin.length);
      for (var bi = 0; bi < bin.length; bi++) bytes[bi] = bin.charCodeAt(bi);
      var url = URL.createObjectURL(new Blob([bytes], { type: "image/png" }));
      chimeraxGalleryObjectUrls.push(url);
      return url;
    } catch (e) {
      return chimeraxDataUrl(b64);
    }
  }

  function mergeVolumePayload(j) {
    if (!j) j = {};
    var prevImages = lastVolumePayload && lastVolumePayload.images;
    var imagesOmitted = !Object.prototype.hasOwnProperty.call(j, "images");
    lastVolumePayload = Object.assign(lastVolumePayload || {}, j);
    if (imagesOmitted && prevImages && prevImages.length) {
      lastVolumePayload.images = prevImages;
    }
    var vs = volumeState();
    if (vs && (j.volumes || j.images || j.ids || j.volume_cache_id || j.cacheId)) {
      vs.applyDecodeResult(Object.assign({}, j, {
        cacheId: j.volume_cache_id || j.cacheId || vs.cacheId()
      }));
      if (j.images) vs.applyRenderResult(j);
      // onVolumesChanged → syncVolumeCacheFromSession keeps cache aligned.
    } else if (vs) {
      syncVolumeCacheFromSession(vs.snapshot());
    }
    return lastVolumePayload;
  }

  function volumeObjectFromBatchEntry(volId, entry, index) {
    return {
      index: index,
      D: entry.D,
      source_D: entry.source_D,
      downsample: entry.downsample,
      volume_b64: entry.volume_b64,
      volume_dtype: entry.volume_dtype || "float32",
      vol_id: volId
    };
  }

  function isInteractiveVolumeBackend(backend) {
    backend = String(backend || currentVolumeRenderBackend() || "").toLowerCase();
    return backend === "slice" || backend === "vtk";
  }

  function nonemptyAnalyzeCatalogIds(ids) {
    var out = [];
    var seen = {};
    if (!ids || !ids.length) return out;
    for (var i = 0; i < ids.length; i++) {
      var id = ids[i];
      if (id == null || id === "") continue;
      var key = String(id);
      if (key === "null" || key === "undefined") continue;
      if (seen[key]) continue;
      seen[key] = true;
      out.push(id);
    }
    return out;
  }

  function catalogIdsNeedingVolumeB64(ids, slots) {
    var out = [];
    var seen = {};
    ids = ids || [];
    slots = slots || [];
    var n = Math.max(ids.length, slots.length);
    for (var i = 0; i < n; i++) {
      var slot = i < slots.length ? slots[i] : null;
      if (slot && slot.volume_b64) continue;
      var id = i < ids.length ? ids[i] : null;
      if (!id && slot) {
        id = slot.catalog_id || slot.vol_id || slot.id || null;
      }
      if (id == null || id === "") continue;
      var key = String(id);
      if (key === "null" || key === "undefined") continue;
      if (seen[key]) continue;
      seen[key] = true;
      out.push(id);
    }
    return out;
  }

  /**
   * VTK raycast shows one volume at a time. Resolve the slider focus index
   * clamped to the current catalog id list.
   */
  function resolveInteractiveFocusIndex(ids) {
    var focusIdx = currentVolumeFocusIndex();
    focusIdx = Math.floor(Number(focusIdx));
    if (!Number.isFinite(focusIdx) || focusIdx < 0) focusIdx = 0;
    if (ids && ids.length) {
      focusIdx = Math.max(0, Math.min(ids.length - 1, focusIdx));
    }
    return focusIdx;
  }

  /**
   * True when a path slot is already client-decoded for VTK hydration: a real
   * ``volume_b64`` or an MRC-cache Generate slot. Bare ``{decoded:true}``
   * catalog bookkeeping markers do not qualify (they would mass-fetch interiors).
   */
  function slotAlreadyClientDecodedForVtk(index, slots) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return false;
    var slot = slots && index < slots.length ? slots[index] : null;
    if (slot && slot.volume_b64) return true;
    if (trajectorySlotCacheDecoded(index)) {
      return true;
    }
    return false;
  }

  /**
   * Catalog ids still missing ``volume_b64`` for slots that are already
   * client-decoded (Generate / cache markers). Never includes undecoded
   * interiors that still owe Decode.
   */
  function catalogIdsClientDecodedNeedingVolumeB64(ids, slots) {
    var out = [];
    var seen = {};
    ids = ids || [];
    slots = slots || [];
    var n = Math.max(ids.length, slots.length);
    for (var i = 0; i < n; i++) {
      var slot = i < slots.length ? slots[i] : null;
      if (slot && slot.volume_b64) continue;
      if (!slotAlreadyClientDecodedForVtk(i, slots)) continue;
      var id = i < ids.length ? ids[i] : null;
      if (!id && slot) {
        id = slot.catalog_id || slot.vol_id || slot.id || null;
      }
      if (id == null || id === "") continue;
      var key = String(id);
      if (key === "null" || key === "undefined") continue;
      if (seen[key]) continue;
      seen[key] = true;
      out.push(id);
    }
    return out;
  }

  /**
   * Path-endpoint catalog ids missing ``volume_b64`` (PC1 vol1 / vol10).
   * Used by densified direct-trace paths that only pin catalog anchors at the
   * ends; pure analyze-catalog selections hydrate every selected id instead.
   */
  function catalogEndpointIdsNeedingVolumeB64(ids, slots) {
    var out = [];
    var seen = {};
    ids = ids || [];
    slots = slots || [];
    if (ids.length < 2) return out;
    var endpoints = [0, ids.length - 1];
    for (var ei = 0; ei < endpoints.length; ei++) {
      var i = endpoints[ei];
      var slot = i < slots.length ? slots[i] : null;
      if (slot && slot.volume_b64) continue;
      var id = i < ids.length ? ids[i] : null;
      if (!id && slot) {
        id = slot.catalog_id || slot.vol_id || slot.id || null;
      }
      if (id == null || id === "") continue;
      var key = String(id);
      if (key === "null" || key === "undefined") continue;
      if (seen[key]) continue;
      seen[key] = true;
      out.push(id);
    }
    return out;
  }

  /**
   * True when the selected id list is a densified path with catalog anchors
   * only at the endpoints (interiors null / non-catalog). Those interiors
   * still owe Decode and must not be mass-fetched for VTK.
   */
  function catalogIdsAreEndpointAnchorsOnly(ids) {
    ids = ids || [];
    if (ids.length < 2) return false;
    var catalogCount = 0;
    for (var i = 0; i < ids.length; i++) {
      var id = ids[i];
      if (id == null || id === "") continue;
      var key = String(id);
      if (key === "null" || key === "undefined") continue;
      catalogCount++;
    }
    if (catalogCount < 2) return false;
    // Dense PC1×N (every slot is a catalog id) → not endpoint-anchored.
    if (catalogCount >= ids.length) return false;
    var first = ids[0];
    var last = ids[ids.length - 1];
    if (first == null || first === "" || last == null || last === "") return false;
    for (var j = 1; j < ids.length - 1; j++) {
      var mid = ids[j];
      if (mid != null && mid !== "" && String(mid) !== "null" && String(mid) !== "undefined") {
        return false;
      }
    }
    return true;
  }

  /**
   * Catalog ids to fetch for interactive backends.
   * Slice: every missing montage layer.
   * VTK: already-decoded Generate/cache slots; else every selected on-disk
   * analyze catalog MRC (e.g. PC1×10). Densified endpoint-only paths still
   * hydrate just the anchors — never mass-fetch undecoded interiors without
   * Decode. Generated trajectories skip catalog mass-fetch entirely.
   */
  function interactiveCatalogFetchIds(backend, ids, slots) {
    if (String(backend || "").toLowerCase() !== "vtk") {
      return catalogIdsNeedingVolumeB64(ids, slots);
    }
    var decoded = catalogIdsClientDecodedNeedingVolumeB64(ids, slots);
    if (decoded.length) return decoded;
    if (hasGeneratedTrajectoryVolumes()) {
      return [];
    }
    if (catalogIdsAreEndpointAnchorsOnly(ids)) {
      return catalogEndpointIdsNeedingVolumeB64(ids, slots);
    }
    return catalogIdsNeedingVolumeB64(ids, slots);
  }

  var interactiveVolumeLoadSeq = 0;
  var interactiveVolumeLoadInFlight = false;

  function trajectoryInteractiveVolumeLoadInFlight() {
    return !!interactiveVolumeLoadInFlight;
  }

  function beginInteractiveVolumeLoad() {
    var seq = ++interactiveVolumeLoadSeq;
    interactiveVolumeLoadInFlight = true;
    setAnalyzeVolumeLoadStatus(true);
    syncGenerateVolumesButtonVisibility();
    return seq;
  }

  /** Stop the catalog volume load in progress: its remaining replies are dropped (each
   *  checks the sequence number). Volumes already received stay in their slots, and a
   *  later load for the slice or VTK viewer fetches only the missing ones. */
  function cancelInteractiveVolumeLoad() {
    if (!interactiveVolumeLoadInFlight) return false;
    interactiveVolumeLoadSeq++;
    interactiveVolumeLoadInFlight = false;
    setAnalyzeVolumeLoadStatus(false);
    syncGenerateVolumesButtonVisibility();
    return true;
  }

  function endInteractiveVolumeLoad(seq) {
    if (seq !== interactiveVolumeLoadSeq) return;
    interactiveVolumeLoadInFlight = false;
    setAnalyzeVolumeLoadStatus(false);
    syncGenerateVolumesButtonVisibility();
  }

  function applyInteractiveCatalogVolumeDisplay(backend, ids, volumes) {
    backend = String(backend || "slice").toLowerCase();
    ids = ids || activeAnalyzeVolumeIds();
    if (!ids.length) return false;
    volumes = volumes || (volumeSlots() || []);
    var vols = volumes.slice();
    while (vols.length < ids.length) vols.push(null);
    var imgs = volumeImages().slice();
    while (imgs.length < ids.length) imgs.push(null);
    commitVolumePayload({
      volumes: vols,
      images: imgs,
      ids: ids.slice(),
      expectedVolumeCount: ids.length
    }, { ready: loadedManualVolumeCount(vols) > 0 });
    selectTrajVolumeBackend(backend);
    applyVolumePayloadDisplay({
      volumes: vols,
      images: imgs,
      ids: ids.slice(),
      expected_volume_count: ids.length
    }, backend);
    syncManualVolumeScatterHighlight();
    return loadedManualVolumeCount(vols) > 0;
  }

  function prioritizeCatalogFetchIds(ids, fetchIds) {
    var prio = [];
    var seen = {};
    function add(id) {
      if (id == null || id === "") return;
      var key = String(id);
      if (key === "null" || key === "undefined" || seen[key]) return;
      seen[key] = true;
      prio.push(id);
    }
    if (ids && ids.length) {
      // Focus first so VTK/slice can paint the current slider tick ASAP while
      // remaining catalog volumes continue to load in the background.
      var fi = resolveInteractiveFocusIndex(ids);
      if (fi >= 0 && fi < ids.length) add(ids[fi]);
      add(ids[0]);
      if (ids.length > 1) add(ids[ids.length - 1]);
    }
    for (var i = 0; i < (fetchIds || []).length; i++) add(fetchIds[i]);
    return prio;
  }

  function setInteractiveVolumeLoadStatus(done, total) {
    total = Math.max(0, Math.floor(Number(total)) || 0);
    done = Math.max(0, Math.min(total, Math.floor(Number(done)) || 0));
    var noun = volumeCountNoun(total);
    var msg = total > 0
      ? ("Loading " + done + "/" + total + " " + noun + "\u2026")
      : "Loading volumes\u2026";
    setVolumeViewerJobStatus(msg, true);
  }

  function fetchInteractiveCatalogVolumeChunks(fetchIds, ids, backend, loadSeq) {
    var merged = (volumeSlots() && volumeSlots().length === ids.length)
      ? volumeSlots().slice()
      : ids.map(function() { return null; });
    var total = fetchIds.length;
    // The path this load is for, whose ids its replies are filed by.
    var pathIdsAtStart = activeAnalyzeVolumeIds().join("\n");
    // Waypoint tab: a reply or a failure that comes after a Reverse, a volume taken off or
    // another set stops this load (its replies would put the path from before back in the
    // viewer) and loads what the path lacks now. (The direct tab's ends are loaded by
    // fetchDirectEndpointCatalogVolumes.)
    function stoppedForAnotherPath() {
      if (!isManualTraversalMode()
          || activeAnalyzeVolumeIds().join("\n") === pathIdsAtStart) {
        return false;
      }
      cancelInteractiveVolumeLoad();
      loadMissingWaypointCatalogVolumes();
      return true;
    }
    // Concurrent single-id requests (capped at -c) keep all configured CPUs
    // busy while letting the status update as each volume lands — a single
    // batch of size -c left the UI stuck on 0/N until the whole response.
    var concurrency = Math.max(1, Math.min(
      total,
      Math.max(1, Number(MANUAL_VOLUME_PREFETCH_CHUNK) || 4)
    ));
    var nextIndex = 0;
    var inFlight = 0;
    var completed = 0;
    var fatalError = null;

    function paintProgress() {
      if (loadSeq !== interactiveVolumeLoadSeq) return;
      setInteractiveVolumeLoadStatus(loadedManualVolumeCount(merged), total);
    }

    function applyLoaded() {
      applyManualVolumeSlots(merged, ids, { deferDisplay: true, skipHighlight: true });
      // In the viewer selected now (as a load from the cache is).
      backend = currentVolumeRenderBackend();
      if (loadedManualVolumeCount(merged) > 0 && isInteractiveVolumeBackend(backend)) {
        applyInteractiveCatalogVolumeDisplay(backend, ids, merged);
      }
      paintProgress();
    }

    return new Promise(function(resolve, reject) {
      function settleOk() { resolve(true); }
      function settleErr(err) { reject(err || new Error("Could not load analyze volumes.")); }

      function onOneSettled() {
        inFlight--;
        completed++;
        if (loadSeq !== interactiveVolumeLoadSeq) {
          if (inFlight === 0) settleOk();
          return;
        }
        if (fatalError) {
          if (inFlight === 0) settleErr(fatalError);
          return;
        }
        if (completed >= total) {
          settleOk();
          return;
        }
        pump();
      }

      function pump() {
        if (loadSeq !== interactiveVolumeLoadSeq) {
          if (inFlight === 0) settleOk();
          return;
        }
        if (fatalError) {
          if (inFlight === 0) settleErr(fatalError);
          return;
        }
        while (inFlight < concurrency && nextIndex < total) {
          var id = fetchIds[nextIndex++];
          inFlight++;
          fetchAnalyzeVolumesBatch([id]).then(function(res) {
            if (loadSeq !== interactiveVolumeLoadSeq || stoppedForAnotherPath()) return;
            if (!res.ok || !res.j || !res.j.ok) {
              throw new Error((res.j && res.j.error) || "Could not load analyze volumes.");
            }
            // Mutate the shared ``merged`` array in place — reassigning from a
            // sliced copy raced concurrent replies and dropped volume slots.
            mergeBatchIntoVolumeSlots(ids, merged, res.j.volumes || {});
            applyLoaded();
          }).catch(function(err) {
            if (loadSeq !== interactiveVolumeLoadSeq || stoppedForAnotherPath()) return;
            if (!fatalError) fatalError = err;
          }).then(onOneSettled);
        }
        if (total < 1 && inFlight === 0) settleOk();
      }

      paintProgress();
      pump();
    }).then(function() {
      if (loadSeq !== interactiveVolumeLoadSeq) return;
      endInteractiveVolumeLoad(loadSeq);
      if (!loadedManualVolumeCount(merged)) {
        // No vol_*.mrc yet is the ordinary Decode and Render case, not a failed load.
        if (ungeneratedCatalogVolumeSelection()) {
          setAnalyzeVolumeLoadStatus(false);
          updateGenerateVolumesButtonLabel();
          return;
        }
        setTrajStatus("Could not load analyze volumes.", false);
        return;
      }
      updateGenerateVolumesButtonLabel();
    }).catch(function(err) {
      if (loadSeq !== interactiveVolumeLoadSeq) return;
      endInteractiveVolumeLoad(loadSeq);
      if (loadedManualVolumeCount(merged) > 0) {
        // In the viewer selected now, as applyLoaded shows them.
        backend = currentVolumeRenderBackend();
        if (isInteractiveVolumeBackend(backend)) {
          applyInteractiveCatalogVolumeDisplay(backend, ids, merged);
        }
        updateGenerateVolumesButtonLabel();
        return;
      }
      setTrajFailure((err && err.message) || "Could not load analyze volumes.");
    });
  }

  function generatedPathVolumeBinding() {
    // A decoded path already has an order. A viewer switch must keep that order
    // rather than packing catalog volumes back to PC1 vol1, vol2, …
    if (!hasGeneratedTrajectoryVolumes()) {
      return null;
    }
    var ids = volumeDisplayIds();
    var slots = volumeSlots() || [];
    if (!ids || ids.length < 2 || ids.length !== slots.length) return null;
    return {
      ids: ids.slice(),
      slots: slots.map(function(slot) { return slot || null; })
    };
  }

  function ensureInteractiveBackendVolumes(backend, opts) {
    opts = opts || {};
    backend = String(backend || "slice").toLowerCase();
    if (!isInteractiveVolumeBackend(backend)) return false;
    selectTrajVolumeBackend(backend);

    var generatedBinding = generatedPathVolumeBinding();
    var payload = activeVolumePayload() || {};
    var ensureIds = generatedBinding ? generatedBinding.ids : activeAnalyzeVolumeIds();
    var ensureSlots = generatedBinding ? generatedBinding.slots : (volumeSlots() || []);
    // Short-circuit only when every catalog slot already has volume_b64 —
    // partial hydration must continue fetching the rest.
    if (payloadHasVolumeB64(payload)
        && !catalogIdsNeedingVolumeB64(ensureIds, ensureSlots).length) {
      applyInteractiveCatalogVolumeDisplay(backend, ensureIds, ensureSlots);
      setAnalyzeVolumeLoadStatus(false);
      return true;
    }

    rehydrateTrajectoryVolumeDisplayFromSession({ forceSync: false });
    payload = activeVolumePayload() || {};
    if (!generatedBinding) {
      ensureIds = activeAnalyzeVolumeIds();
      ensureSlots = volumeSlots() || [];
    }
    if (payloadHasVolumeB64(payload)
        && !catalogIdsNeedingVolumeB64(ensureIds, ensureSlots).length) {
      applyInteractiveCatalogVolumeDisplay(backend, ensureIds, ensureSlots);
      setAnalyzeVolumeLoadStatus(false);
      return true;
    }

    if (lastTrajectoryVolumeCacheId && fetchTrajectoryVolumesFromCache(backend)) {
      return true;
    }

    if (directTraceEndpointCatalogDeferActive()) {
      return fetchDirectEndpointCatalogVolumes();
    }

    if (!analyzeVolumeCatalogSelectionActive()) {
      setAnalyzeVolumeLoadStatus(false);
      return false;
    }

    return loadInteractiveCatalogVolumesForBackend(backend, Object.assign({}, opts, {
      ids: ensureIds,
      slots: ensureSlots
    }));
  }

  /** Waypoint tab, slice or 3-D viewer kept while the path changed: load the catalog
   *  volumes (files of the run) it lacks, as choosing that viewer does. */
  function loadMissingWaypointCatalogVolumes() {
    var backend = currentVolumeRenderBackend();
    if (!isManualTraversalMode() || !isInteractiveVolumeBackend(backend)) return false;
    if (hasGeneratedTrajectoryVolumes() || trajectoryVolumeFetchInFlight
        || trajectoryVolumeActionBusy()) {
      return false;
    }
    var missing = catalogIdsNeedingVolumeB64(activeAnalyzeVolumeIds(), volumeSlots() || [])
      .filter(function(id) {
        return isAnalyzeCatalogVolumeId(id) && catalogVolumeFileAvailable(id);
      });
    return missing.length > 0 && ensureInteractiveBackendVolumes(backend);
  }

  function loadInteractiveCatalogVolumesForBackend(backend, opts) {
    opts = opts || {};
    var ids = (opts.ids && opts.ids.length) ? opts.ids.slice() : activeAnalyzeVolumeIds();
    if (!ids.length) {
      setAnalyzeVolumeLoadStatus(false);
      return false;
    }
    var slots = (opts.slots && opts.slots.length) ? opts.slots.slice() : (volumeSlots() || []);
    var fetchIds = interactiveCatalogFetchIds(backend, ids, slots);
    if (!fetchIds.length) {
      if (loadedManualVolumeCount(slots) > 0) {
        applyInteractiveCatalogVolumeDisplay(backend, ids, slots);
      }
      setAnalyzeVolumeLoadStatus(false);
      return loadedManualVolumeCount(slots) > 0;
    }

    if (slots.length === ids.length && !manualAnalyzeVolumeIdsMismatch()) {
      var haveAllCatalog = true;
      for (var ci = 0; ci < ids.length; ci++) {
        if (ids[ci] == null || ids[ci] === "") continue;
        if (!(slots[ci] && slots[ci].volume_b64)) {
          haveAllCatalog = false;
          break;
        }
      }
      if (haveAllCatalog) {
        applyManualVolumeSlots(slots, ids, { deferDisplay: true });
        applyInteractiveCatalogVolumeDisplay(backend, ids, slots);
        setAnalyzeVolumeLoadStatus(false);
        return true;
      }
    }

    var loadSeq = beginInteractiveVolumeLoad();
    // Focus, then endpoints, then remaining — paint ASAP while the rest load.
    fetchIds = prioritizeCatalogFetchIds(ids, fetchIds);
    fetchInteractiveCatalogVolumeChunks(fetchIds, ids, backend, loadSeq);
    return true;
  }

  function mergeBatchIntoVolumeSlots(ids, slots, batchVolumes) {
    // Prefer in-place mutation of the caller's array so concurrent chunk
    // replies cannot clobber each other via sliced reassignment races.
    var out;
    if (slots && slots.length === ids.length) {
      out = slots;
    } else {
      out = ids.map(function() { return null; });
      if (slots && slots.length) {
        for (var j = 0; j < Math.min(slots.length, out.length); j++) {
          if (slots[j]) out[j] = slots[j];
        }
      }
    }
    for (var i = 0; i < ids.length; i++) {
      var id = ids[i];
      if (id == null || id === "") continue;
      var entry = batchVolumes[id] || batchVolumes[String(id)];
      if (entry && entry.volume_b64) {
        out[i] = volumeObjectFromBatchEntry(id, entry, i);
      }
    }
    return out;
  }

  function loadedManualVolumeCount(slots) {
    if (!slots || !slots.length) return 0;
    var n = 0;
    for (var i = 0; i < slots.length; i++) {
      if (slots[i] && slots[i].volume_b64) n++;
    }
    return n;
  }

  function catalogVolumeFileAvailable(volId) {
    var entry = manualCatalogById ? manualCatalogById[String(volId)] : null;
    if (!entry) return true;
    return entry.has_volume !== false;
  }

  /**
   * The waypoint selection is a latent trajectory whose ``vol_*.mrc`` files were
   * never written. ChimeraX cannot render those ids; they have to be decoded first.
   */
  function ungeneratedCatalogVolumeSelection() {
    if (hasGeneratedTrajectoryVolumes()) {
      return false;
    }
    var ids = (manualSelectedVolIds && manualSelectedVolIds.length)
      ? manualSelectedVolIds
      : ((typeof directEndpointVolumeIds !== "undefined"
          && directEndpointVolumeIds && directEndpointVolumeIds.length)
        ? directEndpointVolumeIds
        : []);
    if (!ids.length) return false;
    var sawCatalog = false;
    for (var i = 0; i < ids.length; i++) {
      var entry = manualCatalogById && manualCatalogById[String(ids[i])];
      if (!entry) continue;
      sawCatalog = true;
      if (entry.has_volume !== false) return false;
    }
    return sawCatalog;
  }

  function fetchAnalyzeVolumesBatch(volIds) {
    var loadable = [];
    (volIds || []).forEach(function(id) {
      if (catalogVolumeFileAvailable(id)) loadable.push(id);
    });
    if (!loadable.length) {
      return Promise.resolve({
        ok: true,
        j: { ok: true, volumes: {}, skipped_missing: true }
      });
    }
    // A reply carries the volumes that fit one string of the browser's: the ids it
    // leaves ("next" on) are asked for again, and the replies put together.
    function batchOf(ids, got) {
      return fetch(pageCfg.urls.apiVolumeViewerAnalyzeVolumesBatch, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ ids: ids, target_d: VTK_TRANSFER_TARGET_D })
      })
        .then(jsonReply)
        .then(function(res) {
          if (!res.ok || !res.j || !res.j.ok) return res;
          Object.assign(got, res.j.volumes || {});
          var next = Math.floor(Number(res.j.next));
          if (res.j.next != null && Number.isFinite(next) && next > 0
              && next < ids.length) {
            return batchOf(ids.slice(next), got);
          }
          res.j.volumes = got;
          return res;
        });
    }
    return batchOf(loadable, {});
  }

  function applyManualVolumeSlots(slots, ids, opts) {
    opts = opts || {};
    var prevIds = (volumeSnapshot())
      ? volumeSnapshot().ids.slice()
      : volumeDisplayIds().slice();
    var hadChimeraxImages = chimeraxImagesFromPayload(
      volumePayload()
    ).length > 0;
    var idsUnchanged = prevIds.length === ids.length
      && prevIds.every(function(id, idx) { return String(id) === String(ids[idx]); });
    var keptImages = [];
    if (idsUnchanged) {
      keptImages = chimeraxImagesFromPayload(
        volumePayload()
      );
    }
    var ready = loadedManualVolumeCount(slots) > 0
      || (hadChimeraxImages && analyzeVolumeCatalogSelectionActive() && !hasGeneratedTrajectoryVolumes());
    commitVolumePayload({
      volumes: slots.slice(),
      ids: ids.slice(),
      images: keptImages,
      expectedVolumeCount: ids.length
    }, { ready: ready, skipLastPayload: true });
    syncTrajVolBackendChrome();
    if (!hasGeneratedTrajectoryVolumes() && volumesDisplayReady() && analyzeVolumeCatalogSelectionActive()) {
      var curBackend = preferredAnalyzeVolumeBackend() || currentVolumeRenderBackend();
      if (curBackend === "chimerax") {
        if (keptImages.length) {
          selectTrajVolumeBackend("chimerax");
          applyVolumePayloadDisplay(volumePayload(), "chimerax");
        } else if (!opts.deferDisplay) {
          selectTrajVolumeBackend("chimerax");
          if (directTraceBlocksCatalogAutoRender()) {
            updateGenerateVolumesButtonLabel();
          } else if (deferManualWaypointVolumeRerender()) {
            updateGenerateVolumesButtonLabel();
          } else {
            syncManualChimeraxDisplay();
          }
        }
      } else if (!opts.deferDisplay) {
        selectTrajVolumeBackend(curBackend);
        applyManualAnalyzeVolumeDisplay(curBackend);
      }
    }
    if (!opts.skipHighlight) syncManualVolumeScatterHighlight();
    if (isManualTraversalMode()) syncManualVolumeSliderTickLabels();
    if (!isManualTraversalMode()) updateGenerateVolumesButtonLabel();
  }

  function beginManualChimeraxVolumeLoad(ids, gen) {
    if (deferManualWaypointVolumeRerender()) {
      return;
    }
    commitVolumePayload({
      volumes: ids.map(function() { return null; }),
      ids: ids.slice(),
      images: [],
      expectedVolumeCount: ids.length
    }, { ready: false, skipLastPayload: true });
    syncTrajVolBackendChrome();
    selectTrajVolumeBackend("chimerax");
    trajVolDisplay.loadPayload({
      volumes: volumeSlots().slice(),
      images: [],
      expectedVolumeCount: ids.length
    }, { deferRender: true });
    trajVolDisplay.setBackend("chimerax");
    trajVolDisplay.setChimeraxRendering(true);
    if (!syncManualChimeraxDisplay({ volumeGen: gen })) {
      trajVolDisplay.setChimeraxRendering(false);
      syncTrajChimeraxViewControls();
    }
  }

  function showManualPickerLoadingShell() {
    var compactHost = document.getElementById("traj-vol-picker-compact-btns");
    var rowsEl = document.getElementById("vslice-volume-picker-rows");
    if (compactHost) {
      compactHost.innerHTML = "";
      ["Kmeans" + String(trajKmeansK), "PC1", "PC2"].forEach(function(label) {
        var btn = document.createElement("button");
        btn.type = "button";
        btn.className = "btn btn-secondary cryo-vslice-vol-btn cryo-traj-vol-group-btn cryo-vslice-vol-btn--placeholder";
        btn.disabled = true;
        btn.textContent = label;
        compactHost.appendChild(btn);
      });
      appendManualCustomGroupButton(compactHost);
    }
    if (rowsEl) rowsEl.innerHTML = "";
    syncManualPickerExpandUI();
  }

  function syncManualModeInitialVolumeChrome() {
    syncTrajectoryVolumeChrome();
  }

  function syncManualVolumeSliderPreview(opts) {
    opts = opts || {};
    if (!manualSelectedVolIds.length && !(manualActiveCustomPlotRows && manualActiveCustomPlotRows.length)) {
      clearManualAnalyzeVolumeDisplay();
      clearSessionVolumeSlotsOnly();
      return;
    }
    var pathRows = manualAnchorPlotRowsFromSelection();
    if (pathRows.length < 2
        && !(trajPlotRows && trajPlotRows.length >= 2)
        && !(anchorIndicesActive && anchorIndicesActive.length >= 2)
        && manualSelectedVolIds.length < 2) {
      // No selection and no path — clear. A selection alone is enough for the
      // compact catalog slider (Reset → default PC1 before anchors rebuild).
      clearManualAnalyzeVolumeDisplay();
      clearSessionVolumeSlotsOnly();
      return;
    }
    var ids = manualVolumeDisplayIdsForCurrentPath();
    if (ids.length < 2) {
      clearManualAnalyzeVolumeDisplay();
      clearSessionVolumeSlotsOnly();
      return;
    }

    var session = ensureTrajectorySession();
    var snap;
    if (session && session.volumes()) {
      if (!opts.fromSession) hydrateVolumeStateFromPage();
      snap = alignSessionVolumeSlotsToIds(ids);
    } else {
      var remapped = remapManualVolumeSlotsToIds(ids);
      snap = {
        ids: remapped.ids,
        volumes: remapped.volumes,
        images: remapped.images,
        ready: remapped.volumes.some(function(v) { return !!(v && v.volume_b64); })
          || remapped.images.some(function(img) { return !!img; })
      };
      syncVolumeCacheFromSession(snap);
    }

    var anyReady = !!snap.ready;
    var backend = preferredManualVolumeBackend();
    selectTrajVolumeBackend(backend);
    trajVolDisplay.loadPayload({
      volumes: (snap.volumes || []).slice(),
      images: (snap.images || []).slice(),
      expectedVolumeCount: ids.length
    }, { deferRender: true });
    trajVolDisplay.setBackend(backend);
    trajVolDisplay.setChimeraxRendering(false);
    // After Reset / selection realign, rehydrate ChimeraX frames from the heap
    // (exact view match, else latest frame for each catalog volume id).
    if (!(deferManualWaypointVolumeRerender()
          && catalogAnchorRenderModeActive())) {
      var heapRestored = restoreChimeraxRenderingsFromHeap({
        total: ids.length,
        ids: ids,
        allowViewFallback: true
      });
      if (heapRestored > 0) {
        // Into the slots only: a slice or 3-D viewer chosen stays (ChimeraX shows
        // them once it is chosen).
        anyReady = true;
        if (session && session.volumes()) {
          session.syncVolumeCache();
          snap = session.volumes().snapshot();
          if (snap) syncVolumeCacheFromSession(snap);
        }
      }
    }
    syncTrajVolBackendChrome();
    if (anyReady) {
      snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    }
    syncManualVolumeSliderTickLabels();
    updateGenerateVolumesButtonLabel();
    loadMissingWaypointCatalogVolumes();
  }

  function finishManualBootstrap() {
    if (!isManualTraversalMode() || manualSelectedVolIds.length < 2) return;
    if (manualBootstrapDone) return;
    if (!trajScatterRenderingEverCompleted) {
      manualBootstrapPending = true;
      return;
    }
    if (!manualCatalogLoaded || !manualMarkersReady()) return;
    manualBootstrapPending = false;
    manualBootstrapDone = true;
    syncManualAnchorsPreview();
    syncManualVolumeSliderPreview();
    reconcileChimeraxRenderingFlag();
    syncGenerateVolumesButtonVisibility();
    updateGenerateVolumesButtonLabel();
    syncTrajReverseButton();
    // syncManualAnchorsPreview already refreshes latent z; belt-and-suspenders
    // if the preview path was already armed and returned early.
    if (hasAnchorIndices()) {
      refreshTrajectoryZPanel();
    }
  }

  function prefetchRemainingManualVolumes(ids, slots, gen) {
    if (gen !== manualVolumeLoadGeneration) return;
    var pendingIds = [];
    for (var i = 0; i < ids.length; i++) {
      if (slots[i] && slots[i].volume_b64) continue;
      if (ids[i] == null || ids[i] === "") continue;
      var pendingId = String(ids[i]);
      if (pendingId === "null" || pendingId === "undefined") continue;
      pendingIds.push(pendingId);
    }
    if (!pendingIds.length) return;
    prefetchManualVolumeChunk(ids, slots, gen, pendingIds, 0);
  }

  function prefetchManualVolumeChunk(ids, slots, gen, pendingIds, offset) {
    if (gen !== manualVolumeLoadGeneration) return;
    if (offset >= pendingIds.length) return;
    var chunk = pendingIds.slice(offset, offset + MANUAL_VOLUME_PREFETCH_CHUNK);
    if (!chunk.length) return;
    var prefetchGen = ++manualVolumePrefetchGeneration;
    fetchAnalyzeVolumesBatch(chunk)
      .then(function(res) {
        if (gen !== manualVolumeLoadGeneration || prefetchGen !== manualVolumePrefetchGeneration) return;
        if (!res.ok || !res.j || !res.j.ok) return;
        var merged = mergeBatchIntoVolumeSlots(ids, volumeSlots(), res.j.volumes || {});
        applyManualVolumeSlots(merged, ids, { deferDisplay: true, skipHighlight: true });
        updateGenerateVolumesButtonLabel();
        if (trajVolDisplay.backend === "vtk" && isManualTraversalMode()) {
          trajVolDisplay.loadPayload({
            volumes: merged.slice(),
            images: keptImagesFromManualPayload(),
            expectedVolumeCount: ids.length
          });
          var focusIdx = currentVolumeFocusIndex();
          if (focusIdx >= 0 && merged[focusIdx] && merged[focusIdx].volume_b64) {
            trajVolDisplay._renderVtk();
          }
        }
        prefetchManualVolumeChunk(ids, merged, gen, pendingIds, offset + chunk.length);
      })
      .catch(function(err) { console.error("[cryodrgn] volume prefetch failed", err); });
  }

  function keptImagesFromManualPayload() {
    return volumePayload()
      ? chimeraxImagesFromPayload(volumePayload())
      : [];
  }

  function ensureManualVolumeAtFocusLoaded() {
    if (!isManualTraversalMode()) return;
    if (!analyzeVolumeCatalogSelectionActive() || !volumeSlots()) return;
    var idx = currentVolumeFocusIndex();
    if (idx < 0 || idx >= volumeSlots().length) return;
    var ids = activeAnalyzeVolumeIds();
    var backend = currentVolumeRenderBackend();
    if (trajectoryVolumeReadyAt(idx)) {
      if (!trajVolDisplay.chimeraxRendering) {
        clearVolumeViewerJobStatus();
      }
      return;
    }
    if (!ids.length || idx >= ids.length) return;
    var volId = ids[idx];
    if (!volId || backend === "chimerax") {
      if (!trajVolDisplay.chimeraxRendering) {
        clearVolumeViewerJobStatus();
      }
      return;
    }
    if (volumeSlots()[idx] && volumeSlots()[idx].volume_b64) {
      // Already hydrated at focus (e.g. after 2D slice) — paint without refetch.
      if (backend === "vtk" || backend === "slice") {
        trajVolDisplay.vtkFocusIndex = idx;
        trajVolDisplay.raycastVolIndex = null;
        applyInteractiveCatalogVolumeDisplay(backend, ids, volumeSlots());
      }
      return;
    }
    // VTK must not hydrate undecoded interiors on slider move — only slots
    // already allowed by interactiveCatalogFetchIds (decoded / catalog / endpoints).
    if (backend === "vtk") {
      var allowedFocus = interactiveCatalogFetchIds("vtk", ids, volumeSlots() || []);
      var focusKey = String(volId);
      var focusAllowed = allowedFocus.some(function(id) { return String(id) === focusKey; });
      if (!focusAllowed) {
        if (!trajVolDisplay.chimeraxRendering) {
          clearVolumeViewerJobStatus();
        }
        return;
      }
    }
    // A catalog-wide VTK/slice hydrate is already pumping these ids — do not
    // bump interactiveVolumeLoadSeq (that aborts remaining concurrent fetches).
    if (trajectoryInteractiveVolumeLoadInFlight()) {
      setVolumeViewerJobStatus("Loading volume\u2026", true);
      return;
    }
    // Mark interactive load in-flight so setVolumeViewerJobStatus does not
    // suppress "Loading volume…" merely because another slot is still painted.
    var focusIdx = idx;
    var loadSeq = beginInteractiveVolumeLoad();
    setVolumeViewerJobStatus("Loading volume\u2026", true);
    fetchAnalyzeVolumesBatch([String(volId)])
      .then(function(res) {
        if (loadSeq !== interactiveVolumeLoadSeq) return;
        if (!res.ok || !res.j || !res.j.ok) {
          endInteractiveVolumeLoad(loadSeq);
          return;
        }
        var merged = mergeBatchIntoVolumeSlots(
          ids.slice(),
          volumeSlots(),
          res.j.volumes || {}
        );
        applyManualVolumeSlots(merged, ids.slice(), {
          deferDisplay: true,
          skipHighlight: true
        });
        var expectedCount = Number(volumePayload() && volumeExpectedCount())
          || ids.length;
        // Pin focus to the fetched slot and paint once. Avoid
        // applyVolumePayloadDisplay/snapFocus which raced the async VTK paint
        // and cleared the overlay before setVolumeFromB64 finished.
        trajVolDisplay.vtkFocusIndex = focusIdx;
        trajVolDisplay.raycastVolIndex = null;
        rememberDisplayedVolumeFocusIndex(focusIdx);
        trajVolDisplay.loadPayload({
          volumes: merged.slice(),
          images: keptImagesFromManualPayload(),
          expectedVolumeCount: expectedCount
        }, { deferRender: true });
        var paintPromise = (backend === "vtk")
          ? trajVolDisplay._renderVtk()
          : Promise.resolve(true);
        if (backend === "slice") {
          trajVolDisplay.setBackend("slice");
          paintPromise = Promise.resolve(true);
        }
        return Promise.resolve(paintPromise).then(function(painted) {
          if (loadSeq !== interactiveVolumeLoadSeq) return;
          endInteractiveVolumeLoad(loadSeq);
        }, function() {
          if (loadSeq !== interactiveVolumeLoadSeq) return;
          endInteractiveVolumeLoad(loadSeq);
        });
      })
      .catch(function(err) {
        if (loadSeq !== interactiveVolumeLoadSeq) return;
        console.error("[cryodrgn] interactive volume load failed", err);
        endInteractiveVolumeLoad(loadSeq);
      });
  }

  function clearManualAnalyzeVolumeDisplay() {
    stashActiveChimeraxRenderingsToHeap();
    manualVolumeLoadGeneration++;
    manualVolumePrefetchGeneration++;
    resetDisplayedVolumeFocusIndex();
    clearVolumeState({ keepGeneratedPayload: hasGeneratedTrajectoryVolumes() });
    if (!hasGeneratedTrajectoryVolumes()) {
      lastVolumePayload = null;
      trajVolColumn.innerHTML = "";
      trajVolDisplay.loadPayload({
        volumes: [],
        images: [],
        expectedVolumeCount: null
      });
      trajVolDisplay.setSharedViewMatrix("");
      trajVolDisplay.setChimeraxRenderedViewMatrix("");
      trajVolDisplay.setChimeraxRenderedViewTurns([]);
      trajVolDisplay.vtkCameraUserAdjusted = false;
      trajVolDisplay._vtkViewTurnsBeforeChimerax = [];
      resetTrajChimeraxViewState();
      ensureSliceBackendWhenVolumesMissing();
      closeTrajVolPopoutModal();
    }
    syncTrajVolBackendChrome();
  }

  function applyManualAnalyzeVolumeDisplay(backend, opts) {
    opts = opts || {};
    if (!analyzeVolumeCatalogSelectionActive() && !directEndpointCatalogDisplayActive()) return;
    var catalogPayload = volumePayload();
    backend = backend || preferredAnalyzeVolumeBackend() || "slice";
    if (isInteractiveVolumeBackend(backend) && opts.userInitiated) {
      var focusIds = activeAnalyzeVolumeIds();
      var focusSlots = volumeSlots() || [];
      if (payloadHasVolumeB64(catalogPayload)
          && !catalogIdsNeedingVolumeB64(focusIds, focusSlots).length) {
        applyInteractiveCatalogVolumeDisplay(backend, focusIds, focusSlots);
        return;
      }
      loadInteractiveCatalogVolumesForBackend(backend, opts);
      return;
    }
    if (!volumesDisplayReady() || !catalogPayload) return;
    if (!opts.userInitiated
        && !isInteractiveVolumeBackend(backend)
        && directTraceBlocksCatalogAutoRender()) {
      applyDirectTraceCatalogChromePreservingDisplay();
      syncManualVolumeScatterHighlight();
      syncDirectModeVolumePendingOverlay();
      updateGenerateVolumesButtonLabel();
      return;
    }
    syncTrajVolBackendChrome();
    if (!hasGeneratedTrajectoryVolumes()) {
      lastVolumePayload = mergeVolumePayload(catalogPayload);
    }
    if (backend === "chimerax") {
      selectTrajVolumeBackend("chimerax");
      if (chimeraxImagesFromPayload(catalogPayload).length) {
        applyVolumePayloadDisplay(catalogPayload, "chimerax");
        syncManualVolumeScatterHighlight();
        return;
      }
      if (syncManualChimeraxDisplay()) return;
    }
    if (backend === "chimerax") backend = "vtk";
    selectTrajVolumeBackend(backend);
    applyVolumePayloadDisplay(catalogPayload, backend);
    syncManualVolumeScatterHighlight();
  }

  function syncAnalyzeVolumeDisplay() {
    var ids = activeAnalyzeVolumeIds();
    if (!ids.length) {
      clearManualAnalyzeVolumeDisplay();
      setAnalyzeVolumeLoadStatus(false);
      return;
    }
    var gen = ++manualVolumeLoadGeneration;
    manualVolumePrefetchGeneration++;
    var backend = preferredAnalyzeVolumeBackend();
    if (backend === "chimerax" && !hasGeneratedTrajectoryVolumes()) {
      beginManualChimeraxVolumeLoad(ids, gen);
      return;
    }
    if (volumeSlots()
        && volumeSlots().length === ids.length
        && loadedManualVolumeCount(volumeSlots()) >= ids.length
        && !manualAnalyzeVolumeIdsMismatch()) {
      applyManualVolumeSlots(volumeSlots(), ids);
      if (!hasGeneratedTrajectoryVolumes()) {
        selectTrajVolumeBackend(backend);
        applyManualAnalyzeVolumeDisplay(backend);
      }
      setAnalyzeVolumeLoadStatus(false);
      return;
    }
    loadAnalyzeVolumesFromCatalogBatch(ids, gen);
  }

  function loadAnalyzeVolumesFromCatalogBatch(ids, gen) {
    setAnalyzeVolumeLoadStatus(true);
    commitVolumePayload({
      volumes: ids.map(function() { return null; }),
      ids: ids.slice(),
      images: [],
      expectedVolumeCount: ids.length
    }, { ready: false, skipLastPayload: true });
    var firstChunk = nonemptyAnalyzeCatalogIds(
      ids.slice(0, MANUAL_VOLUME_PREFETCH_CHUNK)
    );
    if (!firstChunk.length) {
      firstChunk = nonemptyAnalyzeCatalogIds(ids);
    }
    if (!firstChunk.length) {
      failAnalyzeVolumeLoad(gen, "Could not load analyze volumes.");
      return;
    }
    fetchAnalyzeVolumesBatch(firstChunk)
      .then(function(res) {
        if (gen !== manualVolumeLoadGeneration) return;
        if (!res.ok || !res.j || !res.j.ok) {
          failAnalyzeVolumeLoad(gen, "Could not load analyze volumes.");
          return;
        }
        var slots = mergeBatchIntoVolumeSlots(ids, volumeSlots(), res.j.volumes || {});
        if (!loadedManualVolumeCount(slots)) {
          if (res.j.skipped_missing) {
            setAnalyzeVolumeLoadStatus(false);
            return;
          }
          failAnalyzeVolumeLoad(gen, "Could not load analyze volumes.");
          return;
        }
        applyManualVolumeSlots(slots, ids);
        clearAnalyzeVolumeLoadStatusIfCurrent(gen);
        if (!hasGeneratedTrajectoryVolumes()) {
          var curBackend = preferredAnalyzeVolumeBackend();
          if (curBackend !== "chimerax") {
            selectTrajVolumeBackend(curBackend);
            applyManualAnalyzeVolumeDisplay(curBackend);
          }
        }
        if (ids.length > firstChunk.length) {
          prefetchRemainingManualVolumes(ids, slots, gen);
        }
        updateGenerateVolumesButtonLabel();
      })
      .catch(function(err) {
        if (gen !== manualVolumeLoadGeneration) return;
        console.error("[cryodrgn] analyze volume load failed", err);
        failAnalyzeVolumeLoad(gen, "Could not load analyze volumes.");
      });
  }

  function syncDeferredCatalogVolumeDisplay() {
    if (!deferManualWaypointVolumeRerender() && !directTraceEndpointCatalogDeferActive()) return;
    if (directTraceEndpointCatalogDeferActive()) {
      fetchDirectEndpointCatalogVolumes();
    } else {
      syncAnalyzeVolumeDisplay();
    }
    updateGenerateVolumesButtonLabel();
  }

  function syncManualVolumeDisplay() {
    if (!isManualTraversalMode()) return;
    syncDeferredCatalogVolumeDisplay();
  }

  function requestManualWaypointVolumeRerender(opts) {
    opts = opts || {};
    reconcileChimeraxRenderingFlag();
    // force: post-Decode combined Render must proceed even when catalog anchors
    // lack client-side VTK blobs (cache-only Generate).
    if (!opts.force && !rerenderVolumesActionEnabled()) return false;
    if (!renderVolumesUiVisible()) return false;
    if (!opts.force && trajectoryVolumeJobInFlight()) return false;
    // Combined Decode+Render after free-drag: VolumeState can report zero debt
    // (seeded catalog PNGs / cleared stale) while the live display still lacks
    // ChimeraX frames on the just-decoded cache slots. Force those slots.
    var forceCacheSlots = [];
    if (opts.force
        && Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        && lastTrajectoryVolumeCacheSlotIndices.length
        && Array.isArray(trajVolDisplay.chimeraxImages)) {
      for (var fci = 0; fci < lastTrajectoryVolumeCacheSlotIndices.length; fci++) {
        var fSlot = Math.floor(Number(lastTrajectoryVolumeCacheSlotIndices[fci]));
        if (!Number.isFinite(fSlot) || fSlot < 0) continue;
        var fImg = fSlot < trajVolDisplay.chimeraxImages.length
          ? trajVolDisplay.chimeraxImages[fSlot]
          : null;
        if (!normalizeChimeraxImageB64(fImg)) forceCacheSlots.push(fSlot);
      }
    }
    if (!(trajectoryVolumesToRenderCount() > 0
        || (trajectoryVolumesOutstandingRenderCount() > 0)
        || forceCacheSlots.length > 0
        || (typeof pendingCombinedRenderBatchTotal === "number"
          && pendingCombinedRenderBatchTotal > 0))) {
      return false;
    }
    if (forceCacheSlots.length
        && (!Array.isArray(opts.indices) || !opts.indices.length)) {
      // forceCacheSlots only covers just-decoded MRC-cache interiors. When the
      // Decode/Render button (or frozen combined-action debt) still owes more
      // ChimeraX frames — e.g. two pre-rendered endpoints + two new interiors —
      // leave indices unset so Session.inactiveVolumeTickIndices() drives the
      // full batch. Pinning exclusively to forceCacheSlots made the viewer say
      // "Rendering 2 volumes" after "Decode 2 and render 4".
      var outstandingRender = trajectoryVolumesToRenderCount();
      var frozenRender = (typeof pendingCombinedRenderBatchTotal === "number")
        ? pendingCombinedRenderBatchTotal
        : 0;
      var fullBatchN = Math.max(
        Number.isFinite(outstandingRender) ? outstandingRender : 0,
        Number.isFinite(frozenRender) ? frozenRender : 0
      );
      if (!(fullBatchN > forceCacheSlots.length)) {
        opts = Object.assign({}, opts, { indices: forceCacheSlots.slice() });
      }
    }
    if (currentVolumeRenderBackend() !== "chimerax") {
      selectTrajVolumeBackend("chimerax", { userInitiated: true });
    }
    // Do not restore heap frames before counting render debt — stale slot-index
    // hits can zero the batch and make Decode/Render look like a no-op.
    // Just-decoded MRC cache slots (forceCacheSlots) must never be revived from
    // heap / Session catalog PNGs — that early-exited Decode+Render and left
    // endpoints showing adjacent interior frames (only a 2→3 transition).
    if (!(catalogAnchorRenderModeActive())) {
      restoreChimeraxRenderingsFromHeap({
        skipIndices: forceCacheSlots.length ? forceCacheSlots.slice() : null
      });
    }
    // If the heap covered every outstanding ChimeraX slot, skip the network
    // render — unless forceCacheSlots still owe a fresh MRC-cache ChimeraX.
    if (trajectoryVolumesToRenderCount() < 1
        && !forceCacheSlots.length
        && !(typeof pendingCombinedRenderBatchTotal === "number"
          && pendingCombinedRenderBatchTotal > 0)) {
      var heapPayload = activeVolumePayload() || lastVolumePayload || volumePayload();
      if (heapPayload) applyVolumePayloadDisplay(heapPayload, "chimerax");
      clearPendingCombinedRenderAfterDecode();
      updateGenerateVolumesButtonLabel();
      updateGenerateVolumesButtonLabel();
      return true;
    }
    updateGenerateVolumesButtonLabel();
    var session = ensureTrajectorySession();
    // Cancel any stuck prior render so a fresh click always starts work.
    if (session && session._pipeline && typeof session._pipeline.cancel === "function"
        && session._pipeline.isRendering && session._pipeline.isRendering()) {
      session._pipeline.cancel();
    }
    if (!session) {
      if ((catalogAnchorRenderModeActive()
            || directEndpointAnchorRenderModeActive()
            || analyzeVolumeCatalogSelectionActive())) {
        trajRenderFetchContext = { mode: "catalog" };
        if (syncManualChimeraxDisplay({ userInitiated: true, force: true })) {
          updateGenerateVolumesButtonLabel();
          return true;
        }
      }
      setTrajStatus("Trajectory session unavailable for volume render.", false);
      return false;
    }
    if (catalogAnchorRenderModeActive()) {
      if (manualSelectedVolIds.length >= 2) {
        alignSessionVolumeSlotsToIds(manualSelectedVolIds.slice());
      }
      prepareCompactCatalogVolumeChromeForRender();
      trajRenderFetchContext = { mode: "catalog", userInitiated: true };
    } else if (directEndpointAnchorRenderModeActive()) {
      syncManualInterpolatedVolumeCatalogForCount({ forceExpand: true });
      trajRenderFetchContext = { mode: "catalog", userInitiated: true };
    } else if (hasGeneratedTrajectoryVolumes() && lastTrajectoryVolumeCacheId) {
      // Catalog + cache bridge fills anchors/endpoints and decoded interiors together.
      var useCatalogBridge = analyzeVolumeCatalogSelectionActive()
        || (manualSelectedVolIds && manualSelectedVolIds.length >= 2)
        || (directTraceCatalogCacheRenderBridgeActive());
      trajRenderFetchContext = useCatalogBridge
        ? { mode: "catalog", userInitiated: true }
        : { mode: "cache", userInitiated: true };
    } else {
      trajRenderFetchContext = { mode: "catalog", userInitiated: true };
    }
    hydrateVolumeStateFromPage();
    var pathN = latentTrajectoryPointCount();
    if (pathN >= 2) {
      ensureSessionSlotsAlignedToPath(pathN);
    }
    // Post-Decode combined Render uses inactive-tick indices (button debt).
    // opts.force only bypasses enabled checks; opts.forceAll re-renders every slot.
    var renderOpts = {
      forceAll: !!opts.forceAll,
      indices: Array.isArray(opts.indices) ? opts.indices : undefined
    };
    if (!renderOpts.forceAll
        && (!Array.isArray(renderOpts.indices) || !renderOpts.indices.length)) {
      var catalogBatch = catalogAnchorInactiveTickIndices();
      if (catalogBatch && catalogBatch.length) {
        renderOpts.indices = catalogBatch.slice();
      } else if (catalogAnchorRenderModeActive()
          && manualSelectedVolIds
          && manualSelectedVolIds.length >= 2
          && catalogAnchorsMissingChimeraxCount() > 0) {
        renderOpts.indices = [];
        for (var cbi = 0; cbi < manualSelectedVolIds.length; cbi++) {
          renderOpts.indices.push(cbi);
        }
      }
    }
    session.renderVolumes(renderOpts).then(function() {
      updateGenerateVolumesButtonLabel();
    }).catch(function(err) {
      console.error("[cryodrgn] decode and render of trajectory volumes failed", err);
      clearPendingCombinedRenderAfterDecode();
      updateGenerateVolumesButtonLabel();
      if (!ungeneratedCatalogVolumeSelection()) {
        setTrajStatus("ChimeraX rendering failed to start.", false);
      }
    });
    updateGenerateVolumesButtonLabel();
    return true;
  }

  function ensureSliceBackendWhenVolumesMissing() {
    if (canUseVtkOrChimeraxBackend()) return;
    if (isManualTraversalMode()) return;
    if (scatterTrajectoryPathReady()) return;
    var sliceEl = document.getElementById("traj-vol-backend-slice");
    var backend = currentVolumeRenderBackend();
    if (backend === "slice") return;
    if (sliceEl) sliceEl.checked = true;
    trajVolDisplay.setBackend("slice");
  }

  function syncTrajVolBackendChrome() {
    var hasVol = canUseVtkOrChimeraxBackend();
    var vtkEl = document.getElementById("traj-vol-backend-vtk");
    var cxEl = document.getElementById("traj-vol-backend-chimerax");
    var vtkLabel = document.getElementById("traj-vol-backend-vtk-label");
    var cxLabel = document.getElementById("traj-vol-backend-chimerax-label");
    var hintEl = document.getElementById("traj-vol-backend-hint");
    if (vtkEl) vtkEl.disabled = !hasVol;
    if (cxEl) cxEl.disabled = !hasVol;
    if (vtkLabel) {
      vtkLabel.title = hasVol ? "" : "Set a trajectory path first";
      vtkLabel.setAttribute("aria-disabled", hasVol ? "false" : "true");
    }
    if (cxLabel) {
      cxLabel.title = hasVol ? "" : "Set a trajectory path first";
      cxLabel.setAttribute("aria-disabled", hasVol ? "false" : "true");
    }
    if (hintEl) hintEl.hidden = hasVol;
    if (hasVol && !volumeBackendUserSet) {
      selectTrajVolumeBackend(preferredVolumeBackend());
    } else if (!hasVol) {
      ensureSliceBackendWhenVolumesMissing();
    }
    syncTrajVolumeColorCovariateControl();
  }

  function hasVolumeDisplayContent(backend) {
    backend = backend || currentVolumeRenderBackend();
    var payload = activeVolumePayload();
    if (!payload) return false;
    if (backend === "chimerax") {
      if (trajVolDisplay.hasChimeraxImages()) {
        return true;
      }
      return chimeraxImagesFromPayload(payload).length > 0;
    }
    return !!(payload.volumes && payload.volumes.length);
  }

  function hideTrajVolPopoutModalDom() {
    if (trajVolPopoutModal.hidden) return;
    CryoDashModal.close(trajVolPopoutModal, { restoreFocus: btnTrajVolDockBelow });
  }

  function showTrajVolPopoutModalDom() {
    if (!trajVolPopoutModal.hidden) return;
    CryoDashModal.open(trajVolPopoutModal);
  }

  function closeTrajVolPopoutModal() {
    var modalOpen = !trajVolPopoutModal.hidden;
    if (!bottomVolExpanded && !modalOpen) return;
    _trajVolPopoutSyncLock = true;
    bottomVolExpanded = false;
    if (trajVolDisplay.expandedBelow) {
      trajVolDisplay.setExpandedBelow(false);
    }
    _trajVolPopoutSyncLock = false;
    syncTrajVolBottomRegion();
    syncTrajVolDockButton();
    hideTrajVolPopoutModalDom();
  }

  function openTrajVolPopoutModal() {
    var backend = currentVolumeRenderBackend();
    // Pop-out is ChimeraX-only (gallery); 2D slice / VTK 3D stay in the aside.
    if (backend !== "chimerax" || !hasVolumeDisplayContent(backend)) return;
    _trajVolPopoutSyncLock = true;
    bottomVolExpanded = true;
    renderChimeraxVolumeGallery(activeVolumePayload() || lastVolumePayload);
    if (trajVolDisplay.expandedBelow) {
      trajVolDisplay.setExpandedBelow(false);
    }
    _trajVolPopoutSyncLock = false;
    syncTrajVolBottomRegion(backend);
    syncTrajVolDockButton();
    showTrajVolPopoutModalDom();
  }

  function syncTrajVolDockButton() {
    var backend = currentVolumeRenderBackend();
    var allowPopout = backend === "chimerax" && hasVolumeDisplayContent(backend);
    btnTrajVolDockBelow.hidden = !allowPopout;
    // Keep the visible label fixed so the button width does not jump.
    btnTrajVolDockBelow.textContent = "Pop out viewer";
    btnTrajVolDockBelow.setAttribute("aria-pressed", bottomVolExpanded ? "true" : "false");
    btnTrajVolDockBelow.title = bottomVolExpanded
      ? "Close the volume viewer popup"
      : "Open ChimeraX volume gallery in a popup window";
  }

  function syncTrajVolBottomRegion(backend) {
    backend = backend || volumeDisplayBackendHint();
    var showBottom = bottomVolExpanded && backend === "chimerax"
      && hasVolumeDisplayContent(backend);
    trajVolColumn.hidden = !showBottom;
    trajVolExpandedHost.hidden = true;
    if (showBottom) {
      renderChimeraxVolumeGallery(activeVolumePayload() || lastVolumePayload);
    }
  }

  function toggleTrajVolBottomDisplay() {
    if (currentVolumeRenderBackend() !== "chimerax") {
      closeTrajVolPopoutModal();
      return;
    }
    if (bottomVolExpanded) closeTrajVolPopoutModal();
    else openTrajVolPopoutModal();
  }

  function renderChimeraxVolumeGallery(j) {
    var payload = j || activeVolumePayload() || lastVolumePayload || {};
    var imgs = chimeraxImagesFromPayload(payload);
    if (!imgs.length) return 0;
    var entries = buildVolumeColumn(imgs.length);
    for (var ci = 0; ci < entries.length && ci < imgs.length; ci++) {
      entries[ci].mainImg.src = chimeraxImageSrc(imgs[ci]);
      (function(cellIndex) {
        entries[cellIndex].mainImg.parentElement.style.cursor = "pointer";
        entries[cellIndex].mainImg.parentElement.addEventListener("click", function() {
          if (volumeDisplayBackendHint() === "chimerax") {
            trajVolDisplay.setFocusIndex(cellIndex);
          }
        });
      })(ci);
    }
    applyVolumeCellAnnotations(entries, payload);
    return imgs.length;
  }

  function applyChimeraxBatchDisplay(payload) {
    trajVolDisplay.loadPayload(payload, { deferRender: true });
    trajVolDisplay.setChimeraxRendering(false);
    trajVolDisplay._renderCurrent();
  }

  function showChimeraxVolumeGallery(payload) {
    payload = payload || activeVolumePayload() || lastVolumePayload || {};
    var slotImages = volumeSlotImagesFromPayload(payload);
    var imgs = chimeraxImagesFromPayload(payload);
    if (!imgs.length && !slotImages.some(function(img) { return !!img; })) return 0;
    payload = Object.assign({}, payload, {
      images: slotImages.length ? slotImages : imgs,
      render_backend: "chimerax"
    });
    if (isManualTraversalMode() && !hasGeneratedTrajectoryVolumes()) {
      patchVolumePayload({}, { ready: true, skipLastPayload: true });
    }
    if ((!isManualTraversalMode() || directTraceTraversalMode())
        && (anchorKmeansVolumeIds.length >= 2 || manualSelectedVolIds.length >= 2)
        && !hasGeneratedTrajectoryVolumes()) {
      patchVolumePayload({}, { ready: true, skipLastPayload: true });
    }
    if (volumesDisplayReady() && volumePayload()) {
      patchVolumePayload(payload, { skipLastPayload: true });
    }
    lastVolumePayload = mergeVolumePayload(payload);
    selectTrajVolumeBackend("chimerax");
    var expectedCount = payload.expected_volume_count != null ? payload.expected_volume_count
      : ((volumePayload() && volumeExpectedCount())
        || trajectoryVolumeExpectedCount()
        || slotImages.length
        || imgs.length);
    var displayImages = slotImages.length ? slotImages.slice() : imgs.slice();
    var displayVols = (payload.volumes && payload.volumes.length)
      ? payload.volumes.slice()
      : ((volumePayload() && volumeSlots())
        || (trajVolDisplay.volumes && trajVolDisplay.volumes.length ? trajVolDisplay.volumes : [])
        || (lastVolumePayload && lastVolumePayload.volumes)
        || []);
    if (manualInterpolatedCatalogActive()) {
      var nAnchors = manualSelectedVolIds.length;
      var nPts = currentNPoints();
      var sparseExpected = manualInterpolatedCatalogExpectedCount();
      if (sparseExpected > nAnchors
          && displayImages.length <= nAnchors
          && displayImages.length !== sparseExpected
          && countNonemptyChimeraxSlots(displayImages) > 0) {
        var remapped = seedManualInterpolatedDisplaySlots(
          displayVols,
          displayImages,
          nAnchors,
          nPts
        );
        displayImages = remapped.images;
        displayVols = remapped.volumes;
        expectedCount = remapped.expectedVolumeCount;
      }
    }
    if (expectedCount > displayImages.length) {
      while (displayImages.length < expectedCount) displayImages.push(null);
    }
    if (expectedCount > displayVols.length) {
      while (displayVols.length < expectedCount) displayVols.push(null);
    }
    trajVolDisplay.loadPayload({
      volumes: displayVols,
      images: displayImages,
      expectedVolumeCount: expectedCount
    }, { deferRender: true });
    trajVolDisplay.setChimeraxRendering(false);
    trajVolDisplay._renderCurrent();
    if (bottomVolExpanded) {
      renderChimeraxVolumeGallery(lastVolumePayload);
    }
    syncTrajVolBottomRegion("chimerax");
    syncTrajVolDockButton();
    syncTrajVolBackendChrome();
    syncManualVolumeScatterHighlight();
    syncTrajChimeraxViewControls();
    if (!isManualTraversalMode()) updateGenerateVolumesButtonLabel();
    syncTrajGifRecordButton();
    syncTrajReverseButton();
    return countNonemptyChimeraxSlots(slotImages.length ? slotImages : imgs);
  }


  function syncManualChimeraxDisplay(opts) {
    opts = opts || {};
    if (directTraceBlocksCatalogAutoRender(opts)) {
      return false;
    }
    // Direct-trace post-Generate: endpoints stay catalog-backed while interiors
    // are cache-backed — allow the catalog+cache bridge even though
    // analyzeVolumeCatalogSelectionActive() flips off after Generate.
    if (!analyzeVolumeCatalogSelectionActive()
        && !directTraceCatalogCacheRenderBridgeActive()
        && !typedAnchorsNeedKmeansCatalogRender()) {
      return false;
    }
    var includeCacheRerender = !!(opts.includeCacheRerender && lastTrajectoryVolumeCacheId);
    var pipelineRenderIndices = Array.isArray(opts.renderIndices) && opts.renderIndices.length
      ? opts.renderIndices.map(function(i) { return Math.floor(Number(i)); }).filter(function(i) {
        return Number.isFinite(i) && i >= 0;
      })
      : null;
    var snapshot = chimeraxCatalogRerenderSnapshot();
    var ids = snapshot.renderIds;
    // A reply reports the camera of the first volume of its request (and, to a request
    // that carries no level, that volume's level): ask for the path's first volume first.
    // A redraw asks in the order of the selection, which a Reverse does not turn when
    // points were added between the waypoints.
    var firstAt = ids.indexOf(String(snapshot.ids[0]));
    if (firstAt > 0) {
      ids = [ids[firstAt]].concat(ids.slice(0, firstAt), ids.slice(firstAt + 1));
    }
    // Freely moved direct-trace endpoints are skipped from catalog renderIds
    // (stale/detached). Empty catalog ids must still enter the cache bridge
    // after Decode — otherwise endpoints stay blank and the slider falls back
    // to the two interior frames.
    if (!ids.length && !includeCacheRerender) return false;
    var cxGen = ++manualChimeraxLoadGeneration;
    var volumeGen = opts.volumeGen;
    var pathExpected = Math.max(
      snapshot.expectedCount || 0,
      (trajectoryDebtPathLength()) || 0,
      (latentTrajectoryPointCount()) || 0
    );
    // Progress denominator: the active Decode/Render batch size only. If the
    // pipeline already began a batch (onRenderStart), reuse that exact count.
    // Otherwise adopt pipeline render indices or path missing frames once —
    // never catalog renderIds.length alone.
    var missingOnPath = 0;
    for (var pti = 0; pti < pathExpected; pti++) {
      if (!normalizeChimeraxImageB64(
          pti < snapshot.images.length ? snapshot.images[pti] : null
        )) {
        missingOnPath++;
      }
    }
    var trajectoryJob = !!(includeCacheRerender || hasGeneratedTrajectoryVolumes())
      && pathExpected > Math.max(manualSelectedVolIds.length, 1);
    function adoptCatalogChimeraxProgressTotal(n) {
      n = Math.max(0, Math.floor(Number(n)) || 0);
      if (n < 1) return 0;
      // Catalog gallery prefetch: progress bookkeeping only — do not freeze
      // view/iso via beginActiveVolumeJob (that belongs to Decode/Render batches).
      return setActiveVolumeJobTotal("chimerax", n);
    }
    var progressTotal = activeVolumeJobTotal("chimerax");
    if (progressTotal < 1) {
      if (pipelineRenderIndices && pipelineRenderIndices.length) {
        progressTotal = beginActiveVolumeJob("chimerax", pipelineRenderIndices);
      } else if (trajectoryJob || includeCacheRerender || pathExpected > Math.max(ids.length, 1)) {
        progressTotal = adoptCatalogChimeraxProgressTotal(
          missingOnPath > 0 ? missingOnPath : ids.length
        );
      } else {
        progressTotal = adoptCatalogChimeraxProgressTotal(ids.length);
      }
    } else if (pipelineRenderIndices && pipelineRenderIndices.length > progressTotal) {
      progressTotal = beginActiveVolumeJob("chimerax", pipelineRenderIndices);
    }
    // Combined Decode+Render: never let catalog/cache progress shrink below the
    // button debt frozen at click (e.g. render 4 with only 2 cache interiors).
    if (typeof pendingCombinedRenderBatchTotal === "number"
        && pendingCombinedRenderBatchTotal > progressTotal) {
      progressTotal = beginActiveVolumeJob("chimerax", pendingCombinedRenderBatchTotal);
    }
    function releaseCatalogChimeraxProgressJob() {
      if (pipelineRenderIndices && pipelineRenderIndices.length) return;
      if (includeCacheRerender) return;
      endActiveVolumeJob();
    }
    var progressOpts = (trajectoryJob || includeCacheRerender || pathExpected > ids.length)
      ? { trajectory: true }
      : {};
    // Always freeze the *live* ChimeraX view (e.g. VTK→ChimeraX turns sync).
    // beginActiveRenderViewBatch() with no args reuses a stale default snapshot
    // left by a prior catalog/cache job and ignores the synced camera.
    var liveViewSnap = captureChimeraxViewSnapshot(ids[0]);
    var viewAngleChanged = !!(liveViewSnap && (
      (liveViewSnap.view_turns && liveViewSnap.view_turns.length)
      || (liveViewSnap.view_matrix && String(liveViewSnap.view_matrix).trim())
    ));
    var rerenderExisting = chimeraxProgressSaysRerender(
          { rerenderAll: !!opts.rerenderAll, forceAll: !!opts.forceAll },
          pipelineRenderIndices || (activeRenderBatchIndices()),
          snapshot.images
        );
    // View-angle sync must blank prior PNGs; otherwise the old pose stays
    // visible under the overlay until the new batch returns.
    trajVolDisplay.setChimeraxRendering(
      true,
      (rerenderExisting || viewAngleChanged) ? { rerender: true } : {}
    );
    var viewSnap = beginActiveRenderViewBatch(liveViewSnap);
    syncAnalyzeVolumeChimeraxLoadProgress(0, progressTotal, progressOpts);
    syncTrajChimeraxViewControls();
    var renderTurns = (viewSnap && viewSnap.view_turns) ? viewSnap.view_turns.slice() : [];
    var renderVm = (viewSnap && viewSnap.view_matrix) ? viewSnap.view_matrix : "";
    if (!viewSnap) {
      renderTurns = chimeraxViewTurnsForRender();
      renderVm = chimeraxViewMatrixForRender();
    }
    var slotImages = ids.map(function() { return null; });
    var loadCleared = false;
    function clearLoadOnce() {
      if (loadCleared) return;
      loadCleared = true;
      clearAnalyzeVolumeLoadStatusIfCurrent(volumeGen);
    }
    function notifyPipelineComplete(mergedPayload) {
      if (typeof opts.onPipelineComplete !== "function") return;
      try {
        opts.onPipelineComplete(mergedPayload || {
          images: [],
          ids: (snapshot.ids || []).slice(),
          volumes: (snapshot.volumes || []).slice(),
          expectedVolumeCount: snapshot.expectedCount,
          expected_volume_count: snapshot.expectedCount
        });
      } catch (errNotify) { /* ignore */ }
    }
    function abortChimeraxPipeline(statusMsg) {
      clearLoadOnce();
      if (statusMsg) setTrajFailure(statusMsg);
      releaseCatalogChimeraxProgressJob();
      endActiveRenderViewBatch();
      endFailedChimeraxRedraw(opts.viewBefore, !!statusMsg);
      notifyPipelineComplete({
        images: (function() {
          var imgs = slotImages.slice();
          while (imgs.length < snapshot.expectedCount) imgs.push(null);
          // Prefer any frames already merged into the snapshot / payload.
          if (!countNonemptyChimeraxSlots(imgs) && snapshot.images) {
            imgs = snapshot.images.slice();
            while (imgs.length < snapshot.expectedCount) imgs.push(null);
          }
          return imgs;
        })(),
        ids: (snapshot.ids || []).slice(),
        volumes: (snapshot.volumes || []).slice(),
        expectedVolumeCount: snapshot.expectedCount,
        expected_volume_count: snapshot.expectedCount,
        aborted: true,
        error: statusMsg
      });
    }
    // Each request reports the camera of its own first volume. The field shows the
    // camera of the path's first volume, asked for first (above): the request that
    // begins with it sets the field.
    var firstVolumeCameraNoted = false;
    function accumulateChimeraxChunk(offset, compactImages, res) {
      for (var ii = 0; ii < compactImages.length; ii++) {
        var slotIdx = offset + ii;
        if (slotIdx >= 0 && slotIdx < slotImages.length) {
          slotImages[slotIdx] = compactImages[ii];
        }
      }
      if (res && res.j) {
        if (ids[offset] === String(snapshot.ids[0])) {
          noteChimeraxRenderViewMatrix(res.j.view_matrix || renderVm);
          firstVolumeCameraNoted = true;
        }
        noteChimeraxRenderViewTurns(res.j.view_turns || renderTurns);
        applyChimeraxIsoMetadata(res.j, ids[offset]);
      }
      syncAnalyzeVolumeChimeraxLoadProgress(
        countNonemptyChimeraxSlots(slotImages),
        progressTotal,
        progressOpts
      );
    }
    function showMergedChimeraxPayload(mergedPayload) {
      var n = mergedPayload.expectedVolumeCount;
      var imgs = mergedPayload.images.slice();
      while (imgs.length < n) imgs.push(null);
      commitVolumePayload({
        volumes: snapshot.volumes.slice(),
        images: imgs,
        ids: mergedPayload.ids.slice(),
        expectedVolumeCount: n
      }, { ready: true });
      lastVolumePayload = mergeVolumePayload(volumePayload());
      var shown = 0;
      if (n > 0 && imgs.length === n) {
        applyChimeraxBatchDisplay({
          volumes: snapshot.volumes.slice(),
          images: imgs,
          expectedVolumeCount: n
        });
        shown = countNonemptyChimeraxSlots(imgs);
        syncTrajVolBottomRegion("chimerax");
        syncTrajVolDockButton();
        syncTrajVolBackendChrome();
        syncManualVolumeScatterHighlight();
        syncTrajChimeraxViewControls();
        syncTrajGifRecordButton();
        syncTrajReverseButton();
      } else {
        var cxPayload = Object.assign({}, volumePayload(), {
          render_backend: "chimerax"
        });
        shown = showChimeraxVolumeGallery(cxPayload);
      }
      if (manualInterpolatedCatalogActive()) {
        syncDirectModeVolumePendingOverlay();
        scheduleTrajGlyphOverlaySync();
      }
      if (shown > 0) {
        setManualInterpolatedTrajectoryStatus({ chimeraxReady: shown });
      }
      updateGenerateVolumesButtonLabel();
      refreshChimeraxWarning();

      notifyPipelineComplete({
        images: imgs.slice(),
        ids: mergedPayload.ids.slice(),
        volumes: snapshot.volumes.slice(),
        expectedVolumeCount: n,
        expected_volume_count: n
      });
      return shown;
    }
    function finalizeChimeraxCatalogBatch() {
      if (!countNonemptyChimeraxSlots(slotImages) && !includeCacheRerender) return 0;
      var merged = countNonemptyChimeraxSlots(slotImages)
        ? mergeChimeraxRerenderByVolId(
            snapshot.images,
            snapshot.ids,
            slotImages,
            ids
          )
        : {
            images: snapshot.images.slice(),
            ids: snapshot.ids.slice(),
            expectedVolumeCount: snapshot.expectedCount
          };
      if (!includeCacheRerender) {
        clearChimeraxRedrawFailure();
        return showMergedChimeraxPayload(merged);
      }
      while (merged.images.length < merged.expectedVolumeCount) merged.images.push(null);
      var catalogDoneForProgress = Math.min(
        progressTotal,
        Math.max(ids.length, countNonemptyChimeraxSlots(slotImages))
      );
      syncAnalyzeVolumeChimeraxLoadProgress(
        catalogDoneForProgress,
        progressTotal,
        progressOpts
      );
      var cacheSlotsForJob = trajectoryCacheBackedSlotIndices(
        merged.expectedVolumeCount,
        merged.images
      );
      if (pipelineRenderIndices && pipelineRenderIndices.length) {
        cacheSlotsForJob = pipelineRenderIndices.filter(function(si) {
          si = Math.floor(Number(si));
          if (!Number.isFinite(si) || si < 0 || si >= merged.expectedVolumeCount) {
            return false;
          }
          return !normalizeChimeraxImageB64(
            si < merged.images.length ? merged.images[si] : null
          );
        });
      }
      // A redraw (rotation, view, level): the bridge draws again frames shown before.
      // If it fails, the frames drawn before come back, the catalog's too, so that
      // the viewer never shows frames of two views side by side.
      var bridgeRedrawsShownFrames = cacheSlotsForJob.some(function(si) {
        return !!normalizeChimeraxImageB64(snapshot.images[si]);
      });
      var cacheN = Math.max(0, cacheSlotsForJob.length);
      var bridgeProgressN = activeVolumeJobTotal("chimerax") || progressTotal;
      if (pipelineRenderIndices && pipelineRenderIndices.length) {
        bridgeProgressN = Math.max(bridgeProgressN, pipelineRenderIndices.length);
      } else if (cacheN > 0) {
        bridgeProgressN = Math.max(bridgeProgressN, cacheN);
      }
      var bridgeJobId = newDecodeJobId();
      fetchTrajectoryCacheChimeraxRerender({
        trackJob: true,
        startProgress: cacheN > 0 || bridgeProgressN > 0,
        decodeJobId: bridgeJobId,
        nVolumes: bridgeProgressN,
        indices: cacheSlotsForJob.length ? cacheSlotsForJob.slice() : null,
        viewSnapshot: viewSnap || (activeRenderViewBatch())
      })
        .then(function(res) {
          if (cxGen !== manualChimeraxLoadGeneration) {
            // Newer catalog load superseded this job — resolve the waiter.
            notifyPipelineComplete({
              images: merged.images.slice(),
              ids: merged.ids.slice(),
              volumes: snapshot.volumes.slice(),
              expectedVolumeCount: merged.expectedVolumeCount,
              expected_volume_count: merged.expectedVolumeCount,
              aborted: true
            });
            return 0;
          }
          if (!res.ok || !res.j || !res.j.ok) {
            var errText = (res.j && res.j.error) || "ChimeraX rendering failed.";
            if (res.j && res.j.need_chimerax) {
              window.alert(res.j.error || "Set CHIMERAX_PATH and try again.");
            }
            // Missing analyze volumes are a decode, not a ChimeraX failure.
            var named = !(ungeneratedCatalogVolumeSelection()
                || (res.j && /No volume file/.test(String(res.j.error || ""))));
            if (named) setTrajFailure(errText);
            trajVolDisplay.setChimeraxRendering(false);
            syncTrajChimeraxViewControls();
            if (bridgeRedrawsShownFrames) {
              endFailedChimeraxRedraw(opts.viewBefore, named);
            } else if (countNonemptyChimeraxSlots(merged.images)) {
              // Surface catalog endpoint frames only — do not mark interior cache
              // slots rendered when the cache bridge failed.
              showMergedChimeraxPayload(merged);
            }
            notifyPipelineComplete({
              images: merged.images.slice(),
              ids: merged.ids.slice(),
              volumes: snapshot.volumes.slice(),
              expectedVolumeCount: merged.expectedVolumeCount,
              expected_volume_count: merged.expectedVolumeCount,
              aborted: true,
              error: errText
            });
            forgetDecodeWhoseCacheIsGone(res.j, res.cacheId);
            return 0;
          }
          applyChimeraxIsoMetadata(res.j);
          noteChimeraxRenderViewTurns(res.j.view_turns || []);
          var denseImgs = Array.isArray(res.j.images) ? res.j.images : [];
          var cacheSlots = cacheReplySlotIndices(res.j, denseImgs.length);
          if (!cacheSlots) cacheSlots = cacheSlotsForJob;
          // The cache reply reports the camera of its first volume. It sets the field
          // only when it drew the path's first volume: first, or later when no catalog
          // request began with it. A render that leaves that volume leaves the field.
          if (cacheSlots[0] === 0
              || (!firstVolumeCameraNoted && cacheSlots.indexOf(0) !== -1)) {
            noteChimeraxRenderViewMatrix(res.j.view_matrix || "");
          }
          merged.images = mergeChimeraxRerenderIntoSparseSlots(
            merged.images,
            denseImgs,
            merged.expectedVolumeCount,
            null,
            null,
            cacheSlots
          );
          if (!countNonemptyChimeraxSlots(merged.images)) {
            notifyPipelineComplete({
              images: merged.images.slice(),
              ids: merged.ids.slice(),
              volumes: snapshot.volumes.slice(),
              expectedVolumeCount: merged.expectedVolumeCount,
              expected_volume_count: merged.expectedVolumeCount
            });
            return 0;
          }
          if (trajectoryJob) {
            syncAnalyzeVolumeChimeraxLoadProgress(progressTotal, progressTotal, progressOpts);
          }
          clearChimeraxRedrawFailure();
          return showMergedChimeraxPayload(merged);
        })
        .catch(function(err) {
          console.error("[cryodrgn] ChimeraX render request failed", err);
          if (cxGen !== manualChimeraxLoadGeneration) {
            notifyPipelineComplete({
              images: merged.images.slice(),
              ids: merged.ids.slice(),
              volumes: snapshot.volumes.slice(),
              expectedVolumeCount: merged.expectedVolumeCount,
              expected_volume_count: merged.expectedVolumeCount,
              aborted: true
            });
            return;
          }
          setTrajStatus("ChimeraX rendering request failed.", false);
          trajVolDisplay.setChimeraxRendering(false);
          syncTrajChimeraxViewControls();
          if (bridgeRedrawsShownFrames) {
            endFailedChimeraxRedraw(opts.viewBefore, true);
          } else if (countNonemptyChimeraxSlots(merged.images)) {
            showMergedChimeraxPayload(merged);
            return;
          }
          notifyPipelineComplete({
            images: merged.images.slice(),
            ids: merged.ids.slice(),
            volumes: snapshot.volumes.slice(),
            expectedVolumeCount: merged.expectedVolumeCount,
            expected_volume_count: merged.expectedVolumeCount
          });
        })
        .finally(function() {
          if (cxGen !== manualChimeraxLoadGeneration) return;
          trajVolDisplay.setChimeraxRendering(false);
          syncTrajChimeraxViewControls();
          clearVolumeViewerJobStatus();
        });
      return 1;
    }
    function loadChunk(offset) {
      if (cxGen !== manualChimeraxLoadGeneration) {
        // Do not clear live chrome — a newer catalog job owns it.
        notifyPipelineComplete({
          images: slotImages.slice(),
          ids: (snapshot.ids || []).slice(),
          volumes: (snapshot.volumes || []).slice(),
          expectedVolumeCount: snapshot.expectedCount,
          expected_volume_count: snapshot.expectedCount,
          aborted: true
        });
        return;
      }
      if (offset >= ids.length) {
        if (!includeCacheRerender) {
          clearLoadOnce();
        } else {
          syncAnalyzeVolumeChimeraxLoadProgress(
            Math.min(progressTotal, ids.length),
            progressTotal,
            progressOpts
          );
        }
        if (!finalizeChimeraxCatalogBatch()) {
          if (!includeCacheRerender) {
            abortChimeraxPipeline("ChimeraX returned no displayable images.");
          } else {
            // includeCacheRerender path always starts the cache bridge (returns 1)
            // or showMerged; a 0 here means nothing to do — still resolve waiter.
            abortChimeraxPipeline(null);
          }
        } else if (!includeCacheRerender) {
          releaseCatalogChimeraxProgressJob();
          trajVolDisplay.setChimeraxRendering(false);
          syncTrajChimeraxViewControls();
        }
        return;
      }
      var chunkIds = ids.slice(offset, offset + MANUAL_VOLUME_PREFETCH_CHUNK);
      var body = { ids: chunkIds, chimerax_cpus: trajChimeraxCpus };
      appendChimeraxIsoPayloadFields(body, viewSnap);
      appendChimeraxViewPayloadFields(body, viewSnap);
      // Colour fields only — server maps analyze volume ids to covariate colours.
      Object.assign(body, trajColorPayloadFields());
      fetch(pageCfg.urls.apiVolumeViewerAnalyzeVolumesChimeraxBatch, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(body)
      })
        .then(jsonReply)
        .then(function(res) {
          if (cxGen !== manualChimeraxLoadGeneration) {
            notifyPipelineComplete({
              images: slotImages.slice(),
              ids: (snapshot.ids || []).slice(),
              volumes: (snapshot.volumes || []).slice(),
              expectedVolumeCount: snapshot.expectedCount,
              expected_volume_count: snapshot.expectedCount,
              aborted: true
            });
            return;
          }
          if (!res.ok || !res.j || !res.j.ok) {
            var errText = (res.j && res.j.error) || "ChimeraX rendering failed.";
            if (res.j && res.j.need_chimerax) {
              window.alert(res.j.error || "Set CHIMERAX_PATH and try again.");
            }
            var missingVolumeFile = ungeneratedCatalogVolumeSelection()
              || (res.j && /No volume file/.test(String(res.j.error || "")));
            abortChimeraxPipeline(missingVolumeFile ? null : errText);
            return;
          }
          accumulateChimeraxChunk(offset, res.j.images || [], res);
          loadChunk(offset + chunkIds.length);
        })
        .catch(function(err) {
          console.error("[cryodrgn] ChimeraX render request failed", err);
          if (cxGen !== manualChimeraxLoadGeneration) {
            notifyPipelineComplete({
              images: slotImages.slice(),
              ids: (snapshot.ids || []).slice(),
              volumes: (snapshot.volumes || []).slice(),
              expectedVolumeCount: snapshot.expectedCount,
              expected_volume_count: snapshot.expectedCount,
              aborted: true
            });
            return;
          }
          abortChimeraxPipeline("ChimeraX rendering request failed.");
        });
    }
    loadChunk(0);
    return true;
  }

  function applyVolumePayloadDisplay(j, backend) {
    if (!j) j = {};
    // Preserve live ChimeraX frames that are about to be replaced / dropped.
    if (backend === "chimerax" && Array.isArray(trajVolDisplay.chimeraxImages)
        && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages) > 0) {
      stashActiveChimeraxRenderingsToHeap({ images: trajVolDisplay.chimeraxImages });
    }
    var sparseExpected = null;
    var sparseImagesBefore = null;
    var sparseSlotIdsBefore = null;
    var cacheBackedSlotIndices = null;
    if (Array.isArray(j.images) && j.images.length) {
      // A cache re-render returns decode-time slot numbers. The page's list is
      // the order after any reorder; use it before this function reads the reply.
      if (Array.isArray(j.slot_indices) && j.slot_indices.length === j.images.length) {
        var pageSlotOrder = cacheReplySlotIndices(j, j.images.length);
        if (pageSlotOrder) j.slot_indices = pageSlotOrder;
      }
      if (volumePayload() && volumeExpectedCount() != null) {
        sparseExpected = Math.max(0, parseInt(volumeExpectedCount(), 10) || 0);
      } else if (trajVolDisplay.expectedVolumeCount != null) {
        sparseExpected = Math.max(0, parseInt(trajVolDisplay.expectedVolumeCount, 10) || 0);
      } else if (directEndpointPathConfigured()) {
        sparseExpected = currentVolumeCount();
      }
      // Prefer the live densified path / slider length. A cache ChimeraX
      // subset response often has expected_volume_count === images.length
      // (e.g. 9 interiors); that must not shrink a 19-tick slider.
      var livePathN = latentTrajectoryPointCount();
      livePathN = Math.max(livePathN, liveTrajectoryDisplaySlotCount());
      if (livePathN >= 2) {
        // Live path is authoritative for slider length (shrink and grow).
        sparseExpected = livePathN;
      } else {
        var trajExpected = trajectoryVolumeExpectedCount();
        if (trajExpected >= 2) {
          sparseExpected = Math.max(sparseExpected || 0, trajExpected);
        }
      }
      // Partial-decode / cache subset: adopt j.expected only when no live path
      // length is available yet (otherwise live path already won above).
      if (j && j.expected_volume_count != null && !(livePathN >= 2)) {
        var jExpected = Math.floor(Number(j.expected_volume_count));
        if (Number.isFinite(jExpected) && jExpected >= 0 && jExpected === j.images.length) {
          var liveExpected = Math.max(sparseExpected || 0, livePathN || 0);
          if (!(liveExpected > jExpected)) {
            sparseExpected = jExpected;
          }
        }
      }
      // Subset cache PNGs with explicit slot_indices always merge into the
      // live sparse slider, even when lengths happen to match.
      var subsetSlotMap = Array.isArray(j.slot_indices)
        && j.slot_indices.length === j.images.length
        && j.slot_indices.length > 0;
      if (sparseExpected > j.images.length || subsetSlotMap) {
        if (!(sparseExpected > j.images.length) && subsetSlotMap) {
          sparseExpected = Math.max(
            sparseExpected || 0,
            livePathN || 0,
            Math.max.apply(null, j.slot_indices.map(function(si) {
              return Math.floor(Number(si)) || 0;
            })) + 1
          );
        }
        var payloadImages = (volumePayload() && Array.isArray(volumeImages()))
          ? volumeImages().slice()
          : [];
        var displayImagesBefore = Array.isArray(trajVolDisplay.chimeraxImages)
          ? trajVolDisplay.chimeraxImages.slice()
          : [];
        // During ChimeraX re-render (`setChimeraxRendering(true, { rerender: true })`),
        // `TrajectoryVolumeDisplay` temporarily clears `trajVolDisplay.chimeraxImages`
        // and keeps only a readiness mask. In that case, we must preserve the
        // previously-rendered images from `lastVolumePayload` (which is not cleared)
        // rather than from the display.
        var lastImagesBefore = (lastVolumePayload && Array.isArray(lastVolumePayload.images))
          ? lastVolumePayload.images.slice()
          : [];
        var displayNonempty = countNonemptyChimeraxSlots(displayImagesBefore);
        var payloadNonempty = countNonemptyChimeraxSlots(payloadImages);
        var lastNonempty = countNonemptyChimeraxSlots(lastImagesBefore);
        // Prefer the preserved snapshot from `lastVolumePayload` when it is
        // shaped like the full sparse slider array. This avoids selecting
        // `volumeImages()`, which may be a compact subset,
        // after we temporarily clear `trajVolDisplay.chimeraxImages`.
        if (lastImagesBefore.length >= sparseExpected && lastNonempty > 0) {
          sparseImagesBefore = lastImagesBefore;
        } else if (lastNonempty > displayNonempty && lastNonempty >= payloadNonempty && lastImagesBefore.length) {
          // If the preserved snapshot is a compact list (null placeholders trimmed),
          // index-based merging can mis-map images into the wrong slot indices and
          // cause formerly-ready ticks to appear inactive after a ChimeraX rerender.
          // When rerender is in-flight, `TrajectoryVolumeDisplay` retains a readiness
          // mask for the slot indices that were previously rendered; use that mask
          // to reconstruct an index-aligned sparse baseline.
          var rerenderMask = trajVolDisplay._chimeraxRerenderReadyMask;
          var remapped = null;
          if (Array.isArray(rerenderMask) && sparseExpected > 0 && rerenderMask.length) {
            var compactReady = [];
            for (var ci = 0; ci < lastImagesBefore.length; ci++) {
              var nb = normalizeChimeraxImageB64(lastImagesBefore[ci]);
              if (nb) compactReady.push(nb);
            }
            if (compactReady.length) {
              remapped = new Array(sparseExpected);
              for (var ri = 0; ri < sparseExpected; ri++) remapped[ri] = null;
              var di = 0;
              var limit = Math.min(sparseExpected, rerenderMask.length);
              for (var mi = 0; mi < limit; mi++) {
                if (rerenderMask[mi]) {
                  remapped[mi] = di < compactReady.length ? compactReady[di] : null;
                  di++;
                }
              }
            }
          }
          sparseImagesBefore = remapped || lastImagesBefore;
        } else if (displayNonempty >= payloadNonempty) {
          sparseImagesBefore = displayImagesBefore;
        } else if (payloadImages.length) {
          sparseImagesBefore = payloadImages;
          if (volumePayload() && Array.isArray(volumeDisplayIds())) {
            sparseSlotIdsBefore = volumeDisplayIds().slice();
          }
        } else if (displayImagesBefore.length) {
          sparseImagesBefore = displayImagesBefore;
        }
        while (sparseImagesBefore && sparseImagesBefore.length < sparseExpected) {
          sparseImagesBefore.push(null);
        }
        if (sparseImagesBefore) {
          // If `j.images` comes from a ChimeraX cache token created via a
          // *partial decode*, then backend re-render returns PNGs for only the
          // newly-decoded subset. In that case, `sparseImagesBefore`
          // contains images from *all* previously-ready slots, so inferring
          // `targetSlotIndices` from it will mis-map the dense PNG list.
          // Prefer an explicit index mapping remembered from the decode job.
          var cacheSlotIndicesOverride = null;
          if (j && Array.isArray(j.slot_indices)
              && Array.isArray(j.images)
              && j.slot_indices.length === j.images.length) {
            cacheSlotIndicesOverride = j.slot_indices.slice();
          } else
          if (j && j.volume_cache_id != null
              && String(j.volume_cache_id) === String(lastTrajectoryVolumeCacheId)
              && Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
              && lastTrajectoryVolumeCacheSlotIndices.length === j.images.length) {
            cacheSlotIndicesOverride = lastTrajectoryVolumeCacheSlotIndices.slice();
          }
          cacheBackedSlotIndices = cacheSlotIndicesOverride
            || trajectoryCacheBackedSlotIndices(sparseExpected, sparseImagesBefore);
        }
      }
    }
    var displaySession = activeTrajectorySession();
    if (displaySession && displaySession.volumes && displaySession.volumes()) {
      var displayVolumes = displaySession.volumes();
      var expectedForSession = Math.max(
        Math.floor(Number(j.expectedVolumeCount || j.expected_volume_count)) || 0,
        latentTrajectoryPointCount(),
        Array.isArray(j.ids) ? j.ids.length : 0,
        Array.isArray(j.volumes) ? j.volumes.length : 0,
        Array.isArray(j.images) ? j.images.length : 0
      );
      expectedForSession = clampVolumeCountToLivePath(expectedForSession);
      if (expectedForSession >= 2) {
        syncSessionVolumesToPath({
          pathN: expectedForSession,
          seedCatalog: isManualTraversalMode() && manualInterpolatedCatalogActive(),
          syncCache: false
        });
      }
      if (j.volumes) {
        displayVolumes.applyDecodeResult(j);
      }
      if (j.images) {
        displayVolumes.applyRenderResult(j);
      }
      clearTrajectoryVolumeInvalidationForPayload(j, expectedForSession);
      // Re-clamp after applyRenderResult (setRendered can grow past pathN).
      if (expectedForSession >= 2) {
        syncSessionVolumesToPath({
          pathN: expectedForSession,
          seedCatalog: false,
          syncCache: false
        });
      }
    }
    mergeVolumePayload(j);
    if (sparseExpected && sparseImagesBefore && Array.isArray(lastVolumePayload.images)) {
      lastVolumePayload.images = mergeChimeraxRerenderIntoSparseSlots(
        sparseImagesBefore,
        lastVolumePayload.images,
        sparseExpected,
        sparseSlotIdsBefore,
        null,
        cacheBackedSlotIndices
      );
      lastVolumePayload.expected_volume_count = sparseExpected;
      if (volumePayload()) {
        patchVolumePayload({
          images: lastVolumePayload.images.slice(),
          expectedVolumeCount: sparseExpected
        }, { skipLastPayload: true });
      }
    }
    applyChimeraxIsoMetadata(j);
    backend = backend || (j && j.render_backend) || currentVolumeRenderBackend();
    var slotImages = volumeSlotImagesFromPayload(lastVolumePayload);
    var chimeraxImgs = backend === "chimerax" ? chimeraxImagesFromPayload(lastVolumePayload) : [];
    var volumes = lastVolumePayload.volumes || [];
    if ((!volumes || !volumes.length)
        && volumePayload() && volumeSlots()) {
      volumes = volumeSlots();
    }
    // Partial-decode / volumes_from_cache lists are dense with ``vol.index``
    // slot tags. Prefer Session's path-aligned sparse volumes so VTK/slice
    // display slots match the slider (otherwise interiors land at 0..n-1 and
    // the last path ticks stay empty until visited somehow).
    if (Array.isArray(j.volumes) && j.volumes.length
        && displaySession && displaySession.volumes && displaySession.volumes()
        && typeof displaySession.volumes().toPayload === "function") {
      var sessionVolPayload = displaySession.volumes().toPayload();
      if (sessionVolPayload && Array.isArray(sessionVolPayload.volumes)
          && sessionVolPayload.volumes.length >= 2) {
        volumes = sessionVolPayload.volumes.slice();
        lastVolumePayload.volumes = volumes.slice();
        if (sessionVolPayload.expected_volume_count != null) {
          lastVolumePayload.expected_volume_count = sessionVolPayload.expected_volume_count;
          lastVolumePayload.expectedVolumeCount = sessionVolPayload.expected_volume_count;
        }
      }
    }
    var displayImages = slotImages.length
      ? slotImages
      : (chimeraxImgs.length ? chimeraxImgs : (lastVolumePayload.images || []));
    var payload = {
      volumes: volumes,
      images: displayImages
    };
    var expectedCount = (volumePayload() && volumeExpectedCount())
      || trajVolDisplay.expectedVolumeCount
      || (latentTrajectoryPointCount())
      || (directEndpointPathConfigured() ? currentVolumeCount() : 0)
      || (displayImages && displayImages.length)
      || volumes.length
      || currentVolumeCount();
    // Prefer live path length: subset cache must not shrink below it, and a
    // stale longer response (PC1×10 after nPoints→4) must not expand past it.
    var liveDisplayN = liveTrajectoryDisplaySlotCount();
    if (liveDisplayN >= 2) {
      expectedCount = liveDisplayN;
    } else if (j.expected_volume_count != null) {
      var jExp = Math.floor(Number(j.expected_volume_count));
      if (Number.isFinite(jExp) && jExp > expectedCount) expectedCount = jExp;
    }
    if (sparseExpected && sparseExpected > expectedCount
        && !(liveDisplayN >= 2 && sparseExpected > liveDisplayN)) {
      expectedCount = sparseExpected;
    }
    expectedCount = clampVolumeCountToLivePath(expectedCount);
    if (expectedCount) {
      payload.expectedVolumeCount = expectedCount;
      payload.volumes = volumes.slice();
      while (payload.volumes.length < expectedCount) payload.volumes.push(null);
      payload.images = displayImages.slice();
      while (payload.images.length < expectedCount) payload.images.push(null);
    }
    if (backend === "chimerax") {
      if (!chimeraxImgs.length) {
        applyChimeraxBatchDisplay(payload);
      }
    } else {
      trajVolDisplay.loadPayload(payload, { deferRender: true });
      trajVolDisplay.setBackend(backend);
      // Paint the focused slot now that every hydrated blob is on the display.
      if (backend === "vtk") {
        trajVolDisplay._renderVtk();
      }
    }
    if (backend === "chimerax") {
      if (trajVolDisplay.expandedBelow) {
        trajVolDisplay.setExpandedBelow(false);
      }
      if (chimeraxImgs.length) {
        var sparseDisplayCount = slotImages.length
          || (lastVolumePayload && lastVolumePayload.expected_volume_count)
          || (volumePayload() && volumeExpectedCount())
          || 0;
        if (slotImages.length > 0 && sparseDisplayCount > slotImages.length) {
          while (slotImages.length < sparseDisplayCount) slotImages.push(null);
        }
        if (slotImages.length > 1 && sparseDisplayCount === slotImages.length) {
          applyChimeraxBatchDisplay({
            volumes: volumes,
            images: slotImages,
            expectedVolumeCount: sparseDisplayCount
          });
          lastVolumePayload = mergeVolumePayload({
            volumes: volumes,
            images: slotImages.slice(),
            expected_volume_count: sparseDisplayCount,
            render_backend: "chimerax"
          });
          if (volumePayload()) {
            patchVolumePayload({
              images: slotImages.slice(),
              expectedVolumeCount: sparseDisplayCount
            }, { skipLastPayload: true });
          }
          syncTrajVolBottomRegion("chimerax");
          syncTrajVolDockButton();
          syncTrajVolBackendChrome();
          syncManualVolumeScatterHighlight();
          syncTrajChimeraxViewControls();
          syncTrajGifRecordButton();
          syncTrajReverseButton();
        } else {
          showChimeraxVolumeGallery(lastVolumePayload);
        }
        if (!trajectoryVolumeFetchInFlight
            && !(trajectoryInteractiveVolumeLoadInFlight())
            && trajectoryHasDisplayableVolumes()) {
          clearVolumeViewerJobStatus();
        }
        syncDirectModeVolumePendingOverlay();
        updateGenerateVolumesButtonLabel();
        noteTrajVolumeCovariateColorSignatureApplied();
        return;
      }
      renderChimeraxVolumeGallery(lastVolumePayload);
    } else {
      trajVolColumn.innerHTML = "";
    }
    if (bottomVolExpanded && backend !== "chimerax") {
      closeTrajVolPopoutModal();
    }
    syncTrajVolBottomRegion(backend);
    syncTrajVolDockButton();
    syncTrajVolBackendChrome();
    syncTrajChimeraxViewControls();
    snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    syncManualVolumeScatterHighlight();
    syncTrajGlyphOverlay();
    syncTrajGifRecordButton();
    syncTrajReverseButton();
    if (!trajectoryVolumeFetchInFlight
        && !(trajectoryInteractiveVolumeLoadInFlight())
        && trajectoryHasDisplayableVolumes()) {
      clearVolumeViewerJobStatus();
      trajVolDisplay.setIncompleteVolumeOverlay(false);
    }
    syncDirectModeVolumePendingOverlay();
    if (!isManualTraversalMode()) updateGenerateVolumesButtonLabel();
    if (backend === "chimerax") {
      noteTrajVolumeCovariateColorSignatureApplied();
    }
  }

  function onTrajVolumeBackendChange(backend) {
    backend = String(backend || "slice").toLowerCase();
    volumeBackendUserSet = true;
    syncTrajVolumeColorCovariateControl();
    if (backend !== "chimerax") {
      trajVolDisplay.setChimeraxRendering(false);
      refreshChimeraxWarning();
    }
    if ((backend === "vtk" || backend === "chimerax") && !canUseVtkOrChimeraxBackend()) {
      ensureSliceBackendWhenVolumesMissing();
      syncTrajVolBackendChrome();
      return;
    }
    if (backend === "chimerax") {
      // Volumes still on their way for the slice or VTK viewer are not shown here: stop
      // those loads, which ends their busy state and loading message now.
      cancelInteractiveVolumeLoad();
      cancelTrajectoryVolumeCacheFetch();
      var cxPayload = activeVolumePayload() || {};
      trajVolDisplay.setBackend("chimerax");
      var hasCxImages = chimeraxImagesFromPayload(cxPayload).length > 0;
      var viewSyncPending = chimeraXViewNeedsRerender();
      var needsRerender = !hasCxImages || viewSyncPending;
      if (needsRerender) {
        if (directTraceBlocksCatalogAutoRender()) {
          trajVolDisplay.setChimeraxRendering(false);
          applyDirectTraceCatalogChromePreservingDisplay();
          updateGenerateVolumesButtonLabel();
          return;
        }
        // Blank prior ChimeraX PNGs immediately when matching a new VTK angle
        // so the previous pose is not shown while the batch re-renders.
        trajVolDisplay.setChimeraxRendering(
          true,
          viewSyncPending ? { rerender: true } : {}
        );
        syncTrajChimeraxViewControls();
        if (analyzeVolumeCatalogSelectionActive() && !hasGeneratedTrajectoryVolumes()) {
          // Do not defer when only the viewing angle changed — otherwise VTK→ChimeraX
          // sync leaves the prior default PNGs on screen.
          if (deferManualWaypointVolumeRerender()
              && !pendingCombinedRenderAfterDecode
              && !viewSyncPending) {
            trajVolDisplay.setChimeraxRendering(false);
            updateGenerateVolumesButtonLabel();
            syncGenerateVolumesButtonVisibility();
            return;
          }
          // Drop a leftover default-view freeze so syncManual captures the VTK matrix.
          if (viewSyncPending) {
            endActiveRenderViewBatch();
          }
          if (syncManualChimeraxDisplay()) {
            return;
          }
        }
        if (shouldTriggerVolumeGenerationOnBackendSwitch()) {
          generateTrajectory();
          return;
        }
        // View-angle sync (or missing images) still needs a ChimeraX re-render.
        // Drop any leftover default-view freeze before capturing the synced camera.
        if (viewSyncPending) {
          endActiveRenderViewBatch();
        }
        requestTrajChimeraxViewRerender(
          viewSyncPending ? "Matching VTK viewing angle\u2026" : "Rendering ChimeraX views\u2026"
        );
        syncGenerateVolumesButtonVisibility();
        return;
      } else {
        trajVolDisplay.setChimeraxRendering(false);
      }
      applyVolumePayloadDisplay(cxPayload, "chimerax");
      refreshChimeraxWarning();
      syncTrajChimeraxViewControls();
      syncGenerateVolumesButtonVisibility();
      return;
    }
    if (backend === "vtk" || backend === "slice") {
      if (bottomVolExpanded) closeTrajVolPopoutModal();
      var volPayload = activeVolumePayload() || {};
      if (analyzeVolumeCatalogSelectionActive()) {
        ensureInteractiveBackendVolumes(backend, { userInitiated: true });
        syncGenerateVolumesButtonVisibility();
        updateGenerateVolumesButtonLabel();
        return;
      }
      if (!payloadHasVolumeB64(volPayload) && lastTrajectoryVolumeCacheId) {
        if (fetchTrajectoryVolumesFromCache(backend)) {
          syncGenerateVolumesButtonVisibility();
          return;
        }
      }
      if (!payloadHasVolumeB64(volPayload)) {
        if (shouldTriggerVolumeGenerationOnBackendSwitch()) {
          generateTrajectory();
          return;
        }
      }
      applyVolumePayloadDisplay(volPayload, backend);
      syncManualVolumeScatterHighlight();
      syncGenerateVolumesButtonVisibility();
      return;
    }
    trajVolDisplay.setBackend(backend);
    syncGenerateVolumesButtonVisibility();
  }

  function volumeNavTickLabels(total) {
    total = Number(total);
    if (!isFinite(total) || total < 1) return [];
    var labelSession = activeTrajectorySession();
    var labelVolumes = labelSession && labelSession.volumes ? labelSession.volumes() : null;
    if (labelVolumes && labelVolumes.slotCount && labelVolumes.slotCount() >= total) {
      var matchLabels = [];
      for (var li = 0; li < total; li++) {
        if (!isManualTraversalMode() && !hasAnchorIndices()
            && isScatterDirectOrNearestMode()
            && (trajectoryTickIsDetachedFromParticle(li)
              || (trajectoryMode === "direct"
                && trajectorySlotVolumeInvalidated(li)))) {
          matchLabels.push(volumeSliderTrajTickLabel(li));
          continue;
        }
        // Nearest snap: labels follow live trajPlotRows particle identity.
        // Always take this branch when a row exists — custom:* has no catalog
        // label (traj-vol), and we must not fall through to leftover Session
        // catalog endpoint ids (pc1:0 / pc1:9) after clearDetached.
        if (!isManualTraversalMode() && !hasAnchorIndices()
            && trajectoryMode === "nearest"
            && trajPlotRows && trajPlotRows.length === total) {
          var nearRow = Number(trajPlotRows[li]);
          if (Number.isFinite(nearRow) && nearRow >= 0) {
            // Prefer particle-keyed custom:* (dataset row) over catalog vol_id
            // so snapped ends are not relabelled PC1 merely because that row
            // also appears in the analyze catalog.
            var particleId = "custom:" + String(nearRow);
            var nearLabel = volumeSliderTickLabelFromVolId(particleId);
            matchLabels.push(nearLabel || volumeSliderTrajTickLabel(li));
            continue;
          }
        }
        var match = labelVolumes.matchAt(li);
        if (!isManualTraversalMode() && trajectoryMode === "direct"
            && match && match.matched === false) {
          matchLabels.push(volumeSliderTrajTickLabel(li));
          continue;
        }
        var labelId = labelVolumes.tickLabelAt(li);
        var label = labelId ? volumeSliderTickLabelFromVolId(labelId) : "";
        if (!label && match && match.plot_row != null) {
          var rowId = manualVolumeSlotIdForPlotRow(match.plot_row);
          label = rowId ? volumeSliderTickLabelFromVolId(rowId) : "";
        }
        matchLabels.push(label || volumeSliderTrajTickLabel(li));
      }
      return matchLabels;
    }
    if (isManualTraversalMode()) {
      var pathOwnedIds = manualVolumeDisplayIdsForCurrentPath();
      if (pathOwnedIds.length === total) {
        return pathOwnedIds.map(function(id, idx) {
          if (trajectoryTickIsDetachedFromParticle(idx)) {
            return volumeSliderTrajTickLabel(idx);
          }
          var pathLabel = id ? volumeSliderTickLabelFromVolId(id) : "";
          if (pathLabel) return pathLabel;
          // After Other is deselected, retained PC slots can still have
          // path-owned synthetic ids while media rematch settles. Labels should
          // nevertheless revert to the visible catalog trajectory labels.
          if ((!manualActiveCustomPlotRows || !manualActiveCustomPlotRows.length)
              && manualSelectedVolIds
              && manualSelectedVolIds.length === total
              && idx < manualSelectedVolIds.length
              && !(manualPathEndpointsDisplacedFromDefaults())) {
            var selectedLabel = volumeSliderTickLabelFromVolId(manualSelectedVolIds[idx]);
            if (selectedLabel) return selectedLabel;
          }
          return volumeSliderTrajTickLabel(idx);
        });
      }
      if (manualDirectSnapActive() && total > manualSelectedVolIds.length) {
        var nAnchors = manualSelectedVolIds.length;
        var nPoints = currentNPoints();
        var anchorSlots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
        var interpLabels = [];
        for (var ti = 0; ti < total; ti++) {
          if (trajectoryTickIsDetachedFromParticle(ti)) {
            interpLabels.push(volumeSliderTrajTickLabel(ti));
            continue;
          }
          var anchorIdx = anchorSlots.indexOf(ti);
          if (anchorIdx >= 0) {
            var anchorLabel = volumeSliderTickLabelFromVolId(manualSelectedVolIds[anchorIdx]);
            interpLabels.push(anchorLabel || volumeSliderTrajTickLabel(ti));
          } else {
            interpLabels.push(volumeSliderTrajTickLabel(ti));
          }
        }
        return interpLabels;
      }
      var ids;
      if (manualInterpolatedCatalogActive()
          && volumePayload()
          && Array.isArray(volumeDisplayIds())
          && volumeDisplayIds().length) {
        ids = volumeDisplayIds().slice();
      } else if (volumeDisplayIds().length === total) {
        ids = volumeDisplayIds().slice();
      } else {
        var pathIds = manualVolumeDisplayIdsForCurrentPath();
        var displaced = manualPathEndpointsDisplacedFromDefaults();
        ids = pathIds.length === total ? pathIds : (
          displaced ? pathIds : (
            volumeDisplayIds().length && !manualAnalyzeVolumeIdsMismatch()
              ? volumeDisplayIds().slice()
              : manualSelectedVolIds.slice()
          )
        );
      }
      if (ids.length) {
        return ids.map(function(id, idx) {
          if (trajectoryTickIsDetachedFromParticle(idx)) {
            return volumeSliderTrajTickLabel(idx);
          }
          var tickLabel = volumeSliderTickLabelFromVolId(id);
          if (tickLabel) return tickLabel;
          return volumeSliderTrajTickLabel(idx);
        });
      }
      if (total === 10 && !manualCatalogLoaded) {
        var placeholders = [];
        for (var pi = 0; pi < total; pi++) {
          placeholders.push("PC1\nvol" + String(pi + 1));
        }
        return placeholders;
      }
    }
    // Direct / nearest: prefer particle-row labels while still snapped; freely
    // dragged points fall back to traj-vol labels.
    if (!isManualTraversalMode() && !hasAnchorIndices()
        && trajPlotRows && trajPlotRows.length === total
        && trajectoryMode === "nearest") {
      var nearestLabels = [];
      for (var ni = 0; ni < total; ni++) {
        if (trajectoryTickIsDetachedFromParticle(ni)) {
          nearestLabels.push(volumeSliderTrajTickLabel(ni));
          continue;
        }
        var rowId = manualVolumeSlotIdForPlotRow(trajPlotRows[ni]);
        var rowLabel = rowId ? volumeSliderTickLabelFromVolId(rowId) : "";
        nearestLabels.push(rowLabel || volumeSliderTrajTickLabel(ni));
      }
      return nearestLabels;
    }
    if (directEndpointPathConfigured() && directEndpointVolumeIds.length >= 2) {
      return directEndpointTickLabels(total);
    }
    if (anchorKmeansVolumeIds.length >= 2 && !isManualTraversalMode()) {
      return anchorKmeansVolumeIds.map(function(id, idx) {
        if (trajectoryTickIsDetachedFromParticle(idx)) {
          return volumeSliderTrajTickLabel(idx);
        }
        var tickLabel = volumeSliderTickLabelFromVolId(id);
        if (tickLabel) return tickLabel;
        return volumeSliderTrajTickLabel(idx);
      });
    }
    var labels = [];
    for (var i = 0; i < total; i++) labels.push(volumeSliderTrajTickLabel(i));
    return labels;
  }

  var trajVolDisplay = new CryoTrajectoryVolumeDisplay({
    asideHostEl: document.getElementById("traj-vol-panel-root"),
    asideShellEl: document.getElementById("traj-vol-aside-shell"),
    stableBackendChrome: true,
    displayRowEl: document.getElementById("vslice-display-row"),
    padColumnEl: document.getElementById("vslice-pad-column"),
    underToolsEl: document.getElementById("vslice-under-tools"),
    sliceSliderColumnEl: document.getElementById("vslice-slice-slider-column"),
    isoResetRowEl: document.getElementById("vslice-iso-reset-row"),
    viewportEl: document.getElementById("vslice-viewport"),
    canvasEl: document.getElementById("vslice-canvas"),
    vtkContainerEl: document.getElementById("vslice-vtk-container"),
    controlsDockEl: document.getElementById("vslice-controls-dock"),
    progressEl: document.getElementById("vslice-progress"),
    renderingOverlayEl: document.getElementById("vslice-rendering-overlay"),
    statusEl: null,
    viewMode3dEl: null,
    isoControlsEl: document.getElementById("vslice-iso-controls"),
    isoSliderEl: document.getElementById("vslice-iso-level"),
    sliceControlsRowEl: document.getElementById("vslice-slice-controls-row"),
    rotationLockToolbarEl: document.getElementById("vslice-rotation-lock-toolbar"),
    rotationLockEl: document.getElementById("vslice-rotation-lock"),
    sliceContrastEl: document.getElementById("vslice-slice-contrast"),
    volumeNavEl: document.getElementById("traj-vol-volume-nav"),
    volumeSliderEl: document.getElementById("traj-vol-volume-slider"),
    volumeSliderTicksEl: document.getElementById("traj-vol-volume-slider-ticks"),
    getVolumeNavLabels: volumeNavTickLabels,
    slotReadyAt: function(index) {
      var backend = currentVolumeRenderBackend();
      var readySession = activeTrajectorySession();
      var readyVolumes = readySession && readySession.volumes ? readySession.volumes() : null;
      if (readyVolumes && readyVolumes.slotCount && readyVolumes.slotCount() > index) {
        return readyVolumes.tickReadyAt(index, backend);
      }
      if (backend === "chimerax") {
        return trajectorySlotChimeraxReady(index);
      }
      // VTK / slice: require a hydrated volume_b64, not mere catalog availability
      // (trajectorySlotVtkDecoded is true for all PC1 analyze MRCs).
      return !!trajectorySlotHasVolumeB64(index);
    },
    allowUnreadyVolumeNav: function() {
      // Skip inactive (greyed-out) ticks in every mode — including after
      // choose-waypoints → trace-direct. Activate missing points via
      // Generate / Render, not by focusing them.
      return false;
    },
    expandedHostEl: trajVolExpandedHost,
    btnPanUp: document.getElementById("btn-vslice-pan-up"),
    btnPanDown: document.getElementById("btn-vslice-pan-down"),
    btnPanLeft: document.getElementById("btn-vslice-pan-left"),
    btnPanRight: document.getElementById("btn-vslice-pan-right"),
    btnZoomIn: document.getElementById("btn-vslice-zoom-in"),
    btnZoomOut: document.getElementById("btn-vslice-zoom-out"),
    btnResetView: document.getElementById("btn-vslice-reset-view"),
    vtkSliceControlsEl: document.getElementById("vslice-controls"),
    chimeraxViewControlsEl: document.getElementById("vslice-chimerax-view-controls"),
    captureChimeraxViewSnapshot: function() {
      return captureChimeraxViewSnapshot();
    },
    onSyncVtkViewToChimerax: function(snap) {
      applyVtkViewSyncToChimerax(snap);
    },
    btnDockBelow: btnTrajVolDockBelow,
    backendRadios: Array.prototype.slice.call(
      document.querySelectorAll("input[name=\"traj-vol-backend\"]")
    ),
    onBackendChange: onTrajVolumeBackendChange,
    onDockBelowClick: toggleTrajVolBottomDisplay,
    onFocusChange: function() {
      if (!(isManualTraversalMode() && manualInterpolatedCatalogActive())) {
        engageVolumeDisplayFocus();
      } else {
        rememberDisplayedVolumeFocusIndex(currentVolumeFocusIndex());
      }
      ensureManualVolumeAtFocusLoaded();
      syncManualVolumeScatterHighlight();
      syncTrajGlyphOverlay();
    },
    onChimeraxIsoChange: function(level) {
      requestTrajChimeraxViewRerender("Updating ChimeraX isosurface…");
    },
    onChimeraxShown: function() {
      refreshChimeraxWarning();
    },
    onResetViewClick: resetTrajectoryVolumeView,
    canResetView: trajectoryResetViewEnabled
  });
  // The iso level follows the volume at the path's first point: a catalog volume by its
  // id; a decoded one (no id) is the display's first slot. A particle set's path is its
  // selection, as for a render: a late reply can put the display's slots back as they
  // were before a Reverse or a removal.
  trajVolDisplay.pathFirstVolumeId = function() {
    var first = manualCompactCatalogVolumePathActive()
      ? manualSelectedVolIds[0]
      : volumeDisplayIds()[0];
    return isAnalyzeCatalogVolumeId(first) ? String(first) : null;
  };
  trajVolDisplay.onExpandedBelowChange = function(expanded) {
    if (_trajVolPopoutSyncLock) return;
    bottomVolExpanded = expanded;
    syncTrajVolBottomRegion();
    syncTrajVolDockButton();
    if (expanded) showTrajVolPopoutModalDom();
    else hideTrajVolPopoutModalDom();
  };
  trajVolDisplay.setVtkBundleUrl(TRAJ_VTK_BUNDLE_URL);
  selectTrajVolumeBackend(defaultVolumeBackend());
  syncTrajectoryVolumeChrome();
  syncTrajVolBottomRegion();
  syncTrajVolDockButton();
  syncTrajVolBackendChrome();
  CryoDashModal.wire(trajVolPopoutModal, {
    closeAttr: "data-traj-vol-popout-close",
    restoreFocusEl: btnTrajVolDockBelow,
    onClose: function() {
      if (_trajVolPopoutSyncLock) return;
      _trajVolPopoutSyncLock = true;
      bottomVolExpanded = false;
      if (trajVolDisplay.expandedBelow) {
        trajVolDisplay.setExpandedBelow(false);
      }
      _trajVolPopoutSyncLock = false;
      syncTrajVolBottomRegion();
      syncTrajVolDockButton();
    }
  });

  trajChimeraxViewRotateBtns.forEach(function(btn) {
    btn.addEventListener("click", function() {
      var axis = String(btn.getAttribute("data-traj-chimerax-view-axis") || "").toLowerCase();
      if (axis === "x" || axis === "y" || axis === "z") applyTrajChimeraxViewRotation(axis);
    });
  });
  trajChimeraxViewMatrixInputEl.addEventListener("focus", function() {
    trajChimeraxViewMatrixFieldFocused = true;
  });
  trajChimeraxViewMatrixInputEl.addEventListener("blur", function() {
    trajChimeraxViewMatrixFieldFocused = false;
    syncTrajChimeraxViewMatrixField();
  });
  trajChimeraxViewMatrixInputEl.addEventListener("input", function() {
    trajChimeraxViewMatrixInputDirty = true;
  });
  trajChimeraxViewMatrixApplyBtn.addEventListener("click", applyTrajChimeraxViewMatrixFromField);
  syncTrajChimeraxViewMatrixField();
  syncTrajChimeraxViewControls();

  document.addEventListener("keydown", function(ev) {
    if (ev.key !== "ArrowLeft" && ev.key !== "ArrowRight") return;
    if (!trajectoryVolumeNavActive()) return;
    var tag = ev.target && ev.target.tagName ? String(ev.target.tagName).toLowerCase() : "";
    if (tag === "input" || tag === "textarea" || tag === "select") return;
    if (ev.target && ev.target.isContentEditable) return;
    ev.preventDefault();
    var cur = trajVolDisplay.getFocusIndex();
    if (ev.key === "ArrowLeft") trajVolDisplay.setFocusIndex(cur - 1);
    else trajVolDisplay.setFocusIndex(cur + 1);
  });

  function scatterTrajectoryDragEnabled() {
    return !isManualTraversalMode();
  }

  function pc1VolumeEntries(catalog) {
    return (catalog || []).filter(function(e) {
      return e.kind === "pc" && Number(e.pc) === 1;
    }).sort(function(a, b) {
      return Number(a.sample_index) - Number(b.sample_index);
    });
  }

  function pc1EndpointVolumeIdPair() {
    var pc1 = pc1VolumeEntries(manualCatalog);
    if (pc1.length < 2) return [];
    return [String(pc1[0].id), String(pc1[pc1.length - 1].id)];
  }

  function scatterXYForVolumeId(volId) {
    var marker = manualMarkersByVolId[volId];
    if (!marker) return null;
    if (marker.xy && marker.xy.length === 2) {
      var mx = Number(marker.xy[0]);
      var my = Number(marker.xy[1]);
      if (Number.isFinite(mx) && Number.isFinite(my)) return [mx, my];
    }
    if (marker.plot_row == null) return null;
    return scatterXYForPlotRow(marker.plot_row);
  }

  function setupDirectModePc1Endpoints() {
    if (!manualCatalogLoaded) return false;
    var ids = pc1EndpointVolumeIdPair();
    if (ids.length < 2) return false;
    var startPt = scatterXYForVolumeId(ids[0]);
    var endPt = scatterXYForVolumeId(ids[1]);
    if (!startPt || !endPt) return false;
    startXY = startPt.slice();
    endXY = endPt.slice();
    directEndpointVolumeIds = ids.slice();
    return resetDirectTraversalFromCurrentEndpoints();
  }

  function finishDirectModeSetupAfterCatalog() {
    if (!directModeSetupPending || isManualTraversalMode()) return;
    directModeSetupPending = false;
    var handoff = pendingDirectModeHandoff;
    pendingDirectModeHandoff = null;
    var snapshot = pendingDirectEndpointSnapshot;
    pendingDirectEndpointSnapshot = null;
    if (handoff && handoff.endpoints) {
      applyPreservedScatterDirectPath(
        handoff.endpoints,
        handoff.pathPointCount,
        handoff.endpointVolumeIds
      );
    } else {
      resetScatterDirectNPoints();
      if (!setupDirectModePc1Endpoints() && (!startXY || !endXY)) {
        initDefaultTrajectory(scatterLoadGeneration);
        return;
      }
    }
    if (snapshot && snapshot.ids) {
      directEndpointVolumeIds = snapshot.ids.slice();
      var setupPath = activeTrajectoryPath();
      if (setupPath && typeof setupPath.setEndpointVolumeIds === "function") {
        setupPath.setEndpointVolumeIds(directEndpointVolumeIds);
      }
    }
    var restoredEndpointVolumes = snapshot
      && applyDirectEndpointCatalogDisplay(snapshot);
    if (!restoredEndpointVolumes) {
      applyDirectTraceCatalogChromeWithoutAutoRender();
    }
    syncTraversalModeButtonStates();
    updateGenerateVolumesButtonLabel();
    redrawTrajectoryOverlay();
    syncTrajectoryVolumeChrome();
    var deferredHandoffRestored = !!(snapshot && (snapshot.first || snapshot.last));
    var keepDirectPath = deferredHandoffRestored && trajectoryMode === "direct";
    fetchTrajectoryCoords({
      preserveGeneratedVolumes: deferredHandoffRestored,
      // Nearest (incl. forced for non-PC*/z* axes) must apply snapped traj_xy.
      preserveDirectTracePathXY: keepDirectPath
    });
  }

  function applyDefaultManualPc1Selection(force) {
    if (!isManualTraversalMode()) return;
    if (manualDefaultSelectionApplied && !force) return;
    if (force) {
      manualBootstrapDone = false;
      manualBootstrapPending = false;
    }
    manualDefaultSelectionApplied = true;
    // Requirement: default trajectory is PC1 volumes 1..10 (in sample_index order).
    var pc1 = pc1VolumeEntries(manualCatalog).slice(0, 10);
    if (!pc1.length) return;
    manualSelectedVolIds = pc1.map(function(e) { return String(e.id); });
    resetManualInterpolationArmed();
    persistManualVolumeSelection();
    buildManualPickerRows();
    var session = activeTrajectorySession();
    if (session
        && manualMarkersReady()
        && trajScatterRenderingEverCompleted) {
      // Default PC1 must use catalog sample order + per-volume marker XY, not a
      // leftover visit-order permutation / shared-particle collapse.
      session.rebuildFromSelection({ force: true, preferActiveOrder: false });
    }
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    syncAnchorPathOrderUI();
    syncManualVolumeSliderPreview();
    syncTrajReverseButton();
    if (deferManualWaypointVolumeRerender()) {
      updateGenerateVolumesButtonLabel();
    }
    if (pc1.length >= 2) scheduleManualBootstrap();
  }

  function scheduleManualBootstrap() {
    if (!isManualTraversalMode() || manualSelectedVolIds.length < 2) return;
    if (manualBootstrapDone) return;
    if (!manualCatalogLoaded || !manualMarkersReady()) return;
    if (!trajScatterRenderingEverCompleted) {
      manualBootstrapPending = true;
      return;
    }
    manualBootstrapPending = false;
    window.setTimeout(function() {
      finishManualBootstrap();
    }, 0);
  }

  function manualMarkersReady() {
    for (var i = 0; i < manualSelectedVolIds.length; i++) {
      if (manualMarkersByVolId[manualSelectedVolIds[i]]) return true;
    }
    return Object.keys(manualMarkersByVolId).length > 0;
  }

  var scatterControlsCard = document.getElementById("scatter-controls-card");
  var scatterPlotStack = document.getElementById("scatter-plot-stack");
  var trajVolPanelRootEl = document.getElementById("traj-vol-panel-root");
  var trajControlsHost = document.getElementById("traj-controls-host");
  var trajControlsBusyOverlay = document.getElementById("traj-controls-busy-overlay");
  var trajControlsBusyLabel = trajControlsBusyOverlay
    ? trajControlsBusyOverlay.querySelector(".cryo-traj-controls-busy-overlay__label")
    : null;
  var plotlyStackEl = gd.parentElement;

  var TRAJ_PALETTE_KEYS = {
    Viridis: 1,
    Magma: 1,
    Cividis: 1,
    Turbo: 1,
    Blues: 1,
    Greens: 1,
    Greys: 1,
    Oranges: 1,
    Purples: 1,
    Reds: 1,
    YlGnBu: 1,
    YlOrRd: 1,
    RdBu: 1,
    Portland: 1,
    Jet: 1,
    Hot: 1,
    Blackbody: 1,
    Electric: 1,
    Rainbow: 1,
    Earth: 1,
  };
  function selectedTrajPalette() {
    var r = document.querySelector("input[name=\"traj_palette\"]:checked");
    var v = r && r.value ? String(r.value) : "Viridis";
    return TRAJ_PALETTE_KEYS[v] ? v : "Viridis";
  }

  function fillSelect(sel, values, includeNone) {
    CryoCovariateSelects.fillSelect(sel, values, includeNone, covariateDisplayMap);
  }

  var sx = document.getElementById("sx");
  var sy = document.getElementById("sy");
  var sc = document.getElementById("sc");
  fillSelect(sx, trajAxisCols, false);
  fillSelect(sy, trajAxisCols, false);
  fillSelect(sc, colorCols, true);
  sx.value = trajAxisCols.indexOf(dx) >= 0 ? dx : trajAxisCols[0];
  sy.value = trajAxisCols.indexOf(dy) >= 0 ? dy : trajAxisCols[Math.min(1, trajAxisCols.length - 1)];

  /* Matches scatter_json / particle explorer discrete colour covariates. */
  function trajColorByIsDiscrete() {
    return discreteColorCols.indexOf(sc.value) >= 0;
  }

  function trajDiscreteColorOverridesActive() {
    for (var k in trajDiscreteColorOverrides) {
      if (Object.prototype.hasOwnProperty.call(trajDiscreteColorOverrides, k)) return true;
    }
    return false;
  }

  var trajMenuScrollEl = document.querySelector(".cryo-traj-menu-scroll");
  var trajMenuScrollPreserveTop = null;

  function captureTrajMenuScroll() {
    if (trajMenuScrollEl) trajMenuScrollPreserveTop = trajMenuScrollEl.scrollTop;
  }

  function restoreTrajMenuScroll() {
    if (trajMenuScrollEl == null || trajMenuScrollPreserveTop == null) return;
    trajMenuScrollEl.scrollTop = trajMenuScrollPreserveTop;
    trajMenuScrollPreserveTop = null;
  }

  function syncTrajColorControlsVisibility() {
    var rendering = !!overlay.classList.contains("cryo-plot-rendering-overlay--show");
    var hasColor = !!(sc.value && sc.value !== "none");
    var discrete = hasColor && trajColorByIsDiscrete();
    trajColorControlsFieldset.hidden = !hasColor;
    trajColorContinuousWrap.hidden = !hasColor || discrete;
    trajColorDiscreteWrap.hidden = !hasColor || !discrete;
    trajPaletteSelect.classList.toggle("traj-palette-select--hidden-during-plot-render", rendering);
    if (!hasColor || !discrete) {
      trajColorLegendPanel.hidden = true;
      trajColorLegendPanel.setAttribute("aria-hidden", "true");
    }
    syncTrajScatterColorLegend();
  }

  function syncTrajColorControls() {
    syncTrajColorControlsVisibility();
    var hasColor = !!(sc.value && sc.value !== "none");
    var discrete = hasColor && trajColorByIsDiscrete();
    if (hasColor && discrete && trajColorLegend) {
      captureTrajMenuScroll();
      var refreshPromise = trajColorLegend.refresh({ suppressNotify: true });
      if (refreshPromise && typeof refreshPromise.then === "function") {
        refreshPromise.then(function() {
          requestAnimationFrame(restoreTrajMenuScroll);
        }).catch(function() {
          requestAnimationFrame(restoreTrajMenuScroll);
        });
      }
    }
  }

  function syncTrajPaletteFieldset() {
    syncTrajColorControlsVisibility();
  }

  function cancelPendingTrajScatterAfterPlot() {
    if (pendingTrajScatterAfterPlot) {
      gd.removeListener("plotly_afterplot", pendingTrajScatterAfterPlot);
      pendingTrajScatterAfterPlot = null;
    }
  }

  function clearTrajScatterPlotWatchdog() {
    if (trajScatterPlotWatchdog) {
      clearTimeout(trajScatterPlotWatchdog);
      trajScatterPlotWatchdog = null;
    }
  }

  var _syncTrajectoryUiBusyDepth = 0;

  function trajectoryPathRecalcBusy() {
    // Do not treat pendingAnchorPathOrder alone as a full controls lock —
    // visit-order radios disable themselves, and Reverse must stay available.
    return manualCoordsInFlight || trajectoryCoordsInFlight > 0;
  }

  function trajectoryAddPointsBusy() {
    // Non-blocking scatter re-renders (axis/colour restyle) must not lock the
    // add-points controls — only a full blocking plot overlay does.
    var scatterBlocking = !!(
      overlay.classList
      && overlay.classList.contains("cryo-plot-rendering-overlay--show")
      && !overlay.classList.contains("cryo-plot-rendering-overlay--nonblocking")
    );
    return trajectoryPathRecalcBusy()
      || trajectoryVolumeJobInFlight()
      || scatterBlocking;
  }

  function setNPointsDisabled(reason, on) {
    if (on) nPointsDisabledReasons[reason] = true;
    else delete nPointsDisabledReasons[reason];
    nPointsEl.disabled = Object.keys(nPointsDisabledReasons).length > 0;
    nPointsEl.title = nPointsDisabledReasons.busy ? "Unavailable while rendering." : "";
  }

  /** Lock the Points menu while a change to it would be dropped: a mouse or keyboard
   *  change during a path, decode or render request used to leave the menu on a count
   *  the path does not have. */
  function syncPointsMenuBusyLock() {
    setNPointsDisabled("busy", trajectoryAddPointsBusy());
  }

  function syncManualInterpAddPointsEnabled() {
    var busy = trajectoryAddPointsBusy();
    var title = busy ? "Unavailable while rendering." : "";
    setNPointsDisabled("busy", busy);
    btnTrajManualVolume.disabled = busy;
    btnTrajManualVolume.title = title;
    btnTrajManualGraph.disabled = busy;
    btnTrajManualGraph.title = title;
    manualSnapNPointsEl.disabled = busy;
    manualSnapNPointsEl.title = title;
    manualGraphNPointsEl.disabled = busy;
    manualGraphNPointsEl.title = title;
    maxNeighborsEl.disabled = busy;
    maxNeighborsEl.title = title;
    avgNeighborsEl.disabled = busy;
    avgNeighborsEl.title = title;
    trajManualInterpStack.classList.toggle("cryo-traj-manual-interp-stack--busy", busy);
    trajManualInterpStack.setAttribute("aria-busy", busy ? "true" : "false");
    // Snapshot the counts the path actually has, so a change that arrives after the
    // lock (a key already on its way) can be put back.
    if (!busy) rememberCommittedInterpSelects();
  }

  function rememberCommittedInterpSelects() {
    [manualSnapNPointsEl, manualGraphNPointsEl, maxNeighborsEl, avgNeighborsEl].forEach(function(el) {
      if (el) el._committedValue = el.value;
    });
  }

  /** A select change that the busy handlers would ignore: put the menu back to the
   *  count the path has, and refresh the lock. */
  function restoreSelectIfAddPointsBusy(el) {
    if (!trajectoryAddPointsBusy()) return false;
    if (el && el._committedValue != null) el.value = el._committedValue;
    syncManualInterpAddPointsEnabled();
    return true;
  }

  /** Disable actions whose handlers return immediately while the page is busy.
   *  Deselecting a volume that is already on the path still works; adding one does not. */
  function syncBusyActionLocks() {
    var addBusy = trajectoryAddPointsBusy();
    var pathBusy = trajectoryPathRecalcBusy();
    var title = addBusy || pathBusy ? "Unavailable while rendering." : "";
    btnAnchorRandom.disabled = addBusy;
    btnAnchorRandom.title = addBusy ? "Unavailable while rendering." : "";
    var detail = document.getElementById("vslice-volume-picker-rows");
    if (detail) {
      detail.querySelectorAll(".cryo-vslice-vol-btn").forEach(function(btn) {
        if (btn.classList.contains("cryo-vslice-vol-btn--placeholder")) return;
        // Custom-particle buttons toggle a row that is already registered.
        if (btn.dataset.plotRow) return;
        var selected = btn.classList.contains("cryo-vslice-vol-btn--active");
        if (selected || !addBusy) {
          if (btn.dataset.busyLocked === "add") {
            btn.disabled = false;
            btn.title = "";
            delete btn.dataset.busyLocked;
          }
          return;
        }
        btn.disabled = true;
        btn.title = title;
        btn.dataset.busyLocked = "add";
      });
    }
    var groups = document.getElementById("traj-vol-picker-compact-btns");
    if (!groups) return;
    groups.querySelectorAll(".cryo-traj-vol-group-btn").forEach(function(btn) {
      if (btn.classList.contains("cryo-vslice-vol-btn--placeholder")) return;
      // The Other group applies its change while busy; catalog groups do not
      // while the path itself is recalculating.
      if (btn.dataset.volGroup === "custom") return;
      var fully = btn.classList.contains("cryo-vslice-vol-btn--active");
      if (fully || !pathBusy) {
        if (btn.dataset.busyLocked === "path") {
          btn.disabled = false;
          btn.title = "";
          delete btn.dataset.busyLocked;
        }
        return;
      }
      btn.disabled = true;
      btn.title = title;
      btn.dataset.busyLocked = "path";
    });
  }

  function beginTrajectoryCoordsFetch() {
    trajectoryCoordsInFlight++;
    syncTrajectoryControlsBusy();
  }

  function endTrajectoryCoordsFetch() {
    trajectoryCoordsInFlight = Math.max(0, trajectoryCoordsInFlight - 1);
    syncTrajectoryControlsBusy();
  }

  function syncTrajectoryControlsBusy() {
    var pathBusy = trajectoryPathRecalcBusy();
    if (trajControlsHost) {
      // Greyscale the whole host only while the path itself is recalculating.
      trajControlsHost.classList.toggle("cryo-traj-controls-host--busy", pathBusy);
    }
    if (trajControlsBusyOverlay) {
      trajControlsBusyOverlay.hidden = !pathBusy;
      trajControlsBusyOverlay.setAttribute("aria-hidden", pathBusy ? "false" : "true");
    }
    if (trajControlsBusyLabel) {
      trajControlsBusyLabel.textContent = TRAJECTORY_PATH_BUSY_MESSAGE;
    }
    // Volume / scatter rendering blocks only the add-points fieldset.
    syncManualInterpAddPointsEnabled();
    syncBusyActionLocks();
    syncTrajReverseButton();
    // A scatter double-click made while busy is applied once the page is free.
    // The queue is installed when the plot is wired; earlier syncs have nothing to apply.
    if (typeof flushQueuedScatterPick === "function") flushQueuedScatterPick();
  }

  function syncTrajectoryUiBusy() {
    if (_syncTrajectoryUiBusyDepth > 0) return;
    _syncTrajectoryUiBusyDepth++;
    try {
      var scatterBusy = !!(overlay.classList && overlay.classList.contains("cryo-plot-rendering-overlay--show"));
      var panelInflight = scatterBusy;
      if (scatterPlotStack) scatterPlotStack.classList.toggle("cryo-traj-ui-inflight", panelInflight);
      if (trajVolPanelRootEl) trajVolPanelRootEl.classList.toggle("cryo-traj-ui-inflight", panelInflight);
      syncTrajectoryControlsBusy();
      var volumeJobBusy = trajectoryVolumeJobInFlight();
      trajVolDisplay.setVolumeGenerationBusy(volumeJobBusy);
    } finally {
      _syncTrajectoryUiBusyDepth--;
    }
  }

  // Keep the unified busy state in sync with both overlays even when they toggle
  // outside the explicit codepaths that call `syncTrajectoryUiBusy()`.
  if (typeof MutationObserver !== "undefined") {
    try {
      var _moScatter = new MutationObserver(function() { syncTrajectoryUiBusy(); });
      _moScatter.observe(overlay, { attributes: true, attributeFilter: ["class", "aria-hidden"] });
      var _moVslice = new MutationObserver(function() { syncTrajectoryUiBusy(); });
      _moVslice.observe(vsliceRenderingOverlayEl, { attributes: true, attributeFilter: ["class", "hidden", "aria-hidden"] });
    } catch (e) {
      // If MutationObserver fails for any reason, fallback to the explicit sync calls.
    }
  }

  function setRendering(on) {
    if (on) {
      if (trajScatterRenderingEverCompleted) {
        overlay.classList.add("cryo-plot-rendering-overlay--nonblocking");
      } else {
        overlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
      }
    } else {
      overlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
    }
    overlay.classList.toggle("cryo-plot-rendering-overlay--show", on);
    overlay.setAttribute("aria-hidden", on ? "false" : "true");
    syncTrajPaletteFieldset();
    syncTrajectoryUiBusy();
  }

  function setTrajStatus(msg, showProgress, failed) {
    // Keep a dedicated DOM node for trajectory status so that both:
    //  1) the UI can reflect state changes, and
    //  2) the dashboard smoke tests can reliably detect readiness.
    //
    // The main dashboard UI uses `scatter-plot-status` plus the volume viewer
    // overlays for progress, but automation expects `#traj-status` to exist
    // and contain specific substrings (e.g. "Anchor path", "Latent z ready").
    var el = document.getElementById("traj-status");
    if (!el) {
      el = document.createElement("p");
      el.id = "traj-status";
      el.className = "cryo-dash-legend-note";
      el.setAttribute("aria-live", "polite");
      // Do not perturb layout: keep it off-screen while still satisfying
      // textContent-based assertions.
      el.style.display = "none";
      // Prefer placing it near other plot status elements.
      if (plotStatus && plotStatus.parentElement) {
        plotStatus.parentElement.appendChild(el);
      } else {
        document.body.appendChild(el);
      }
    }
    el.textContent = msg != null ? String(msg) : "";
    showTrajError(msg, failed);
  }

  /** The message of a request that failed: shown whatever its words. */
  function setTrajFailure(msg) {
    setTrajStatus(msg, false, true);
  }

  var decodeProgressPollTimer = 0;
  var decodeProgressPollGen = 0;
  var volumePartialPollTimer = 0;

  function decodingStatusMessage(nVolumes, nGpus, pct) {
    nVolumes = Math.max(0, parseInt(nVolumes, 10) || 0);
    nGpus = Math.max(1, parseInt(nGpus, 10) || 1);
    pct = Math.max(0, Math.min(100, Math.round(Number(pct) || 0)));
    var gpuWord = nGpus === 1 ? "GPU" : "GPUs";
    var volWord = volumeCountNoun(nVolumes);
    return "Decoding " + nVolumes + " " + volWord + " with " + nGpus + " " + gpuWord + ", "
      + pct + "% complete";
  }

  function setDecodingStatus(nVolumes, nGpus, pct) {
    var msg = decodingStatusMessage(nVolumes, nGpus, pct);
    setVolumeViewerJobStatus(msg, true);
  }

  function stopDecodeProgressPoll() {
    if (decodeProgressPollTimer) {
      clearInterval(decodeProgressPollTimer);
      decodeProgressPollTimer = 0;
    }
    decodeProgressPollGen++;
  }

  function stopVolumePartialPoll() {
    if (volumePartialPollTimer) {
      clearInterval(volumePartialPollTimer);
      volumePartialPollTimer = 0;
    }
  }

  function pipelineStatusMessage(nVolumes, decodeDone, renderDone, nGpus, nCpus) {
    nVolumes = Math.max(0, parseInt(nVolumes, 10) || 0);
    decodeDone = Math.max(0, parseInt(decodeDone, 10) || 0);
    renderDone = Math.max(0, parseInt(renderDone, 10) || 0);
    nGpus = Math.max(1, parseInt(nGpus, 10) || 1);
    nCpus = Math.max(1, parseInt(nCpus, 10) || 1);
    var gpuWord = nGpus === 1 ? "GPU" : "GPUs";
    var cpuWord = nCpus === 1 ? "CPU" : "CPUs";
    return "Decoding " + decodeDone + "/" + nVolumes + " on " + nGpus + " " + gpuWord
      + " · Rendering " + renderDone + "/" + nVolumes + " on " + nCpus + " " + cpuWord;
  }

  function setPipelineStatus(nVolumes, decodeDone, renderDone, nGpus, nCpus) {
    var msg = pipelineStatusMessage(nVolumes, decodeDone, renderDone, nGpus, nCpus);
    setVolumeViewerJobStatus(msg, true);
  }

  function chimeraxRenderingStatusMessage(nVolumes, nCpus, pct, rerender) {
    nVolumes = Math.max(0, parseInt(nVolumes, 10) || 0);
    nCpus = Math.max(1, parseInt(nCpus, 10) || 1);
    pct = Math.max(0, Math.min(100, Math.round(Number(pct) || 0)));
    var cpuWord = nCpus === 1 ? "CPU" : "CPUs";
    var verb = rerender ? "Re-rendering" : "Rendering";
    var volWord = volumeCountNoun(nVolumes);
    return verb + " " + nVolumes + " " + volWord + " with " + nCpus + " " + cpuWord + ", "
      + pct + "% complete";
  }

  function applyVolumeJobProgressSnapshot(j, defaults) {
    defaults = defaults || {};
    var phase = j && j.phase ? String(j.phase) : (defaults.initialPhase || "decode");
    // The client-tracked batch total (this job's frozen scope) always wins
    // over whatever the server reports — it never shrinks mid-job the way a
    // live debt/catalog recompute would, so it can't disagree with the phase
    // this message was just formatted for.
    var jobTotal = volumeJobScopedTotal(defaults, phase);
    var serverTotal = j && j.total != null
      ? Math.max(0, parseInt(j.total, 10) || 0)
      : 0;
    var total = jobTotal > 0 ? jobTotal : serverTotal;
    var pct = j && j.percent != null ? j.percent : 0;
    if (phase === "pipeline") {
      var pGpus = j && j.n_gpus != null ? j.n_gpus
        : (j && j.workers != null ? j.workers : defaults.nGpus);
      var pCpus = j && j.n_cpus != null ? j.n_cpus
        : (defaults.nCpus || trajChimeraxCpus);
      var decodeDone = j && j.decode_done != null ? j.decode_done : 0;
      var renderDone = j && j.render_done != null ? j.render_done : pct;
      if (total > 0) {
        decodeDone = Math.min(total, decodeDone);
        renderDone = Math.min(total, renderDone);
      }
      setPipelineStatus(total, decodeDone, renderDone, pGpus, pCpus);
      return;
    }
    if (phase === "chimerax") {
      var cpus = j && j.n_cpus != null ? j.n_cpus
        : (j && j.workers != null ? j.workers : defaults.nCpus);
      var rerender = chimeraxProgressSaysRerender(defaults, defaults.indices);
      var cxMsg = chimeraxRenderingStatusMessage(total, cpus, pct, rerender);
      setVolumeViewerJobStatus(cxMsg, true);
      return;
    }
    var gpus = j && j.n_gpus != null ? j.n_gpus
      : (j && j.workers != null ? j.workers : defaults.nGpus);
    setDecodingStatus(total, gpus, pct);
  }

  function startVolumeJobProgressPoll(jobId, defaults) {
    stopDecodeProgressPoll();
    if (!jobId) return;
    defaults = defaults || {};
    var phase = (defaults.initialPhase === "chimerax" || !!defaults.rerender) ? "chimerax" : "decode";
    // Keep an already-begun batch (e.g. onRenderStart already froze it via
    // beginActiveVolumeJob); otherwise adopt indices or nVolumes once — never
    // max() competing estimates.
    if (activeVolumeJobTotal(phase) < 1) {
      if (Array.isArray(defaults.indices) && defaults.indices.length) {
        beginActiveVolumeJob(phase, defaults.indices);
      } else if (defaults.nVolumes != null) {
        beginActiveVolumeJob(phase, defaults.nVolumes);
      }
    }
    var myPoll = ++decodeProgressPollGen;
    // The server knows a job only from when it begins it (after computing the
    // path) until it is over: unknown means done only once the job said it was
    // (100%). Unknown before that leaves the last line as it is.
    var jobSaidDone = false;
    applyVolumeJobProgressSnapshot({
      phase: phase,
      total: activeVolumeJobTotal(phase) || defaults.nVolumes,
      percent: 0,
      n_gpus: defaults.nGpus,
      n_cpus: defaults.nCpus,
      rerender: defaults.rerender
    }, defaults);
    decodeProgressPollTimer = setInterval(function() {
      if (myPoll !== decodeProgressPollGen) return;
      fetch(TRAJ_DECODE_PROGRESS_URL + "?job_id=" + encodeURIComponent(jobId))
        .then(jsonReply)
        .then(function(res) {
          if (myPoll !== decodeProgressPollGen) return;
          if (!res.ok || !res.j || !res.j.ok) {
            if (jobSaidDone && trajectoryVolumeJobInFlight() && jobId === activeVolumeJobId) {
              var assembleTotal = volumeJobScopedTotal(defaults, phase);
              var assembling = (phase === "chimerax")
                ? chimeraxRenderingStatusMessage(
                    assembleTotal,
                    defaults.nCpus || trajChimeraxCpus,
                    100,
                    chimeraxProgressSaysRerender(defaults, defaults.indices))
                : decodingStatusMessage(
                    assembleTotal,
                    defaults.nGpus || trajDecodeGpuCount,
                    100
                  );
              assembling = assembling.replace(/complete\.?$/, "complete — assembling response…");
              setVolumeViewerJobStatus(assembling, true);
            }
            return;
          }
          jobSaidDone = Number(res.j.percent) >= 100;
          applyVolumeJobProgressSnapshot(res.j, defaults);
        })
        .catch(function() {});
    }, 400);
  }

  function newDecodeJobId() {
    if (typeof crypto !== "undefined" && typeof crypto.randomUUID === "function") {
      return crypto.randomUUID();
    }
    return "dj-" + Date.now() + "-" + Math.random().toString(36).slice(2);
  }

  function activeNPointsElement() {
    if (isManualTraversalMode()) {
      return isGraphTraversalActive() ? manualGraphNPointsEl : manualSnapNPointsEl;
    }
    return nPointsEl;
  }

  function manualPointsMinN() {
    return 1;
  }

  function scatterPointsMinN() {
    return (hasAnchorIndices() && currentAnchorTraversalMode() === "direct") ? 0 : 2;
  }

  function syncNPointsSelectorRange(el, minN, defaultN) {
    if (!el) return;
    var current = parseInt(el.value, 10);
    if (!Number.isFinite(current)) current = defaultN;
    var next = Math.max(minN, Math.min(20, current));
    if (String(el.options[0] && el.options[0].value) === String(minN)) {
      el.value = String(next);
      return;
    }
    el.innerHTML = "";
    for (var i = minN; i <= 20; i++) {
      var o = document.createElement("option");
      o.value = String(i);
      o.textContent = String(i);
      el.appendChild(o);
    }
    el.value = String(next);
  }

  function currentNPoints() {
    var el = activeNPointsElement();
    var n = parseInt(el && el.value, 10);
    if (!Number.isFinite(n)) {
      n = isManualTraversalMode() ? DEFAULT_MANUAL_TRAJ_N_POINTS : DEFAULT_DIRECT_TRAJ_N_POINTS;
    }
    var minN = isManualTraversalMode() ? manualPointsMinN() : scatterPointsMinN();
    n = Math.max(minN, Math.min(20, n));
    return n;
  }

  function syncPointsSelectorRange() {
    if (isManualTraversalMode()) {
      syncNPointsSelectorRange(
        manualSnapNPointsEl, manualPointsMinN(), DEFAULT_MANUAL_TRAJ_N_POINTS
      );
      syncNPointsSelectorRange(
        manualGraphNPointsEl, manualPointsMinN(), DEFAULT_MANUAL_TRAJ_N_POINTS
      );
      return;
    }
    syncNPointsSelectorRange(nPointsEl, scatterPointsMinN(), DEFAULT_DIRECT_TRAJ_N_POINTS);
  }

  function currentMaxNeighbors() {
    var n = parseInt(maxNeighborsEl.value, 10);
    if (!Number.isFinite(n)) n = 10;
    return Math.max(2, Math.min(20, n));
  }

  function currentAvgNeighbors() {
    var n = parseInt(avgNeighborsEl.value, 10);
    if (!Number.isFinite(n)) n = 5;
    return Math.max(2, Math.min(20, n));
  }

  function requestedAnchorNPoints(mode) {
    if (mode === "direct") {
      if (isManualTraversalMode() && (manualVolumeSnapActive || manualParticleSnapPathActive)) {
        return readManualSnapNPoints();
      }
      return 0;
    }
    return currentNPoints();
  }

  function hasAnchorIndices() {
    var path = currentPath;
    if (path && typeof path.hasAnchors === "function") return path.hasAnchors();
    return !!(anchorIndicesActive && anchorIndicesActive.length >= 2);
  }

  function isManualTraversalMode() {
    return trajectoryMode === "manual";
  }

  function isGraphTraversalActive() {
    return isManualTraversalMode() && graphTraversalActive;
  }

  function isSnapToNearestActive() {
    return !isManualTraversalMode() && !hasAnchorIndices() && trajectoryMode === "nearest";
  }

  function currentVolumeRenderBackend() {
    var r = document.querySelector("input[name=\"traj-vol-backend\"]:checked");
    var v = r && r.value ? String(r.value) : "vtk";
    return (v === "chimerax" || v === "slice") ? v : "vtk";
  }

  function analyzeVolumeCatalogFullyCoversPath() {
    return catalogDecodedTrajectoryFullyCoversPath();
  }


  function shouldPreserveAnalyzeVolumeDisplayOnCoordsRefresh() {
    if (hasGeneratedTrajectoryVolumes()) return false;
    if (directEndpointCatalogDisplayActive()) return true;
    return analyzeVolumeCatalogSelectionActive()
      && analyzeVolumeCatalogDisplayReady();
  }

  function refreshPreservedAnalyzeVolumeDisplay() {
    if (!shouldPreserveAnalyzeVolumeDisplayOnCoordsRefresh()) return false;
    syncTrajVolBackendChrome();
    syncGenerateVolumesButtonVisibility();
    resetVolumeDisplayFocusEngaged();
    syncManualVolumeScatterHighlight();
    syncTrajGlyphOverlay();
    if (directTraceBlocksCatalogAutoRender()
        && isScatterDirectOrNearestMode()) {
      syncDirectTraceEndpointCatalogFromPath({ handoffOrReset: true });
      if (directTraceHasInvalidatedVolumeSlots()) {
        syncDirectTraceEndpointVolumesInViewer();
      } else if (trajectoryHasDisplayableVolumes()) {
        syncDirectTraceEndpointVolumesInViewer();
      } else {
        applyDirectTraceCatalogChromePreservingDisplay();
      }
    } else {
      applyManualAnalyzeVolumeDisplay(preferredAnalyzeVolumeBackend());
    }
    snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    trajVolDisplay._syncVolumeNavChrome();
    syncDirectModeVolumePendingOverlay();
    return true;
  }

  function hasStaleTrajectoryVolumes() {
    return directTraceUi.hasAnyStale();
  }

  function trajectorySlotCatalogVolumeId(index) {
    index = Math.floor(Number(index));
    if (index < 0) return null;
    if (directEndpointPathConfigured() || directTraceEndpointCatalogDeferActive()
        || (directTraceCatalogCacheRenderBridgeActive())) {
      var endpointTotal = Math.max(
        trajectoryVolumeExpectedCount(),
        latentTrajectoryPointCount(),
        currentVolumeCount() || 0
      );
      if (endpointTotal >= 2 && directEndpointVolumeIds.length >= 2) {
        if (index === 0) return String(directEndpointVolumeIds[0]);
        if (index === endpointTotal - 1) return String(directEndpointVolumeIds[1]);
      }
    }
    var pathN = latentTrajectoryPointCount();
    // After PC1→PC2 (etc.) the slider may still show the prior group's ids until
    // invalidateManualVolumeDisplayForSelectionChange repaints — never debt-count
    // against stale display ids.
    if (isManualTraversalMode()
        && manualAnalyzeVolumeIdsMismatch()
        && index < manualSelectedVolIds.length) {
      return String(manualSelectedVolIds[index]);
    }
    var interpPath = isManualTraversalMode() && (
      (manualInterpolatedCatalogActive())
      || (manualInterpolationArmed())
      || (manualTrajectoryHasInteriorSamples())
    );
    // Only trust index→volId maps that are aligned to the live path. Compact
    // catalog selection fallbacks (manualSelectedVolIds[i]) mis-label interior
    // slots as anchors after interpolation and under-count Generate.
    if (volumeDisplayIds() && index < volumeDisplayIds().length && volumeDisplayIds()[index]) {
      if (!interpPath || !pathN || volumeDisplayIds().length === pathN) {
        return String(volumeDisplayIds()[index]);
      }
    }
    if (volumePayload() && volumeDisplayIds()
        && index < volumeDisplayIds().length && volumeDisplayIds()[index]) {
      var payloadIds = volumeDisplayIds();
      if (!interpPath || !pathN || payloadIds.length === pathN) {
        return String(payloadIds[index]);
      }
    }
    if (interpPath) return null;
    var activeIds = activeAnalyzeVolumeIds();
    if (index < activeIds.length && activeIds[index]) return String(activeIds[index]);
    if (isManualTraversalMode() && index < manualSelectedVolIds.length
        && !(manualPathEndpointsDisplacedFromDefaults())) {
      return String(manualSelectedVolIds[index]);
    }
    return null;
  }

  function anchorRowAtDirectPathSlot(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return null;
    if (trajPlotRows && index < trajPlotRows.length && trajPlotRows.length >= 2) {
      var plotted = Number(trajPlotRows[index]);
      if (isFinite(plotted)) return plotted;
    }
    if (!anchorIndicesActive || anchorIndicesActive.length < 2) return null;
    var nAnchors = anchorIndicesActive.length;
    var pathN = latentTrajectoryPointCount();
    if (!(pathN >= 2)) pathN = nAnchors;
    if (pathN === nAnchors) {
      return index < nAnchors ? Number(anchorIndicesActive[index]) : null;
    }
    if ((pathN - 1) % (nAnchors - 1) !== 0) return null;
    var perSeg = (pathN - 1) / (nAnchors - 1);
    if (perSeg < 1 || index % perSeg !== 0) return null;
    var anchorAt = index / perSeg;
    if (anchorAt < 0 || anchorAt >= nAnchors) return null;
    return Number(anchorIndicesActive[anchorAt]);
  }

  function kmeansVolumeIdForPlotRow(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow) || !manualMarkersByPlotRow) return null;
    var marker = manualMarkersByPlotRow[plotRow];
    if (!marker || marker.kind !== "kmeans" || !marker.vol_id) return null;
    if (!catalogVolumeFileAvailable(marker.vol_id)) return null;
    return String(marker.vol_id);
  }

  /**
   * A typed direct-tab anchor is this catalog volume only when the volume is
   * that particle. A PC sample's nearest particle is a display hint, and a
   * catalog id left over from the previous path is not this anchor.
   */
  function catalogVolumeIsTypedAnchor(volId, index) {
    var entry = manualCatalogById[volId];
    if (!entry || entry.kind === "pc") return false;
    if (entry.kind !== "kmeans") return false;
    var anchorRow = anchorRowAtDirectPathSlot(index);
    var prow = plotRowForManualVolId(volId);
    return anchorRow != null && prow != null && Number(prow) === Number(anchorRow);
  }

  function trajectorySlotCatalogVtkAvailable(index) {
    var typedAnchors = hasAnchorIndices() && !isManualTraversalMode()
      && !(manualSelectedVolIds && manualSelectedVolIds.length);
    if (typedAnchors) {
      var kmId = kmeansVolumeIdForPlotRow(anchorRowAtDirectPathSlot(index));
      if (kmId) return true;
    }
    var volId = trajectorySlotCatalogVolumeId(index);
    if (!volId || !manualCatalogById || !manualCatalogById[volId]) return false;
    // A catalog id with no ``vol_*.mrc`` is a latent sample, not a volume.
    if (!catalogVolumeFileAvailable(volId)) return false;
    if (typedAnchors) return catalogVolumeIsTypedAnchor(volId, index);
    return true;
  }

  function catalogDecodedTrajectoryFullyCoversPath() {
    if (hasStaleTrajectoryVolumes()) return false;
    if (hasGeneratedTrajectoryVolumes()) return false;
    if (!analyzeVolumeCatalogSelectionActive()) return false;
    if (isManualTraversalMode()) {
      // Other / random waypoints need decode even when every PC catalog slot
      // already has analyze VTK — never treat that as a fully covered path.
      if (manualWaypointDecodePathActive()) {
        return false;
      }
      if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.length > 0) {
        return false;
      }
      if (manualInterpolatedCatalogActive()) return false;
      if (manualTrajectoryHasInteriorSamples()) return false;
      if (graphTraversalActive && hasAnchorIndices()) return false;
      if (manualPathEndpointsDisplacedFromDefaults()) {
        return false;
      }
    } else if (directTraceCatalogHasInteriorSamples()) {
      return false;
    }
    var total = trajectoryVolumeExpectedCount();
    if (total < 2) return false;
    var catalogN = manualSelectedVolIds && manualSelectedVolIds.length >= 2
      ? manualSelectedVolIds.length
      : 0;
    if (catalogN >= 2 && total > catalogN) return false;
    for (var i = 0; i < total; i++) {
      if (!trajectorySlotCatalogVtkAvailable(i)) return false;
    }
    return true;
  }

  function trajectorySlotCacheDecoded(index) {
    index = Math.floor(Number(index));
    if (index < 0 || !lastTrajectoryVolumeCacheId) return false;
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes()) {
      var vs = session.volumes();
      if (vs.cacheId && String(vs.cacheId() || "") === String(lastTrajectoryVolumeCacheId)) {
        var subset = vs.subsetSlotIndices();
        if (subset && subset.length) return subset.indexOf(index) >= 0;
        if (vs.isDecoded(index)) return true;
      }
    }
    if (Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        && lastTrajectoryVolumeCacheSlotIndices.length) {
      return lastTrajectoryVolumeCacheSlotIndices.indexOf(index) >= 0;
    }
    // Dense full-path Generate cache (no explicit slot list).
    return generatedTrajectoryVolumeCount > index;
  }

  function directTraceInteriorSlotIndex(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return false;
    if (!isScatterDirectOrNearestMode()) {
      return false;
    }
    if (hasAnchorIndices()) return false;
    var total = latentTrajectoryPointCount();
    if (total < 2) total = currentVolumeCount();
    if (total < 3) return false;
    return index > 0 && index < total - 1;
  }

  function trajectorySlotHasVolumeB64(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return false;
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes()) {
      var vs = session.volumes();
      if (vs.isVtkHydrated(index)) return true;
      if (typeof vs.volumes === "function") {
        var sessVols = vs.volumes() || [];
        if (index < sessVols.length && sessVols[index] && sessVols[index].volume_b64) {
          return true;
        }
      }
    }
    if (volumeSlots() && index < volumeSlots().length) {
      var manualSlot = volumeSlots()[index];
      if (manualSlot && manualSlot.volume_b64) return true;
    }
    if (volumePayload()) {
      var payloadSlots = volumeSlots() || [];
      if (index < payloadSlots.length && payloadSlots[index] && payloadSlots[index].volume_b64) {
        return true;
      }
    }
    if (lastVolumePayload && lastVolumePayload.volumes && index < lastVolumePayload.volumes.length) {
      var cachedVol = lastVolumePayload.volumes[index];
      if (cachedVol && cachedVol.volume_b64) return true;
    }
    if (trajVolDisplay.volumes && index < trajVolDisplay.volumes.length) {
      var displayVol = trajVolDisplay.volumes[index];
      if (displayVol && displayVol.volume_b64) return true;
    }
    return false;
  }

  /**
   * True when this path slot owes a fresh decode/render (dragged off its prior
   * latent sample, nearest-snap move, or Session markStale). Heap / catalog
   * leftovers must not satisfy debt while this is set.
   *
   * ``trajectoryTickIsDetachedFromParticle`` is label-only (traj-vol vs catalog);
   * it must not block tick readiness after a successful Decode+Render.
   */
  function trajectorySlotVolumeInvalidated(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return false;
    if (trajVolumeStaleAt[index]) return true;
    var session = activeTrajectorySession();
    var vols = session && session.volumes ? session.volumes() : null;
    if (vols && vols.isStale(index)) {
      return true;
    }
    if (vols && vols.slotCount && vols.slotCount() > index
        && vols.matchAt(index).matched === false) {
      return true;
    }
    return false;
  }

  function trajectorySlotVtkDecoded(index) {
    index = Math.floor(Number(index));
    if (index < 0) return false;
    // Freely moved / displaced direct-trace points need a fresh decode at the
    // new latent coordinate — prior catalog VTK, cache markers, or heap frames
    // no longer apply.
    if (trajectorySlotVolumeInvalidated(index)) return false;
    var session = activeTrajectorySession();
    // Direct-trace interiors, and freely dragged endpoints (detached from their
    // catalog particle), need path-local ChimeraX media. Catalog VTK leftovers
    // at the old particle must not zero Decode/Render debt after an endpoint move.
    var directDetachedEndpoint = isScatterDirectOrNearestMode()
      && !(hasAnchorIndices())
      && trajectoryTickIsDetachedFromParticle(index)
      && !directTraceInteriorSlotIndex(index);
    if (directTraceInteriorSlotIndex(index) || directDetachedEndpoint) {
      return trajectorySlotChimeraxReady(index);
    }
    // Real VTK blob always counts.
    if (trajectorySlotHasVolumeB64(index)) return true;
    // Generate with omit_volume_transfer marks slots via the MRC cache token.
    if (trajectorySlotCacheDecoded(index)) return true;
    // Catalog VTK only via path-aligned display/payload ids (see
    // trajectorySlotCatalogVolumeId). Never via compact selection index.
    if (trajectorySlotCatalogVtkAvailable(index)) return true;
    // VolumeState isDecoded includes bare {decoded:true} catalog bookkeeping
    // markers. After densify→Other those markers can land on custom:* interiors
    // without blob/cache/catalog VTK and must not zero Decode debt.
    if (session && session.volumes && session.volumes()
        && typeof session.volumes().isDecoded === "function"
        && session.volumes().isDecoded(index)) {
      if (typeof session.volumes().isVtkHydrated === "function"
          && session.volumes().isVtkHydrated(index)) {
        return true;
      }
      var cacheId = typeof session.volumes().cacheId === "function"
        ? String(session.volumes().cacheId() || "")
        : "";
      if (cacheId && trajectorySlotCacheDecoded(index)) return true;
      return false;
    }
    return false;
  }

  function trajectorySlotChimeraxReady(index) {
    index = Math.floor(Number(index));
    if (index < 0) return false;
    if (trajectorySlotVolumeInvalidated(index)) return false;
    if (!catalogSlotVolumeIdMatchesSelection(index)) return false;
    var session = activeTrajectorySession();
    var vols = session && session.volumes ? session.volumes() : null;
    // When Session owns this path index, tick readiness is Session render state
    // only — same source as volume-slider inactive ticks. Heap / display
    // leftovers must not under-count Decode/Render after densify.
    if (vols && vols.slotCount && vols.slotCount() > index) {
      return vols.tickReadyAt(index, "chimerax");
    }
    if (trajVolDisplay._chimeraxImageReadyAt(index)) {
      return true;
    }
    // Identity-stable heap frames survive reverse / visit-order when Session
    // does not yet own the slot. Never use the heap for invalidated slots.
    var key = chimeraxRenderingHeapKeyForSlot(index);
    var volId = chimeraxRenderingHeapVolumeIdAt(index);
    var hit = null;
    if (volId) {
      hit = trajRenderingHeap.getForVolume(volId, key);
    } else if (key) {
      hit = trajRenderingHeap.get(key);
    }
    if (hit) return true;
    return false;
  }

  /**
   * Compact catalog (PC1×10 / PC2×10): a slot is ready only when display and
   * Session agree on the selected volume id at that index. Stops PC1 ChimeraX
   * frames from zeroing render debt after switching to another catalog group.
   */
  function catalogSlotVolumeIdMatchesSelection(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return true;
    if (!isManualTraversalMode()
        || !manualSelectedVolIds
        || index >= manualSelectedVolIds.length) {
      return true;
    }
    var compactDebt = manualCompactCatalogDebtModeActive();
    if (!compactDebt) return true;
    var wantId = String(manualSelectedVolIds[index]);
    var dispIds = volumeDisplayIds();
    if (dispIds && index < dispIds.length && dispIds[index]
        && String(dispIds[index]) !== wantId) {
      return false;
    }
    var session = activeTrajectorySession();
    var vols = session && session.volumes ? session.volumes() : null;
    if (vols && typeof vols.ids === "function" && vols.slotCount && vols.slotCount() > index) {
      var sessId = (vols.ids() || [])[index];
      if (sessId && String(sessId) !== wantId) return false;
    }
    return true;
  }

  function allTrajectorySlotsVtkDecoded() {
    var total = trajectoryVolumeExpectedCount();
    if (total < 1) return false;
    for (var i = 0; i < total; i++) {
      if (!trajectorySlotVtkDecoded(i)) return false;
    }
    return true;
  }

  function trajectoryVolumeReadyAt(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return false;
    if (trajectorySlotVolumeInvalidated(index)) {
      return false;
    }
    if (trajVolDisplay.backend === "chimerax") {
      return !!trajVolDisplay._chimeraxImageReadyAt(index);
    }
    return !!trajVolDisplay._volumeReadyAt(index);
  }

  function hasNonStaleDecodedTrajectoryVolumes() {
    if (!isScatterDirectOrNearestMode() || hasAnchorIndices()) return false;
    var total = currentVolumeCount();
    for (var i = 0; i < total; i++) {
      if (trajectoryVolumeReadyAt(i)) return true;
    }
    return false;
  }

  function clearTrajectoryVolumePayloadSlot(index) {
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return;
    var curImgs = volumeImages() || [];
    if (curImgs[index]) {
      stashChimeraxImageToHeap(index, curImgs[index]);
    }
    if (lastVolumePayload) {
      if (lastVolumePayload.volumes && index < lastVolumePayload.volumes.length) {
        lastVolumePayload.volumes[index] = null;
      }
      if (lastVolumePayload.images && index < lastVolumePayload.images.length) {
        lastVolumePayload.images[index] = null;
      }
    }
    var vols = volumeSlots() || [];
    var imgs = curImgs.slice();
    var n = Math.max(
      vols.length,
      imgs.length,
      index + 1,
      (Number(volumeExpectedCount())) || 0,
      currentVolumeCount() || 0
    );
    vols = vols.slice();
    while (vols.length < n) vols.push(null);
    while (imgs.length < n) imgs.push(null);
    vols[index] = null;
    imgs[index] = null;
    patchVolumePayload({
      volumes: vols,
      images: imgs,
      expectedVolumeCount: n >= 2 ? n : undefined
    });
    if (Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        && lastTrajectoryVolumeCacheSlotIndices.length) {
      lastTrajectoryVolumeCacheSlotIndices = lastTrajectoryVolumeCacheSlotIndices.filter(function(si) {
        return Math.floor(Number(si)) !== index;
      });
    }
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes()) {
      var sessionVols = session.volumes();
      sessionVols.setDecoded(index, null);
      sessionVols.setRendered(index, null);
      sessionVols.markStale(index);
    }
  }

  function invalidateTrajectoryVolumeAtIndex(index, opts) {
    opts = opts || {};
    index = Math.floor(Number(index));
    if (!Number.isFinite(index) || index < 0) return;
    // Free-drag off a latent sample: drop heap frames for this identity so a
    // later Decode/Render cannot treat the old PNG as already rendered.
    // Nearest-snap (markDetached:false) may keep particle-keyed heap frames.
    if (opts.markDetached === false) {
      if (Array.isArray(trajVolDisplay.chimeraxImages)) {
        stashChimeraxImageToHeap(index, trajVolDisplay.chimeraxImages[index]);
      }
    } else {
      forgetChimeraxHeapForSlot(index);
    }
    directTraceUi.markStale(index);
    bindDirectTraceInvalidationAliases();
    if (!opts.preserveGenerateToken) {
      lastTrajectoryVolumeCacheId = "";
      generatedTrajectoryVolumeCount = 0;
      // Drop Session cache identity too — otherwise the next patchVolumePayload
      // / syncVolumeCacheFromSession restores lastTrajectoryVolumeCacheId and
      // Generate treats freely moved endpoints as already covered.
      var clearSession = activeTrajectorySession();
      if (clearSession && clearSession.volumes && clearSession.volumes()
          && typeof clearSession.volumes().setGenerated === "function") {
        clearSession.volumes().setGenerated(false, "");
      }
    }
    clearTrajectoryVolumePayloadSlot(index);
    trajVolDisplay.clearVolumeAt(index);
    // Nearest-snap invalidation keeps particle tick labels (points are on
    // particles); free-drag invalidation marks detached for traj-vol labels.
    if (opts.markDetached !== false) {
      markTrajectoryTickDetachedFromParticle(index);
    }
    syncDirectModeVolumePendingOverlay();
    syncGenerateVolumesButtonVisibility();
    updateGenerateVolumesButtonLabel();
    syncManualVolumeSliderTickLabels();
  }

  function resetTrajectoryVolumeStaleState() {
    directTraceUi.clearAllInvalidation();
    bindDirectTraceInvalidationAliases();
  }

  function draggedTrajectoryVolumeIndex() {
    if (dragPointIndex >= 0) return dragPointIndex;
    if (dragEndpoint === "start") return 0;
    if (dragEndpoint === "end") {
      if (editableTrajXY && editableTrajXY.length) return editableTrajXY.length - 1;
      return Math.max(0, currentVolumeCount() - 1);
    }
    return -1;
  }

  function invalidateDraggedTrajectoryVolumeTick() {
    if (!isScatterDirectOrNearestMode() || hasAnchorIndices()) return false;
    var idx = draggedTrajectoryVolumeIndex();
    if (idx < 0) return false;
    if (directTraceUi.isDragInvalidated(idx)) return true;
    directTraceUi.markDragInvalidated(idx);
    bindDirectTraceInvalidationAliases();
    invalidateTrajectoryVolumeAtIndex(idx);
    return true;
  }

  function generateVolumesActionEnabled() {
    if (catalogDecodedTrajectoryFullyCoversPath()) {
      // Compact catalog covers ChimeraX without Generate, but VTK/slice still
      // owes Decode for inactive ticks that lack volume_b64.
      var interactiveOwesDecode = isInteractiveVolumeBackend()
        && trajectoryVolumesToGenerateCount() > 0;
      if (!interactiveOwesDecode) return false;
    }
    if (isManualTraversalMode()) {
      if (trajectoryDecodeJobInFlight()) return false;
      // Other / random waypoints and densified interiors both need decode —
      // treat them the same for enablement (path geometry stays undensified).
      // So does a PC traversal whose volume files are not on disk, and any selection
      // that holds a volume without its file (K1 with PC1·1).
      if (manualWaypointDecodePathActive() || ungeneratedCatalogVolumeSelection()
          || manualSelectedVolIds.some(function(id) {
            return !catalogVolumeFileAvailable(id);
          })) {
        return trajectoryVolumesToGenerateCount() > 0;
      }
      // Compact catalog + VTK/slice with unhydrated interiors.
      if (isInteractiveVolumeBackend()) {
        return trajectoryVolumesToGenerateCount() > 0;
      }
      return false;
    }
    if (!scatterTrajectoryPathReady()) return false;
    if (trajectoryDecodeJobInFlight()) return false;
    if (hasStaleTrajectoryVolumes()) return true;
    if (directEndpointPathConfigured() && !hasGeneratedTrajectoryVolumes()) {
      return trajectoryVolumesToGenerateCount() > 0;
    }
    if (!lastTrajectoryVolumeCacheId) return true;
    return trajectoryVolumesToGenerateCount() > 0;
  }

  /** Every position of the path holds a volume of the last decode, the volumes Save
   * writes: none is a file of cryodrgn analyze or a volume of an earlier decode. */
  function decodeCoversWholePath() {
    var slots = lastTrajectoryVolumeCacheSlotIndices;
    var n = latentTrajectoryPointCount();
    return hasGeneratedTrajectoryVolumes() && Array.isArray(slots) && n > 0
      && slots.length === n;
  }

  /** The waypoint tab, on a path that no one decode made whole: Save would leave out
   * some of its volumes (all of them when they are cryodrgn analyze's files). */
  function waypointPathNotDecodedWhole() {
    return isManualTraversalMode() && !decodeCoversWholePath();
  }

  function saveVolumesActionEnabled() {
    if (isInteractiveVolumeBackend()) {
      return false;
    }
    if (waypointPathNotDecodedWhole()) return false;
    if (analyzeVolumeCatalogFullyCoversPath()) return false;
    if (!lastTrajectoryVolumeCacheId) return false;
    return !trajectoryDecodeJobInFlight();
  }

  function saveVolumesButtonTitle(saveEnabled) {
    if (saveEnabled) return "";
    if (isInteractiveVolumeBackend()) {
      return "Save volumes is only available in ChimeraX mode.";
    }
    if (waypointPathNotDecodedWhole() && hasGeneratedTrajectoryVolumes()) {
      return "Only a path whose volumes all come from one decode can be saved; this one "
        + "also has volumes of cryodrgn analyze or of an earlier decode.";
    }
    if (waypointPathNotDecodedWhole() || analyzeVolumeCatalogFullyCoversPath()) {
      return "Volumes are loaded from cryodrgn analyze output; nothing new to save.";
    }
    if (!lastTrajectoryVolumeCacheId) {
      return "Decode volumes first.";
    }
    return "";
  }

  function syncGenerateVolumesButtonVisibility() {
    reconcileChimeraxRenderingFlag();
    btnGenerateVolumesEl.hidden = false;
    var genEnabled = decodeRenderVolumesActionEnabled();
    btnGenerateVolumesEl.disabled = !genEnabled;
    var interactiveBackend = isInteractiveVolumeBackend();
    btnGenerateVolumesEl.title = !genEnabled && !trajectoryVolumeActionBusy()
      ? (interactiveBackend
        ? "Outstanding volumes need Decode for VTK / 2D display."
        : (catalogDecodedTrajectoryFullyCoversPath()
        && trajectoryVolumesOutstandingRenderCount() < 1
        ? "Volumes and ChimeraX images are already available."
        : ((isManualTraversalMode()
            && (manualInterpolatedCatalogActive()
              || (manualWaypointDecodePathActive())))
          ? "Decode and/or render volumes for the current trajectory."
          : (scatterTrajectoryPathReady() && !isManualTraversalMode()
            ? "Volumes for the current selection are already loaded."
            : ""))))
      : (genEnabled
        ? (interactiveBackend
          ? "Decode outstanding volumes for VTK / 2D display."
          : "Decode outstanding volumes and render ChimeraX images.")
        : "");
    btnSaveVolumesEl.hidden = false;
    var saveEnabled = saveVolumesActionEnabled();
    btnSaveVolumesEl.disabled = !saveEnabled;
    btnSaveVolumesEl.title = saveVolumesButtonTitle(saveEnabled);
    if (!updateGenerateVolumesButtonLabel._fromVisibilitySync) {
      updateGenerateVolumesButtonLabel._fromVisibilitySync = true;
      try {
        updateGenerateVolumesButtonLabel();
      } finally {
        updateGenerateVolumesButtonLabel._fromVisibilitySync = false;
      }
    }
  }

  function deferredCatalogAnchorSelectionCount() {
    if (isManualTraversalMode() || directTraceTraversalMode()) {
      return manualAnchorPlotRowsFromSelection().length;
    }
    return hasAnchorIndices() ? anchorIndicesActive.length : 0;
  }

  function clearManualVolumeViewerIfSelectionEmpty() {
    if (hasGeneratedTrajectoryVolumes()) return false;
    if (isManualTraversalMode()) {
      if (manualAnchorPlotRowsFromSelection().length > 0) return false;
    } else if (manualSelectedVolIds.length > 0 || hasAnchorIndices()) {
      return false;
    } else if (directEndpointPathConfigured()) {
      return false;
    }
    clearManualAnalyzeVolumeDisplay();
    setAnalyzeVolumeLoadStatus(false);
    trajVolDisplay.setChimeraxRendering(false);
    syncTrajVolBackendChrome();
    return true;
  }

  function ensureManualVolumeViewerOrRenderOption() {
    if (!deferManualWaypointVolumeRerender()) return;
    if (deferredCatalogAnchorSelectionCount() < 2) {
      updateGenerateVolumesButtonLabel();
      return;
    }
    prepareDeferredCatalogVolumeChrome();
    updateGenerateVolumesButtonLabel();
  }

  function syncManualVolumeViewerForWaypointSelection() {
    if (hasGeneratedTrajectoryVolumes()) return;
    if (!deferManualWaypointVolumeRerender()) {
      if (isManualTraversalMode()) syncManualVolumeDisplay();
      return;
    }
    if (isManualTraversalMode()) {
      if (clearManualVolumeViewerIfSelectionEmpty()) {
        updateGenerateVolumesButtonLabel();
        return;
      }
      if (deferredCatalogAnchorSelectionCount() < 2) {
        clearManualAnalyzeVolumeDisplay();
        setAnalyzeVolumeLoadStatus(false);
        trajVolDisplay.setChimeraxRendering(false);
        syncTrajVolBackendChrome();
        updateGenerateVolumesButtonLabel();
        return;
      }
    } else if (hasAnchorIndices()) {
      if (deferredCatalogAnchorSelectionCount() < 2
          || (anchorKmeansVolumeIds.length < 2 && manualSelectedVolIds.length < 2)) {
        clearManualAnalyzeVolumeDisplay();
        setAnalyzeVolumeLoadStatus(false);
        trajVolDisplay.setChimeraxRendering(false);
        syncTrajVolBackendChrome();
        updateGenerateVolumesButtonLabel();
        return;
      }
    }
    ensureManualVolumeViewerOrRenderOption();
  }

  function rerenderVolumesActionEnabled() {
    if (!renderVolumesUiVisible()) return false;
    if (trajectoryVolumeJobInFlight()) return false;
    if ((manualCompactCatalogDebtModeActive())
        || catalogAnchorRenderModeActive()
        || directEndpointAnchorRenderModeActive()) {
      return trajectoryVolumesToRenderCount() > 0;
    }
    // After Generate (cache token) or when the densified path still owes ChimeraX
    // frames, allow Render even if some catalog anchors lack client VTK blobs.
    if (hasGeneratedTrajectoryVolumes() && lastTrajectoryVolumeCacheId) {
      return trajectoryVolumesToRenderCount() > 0;
    }
    if (trajectoryVolumesToRenderCount() > 0
        && (manualInterpolatedCatalogActive()
          || manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples()
          || (manualWaypointDecodePathActive())
          || hasGeneratedTrajectoryVolumes())) {
      return true;
    }
    if (!allTrajectorySlotsVtkDecoded()) return false;
    return trajectoryVolumesToRenderCount() > 0;
  }

  function renderVolumesUiVisible() {
    if (deferManualWaypointVolumeRerender()) return true;
    if (catalogAnchorRenderModeActive()) return true;
    if (directEndpointAnchorRenderModeActive()) return true;
    if (hasGeneratedTrajectoryVolumes()) return true;
    if (isManualTraversalMode()
        && (manualInterpolatedCatalogActive()
          || manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples()
          || (manualWaypointDecodePathActive()))) {
      return latentTrajectoryPointCount() >= 2 || trajectoryVolumeExpectedCount() >= 2;
    }
    if (hasAnchorIndices() && directTraceCatalogHasInteriorSamples()) return true;
    return false;
  }

  function decodeRenderVolumesActionEnabled() {
    reconcileChimeraxRenderingFlag();
    if (trajectoryVolumeActionBusy()) return false;
    // VTK / 2D slice: allow decode-only. ChimeraX PNG re-render is not applicable
    // on interactive backends (that used to hard-disable this button and strand
    // densified direct-trace interiors after PC1 → VTK).
    if (isInteractiveVolumeBackend()) {
      var interactiveDebts = trajectoryDecodeRenderDebts();
      var interactiveDecodeN = interactiveDebts && interactiveDebts.decode != null
        ? interactiveDebts.decode
        : (trajectoryVolumesToGenerateCount());
      if (interactiveDecodeN == null || !Number.isFinite(interactiveDecodeN)) {
        interactiveDecodeN = 0;
      }
      return interactiveDecodeN > 0;
    }
    if (manualCompactCatalogDebtModeActive()) {
      var compactRenderN = catalogAnchorsMissingChimeraxCount();
      if (compactRenderN < 1
          && manualCatalogSelectionDiffersFromDisplay()
          && manualSelectedVolIds.length >= 2) {
        compactRenderN = manualSelectedVolIds.length;
      }
      if (compactRenderN > 0) return true;
      var compactDecodeN = trajectoryVolumesToGenerateCount();
      if (generateVolumesActionEnabled() && compactDecodeN > 0) return true;
      return false;
    }
    var decodeN = trajectoryVolumesToGenerateCount();
    if (generateVolumesActionEnabled() && decodeN > 0) return true;
    if (rerenderVolumesActionEnabled()) return true;
    var renderN = trajectoryVolumesOutstandingRenderCount();
    if (decodeN > 0 && renderN > 0 && scatterTrajectoryPathReady()) return true;
    // Random waypoints and densified interiors share this gate: any outstanding
    // decode or render debt on a manual waypoint path enables Decode/Render.
    var waypointDecode = manualWaypointDecodePathActive();
    if (isManualTraversalMode()
        && (waypointDecode
          || manualInterpolatedCatalogActive()
          || manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples()
          || (graphTraversalActive && hasAnchorIndices()))
        && (decodeN > 0 || renderN > 0)) {
      return true;
    }
    return false;
  }

  function buildDecodeRenderVolumesButtonLabel(decodeN, renderN) {
    decodeN = Math.max(0, Math.floor(Number(decodeN)) || 0);
    renderN = Math.max(0, Math.floor(Number(renderN)) || 0);
    // While the page is still loading (scatter / catalog / path), keep the
    // generic label. Numbered debt appears only after first paint is ready.
    if (!isTrajDecodeRenderChromeReady()) {
      return "Decode and render volumes";
    }
    // Same outstanding set: one combined count (e.g. PC1→direct interiors).
    if (decodeN > 0 && decodeN === renderN) {
      return "Decode and render\n" + decodeN + " " + volumeCountNoun(decodeN);
    }
    if (decodeN > 0 && renderN > 0) {
      return "Decode " + decodeN + " " + volumeCountNoun(decodeN)
        + "\nand render " + renderN + " " + volumeCountNoun(renderN);
    }
    if (decodeN > 0) {
      // VTK / 2D decode hydrates the interactive viewer; keep the same user-facing
      // phrasing as ChimeraX ("Decode and render") even when PNG render debt is 0.
      return "Decode and render\n" + decodeN + " " + volumeCountNoun(decodeN);
    }
    if (renderN > 0) {
      return "Render " + renderN + " " + volumeCountNoun(renderN);
    }
    return "Decode and render volumes";
  }

  function shouldShowRemoveIndicesButton() {
    if (isManualTraversalMode()) return false;
    if (!hasAnchorIndices()) return false;
    // Catalog particle sets use the picker for membership (choose-waypoints
    // parity) — do not offer a separate "Remove indices" control.
    if (particleSetDrivenDirectPath()) {
      return false;
    }
    return true;
  }

  function syncManualModeChrome() {
    var manual = isManualTraversalMode();
    var trajAnchorWrap = document.getElementById("traj-anchor-wrap");
    syncGenerateVolumesButtonVisibility();
    if (trajAnchorWrap) trajAnchorWrap.hidden = false;
    if (!manual) {
      if (manualSelectedVolIds.length) {
        syncManualVolumeScatterHighlight();
      } else {
        clearManualVolumeScatterHighlight();
      }
      var showRemove = shouldShowRemoveIndicesButton();
      btnAnchorRemove.classList.toggle("cryo-traj-remove--visible", showRemove);
      btnAnchorRemove.setAttribute("aria-hidden", showRemove ? "false" : "true");
      updateGenerateVolumesButtonLabel();
    } else {
      if (manualSelectedVolIds.length) syncManualVolumeScatterHighlight();
      updateGenerateVolumesButtonLabel();
    }
    syncTrajReverseButton();
  }

  function manualCatalogGroupEntries(groupKey) {
    if (groupKey === "custom") {
      return manualCustomPlotRowsForPicker().map(function(row) {
        return { kind: "custom", plot_row: Number(row), id: "custom:" + String(row) };
      });
    }
    if (groupKey === "kmeans") {
      return manualCatalog.filter(function(e) { return e.kind === "kmeans"; })
        .sort(function(a, b) {
          return Number(a.cluster_label) - Number(b.cluster_label);
        });
    }
    var pcNum = groupKey === "pc1" ? 1 : (groupKey === "pc2" ? 2 : 0);
    if (!pcNum) return [];
    return manualCatalog.filter(function(e) {
      return e.kind === "pc" && Number(e.pc) === pcNum;
    }).sort(function(a, b) {
      return Number(a.sample_index) - Number(b.sample_index);
    });
  }

  function buildManualMarkersByPlotRow() {
    manualMarkersByPlotRow = {};
    Object.keys(manualMarkersByVolId).forEach(function(volId) {
      var marker = manualMarkersByVolId[volId];
      if (!marker || marker.plot_row == null || !isFinite(Number(marker.plot_row))) return;
      // A PC sample's nearest particle is where the marker is drawn. It is not
      // that particle, so it must not become the particle's volume identity.
      if (marker.kind === "pc") return;
      var row = Number(marker.plot_row);
      var prev = manualMarkersByPlotRow[row];
      if (prev && prev.kind === "kmeans" && marker.kind !== "kmeans") return;
      manualMarkersByPlotRow[row] = marker;
    });
  }

  function manualCustomParticleSetLabel() {
    return "Other";
  }

  /**
   * Other (custom) particle-set cells in stable menu order.
   * Deselection does not reshuffle; trajectory visit-order changes do.
   */
  function manualCustomPlotRowsForPicker() {
    ensureManualCustomPlotRowsDisplayOrderCoverage();
    var customSet = {};
    (manualCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row) && row >= 0) customSet[row] = true;
    });
    var out = [];
    var seen = {};
    (manualCustomPlotRowsDisplayOrder || []).forEach(function(row) {
      row = Number(row);
      if (!customSet[row] || seen[row]) return;
      seen[row] = true;
      out.push(row);
    });
    (manualCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (!customSet[row] || seen[row]) return;
      seen[row] = true;
      out.push(row);
      manualCustomPlotRowsDisplayOrder.push(row);
    });
    return out;
  }

  function ensureManualCustomPlotRowsDisplayOrderCoverage() {
    if (!manualCustomPlotRowsDisplayOrder) manualCustomPlotRowsDisplayOrder = [];
    var seen = {};
    manualCustomPlotRowsDisplayOrder = manualCustomPlotRowsDisplayOrder.map(Number).filter(function(row) {
      if (!isFinite(row) || row < 0 || seen[row]) return false;
      if (manualCustomPlotRows.indexOf(row) < 0) return false;
      seen[row] = true;
      return true;
    });
  }

  function uniqueCustomPlotRowsOnTrajectoryPath() {
    var customSet = {};
    (manualCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row) && row >= 0) customSet[row] = true;
    });
    var pathRows = null;
    if (trajPlotRows && trajPlotRows.length >= 2) {
      pathRows = trajPlotRows;
    } else if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
      pathRows = anchorIndicesActive;
    }
    if (!pathRows || !pathRows.length) return [];
    var out = [];
    var seen = {};
    for (var i = 0; i < pathRows.length; i++) {
      var pr = Number(pathRows[i]);
      if (!customSet[pr] || seen[pr]) continue;
      seen[pr] = true;
      out.push(pr);
    }
    return out;
  }

  function isRowListSubsequence(sub, full) {
    if (!sub || !sub.length) return true;
    if (!full || !full.length) return false;
    var j = 0;
    for (var i = 0; i < full.length && j < sub.length; i++) {
      if (Number(full[i]) === Number(sub[j])) j++;
    }
    return j === sub.length;
  }

  function sameRowList(a, b) {
    if (!a || !b || a.length !== b.length) return false;
    for (var i = 0; i < a.length; i++) {
      if (Number(a[i]) !== Number(b[i])) return false;
    }
    return true;
  }

  function applyOnPathCustomPermutationToDisplayOrder(pathOrder) {
    ensureManualCustomPlotRowsDisplayOrderCoverage();
    var pathSet = {};
    (pathOrder || []).forEach(function(row) { pathSet[Number(row)] = true; });
    var display = manualCustomPlotRowsForPicker();
    var pi = 0;
    var usedPath = {};
    var next = [];
    for (var i = 0; i < display.length; i++) {
      var row = display[i];
      if (pathSet[row]) {
        while (pi < pathOrder.length && usedPath[pathOrder[pi]]) pi++;
        if (pi < pathOrder.length) {
          var repl = Number(pathOrder[pi++]);
          usedPath[repl] = true;
          next.push(repl);
          continue;
        }
      }
      next.push(row);
    }
    for (; pi < pathOrder.length; pi++) {
      var extra = Number(pathOrder[pi]);
      if (usedPath[extra]) continue;
      usedPath[extra] = true;
      if (next.indexOf(extra) < 0) next.push(extra);
    }
    manualCustomPlotRowsDisplayOrder = next;
  }

  function insertNewOnPathCustomsIntoDisplayOrder(pathOrder) {
    ensureManualCustomPlotRowsDisplayOrderCoverage();
    var display = manualCustomPlotRowsForPicker();
    var present = {};
    display.forEach(function(row) { present[row] = true; });
    for (var i = 0; i < pathOrder.length; i++) {
      var row = Number(pathOrder[i]);
      if (present[row]) continue;
      var insertAt = display.length;
      for (var back = i - 1; back >= 0; back--) {
        var pred = Number(pathOrder[back]);
        var predIdx = display.indexOf(pred);
        if (predIdx >= 0) {
          insertAt = predIdx + 1;
          break;
        }
      }
      display.splice(insertAt, 0, row);
      present[row] = true;
    }
    manualCustomPlotRowsDisplayOrder = display;
  }

  /**
   * Refresh Other-cell menu order only when the visit order of customs that
   * remain on the trajectory changes (not on mere Other deselection).
   */
  function refreshManualCustomPlotRowsDisplayOrderFromTrajectory() {
    var pathOrder = uniqueCustomPlotRowsOnTrajectoryPath();
    var prev = lastOnPathCustomOrderList || [];
    if (sameRowList(pathOrder, prev)) return false;
    if (isRowListSubsequence(pathOrder, prev)) {
      // Pure removal of on-path customs (e.g. Other deselection) — keep menu order.
      lastOnPathCustomOrderList = pathOrder.slice();
      return false;
    }
    if (isRowListSubsequence(prev, pathOrder)) {
      // Pure addition of on-path customs — insert without reshuffling the rest.
      insertNewOnPathCustomsIntoDisplayOrder(pathOrder);
      lastOnPathCustomOrderList = pathOrder.slice();
      return true;
    }
    applyOnPathCustomPermutationToDisplayOrder(pathOrder);
    lastOnPathCustomOrderList = pathOrder.slice();
    return true;
  }

  function manualCustomPlotRowButtonLabel(plotRow) {
    return "p" + String(plotRow);
  }

  function manualCustomPlotRowActive(plotRow) {
    return manualActiveCustomPlotRows.indexOf(Number(plotRow)) >= 0;
  }

  function catalogAnalyzeVolumePlotRows() {
    var out = {};
    Object.keys(manualMarkersByVolId).forEach(function(volId) {
      var marker = manualMarkersByVolId[volId];
      if (marker && marker.plot_row != null && isFinite(Number(marker.plot_row))) {
        out[Number(marker.plot_row)] = true;
      }
    });
    return out;
  }

  function filterInterpolationOtherPlotRows(trajRows, anchorRows) {
    var anchorSet = {};
    (anchorRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row)) anchorSet[row] = true;
    });
    var out = [];
    (trajRows || []).forEach(function(row) {
      row = Number(row);
      if (!isFinite(row) || row < 0) return;
      if (!anchorSet[row]) out.push(row);
    });
    return out;
  }

  function mergeManualCustomPlotRows(rows, opts) {
    opts = opts || {};
    var activate = opts.activate !== false;
    var activateNewOnly = !!opts.activateNewOnly;
    var skipPickerRebuild = !!opts.skipPickerRebuild;
    var changed = false;
    (rows || []).forEach(function(row) {
      row = Number(row);
      if (!isFinite(row) || row < 0) return;
      var isNew = addManualCustomPlotRow(row);
      if (isNew) changed = true;
      if (activate && (!activateNewOnly || isNew) && manualActiveCustomPlotRows.indexOf(row) < 0) {
        manualActiveCustomPlotRows.push(row);
        changed = true;
      }
    });
    if (!changed) return false;
    orderActiveCustomRowsLikeRegistry();
    persistManualVolumeSelection();
    if (!skipPickerRebuild) buildManualPickerRows();
    return true;
  }

  /**
   * Before Add-random append, register live path waypoints in catalog/custom
   * selection so rebuildFromSelection does not replace the path with only the
   * newly sampled indices.
   */
  function ensureExistingWaypointsTrackedBeforeRandomAppend() {
    if (!isManualTraversalMode()
        && !directTraceTraversalMode()) {
      return;
    }
    var pathRows = directTraceTraversalMode()
      && directTraceLivePlotRowsForAppend();
    if (!pathRows || pathRows.length < 2) {
      pathRows = visitOrderAnchorPlotRows();
    }
    if (!pathRows || pathRows.length < 2) return;

    var customToRegister = [];
    var volIdsToAdd = [];
    var volSeen = {};
    (manualSelectedVolIds || []).forEach(function(id) {
      volSeen[String(id)] = true;
    });

    pathRows.forEach(function(row) {
      row = Number(row);
      if (!Number.isFinite(row) || row < 0) return;
      if (manualActiveCustomPlotRows && manualActiveCustomPlotRows.indexOf(row) >= 0) return;
      if (manualCatalogSelectedPlotRows().indexOf(row) >= 0) {
        return;
      }
      if (isCatalogAnchorPlotRow(row)) {
        var marker = manualMarkersByPlotRow && manualMarkersByPlotRow[row];
        if (marker && marker.vol_id != null) {
          var vid = String(marker.vol_id);
          if (!volSeen[vid]) {
            volIdsToAdd.push(vid);
            volSeen[vid] = true;
          }
        }
        return;
      }
      customToRegister.push(row);
    });

    if (volIdsToAdd.length) {
      manualSelectedVolIds = (manualSelectedVolIds || []).concat(volIdsToAdd);
      persistManualVolumeSelection();
    }
    if (customToRegister.length) {
      mergeManualCustomPlotRows(customToRegister, {
        activate: true,
        activateNewOnly: false,
        skipPickerRebuild: true
      });
    }
  }

  /**
   * Resolve an ordered plot-row list for a densified polyline. Catalog / prior
   * anchors keep their rows on densify ticks; interiors snap to nearest particles
   * so every sample can be treated as a waypoint (Other when non-catalog).
   */
  function plotRowsForDensifiedPathXY(trajXY, anchorRows, nInterp) {
    trajXY = trajXY || [];
    anchorRows = (anchorRows || []).map(Number).filter(function(row) {
      return isFinite(row) && row >= 0;
    });
    if (trajXY.length < 2) return null;
    if (trajPlotRows && trajPlotRows.length === trajXY.length) {
      return trajPlotRows.map(Number);
    }
    nInterp = Math.max(0, Math.floor(Number(nInterp) || 0));
    var slotMap = (anchorRows.length >= 2)
      ? directPathAnchorSlotMap(anchorRows.length, nInterp, trajXY.length)
      : {};
    var rows = [];
    for (var i = 0; i < trajXY.length; i++) {
      var row = null;
      if (Object.prototype.hasOwnProperty.call(slotMap, i)) {
        row = Number(anchorRows[slotMap[i]]);
      } else {
        var pt = trajXY[i];
        row = nearestPlotRowForXY(Number(pt[0]), Number(pt[1]));
      }
      if (!isFinite(row) || row < 0) return null;
      rows.push(Number(row));
    }
    return rows;
  }

  /**
   * Commit a densified / interpolated / snapped polyline as an ordinary waypoint
   * path: new samples become active Other points (same as Add-random). Only the
   * insertion operation differs; decode/render and slots use one path model.
   */
  function promoteDensifiedPathAsOtherWaypoints(plotRows, trajXY) {
    if (!isManualTraversalMode()) return false;
    trajXY = (trajXY && trajXY.length >= 2)
      ? trajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; })
      : null;
    plotRows = (plotRows || []).map(Number).filter(function(row) {
      return isFinite(row) && row >= 0;
    });
    if ((!plotRows || plotRows.length < 2) && trajXY) {
      var anchorRows = manualSnapAnchorRowsInOrder();
      plotRows = plotRowsForDensifiedPathXY(
        trajXY,
        anchorRows,
        readManualSnapNPoints()) || [];
    }
    if (!plotRows || plotRows.length < 2) return false;
    if (!trajXY || trajXY.length !== plotRows.length) {
      var rebuiltXY = trajXYFromPlotRows(plotRows);
      if (!rebuiltXY || rebuiltXY.length !== plotRows.length) return false;
      trajXY = rebuiltXY;
    }
    // Collapse consecutive duplicate snaps so slot ids stay unique, matching
    // how Add-random never repeats the same waypoint index twice.
    var deduped = dedupeConsecutiveSnapPath(plotRows, trajXY);
    plotRows = deduped.plotRows;
    trajXY = deduped.trajXY;
    if (plotRows.length < 2) return false;

    var priorAnchors = {};
    (manualSnapAnchorRowsInOrder() || []).forEach(function(row) {
      priorAnchors[Number(row)] = true;
    });
    (manualCatalogSelectedPlotRows() || []).forEach(function(row) {
      priorAnchors[Number(row)] = true;
    });
    var newOther = filterInterpolationOtherPlotRows(plotRows, Object.keys(priorAnchors).map(Number));
    // Also include any non-catalog row on the path (shared plot_row edge cases).
    var catalogOnly = catalogAnalyzeVolumePlotRows();
    plotRows.forEach(function(row) {
      row = Number(row);
      if (!catalogOnly[row] && newOther.indexOf(row) < 0) newOther.push(row);
    });
    if (newOther.length) {
      mergeManualCustomPlotRows(newOther, {
        activate: true,
        activateNewOnly: false,
        skipPickerRebuild: true
      });
    }

    // Install the full ordered path as waypoints (not a denser sample layer).
    trajPlotRows = plotRows.slice();
    anchorIndicesActive = plotRows.slice();
    anchorTrajXY = trajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    editableTrajXY = null;
    manualInterpTrajectoryCount = 0;
    lastLatentTrajectoryPointCount = plotRows.length;
    manualTrajectoryVolumeIds = [];

    // Clear densify arming only — do not call disarmInterpolation(), which wipes
    // path XY. After promotion the path is ordinary waypoints + Other.
    manualVolumeSnapActive = false;
    manualParticleSnapPathActive = false;
    graphTraversalActive = false;

    var path = activeTrajectoryPath();
    if (path) {
      if (typeof path.setAnchorRows === "function") path.setAnchorRows(plotRows.slice());
      if (typeof path.setAnchorPathXY === "function") {
        path.setAnchorPathXY(anchorTrajXY.map(function(p) { return p.slice(); }));
      }
      if (typeof path.setSamplePlotRows === "function") path.setSamplePlotRows(null);
      if (typeof path.setInterpolatedCount === "function") path.setInterpolatedCount(0);
    }

    buildManualPickerRows();
    scheduleManualParticleSetPickerRefresh();
    syncPathOwnedVolumeSlots();
    syncManualVolumeScatterHighlight();
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    updateGenerateVolumesButtonLabel();
    syncTraversalAltButtons();
    // The reply of a line lists the latent points between the waypoints; the list
    // must name the particles that replaced them. A traversal's reply lists them
    // already, and this asks for the same list (twice: armed again, a traversal is
    // promoted once more by ingestManualCustomPlotRowsFromTrajectoryResponse).
    refreshTrajectoryZPanel();
    return true;
  }

  /**
   * Direct-trace snap-to-nearest returns dataset particle plot_rows (latent-z)
   * without entering choose-waypoints, so promoteDensifiedPathAsOtherWaypoints
   * never runs. Register those samples as Other for the particle-set menu.
   */
  function registerDirectTraceSnappedPathAsOtherWaypoints(plotRows) {
    if (!directTraceTraversalMode()) {
      return false;
    }
    plotRows = (plotRows || []).map(Number).filter(function(row) {
      return isFinite(row) && row >= 0;
    });
    if (plotRows.length < 2) return false;

    var catalogRows = catalogAnalyzeVolumePlotRows();
    var ordered = [];
    var seen = {};
    plotRows.forEach(function(row) {
      row = Number(row);
      if (!isFinite(row) || row < 0 || catalogRows[row] || seen[row]) return;
      seen[row] = true;
      ordered.push(row);
    });
    if (!ordered.length) return false;

    var catalogActive = particleSetCatalogSelectionActive();

    if (!catalogActive) {
      manualCustomPlotRows = ordered.slice();
      manualActiveCustomPlotRows = ordered.slice();
      manualCustomPlotRowsDisplayOrder = ordered.slice();
      persistManualVolumeSelection();
    } else {
      var priorAnchors = {};
      (manualCatalogSelectedPlotRows() || []).forEach(function(row) {
        priorAnchors[Number(row)] = true;
      });
      var newOther = filterInterpolationOtherPlotRows(
        plotRows,
        Object.keys(priorAnchors).map(Number)
      );
      plotRows.forEach(function(row) {
        row = Number(row);
        if (!catalogRows[row] && newOther.indexOf(row) < 0) newOther.push(row);
      });
      if (!newOther.length) return false;
      if (!mergeManualCustomPlotRows(newOther, {
        activate: true,
        activateNewOnly: false,
        skipPickerRebuild: true
      })) {
        newOther.forEach(function(row) {
          if (manualActiveCustomPlotRows.indexOf(row) < 0) {
            manualActiveCustomPlotRows.push(row);
          }
        });
        orderActiveCustomRowsLikeRegistry();
      }
    }

    return true;
  }

  function ingestManualCustomPlotRowsFromTrajectoryResponse(res, opts) {
    opts = opts || {};
    if (!isManualTraversalMode()) return;
    if (manualCustomPlotRowsRegisterPending) {
      manualCustomPlotRowsRegisterPending = false;
      var rowsToRegister = [];
      if (res.anchor_indices && res.anchor_indices.length >= 2) {
        rowsToRegister = res.anchor_indices.map(function(r) { return Number(r); });
      } else if (res.traj_rows && res.traj_rows.length >= 2) {
        rowsToRegister = res.traj_rows.map(function(r) { return Number(r); });
      }
      if (rowsToRegister.length) {
        mergeManualCustomPlotRows(rowsToRegister, {
          activate: true,
          activateNewOnly: true
        });
        syncManualVolumeScatterHighlight();
      }
      return;
    }
    // A preserved direct-line path was already promoted before the coordinates
    // payload was applied. Re-promoting from server traj_xy would replace that
    // client-owned polyline with the server's particle-space coordinates.
    if (opts.preserveDirectLineXY
        && !manualInterpolationArmed()
        && anchorTrajXY && anchorTrajXY.length >= 2) {
      return;
    }
    // Densify / interpolate / snap responses: promote samples to Other waypoints.
    if (manualInterpolationArmed()
        || manualTrajectoryHasInteriorSamples()
        || (trajPlotRows && trajPlotRows.length > (anchorIndicesActive || []).length)
        || (anchorTrajXY && anchorTrajXY.length > (manualSnapAnchorRowsInOrder() || []).length)) {
      var pathRows = (res && res.traj_rows && res.traj_rows.length >= 2)
        ? res.traj_rows.map(Number)
        : (trajPlotRows && trajPlotRows.length >= 2 ? trajPlotRows.slice() : null);
      var pathXY = (res && res.traj_xy && res.traj_xy.length >= 2)
        ? res.traj_xy.map(function(p) { return [Number(p[0]), Number(p[1])]; })
        : (anchorTrajXY && anchorTrajXY.length >= 2
          ? anchorTrajXY.map(function(p) { return p.slice(); })
          : null);
      promoteDensifiedPathAsOtherWaypoints(pathRows, pathXY);
    }
  }

  function addManualCustomPlotRow(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow) || plotRow < 0) return false;
    if (manualCustomPlotRows.indexOf(plotRow) >= 0) return false;
    // Insertion order is the typed order. Sorting here made Original order
    // visit typed waypoints by particle number.
    manualCustomPlotRows.push(plotRow);
    if (manualCustomPlotRowsDisplayOrder.indexOf(plotRow) < 0) {
      manualCustomPlotRowsDisplayOrder.push(plotRow);
    }
    return true;
  }

  /** Active Other rows follow the registry (typed / insertion) order. */
  function orderActiveCustomRowsLikeRegistry() {
    var active = {};
    (manualActiveCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row)) active[row] = true;
    });
    var next = [];
    (manualCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (active[row]) next.push(row);
    });
    (manualActiveCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row) && next.indexOf(row) < 0) next.push(row);
    });
    manualActiveCustomPlotRows = next;
  }

  function registerManualCustomPlotRows(rows, activate) {
    if (trajectoryAddPointsBusy()) return false;
    if (!mergeManualCustomPlotRows(rows, { activate: activate !== false })) return false;
    resetVolumeDisplayFocusEngaged();
    resetAnchorPathOrderToDefault();
    syncAnchorPathOrderUI();
    invalidateManualVolumeDisplayForSelectionChange();
    syncManualVolumeScatterHighlight();
    resetManualInterpolationArmed();
    syncManualAnchorsPreview();
    return true;
  }

  function plotRowForManualVolId(volId) {
    volId = String(volId);
    var marker = manualMarkersByVolId[volId];
    if (marker && marker.plot_row != null && isFinite(Number(marker.plot_row))) {
      return Number(marker.plot_row);
    }
    return null;
  }

  function plotRowsForManualVolIds(volIds) {
    var rows = [];
    (volIds || []).forEach(function(volId) {
      var row = plotRowForManualVolId(volId);
      if (row != null && isFinite(row) && rows.indexOf(row) < 0) rows.push(row);
    });
    return rows;
  }

  function manualAnchorPlotRowsFromSelection() {
    var path = activeTrajectoryPath();
    if (path && typeof path.anchorRowsFromSelection === "function") {
      return path.anchorRowsFromSelection({ includeCustom: true }).rows.slice();
    }
    var rows = manualCatalogSelectedPlotRows().slice();
    for (var ci = 0; ci < manualActiveCustomPlotRows.length; ci++) {
      var crow = Number(manualActiveCustomPlotRows[ci]);
      if (isFinite(crow) && rows.indexOf(crow) < 0) rows.push(crow);
    }
    return rows;
  }

  function clearManualTrajectoryPathIfTooShort() {
    var pathLen = trajPlotRows && trajPlotRows.length
      ? trajPlotRows.length
      : (anchorIndicesActive && anchorIndicesActive.length ? anchorIndicesActive.length : 0);
    if (pathLen >= 2) return false;
    trajPlotRows = null;
    if (pathLen < 1) {
      anchorIndicesActive = null;
      anchorTrajXY = null;
    } else if (anchorIndicesActive && anchorIndicesActive.length === 1) {
      anchorTrajXY = trajXYFromPlotRows(anchorIndicesActive);
    }
    manualInterpTrajectoryCount = 0;
    manualTrajectoryVolumeIds = [];
    removeOverlayTraces();
    syncManualVolumeSliderPreview();
    syncManualVolumeSliderTickLabels();
    updateGenerateVolumesButtonLabel();
    return true;
  }

  function isCatalogAnchorPlotRow(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow)) return false;
    // Custom scatter picks are not catalog volumes.
    if (manualCustomPlotRows.indexOf(plotRow) >= 0) {
      return false;
    }
    // Analyze-catalog markers remain catalog rows even after deselection, so
    // path mutation must not treat them as removable custom interiors.
    if (manualMarkersByPlotRow && manualMarkersByPlotRow[plotRow]) return true;
    var catalogRows = manualCatalogSelectedPlotRows();
    for (var i = 0; i < catalogRows.length; i++) {
      if (catalogRows[i] === plotRow) return true;
    }
    return false;
  }

  function manualTrajectoryPathLength() {
    if (trajPlotRows && trajPlotRows.length >= 2) return trajPlotRows.length;
    // Prefer explicit waypoint anchors over XY length alone — after Add random,
    // trajPlotRows is cleared and nearest-XY rebuild can mis-map customs.
    if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
      if (!anchorTrajXY || anchorTrajXY.length === anchorIndicesActive.length
          || anchorTrajXY.length < 2) {
        return anchorIndicesActive.length;
      }
    }
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY.length;
    return 0;
  }

  function plotRowAtTrajIndex(i) {
    i = Math.floor(Number(i));
    if (!isFinite(i) || i < 0) return null;
    if (trajPlotRows && i < trajPlotRows.length) return Number(trajPlotRows[i]);
    if (anchorIndicesActive && i < anchorIndicesActive.length) {
      var anchorRow = Number(anchorIndicesActive[i]);
      if (isFinite(anchorRow) && anchorRow >= 0) return anchorRow;
    }
    if (!anchorTrajXY || i >= anchorTrajXY.length) return null;
    var pt = anchorTrajXY[i];
    if (!pt) return null;
    var row = nearestPlotRowForXY(Number(pt[0]), Number(pt[1]));
    return isFinite(row) && row >= 0 ? Number(row) : null;
  }

  function ensureTrajPlotRowsAligned() {
    var n = manualTrajectoryPathLength();
    if (n < 2) return false;
    if (trajPlotRows && trajPlotRows.length === n
        && anchorTrajXY && anchorTrajXY.length === n) {
      return true;
    }
    // Prefer live waypoint anchors when they already match the path length.
    var rows = null;
    if (anchorIndicesActive && anchorIndicesActive.length === n) {
      rows = anchorIndicesActive.map(Number).filter(function(row) {
        return isFinite(row) && row >= 0;
      });
      if (rows.length !== n) rows = null;
    }
    if (!rows) {
      rows = [];
      for (var i = 0; i < n; i++) {
        var row = plotRowAtTrajIndex(i);
        if (row == null || !isFinite(row)) return false;
        rows.push(row);
      }
    }
    trajPlotRows = rows;
    if (!anchorTrajXY || anchorTrajXY.length !== n) {
      var xy = trajXYFromPlotRows(rows);
      if (xy && xy.length === n) anchorTrajXY = xy;
    }
    return !!(trajPlotRows && anchorTrajXY && trajPlotRows.length === anchorTrajXY.length);
  }

  function trajIndicesForPlotRow(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow) || !ensureTrajPlotRowsAligned()) return [];
    var out = [];
    for (var i = 0; i < trajPlotRows.length; i++) {
      if (Number(trajPlotRows[i]) === plotRow) out.push(i);
    }
    return out;
  }

  function manualSnappedTrajectoryPathLocked() {
    return manualTrajectoryHasInteriorSamples()
      && trajPlotRows && trajPlotRows.length >= 2
      && anchorTrajXY && anchorTrajXY.length === trajPlotRows.length;
  }

  function manualTrajectoryVolumeArrays() {
    // Prefer VolumeState — it is the authority for rendered ChimeraX frames.
    // Falling back to lastVolumePayload alone can drop images after Decode/Render
    // and cause Other-deselection to wipe PC1 frames (forcing a full re-render).
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes()
        && session.volumes().slotCount() >= 2
        && (session.volumes().renderedCount() > 0 || session.volumes().decodedCount() > 0)) {
      var snap = session.volumes().snapshot();
      return {
        vols: (snap.volumes || []).slice(),
        imgs: (snap.images || []).slice(),
        ids: (snap.ids || []).slice()
      };
    }
    var src = (hasGeneratedTrajectoryVolumes() && lastVolumePayload)
      ? lastVolumePayload
      : volumePayload();
    var vols = (src && (src.volumes || src.slots))
      || volumeSlots() || [];
    var imgs = (src && src.images) || [];
    var ids = (src && src.ids)
      || volumeDisplayIds() || [];
    vols = vols.slice();
    imgs = imgs.slice();
    ids = ids.slice();
    // Merge live viewer frames when the payload has empty image slots.
    if (Array.isArray(trajVolDisplay.chimeraxImages)
        && trajVolDisplay.chimeraxImages.length) {
      var displayImgs = trajVolDisplay.chimeraxImages;
      var nMerge = Math.max(imgs.length, displayImgs.length, ids.length);
      while (imgs.length < nMerge) imgs.push(null);
      while (vols.length < nMerge) vols.push(null);
      while (ids.length < nMerge) ids.push(null);
      for (var di = 0; di < nMerge; di++) {
        if (imgs[di]) continue;
        if (di < displayImgs.length && displayImgs[di]) imgs[di] = displayImgs[di];
      }
    }
    return { vols: vols, imgs: imgs, ids: ids };
  }

  function writeManualTrajectoryVolumeArrays(vols, imgs, ids, n) {
    n = Math.max(0, Math.floor(Number(n)));
    vols = (vols || []).slice(0, n);
    imgs = (imgs || []).slice(0, n);
    ids = (ids || []).slice(0, n);
    while (vols.length < n) vols.push(null);
    while (imgs.length < n) imgs.push(null);
    while (ids.length < n) ids.push(null);
    var session = ensureTrajectorySession();
    // Never replace VolumeState with empty images when it already holds ChimeraX
    // frames for these ids (Other deselection must keep PC1 renders).
    if (session && session.volumes && session.volumes()
        && typeof session.volumes().alignToIds === "function"
        && session.volumes().slotCount() >= 2
        && session.volumes().renderedCount() > 0) {
      var incomingReady = 0;
      for (var ri = 0; ri < imgs.length; ri++) {
        if (imgs[ri]) incomingReady++;
      }
      if (incomingReady < Math.min(2, session.volumes().renderedCount())) {
        session.volumes().alignToIds(ids);
        var kept = session.volumes().snapshot();
        vols = (kept.volumes || []).slice(0, n);
        imgs = (kept.images || []).slice(0, n);
        ids = (kept.ids || []).slice(0, n);
        while (vols.length < n) vols.push(null);
        while (imgs.length < n) imgs.push(null);
        while (ids.length < n) ids.push(null);
      } else {
        session.volumes().replaceSlots(ids, vols, imgs);
      }
      if (hasGeneratedTrajectoryVolumes()
          && typeof session.volumes().setGenerated === "function") {
        session.volumes().setGenerated(true, lastTrajectoryVolumeCacheId || "");
      }
    } else if (session && session.volumes && session.volumes()
        && typeof session.volumes().replaceSlots === "function") {
      session.volumes().replaceSlots(ids, vols, imgs);
      if (hasGeneratedTrajectoryVolumes()
          && typeof session.volumes().setGenerated === "function") {
        session.volumes().setGenerated(true, lastTrajectoryVolumeCacheId || "");
      }
    }
    commitVolumePayload({
      volumes: vols,
      images: imgs,
      ids: ids,
      expectedVolumeCount: n
    }, {
      ready: vols.some(function(v) { return !!(v && v.volume_b64); })
        || imgs.some(function(img) { return !!img; }),
      skipLastPayload: hasGeneratedTrajectoryVolumes()
    });
    if (session) {
      session.syncVolumeCache();
    }
    if (volumePayload()) {
      assignLastVolumePayloadFromSession(volumePayload());
      if (hasGeneratedTrajectoryVolumes()) {
        generatedTrajectoryVolumeCount = Math.max(n, imgs.filter(Boolean).length);
      }
    }
  }

  /**
   * Remap already-decoded volume slots onto a new trajPlotRows order by matching
   * particle plot rows. Unmatched slots become inactive (null).
   */
  function remapDecodedVolumesToPlotRows(prevRows, prevPayload) {
    if (!prevPayload || !prevRows || !prevRows.length) return false;
    if (!trajPlotRows || trajPlotRows.length < 2) return false;
    var oldVols = prevPayload.volumes || prevPayload.slots || [];
    var oldImgs = prevPayload.images || [];
    var oldIds = prevPayload.ids || [];
    var used = {};
    var newVols = [];
    var newImgs = [];
    var newIds = [];
    for (var i = 0; i < trajPlotRows.length; i++) {
      var row = Number(trajPlotRows[i]);
      var src = -1;
      for (var j = 0; j < prevRows.length; j++) {
        if (used[j]) continue;
        if (Number(prevRows[j]) === row) {
          src = j;
          break;
        }
      }
      if (src >= 0) {
        used[src] = true;
        newVols.push(oldVols[src] || null);
        newImgs.push(oldImgs[src] || null);
        newIds.push(oldIds[src] != null ? oldIds[src] : null);
      } else {
        newVols.push(null);
        newImgs.push(null);
        newIds.push(null);
      }
    }
    writeManualTrajectoryVolumeArrays(newVols, newImgs, newIds, trajPlotRows.length);
    if (lastVolumePayload) {
      applyVolumePayloadDisplay(lastVolumePayload, currentVolumeRenderBackend());
    } else {
      applyManualInterpolatedVolumeSliderDisplay();
    }
    return true;
  }

  function applyManualTrajectoryMutation() {
    var pathLen = manualTrajectoryPathLength();
    var nAnchors = (anchorIndicesActive && anchorIndicesActive.length >= 2)
      ? anchorIndicesActive.length
      : pathLen;
    // Only bookkeep densified sample counts when the path is denser than its
    // waypoints. Undensified PC / Other waypoint paths must keep count at 0 so
    // manualSnappedDecodePathActive cannot invent densify debt.
    manualInterpTrajectoryCount = (pathLen > nAnchors) ? pathLen : 0;
    lastLatentTrajectoryPointCount = pathLen;
    if (clearManualTrajectoryPathIfTooShort()) return true;
    // Always rematch slider ticks by stable slot id after a local path splice.
    // Prefer VolumeState over replaying a stale generated payload by index.
    syncPathOwnedVolumeSlots();
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    updateGenerateVolumesButtonLabel();
    scheduleManualParticleSetPickerRefresh();

    return true;
  }

  function insertionIndexForPlotRowOnPath(plotRow) {
    var pt = scatterXYForPlotRow(plotRow);
    if (!pt || !anchorTrajXY || anchorTrajXY.length < 2) return -1;
    var bestIdx = anchorTrajXY.length;
    var bestScore = Infinity;
    for (var seg = 0; seg < anchorTrajXY.length - 1; seg++) {
      var a = anchorTrajXY[seg];
      var b = anchorTrajXY[seg + 1];
      var dx = b[0] - a[0];
      var dy = b[1] - a[1];
      var len2 = dx * dx + dy * dy;
      var t = len2 > 0
        ? ((pt[0] - a[0]) * dx + (pt[1] - a[1]) * dy) / len2
        : 0;
      t = Math.max(0, Math.min(1, t));
      var score = seg + t;
      if (score < bestScore) {
        bestScore = score;
        bestIdx = seg + 1;
      }
    }
    var d0 = (pt[0] - anchorTrajXY[0][0]) * (pt[0] - anchorTrajXY[0][0])
      + (pt[1] - anchorTrajXY[0][1]) * (pt[1] - anchorTrajXY[0][1]);
    if (d0 < bestScore) bestIdx = 0;
    return bestIdx;
  }

  function insertPlotRowIntoManualTrajectory(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow) || trajIndicesForPlotRow(plotRow).length) return false;
    if (!ensureTrajPlotRowsAligned()) return false;
    var pt = scatterXYForPlotRow(plotRow);
    if (!pt) return false;
    var idx = insertionIndexForPlotRowOnPath(plotRow);
    if (idx < 0) return false;
    idx = Math.max(0, Math.min(trajPlotRows.length, idx));
    var arrays = manualTrajectoryVolumeArrays();
    var n = trajPlotRows.length;
    while (arrays.vols.length < n) arrays.vols.push(null);
    while (arrays.imgs.length < n) arrays.imgs.push(null);
    while (arrays.ids.length < n) arrays.ids.push(null);
    var newRows = trajPlotRows.slice(0, idx).concat([plotRow], trajPlotRows.slice(idx));
    var newXY = anchorTrajXY.slice(0, idx).concat([pt.slice()], anchorTrajXY.slice(idx));
    var newVols = arrays.vols.slice(0, idx).concat([null], arrays.vols.slice(idx));
    var newImgs = arrays.imgs.slice(0, idx).concat([null], arrays.imgs.slice(idx));
    var newIds = arrays.ids.slice(0, idx).concat([
      (manualVolumeSlotIdForPlotRow(plotRow))
    ], arrays.ids.slice(idx));
    trajPlotRows = newRows;
    anchorTrajXY = newXY;
    if (anchorIndicesActive && anchorIndicesActive.length >= 2
        && anchorIndicesActive.indexOf(plotRow) < 0) {
      if (!manualTrajectoryHasInteriorSamples()
          && anchorIndicesActive.length === trajPlotRows.length - 1) {
        var insertAt = Math.max(0, Math.min(anchorIndicesActive.length, idx));
        anchorIndicesActive = anchorIndicesActive.slice(0, insertAt)
          .concat([plotRow], anchorIndicesActive.slice(insertAt));
      } else {
        // Densified path or mismatched anchor list: append the new waypoint.
        anchorIndicesActive = anchorIndicesActive.concat([plotRow]);
      }
    }
    writeManualTrajectoryVolumeArrays(newVols, newImgs, newIds, newRows.length);
    refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
    return true;
  }

  function addPlotRowToManualTrajectory(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow)) return false;
    if (!insertPlotRowIntoManualTrajectory(plotRow)) return false;
    resetAnchorPathOrderToDefault();
    return applyManualTrajectoryMutation();
  }

  function addPlotRowsToManualTrajectory(plotRows) {
    var pending = (plotRows || []).map(function(row) { return Number(row); }).filter(function(row) {
      return isFinite(row) && trajIndicesForPlotRow(row).length === 0;
    });
    if (!pending.length || !ensureTrajPlotRowsAligned()) return false;
    pending.sort(function(a, b) {
      return insertionIndexForPlotRowOnPath(b) - insertionIndexForPlotRowOnPath(a);
    });
    var changed = false;
    for (var i = 0; i < pending.length; i++) {
      if (insertPlotRowIntoManualTrajectory(pending[i])) changed = true;
    }
    if (!changed) return false;
    resetAnchorPathOrderToDefault();
    return applyManualTrajectoryMutation();
  }

  function plotRowsExclusiveToCustomSet() {
    return manualCustomPlotRows.filter(function(row) {
      return !isCatalogAnchorPlotRow(row);
    });
  }

  function captureTrajectorySlotMediaById() {
    var volsById = {};
    var imgsById = {};
    function add(id, vol, img) {
      if (id == null || id === "") return;
      var key = String(id);
      if (vol && (vol.volume_b64 || vol.decoded === true) && !volsById[key]) {
        volsById[key] = vol;
      }
      if (img && !imgsById[key]) imgsById[key] = img;
    }
    function addAtIndex(i, idHint) {
      var id = idHint || null;
      if (!id && volumeDisplayIds() && i < volumeDisplayIds().length) {
        id = volumeDisplayIds()[i];
      }
      if (!id && trajPlotRows && i < trajPlotRows.length) {
        id = manualVolumeSlotIdForPlotRow(trajPlotRows[i]);
      }
      var vol = null;
      var img = null;
      if (volumeSlots() && i < volumeSlots().length) vol = volumeSlots()[i];
      if (lastVolumePayload && lastVolumePayload.volumes && i < lastVolumePayload.volumes.length) {
        vol = lastVolumePayload.volumes[i] || vol;
      }
      if (volumePayload() && volumeSlots()
          && i < volumeSlots().length) {
        vol = volumeSlots()[i] || vol;
      }
      if (Array.isArray(trajVolDisplay.volumes)
          && i < trajVolDisplay.volumes.length) {
        vol = trajVolDisplay.volumes[i] || vol;
      }
      if (lastVolumePayload && lastVolumePayload.images && i < lastVolumePayload.images.length) {
        img = lastVolumePayload.images[i] || img;
      }
      if (volumePayload() && volumeImages()
          && i < volumeImages().length) {
        img = volumeImages()[i] || img;
      }
      if (Array.isArray(trajVolDisplay.chimeraxImages)
          && i < trajVolDisplay.chimeraxImages.length) {
        img = trajVolDisplay.chimeraxImages[i] || img;
      }
      add(id, vol, img);
    }
    var session = activeTrajectorySession();
    if (session && session.volumes && session.volumes() && session.volumes().slotCount() >= 2) {
      var snap = session.volumes().snapshot();
      var sIds = snap.ids || [];
      var sVols = snap.volumes || [];
      var sImgs = snap.images || [];
      for (var si = 0; si < Math.max(sIds.length, sVols.length, sImgs.length); si++) {
        add(sIds[si], sVols[si], sImgs[si]);
        if (trajPlotRows && si < trajPlotRows.length) {
          add(manualVolumeSlotIdForPlotRow(trajPlotRows[si]), sVols[si], sImgs[si]);
        }
      }
    }
    var n = Math.max(
      (trajPlotRows && trajPlotRows.length) || 0,
      (volumeDisplayIds() && volumeDisplayIds().length) || 0,
      (trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages.length) || 0,
      (lastVolumePayload && lastVolumePayload.images && lastVolumePayload.images.length) || 0,
      (lastVolumePayload && lastVolumePayload.ids && lastVolumePayload.ids.length) || 0
    );
    for (var i = 0; i < n; i++) {
      var payloadId = lastVolumePayload && lastVolumePayload.ids && i < lastVolumePayload.ids.length
        ? lastVolumePayload.ids[i]
        : null;
      addAtIndex(i, payloadId);
    }
    return { volsById: volsById, imgsById: imgsById };
  }

  function mediaArraysForSlotIds(slotIds, media) {
    media = media || { volsById: {}, imgsById: {} };
    slotIds = slotIds || [];
    var vols = [];
    var imgs = [];
    for (var i = 0; i < slotIds.length; i++) {
      var key = slotIds[i] != null && slotIds[i] !== "" ? String(slotIds[i]) : null;
      vols.push(key && media.volsById[key] ? media.volsById[key] : null);
      imgs.push(key && media.imgsById[key] ? media.imgsById[key] : null);
    }
    return { volumes: vols, images: imgs, ids: slotIds.slice() };
  }

  function removePlotRowsFromManualTrajectory(rowsToRemove) {
    var removeSet = {};
    (rowsToRemove || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row) && !isCatalogAnchorPlotRow(row)) removeSet[row] = true;
    });
    if (!Object.keys(removeSet).length) return false;
    // Preserve the direct-line point → nearest-particle mapping that was
    // created when the path was promoted to Other waypoints. Coordinates are
    // retained across the response, but trajPlotRows can be cleared; falling
    // back to plotRowAtTrajIndex then invents different rows for interiors.
    if ((!trajPlotRows || trajPlotRows.length < 2)
        && anchorTrajXY && anchorTrajXY.length >= 2
        && anchorIndicesActive && anchorIndicesActive.length >= 2
        && anchorTrajXY.length > anchorIndicesActive.length
        && !isGraphTraversalActive()
        && !manualParticleSnapPathActive) {
      var recoveredDirectRows = plotRowsForDensifiedPathXY(
        anchorTrajXY,
        anchorIndicesActive,
        readManualSnapNPoints());
      if (recoveredDirectRows && recoveredDirectRows.length === anchorTrajXY.length) {
        trajPlotRows = recoveredDirectRows;
      }
    }
    if (!ensureTrajPlotRowsAligned()) return false;

    var indices = [];
    for (var i = 0; i < trajPlotRows.length; i++) {
      if (removeSet[Number(trajPlotRows[i])]) indices.push(i);
    }
    if (!indices.length) return false;

    // Capture ChimeraX / VTK media by every known slot id BEFORE mutating the
    // path. alignToIds alone fails when VolumeState ids drifted from plot-row
    // ids after Decode/Render, which previously wiped PC1 frames.
    stashActiveChimeraxRenderingsToHeap();
    var media = captureTrajectorySlotMediaById();

    indices.sort(function(a, b) { return b - a; });
    var newRows = trajPlotRows.slice();
    var newXY = anchorTrajXY.slice();
    for (var ri = 0; ri < indices.length; ri++) {
      var idx = indices[ri];
      newRows.splice(idx, 1);
      if (idx < newXY.length) newXY.splice(idx, 1);
    }
    trajPlotRows = newRows;
    anchorTrajXY = newXY.length === newRows.length
      ? newXY
      : trajXYFromPlotRows(newRows);

    var nextIds = newRows.map(function(row) {
      return manualVolumeSlotIdForPlotRow(row);
    });
    var kept = mediaArraysForSlotIds(nextIds, media);
    // If id rematch found nothing, fall back to index splice of live arrays.
    var keptReady = kept.images.filter(Boolean).length
      + kept.volumes.filter(function(v) { return !!(v && (v.volume_b64 || v.decoded)); }).length;
    if (keptReady < 1) {
      var arrays = manualTrajectoryVolumeArrays();
      var oldN = newRows.length + indices.length;
      while (arrays.vols.length < oldN) arrays.vols.push(null);
      while (arrays.imgs.length < oldN) arrays.imgs.push(null);
      while (arrays.ids.length < oldN) arrays.ids.push(null);
      var newVols = arrays.vols.slice();
      var newImgs = arrays.imgs.slice();
      var newIds = arrays.ids.slice();
      for (var rj = 0; rj < indices.length; rj++) {
        var dropAt = indices[rj];
        if (dropAt < newVols.length) newVols.splice(dropAt, 1);
        if (dropAt < newImgs.length) newImgs.splice(dropAt, 1);
        if (dropAt < newIds.length) newIds.splice(dropAt, 1);
      }
      kept = { volumes: newVols, images: newImgs, ids: nextIds };
    }
    syncPathOwnedVolumeSlots({
      rows: newRows,
      ids: kept.ids,
      volumes: kept.volumes,
      images: kept.images,
      replace: true,
      preview: false,
      restoreHeap: false
    });

    if (anchorIndicesActive && anchorIndicesActive.length) {
      var filteredAnchors = anchorIndicesActive.filter(function(row) {
        return !removeSet[Number(row)];
      });
      if (filteredAnchors.length !== anchorIndicesActive.length) {
        anchorIndicesActive = filteredAnchors;
      }
    }

    refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
    var mutationResult = applyManualTrajectoryMutation();
    return mutationResult;
  }

  function finishManualVolumeDeselection(removedPlotRows) {
    removedPlotRows = (removedPlotRows || []).map(Number).filter(function(row) {
      return isFinite(row);
    });
    var hadInterior = manualTrajectoryHasInteriorSamples();
    var hadInterp = manualInterpolationArmed();
    var hadGenerated = hasGeneratedTrajectoryVolumes();
    var removedCatalogAnchor = false;
    for (var ri = 0; ri < removedPlotRows.length; ri++) {
      if (manualCustomPlotRows.indexOf(removedPlotRows[ri]) < 0) {
        removedCatalogAnchor = true;
        break;
      }
    }
    var retainedPathLenBefore = manualRetainedSnappedPathLength();
    // Once volumes are already decoded, keep path/volume lengths locked together
    // via local splice or remapping — do not preserve a denser stale path.
    var preserveSnappedDecodePath = !!(
      !hadGenerated
      && removedCatalogAnchor
      && retainedPathLenBefore >= 2
      && (hadInterior || hadInterp || manualInterpTrajectoryCount >= 2)
      && (manualVolumeSnapActive || manualParticleSnapPathActive || manualInterpTrajectoryCount >= 2)
    );
    var prevDecodedRows = (hadGenerated && trajPlotRows && trajPlotRows.length >= 2)
      ? trajPlotRows.slice()
      : null;
    var prevDecodedPayload = (hadGenerated && lastVolumePayload)
      ? {
          volumes: (lastVolumePayload.volumes || []).slice(),
          images: (lastVolumePayload.images || []).slice(),
          ids: (lastVolumePayload.ids || []).slice(),
          expectedVolumeCount: lastVolumePayload.expectedVolumeCount
        }
      : null;

    persistManualVolumeSelection();
    buildManualPickerRows();
    syncAnchorPathOrderUI();
    syncManualVolumeScatterHighlight();
    syncTraversalAltButtons();

    try {

    var removedFromTraj = false;
    if (!preserveSnappedDecodePath) {
      removedFromTraj = removedPlotRows.length
        && removePlotRowsFromManualTrajectory(removedPlotRows);
    }

    resetVolumeDisplayFocusEngaged();
    resetAnchorPathOrderToDefault();
    if (!preserveSnappedDecodePath) {
      // Local path splice already resized volume arrays — do not wipe them.
      // After Decode/Render, never invalidate on Other-only deselection: that
      // Force-clear discards PC1 ChimeraX frames and forces a full re-render.
      if (!removedFromTraj) {
        if (hadGenerated && !removedCatalogAnchor) {
          stashActiveChimeraxRenderingsToHeap();
          var media = captureTrajectorySlotMediaById();
          var catalogIds = manualVolumeDisplayIdsForCurrentPath();
          if (media && catalogIds && catalogIds.length >= 2) {
            var remapped = mediaArraysForSlotIds(catalogIds, media);
            writeManualTrajectoryVolumeArrays(
              remapped.volumes,
              remapped.images,
              remapped.ids,
              catalogIds.length
            );
          }
          syncManualVolumeSliderPreview({ fromSession: true });
        } else {
          invalidateManualVolumeDisplayForSelectionChange();
        }
      }
      if (deferManualWaypointVolumeRerender()) {
        manualTrajectoryVolumeIds = [];
      }
    } else {
      manualTrajectoryVolumeIds = [];
    }

    if (manualAnchorPlotRowsFromSelection().length < 2) {
      if (preserveSnappedDecodePath && preserveManualSnappedDecodeVolumeCatalog()) {
        redrawTrajectoryOverlay();
        scheduleTrajGlyphOverlaySync();
        syncGenerateVolumesButtonVisibility();
        return;
      }
      resetManualInterpolationArmed();
      syncManualAnchorsPreview();
      return;
    }

    // Custom / exclusive interior removals: local path+volume mutation is final.
    // Force-reinterpolation would densify again and scramble decode status.
    if (!removedCatalogAnchor && removedPlotRows.length) {
      if (removedFromTraj) {
        // Rematch viewer frames to the retained path by stable slot id so
        // deselecting Other after Decode/Render cannot leave visit-order images
        // misaligned with the volume-slider.
        // Clearing Other after Add-random must restore the undensified catalog
        // path (e.g. PC1 × 10), not invent densify debt from nPoints.
        if (!(manualActiveCustomPlotRows && manualActiveCustomPlotRows.length)
            && !manualVolumeSnapActive
            && !manualParticleSnapPathActive
            && !graphTraversalActive) {
          var retainedLen = manualTrajectoryPathLength();
          var catalogN = manualCatalogAnchorVolIdCount();
          if (retainedLen >= 2 && catalogN >= 2 && retainedLen <= catalogN) {
            manualInterpTrajectoryCount = 0;
            lastLatentTrajectoryPointCount = retainedLen;
            var livePath = activeTrajectoryPath();
            if (livePath && typeof livePath.setInterpolatedCount === "function") {
              livePath.setInterpolatedCount(0);
            }
          }
        }
        syncPathOwnedVolumeSlots();
        // Local Other splice does not go through syncManualAnchorsPreview —
        // refresh latent-z so densified PC listings collapse with the path.
        refreshTrajectoryZPanel();
        syncGenerateVolumesButtonVisibility();
        updateGenerateVolumesButtonLabel();
        return;
      }
      // Other-only membership changes must not rebuild from selector order.
      // If the path splice failed (stale trajPlotRows), rebuild from the
      // current catalog-only selection so Add-random → clear Other returns
      // to compact PC1 instead of leaving a mixed / densified path.
      if (!(manualActiveCustomPlotRows && manualActiveCustomPlotRows.length)
          && !manualVolumeSnapActive
          && !manualParticleSnapPathActive
          && !graphTraversalActive) {
        resetManualInterpolationArmed();
        syncManualAnchorsPreview({ preferActiveOrder: false });
        syncPathOwnedVolumeSlots();
        refreshTrajectoryZPanel();
        syncGenerateVolumesButtonVisibility();
        updateGenerateVolumesButtonLabel();
        return;
      }
      syncPathOwnedVolumeSlots();
      refreshTrajectoryZPanel();
      syncGenerateVolumesButtonVisibility();
      updateGenerateVolumesButtonLabel();
      return;
    }

    // Catalog-anchor removal while snap/graph interp is armed: rebuild path.
    if (hadInterp && removedCatalogAnchor) {
      if (isManualTraversalMode()) {
        if (hadGenerated && prevDecodedRows && prevDecodedPayload) {
          pendingDecodedVolumeRemap = {
            rows: prevDecodedRows,
            payload: prevDecodedPayload
          };
        }
        syncManualSelectionToAnchors({
          forceInterp: true,
          directLine: manualDirectLineDensifyActive(),
          snapVolume: !!manualParticleSnapPathActive
        });
        return;
      }
      resetManualInterpolationArmed();
      syncManualAnchorsPreview();
      return;
    }

    resetManualInterpolationArmed();
    syncManualAnchorsPreview();
    } finally {
      scheduleManualParticleSetPickerRefresh();
    }
  }

  function finishManualIndividualDeselection(plotRow) {
    if (plotRow != null) {
      removeCustomVolIdsForPlotRows([plotRow]);
    }
    finishManualVolumeDeselection(plotRow != null ? [plotRow] : []);
  }

  function finishManualCustomSelectionChange(wasDeselect, plotRow) {
    if (wasDeselect) {
      finishManualIndividualDeselection(plotRow);
      return;
    }
    persistManualVolumeSelection();
    buildManualPickerRows();
    syncAnchorPathOrderUI();
    syncManualVolumeScatterHighlight();
    syncTraversalAltButtons();
    if (plotRow != null) {
      addPlotRowToManualTrajectory(plotRow);
      return;
    }
    if (manualCustomPlotRows.length) {
      var rowsToAdd = manualCustomPlotRows.filter(function(row) {
        return manualActiveCustomPlotRows.indexOf(row) >= 0;
      });
      if (rowsToAdd.length) addPlotRowsToManualTrajectory(rowsToAdd);
      return;
    }
    // Any Other selection change returns to Original visit order with catalog
    // subsets in native index order.
    resetAnchorPathOrderToDefault();
    if (manualTrajectoryHasInteriorSamples() || manualInterpolationArmed()) {
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      if (volumesDisplayReady() || manualInterpolatedCatalogActive()) {
        syncManualVolumeSliderTickLabels();
      }
      return;
    }
    resetVolumeDisplayFocusEngaged();
    invalidateManualVolumeDisplayForSelectionChange();
    resetManualInterpolationArmed();
    syncManualAnchorsPreview();
  }

  function toggleManualCustomPlotRowSelection(plotRow) {
    plotRow = Number(plotRow);
    if (!isFinite(plotRow) || plotRow < 0) return;
    if (manualCustomPlotRows.indexOf(plotRow) < 0) {
      registerManualCustomPlotRows([plotRow], true);
      return;
    }
    var idx = manualActiveCustomPlotRows.indexOf(plotRow);
    if (idx >= 0) {
      manualActiveCustomPlotRows.splice(idx, 1);
      finishManualCustomSelectionChange(true, plotRow);
      return;
    }
    manualActiveCustomPlotRows.push(plotRow);
    orderActiveCustomRowsLikeRegistry();
    finishManualCustomSelectionChange(false, plotRow);
  }

  function toggleManualCustomVolumeGroup() {
    if (!manualCustomPlotRows.length) return;
    if (manualCustomGroupFullySelected()) {
      manualActiveCustomPlotRows = manualActiveCustomPlotRows.filter(function(row) {
        return manualCustomPlotRows.indexOf(row) < 0;
      });
      removeCustomVolIdsForPlotRows(manualCustomPlotRows);
      persistManualVolumeSelection();
      buildManualPickerRows();
      syncAnchorPathOrderUI();
      syncManualVolumeScatterHighlight();
      syncTraversalAltButtons();
      finishManualVolumeDeselection(plotRowsExclusiveToCustomSet());
      return;
    }
    manualCustomPlotRows.forEach(function(row) {
      if (manualActiveCustomPlotRows.indexOf(row) < 0) manualActiveCustomPlotRows.push(row);
    });
    orderActiveCustomRowsLikeRegistry();
    finishManualCustomSelectionChange(false, null);
  }

  function manualCustomGroupVolIds() {
    return manualCustomPlotRowsForPicker().map(function(row) {
      var marker = manualMarkersByPlotRow[row];
      return marker ? String(marker.vol_id) : null;
    }).filter(Boolean);
  }

  function manualCustomGroupFullySelected() {
    if (!manualCustomPlotRows.length) return false;
    for (var i = 0; i < manualCustomPlotRows.length; i++) {
      if (manualActiveCustomPlotRows.indexOf(manualCustomPlotRows[i]) < 0) return false;
    }
    return true;
  }

  function manualCustomGroupAnySelected() {
    for (var i = 0; i < manualActiveCustomPlotRows.length; i++) {
      if (manualCustomPlotRows.indexOf(manualActiveCustomPlotRows[i]) >= 0) return true;
    }
    return false;
  }

  function manualGroupVolIds(groupKey) {
    if (groupKey === "custom") return manualCustomGroupVolIds();
    return manualCatalogGroupEntries(groupKey).map(function(e) { return String(e.id); });
  }

  function manualGroupFullySelected(groupKey) {
    if (groupKey === "custom") return manualCustomGroupFullySelected();
    var ids = manualGroupVolIds(groupKey);
    if (!ids.length) return false;
    for (var i = 0; i < ids.length; i++) {
      if (manualSelectedVolIds.indexOf(ids[i]) < 0) return false;
    }
    return true;
  }

  function manualGroupAnySelected(groupKey) {
    if (groupKey === "custom") return manualCustomGroupAnySelected();
    var ids = manualGroupVolIds(groupKey);
    for (var i = 0; i < ids.length; i++) {
      if (manualSelectedVolIds.indexOf(ids[i]) >= 0) return true;
    }
    return false;
  }

  function syncManualPickerExpandUI() {
    var detail = document.getElementById("traj-vol-picker-detail");
    if (detail) detail.hidden = !manualPickerDetailExpanded;
    btnTrajVolPickerExpand.setAttribute("aria-expanded", manualPickerDetailExpanded ? "true" : "false");
    btnTrajVolPickerExpand.classList.toggle("cryo-traj-vol-picker-expand--open", manualPickerDetailExpanded);
    btnTrajVolPickerExpand.title = manualPickerDetailExpanded
      ? "Hide individual volumes"
      : "Show individual volumes";
    btnTrajVolPickerExpand.setAttribute(
      "aria-label",
      manualPickerDetailExpanded ? "Hide individual volumes" : "Show individual volumes"
    );
  }

  function toggleManualPickerDetailExpanded() {
    manualPickerDetailExpanded = !manualPickerDetailExpanded;
    syncManualPickerExpandUI();
  }

  function appendManualCustomGroupButton(host) {
    if (!host) return;
    var customBtn = document.createElement("button");
    customBtn.type = "button";
    customBtn.className = "btn btn-secondary cryo-vslice-vol-btn cryo-traj-vol-group-btn cryo-traj-vol-group-btn--custom";
    customBtn.textContent = manualCustomParticleSetLabel();
    customBtn.dataset.volGroup = "custom";
    customBtn.title = manualCustomPlotRows.length
      ? "Other manually picked particles"
      : "Other manually picked particles (none yet)";
    if (!manualCustomPlotRows.length) {
      customBtn.disabled = true;
      customBtn.classList.add("cryo-vslice-vol-btn--placeholder");
    } else {
      if (manualCustomGroupFullySelected()) {
        customBtn.classList.add("cryo-vslice-vol-btn--active");
      } else if (manualCustomGroupAnySelected()) {
        customBtn.classList.add("cryo-vslice-vol-btn--partial");
      }
      customBtn.addEventListener("click", function() {
        toggleManualVolumeGroup("custom");
      });
    }
    host.appendChild(customBtn);
  }

  function buildManualPickerCompactRow() {
    var host = document.getElementById("traj-vol-picker-compact-btns");
    if (!host) return;
    host.innerHTML = "";
    var groups = [];
    if (manualCatalogGroupEntries("kmeans").length) {
      groups.push({ key: "kmeans", label: "Kmeans" + String(trajKmeansK) });
    }
    if (manualCatalogGroupEntries("pc1").length) {
      groups.push({ key: "pc1", label: "PC1" });
    }
    if (manualCatalogGroupEntries("pc2").length) {
      groups.push({ key: "pc2", label: "PC2" });
    }
    if (!groups.length) {
      showManualPickerLoadingShell();
      return;
    }
    groups.forEach(function(g) {
      var btn = document.createElement("button");
      btn.type = "button";
      btn.className = "btn btn-secondary cryo-vslice-vol-btn cryo-traj-vol-group-btn";
      btn.textContent = g.label;
      btn.dataset.volGroup = g.key;
      if (manualGroupFullySelected(g.key)) {
        btn.classList.add("cryo-vslice-vol-btn--active");
      } else if (manualGroupAnySelected(g.key)) {
        btn.classList.add("cryo-vslice-vol-btn--partial");
      }
      btn.addEventListener("click", function() {
        toggleManualVolumeGroup(g.key);
      });
      host.appendChild(btn);
    });
    appendManualCustomGroupButton(host);
  }

  function buildManualPickerDetailRows() {
    var rowsEl = document.getElementById("vslice-volume-picker-rows");
    if (!rowsEl) return;
    rowsEl.innerHTML = "";
    var km = manualCatalog.filter(function(e) { return e.kind === "kmeans"; });
    var pc = manualCatalog.filter(function(e) { return e.kind === "pc"; });
    var specs = [];
    if (km.length) specs.push({ head: "K-means", entries: km });
    if (pc.length) specs.push({ head: "PC", entries: pc });
    if (manualCustomPlotRows.length) {
      specs.push({
        head: manualCustomParticleSetLabel(),
        entries: manualCustomPlotRowsForPicker().map(function(row) {
          return { kind: "custom", plot_row: Number(row), id: "custom:" + String(row) };
        }),
        isCustom: true
      });
    }
    if (!specs.length) return;
    specs.forEach(function(spec) {
      var row = document.createElement("div");
      row.className = "cryo-vslice-volume-row";
      var head = document.createElement("div");
      head.className = "cryo-vslice-volume-row-head";
      head.textContent = spec.head;
      row.appendChild(head);
      var btns = document.createElement("div");
      btns.className = "cryo-vslice-volume-row-btns";
      spec.entries.forEach(function(entry) {
        var btn = document.createElement("button");
        btn.type = "button";
        btn.className = "btn btn-secondary cryo-vslice-vol-btn";
        if (spec.isCustom) {
          btn.textContent = manualCustomPlotRowButtonLabel(entry.plot_row);
          btn.dataset.plotRow = String(entry.plot_row);
          if (manualCustomPlotRowActive(entry.plot_row)) {
            btn.classList.add("cryo-vslice-vol-btn--active");
          }
          btn.addEventListener("click", function() {
            toggleManualCustomPlotRowSelection(entry.plot_row);
          });
        } else {
          btn.textContent = manualVolButtonLabel(entry);
          btn.dataset.volId = entry.id;
          if (manualSelectedVolIds.indexOf(String(entry.id)) >= 0) {
            btn.classList.add("cryo-vslice-vol-btn--active");
          }
          btn.addEventListener("click", function() {
            toggleManualVolumeSelection(entry.id);
          });
        }
        btns.appendChild(btn);
      });
      row.appendChild(btns);
      rowsEl.appendChild(row);
    });
  }


  function toggleManualVolumeGroup(groupKey) {
    if (groupKey === "custom") {
      toggleManualCustomVolumeGroup();
      return;
    }
    var ids = manualGroupVolIds(groupKey);
    if (!ids.length) return;
    var removing = manualGroupFullySelected(groupKey);
    // Particle-set switches must stay available while ChimeraX / analyze volumes
    // are still rendering. Only block while the latent path itself is recalculating.
    if (!removing
        && trajectoryPathRecalcBusy()) {
      return;
    }
    var removedPlotRows = [];
    if (removing) {
      removedPlotRows = plotRowsForManualVolIds(ids);
      manualSelectedVolIds = manualSelectedVolIds.filter(function(id) {
        return ids.indexOf(id) < 0;
      });
      finishManualVolumeDeselection(removedPlotRows);
      return;
    }
    // Without Other particles the set replaces the whole path (below): a render of its
    // catalog volumes still on its way goes first, while it still holds the viewer.
    if (!(manualActiveCustomPlotRows && manualActiveCustomPlotRows.length)) {
      dropCatalogChimeraxRenderOfReplacedPath();
    }
    // Catalog particle sets are exclusive: selecting Kmeans / PC1 / PC2 replaces
    // the other catalog groups while preserving any Other / custom waypoints.
    var otherCatalogIds = {};
    ["kmeans", "pc1", "pc2"].forEach(function(key) {
      if (key === groupKey) return;
      manualGroupVolIds(key).forEach(function(id) {
        otherCatalogIds[String(id)] = true;
      });
    });
    manualSelectedVolIds = manualSelectedVolIds.filter(function(id) {
      return !otherCatalogIds[String(id)];
    });
    ids.forEach(function(id) {
      if (manualSelectedVolIds.indexOf(id) < 0) manualSelectedVolIds.push(id);
    });
    persistManualVolumeSelection();
    resetVolumeDisplayFocusEngaged();
    resetAnchorPathOrderToDefault();
    buildManualPickerRows();
    syncAnchorPathOrderUI();
    // Without Other particles the set replaces the whole path (its catalog volumes,
    // or the direct tab's line or anchors). Its decode goes, even when the set holds
    // volumes of it: the cache keeps the positions they were decoded at. It is put
    // aside, and the set that brings the same volumes back to those slots takes it
    // back (were it decoded again, a glance at another set would cost a decode of every
    // volume). A failed decode of the path goes with it, as at Reset.
    var tookDecodeBack = false;
    if (!(manualActiveCustomPlotRows && manualActiveCustomPlotRows.length)) {
      forgetDecodeFailure();
      parkDecodeOfReplacedSet();
      forgetDecodedVolumesOfReplacedPath();
      tookDecodeBack = takeBackParkedSetDecode();
    }
    invalidateManualVolumeDisplayForSelectionChange();
    syncManualVolumeScatterHighlight();
    resetManualInterpolationArmed();
    clearPendingCombinedRenderAfterDecode();
    syncManualAnchorsPreview();
    syncGenerateVolumesButtonVisibility();
    // A decode taken back: its frames come back into the slots from the heap (the
    // invalidation above leaves the slider alone while a decode is there), and a slice
    // or 3-D viewer gets its volumes from the cache, as choosing that viewer does.
    if (tookDecodeBack) {
      syncManualVolumeSliderPreview();
      ensureInteractiveBackendVolumes(currentVolumeRenderBackend());
    }
  }

  function manualVolButtonLabel(entry) {
    if (!entry) return "";
    if (entry.kind === "custom") return manualCustomPlotRowButtonLabel(entry.plot_row);
    var marker = manualMarkersByVolId[entry.id];
    if (marker && marker.label) return marker.label;
    if (entry.kind === "kmeans") return "K" + String(Number(entry.cluster_label) + 1);
    if (entry.kind === "pc") {
      return "PC" + String(entry.pc) + "·" + String(Number(entry.sample_index) + 1);
    }
    return entry.id;
  }

  function buildManualPickerRows() {
    buildManualPickerCompactRow();
    buildManualPickerDetailRows();
    syncManualPickerExpandUI();
    syncBusyActionLocks();
  }

  function manualParticleSetPickerChromeActive() {
    return (isManualTraversalMode())
      || (directTraceTraversalMode())
      || (manualCustomPlotRows && manualCustomPlotRows.length > 0)
      || (manualSelectedVolIds && manualSelectedVolIds.length > 0);
  }

  /**
   * Rebuild particle-set buttons after async / path mutations (snap-to-nearest
   * densify, Other splice, random append). Callers may update
   * manualCustomPlotRowsDisplayOrder after an eager buildManualPickerRows().
   */
  function scheduleManualParticleSetPickerRefresh() {
    if (!manualParticleSetPickerChromeActive()) return;
    requestAnimationFrame(function() {
      buildManualPickerRows();
    });
  }

  function persistManualVolumeSelection() {
    if (manualSelectedVolIds.length >= 2) {
      lastManualSelectedVolIds = manualSelectedVolIds.slice();
    }
  }

  function snapshotManualWaypointSession() {
    if (!isManualTraversalMode()) return null;
    if (manualSelectedVolIds.length < 2
        && !(anchorIndicesActive && anchorIndicesActive.length >= 2)) {
      return null;
    }
    var displaySrc = volumePayload() || lastVolumePayload;
    var displayPayload = snapshotVolumeDisplayPayload(displaySrc);
    if (Array.isArray(trajVolDisplay.chimeraxImages)
        && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages) > 0) {
      displayPayload = displayPayload || {
        volumes: [],
        images: [],
        ids: [],
        expectedVolumeCount: null
      };
      if (countNonemptyChimeraxSlots(displayPayload.images || [])
          < countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages)) {
        displayPayload.images = trajVolDisplay.chimeraxImages.slice();
      }
      if (trajVolDisplay.expectedVolumeCount != null) {
        displayPayload.expectedVolumeCount = trajVolDisplay.expectedVolumeCount;
      }
      if ((!displayPayload.volumes || !displayPayload.volumes.length)
          && Array.isArray(trajVolDisplay.volumes)) {
        displayPayload.volumes = trajVolDisplay.volumes.slice();
      }
    }
    return {
      volIds: manualSelectedVolIds.slice(),
      trajectoryVolumeIds: manualTrajectoryVolumeIds.slice(),
      customPlotRows: manualCustomPlotRows.slice(),
      activeCustomPlotRows: manualActiveCustomPlotRows
        ? manualActiveCustomPlotRows.slice()
        : [],
      customPlotRowsDisplayOrder: manualCustomPlotRowsDisplayOrder.slice(),
      anchorIndices: anchorIndicesActive ? anchorIndicesActive.slice() : null,
      anchorTrajXY: anchorTrajXY
        ? anchorTrajXY.map(function(p) { return p.slice(); })
        : null,
      trajPlotRows: trajPlotRows ? trajPlotRows.slice() : null,
      kmeansVolIds: anchorKmeansVolumeIds.slice(),
      volumeSnapActive: !!manualVolumeSnapActive,
      particleSnapActive: !!manualParticleSnapPathActive,
      graphActive: !!graphTraversalActive,
      snapNPoints: readManualSnapNPoints(),
      interpolationArmed: manualInterpolationArmed(),
      displayPayload: displayPayload,
      volumeStateSnapshot: volumeSnapshot(),
      volumeDisplayIds: volumeDisplayIds().slice(),
      volumeSlots: volumeSlots() ? volumeSlots().slice() : null,
      volumesDisplayReady: !!volumesDisplayReady(),
      volumeCacheId: lastTrajectoryVolumeCacheId || "",
      volumeCacheSlotIndices: Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        ? lastTrajectoryVolumeCacheSlotIndices.slice()
        : null,
      generatedVolumeCount: generatedTrajectoryVolumeCount || 0,
      lastZPathTxt: typeof lastZPathTxt !== "undefined" ? lastZPathTxt : null,
      focusIndex: currentVolumeFocusIndex(),
      backend: currentVolumeRenderBackend(),
      latentPointCount: typeof lastLatentTrajectoryPointCount !== "undefined"
        ? lastLatentTrajectoryPointCount
        : 0,
      interpTrajectoryCount: typeof manualInterpTrajectoryCount !== "undefined"
        ? manualInterpTrajectoryCount
        : 0
    };
  }

  function persistManualWaypointSession() {
    var snap = snapshotManualWaypointSession();
    if (snap) lastManualWaypointSession = snap;
    persistManualVolumeSelection();
  }

  function restoreManualWaypointSession() {
    var session = lastManualWaypointSession;
    if (!session || !session.volIds || session.volIds.length < 2) return false;

    manualSelectedVolIds = session.volIds.slice();
    lastManualSelectedVolIds = session.volIds.slice();
    manualTrajectoryVolumeIds = Array.isArray(session.trajectoryVolumeIds)
      ? session.trajectoryVolumeIds.slice()
      : [];
    manualCustomPlotRows = Array.isArray(session.customPlotRows)
      ? session.customPlotRows.slice()
      : [];
    manualActiveCustomPlotRows = Array.isArray(session.activeCustomPlotRows)
      ? session.activeCustomPlotRows.slice()
      : [];
    manualCustomPlotRowsDisplayOrder = Array.isArray(session.customPlotRowsDisplayOrder)
      ? session.customPlotRowsDisplayOrder.slice()
      : [];
    anchorKmeansVolumeIds = Array.isArray(session.kmeansVolIds)
      ? session.kmeansVolIds.slice()
      : [];

    if (session.snapNPoints != null) {
      manualSnapNPointsEl.value = String(session.snapNPoints);
    }
    if (session.snapNPoints != null) {
      manualGraphNPointsEl.value = String(session.snapNPoints);
    }
    syncPointsSelectorRange();

    manualVolumeSnapActive = !!session.volumeSnapActive;
    manualParticleSnapPathActive = !!session.particleSnapActive;
    graphTraversalActive = !!session.graphActive;

    anchorIndicesActive = session.anchorIndices && session.anchorIndices.length >= 2
      ? session.anchorIndices.slice()
      : null;
    // Never restore saved scatter XY — it is in the axes at persist time and is
    // wrong after an axis change while in direct-trace / nearest.
    anchorTrajXY = null;
    trajPlotRows = session.trajPlotRows && session.trajPlotRows.length >= 2
      ? session.trajPlotRows.slice()
      : null;
    if (typeof manualInterpTrajectoryCount !== "undefined") {
      // interpTrajectoryCount may be 0 after densify→Other promote; do not
      // fall through via || and invent a densified count from anchor length.
      if (session.interpTrajectoryCount != null
          && Number.isFinite(Number(session.interpTrajectoryCount))) {
        manualInterpTrajectoryCount = Math.max(0, Number(session.interpTrajectoryCount) || 0);
      } else {
        manualInterpTrajectoryCount = (trajPlotRows && trajPlotRows.length >= 2)
          ? trajPlotRows.length
          : ((anchorIndicesActive && anchorIndicesActive.length >= 2)
            ? anchorIndicesActive.length
            : 0);
      }
    }
    if (typeof lastLatentTrajectoryPointCount !== "undefined") {
      if (session.latentPointCount != null
          && Number.isFinite(Number(session.latentPointCount))
          && Number(session.latentPointCount) >= 2) {
        lastLatentTrajectoryPointCount = Number(session.latentPointCount);
      } else {
        lastLatentTrajectoryPointCount = Math.max(
          manualInterpTrajectoryCount,
          (anchorIndicesActive && anchorIndicesActive.length) || 0,
          (trajPlotRows && trajPlotRows.length) || 0
        );
      }
    }
    // Keep densified path geometry; do not call armInterpolation (it clears path).
    ensureCurrentTrajectoryPath();

    if (anchorIndicesActive) setNPointsDisabled("path", true);
    setTrajectoryModesLockedForAnchors(!!anchorIndicesActive);
    syncAnchorIndicesUI();
    syncAnchorPathOrderUI();

    var payload = session.displayPayload;
    if (session.volumeStateSnapshot) {
      commitVolumePayload({
        volumes: session.volumeStateSnapshot.volumes || [],
        images: session.volumeStateSnapshot.images || [],
        ids: session.volumeStateSnapshot.ids || [],
        expectedVolumeCount: Math.max(
          (session.volumeStateSnapshot.ids || []).length,
          (session.volumeStateSnapshot.volumes || []).length,
          (session.volumeStateSnapshot.images || []).length
        )
      }, {
        ready: !!session.volumesDisplayReady,
        generated: !!session.volumeCacheId,
        cacheId: session.volumeCacheId || "",
        subsetSlotIndices: session.volumeCacheSlotIndices || null
      });
    } else if (payload) {
      var vols = Array.isArray(payload.volumes) ? payload.volumes.slice() : [];
      var imgs = Array.isArray(payload.images) ? payload.images.slice() : [];
      var ids = Array.isArray(payload.ids) && payload.ids.length
        ? payload.ids.slice()
        : (session.volumeDisplayIds || []).slice();
      var expected = payload.expectedVolumeCount != null
        ? payload.expectedVolumeCount
        : Math.max(vols.length, imgs.length, ids.length);
      commitVolumePayload({
        volumes: vols,
        images: imgs,
        ids: ids,
        expectedVolumeCount: expected
      }, {
        ready: !!session.volumesDisplayReady,
        generated: !!session.volumeCacheId,
        cacheId: session.volumeCacheId || "",
        subsetSlotIndices: session.volumeCacheSlotIndices || null
      });
    }

    if (session.volumeCacheId) {
      lastTrajectoryVolumeCacheId = String(session.volumeCacheId);
      generatedTrajectoryVolumeCount = Number(session.generatedVolumeCount) || 0;
      lastTrajectoryVolumeCacheSlotIndices = Array.isArray(session.volumeCacheSlotIndices)
        ? session.volumeCacheSlotIndices.slice()
        : null;
    } else {
      lastTrajectoryVolumeCacheId = "";
      generatedTrajectoryVolumeCount = 0;
      lastTrajectoryVolumeCacheSlotIndices = null;
    }
    if (typeof lastZPathTxt !== "undefined" && session.lastZPathTxt != null) {
      lastZPathTxt = session.lastZPathTxt;
    }

    manualBootstrapDone = true;
    manualBootstrapPending = false;
    manualDefaultSelectionApplied = true;
    buildManualPickerRows();
    syncTraversalModeButtonStates();
    syncTraversalAltButtons();
    syncTraversalSettingsText();
    syncManualModeChrome();
    syncManualVolumeScatterHighlight();

    // The viewer selected now, not the one the waypoint tab was left with.
    var backend = preferredManualVolumeBackend() || "chimerax";
    var hasCx = lastVolumePayload
      && countNonemptyChimeraxSlots(lastVolumePayload.images || []) > 0;
    var hasVtkBlobs = !!(lastVolumePayload
      && loadedManualVolumeCount(lastVolumePayload.volumes || []) > 0);
    if (!hasVtkBlobs && volumePayload()) {
      hasVtkBlobs = loadedManualVolumeCount(volumeSlots() || []) > 0;
    }
    if (hasCx && !isInteractiveVolumeBackend(backend)) {
      selectTrajVolumeBackend("chimerax");
      applyVolumePayloadDisplay(lastVolumePayload, "chimerax");
    } else if (hasVtkBlobs && isInteractiveVolumeBackend(backend)) {
      // Volumes in the slice or 3-D viewer. Do not treat
      // a sparse null volumes[] array (slot placeholders) as displayable media —
      // that forced VTK and left the viewer stuck on "Loading volume…".
      selectTrajVolumeBackend(backend);
      applyVolumePayloadDisplay(lastVolumePayload || volumePayload(), backend);
    } else {
      // Deferred choose-waypoints chrome (Decode/Render), matching pre-handoff.
      if (backend === "vtk" || backend === "slice") {
        selectTrajVolumeBackend(backend);
      } else {
        selectTrajVolumeBackend("chimerax");
      }
      clearVolumeViewerJobStatus();
      trajVolDisplay.setChimeraxRendering(false);
      syncTrajVolBackendChrome();
      ensureManualVolumeViewerOrRenderOption();
      // A decode given back with ChimeraX images only: a slice or 3-D viewer chosen in
      // the other tab gets its volumes from the cache, as choosing that viewer does.
      if (isInteractiveVolumeBackend(backend) && hasGeneratedTrajectoryVolumes()) {
        ensureInteractiveBackendVolumes(backend);
      } else if (!isInteractiveVolumeBackend(backend) && hasGeneratedTrajectoryVolumes()) {
        // One given back with no ChimeraX images (it was shown in the slice or 3-D
        // viewer, or its render was still out at the leave) gets its slots from the
        // session, and ChimeraX owes their renders, drawn from the cache:
        // ensureManualVolumeViewerOrRenderOption does nothing while a decode is held,
        // and the forget at the return left the slider empty.
        syncManualVolumeSliderPreview({ fromSession: true });
      }
    }

    if (Number.isFinite(Number(session.focusIndex)) && session.focusIndex >= 0) {
      rememberDisplayedVolumeFocusIndex(session.focusIndex);
      trajVolDisplay.setFocusIndex(session.focusIndex);
    }

    function finishRestoredWaypointGeometry() {
      // Rebuild path in the live axis frame from catalog markers / plot rows.
      var wantInterp = !!(manualVolumeSnapActive || graphTraversalActive
        || (session.interpolationArmed && (session.volumeSnapActive || session.graphActive)));
      if (wantInterp) {
        syncManualSelectionToAnchors({
          forceInterp: true,
          snapVolume: !!manualVolumeSnapActive,
          directLine: !!manualVolumeSnapActive && !graphTraversalActive
        });
      } else {
        syncManualAnchorsPreview({ skipVolumeSync: true });
      }
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      syncDirectModeVolumePendingOverlay();
      updateGenerateVolumesButtonLabel();
      syncTrajGifRecordButton();
      syncTrajReverseButton();
    }

    if (manualCatalogLoaded) {
      refreshAnalyzeMarkersForCurrentAxes().then(finishRestoredWaypointGeometry);
    } else {
      finishRestoredWaypointGeometry();
    }
    return true;
  }

  function restoreLastManualVolumeSelection() {
    if (lastManualSelectedVolIds.length >= 2) {
      manualSelectedVolIds = lastManualSelectedVolIds.slice();
      manualDefaultSelectionApplied = true;
      buildManualPickerRows();
      return true;
    }
    return false;
  }

  function clearInteractiveAnchorState() {
    anchorIndicesActive = null;
    anchorTrajXY = null;
    editableTrajXY = null;
    trajPlotRows = null;
    trajMarkerColors = null;
    manualInterpTrajectoryCount = 0;
    lastLatentTrajectoryPointCount = 0;
    manualTrajectoryVolumeIds = [];
    anchorKmeansVolumeIds = [];
    plotRowXYOverride = {};
    resetAnchorPathOrderToDefault();
    setNPointsDisabled("path", false);
    setTrajectoryModesLockedForAnchors(false);
    syncAnchorIndicesUI();
  }

  function endpointsFromCurrentPath() {
    if (anchorTrajXY && anchorTrajXY.length >= 2) {
      return {
        start: [Number(anchorTrajXY[0][0]), Number(anchorTrajXY[0][1])],
        end: [
          Number(anchorTrajXY[anchorTrajXY.length - 1][0]),
          Number(anchorTrajXY[anchorTrajXY.length - 1][1])
        ]
      };
    }
    return currentTrajectoryEndpoints();
  }

  function resetScatterDirectNPoints() {
    nPointsEl.value = String(DEFAULT_DIRECT_TRAJ_N_POINTS);
    syncPointsSelectorRange();
  }

  function resetManualInterpNPoints() {
    manualSnapNPointsEl.value = String(DEFAULT_MANUAL_TRAJ_N_POINTS);
    manualGraphNPointsEl.value = String(DEFAULT_MANUAL_TRAJ_N_POINTS);
    syncPointsSelectorRange();
  }

  function leaveManualForScatterMode(mode) {
    coordsRequestId++;
    manualVolumeLoadGeneration++;
    manualVolumePrefetchGeneration++;
    manualChimeraxLoadGeneration++;
    // The decode still loading back from the cache is this tab's: its reply, come in
    // the direct tab, showed it on the line as the line's own.
    cancelTrajectoryVolumeCacheFetch();
    manualCoordsInFlight = false;
    manualCoordsFlightGen++;
    manualBootstrapPending = false;
    directModeSetupPending = false;
    resetTrajectoryVolumeStaleState();
    mode = mode === "nearest" ? "nearest" : "direct";
    // Non-PC*/z* axes cannot use direct interpolation — enter snap-to-nearest.
    if (mode === "direct" && !directTraversalAllowedForAxes(sx.value, sy.value)) {
      mode = "nearest";
    }
    // Both direct and nearest are direct-trace modes; keep endpoint catalog
    // handoff for either so leaving choose-waypoints preserves volumes.
    var directEndpointSnapshot = snapshotDirectEndpointCatalogDisplay();
    pendingDirectEndpointSnapshot = null;
    pendingDirectModeHandoff = null;
    var cacheIdAtLeave = lastTrajectoryVolumeCacheId || "";
    persistManualWaypointSession();
    // Detach waypoint-generated cache before clearing the display so dense PC1
    // frames are not retained on trajVolDisplay (seedCatalog would otherwise
    // prefer them over the sparse endpoint snapshot and map frame 1 → path end).
    var detachWaypointVolumeCache = !!(lastManualWaypointSession
      && lastManualWaypointSession.volumeCacheId);
    if (detachWaypointVolumeCache) {
      lastTrajectoryVolumeCacheId = "";
      generatedTrajectoryVolumeCount = 0;
      lastTrajectoryVolumeCacheSlotIndices = null;
    }
    clearManualAnalyzeVolumeDisplay();
    // The heap's frames that no file draws again, as this tab leaves them (stashed just
    // now), when the session kept for the return (this leave's, or an earlier one when
    // this leave stores none) holds the decode this tab leaves with: the direct tab
    // files its own images under the same volume ids (its line's ends are PC1·1 and
    // PC1·10), and the forget at the return drops them all. A decode no session holds
    // goes with that forget, and so do its frames. A session the return cannot restore
    // does not give its decode back either; enterManualMode says which of its frames
    // stay.
    waypointHeapFramesAtLeave = lastManualWaypointSession
        && (lastManualWaypointSession.volumeCacheId || "") === cacheIdAtLeave
      ? trajRenderingHeap.framesExcept(
        manualCatalog.filter(function(entry) {
          return catalogVolumeFileAvailable(entry.id);
        }).map(function(entry) { return "id:" + String(entry.id); })
      )
      : [];
    if (detachWaypointVolumeCache && !volumePayload()) {
      lastVolumePayload = null;
    }
    directEndpointVolumeIds = [];
    var endpoints = endpointsFromCurrentPath();
    var pathPointCount = preservedManualPathPointCount();
    var preservedVolIds = (directEndpointSnapshot && directEndpointSnapshot.ids)
      ? directEndpointSnapshot.ids.slice()
      : currentPathEndpointVolumeIds();
    clearInteractiveAnchorState();
    manualSelectedVolIds = [];
    manualTrajectoryVolumeIds = [];
    manualBootstrapDone = false;
    buildManualPickerRows();
    graphTraversalActive = false;
    manualVolumeSnapActive = false;
    manualParticleSnapPathActive = false;
    trajectoryMode = mode;
    ensureCurrentTrajectoryPath();
    // Direct and nearest share the direct-trace handoff (endpoint catalog,
    // path length). Mode only selects interpolation vs particle snap on fetch.
    if (endpoints) {
      if (!manualCatalogLoaded) {
        directModeSetupPending = true;
        pendingDirectEndpointSnapshot = directEndpointSnapshot;
        pendingDirectModeHandoff = {
          endpoints: {
            start: endpoints.start.slice(),
            end: endpoints.end.slice()
          },
          pathPointCount: pathPointCount,
          endpointVolumeIds: preservedVolIds.slice()
        };
        loadManualVolumeCatalog();
        syncTraversalModeButtonStates();
        updateGenerateVolumesButtonLabel();
        redrawTrajectoryOverlay();
        return;
      }
      applyPreservedScatterDirectPath(endpoints, pathPointCount, preservedVolIds);
    } else if (!setupDirectModePc1Endpoints()) {
      resetScatterDirectNPoints();
      if (!startXY || !endXY) {
        initDefaultTrajectory(scatterLoadGeneration);
        syncTraversalModeButtonStates();
        updateGenerateVolumesButtonLabel();
        syncTrajectoryVolumeChrome();
        return;
      }
    } else {
      resetScatterDirectNPoints();
    }
    if (directEndpointSnapshot && directEndpointSnapshot.ids) {
      directEndpointVolumeIds = directEndpointSnapshot.ids.slice();
      var handoffPath = activeTrajectoryPath();
      if (handoffPath && typeof handoffPath.setEndpointVolumeIds === "function") {
        handoffPath.setEndpointVolumeIds(directEndpointVolumeIds);
      }
    }
    var restoredEndpointVolumes = directEndpointSnapshot
      && applyDirectEndpointCatalogDisplay(directEndpointSnapshot);
    if (!restoredEndpointVolumes) {
      applyDirectTraceCatalogChromeWithoutAutoRender();
    }
    snapVolumeFocusToActiveTick(0);
    trajVolDisplay._syncVolumeNavChrome();
    syncTraversalModeButtonStates();
    updateGenerateVolumesButtonLabel();
    redrawTrajectoryOverlay();
    syncTrajectoryVolumeChrome();
    syncDirectModeVolumePendingOverlay();
    var handoffVolumesRestored = !!(directEndpointSnapshot
      && (directEndpointSnapshot.first || directEndpointSnapshot.last));
    fetchTrajectoryCoords({
      preserveGeneratedVolumes: handoffVolumesRestored,
      // Keep client polyline for direct interpolation handoff; nearest must snap.
      preserveDirectTracePathXY: !!(handoffVolumesRestored && mode === "direct")
    });
  }

  function enterManualMode(prevMode) {
    directEndpointVolumeIds = [];
    directModeSetupPending = false;
    pendingDirectEndpointSnapshot = null;
    pendingDirectModeHandoff = null;
    resetTrajectoryVolumeStaleState();
    trajVolDisplay.setIncompleteVolumeOverlay(false);
    graphTraversalActive = false;
    manualVolumeSnapActive = false;
    manualParticleSnapPathActive = false;
    trajectoryMode = "manual";
    ensureCurrentTrajectoryPath();
    clearInteractiveAnchorState();
    startXY = null;
    endXY = null;
    editableTrajXY = null;
    removeOverlayTraces();
    syncTraversalModeButtonStates();
    updateGenerateVolumesButtonLabel();
    if (prevMode !== "manual") {
      // The direct tab's decode is of its own path, not of the one this tab restores
      // or starts: kept, that path took its images by position, and a render drew
      // its cache onto it; also once a dragged point had taken the cache id. When this
      // tab's session is restored, the decode it holds comes back, and so do the heap
      // frames kept with it at the leave. Particles typed beside fewer than two volumes
      // get no session back, nor its decode. Their frames stay only as the direct tab
      // left them, while the heap still holds them and the direct tab holds no decode
      // (no cache id, which a point dragged after a decode also leaves): kept, they are
      // still without their decode: they look ready, and Rotate does not turn them, as
      // the strict xfail
      // test_particles_typed_alone_are_turned_after_a_visit_to_the_direct_tab records.
      // While the direct tab holds a decode they go with this forget, and the particles
      // owe theirs.
      var sessionRestores = !!(lastManualWaypointSession
        && lastManualWaypointSession.volIds
        && lastManualWaypointSession.volIds.length >= 2);
      var framesBack = waypointHeapFramesAtLeave.filter(function(frame) {
        return sessionRestores
          || (!lastTrajectoryVolumeCacheId && trajRenderingHeap.has(frame[0]));
      });
      forgetDecodedVolumesOfReplacedPath({ directTabLeft: true });
      framesBack.forEach(function(frame) {
        trajRenderingHeap.put(frame[0], frame[1]);
      });
      waypointHeapFramesAtLeave = [];
      if (restoreManualWaypointSession()) {
        return;
      }
      resetManualInterpNPoints();
      if (restoreLastManualVolumeSelection()) {
        syncManualVolumeScatterHighlight();
        scheduleManualBootstrap();
      } else if (manualCatalogLoaded) {
        applyDefaultManualPc1Selection(true);
      } else {
        loadManualVolumeCatalog();
      }
      return;
    }
    resetManualInterpNPoints();
    if (manualSelectedVolIds.length >= 2) {
      syncManualAnchorsPreview();
    } else if (manualCatalogLoaded) {
      if (!restoreLastManualVolumeSelection()) applyDefaultManualPc1Selection(true);
      else scheduleManualBootstrap();
    } else {
      loadManualVolumeCatalog();
    }
  }

  function toggleManualVolumeSelection(volId) {
    volId = String(volId);
    var idx = manualSelectedVolIds.indexOf(volId);
    if (idx >= 0) {
      manualSelectedVolIds.splice(idx, 1);
      finishManualIndividualDeselection(plotRowForManualVolId(volId));
      return;
    }
    if (trajectoryAddPointsBusy()) return;
    // No Other particles: a pick replaces the path when it makes the selection a
    // path (its second volume), in either tab, or when it takes the direct tab's
    // typed or imported anchors off (one volume brings the line back). The line
    // stays through the first pick, and keeps what was decoded for it.
    var replacesPath = !(manualActiveCustomPlotRows && manualActiveCustomPlotRows.length)
      && (manualSelectedVolIds.length === 1
        || (directTraceTraversalMode() && !manualSelectedVolIds.length
          && hasAnchorIndices()));
    manualSelectedVolIds.push(volId);
    persistManualVolumeSelection();
    resetVolumeDisplayFocusEngaged();
    resetAnchorPathOrderToDefault();
    buildManualPickerRows();
    syncAnchorPathOrderUI();
    if (replacesPath) forgetDecodedVolumesOfReplacedPath();
    invalidateManualVolumeDisplayForSelectionChange();
    syncManualVolumeScatterHighlight();
    resetManualInterpolationArmed();
    syncManualAnchorsPreview();
  }

  function rememberPlotRowXY(plotRow, xy) {
    plotRow = Number(plotRow);
    if (!Number.isFinite(plotRow) || plotRow < 0 || !xy || xy.length < 2) return;
    var x = Number(xy[0]);
    var y = Number(xy[1]);
    if (!Number.isFinite(x) || !Number.isFinite(y)) return;
    if (typeof plotRowXYOverride !== "object" || !plotRowXYOverride) {
      plotRowXYOverride = {};
    }
    plotRowXYOverride[plotRow] = [x, y];
  }

  function rememberPlotRowXYList(rows, xyList) {
    if (!rows || !xyList || rows.length !== xyList.length) return;
    for (var i = 0; i < rows.length; i++) {
      rememberPlotRowXY(rows[i], xyList[i]);
    }
  }

  function scatterXYForPlotRow(plotRow) {
    var ti = scatterRowToTraceIndex(plotRow);
    if (ti >= 0 && gd.data && gd.data[0]) {
      var tr = gd.data[0];
      var x = isPlotlyArray(tr.x) ? Number(plotlyAt(tr.x, ti)) : Number(tr.x);
      var y = isPlotlyArray(tr.y) ? Number(plotlyAt(tr.y, ti)) : Number(tr.y);
      if (Number.isFinite(x) && Number.isFinite(y)) return [x, y];
    }
    // Particles omitted from the scatter subsample (e.g. Add-random) still need
    // path coordinates — use server-provided overrides when present.
    var key = Number(plotRow);
    if (Number.isFinite(key) && plotRowXYOverride && plotRowXYOverride[key]) {
      var ov = plotRowXYOverride[key];
      if (ov && ov.length === 2) {
        var ox = Number(ov[0]);
        var oy = Number(ov[1]);
        if (Number.isFinite(ox) && Number.isFinite(oy)) return [ox, oy];
      }
    }
    return null;
  }

  function trajXYFromPlotRows(rows) {
    if (!rows || rows.length < 2) return null;
    var out = [];
    for (var i = 0; i < rows.length; i++) {
      var pt = scatterXYForPlotRow(rows[i]);
      if (!pt) return null;
      out.push(pt.slice());
    }
    return out;
  }

  /**
   * Before an axis reload wipes path XY, bind each sample to a plot-row id using
   * the still-mounted scatter (old axis units). Preserve-path reload then
   * reprojects those rows into the new axes.
   *
   * Always rebind when ``force`` is set: server nearest rows may lie outside the
   * scatter subsample, and trajXYFromPlotRows then fails after the axis change.
   */
  function ensureTrajectoryPlotRowsFromCurrentPath(opts) {
    opts = opts || {};
    var force = !!opts.force;
    if (!force && trajPlotRows && trajPlotRows.length >= 2) return true;
    if (!force && anchorIndicesActive && anchorIndicesActive.length >= 2) return true;
    var pathXY = null;
    pathXY = currentTrajectoryPathXY(
      Math.max(2, (editableTrajXY && editableTrajXY.length) || currentNPoints() || 2)
    );
    if (!pathXY || pathXY.length < 2) return false;
    var rows = [];
    for (var i = 0; i < pathXY.length; i++) {
      var row = nearestPlotRowForXY(Number(pathXY[i][0]), Number(pathXY[i][1]));
      if (row == null || row < 0 || !Number.isFinite(Number(row))) return false;
      rows.push(Number(row));
    }
    trajPlotRows = rows;
    return true;
  }

  /**
   * Path XY for an ordered waypoint list: catalog volumes use marker.xy (true
   * PC / kmeans latent coordinates); Other / random indices use scatter
   * particle positions. Required after Original-order rewrites so PC1 points
   * are not snapped onto nearest-particle plot rows.
   */
  function manualPathXYForOrderedAnchorRows(orderedRows) {
    orderedRows = (orderedRows || []).map(Number).filter(function(row) {
      return isFinite(row);
    });
    if (orderedRows.length < 2) return null;
    var volsByRow = {};
    (manualSelectedVolIds || []).forEach(function(id) {
      var row = plotRowForManualVolId(id);
      if (row == null || !isFinite(row)) return;
      row = Number(row);
      if (!volsByRow[row]) volsByRow[row] = [];
      volsByRow[row].push(String(id));
    });
    var out = [];
    var customSet = {};
    (manualActiveCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row)) customSet[row] = true;
    });
    for (var i = 0; i < orderedRows.length; i++) {
      var want = Number(orderedRows[i]);
      if (!isFinite(want)) return null;
      var list = volsByRow[want];
      var pt = null;
      if (customSet[want]) {
        pt = scatterXYForPlotRow(want);
      }
      if (!pt && list && list.length) {
        var volId = list.shift();
        pt = scatterXYForVolumeId(volId);
      }
      if (!pt) {
        pt = scatterXYForPlotRow(want);
      }
      if (!pt) return null;
      out.push(pt.slice());
    }
    return out;
  }

  function resolveWaypointPathXYForRows(orderedRows) {
    orderedRows = (orderedRows || []).map(Number).filter(function(row) {
      return isFinite(row);
    });
    if (orderedRows.length < 2) return null;
    var primary = manualPathXYForOrderedAnchorRows(orderedRows);
    if (primary && primary.length === orderedRows.length) return primary;
    var scatter = trajXYFromPlotRows(orderedRows);
    if (scatter && scatter.length === orderedRows.length) return scatter;
    return null;
  }

  function installWaypointAnchorPathXY(orderedRows) {
    orderedRows = (orderedRows || []).map(Number).filter(function(row) {
      return isFinite(row);
    });
    if (orderedRows.length < 2) return false;
    var xy = resolveWaypointPathXYForRows(orderedRows);
    if (!xy || xy.length !== orderedRows.length) return false;
    anchorIndicesActive = orderedRows.slice();
    anchorTrajXY = xy.map(function(p) {
      return [Number(p[0]), Number(p[1])];
    });
    editableTrajXY = null;
    trajPlotRows = null;
    lastLatentTrajectoryPointCount = orderedRows.length;
    var pathObj = activeTrajectoryPath();
    if (pathObj) {
      if (typeof pathObj.setAnchorRows === "function") pathObj.setAnchorRows(orderedRows.slice());
      if (typeof pathObj.setAnchorPathXY === "function") {
        pathObj.setAnchorPathXY(anchorTrajXY.map(function(p) { return p.slice(); }));
      }
      if (typeof pathObj.setEditableXY === "function") pathObj.setEditableXY(null);
      if (typeof pathObj.setSamplePlotRows === "function") pathObj.setSamplePlotRows(null);
    }
    return true;
  }

  function ensureWaypointPathXYForOverlay() {
    if (anchorTrajXY && anchorTrajXY.length >= 2
        && (!anchorIndicesActive || anchorTrajXY.length === anchorIndicesActive.length)) {
      return anchorTrajXY;
    }
    if (hasAnchorIndices() && anchorIndicesActive && anchorIndicesActive.length >= 2
        && installWaypointAnchorPathXY(anchorIndicesActive)) {
      return anchorTrajXY;
    }
    return anchorTrajXY;
  }

  function activeManualTrajectoryXY() {
    if (manualInterpolatedPathExpansionArmed()) {
      ensureManualInterpolatedScatterPath();
      forceManualInterpolatedScatterPathIfNeeded();
    }
    var expected = expectedManualInterpolatedPointCount();
    if (anchorTrajXY && anchorTrajXY.length >= 2) {
      // Exact match only — a longer path is stale after deselection/shrink.
      if (!expected || anchorTrajXY.length === expected) return anchorTrajXY;
    }
    if (trajPlotRows && trajPlotRows.length >= 2) {
      var fromRows = trajXYFromPlotRows(trajPlotRows);
      if (fromRows && fromRows.length === trajPlotRows.length) {
        if (!expected || fromRows.length === expected) return fromRows;
      }
    }
    return null;
  }

  function plotRowFromTraceIndex(ti) {
    if (ti < 0 || !gd.data || !gd.data[0] || !gd.data[0].customdata) return -1;
    var row = plotlyDataRowAsArray(PLOTLY.rowAt(gd.data[0].customdata, ti));
    if (row.length > 1 && isFinite(Number(row[1]))) return Number(row[1]);
    return -1;
  }

  function nearestPlotRowForXY(px, py) {
    if (!gd.data || !gd.data[0]) return -1;
    var trace = gd.data[0];
    var xs = trace.x;
    var ys = trace.y;
    var n = plotlyArrayLength(xs);
    if (!n) return -1;
    var bestTi = -1;
    var bestD = Infinity;
    for (var i = 0; i < n; i++) {
      var x = Number(plotlyAt(xs, i));
      var y = Number(plotlyAt(ys, i));
      if (!isFinite(x) || !isFinite(y)) continue;
      var d = (x - px) * (x - px) + (y - py) * (y - py);
      if (d < bestD) {
        bestD = d;
        bestTi = i;
      }
    }
    return plotRowFromTraceIndex(bestTi);
  }

  function expectedManualSnapPointCount(nAnchors, nInterp) {
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)));
    nInterp = Math.max(0, Math.floor(Number(nInterp)));
    if (nAnchors < 2) return 0;
    return (nAnchors - 1) * (nInterp + 1) + 1;
  }

  function resolvedTrajectoryVolumeCount() {
    var session = activeTrajectorySession();
    if (session && isManualTraversalMode()) {
      var sessionN = (manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples())
        ? session.sampleCount()
        : session.waypointCount();
      if (Number.isFinite(sessionN) && sessionN >= 2) return sessionN;
    }
    if (isManualTraversalMode() && hasAnchorIndices() && !manualInterpolationArmed()) {
      return anchorIndicesActive.length;
    }
    // Prefer live path geometry so deselection cannot leave a larger stale count.
    if (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())
        && editableTrajXY && editableTrajXY.length >= 2) {
      return editableTrajXY.length;
    }
    if (trajPlotRows && trajPlotRows.length >= 2) return trajPlotRows.length;
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY.length;
    var interpN = Math.floor(Number(manualInterpTrajectoryCount));
    if (Number.isFinite(interpN) && interpN >= 2) return interpN;
    if (hasGeneratedTrajectoryVolumes() && generatedTrajectoryVolumeCount >= 2) {
      return generatedTrajectoryVolumeCount;
    }
    if (volumePayload()) {
      var fromPayload = Math.floor(Number(volumeExpectedCount()));
      if (Number.isFinite(fromPayload) && fromPayload >= 2) return fromPayload;
    }
    var fromDisplay = Math.floor(Number(trajVolDisplay.expectedVolumeCount));
    if (Number.isFinite(fromDisplay) && fromDisplay >= 2) return fromDisplay;
    if (editableTrajXY && editableTrajXY.length >= 2) return editableTrajXY.length;
    if (hasAnchorIndices()) {
      if (currentAnchorTraversalMode() === "direct") {
        var nAnchors = isManualTraversalMode()
          ? manualSelectedVolIds.length
          : anchorIndicesActive.length;
        var nInterp = isManualTraversalMode()
          ? readManualSnapNPoints()
          : currentNPoints();
        return expectedManualSnapPointCount(nAnchors, nInterp);
      }
      return anchorIndicesActive.length;
    }
    return currentNPoints();
  }

  function latentTrajectoryPointCount() {
    var session = activeTrajectorySession();
    if (session && isManualTraversalMode()) {
      var sessionN = (manualInterpolationArmed()
          || manualTrajectoryHasInteriorSamples())
        ? session.sampleCount()
        : session.waypointCount();
      if (Number.isFinite(sessionN) && sessionN >= 2) return sessionN;
    }
    // Direct-trace: editable polyline tracks the Trajectory-controls nPoints
    // immediately (before coords refresh), so the volume slider can resize now.
    if (isScatterDirectOrNearestMode()
        && !(hasAnchorIndices())
        && editableTrajXY && editableTrajXY.length >= 2) {
      return editableTrajXY.length;
    }
    // Prefer live path geometry over cached maxima so deselection shrinks counts.
    if (trajPlotRows && trajPlotRows.length >= 2) return trajPlotRows.length;
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY.length;
    var interpN = Math.floor(Number(manualInterpTrajectoryCount));
    if (Number.isFinite(interpN) && interpN >= 2) return interpN;
    var cached = Math.floor(Number(lastLatentTrajectoryPointCount));
    if (Number.isFinite(cached) && cached >= 2) return cached;
    return resolvedTrajectoryVolumeCount();
  }

  function buildLinearInterpolatedPathXY(anchorXY, interpolationPoints) {
    var nPerSeg = interpolationPoints + 2;
    var out = [];
    for (var seg = 0; seg < anchorXY.length - 1; seg++) {
      var a = anchorXY[seg];
      var b = anchorXY[seg + 1];
      for (var k = 0; k < nPerSeg - 1; k++) {
        var t = (nPerSeg <= 1) ? 0 : k / (nPerSeg - 1);
        out.push([
          a[0] + t * (b[0] - a[0]),
          a[1] + t * (b[1] - a[1])
        ]);
      }
    }
    out.push(anchorXY[anchorXY.length - 1].slice());
    return out;
  }

  /** Direct-line densify: interiors follow catalog/PC marker XY, not particle snap. */
  function manualDirectLineDensifyActive() {
    return isManualTraversalMode()
      && !!manualVolumeSnapActive
      && !manualParticleSnapPathActive
      && !isGraphTraversalActive();
  }

  function snapshotManualDirectLinePathXY() {
    if (!manualDirectLineDensifyActive()) return null;
    if (!anchorTrajXY || anchorTrajXY.length < 2) return null;
    return anchorTrajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
  }

  function restoreManualDirectLinePathXY(preserved) {
    if (!preserved || preserved.length < 2) return false;
    trajPlotRows = null;
    anchorTrajXY = preserved.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    manualInterpTrajectoryCount = anchorTrajXY.length;
    lastLatentTrajectoryPointCount = manualInterpTrajectoryCount;
    return true;
  }

  /**
   * Whether applyTrajectoryCoordsPayload should keep the client densified
   * polyline. Opt out for intentional path rebuilds (visit-order, etc.).
   */
  function shouldPreserveManualDirectLinePathXY(opts) {
    opts = opts || {};
    if (opts.preserveDirectLineXY === true) return true;
    if (opts.preserveDirectLineXY === false) return false;
    if (opts.colorsOnly || opts.replacePathXY || opts.anchorPathOrderChange) {
      return false;
    }
    return manualDirectLineDensifyActive();
  }

  function directPathAnchorSlotMap(nAnchors, interpolationPoints, pathLen) {
    if (nAnchors < 2 || pathLen < 2) return {};
    if (interpolationPoints <= 0) {
      if (pathLen !== nAnchors) return {};
      var only = {};
      for (var i = 0; i < nAnchors; i++) only[i] = i;
      return only;
    }
    var perSeg = interpolationPoints + 1;
    if ((nAnchors - 1) * perSeg + 1 !== pathLen) return {};
    var slots = { 0: 0 };
    for (var segI = 1; segI < nAnchors; segI++) {
      slots[segI * perSeg] = segI;
    }
    return slots;
  }

  function dedupeConsecutiveSnapPath(plotRows, trajXY) {
    if (!plotRows.length) return { plotRows: [], trajXY: [] };
    var rows = [plotRows[0]];
    var xy = [trajXY[0].slice()];
    for (var i = 1; i < plotRows.length; i++) {
      if (plotRows[i] === rows[rows.length - 1]) continue;
      rows.push(plotRows[i]);
      xy.push(trajXY[i].slice());
    }
    return { plotRows: rows, trajXY: xy };
  }

  function buildManualParticleSnapTrajectoryFromAnchors(anchorRows, interpolationPoints) {
    if (!anchorRows || anchorRows.length < 2) return null;
    interpolationPoints = Math.max(0, Math.floor(Number(interpolationPoints) || 0));

    // Requirement: insert points by repeatedly splitting segments at midpoints in
    // currently-plotted (snapped) coordinates, snapping each midpoint to the nearest particle.
    // We use breadth-first expansion so the sequence is deterministic.
    var fullPlotRows = [];
    var fullTrajXY = [];
    var segCount = anchorRows.length - 1;

    for (var segI = 0; segI < segCount; segI++) {
      var leftRow = Number(anchorRows[segI]);
      var rightRow = Number(anchorRows[segI + 1]);
      var leftXY = scatterXYForPlotRow(leftRow);
      var rightXY = scatterXYForPlotRow(rightRow);
      if (!leftXY || !rightXY) return null;

      var leftNode = { row: leftRow, xy: [leftXY[0], leftXY[1]], next: null, prev: null };
      var rightNode = { row: rightRow, xy: [rightXY[0], rightXY[1]], next: null, prev: null };
      leftNode.next = rightNode;
      rightNode.prev = leftNode;

      var q = [[leftNode, rightNode]];
      var qHead = 0;
      var inserted = 0;

      while (inserted < interpolationPoints && qHead < q.length) {
        var pair = q[qHead++];
        var l = pair[0];
        var r = pair[1];
        // The endpoints must still be consecutive when expanded.
        if (l.next !== r) continue;

        var midX = (l.xy[0] + r.xy[0]) / 2;
        var midY = (l.xy[1] + r.xy[1]) / 2;

        var midRow = nearestPlotRowForXY(midX, midY);
        if (!isFinite(midRow) || midRow < 0) return null;
        var midXY = scatterXYForPlotRow(midRow);
        if (!midXY) return null;

        var mNode = {
          row: Number(midRow),
          xy: [Number(midXY[0]), Number(midXY[1])],
          next: null,
          prev: null
        };

        // Insert new node between l and r.
        mNode.prev = l;
        mNode.next = r;
        l.next = mNode;
        r.prev = mNode;

        inserted++;
        q.push([l, mNode]);
        q.push([mNode, r]);
      }

      // Collect the segment points in order.
      var segRows = [];
      var segXY = [];
      var node = leftNode;
      while (node) {
        segRows.push(node.row);
        segXY.push(node.xy.slice());
        if (node === rightNode) break;
        node = node.next;
      }
      if (segRows.length < 2) return null;

      // Avoid duplicating the right endpoint across segments.
      if (segI < segCount - 1) {
        fullPlotRows = fullPlotRows.concat(segRows.slice(0, -1));
        fullTrajXY = fullTrajXY.concat(segXY.slice(0, -1));
      } else {
        fullPlotRows = fullPlotRows.concat(segRows);
        fullTrajXY = fullTrajXY.concat(segXY);
      }
    }

    // Preserve consecutive duplicate snapped particle rows.
    // This keeps trajectory point indices aligned with volume-slider slots.
    return { plotRows: fullPlotRows, trajXY: fullTrajXY };
  }

  function ensureManualParticleSnapTrajectory(res) {
    if (!isManualTraversalMode()) return res;
    if (!manualParticleSnapPathActive && !manualVolumeSnapActive) return res;
    var anchorRows = manualAnchorPlotRowsInSelectionOrder();
    if (anchorRows.length < 2 && res && res.anchor_indices && res.anchor_indices.length >= 2) {
      anchorRows = res.anchor_indices.map(function(r) { return Number(r); });
    }
    if (anchorRows.length < 2) return res;
    var nInterp = readManualSnapNPoints();
    var expected = expectedManualSnapPointCount(anchorRows.length, nInterp);
    var actual = (res && res.traj_rows && res.traj_rows.length)
      || (res && res.traj_xy && res.traj_xy.length)
      || 0;
    // Exact match only — a denser residual path after deselection must rebuild.
    if (actual === expected) return res;
    if (!gd.data || !gd.data[0]) return res;
    var built = buildManualParticleSnapTrajectoryFromAnchors(anchorRows, nInterp);
    if (!built || built.plotRows.length < 2) return res;
    res = Object.assign({}, res);
    res.traj_rows = built.plotRows.slice();
    res.traj_xy = built.trajXY.map(function(p) { return [p[0], p[1]]; });
    res.mode = "direct";
    return res;
  }

  function manualAnchorPlotRowsInSelectionOrder() {
    return manualAnchorPlotRowsFromSelection();
  }

  function manualInterpolatedSnapArmed() {
    return isManualTraversalMode()
      && (manualVolumeSnapActive || manualParticleSnapPathActive || manualDirectSnapActive());
  }

  function expectedManualInterpolatedPointCount() {
    if (manualSnappedTrajectoryPathLocked()) {
      return trajPlotRows.length;
    }
    var nAnchors = manualCatalogAnchorVolIdCount();
    if (nAnchors < 2) return 0;
    return expectedManualSnapPointCount(nAnchors, readManualSnapNPoints());
  }

  function manualSnapAnchorRowsInOrder() {
    var anchorRows = manualAnchorPlotRowsInSelectionOrder();
    if (anchorRows.length >= 2) return anchorRows;
    if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
      return anchorIndicesActive.map(function(r) { return Number(r); });
    }
    return anchorRows;
  }

  function manualSnapAnchorXYInOrder(anchorRows) {
    anchorRows = anchorRows || manualSnapAnchorRowsInOrder();
    // Prefer live path geometry when it still matches the anchor count (true PC
    // / catalog marker coordinates), not nearest-particle scatter positions.
    if (anchorTrajXY && anchorTrajXY.length === anchorRows.length) {
      return anchorTrajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    }
    var path = activeTrajectoryPath();
    if (path && typeof path.anchorRowsFromSelection === "function") {
      var sel = path.anchorRowsFromSelection({ includeCustom: true });
      if (sel.xy && sel.rows && sel.rows.length === anchorRows.length
          && sel.xy.length === anchorRows.length) {
        var same = true;
        for (var ri = 0; ri < anchorRows.length; ri++) {
          if (Number(sel.rows[ri]) !== Number(anchorRows[ri])) {
            same = false;
            break;
          }
        }
        if (same) {
          return sel.xy.map(function(p) { return [Number(p[0]), Number(p[1])]; });
        }
      }
    }
    if (manualSelectedVolIds && manualSelectedVolIds.length === anchorRows.length) {
      var fromVols = [];
      for (var vi = 0; vi < manualSelectedVolIds.length; vi++) {
        var vpt = scatterXYForVolumeId(manualSelectedVolIds[vi]);
        if (!vpt) {
          fromVols = null;
          break;
        }
        fromVols.push(vpt.slice());
      }
      if (fromVols && fromVols.length === anchorRows.length) return fromVols;
    }
    var anchorXY = [];
    for (var ai = 0; ai < anchorRows.length; ai++) {
      var pt = scatterXYForPlotRow(anchorRows[ai]);
      if (!pt) return null;
      anchorXY.push(pt.slice());
    }
    return anchorXY.length >= 2 ? anchorXY : null;
  }

  function manualInterpolatedPathExpansionArmed() {
    return manualInterpolatedSnapArmed() || manualInterpolatedCatalogActive();
  }

  function applyManualInterpolatedScatterPath(plotRows, trajXY) {
    if (!trajXY || trajXY.length < 2) return false;
    trajPlotRows = plotRows && plotRows.length === trajXY.length
      ? plotRows.map(function(r) { return Number(r); })
      : null;
    anchorTrajXY = trajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    manualInterpTrajectoryCount = anchorTrajXY.length;
    refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
    return true;
  }

  function forceManualInterpolatedScatterPathIfNeeded() {
    if (!manualInterpolatedPathExpansionArmed()) return false;
    if (manualSnappedTrajectoryPathLocked()) return true;
    var expected = expectedManualInterpolatedPointCount();
    if (expected < 2) return false;
    var actual = (anchorTrajXY && anchorTrajXY.length) || 0;
    if (actual >= expected) return true;
    var anchorRows = manualSnapAnchorRowsInOrder();
    if (anchorRows.length < 2) return false;
    var nInterp = readManualSnapNPoints();
    var anchorXY = manualSnapAnchorXYInOrder(anchorRows);
    if (!anchorXY) return false;
    var linearXY = buildLinearInterpolatedPathXY(anchorXY, nInterp);
    if (linearXY.length < expected) return false;
    return applyManualInterpolatedScatterPath(null, linearXY);
  }

  function _manualInterpolatedScatterPathReady() {
    if (!manualInterpolatedPathExpansionArmed()) return false;
    var expected = expectedManualInterpolatedPointCount();
    if (expected < 2) return !!(anchorTrajXY && anchorTrajXY.length >= 2);
    var actual = anchorTrajXY ? anchorTrajXY.length : 0;
    return actual >= expected;
  }

  function _syncManualInterpolatedScatterVisualsNow(opts) {
    opts = opts || {};
    if (!manualInterpolatedPathExpansionArmed()) return false;
    if (!opts.skipEnsure) {
      ensureManualInterpolatedScatterPath();
      forceManualInterpolatedScatterPathIfNeeded();
    }
    if (!_manualInterpolatedScatterPathReady() && !opts.allowPartial) return false;
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    return true;
  }

  function syncManualInterpolatedScatterVisuals(opts) {
    opts = opts || {};
    if (opts.immediate) {
      if (manualInterpScatterVisualSyncRaf) {
        cancelAnimationFrame(manualInterpScatterVisualSyncRaf);
        manualInterpScatterVisualSyncRaf = 0;
      }
      return _syncManualInterpolatedScatterVisualsNow(opts);
    }
    if (manualInterpScatterVisualSyncRaf) return true;
    manualInterpScatterVisualSyncRaf = requestAnimationFrame(function() {
      manualInterpScatterVisualSyncRaf = 0;
      _syncManualInterpolatedScatterVisualsNow(opts);
    });
    return true;
  }

  function ensureManualInterpolatedScatterPath() {
    if (!manualInterpolatedPathExpansionArmed()) return false;
    if (manualSnappedTrajectoryPathLocked()) return true;
    var expected = expectedManualInterpolatedPointCount();
    if (expected < 2) return false;
    var actual = (anchorTrajXY && anchorTrajXY.length) || 0;
    // Exact match is ready. Longer paths are stale after a selection shrink —
    // fall through and rebuild. Shorter paths need expansion below.
    if (actual === expected) return true;

    var anchorRows = manualSnapAnchorRowsInOrder();
    if (anchorRows.length < 2) return false;
    var nInterp = readManualSnapNPoints();
    var anchorXY = manualSnapAnchorXYInOrder(anchorRows);
    if (!anchorXY) return false;
    var linearXY = buildLinearInterpolatedPathXY(anchorXY, nInterp);
    if (linearXY.length < expected) return false;

    // Direct-line mode: keep the waypoint polyline and only insert interiors.
    // Particle-midpoint snap relocates PC/catalog paths onto the particle cloud.
    var preferLinearDirect = manualVolumeSnapActive && !manualParticleSnapPathActive
      && !isGraphTraversalActive();
    if (preferLinearDirect) {
      return applyManualInterpolatedScatterPath(null, linearXY);
    }

    if (gd.data && gd.data[0]) {
      var built = buildManualParticleSnapTrajectoryFromAnchors(anchorRows, nInterp);
      if (built && built.trajXY.length >= expected) {
        return applyManualInterpolatedScatterPath(built.plotRows, built.trajXY);
      }
      var anchorSlots = directPathAnchorSlotMap(anchorRows.length, nInterp, linearXY.length);
      var plotRows = [];
      var snappedXY = [];
      for (var pi = 0; pi < linearXY.length; pi++) {
        var plotRow;
        if (Object.prototype.hasOwnProperty.call(anchorSlots, pi)) {
          plotRow = Number(anchorRows[anchorSlots[pi]]);
        } else {
          plotRow = nearestPlotRowForXY(linearXY[pi][0], linearXY[pi][1]);
        }
        if (!isFinite(plotRow) || plotRow < 0) {
          plotRows = null;
          break;
        }
        var snapped = scatterXYForPlotRow(plotRow);
        if (!snapped) {
          plotRows = null;
          break;
        }
        plotRows.push(plotRow);
        snappedXY.push(snapped.slice());
      }
      if (plotRows && snappedXY.length >= expected) {
        // Preserve consecutive duplicates so trajectory point count remains stable.
        return applyManualInterpolatedScatterPath(plotRows, snappedXY);
      }
    }

    return applyManualInterpolatedScatterPath(null, linearXY);
  }

  function scheduleManualScatterTrajectorySync() {
    if (!manualInterpolatedPathExpansionArmed()) return;
    var gen = ++manualInterpScatterTrajectorySyncGen;
    function attempt(n) {
      if (gen !== manualInterpScatterTrajectorySyncGen) return;
      if (_manualInterpolatedScatterPathReady()) {
        syncManualInterpolatedScatterVisuals({ immediate: true, skipEnsure: true });
        return;
      }
      ensureManualInterpolatedScatterPath();
      forceManualInterpolatedScatterPathIfNeeded();
      if (_manualInterpolatedScatterPathReady()) {
        syncManualInterpolatedScatterVisuals({ immediate: true, skipEnsure: true });
        return;
      }
      if (n < 120) {
        requestAnimationFrame(function() { attempt(n + 1); });
        return;
      }
      syncManualInterpolatedScatterVisuals({ immediate: true, allowPartial: true });
    }
    attempt(0);
  }

  function manualVolumeIsKmeans(volId) {
    var entry = manualCatalogById[volId];
    return !!(entry && entry.kind === "kmeans");
  }

  function manualSelectionAllKmeans() {
    if (!manualSelectedVolIds.length) return false;
    for (var i = 0; i < manualSelectedVolIds.length; i++) {
      if (!manualVolumeIsKmeans(manualSelectedVolIds[i])) return false;
    }
    return true;
  }

  function anchorPathOrderEnabled() {
    return true;
  }

  function trajOrientation2d(a, b, c) {
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
  }

  function trajOnSegment2d(a, b, c, eps) {
    return Math.min(a[0], b[0]) - eps <= c[0] && c[0] <= Math.max(a[0], b[0]) + eps &&
      Math.min(a[1], b[1]) - eps <= c[1] && c[1] <= Math.max(a[1], b[1]) + eps;
  }

  function trajSegmentsCross(a, b, c, d) {
    var eps = 1e-12;
    var o1 = trajOrientation2d(a, b, c);
    var o2 = trajOrientation2d(a, b, d);
    var o3 = trajOrientation2d(c, d, a);
    var o4 = trajOrientation2d(c, d, b);
    if (o1 * o2 < -eps && o3 * o4 < -eps) return true;
    if (Math.abs(o1) <= eps && trajOnSegment2d(a, c, b, eps)) return true;
    if (Math.abs(o2) <= eps && trajOnSegment2d(a, d, b, eps)) return true;
    if (Math.abs(o3) <= eps && trajOnSegment2d(c, a, d, eps)) return true;
    if (Math.abs(o4) <= eps && trajOnSegment2d(c, b, d, eps)) return true;
    return false;
  }

  function trajSegmentsCrossProper(a, b, c, d) {
    var eps = 1e-12;
    var pairs = [[a, c], [a, d], [b, c], [b, d]];
    for (var i = 0; i < pairs.length; i++) {
      var dx = pairs[i][0][0] - pairs[i][1][0];
      var dy = pairs[i][0][1] - pairs[i][1][1];
      if (dx * dx + dy * dy <= eps * eps) return false;
    }
    return trajSegmentsCross(a, b, c, d);
  }

  function trajPathHasCrossings(order, points) {
    var n = order.length;
    if (n < 4) return false;
    for (var i = 0; i < n - 1; i++) {
      var a = points[order[i]];
      var b = points[order[i + 1]];
      for (var j = i + 2; j < n - 1; j++) {
        var c = points[order[j]];
        var d = points[order[j + 1]];
        if (trajSegmentsCrossProper(a, b, c, d)) return true;
      }
    }
    return false;
  }

  function trajPathLength(order, points) {
    var total = 0;
    for (var i = 0; i < order.length - 1; i++) {
      var dx = points[order[i + 1]][0] - points[order[i]][0];
      var dy = points[order[i + 1]][1] - points[order[i]][1];
      total += Math.sqrt(dx * dx + dy * dy);
    }
    return total;
  }

  function trajUncrossPathOrder(order, points) {
    order = order.slice();
    if (order.length < 4) return order;
    var changed = true;
    var guard = 0;
    var maxGuard = Math.max(64, order.length * order.length);
    var seen = {};
    while (changed) {
      changed = false;
      guard += 1;
      if (guard > maxGuard) break;
      var sig = order.join(",");
      if (seen[sig]) break;
      seen[sig] = true;
      var n = order.length;
      for (var i = 0; i < n - 1; i++) {
        for (var j = i + 2; j < n - 1; j++) {
          var a = points[order[i]];
          var b = points[order[i + 1]];
          var c = points[order[j]];
          var d = points[order[j + 1]];
          if (trajSegmentsCrossProper(a, b, c, d)) {
            var mid = order.slice(i + 1, j + 1);
            mid.reverse();
            order = order.slice(0, i + 1).concat(mid, order.slice(j + 1));
            changed = true;
            break;
          }
        }
        if (changed) break;
      }
    }
    return order;
  }

  function orderPointsShortestNoncrossingPath(points) {
    var n = points.length;
    if (n <= 1) return [0];
    if (n === 2) return [0, 1];

    function distMatrix() {
      var d = [];
      for (var i = 0; i < n; i++) {
        d[i] = [];
        for (var j = 0; j < n; j++) {
          var dx = points[j][0] - points[i][0];
          var dy = points[j][1] - points[i][1];
          d[i][j] = Math.sqrt(dx * dx + dy * dy);
        }
      }
      return d;
    }

    var order = null;
    if (n <= 9) {
      var idx = [];
      for (var p = 0; p < n; p++) idx.push(p);
      var bestDist = Infinity;
      function permute(start) {
        if (start === n) {
          if (trajPathHasCrossings(idx, points)) return;
          var d = trajPathLength(idx, points);
          if (d < bestDist) {
            bestDist = d;
            order = idx.slice();
          }
          return;
        }
        for (var k = start; k < n; k++) {
          var tmp = idx[start];
          idx[start] = idx[k];
          idx[k] = tmp;
          permute(start + 1);
          tmp = idx[start];
          idx[start] = idx[k];
          idx[k] = tmp;
        }
      }
      permute(0);
    }

    if (!order) {
      var dist = distMatrix();
      var bestNn = null;
      var bestNnDist = Infinity;
      for (var start = 0; start < n; start++) {
        var unvisited = {};
        for (var u = 0; u < n; u++) unvisited[u] = true;
        delete unvisited[start];
        var path = [start];
        var cur = start;
        while (Object.keys(unvisited).length) {
          var nxt = -1;
          var nd = Infinity;
          for (var key in unvisited) {
            var j = Number(key);
            if (dist[cur][j] < nd) {
              nd = dist[cur][j];
              nxt = j;
            }
          }
          path.push(nxt);
          delete unvisited[nxt];
          cur = nxt;
        }
        path = trajUncrossPathOrder(path, points);
        var pd = trajPathLength(path, points);
        if (pd < bestNnDist) {
          bestNnDist = pd;
          bestNn = path;
        }
      }
      order = bestNn || [0];
      for (var fill = 1; fill < n; fill++) {
        if (order.indexOf(fill) < 0) order.push(fill);
      }
    }

    order = trajUncrossPathOrder(order, points);
    return order;
  }

  /**
   * Current waypoint rows for Anchor visit order: catalog volumes plus active
   * Other / random indices. Never densified interiors (trajPlotRows alone).
   */
  function visitOrderAnchorPlotRows() {
    var rows = manualAnchorPlotRowsFromSelection();
    if (rows.length >= 2) return rows.slice();
    if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
      return anchorIndicesActive.slice();
    }
    return rows.slice();
  }

  /**
   * Inexact visit order: shortest non-crossing tour over EVERY current path
   * point (catalog volumes and Other / random indices), not only rendered ones.
   */
  function reorderManualPathPointsForDirectPath() {
    var rows = visitOrderAnchorPlotRows();
    if (rows.length < 3) {
      // Fall back to legacy kmeans-only reorder when selection rows are sparse.
      reorderManualKmeansSelectionForDirectPath();
      return;
    }
    // Prefer catalog marker.xy for PC / kmeans waypoints (true latent coords);
    // scatterXYForPlotRow alone fails for catalog plot rows absent from the
    // scatter subsample and silently aborted Inexact on PC1 + random paths.
    var points = manualPathXYForOrderedAnchorRows(rows);
    if (!points || points.length !== rows.length) {
      points = [];
      for (var i = 0; i < rows.length; i++) {
        var xy = scatterXYForPlotRow(rows[i]);
        if (!xy) return;
        points.push(xy);
      }
    }
    if (points.length !== rows.length) return;
    var order = orderPointsShortestNoncrossingPath(points);
    var orderedRows = [];
    for (var j = 0; j < order.length; j++) {
      orderedRows.push(rows[order[j]]);
    }
    reorderManualSelectionFromAnchorRows(orderedRows);
    // Anchor-only path preview; densified interiors are rebuilt by densify.
    trajPlotRows = orderedRows.slice();
    anchorIndicesActive = orderedRows.slice();
    var xyPath = manualPathXYForOrderedAnchorRows(orderedRows);
    if (!xyPath || xyPath.length !== orderedRows.length) {
      xyPath = trajXYFromPlotRows(orderedRows);
    }
    if (xyPath && xyPath.length === orderedRows.length) {
      anchorTrajXY = xyPath;
    }
  }

  function reorderManualKmeansSelectionForDirectPath() {
    if (!manualSelectionAllKmeans() || manualSelectedVolIds.length < 3) return;
    var points = [];
    for (var i = 0; i < manualSelectedVolIds.length; i++) {
      var marker = manualMarkersByVolId[manualSelectedVolIds[i]];
      if (!marker) return;
      var xy = scatterXYForVolumeId(manualSelectedVolIds[i]);
      if (!xy) return;
      points.push(xy);
    }
    if (points.length !== manualSelectedVolIds.length) return;
    var order = orderPointsShortestNoncrossingPath(points);
    var reordered = [];
    for (var j = 0; j < order.length; j++) {
      reordered.push(manualSelectedVolIds[order[j]]);
    }
    manualSelectedVolIds = reordered;
    buildManualPickerRows();
  }

  /**
   * Original order: within each PC1 / PC2 / kmeans subset on the current path,
   * place volumes in native index order. Other / random slots keep their path
   * positions and are ignored when ordering those subsets.
   */
  function reorderManualPathToOriginalCatalogIndexOrder() {
    var PathApi = CryoTrajectoryPath;
    manualSelectedVolIds = PathApi.sortCatalogVolumeIdsByOriginalIndex(
      manualSelectedVolIds.slice(),
      manualCatalogById
    );
    var rows = visitOrderAnchorPlotRows();
    if (rows.length < 2 && manualSelectedVolIds.length < 2) return null;

    var selectedSet = {};
    manualSelectedVolIds.forEach(function(id) {
      selectedSet[String(id)] = true;
    });
    var activeCustomSet = {};
    (manualActiveCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (isFinite(row)) activeCustomSet[row] = true;
    });

    var volsByRow = {};
    manualSelectedVolIds.forEach(function(id) {
      var row = plotRowForManualVolId(id);
      if (row == null || !isFinite(row)) return;
      row = Number(row);
      if (!volsByRow[row]) volsByRow[row] = [];
      volsByRow[row].push(String(id));
    });

    var slots = [];
    var seenVol = {};
    var seenCustom = {};
    rows.forEach(function(row) {
      row = Number(row);
      if (!isFinite(row)) return;
      var list = volsByRow[row];
      if (list && list.length) {
        var volId = list.shift();
        if (volId && selectedSet[volId] && !seenVol[volId]) {
          slots.push({ kind: "catalog", volId: volId, row: row });
          seenVol[volId] = true;
        }
        return;
      }
      if (activeCustomSet[row] && !seenCustom[row]
          && manualCustomPlotRows.indexOf(row) >= 0) {
        slots.push({ kind: "custom", row: row });
        seenCustom[row] = true;
      }
    });
    manualSelectedVolIds.forEach(function(id) {
      id = String(id);
      if (seenVol[id] || !selectedSet[id]) return;
      var prow = plotRowForManualVolId(id);
      slots.push({
        kind: "catalog",
        volId: id,
        row: prow != null && isFinite(prow) ? Number(prow) : null
      });
      seenVol[id] = true;
    });
    (manualActiveCustomPlotRows || []).forEach(function(row) {
      row = Number(row);
      if (!isFinite(row) || seenCustom[row] || !activeCustomSet[row]
          || manualCustomPlotRows.indexOf(row) < 0) {
        return;
      }
      slots.push({ kind: "custom", row: row });
      seenCustom[row] = true;
    });

    // Other slots keep their places. The particle in each of those places
    // follows the typed / insertion order, not particle-number order and not
    // the order an Inexact or Exact tour left behind.
    (function applyRegistryOrderToCustomSlots(slotList) {
      var wanted = [];
      var seenWanted = {};
      (manualCustomPlotRows || []).forEach(function(row) {
        row = Number(row);
        if (!isFinite(row) || row < 0 || seenWanted[row]) return;
        seenWanted[row] = true;
        wanted.push(row);
      });
      var present = {};
      slotList.forEach(function(slot) {
        if (slot && slot.kind === "custom" && isFinite(Number(slot.row))) {
          present[Number(slot.row)] = true;
        }
      });
      var seq = [];
      var seenSeq = {};
      wanted.forEach(function(row) {
        if (!present[row] || seenSeq[row]) return;
        seenSeq[row] = true;
        seq.push(row);
      });
      slotList.forEach(function(slot) {
        if (!slot || slot.kind !== "custom") return;
        var row = Number(slot.row);
        if (seenSeq[row]) return;
        seenSeq[row] = true;
        seq.push(row);
      });
      var cursor = 0;
      slotList.forEach(function(slot) {
        if (!slot || slot.kind !== "custom" || cursor >= seq.length) return;
        slot.row = seq[cursor++];
      });
    })(slots);

    var rewritten = PathApi.reorderSlotsByOriginalCatalogIndex(slots, manualCatalogById);
    var orderedRows = [];
    rewritten.slots.forEach(function(slot) {
      if (!slot) return;
      if (slot.kind === "custom") {
        orderedRows.push(Number(slot.row));
        return;
      }
      var nextRow = plotRowForManualVolId(slot.volId);
      if (nextRow != null && isFinite(nextRow)) orderedRows.push(Number(nextRow));
      else if (slot.row != null && isFinite(slot.row)) orderedRows.push(Number(slot.row));
    });

    manualSelectedVolIds = rewritten.volIds.slice();
    manualActiveCustomPlotRows = rewritten.customRows.slice();
    if (manualSelectedVolIds.length >= 2) persistManualVolumeSelection();
    buildManualPickerRows();
    return orderedRows.length >= 2 ? orderedRows : null;
  }

  /**
   * Install Original visit order on the live path: PC1 / PC2 / kmeans subsets
   * follow native index order; Other waypoints are ignored when ordering them.
   */
  function applyOriginalCatalogIndexPathOrderNow(opts) {
    opts = opts || {};
    if (!isManualTraversalMode()) {
      return null;
    }
    var orderedRows = reorderManualPathToOriginalCatalogIndexOrder();
    if (!(orderedRows && orderedRows.length >= 2)) return orderedRows;

    var densified = (
      (manualInterpolationArmed())
      || (
        manualTrajectoryHasInteriorSamples()
        && trajPlotRows
        && anchorIndicesActive
        && trajPlotRows.length > anchorIndicesActive.length
      )
    );
    if (densified) {
      // Keep densified interiors; only refresh waypoint visit order.
      anchorIndicesActive = orderedRows.slice();
      return orderedRows;
    }

    var session = activeTrajectorySession();
    if (session) {
      session.setVisitOrderPath("preserve", orderedRows);
    } else {
      var path = activeTrajectoryPath();
      if (path && typeof path.setAnchorsFromOrderedRows === "function") {
        path.setAnchorsFromOrderedRows(orderedRows);
      } else {
        anchorIndicesActive = orderedRows.slice();
        trajPlotRows = orderedRows.slice();
      }
    }
    // Always prefer catalog marker.xy after Original-order installs. Visit-order
    // mutations historically used nearest-particle plot rows, which misplaces
    // PC1 after Other deselection.
    var markerXY = manualPathXYForOrderedAnchorRows(orderedRows);
    if (markerXY && markerXY.length === orderedRows.length) {
      var pathForXY = activeTrajectoryPath();
      if (pathForXY && typeof pathForXY.setAnchorPathXY === "function") {
        pathForXY.setAnchorPathXY(markerXY);
      } else {
        anchorTrajXY = markerXY;
      }
    } else if (!anchorTrajXY || anchorTrajXY.length !== orderedRows.length) {
      var fallbackXY = trajXYFromPlotRows(orderedRows);
      if (fallbackXY && fallbackXY.length === orderedRows.length) {
        anchorTrajXY = fallbackXY;
      }
    }
    // Selection/deselection paths often return before syncManualAnchorsPreview;
    // refresh the overlay so Original index order is visible immediately.
    if (!opts.skipChrome) {
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      updateGenerateVolumesButtonLabel();
    }
    return orderedRows;
  }

  /**
   * Reorder the current catalog/custom selection to match an ordered list of
   * plot rows (e.g. server exact shortest-path permutation). Does not add
   * interior samples — only permutes the existing waypoint set.
   */
  function reorderManualSelectionFromAnchorRows(orderedRows) {
    orderedRows = (orderedRows || []).map(Number).filter(function(row) {
      return isFinite(row);
    });
    if (orderedRows.length < 2) return false;
    // Queue volumes per plot_row so co-located catalog volumes (duplicate rows)
    // stay aligned with path slots instead of collapsing to last-writer-wins.
    var volsByRow = {};
    manualSelectedVolIds.forEach(function(id) {
      var row = plotRowForManualVolId(id);
      if (row == null || !isFinite(row)) return;
      row = Number(row);
      if (!volsByRow[row]) volsByRow[row] = [];
      volsByRow[row].push(String(id));
    });
    var newSelected = [];
    var seenVol = {};
    var newActiveCustom = [];
    var seenCustom = {};
    orderedRows.forEach(function(row) {
      var list = volsByRow[row];
      if (list && list.length) {
        var volId = list.shift();
        if (volId && !seenVol[volId]) {
          newSelected.push(volId);
          seenVol[volId] = true;
        }
      }
      if (manualCustomPlotRows.indexOf(row) >= 0 && !seenCustom[row]) {
        newActiveCustom.push(row);
        seenCustom[row] = true;
      }
    });
    manualSelectedVolIds.forEach(function(id) {
      if (!seenVol[String(id)]) newSelected.push(String(id));
    });
    manualActiveCustomPlotRows.forEach(function(row) {
      row = Number(row);
      if (isFinite(row) && !seenCustom[row] && manualCustomPlotRows.indexOf(row) >= 0) {
        newActiveCustom.push(row);
      }
    });
    manualSelectedVolIds = newSelected;
    manualActiveCustomPlotRows = newActiveCustom;
    if (manualSelectedVolIds.length >= 2) persistManualVolumeSelection();
    buildManualPickerRows();
    return true;
  }

  /**
   * Apply an exact anchor permutation locally: reorder selection, then rebuild
   * the catalog path preview. Never introduces interpolated interiors.
   */
  function applyExactAnchorPermutationLocally(orderedRows) {
    var session = activeTrajectorySession();
    if (session) {
      session.setVisitOrderPath("exact", orderedRows);
      resetManualInterpolationArmed();
      syncManualAnchorsPreview({ skipVolumeSync: true });
      syncManualVolumeSliderPreview({ fromSession: true });
      finishAnchorPathOrderRequest("exact");
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      syncGenerateVolumesButtonVisibility();
      updateGenerateVolumesButtonLabel();
      scheduleManualParticleSetPickerRefresh();
      return;
    }
    reorderManualSelectionFromAnchorRows(orderedRows);
    if (orderedRows && orderedRows.length >= 2) {
      anchorIndicesActive = orderedRows.map(Number).filter(function(row) {
        return isFinite(row);
      });
    }
    resetManualInterpolationArmed();
    syncManualAnchorsPreview({ skipVolumeSync: true });
    if (trajectoryVolumeDisplayReorderPending) {
      finishAnchorPathOrderVolumePreserveIfPending();
    }
    finishAnchorPathOrderRequest("exact");
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    syncGenerateVolumesButtonVisibility();
    updateGenerateVolumesButtonLabel();
  }

  function fetchExactAnchorPermutation() {
    var waypointRows = visitOrderAnchorPlotRows();
    if (waypointRows.length < 2) {
      finishAnchorPathOrderVolumePreserveIfPending();
      cancelAnchorPathOrderRequest();
      return;
    }
    // Keep live anchors aligned with the full catalog + Other set before Exact.
    anchorIndicesActive = waypointRows.slice();
    var myId = ++coordsRequestId;
    beginTrajectoryCoordsFetch();
    setTrajStatus("Computing exact anchor path order…", false);
    fetch(pageCfg.urls.apiTrajectoryCoords, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(Object.assign({
        anchor_indices: waypointRows.slice(),
        mode: "direct",
        n_points: 0,
        max_neighbors: currentMaxNeighbors(),
        avg_neighbors: currentAvgNeighbors(),
        x: sx.value,
        y: sy.value
      }, trajColorPayloadFields(), { anchor_path_order: "exact" }))
    })
      .then(jsonReply)
      .then(function(res) {
        if (myId !== coordsRequestId) {
          // Superseded: drop this request's path-order busy state if still ours.
          if (pendingAnchorPathOrder === "exact") cancelAnchorPathOrderRequest();
          return;
        }
        if (!res.ok || !res.j) {
          trajectoryVolumeDisplayReorderPending = false;
          anchorPathOrderVolumeSnapshot = null;
          cancelAnchorPathOrderRequest();
          setTrajFailure((res.j && res.j.error) || "Could not compute exact path order.");
          return;
        }
        var ordered = (res.j.anchor_indices && res.j.anchor_indices.length >= 2)
          ? res.j.anchor_indices
          : null;
        if (!ordered) {
          cancelAnchorPathOrderRequest();
          setTrajStatus("Exact path order returned no anchors.", false);
          return;
        }
        if (res.j.anchor_path_order === "heuristic") {
          // Too many waypoints to order exactly: apply Inexact as its radio button
          // does on this path (in the page, from the markers' positions).
          applyManualAnchorPathOrderPreview("heuristic");
          finishAnchorPathOrderRequest("heuristic");
          showExactOrderNotice(ordered.length);
          return;
        }
        applyExactAnchorPermutationLocally(ordered);
        setTrajStatus("Exact shortest path order applied.", false);
      })
      .catch(function(err) {
        if (myId !== coordsRequestId) {
          if (pendingAnchorPathOrder === "exact") cancelAnchorPathOrderRequest();
          return;
        }
        console.error(err);
        trajectoryVolumeDisplayReorderPending = false;
        anchorPathOrderVolumeSnapshot = null;
        cancelAnchorPathOrderRequest();
        setTrajStatus("Exact path order request failed.", false);
      })
      .finally(function() {
        endTrajectoryCoordsFetch();
      });
  }

  // The message of the last graph traversal, when it failed: while the error line
  // shows it, a change of the neighbour counts runs the traversal again on the
  // waypoints as shown (a press of its button would put them back in their Original
  // order). Not kept armed: armed, Decode would count the path as being interpolated.
  // The message and the retry go together: a later message ends the retry, and what
  // ends the retry (an add that succeeds; resetManualInterpolationArmed, on Reset or
  // another selection) takes the message off.
  var graphTraversalFailedOn = null;

  function graphTraversalFailureShown() {
    var el = document.getElementById("traj-error-status");
    return !!(graphTraversalFailedOn && el && !el.hidden
      && el.textContent === graphTraversalFailedOn);
  }

  function forgetFailedGraphTraversal() {
    if (graphTraversalFailureShown()) {
      var el = document.getElementById("traj-error-status");
      el.textContent = "";
      el.hidden = true;
    }
    graphTraversalFailedOn = null;
  }

  function retryFailedGraphTraversal() {
    var rows = anchorIndicesActive || [];
    // On the waypoints as they are now (reversed, a particle set taken off): a press
    // would undo the Reverse. Nothing to run it on: the failure is taken off.
    if (!graphTraversalFailureShown() || !isManualTraversalMode() || rows.length < 2
        || currentAnchorPathOrderRequest() !== "preserve") {
      forgetFailedGraphTraversal();
      return false;
    }
    // Kept while it runs: failing again replaces it, its reply drops it, and other
    // axes chosen meanwhile give it back with the path, the failure still shown.
    setManualInterpolationMode("graph", { keepOrder: true });
    return true;
  }

  function resetManualInterpolationArmed() {
    forgetFailedGraphTraversal();
    var path = activeTrajectoryPath();
    if (path && path.kind === "waypoint" && typeof path.disarmInterpolation === "function") {
      path.disarmInterpolation();
      lastLatentTrajectoryPointCount = 0;
      return;
    }
    manualVolumeSnapActive = false;
    graphTraversalActive = false;
    manualParticleSnapPathActive = false;
    manualInterpTrajectoryCount = 0;
    lastLatentTrajectoryPointCount = 0;
    // Drop leftover interpolated path geometry so the next selection-driven
    // preview rebuild is not mistaken for an active interior sample path.
    trajPlotRows = null;
    anchorTrajXY = null;
  }

  function syncManualAnchorsPreview(opts) {
    opts = opts || {};
    var directTrace = directTraceTraversalMode();
    if (!isManualTraversalMode() && !directTrace) return;
    if (directTrace
        && editableTrajXY && trajPlotRows
        && editableTrajXY.length === trajPlotRows.length) {
      rememberPlotRowXYList(trajPlotRows, editableTrajXY);
    }
    // When visit order resets to Original (e.g. after adding points), rewrite
    // PC1 / PC2 / kmeans subsets into native index order while leaving Other
    // slots where they are.
    if (!opts.skipOriginalIndexReorder
        && pendingOriginalCatalogIndexReorder
        && isManualTraversalMode()
        && currentAnchorPathOrderRequest() === "preserve") {
      pendingOriginalCatalogIndexReorder = false;
      var originalRows = reorderManualPathToOriginalCatalogIndexOrder();
      if (originalRows && originalRows.length >= 2) {
        var pathForOriginal = activeTrajectoryPath();
        if (pathForOriginal && typeof pathForOriginal.setAnchorsFromOrderedRows === "function") {
          pathForOriginal.setAnchorsFromOrderedRows(originalRows);
        } else {
          anchorIndicesActive = originalRows.slice();
          trajPlotRows = null;
          var xyOriginal = manualPathXYForOrderedAnchorRows(originalRows);
          if (xyOriginal && xyOriginal.length === originalRows.length) {
            anchorTrajXY = xyOriginal;
          }
        }
      }
    }
    // Preserve an armed interp/snap path. Do not treat leftover geometry from a
    // prior interp as a reason to skip rebuilding from the current selection.
    var preserveArmedPath = isManualTraversalMode() && (
      manualInterpolationArmed()
      || (manualSnappedDecodePathActive())
    );
    if (preserveArmedPath) {
      refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
      scheduleManualParticleSetPickerRefresh();
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      if (manualSnappedDecodePathActive()) {
        preserveManualSnappedDecodeVolumeCatalog();
        syncGenerateVolumesButtonVisibility();
      } else if (deferManualWaypointVolumeRerender()) {
        ensureManualVolumeViewerOrRenderOption();
      }
      return;
    }
    var rebuilt = null;
    var session = activeTrajectorySession();
    if (session) {
      var rebuildOpts = { force: true };
      if (opts.preferActiveOrder === false) rebuildOpts.preferActiveOrder = false;
      if (opts.skipVolumeSync) {
        rebuilt = session.dispatch(
          CryoTrajectoryPathMutations.rebuildFromSelection(rebuildOpts),
          { silent: true }
        );
      } else {
        rebuilt = session.rebuildFromSelection(rebuildOpts);
      }
    }
    var path = !rebuilt ? activeTrajectoryPath() : null;
    if (!rebuilt && path && typeof path.rebuildFromSelection === "function") {
      var pathRebuildOpts = { force: true };
      if (opts.preferActiveOrder === false) pathRebuildOpts.preferActiveOrder = false;
      rebuilt = path.rebuildFromSelection(pathRebuildOpts);
    }
    var rows = (rebuilt && rebuilt.rows) ? rebuilt.rows : [];
    if (rows.length < 2) {
      if (isManualTraversalMode()
          && manualSnappedDecodePathActive()) {
        preserveManualSnappedDecodeVolumeCatalog();
        redrawTrajectoryOverlay();
        scheduleTrajGlyphOverlaySync();
        syncGenerateVolumesButtonVisibility();
        return;
      }
      if (!rebuilt || !rebuilt.cleared) {
        anchorIndicesActive = null;
        anchorTrajXY = null;
        editableTrajXY = null;
        manualTrajectoryVolumeIds = [];
        trajPlotRows = null;
        manualInterpTrajectoryCount = 0;
        anchorKmeansVolumeIds = [];
      }
      syncAnchorIndicesUI();
      syncTraversalAltButtons();
      syncTraversalSettingsText();
      updateGenerateVolumesButtonLabel();
      if (directTrace) {
        setTrajectoryModesLockedForAnchors(false);
        setNPointsDisabled("path", false);
        syncManualVolumeViewerForWaypointSelection();
        if (startXY && endXY) {
          redrawTrajectoryOverlay();
          fetchTrajectoryCoords();
        } else if (setupDirectModePc1Endpoints()) {
          redrawTrajectoryOverlay();
          fetchTrajectoryCoords();
        } else {
          removeOverlayTraces();
        }
        return;
      }
      syncManualVolumeViewerForWaypointSelection();
      removeOverlayTraces();
      clearTrajectoryZPanel();
      return;
    }
    if (directTrace) {
      anchorKmeansVolumeIds = manualSelectedVolIds.slice();
      setTrajectoryModesLockedForAnchors(true);
      if (rows.length >= 2) {
        installWaypointAnchorPathXY(rows);
      }
    }
    syncAnchorIndicesUI();
    syncTraversalAltButtons();
    syncTraversalSettingsText();
    updateGenerateVolumesButtonLabel();
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    if (directTrace) {
      // Particle-set selection: keep local catalog/marker XY (choose-waypoints
      // parity). fetchTrajectoryCoords densifies between anchors and places
      // non-selection particles on the path.
      if (!opts.skipVolumeSync && !trajectoryVolumeDisplayReorderPending) {
        if (directTraceMixedWaypointPathActive()) {
          expandManualVolumeDisplayAfterWaypointAppend();
        } else if (manualPathEndpointsDisplacedFromDefaults()) {
          syncManualVolumeSliderPreview({ fromSession: true });
        } else {
          syncManualVolumeViewerForWaypointSelection();
        }
      }
      refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
      scheduleManualParticleSetPickerRefresh();
      refreshTrajectoryZPanel();
      return;
    }
    refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
    scheduleManualParticleSetPickerRefresh();
    if (!opts.skipVolumeSync && !trajectoryVolumeDisplayReorderPending) {
      if (manualPathEndpointsDisplacedFromDefaults()) {
        syncManualVolumeSliderPreview({ fromSession: true });
      } else {
        syncManualVolumeViewerForWaypointSelection();
      }
    }
    // Choose-waypoints preview builds geometry locally — still expose latent z.
    refreshTrajectoryZPanel();
  }

  function syncManualSelectionToAnchors(opts) {
    opts = opts || {};
    if (!isManualTraversalMode()) return;
    if (!opts.forceInterp && !manualInterpolationArmed()) {
      syncManualAnchorsPreview();
      return;
    }
    if (!opts.preserveOrder && currentAnchorPathOrderRequest() === "heuristic") {
      reorderManualPathPointsForDirectPath();
    }
    var session = activeTrajectorySession();
    if (session) {
      session.rebuildFromSelection({ force: true });
    }
    // Prefer path-backed selection so catalog marker.xy (true PC coords) stays
    // aligned with plot rows — including custom scatter waypoints.
    var selection = null;
    var path = activeTrajectoryPath();
    if (path && typeof path.anchorRowsFromSelection === "function") {
      selection = path.anchorRowsFromSelection({ includeCustom: true });
    }
    var rows = (selection && selection.rows && selection.rows.length)
      ? selection.rows.slice()
      : (manualAnchorPlotRowsFromSelection());
    var waypointXY = (selection && selection.xy && selection.xy.length === rows.length)
      ? selection.xy.map(function(p) { return [Number(p[0]), Number(p[1])]; })
      : null;
    if (!waypointXY && anchorTrajXY && anchorTrajXY.length === rows.length) {
      waypointXY = anchorTrajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    }
    if (rows.length < 2) {
      if (manualSnappedDecodePathActive()) {
        preserveManualSnappedDecodeVolumeCatalog();
        syncGenerateVolumesButtonVisibility();
        cancelAnchorPathOrderRequest();
        return;
      }
      // Do not wipe an existing preview path when densify cannot resolve ≥2 rows
      // (e.g. markers not ready yet). Arming the interp button must not clear geometry.
      if (opts.forceInterp || manualInterpolationArmed()) {
        setTrajStatus(
          "Need at least two particle waypoints with plot coordinates to add points.",
          false
        );
        cancelAnchorPathOrderRequest();
        syncTraversalAltButtons();
        return;
      }
      anchorIndicesActive = null;
      anchorTrajXY = null;
      editableTrajXY = null;
      manualTrajectoryVolumeIds = [];
      syncAnchorIndicesUI();
      syncManualVolumeDisplay();
      cancelAnchorPathOrderRequest();
      return;
    }
    // When the request below fails (a graph traversal that cannot join the
    // waypoints, say), the path is the waypoints of the selection as it is then:
    // the Other set can change while the request runs. ``failure``: the message
    // shown next.
    function givePathBack(failure) {
      // Nothing was added, so nothing stays armed: armed, the line's points would
      // be drawn again, and Decode would count the path as being interpolated.
      manualVolumeSnapActive = false;
      manualParticleSnapPathActive = false;
      graphTraversalActive = false;
      syncTraversalAltButtons();
      if (session) session.rebuildFromSelection({ force: true });
      // Fewer than two waypoints left meanwhile: no path, and the slider keeps none
      // of their slots.
      if (manualAnchorPlotRowsFromSelection().length < 2) syncManualVolumeSliderPreview();
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      updateGenerateVolumesButtonLabel();
      refreshTrajectoryZPanel();
      // With more neighbours a traversal may join them: while its failure is shown,
      // changing the counts tries again.
      graphTraversalFailedOn = traversalMode === "graph" && failure
        ? String(failure).trim() : null;
    }
    // A reply overtaken by other axes, or one for waypoints that changed since, is
    // not used: nothing was added. Unless a later add owns the path, it is given back
    // as the selection has it, on the axes as they are now. This add did not fail: the
    // neighbour counts retry what they retried before it (a failure still shown).
    function giveOvertakenPathBack() {
      if (flightGen !== manualCoordsFlightGen || !isManualTraversalMode()) return;
      givePathBack();
      graphTraversalFailedOn = failedBefore;
    }
    anchorIndicesActive = rows.slice();
    editableTrajXY = null;
    manualTrajectoryVolumeIds = [];
    var traversalMode = currentAnchorTraversalMode();
    var wantParticleSnap = !!(
      opts.snapVolume
      || manualParticleSnapPathActive
    );
    var wantDirectLine = !!(
      opts.directLine
      || (manualVolumeSnapActive && !wantParticleSnap && traversalMode === "direct")
    );
    // Direct-line densify: expand along the *current* waypoint polyline so PC /
    // catalog paths keep their displayed geometry. Do not clear first.
    if (wantDirectLine && waypointXY && waypointXY.length >= 2) {
      var nInterpDirect = readManualSnapNPoints();
      var linearXY = buildLinearInterpolatedPathXY(waypointXY, nInterpDirect);
      if (linearXY && linearXY.length >= 2) {
        applyManualInterpolatedScatterPath(null, linearXY);
      } else {
        anchorTrajXY = waypointXY;
      }
    } else {
      anchorTrajXY = null;
    }
    manualInterpScatterTrajectorySyncGen++;
    if (manualInterpScatterVisualSyncRaf) {
      cancelAnimationFrame(manualInterpScatterVisualSyncRaf);
      manualInterpScatterVisualSyncRaf = 0;
    }
    syncAnchorIndicesUI();
    var failedBefore = graphTraversalFailedOn;
    var flightGen = ++manualCoordsFlightGen;
    manualCoordsInFlight = true;
    syncTrajectoryUiBusy();
    var myId = ++coordsRequestId;
    var coordsBody = {
      anchor_indices: anchorIndicesActive,
      mode: traversalMode,
      max_neighbors: currentMaxNeighbors(),
      avg_neighbors: currentAvgNeighbors(),
      x: sx.value,
      y: sy.value
    };
    if (wantParticleSnap) {
      coordsBody.n_points = readManualSnapNPoints();
      coordsBody.snap_to_nearest_particles = true;
    } else if (wantDirectLine) {
      // Continuous latent interpolation between anchors; display XY is owned by
      // the client linear path above so PC trajectories are not relocated.
      coordsBody.n_points = readManualSnapNPoints();
    } else {
      coordsBody.n_points = requestedAnchorNPoints(traversalMode);
      Object.assign(coordsBody, manualTrajectorySnapFields());
    }
    fetch(pageCfg.urls.apiTrajectoryCoords, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(Object.assign(
        coordsBody,
        trajColorPayloadFields(),
        trajAnchorPathOrderFields()
      ))
    })
      .then(jsonReply)
      .then(function(res) {
        if (myId !== coordsRequestId) {
          giveOvertakenPathBack();
          return;
        }
        if (!res.ok) {
          trajectoryVolumeDisplayReorderPending = false;
          anchorPathOrderVolumeSnapshot = null;
          pendingDecodedVolumeRemap = null;
          cancelAnchorPathOrderRequest();
          var failure = res.j.error || "Could not build manual trajectory.";
          givePathBack(failure);
          setTrajFailure(failure);
          return;
        }
        if (!isManualTraversalMode()) return;
        // Waypoints changed while it ran (a particle set taken off): its path joins the
        // ones that were there.
        var byRow = function(a, b) { return a - b; };
        if (manualAnchorPlotRowsFromSelection().sort(byRow).join()
            !== rows.slice().sort(byRow).join()) {
          giveOvertakenPathBack();
          return;
        }
        // Points added: no failure is left for the neighbour counts to retry.
        forgetFailedGraphTraversal();
        onTrajectoryIndicesLoaded(res.j, {
          preserveDirectLineXY: wantDirectLine
        });
        syncManualVolumeScatterHighlight();
        if (manualInterpolatedCatalogActive()) {
          setManualInterpolatedTrajectoryStatus();
        } else if (!trajectoryChimeraxJobInFlight()) {
          setTrajStatus("Manual selection ready.", false);
        }
      })
      .catch(function(err) {
        if (myId !== coordsRequestId) {
          giveOvertakenPathBack();
          return;
        }
        console.error("[cryodrgn] trajectory path request failed", err);
        trajectoryVolumeDisplayReorderPending = false;
        anchorPathOrderVolumeSnapshot = null;
        pendingDecodedVolumeRemap = null;
        cancelAnchorPathOrderRequest();
        var failure = "Manual trajectory request failed.";
        givePathBack(failure);
        setTrajStatus(failure, false);
      })
      .finally(function() {
        // Clear busy even if a non-manual coords fetch bumped coordsRequestId.
        if (flightGen === manualCoordsFlightGen) {
          manualCoordsInFlight = false;
          syncTrajectoryUiBusy();
          syncTrajReverseButton();
        }
      });
  }

  function analyzeMarkersQuery() {
    var x = (sx && sx.value) ? String(sx.value) : "";
    var y = (sy && sy.value) ? String(sy.value) : "";
    var q = [];
    if (x) q.push("x=" + encodeURIComponent(x));
    if (y) q.push("y=" + encodeURIComponent(y));
    return q.length ? ("?" + q.join("&")) : "";
  }

  function applyAnalyzeMarkersPayload(markers) {
    manualMarkersByVolId = {};
    (markers || []).forEach(function(m) { manualMarkersByVolId[m.vol_id] = m; });
    buildManualMarkersByPlotRow();
  }

  function refreshAnalyzeMarkersForCurrentAxes() {
    return fetch(pageCfg.urls.apiVolumeViewerAnalyzeMarkers + analyzeMarkersQuery())
      .then(function(r) { return r.json(); })
      .then(function(j) {
        applyAnalyzeMarkersPayload((j && j.markers) ? j.markers : []);
        return true;
      })
      .catch(function(err) { console.error("[cryodrgn] analyze volume markers request failed", err); return false; });
  }

  /* What the catalog says about ``analyze.N/pc1``: see ``analyze_pc1_volume_status``. */
  var manualCatalogPc1Status = null;
  var pc1DefaultFallbackChecked = false;

  /**
   * The page opens on the PC1 traversal from ``analyze.N/pc1/z_values.txt``.
   * Missing ``vol_*.mrc`` files do not replace that path: those points are a
   * normal Decode and Render. Only a run with no PC1 traversal at all falls
   * back to the long-axis path of the direct-trace tab.
   * Checked on the first catalog load only. Returns true when it switched modes.
   */
  function openOnScatterDefaultWithoutPc1Volumes() {
    if (pc1DefaultFallbackChecked) return false;
    pc1DefaultFallbackChecked = true;
    if (!isManualTraversalMode() || manualSelectedVolIds.length >= 2) return false;
    if (pc1VolumeEntries(manualCatalog).length >= 2) return false;
    showPc1NoTraversalNote(manualCatalogPc1Status);
    setMode("direct");
    return true;
  }

  function showPc1NoTraversalNote(status) {
    var note = document.getElementById("traj-default-fallback-note");
    var text = document.getElementById("traj-default-fallback-text");
    var cmd = document.getElementById("traj-default-fallback-cmd");
    if (!note || !text) return;
    var dir = (status && status.dir) || "analyze/pc1";
    var instead = " Showing a path along the long axis of the plot instead.";
    text.textContent = "This run has no PC1 traversal in " + dir
      + ", so there is no default trajectory along PC1." + instead
      + " Running cryodrgn analyze on this epoch creates the traversal.";
    if (cmd) {
      cmd.textContent = "";
      cmd.hidden = true;
    }
    note.setAttribute("data-note", "no-traversal");
    note.hidden = false;
  }

  function loadManualVolumeCatalog() {
    if (manualCatalogLoaded || manualCatalogLoading) return;
    manualCatalogLoading = true;
    setAnalyzeVolumeLoadStatus(true);
    fetch(pageCfg.urls.apiVolumeViewerAnalyzeVolumes + "?include_markers=0")
      .then(function(r) { return r.json(); })
      .then(function(j) {
        manualCatalog = (j && j.catalog) ? j.catalog.slice() : [];
        manualCatalogPc1Status = (j && j.pc1_volumes) || null;
        manualCatalogById = {};
        manualCatalog.forEach(function(e) { manualCatalogById[e.id] = e; });
        buildManualPickerRows();
        applyDefaultManualPc1Selection(false);
        return fetch(pageCfg.urls.apiVolumeViewerAnalyzeMarkers + analyzeMarkersQuery());
      })
      .then(function(r) { return r.json(); })
      .then(function(j) {
        applyAnalyzeMarkersPayload((j && j.markers) ? j.markers : []);
        manualCatalogLoaded = true;
        manualCatalogLoading = false;
        setAnalyzeVolumeLoadStatus(false);
        maybeMarkTrajDecodeRenderChromeReady();
        if (directModeSetupPending) {
          finishDirectModeSetupAfterCatalog();
        } else if (isScatterDirectOrNearestMode() && scatterTrajectoryPathReady() && directEndpointPathConfigured()) {
          syncDirectTraceDeferredVolumeChrome();
          updateGenerateVolumesButtonLabel();
        } else if (!openOnScatterDefaultWithoutPc1Volumes()) {
          scheduleManualBootstrap();
          updateGenerateVolumesButtonLabel();
        }
      })
      .catch(function(err) {
        console.error("[cryodrgn] analyze volume catalog request failed", err);
        manualCatalogLoaded = false;
        manualCatalogLoading = false;
        setAnalyzeVolumeLoadStatus(false);
        setTrajStatus("Could not load analyze volumes for manual selection.", false);
      });
  }

  function currentAnchorTraversalMode() {
    if (isManualTraversalMode() && graphTraversalActive) return "graph";
    return "direct";
  }

  function syncTraversalAltButtons() {
    var manual = isManualTraversalMode();
    var allowDirect = directTraversalAllowedForAxes(sx.value, sy.value);
    // Non-PC*/z* axes: snap-to-nearest is mandatory; lock both interp radios.
    if (!manual && !hasAnchorIndices() && !allowDirect && trajectoryMode === "direct") {
      trajectoryMode = "nearest";
    }
    var interpMode = (!allowDirect || isSnapToNearestActive()) ? "nearest" : "direct";
    var interpLocked = manual || hasAnchorIndices() || !allowDirect;
    trajScatterInterpFieldset.hidden = manual;
    trajScatterInterpNearestRadio.checked = interpMode === "nearest";
    trajScatterInterpNearestRadio.disabled = interpLocked;
    trajScatterInterpDirectRadio.checked = interpMode === "direct";
    trajScatterInterpDirectRadio.disabled = interpLocked || !allowDirect;
    trajManualInterpStack.hidden = !manual;
    btnTrajManualVolume.classList.toggle("cryo-traj-alt-mode-btn--active", manualVolumeSnapActive);
    btnTrajManualVolume.setAttribute("aria-pressed", manualVolumeSnapActive ? "true" : "false");
    btnTrajManualGraph.classList.toggle("cryo-traj-alt-mode-btn--active", graphTraversalActive);
    btnTrajManualGraph.setAttribute("aria-pressed", graphTraversalActive ? "true" : "false");
    syncManualInterpAddPointsEnabled();
  }

  function setScatterInterpolationMode(mode) {
    if (isManualTraversalMode() || hasAnchorIndices()) return;
    mode = mode === "nearest" ? "nearest" : "direct";
    if (mode === "direct" && !directTraversalAllowedForAxes(sx.value, sy.value)) {
      mode = "nearest";
    }
    if (trajectoryMode === mode) {
      syncTraversalAltButtons();
      return;
    }
    var pathPreserved = false;
    if (mode === "nearest") {
      trajectoryMode = "nearest";
      // Snap in the neighbourhood of the *present* direct-trace polyline.
      // Clearing editableTrajXY would fall back to a stale linear start→end path.
      var presentPath = currentTrajectoryPathXY(
        Math.max(
          currentNPoints(),
          (editableTrajXY && editableTrajXY.length) || 0
        )
      );
      if (presentPath && presentPath.length >= 2) {
        editableTrajXY = presentPath;
        startXY = presentPath[0].slice();
        endXY = presentPath[presentPath.length - 1].slice();
        pathPreserved = true;
      }
      // Snapshot the pre-snap polyline. Reconcile invalidates only samples that
      // actually move; already-on-particle ticks keep decoded status.
      armNearestSnapVolumeReconcile(editableTrajXY);
      if (editableTrajXY && editableTrajXY.length >= 2) {
        stampTrajectoryVolumeGeometryOntoPath(editableTrajXY);
      }
    } else {
      trajectoryMode = "direct";
      // Keep the live polyline (including nearest-snapped particle samples).
      // resetDirectTraversalFromCurrentEndpoints() rebuilds a linear start→end
      // chord and would move interiors off particles, clearing rendered volumes
      // that still map to those samples.
      var presentDirectPath = currentTrajectoryPathXY(
        Math.max(
          currentNPoints(),
          (editableTrajXY && editableTrajXY.length) || 0
        )
      );
      if (presentDirectPath && presentDirectPath.length >= 2) {
        editableTrajXY = presentDirectPath;
        startXY = presentDirectPath[0].slice();
        endXY = presentDirectPath[presentDirectPath.length - 1].slice();
        pathPreserved = true;
        var rebuildN = currentNPoints();
        rebuildN = directTraceUi.rebuildPointCountForDirectMode({
          editableTrajXY: editableTrajXY,
          controlNPoints: currentNPoints()
        });
        if (rebuildN !== currentNPoints()) {
          nPointsEl.value = String(rebuildN);
          syncPointsSelectorRange();
        }
        stampTrajectoryVolumeGeometryOntoPath(editableTrajXY);
      } else if (!resetDirectTraversalFromCurrentEndpoints()) {
        /* No prior path — leave endpoints unset until coords load. */
      }
      clearNearestSnapVolumeReconcile();
    }
    syncTraversalAltButtons();
    syncTraversalSettingsText();
    var volumesLive = (hasGeneratedTrajectoryVolumes())
      || (trajectoryHasDisplayableVolumes())
      || (hasNonStaleDecodedTrajectoryVolumes());
    // nearest↔direct with a preserved polyline must not forceExpand / reseat
    // Session→slider (that wiped rendered interiors). Soft-sync labels only.
    if (pathPreserved && volumesLive) {
      rehydrateTrajectoryVolumeDisplayFromSession({ forceSync: true });
      syncManualVolumeSliderTickLabels();
      updateGenerateVolumesButtonLabel();
      syncGenerateVolumesButtonVisibility();
      updateGenerateVolumesButtonLabel();
      syncDirectModeVolumePendingOverlay();
    } else {
      syncDirectTraceVolumeChromeAfterPathMutation({ forceExpand: true });
    }
    if (startXY && endXY) {
      redrawTrajectoryOverlay();
      fetchTrajectoryCoords({
        preserveGeneratedVolumes: volumesLive,
        // Keep client polyline when entering direct-trace so rounding cannot
        // reseat rendered volumes. Nearest must still apply snapped traj_xy.
        preserveDirectTracePathXY: !!(pathPreserved && volumesLive && mode === "direct")
      });
    }
  }

  function setManualInterpolationMode(mode, opts) {
    if (!isManualTraversalMode()) return;
    if (trajectoryAddPointsBusy()) return;
    if (!(opts && opts.keepOrder)) resetAnchorPathOrderToDefault();
    var path = activeTrajectoryPath();
    if (path && path.kind === "waypoint" && typeof path.armInterpolation === "function") {
      path.armInterpolation(mode);
    } else {
      manualVolumeSnapActive = mode === "volume";
      graphTraversalActive = mode !== "volume";
      // Direct-line densify must not enable particle-midpoint snap.
      manualParticleSnapPathActive = false;
      editableTrajXY = null;
    }
    syncTraversalAltButtons();
    syncTraversalSettingsText();
    updateGenerateVolumesButtonLabel();
    if (hasAnchorIndices() || manualSelectedVolIds.length >= 2) {
      syncManualSelectionToAnchors({
        forceInterp: true,
        // Linear densify along the current path — not particle snap.
        snapVolume: false,
        directLine: mode === "volume"
      });
    }
  }

  function currentAnchorPathOrderRequest() {
    return pendingAnchorPathOrder || anchorPathOrderActive || "preserve";
  }

  function trajAnchorPathOrderFields() {
    // The request that applies a new visit order sends that mode (pending is
    // set before it). Later decode and path requests already hold the ordered
    // list; sending the mode again makes the server order the anchors twice.
    return { anchor_path_order: pendingAnchorPathOrder || "preserve" };
  }

  function resetAnchorPathOrderToDefault() {
    anchorPathOrderActive = "preserve";
    pendingAnchorPathOrder = null;
    clearExactOrderNotice();
    forgetRetypedListNotice();
    syncAnchorPathOrderUI();
    // Selection / deselection always returns to Original visit order and must
    // immediately apply native PC1 / PC2 / kmeans index order (do not wait for
    // a later sync — many deselection paths return early).
    pendingOriginalCatalogIndexReorder = false;
    applyOriginalCatalogIndexPathOrderNow();
  }

  function syncAnchorPathOrderUI() {
    trajAnchorPathOrderControls.hidden = false;
    trajAnchorPathOrderControls.classList.remove("is-disabled");
    var order = currentAnchorPathOrderRequest();
    var busy = !!pendingAnchorPathOrder;
    trajAnchorPathPreserveRadio.checked = order === "preserve";
    trajAnchorPathPreserveRadio.disabled = busy;
    trajAnchorPathHeuristicRadio.checked = order === "heuristic";
    trajAnchorPathHeuristicRadio.disabled = busy;
    trajAnchorPathExactRadio.checked = order === "exact";
    trajAnchorPathExactRadio.disabled = busy;
    syncTrajectoryControlsBusy();
  }

  function finishAnchorPathOrderRequest(order) {
    if (order) anchorPathOrderActive = order;
    pendingAnchorPathOrder = null;
    clearExactOrderNotice();
    syncAnchorPathOrderUI();
    syncTrajReverseButton();
  }

  function cancelAnchorPathOrderRequest() {
    pendingAnchorPathOrder = null;
    anchorPathOrderVolumeRestoreSnap = null;
    trajectoryVolumeDisplayReorderPending = false;
    anchorPathOrderVolumeSnapshot = null;
    syncAnchorPathOrderUI();
    syncTrajReverseButton();
  }

  function onAnchorPathOrderResponse(res) {
    // A preserve echo on a later decode or path reply must not clear the
    // Inexact or Exact choice. Only the request that applied an order is pending.
    if (!pendingAnchorPathOrder) {
      syncTrajReverseButton();
      return;
    }
    var asked = pendingAnchorPathOrder;
    var order = (res && (res.anchor_path_order === "preserve"
        || res.anchor_path_order === "exact"
        || res.anchor_path_order === "heuristic"))
      ? res.anchor_path_order
      : pendingAnchorPathOrder;
    finishAnchorPathOrderRequest(order);
    if (asked === "exact" && order === "heuristic") {
      var nWaypoints = (res.anchor_indices || []).length;
      // Said once this reply has been handled: its "ready" message would clear it.
      Promise.resolve().then(function() { showExactOrderNotice(nWaypoints); });
      return;
    }
    var statusEl = document.getElementById("traj-status");
    var curStatus = statusEl ? String(statusEl.textContent || "") : "";
    if (curStatus.indexOf("Computing exact anchor path order") === 0
        || curStatus.indexOf("Computing anchor path order") === 0) {
      if (order === "exact") setTrajStatus("Exact shortest path order applied.", false);
      else if (order === "heuristic") setTrajStatus("Inexact order applied.", false);
      else if (order === "preserve") setTrajStatus("Original order applied.", false);
      else setTrajStatus("", false);
    }
  }

  // The server orders a limited number of anchors exactly (trajectory.py,
  // EXACT_PATH_ORDER_MAX_ANCHORS); for more it applies the Inexact order.
  function exactOrderNotGivenMessage(nWaypoints) {
    return "Exact order cannot be computed for " + nWaypoints
      + " waypoints (too many): Inexact order applied.";
  }

  // That message while it is on the error line. It answers one Exact request: the
  // next visit order, path change or Reverse takes it away (they may set no status).
  var exactOrderNotice = "";

  function showExactOrderNotice(nWaypoints) {
    exactOrderNotice = exactOrderNotGivenMessage(nWaypoints);
    setTrajStatus(exactOrderNotice, false);
  }

  function clearExactOrderNotice() {
    var el = document.getElementById("traj-error-status");
    if (exactOrderNotice && el && el.textContent === exactOrderNotice) {
      el.textContent = "";
      el.hidden = true;
    }
    exactOrderNotice = "";
  }


  function applyManualAnchorPathOrderPreview(order) {
    var session = activeTrajectorySession();
    var orderedRows = null;
    if (order === "preserve") {
      pendingOriginalCatalogIndexReorder = false;
      orderedRows = applyOriginalCatalogIndexPathOrderNow({ skipChrome: true })
        || reorderManualPathToOriginalCatalogIndexOrder();
    } else if (order === "heuristic") {
      reorderManualPathPointsForDirectPath();
      buildManualPickerRows();
      // Prefer the interleaved tour just written to anchors — do not re-derive
      // catalog-then-custom order from selection helpers.
      if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
        orderedRows = anchorIndicesActive.slice();
      }
    }
    if (session) {
      var rows = orderedRows && orderedRows.length >= 2
        ? orderedRows
        : visitOrderAnchorPlotRows();
      session.setVisitOrderPath(order, rows || []);
    } else if (orderedRows && orderedRows.length >= 2) {
      if (order !== "preserve") reorderManualSelectionFromAnchorRows(orderedRows);
      anchorIndicesActive = orderedRows.slice();
      trajPlotRows = orderedRows.slice();
      var xyPath = trajXYFromPlotRows(orderedRows);
      if (xyPath && xyPath.length === orderedRows.length) {
        anchorTrajXY = xyPath;
      }
    }
    syncManualAnchorsPreview({
      skipVolumeSync: true
    });
    if (session) {
      syncManualVolumeSliderPreview({ fromSession: true });
    } else if (trajectoryVolumeDisplayReorderPending) {
      finishAnchorPathOrderVolumePreserveIfPending();
    }
  }

  function requestExactAnchorPathOrder() {
    if (!anchorPathOrderEnabled()) return;
    if (anchorPathOrderActive === "exact" && !pendingAnchorPathOrder) return;
    beginAnchorPathOrderVolumePreserve();
    pendingAnchorPathOrder = "exact";
    syncAnchorPathOrderUI();
    setTrajStatus("Computing exact anchor path order…", false);
    if (isManualTraversalMode()) {
      if (manualInterpolationArmed()) {
        // Keep interiors; re-run interp after the server reorders anchors.
        syncManualSelectionToAnchors({
          forceInterp: true,
          directLine: manualDirectLineDensifyActive(),
          snapVolume: !!manualParticleSnapPathActive
        });
      } else {
        // Catalog-only path: permute the current waypoints only (like Inexact /
        // Original order). Do not fetch an interpolated latent polyline.
        fetchExactAnchorPermutation();
      }
      return;
    }
    // Particle-set path in direct-trace: Exact permutation then local rebuild
    // restores catalog marker XY (coords fetch would snap to plot particles).
    if (particleSetDrivenDirectPath()) {
      fetchExactAnchorPermutation();
      return;
    }
    // Direct-trace mode with file/typed anchors: coords fetch with n_points=0
    // remains a pure anchor permutation after the server-side short-circuit.
    fetchTrajectoryCoords({ anchorPathOrderChange: true });
  }

  function requestHeuristicAnchorPathOrder() {
    if (!anchorPathOrderEnabled()) return;
    if (anchorPathOrderActive === "heuristic" && !pendingAnchorPathOrder) return;
    beginAnchorPathOrderVolumePreserve();
    pendingAnchorPathOrder = "heuristic";
    syncAnchorPathOrderUI();
    setTrajStatus("Computing anchor path order…", false);
    if (isManualTraversalMode()) {
      if (manualInterpolationArmed()) {
        syncManualSelectionToAnchors({
          forceInterp: true,
          directLine: manualDirectLineDensifyActive(),
          snapVolume: !!manualParticleSnapPathActive
        });
      } else {
        applyManualAnchorPathOrderPreview("heuristic");
        finishAnchorPathOrderRequest("heuristic");
        setTrajStatus("", false);
      }
      return;
    }
    // Particle-set path: local non-crossing tour + rebuildFromSelection keeps
    // catalog marker XY (choose-waypoints parity). Server coords fetch replaces
    // those coordinates with nearest-particle plot positions.
    if (particleSetDrivenDirectPath()) {
      applyManualAnchorPathOrderPreview("heuristic");
      finishAnchorPathOrderRequest("heuristic");
      setTrajStatus("", false);
      return;
    }
    fetchTrajectoryCoords({ anchorPathOrderChange: true });
  }

  function rememberTypedAnchorOrder(rows) {
    var next = (rows || []).map(function(r) { return Number(r); }).filter(function(r) {
      return isFinite(r);
    });
    typedAnchorOrder = next.length >= 2 ? next : null;
  }

  function requestPreserveAnchorPathOrder() {
    if (!anchorPathOrderEnabled()) return;
    // Always re-apply native PC / kmeans index order, even when already on
    // Original order (e.g. after Exact/Inexact or Reverse left a tour).
    beginAnchorPathOrderVolumePreserve();
    pendingAnchorPathOrder = "preserve";
    syncAnchorPathOrderUI();
    // Direct-tab typed anchors: Inexact and Exact replace the active list.
    // The typed list is the original order. Restore it before this request
    // so the server (and the volume remap) see that order, not the tour.
    if (!isManualTraversalMode()
        && typedAnchorOrder && typedAnchorOrder.length >= 2
        && permutationFromListReorder(typedAnchorOrder, anchorIndicesActive || [])) {
      anchorIndicesActive = typedAnchorOrder.slice();
    }
    if (isManualTraversalMode()) {
      if (manualInterpolationArmed()) {
        applyOriginalCatalogIndexPathOrderNow();
        syncManualSelectionToAnchors({
          preserveOrder: true,
          forceInterp: true,
          directLine: manualDirectLineDensifyActive(),
          snapVolume: !!manualParticleSnapPathActive
        });
        finishAnchorPathOrderRequest("preserve");
      } else {
        applyManualAnchorPathOrderPreview("preserve");
        finishAnchorPathOrderRequest("preserve");
      }
      return;
    }
    // Particle-set path in direct-trace: Original order locally (marker XY).
    if (particleSetDrivenDirectPath()) {
      applyManualAnchorPathOrderPreview("preserve");
      finishAnchorPathOrderRequest("preserve");
      return;
    }
    fetchTrajectoryCoords({ anchorPathOrderChange: true });
  }

  function syncTraversalModeLabels() {
    var xlab = axisDisplayName(sx.value);
    var ylab = axisDisplayName(sy.value);
    trajModeDirectLabel.innerHTML =
      "Tracing trajectory path directly<br />in " + xlab + "/" + ylab + " space";
    trajScatterInterpDirectLabel.innerHTML =
      "Use direct interpolation<br />in " + xlab + "/" + ylab + " space";
  }

  function syncTraversalSettingsText() {
    var hasAnchors = hasAnchorIndices();
    var particleSetDirect = particleSetDrivenDirectPath();
    syncTraversalModeLabels();
    syncTraversalAltButtons();
    syncPointsSelectorRange();
    // Choose-waypoints hides Points; particle-set paths in direct-trace match.
    trajPointsRowEl.style.display = (isManualTraversalMode() || particleSetDirect)
      ? "none"
      : "flex";
    if (!hasAnchors || isGraphTraversalActive() || isManualTraversalMode()
        || particleSetDirect) {
      trajPointsLabelEl.textContent = "Points";
      return;
    }
    trajPointsLabelEl.textContent = "Interpolation points between anchors";
  }

  function currentVolumeCount() {
    return resolvedTrajectoryVolumeCount();
  }

  function volumeNavDisplayCount() {
    if (isManualTraversalMode()) {
      if (manualDirectSnapActive() && anchorTrajXY && anchorTrajXY.length >= 2) {
        return anchorTrajXY.length;
      }
      if (manualTrajectoryVolumeIds.length >= 2) {
        return manualTrajectoryVolumeIds.length;
      }
      if (manualSelectedVolIds.length >= 2) {
        return manualSelectedVolIds.length;
      }
    }
    if (directEndpointPathConfigured() && !hasGeneratedTrajectoryVolumes()) {
      return currentVolumeCount();
    }
    if (anchorKmeansVolumeIds.length >= 2) return anchorKmeansVolumeIds.length;
    return currentVolumeCount();
  }

  function updateSaveVolumesButtonLabel() {
    var saveLabel;
    if (waypointPathNotDecodedWhole() || analyzeVolumeCatalogFullyCoversPath()) {
      saveLabel = "Save volumes";
    } else {
      var n = generatedTrajectoryVolumeCount > 0
        ? generatedTrajectoryVolumeCount
        : (trajectoryVolumesToGenerateCount() || currentVolumeCount());
      saveLabel = "Save " + n + " volumes";
    }
    CryoDashboardIcons.setSaveButtonLabel(btnSaveVolumesEl, saveLabel);
  }

  function updateGenerateVolumesButtonLabel() {
    // Called on nearly every decode / render state change: keep the locks current,
    // and apply a scatter double-click that waited out the job.
    syncPointsMenuBusyLock();
    syncBusyActionLocks();
    if (typeof flushQueuedScatterPick === "function") flushQueuedScatterPick();
    var busyDecode = trajectoryDecodeJobInFlight();
    var busyRender = trajectoryChimeraxJobInFlight()
      || !!pendingCombinedRenderAfterDecode;
    // The render of Decode and render is ChimeraX's: named only while it is chosen.
    if (busyDecode && pendingCombinedRenderAfterDecode
        && currentVolumeRenderBackend() === "chimerax") {
      btnGenerateVolumesEl.textContent = "Decoding and\nrendering\u2026";
    } else if (busyDecode) {
      var busyDecodeN = activeVolumeJobTotal("decode");
      btnGenerateVolumesEl.textContent = busyDecodeN === 1
        ? "Decoding\nvolume\u2026"
        : "Decoding\nvolumes\u2026";
    } else if (pendingCombinedRenderAfterDecode
        || trajectoryChimeraxJobInFlight()) {
      var busyRenderN = activeVolumeJobTotal("chimerax");
      btnGenerateVolumesEl.textContent = busyRenderN === 1
        ? "Rendering\nvolume\u2026"
        : "Rendering\nvolumes\u2026";
    } else if (busyRender) {
      var busyRenderN2 = activeVolumeJobTotal("chimerax");
      btnGenerateVolumesEl.textContent = busyRenderN2 === 1
        ? "Rendering\nvolume\u2026"
        : "Rendering\nvolumes\u2026";
    } else {
      var debts = trajectoryDecodeRenderDebts();
      var decodeN = debts ? debts.decode : trajectoryVolumesToGenerateCount();
      if (decodeN == null || !Number.isFinite(decodeN)) decodeN = 0;
      var renderN = debts
        ? debts.render
        : (trajectoryVolumesOutstandingRenderCount());
      if (renderN == null || !Number.isFinite(renderN)) renderN = 0;
      // Label shows outstanding debt. Do not zero decodeN when the action is
      // disabled — that made Reverse appear to change Decode/Render text.
      // Keep render debt visible so VTK/2D with matching decode+render counts
      // still read "Decode and render N volumes" (decode still hydrates the viewer).
      btnGenerateVolumesEl.textContent = buildDecodeRenderVolumesButtonLabel(decodeN, renderN);
    }
    updateSaveVolumesButtonLabel();
    // The buttons that need images follow them here too: Reset, another particle
    // set or the set taken off take the images away without showing new ones.
    syncTrajGifRecordButton();
    syncTrajVolDockButton();
    if (!updateGenerateVolumesButtonLabel._fromVisibilitySync) {
      syncGenerateVolumesButtonVisibility();
    } else {
      btnGenerateVolumesEl.disabled = !decodeRenderVolumesActionEnabled();
    }
  }

  /**
   * Combined Decode/Render control: decode outstanding volumes, then render
   * outstanding ChimeraX images as one action (no intermediate "Render N").
   */
  function requestDecodeAndRenderVolumes() {
    reconcileChimeraxRenderingFlag();
    if (trajectoryVolumeActionBusy()) return;
    if (!decodeRenderVolumesActionEnabled()) return;
    var debts = trajectoryDecodeRenderDebts();
    var decodeN = debts ? debts.decode : trajectoryVolumesToGenerateCount();
    if (decodeN == null || !Number.isFinite(decodeN)) decodeN = 0;
    var renderN = debts
      ? debts.render
      : (trajectoryVolumesOutstandingRenderCount());
    if (renderN == null || !Number.isFinite(renderN)) renderN = 0;
    var canDecode = generateVolumesActionEnabled() && decodeN > 0;
    // Interactive backends only decode; ChimeraX PNG batches stay ChimeraX-mode.
    var wantRender = renderN > 0
      && !(isInteractiveVolumeBackend());

    function startCombinedRender() {
      if (!pendingCombinedRenderAfterDecode) return;
      updateGenerateVolumesButtonLabel();
      // Another viewer chosen meanwhile: the render, ChimeraX's, is dropped.
      if (currentVolumeRenderBackend() !== "chimerax"
          || !(trajectoryVolumesToRenderCount() > 0
          || (trajectoryVolumesOutstandingRenderCount() > 0)
          || pendingCombinedRenderBatchTotal > 0)) {
        clearPendingCombinedRenderAfterDecode();
        updateGenerateVolumesButtonLabel();
        return;
      }
      if (!requestManualWaypointVolumeRerender({ force: true })) {
        clearPendingCombinedRenderAfterDecode();
        updateGenerateVolumesButtonLabel();
        setTrajStatus("Could not start ChimeraX rendering for the selected volumes.", false);
      }
    }

    if (canDecode) {
      if (wantRender) armPendingCombinedRenderAfterDecode(renderN);
      else clearPendingCombinedRenderAfterDecode();
      updateGenerateVolumesButtonLabel();
      var decodePromise = generateTrajectory();
      if (decodePromise && typeof decodePromise.then === "function") {
        decodePromise.then(function(res) {
          if (res && res.ok === false) {
            clearPendingCombinedRenderAfterDecode();
            updateGenerateVolumesButtonLabel();
            return;
          }
          // Primary kick-off is onDecodeComplete; this is a backup if decode
          // resolved without scheduling render (e.g. nothing left to decode).
          setTimeout(function() {
            if (!pendingCombinedRenderAfterDecode) return;
            if (trajectoryChimeraxJobInFlight()) return;
            startCombinedRender();
          }, 0);
        }).catch(function(err) {
          console.error("[cryodrgn] decode and render of trajectory volumes failed", err);
          clearPendingCombinedRenderAfterDecode();
          updateGenerateVolumesButtonLabel();
        });
      } else {
        // Early exit from generateTrajectory (nothing decoded) — still render.
        if (pendingCombinedRenderAfterDecode) startCombinedRender();
        else updateGenerateVolumesButtonLabel();
      }
      return;
    }
    if (wantRender) {
      armPendingCombinedRenderAfterDecode(renderN);
      updateGenerateVolumesButtonLabel();
      if (!requestManualWaypointVolumeRerender({ force: true })) {
        clearPendingCombinedRenderAfterDecode();
        updateGenerateVolumesButtonLabel();
        setTrajStatus("Could not start ChimeraX rendering for the selected volumes.", false);
      }
    }
  }

  function isTrajDecodeRenderChromeReady() {
    return !!trajDecodeRenderChromeReady;
  }

  function maybeMarkTrajDecodeRenderChromeReady() {
    if (trajDecodeRenderChromeReady) return false;
    // Wait for the first blocking scatter paint to finish.
    if (!trajScatterRenderingEverCompleted) return false;
    // Direct-trace / waypoint pages need the analyze catalog before endpoint
    // / PC1 debt counts are meaningful.
    if (!manualCatalogLoaded) return false;
    trajDecodeRenderChromeReady = true;
    reconcileChimeraxRenderingFlag();
    updateGenerateVolumesButtonLabel();
    return true;
  }

  function setGeneratedVolumesState(cacheId, nGenerated, opts) {
    opts = opts || {};
    var nextCacheId = String(cacheId || "");
    var clearingGenerated = !nextCacheId && !!lastTrajectoryVolumeCacheId;
    if (clearingGenerated) {
      // Stash while cache / slot identities are still valid for heap keys.
      stashActiveChimeraxRenderingsToHeap();
    }
    lastTrajectoryVolumeCacheId = nextCacheId;
    generatedTrajectoryVolumeCount = Number.isFinite(nGenerated) ? Math.max(0, nGenerated) : 0;
    // Partial decode after a path move must keep stale flags until Render
    // finishes; clearTrajectoryVolumeInvalidationForPayload handles slots
    // once ChimeraX frames land. Full decode clears decode/render debt only —
    // never detachedAt, or freely moved endpoints lose traj-vol tick labels.
    if (lastTrajectoryVolumeCacheId && !opts.partialDecode) {
      directTraceUi.clearStale();
      directTraceUi.clearDragInvalidated();
      bindDirectTraceInvalidationAliases();
    }
    syncTrajGifRecordButton();
    syncTrajReverseButton();
    if (!lastTrajectoryVolumeCacheId) {
      lastTrajectoryVolumeCacheSlotIndices = null;
      if (volumesDisplayReady() && volumePayload()) {
        updateGenerateVolumesButtonLabel();
        syncTrajVolBackendChrome();
        applyManualAnalyzeVolumeDisplay(
          isManualTraversalMode() ? preferredManualVolumeBackend() : currentVolumeRenderBackend()
        );
        syncDirectModeVolumePendingOverlay();
        return;
      }
      resetVtkNavigationCamera();
      lastVolumePayload = null;
      trajVolColumn.innerHTML = "";
      if (!trajectoryChimeraxJobInFlight()) {
        trajVolDisplay.loadPayload({ volumes: [], images: [] });
        if (trajVolDisplay.expandedBelow) trajVolDisplay.setExpandedBelow(false);
      }
      closeTrajVolPopoutModal();
      syncTrajVolBackendChrome();
    }
    updateGenerateVolumesButtonLabel();

    syncDirectModeVolumePendingOverlay();
  }

  function scheduleTrajectoryOverlayRefresh() {
    function attempt(n) {
      if (!gd.data || !gd.data.length) {
        if (n < 120) requestAnimationFrame(function() { attempt(n + 1); });
        return;
      }
      if (isManualTraversalMode() && manualInterpolatedPathExpansionArmed()) {
        if (!_manualInterpolatedScatterPathReady()) return;
      } else if (!anchorTrajXY || anchorTrajXY.length < 2) {
        return;
      }
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
    }
    attempt(0);
  }

  function redrawTrajectoryOverlay() {
    if (!gd.data || !gd.data.length) return;
    if (!isManualTraversalMode()) {
      ensureWaypointPathXYForOverlay();
    }
    var pathXY = null;
    var expected = (isManualTraversalMode() && manualInterpolatedPathExpansionArmed())
      ? expectedManualInterpolatedPointCount()
      : 0;
    if (manualInterpolatedPathExpansionArmed()) {
      pathXY = activeManualTrajectoryXY();
    } else if (isManualTraversalMode() && manualTrajectoryHasInteriorSamples()) {
      pathXY = activeManualTrajectoryXY();
    }
    if ((!pathXY || pathXY.length < 2)) {
      var pathClassXY = activeTrajectoryPathXY();
      if (pathClassXY && (!expected || pathClassXY.length >= expected)) pathXY = pathClassXY;
    }
    if ((!pathXY || pathXY.length < 2) && anchorTrajXY && anchorTrajXY.length >= 2) {
      if (!expected || anchorTrajXY.length >= expected) pathXY = anchorTrajXY;
    }
    if (pathXY && pathXY.length >= 2 && (anchorIndicesActive || isManualTraversalMode())) {
      drawAnchorPolyline(pathXY);
      return;
    }
    if (isManualTraversalMode()) {
      removeOverlayTraces();
      return;
    }
    var editablePathXY = activeTrajectoryPathXY();
    if (!hasAnchorIndices() && editablePathXY && editablePathXY.length >= 2) {
      drawEditableTrajectory(editablePathXY);
      return;
    }
    if (!hasAnchorIndices() && editableTrajXY && editableTrajXY.length >= 2) {
      drawEditableTrajectory(editableTrajXY);
      return;
    }
    if (!startXY || !endXY) return;
    drawLineAndEndpoints(startXY[0], startXY[1], endXY[0], endXY[1]);
  }

  function clearTrajectoryZPanel() {
    zPanelRequestId++;
    lastZPathTxt = null;
    trajZNums.textContent = "";
    trajZPre.textContent = "";
    trajZPanel.hidden = true;
  }

  function zTrajToPathTxt(zTraj) {
    if (!zTraj || !zTraj.length) return "";
    return zTraj.map(function(row) {
      var vals = Array.isArray(row) ? row : [row];
      return vals.map(function(v) {
        var x = Number(v);
        return Number.isFinite(x) ? String(x) : String(v);
      }).join(" ");
    }).join("\n") + "\n";
  }

  function catalogVolumeKindForId(volId) {
    if (volId == null || volId === "") return null;
    var key = String(volId);
    var marker = manualMarkersByVolId && manualMarkersByVolId[key];
    if (marker && marker.kind) return String(marker.kind);
    var entry = manualCatalogById && manualCatalogById[key];
    if (entry && entry.kind) return String(entry.kind);
    if (/^pc[0-9]+:/i.test(key)) return "pc";
    if (/^kmeans:/i.test(key)) return "kmeans";
    return null;
  }

  function lerpLatentZRows(zA, zB, t) {
    var a = zA || [];
    var b = zB || [];
    var n = Math.max(a.length, b.length);
    var out = new Array(n);
    for (var i = 0; i < n; i++) {
      var va = Number(a[i]);
      var vb = Number(b[i]);
      if (!Number.isFinite(va) && !Number.isFinite(vb)) out[i] = 0;
      else if (!Number.isFinite(va)) out[i] = vb;
      else if (!Number.isFinite(vb)) out[i] = va;
      else out[i] = va + t * (vb - va);
    }
    return out;
  }

  /**
   * Direct-line densify of PC catalog anchors: expand marker.z along the same
   * spacing as buildLinearInterpolatedPathXY. Labels stay on anchor slots only.
   */
  function buildDensifiedPcCatalogZPayload() {
    if (!manualSelectedVolIds || manualSelectedVolIds.length < 2) return null;
    var anchorIds = manualSelectedVolIds.map(String);
    var anchorZ = [];
    var anchorLabels = [];
    for (var ai = 0; ai < anchorIds.length; ai++) {
      if (catalogVolumeKindForId(anchorIds[ai]) !== "pc") return null;
      var marker = manualMarkersByVolId && manualMarkersByVolId[anchorIds[ai]];
      if (!marker || !marker.z || !marker.z.length) return null;
      anchorZ.push(marker.z.map(Number));
      anchorLabels.push(marker.label ? String(marker.label) : anchorIds[ai]);
    }
    var nInterp = readManualSnapNPoints();
    if (!Number.isFinite(nInterp) || nInterp < 1) return null;
    // Only while points are being added: once they joined the path (as Other
    // particles, like typed or random ones) they are listed as those particles.
    var densifyLive = !!(
      (manualInterpolationArmed())
      || manualVolumeSnapActive
      || manualParticleSnapPathActive
      || graphTraversalActive
    );
    var expected = expectedManualSnapPointCount(anchorIds.length, nInterp);
    var pathXY = null;
    if (anchorTrajXY && anchorTrajXY.length >= 2) pathXY = anchorTrajXY;
    else pathXY = activeTrajectoryPathXY();
    var pathLen = pathXY && pathXY.length ? pathXY.length
      : (typeof lastLatentTrajectoryPointCount === "number"
        ? lastLatentTrajectoryPointCount
        : 0);
    // After Other deselection the path collapses to catalog anchors — never keep
    // a densified latent-z listing once interiors / interp are gone.
    if (!densifyLive || !expected || pathLen < expected || pathLen <= anchorIds.length) {
      return null;
    }
    if (pathLen !== expected) {
      // Prefer the live densified polyline length when it matches expansion.
      if (!(pathXY && pathXY.length > anchorIds.length)) return null;
      expected = pathXY.length;
      // Infer step from anchors/path: path = (nA-1)*step + 1
      var stepGuess = (expected - 1) / (anchorIds.length - 1);
      if (!Number.isFinite(stepGuess) || stepGuess < 1 || Math.abs(stepGuess - Math.round(stepGuess)) > 1e-6) {
        return null;
      }
      nInterp = Math.round(stepGuess) - 1;
    }
    var step = nInterp + 1;
    var zTraj = [];
    var trajXy = [];
    var labels = [];
    var particleIndices = [];
    for (var i = 0; i < expected; i++) {
      var a0 = Math.floor(i / step);
      if (a0 >= anchorIds.length - 1) a0 = anchorIds.length - 2;
      var local = i - a0 * step;
      var t = step <= 0 ? 0 : local / step;
      if (local === 0) {
        zTraj.push(anchorZ[a0].slice());
        labels.push(anchorLabels[a0]);
      } else if (a0 === anchorIds.length - 2 && local === step) {
        zTraj.push(anchorZ[a0 + 1].slice());
        labels.push(anchorLabels[a0 + 1]);
      } else {
        zTraj.push(lerpLatentZRows(anchorZ[a0], anchorZ[a0 + 1], t));
        labels.push(null);
      }
      particleIndices.push(null);
      if (pathXY && pathXY[i] && pathXY[i].length >= 2) {
        trajXy.push([Number(pathXY[i][0]), Number(pathXY[i][1])]);
      } else {
        trajXy.push(null);
      }
    }
    // Final sample is always the last anchor (matches buildLinearInterpolatedPathXY).
    zTraj[expected - 1] = anchorZ[anchorIds.length - 1].slice();
    labels[expected - 1] = anchorLabels[anchorIds.length - 1];
    return {
      ok: true,
      z_traj: zTraj,
      z_path_txt: zTrajToPathTxt(zTraj),
      traj_xy: trajXy,
      traj_point_labels: labels,
      traj_particle_indices: particleIndices,
      xcol: sx && sx.value ? sx.value : undefined,
      ycol: sy && sy.value ? sy.value : undefined
    };
  }

  /**
   * PC analyze volumes are latent-space samples (z_values.txt), not dataset
   * particles. Nearest plot_row is only a scatter fallback — never treat it as
   * a particle identity in the latent-z panel.
   */
  function scrubNonParticleIdentityInZPayload(j, volIds) {
    if (!j) return j;
    volIds = volIds || (
      manualVolumeDisplayIdsForCurrentPath());
    if (!volIds || !volIds.length) return j;
    var zLenIn = j.z_traj ? j.z_traj.length : 0;
    // Compact PC catalog ids must not be packed onto a longer densified path.
    if (zLenIn > volIds.length) {
      var densified = buildDensifiedPcCatalogZPayload();
      if (densified) return densified;
      return j;
    }
    var zTraj = (j.z_traj && j.z_traj.length)
      ? j.z_traj.map(function(row) {
        return Array.isArray(row) ? row.slice() : row;
      })
      : [];
    var pidx = Array.isArray(j.traj_particle_indices)
      ? j.traj_particle_indices.slice()
      : [];
    var labels = Array.isArray(j.traj_point_labels)
      ? j.traj_point_labels.slice()
      : [];
    var changed = false;
    var n = Math.max(volIds.length, zTraj.length, pidx.length);
    for (var i = 0; i < n; i++) {
      var id = i < volIds.length ? volIds[i] : null;
      if (id == null || id === "") continue;
      var kind = catalogVolumeKindForId(id);
      if (kind !== "pc") continue;
      changed = true;
      while (pidx.length <= i) pidx.push(null);
      pidx[i] = null;
      var marker = manualMarkersByVolId && manualMarkersByVolId[String(id)];
      while (labels.length <= i) labels.push(null);
      if (marker && marker.label) labels[i] = String(marker.label);
      else if (!labels[i]) labels[i] = String(id);
      if (marker && marker.z && marker.z.length) {
        while (zTraj.length <= i) zTraj.push(null);
        zTraj[i] = marker.z.map(Number);
      }
    }
    if (!changed) return j;
    var out = Object.assign({}, j, {
      z_traj: zTraj,
      traj_particle_indices: pidx,
      traj_point_labels: labels
    });
    if (zTraj.length && zTraj.every(function(row) {
      return row && row.length;
    })) {
      out.z_path_txt = zTrajToPathTxt(zTraj);
    }
    return out;
  }

  /**
   * Build latent-z payload from analyze-catalog markers when every path slot has
   * true latent z (PC volumes). Returns null when any slot needs particle z.
   */
  function buildCatalogTrajectoryZPayload() {
    var densified = buildDensifiedPcCatalogZPayload();
    if (densified) return densified;
    var ids = manualVolumeDisplayIdsForCurrentPath();
    if (!ids || ids.length < 2) return null;
    var pathXY = null;
    pathXY = activeTrajectoryPathXY();
    if ((!pathXY || pathXY.length !== ids.length) && anchorTrajXY
        && anchorTrajXY.length === ids.length) {
      pathXY = anchorTrajXY;
    }
    var pathLen = pathXY && pathXY.length ? pathXY.length
      : (anchorTrajXY && anchorTrajXY.length ? anchorTrajXY.length
        : (typeof lastLatentTrajectoryPointCount === "number" ? lastLatentTrajectoryPointCount : 0));
    var zTraj = [];
    var trajXy = [];
    var labels = [];
    var particleIndices = [];
    var anyPc = false;
    var rejectReason = null;
    if (pathLen && pathLen > ids.length) {
      rejectReason = "densified-path-without-builder";
    }
    for (var i = 0; !rejectReason && i < ids.length; i++) {
      var id = ids[i];
      if (id == null || id === "") { rejectReason = "empty-id@" + i; break; }
      var key = String(id);
      var marker = manualMarkersByVolId && manualMarkersByVolId[key];
      var kind = catalogVolumeKindForId(key);
      if (kind === "pc") {
        anyPc = true;
        if (!marker || !marker.z || !marker.z.length) { rejectReason = "pc-missing-z@" + key; break; }
        zTraj.push(marker.z.map(Number));
        particleIndices.push(null);
        labels.push(marker.label ? String(marker.label) : key);
      } else {
        // Kmeans / Other / densified interiors need particle or interpolated z.
        rejectReason = "non-pc@" + key;
        break;
      }
      var xy = null;
      if (pathXY && pathXY[i] && pathXY[i].length >= 2) {
        xy = [Number(pathXY[i][0]), Number(pathXY[i][1])];
      } else {
        xy = scatterXYForVolumeId(key);
      }
      trajXy.push(xy && Number.isFinite(xy[0]) && Number.isFinite(xy[1]) ? xy : null);
    }
    if (rejectReason) return null;
    if (!anyPc) return null;
    return {
      ok: true,
      z_traj: zTraj,
      z_path_txt: zTrajToPathTxt(zTraj),
      traj_xy: trajXy,
      traj_point_labels: labels,
      traj_particle_indices: particleIndices,
      xcol: sx && sx.value ? sx.value : undefined,
      ycol: sy && sy.value ? sy.value : undefined
    };
  }

  function applyTrajectoryZPanelFromPayload(j) {
    if (holdTrajectoryZPanel) return false;
    var densifiedPc = buildDensifiedPcCatalogZPayload();
    if (densifiedPc) j = densifiedPc;
    else j = scrubNonParticleIdentityInZPayload(j);
    if (j && j.z_path_txt) {
      lastZPathTxt = j.z_path_txt;
      var hasZTraj = j.z_traj && j.z_traj.length;
      trajZPre.textContent = hasZTraj
        ? formatZPathDisplayFromZTraj(j.z_traj)
        : j.z_path_txt;
      trajZNums.textContent = hasZTraj
        ? formatZPathGutterFromPayload(j)
        : "";
      trajZPanel.hidden = false;
      return true;
    }
    clearTrajectoryZPanel();
    return false;
  }

  /**
   * Show latent-z chrome as soon as a path exists (choose-waypoints preview does
   * not go through fetchTrajectoryCoords). Content fills in via async refresh.
   */
  function revealTrajectoryZPanelChrome() {
    trajZPanel.hidden = false;
  }

  /**
   * The path the list of latent vectors is asked for: its particle rows (or, with
   * none, its two ends) and its points on the plot. ``key`` tells two paths apart.
   */
  function trajectoryZPanelPath() {
    var rows = (trajPlotRows && trajPlotRows.length >= 2)
      ? trajPlotRows
      : ((anchorIndicesActive && anchorIndicesActive.length >= 2)
        ? anchorIndicesActive
        : null);
    var pathXY = null;
    pathXY = activeTrajectoryPathXY();
    if ((!pathXY || pathXY.length < 2) && anchorTrajXY && anchorTrajXY.length >= 2) {
      pathXY = anchorTrajXY;
    }
    if ((!pathXY || pathXY.length < 2) && editableTrajXY && editableTrajXY.length >= 2) {
      pathXY = editableTrajXY;
    }
    return {
      rows: rows,
      xy: pathXY,
      key: JSON.stringify([rows, rows ? null : [startXY, endXY], pathXY, sx.value, sy.value])
    };
  }

  /**
   * Refresh latent z for the live path without rewriting geometry.
   * PC catalog paths use marker.z (not nearest-particle plot rows).
   */
  function refreshTrajectoryZPanel(retried) {
    if (holdTrajectoryZPanel) return;
    var catalogPayload = buildCatalogTrajectoryZPayload();
    if (catalogPayload) {
      zPanelRequestId++;
      revealTrajectoryZPanelChrome();
      applyTrajectoryZPanelFromPayload(catalogPayload);
      return;
    }
    var asked = trajectoryZPanelPath();
    var rows = asked.rows;
    var pathXY = asked.xy;
    var myId = ++zPanelRequestId;
    var body = null;
    if (rows && rows.length >= 2) {
      revealTrajectoryZPanelChrome();
      body = Object.assign({
        anchor_indices: rows,
        mode: "direct",
        n_points: 0,
        x: sx.value,
        y: sy.value,
        anchor_path_order: "preserve"
      }, trajColorPayloadFields());
      if (pathXY && pathXY.length >= 2) {
        body.traj_xy = pathXY;
      }
    } else if (startXY && endXY) {
      revealTrajectoryZPanelChrome();
      body = Object.assign({
        mode: trajectoryMode === "nearest" ? "nearest" : "direct",
        start: startXY,
        end: endXY,
        x: sx.value,
        y: sy.value,
        n_points: Math.max(
          2,
          currentNPoints(),
          (pathXY && pathXY.length) || 0
        )
      }, trajColorPayloadFields());
      if (pathXY && pathXY.length >= 2) {
        body.traj_xy = pathXY;
      }
    } else {
      clearTrajectoryZPanel();
      return;
    }
    fetch(pageCfg.urls.apiTrajectoryCoords, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body)
    })
      .then(jsonReply)
      .then(function(res) {
        if (myId !== zPanelRequestId) return;
        if (!res.ok || !res.j) {
          if (!retried) refreshTrajectoryZPanel(true);
          return;
        }
        // The path changed on the way (Reverse, a visit order, without a list
        // request of their own): this list is the old path's. Ask for the new one.
        if (trajectoryZPanelPath().key !== asked.key) {
          refreshTrajectoryZPanel();
          return;
        }
        applyTrajectoryZPanelFromPayload(res.j);
      })
      .catch(function(err) {
        if (myId !== zPanelRequestId) return;
        console.error("[cryodrgn] latent z request for the trajectory panel failed", err);
        if (!retried) refreshTrajectoryZPanel(true);
      });
  }

  function clearVolumeMontage() {
    volumeGeneration++;
    stopDecodeProgressPoll();
    coordsRequestId++;
    trajVolColumn.innerHTML = "";
    setGeneratedVolumesState("", 0);
    editableTrajXY = null;
    clearTrajectoryZPanel();
    if (gd.data && gd.data.length > 3) {
      try { Plotly.deleteTraces(gd, [3]); } catch (e) { /* ignore */ }
    }
  }

  /** Drop numbered trajectory markers without touching thumbnails or in-flight decode. */
  function removeTrajectorySampleMarkersOnly() {
    if (gd.data && gd.data.length > 3) {
      try { Plotly.deleteTraces(gd, [3]); } catch (e) { /* ignore */ }
    }
  }

  var dragRestyleRaf = 0;
  var editableDragRaf = 0;

  function cancelDragRestyleRaf() {
    if (dragRestyleRaf) {
      cancelAnimationFrame(dragRestyleRaf);
      dragRestyleRaf = 0;
    }
  }

  /** Update line + endpoint traces (indices 1 and 2) without touching sample markers. */
  function restyleTrajectoryLineOnly() {
    if (!gd.data || gd.data.length < 2) return;
    try {
      var xs;
      var ys;
      if (editableTrajXY && editableTrajXY.length >= 2) {
        xs = [editableTrajXY.map(function(p) { return p[0]; })];
        ys = [editableTrajXY.map(function(p) { return p[1]; })];
      } else if (startXY && endXY) {
        xs = [[startXY[0], endXY[0]]];
        ys = [[startXY[1], endXY[1]]];
      } else {
        return;
      }
      Plotly.restyle(gd, { x: xs, y: ys }, [1]);
      syncTrajGlyphOverlay();
    } catch (e) {
      console.error(e);
    }
  }

  function scheduleTrajectoryRestyle() {
    if (dragRestyleRaf) return;
    dragRestyleRaf = requestAnimationFrame(function() {
      dragRestyleRaf = 0;
      restyleTrajectoryLineOnly();
    });
  }

  function cancelEditableDragRaf() {
    if (editableDragRaf) {
      cancelAnimationFrame(editableDragRaf);
      editableDragRaf = 0;
    }
  }

  function restyleEditableTrajectoryFromState() {
    if (!gd.data || !editableTrajXY || editableTrajXY.length < 2) return;
    redrawTrajectoryOverlay();
  }

  function scheduleEditableTrajectoryRestyle() {
    if (editableDragRaf) return;
    editableDragRaf = requestAnimationFrame(function() {
      editableDragRaf = 0;
      restyleTrajectoryLineOnly();
    });
  }

  function fmtCoord(v) {
    if (v == null) return "?";
    var a = Math.abs(v);
    if (a === 0) return "0";
    if (a >= 100) return v.toFixed(0);
    if (a >= 1) return v.toFixed(1);
    return v.toPrecision(3);
  }
  function fmtXY(xy) {
    if (!xy) return "(?, ?)";
    return "(" + fmtCoord(xy[0]) + ", " + fmtCoord(xy[1]) + ")";
  }

  function formatZPathDisplayFromZTraj(zTraj) {
    if (!zTraj || !zTraj.length) return "";
    var nCols = Array.isArray(zTraj[0]) ? zTraj[0].length : 0;
    var zHead = [];
    for (var j = 0; j < nCols; j++) zHead.push("z" + j);
    var body = zTraj.map(function(row) {
      return row.map(function(v) {
        var x = Number(v);
        if (!Number.isFinite(x)) return String(v);
        return x.toFixed(3);
      }).join(" ");
    }).join("\n");
    return (zHead.length ? zHead.join(" ") + "\n" : "") + body;
  }

  function formatZPathGutterFromPayload(j) {
    if (!j) return "";
    var traj_xy = (j.traj_xy && j.traj_xy.length) ? j.traj_xy : [];
    var pidx = (j.traj_particle_indices && j.traj_particle_indices.length)
      ? j.traj_particle_indices
      : [];
    var labels = (j.traj_point_labels && j.traj_point_labels.length)
      ? j.traj_point_labels
      : [];
    var n = 0;
    if (j.z_traj && j.z_traj.length) n = j.z_traj.length;
    else if (traj_xy.length) n = traj_xy.length;
    if (!n) return "";
    var nDigits = String(n).length;
    var anyParticle = false;
    var anyLabel = false;
    for (var pi = 0; pi < n; pi++) {
      if (pidx[pi] != null && pidx[pi] !== "") anyParticle = true;
      if (labels[pi] != null && String(labels[pi]) !== "") anyLabel = true;
    }
    // PC / latent samples are not dataset particles — prefer volume labels.
    var idHeader = "id";
    if (anyLabel && !anyParticle) idHeader = "volume";
    else if (anyParticle && !anyLabel) idHeader = "particle";
    else if (anyParticle && anyLabel) idHeader = "id";
    var lines = [];
    var xLabel = j.xcol || "x";
    var yLabel = j.ycol || "y";
    lines.push("pt  " + idHeader + "  (" + xLabel + ", " + yLabel + ")");
    for (var i = 0; i < n; i++) {
      var idxTxt = String(i + 1);
      while (idxTxt.length < nDigits) idxTxt = " " + idxTxt;
      var idTxt = "—";
      if (labels[i] != null && String(labels[i]) !== "") {
        idTxt = String(labels[i]);
      } else if (pidx[i] != null && pidx[i] !== "") {
        idTxt = "#" + String(pidx[i]);
      }
      var xy = traj_xy[i];
      var xyTxt = "(?, ?)";
      if (xy && xy.length >= 2) {
        xyTxt = "(" + fmtCoord(xy[0]) + ", " + fmtCoord(xy[1]) + ")";
      }
      lines.push(idxTxt + "  " + idTxt + "  " + xyTxt);
    }
    return lines.join("\n");
  }

  function axisDisplayName(col) {
    return covariateDisplayMap[col] || col;
  }

  function applyVolumeCellAnnotations(entries, j) {
    var mode = (j && j.mode) || trajectoryMode;
    var traj_xy = (j && j.traj_xy) || [];
    var xcol = (j && j.xcol) || sx.value;
    var ycol = (j && j.ycol) || sy.value;
    var xdn = axisDisplayName(xcol);
    var ydn = axisDisplayName(ycol);
    for (var i = 0; i < entries.length; i++) {
      var ent = entries[i];
      var xy = traj_xy[i];
      ent.inset.classList.remove("cryo-traj-vol-inset--show");
      ent.insetImg.src = "";
      if (!xy || xy.length < 2) {
        ent.meta.textContent = "";
        continue;
      }
      if ((mode === "nearest" || mode === "graph") && j.traj_particle_indices && j.traj_particle_indices[i] != null) {
        var pidx = j.traj_particle_indices[i];
        var row = j.traj_rows && j.traj_rows[i] != null ? j.traj_rows[i] : "";
        ent.meta.textContent = "#" + pidx + (row !== "" ? " · row " + row : "")
          + "\n" + xdn + ": " + fmtCoord(xy[0]) + "\n" + ydn + ": " + fmtCoord(xy[1]);
        var thumb = j.particle_thumbs && j.particle_thumbs[i];
        if (thumb) {
          ent.insetImg.src = "data:image/jpeg;base64," + thumb;
          ent.inset.classList.add("cryo-traj-vol-inset--show");
        }
      } else {
        ent.meta.textContent = xdn + ": " + fmtCoord(xy[0]) + "\n" + ydn + ": " + fmtCoord(xy[1]);
      }
    }
  }

  function syncScatterControlsAlignment() {
    if (!scatterControlsCard) return;
    /* Scrollable left menu: pin controls to the top — vertical centring shifts
       marginTop when colour cells grow and makes inner scroll jump. */
    scatterControlsCard.style.marginTop = "0px";
  }

  if (plotlyStackEl) {
    CryoResizeObserverUtils.observeResize([plotlyStackEl], function() {
      window.requestAnimationFrame(function() {
        syncScatterControlsAlignment();
        applyTrajScatterLegendPosition();
        if (!gd.data || !gd.data.length) return;
        try { Plotly.Plots.resize(gd); } catch (e) { /* ignore */ }
      });
    });
  }

  /* ── Convert a DOM click on the plot to data coordinates ── */
  function plotClickToData(evt, clamp) {
    var dragLayer = gd.querySelector(".nsewdrag");
    if (!dragLayer) return null;
    var rect = dragLayer.getBoundingClientRect();
    var fracX = (evt.clientX - rect.left) / rect.width;
    var fracY = (evt.clientY - rect.top) / rect.height;
    if (clamp) {
      fracX = Math.max(0, Math.min(1, fracX));
      fracY = Math.max(0, Math.min(1, fracY));
    } else if (fracX < 0 || fracX > 1 || fracY < 0 || fracY > 1) {
      return null;
    }
    var fl = gd._fullLayout;
    if (!fl || !fl.xaxis || !fl.yaxis) return null;
    var xr = fl.xaxis.range;
    var yr = fl.yaxis.range;
    var dataX = xr[0] + fracX * (xr[1] - xr[0]);
    var dataY = yr[1] - fracY * (yr[1] - yr[0]);
    return [dataX, dataY];
  }

  function dataToPixelXY(dataX, dataY) {
    var pt = dataToPlotStackXY(dataX, dataY);
    if (!pt) return null;
    var stackRect = trajGlyphOverlayEl.parentElement.getBoundingClientRect();
    return [stackRect.left + pt[0], stackRect.top + pt[1]];
  }

  function dataToPlotStackXY(dataX, dataY) {
    var fl = gd._fullLayout;
    if (!fl || !fl.xaxis || !fl.yaxis) return null;
    var plotArea = gd.querySelector(".nsewdrag");
    if (!plotArea) return null;
    var plotRect = plotArea.getBoundingClientRect();
    var stackRect = trajGlyphOverlayEl.parentElement.getBoundingClientRect();
    var xr = (trajGlyphPanAxisRanges && trajGlyphPanAxisRanges.xr) || fl.xaxis.range;
    var yr = (trajGlyphPanAxisRanges && trajGlyphPanAxisRanges.yr) || fl.yaxis.range;
    if (!xr || xr.length < 2 || !yr || yr.length < 2) return null;
    if (xr[1] === xr[0] || yr[1] === yr[0]) return null;
    var fracX = (dataX - xr[0]) / (xr[1] - xr[0]);
    var fracY = (yr[1] - dataY) / (yr[1] - yr[0]);
    return [
      plotRect.left - stackRect.left + fracX * plotRect.width,
      plotRect.top - stackRect.top + fracY * plotRect.height
    ];
  }

  function pixelDist(ax, ay, bx, by) {
    var ddx = ax - bx, ddy = ay - by;
    return Math.sqrt(ddx * ddx + ddy * ddy);
  }

  var DRAG_HANDLE_PX = 18;

  function setTrajectoryModesLockedForAnchors(on) {
    // Keep signature for call sites; mode buttons now remain active with anchors loaded.
    syncTraversalModeButtonStates();
  }

  function directTraversalAllowedForAxes(xc, yc) {
    function zCol(c) { return /^z[0-9]+$/.test(c); }
    function pcCol(c) { return /^PC[0-9]+$/.test(c); }
    return (zCol(xc) || pcCol(xc)) && (zCol(yc) || pcCol(yc));
  }

  function syncTraversalModeButtonStates() {
    syncManualModeChrome();
    if (isManualTraversalMode()) {
      trajModeManualRadio.checked = true;
      trajModeDirectRadio.checked = false;
      syncTraversalSettingsText();
      return;
    }
    if (hasAnchorIndices()) {
      trajectoryMode = "direct";
      trajModeDirectRadio.disabled = false;
      trajModeDirectRadio.checked = true;
      trajModeManualRadio.checked = false;
      syncTraversalSettingsText();
      return;
    }
    // Direct-trace mode itself stays available for any plot axes. Only the
    // "direct interpolation in space" sub-mode requires PC*/z* axes; otherwise
    // force snap-to-nearest immediately and lock the interp radios.
    var allowDirect = directTraversalAllowedForAxes(sx.value, sy.value);
    var forcedNearest = false;
    if (!allowDirect && trajectoryMode === "direct") {
      trajectoryMode = "nearest";
      forcedNearest = true;
    }
    trajModeDirectRadio.disabled = false;
    trajModeDirectRadio.checked = true;
    trajModeManualRadio.checked = false;
    // Sync interp chrome after any forced nearest switch so radios match state.
    syncTraversalSettingsText();
    if (forcedNearest && startXY && endXY) {
      fetchTrajectoryCoords();
    }
  }

  function syncAnchorIndicesUI() {
    syncManualModeChrome();
    syncAnchorPathOrderUI();
    if (isManualTraversalMode()) {
      btnAnchorRemove.classList.remove("cryo-traj-remove--visible");
      btnAnchorRemove.setAttribute("aria-hidden", "true");
      return;
    }
    var on = shouldShowRemoveIndicesButton();
    if (on) {
      closeFileBrowser();
    }
    btnAnchorRemove.classList.toggle("cryo-traj-remove--visible", !!on);
    btnAnchorRemove.setAttribute("aria-hidden", on ? "false" : "true");
  }

  /**
   * A path replaced by another: the volumes decoded for it go with it. Their cache
   * slots are the old path's positions; kept, the new path read them as its own,
   * and the render of a particle set re-rendered them onto its points.
   * So do their images (in the viewer, the session and the heap): brought back with
   * no cache behind them, they looked rendered, and Rotate or the slice viewer had
   * nothing to draw them from. The viewer is emptied; catalog volumes with a file
   * keep theirs in the session and the heap. A load of its volumes from the cache still
   * on its way stops here: its reply put them back under the new path as that path's.
   */
  function forgetDecodedVolumesOfReplacedPath(opts) {
    cancelTrajectoryVolumeCacheFetch();
    lastTrajectoryVolumeCacheId = "";
    generatedTrajectoryVolumeCount = 0;
    lastTrajectoryVolumeCacheSlotIndices = null;
    var session = activeTrajectorySession();
    var volumes = session && session.volumes && session.volumes();
    if (volumes) volumes.setGenerated(false, "");
    var drawable = manualCatalog.filter(function(entry) {
      return catalogVolumeFileAvailable(entry.id);
    }).map(function(entry) { return String(entry.id); });
    trajVolDisplay.loadPayload({ volumes: [], images: [], expectedVolumeCount: null });
    lastVolumePayload = null;
    if (volumes) {
      var slotVols = volumes.volumes();
      var slotImgs = volumes.images();
      for (var i = 0; i < volumes.slotCount(); i++) {
        if ((slotVols[i] || slotImgs[i])
            && drawable.indexOf(String(volumes.slotIdAt(i))) < 0) {
          volumes.setDecoded(i, null);
          volumes.setRendered(i, null);
        }
      }
      volumes.forgetIdsExcept(drawable);
      // The direct tab left: so do its points moved by hand (kept, the waypoint tab
      // owed their decode).
      if (opts && opts.directTabLeft) volumes.clearStale();
    }
    trajRenderingHeap.removeVolumesExcept(drawable.map(function(id) { return "id:" + id; }));
  }

  /**
   * A particle set replaced the path while a render of the old set's catalog volumes
   * (Rotate, a view or a colour) was on its way: that render is dropped, and its
   * 'Rendering…', its batch and its hold on Decode/Render go now. Drawn late, it put
   * the old set's positions and images back under the new set's list, all ready. A
   * render of the session's pipeline (Decode and render) goes its own way.
   */
  function dropCatalogChimeraxRenderOfReplacedPath() {
    if (!trajVolDisplay.chimeraxRendering || trajectoryChimeraxPipelineInFlight()) return;
    manualChimeraxLoadGeneration++;
    endActiveVolumeJob();
    trajVolDisplay.setChimeraxRendering(false);
    clearVolumeViewerJobStatus();
    updateGenerateVolumesButtonLabel();
    syncTrajectoryUiBusy();
    syncTrajChimeraxViewControls();
  }

  /**
   * A reply ``j`` to a request for the decode ``cacheId`` says the server no longer has
   * it (it keeps a decode for 2 h, 32 at most, none after a restart): the decode goes,
   * as a replaced path's does, and no particle set takes it back; its volumes are owed
   * again, in every viewer. Kept, ChimeraX would show its images ready with
   * Decode/Render off, every redraw would fail, and a set switch would put the decode
   * aside and bring it back.
   */
  function forgetDecodeWhoseCacheIsGone(j, cacheId) {
    var error = String((j && j.error) || "");
    if (!/^(Unknown or expired volume cache id|Cached volume files are no longer)/.test(error)) {
      return;
    }
    delete parkedSetDecodes[String(cacheId || "")];
    if (!cacheId || String(cacheId) !== String(lastTrajectoryVolumeCacheId)) return;
    forgetDecodedVolumesOfReplacedPath();
    applySessionVolumeDisplay();
    updateGenerateVolumesButtonLabel();
  }

  // The failure a decode left on the error line, as the text node the line shows: Reset,
  // Remove indices and a particle set that replaces the whole path replace the path it was
  // of and take it away, unless a later message (each writes a node of its own) is there
  // by then.
  var decodeFailureText = null;

  function forgetDecodeFailure() {
    var el = document.getElementById("traj-error-status");
    if (decodeFailureText && el && el.firstChild === decodeFailureText) {
      el.textContent = "";
      el.hidden = true;
    }
    decodeFailureText = null;
  }

  function clearAnchorMode() {
    forgetDecodeFailure();
    var session = activeTrajectorySession();
    // Waypoint tab: Reset goes back to the PC1 volumes, which read a decode kept by
    // position. It stays only when it is of those volumes at those positions (their
    // decode, on a run without their files); any other goes, as in the direct tab.
    var forgetDecode = !isManualTraversalMode()
      || (hasGeneratedTrajectoryVolumes() && !decodeKeptIsOf(
        pc1VolumeEntries(manualCatalog).slice(0, 10).map(function(e) { return String(e.id); })
      ));
    if (session) {
      session.clear();
    }
    if (forgetDecode) {
      // The decode goes with its path: in the direct tab the default line replaces it
      // (Reset, Remove indices), in the waypoint tab the PC1 volumes (Reset). Its images
      // go first: stashed below (anchors gone), the direct tab's first and last were
      // filed under the line's end volumes (PC1·1, PC1·10) and shown there.
      forgetDecodedVolumesOfReplacedPath();
    }
    clearInteractiveAnchorState();
    clearManualAnalyzeVolumeDisplay();
    manualSelectedVolIds = [];
    manualActiveCustomPlotRows = [];
    // Reset trajectory points returns to the default PC1 path — drop Other /
    // random registry so visit-order leftovers cannot rematerialize.
    manualCustomPlotRows = [];
    manualCustomPlotRowsDisplayOrder = [];
    typedAnchorOrder = null;
    manualBootstrapDone = false;
    manualBootstrapPending = false;
    buildManualPickerRows();
    updateGenerateVolumesButtonLabel();
    closeFileBrowser();
  }

  /** A decode ended: which volume each entry of its cache is (``slotIds``, the path's
   *  slot ids as it started, at the slots it filled), noted under its cache id. */
  function rememberDecodedCacheVolumes(slotIds) {
    var slots = lastTrajectoryVolumeCacheSlotIndices;
    if (!lastTrajectoryVolumeCacheId || !Array.isArray(slots)) return;
    decodedCacheVolumes[String(lastTrajectoryVolumeCacheId)] = slots.map(function(slot) {
      var id = (slotIds || [])[Math.floor(Number(slot))];
      return id == null || id === "" ? null : String(id);
    });
  }

  /** Whether the decode kept is of the volumes ``ids`` holds, each at the slot its cache
   *  entry is read into (by position); or the decode ``cacheId``, read into ``slots``. */
  function decodeKeptIsOf(ids, cacheId, slots) {
    var known = decodedCacheVolumes[String(cacheId || lastTrajectoryVolumeCacheId)];
    slots = slots || lastTrajectoryVolumeCacheSlotIndices;
    if (!known || !Array.isArray(slots) || slots.length !== known.length) return false;
    return slots.every(function(slot, j) {
      return known[j] != null && String(ids[Math.floor(Number(slot))]) === known[j];
    });
  }

  /** The rendering heap's keys of the volumes ``ids`` at the view and level drawn now. */
  function heapKeysAtCurrentView(ids) {
    var at = "|" + chimeraxRenderingHeapViewKey() + "|" + chimeraxRenderingHeapIsoKey();
    var keys = Object.create(null);
    ids.forEach(function(id) { keys["cx|id:" + id + at] = true; });
    return keys;
  }

  /**
   * A particle set about to replace the path of a decode that ended (the forget that
   * follows drops it): the decode is put aside under its cache id, with the slots its
   * entries are read into, how many it decoded and the heap frames of its volumes at the
   * view and level drawn now: one per volume, held outside the heap's budget. Frames of
   * other views are dropped: a decode taken back at a view whose frames it has not owes
   * a ChimeraX render of its cache (a turn's images reach the heap only when the page
   * stashes the images it shows, as taking a volume off the path does, so a decode put
   * aside right after a turn keeps none). The server keeps a decode for 2 h (32 at
   * most); the four put aside last are kept here.
   */
  function parkDecodeOfReplacedSet() {
    var cacheId = String(lastTrajectoryVolumeCacheId || "");
    var known = decodedCacheVolumes[cacheId];
    // Points of a line have no volume of their own to come back with.
    if (!isManualTraversalMode() || !hasGeneratedTrajectoryVolumes() || !known
        || known.indexOf(null) >= 0
        || !Array.isArray(lastTrajectoryVolumeCacheSlotIndices)) return;
    var keys = heapKeysAtCurrentView(known);
    delete parkedSetDecodes[cacheId];
    parkedSetDecodes[cacheId] = {
      slots: lastTrajectoryVolumeCacheSlotIndices.slice(),
      count: generatedTrajectoryVolumeCount,
      frames: trajRenderingHeap.framesExcept([]).filter(function(frame) {
        return keys[frame[0]];
      })
    };
    var parked = Object.keys(parkedSetDecodes);
    while (parked.length > 4) delete parkedSetDecodes[parked.shift()];
  }

  /**
   * The set chosen again: a decode put aside whose volumes are the path's at the slots
   * it was read into comes back, cache, count and frames, as Reset keeps a decode of
   * the PC1 volumes; any other stays aside (shown on other volumes, the images were
   * wrong). So does a decode of every volume of the set, in the set's order, whose
   * entries a Reverse or a visit order moved before the switch (the switch puts the set
   * back in its order): its entries go back to the slots they were decoded at. No other
   * comes back at slots it was not read into: in an order other than its decode's, a
   * redraw of the cache drew the images in the decode's order; of some of the volumes
   * only, the decode of the rest kept only its own cache. Of several, the one put aside
   * last (the server drops the oldest first). Its frames come back only at the view and
   * level drawn now. Returns whether one came back. A cache the server no longer has is
   * named when the page next asks for it (a render or a redraw of its images, the slice
   * or 3-D viewer), and the decode goes then (forgetDecodeWhoseCacheIsGone): its
   * volumes are owed again.
   */
  function takeBackParkedSetDecode() {
    // The slots are the set's, in its order, by now (the waypoint tab's path follows its
    // selection at once; the direct tab's comes later, still holding the old path's).
    var ids = manualSelectedVolIds.map(String);
    var slotIds = volumeDisplayIds();
    if (!isManualTraversalMode() || ids.length !== slotIds.length
        || ids.some(function(id, i) { return id !== String(slotIds[i]); })) return false;
    var inSetOrder = ids.map(function(_id, i) { return i; });
    var slotsFor = function(id) {
      return [parkedSetDecodes[id].slots, inSetOrder].filter(function(slots) {
        return decodeKeptIsOf(ids, id, slots);
      })[0];
    };
    var cacheId = Object.keys(parkedSetDecodes).filter(slotsFor).pop();
    if (!cacheId) return false;
    var parked = parkedSetDecodes[cacheId];
    var keys = heapKeysAtCurrentView(decodedCacheVolumes[cacheId]);
    lastTrajectoryVolumeCacheSlotIndices = slotsFor(cacheId).slice();
    delete parkedSetDecodes[cacheId];
    lastTrajectoryVolumeCacheId = cacheId;
    generatedTrajectoryVolumeCount = parked.count;
    parked.frames.forEach(function(frame) {
      if (keys[frame[0]]) trajRenderingHeap.put(frame[0], frame[1]);
    });
    return true;
  }

  function onTrajectoryIndicesLoaded(res, loadOpts) {
    loadOpts = loadOpts || {};
    var preserveDirectLineXY = !!loadOpts.preserveDirectLineXY
      || (manualDirectLineDensifyActive());
    var preservedDirectXY = preserveDirectLineXY
      && snapshotManualDirectLinePathXY();
    if (isManualTraversalMode() && (manualVolumeSnapActive || manualParticleSnapPathActive)) {
      manualVolumeSnapActive = true;
      graphTraversalActive = false;
      // Keep particle-snap flag as-is (direct-line leaves it false).
    }
    if (!preserveDirectLineXY) {
      res = ensureManualParticleSnapTrajectory(res);
    }
    if (isManualTraversalMode()) {
      syncManualAnchorIndicesToVolIdOrder();
    } else if (res.anchor_indices && res.anchor_indices.length >= 2) {
      anchorIndicesActive = res.anchor_indices.slice();
      // Imported anchors replace the path, as typed ones do (loadManualAnchorIndices).
      syncPathOwnedVolumeSlots({ replace: true, preview: false, restoreHeap: false });
      trajVolDisplay.loadPayload({ volumes: [], images: [], expectedVolumeCount: null });
    }
    if (preservedDirectXY) {
      restoreManualDirectLinePathXY(preservedDirectXY);
    } else {
      anchorTrajXY = (res.traj_xy && res.traj_xy.length)
        ? res.traj_xy.map(function(p) { return [Number(p[0]), Number(p[1])]; })
        : null;
      if (isManualTraversalMode() && res.traj_rows && res.traj_rows.length >= 2) {
        trajPlotRows = res.traj_rows.map(function(r) { return Number(r); });
        if (res.traj_xy && res.traj_xy.length === trajPlotRows.length) {
          anchorTrajXY = res.traj_xy.map(function(p) { return [Number(p[0]), Number(p[1])]; });
        } else {
          var rebuilt = trajXYFromPlotRows(trajPlotRows);
          if (rebuilt && rebuilt.length === trajPlotRows.length) {
            anchorTrajXY = rebuilt;
          }
        }
      }
    }
    manualInterpTrajectoryCount = anchorTrajXY ? anchorTrajXY.length : 0;
    lastLatentTrajectoryPointCount = manualInterpTrajectoryCount;
    editableTrajXY = null;
    // Densify→Other promotion owns the full waypoint path. applyCoordsPayload
    // must not collapse anchors back to the pre-densify server list, and
    // restoreManualDirectLinePathXY must not re-mark the path as densified.
    var densifyPromotedToOther = false;
    if (isManualTraversalMode()) {
      refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
      // Promote densify/snap samples to Other waypoints before any sparse
      // catalog volume chrome can invent densified slot layouts.
      if (manualInterpolationArmed()
          || (anchorTrajXY && manualSnapAnchorRowsInOrder().length >= 2
            && anchorTrajXY.length > manualSnapAnchorRowsInOrder().length)
          || (trajPlotRows && manualSnapAnchorRowsInOrder().length >= 2
            && trajPlotRows.length > manualSnapAnchorRowsInOrder().length)) {
        densifyPromotedToOther = !!promoteDensifiedPathAsOtherWaypoints(
          trajPlotRows && trajPlotRows.length >= 2 ? trajPlotRows.slice() : null,
          anchorTrajXY && anchorTrajXY.length >= 2
            ? anchorTrajXY.map(function(p) { return p.slice(); })
            : null
        );
      }
    }
    if (res && (res.mode === "direct" || res.mode === "graph")) {
      if (isManualTraversalMode()) {
        if (manualParticleSnapPathActive) {
          graphTraversalActive = false;
          manualVolumeSnapActive = true;
        } else if (manualVolumeSnapActive) {
          graphTraversalActive = false;
        } else {
          graphTraversalActive = res.mode === "graph";
        }
        syncTraversalAltButtons();
      } else if (!isManualTraversalMode()) {
        trajectoryMode = res.mode === "graph" ? "direct" : res.mode;
      }
    }
    setNPointsDisabled("path", false);
    setTrajectoryModesLockedForAnchors(true);
    syncPointsSelectorRange();
    if (!shouldPreserveAnalyzeVolumeDisplayOnCoordsRefresh() && !isManualTraversalMode()) {
      setGeneratedVolumesState("", 0);
    }
    updateGenerateVolumesButtonLabel();
    syncAnchorIndicesUI();
    applyTrajectoryCoordsPayload(res, {
      preserveDirectLineXY: preserveDirectLineXY,
      preserveWaypointGeometry: densifyPromotedToOther
    });
    if (!densifyPromotedToOther && preservedDirectXY && preservedDirectXY.length >= 2) {
      // Belt-and-suspenders: applyCoordsPayload may still have rewritten geometry.
      restoreManualDirectLinePathXY(preservedDirectXY);
    }
    if (isManualTraversalMode()) {
      syncManualInterpolatedScatterVisuals({ immediate: true });
      scheduleManualScatterTrajectorySync();
      if (manualInterpolatedCatalogActive()) {
        syncSessionVolumesToPath({ seedCatalog: true });
      }
    } else {
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
      scheduleTrajectoryOverlayRefresh();
    }
    if (res.kmeans_volume_ids && res.kmeans_volume_ids.length >= 2) {
      anchorKmeansVolumeIds = res.kmeans_volume_ids.slice();
    } else if (!isManualTraversalMode()) {
      anchorKmeansVolumeIds = manualSelectedVolIds.length >= 2
        ? manualSelectedVolIds.slice()
        : [];
    }
    if (isManualTraversalMode()) {
      if (res.analyze_volume_ids && res.analyze_volume_ids.length >= 2
          && !manualParticleSnapPathActive && !manualVolumeSnapActive) {
        manualTrajectoryVolumeIds = res.analyze_volume_ids.slice();
      } else if (!isGraphTraversalActive() && currentNPoints() === 0
          && !manualParticleSnapPathActive && !manualVolumeSnapActive) {
        manualTrajectoryVolumeIds = manualSelectedVolIds.slice();
      } else {
        manualTrajectoryVolumeIds = [];
      }
      var volumesReorderedOnly = finishAnchorPathOrderVolumePreserveIfPending();
      if (!volumesReorderedOnly) {
        if (pendingDecodedVolumeRemap) {
          var remapSnap = pendingDecodedVolumeRemap;
          pendingDecodedVolumeRemap = null;
          remapDecodedVolumesToPlotRows(remapSnap.rows, remapSnap.payload);
        } else if (manualInterpolatedCatalogActive()) {
          if (manualInterpolatedVolumeReversePending) {
            manualInterpolatedVolumeReversePending = false;
            if (hasGeneratedTrajectoryVolumes() && lastVolumePayload) {
              applyVolumePayloadDisplay(lastVolumePayload, currentVolumeRenderBackend());
              syncTrajVolBackendChrome();
              syncDirectModeVolumePendingOverlay();
            } else {
              applyManualInterpolatedVolumeSliderDisplay();
            }
          } else if (!trajectoryVolumeDisplayReorderPending) {
            syncManualInterpolatedVolumeCatalogForCount();
          }
        } else if (manualAnalyzeVolumeIdsMismatch()) {
          syncManualVolumeViewerForWaypointSelection();
        } else if (densifyPromotedToOther) {
          // promoteDensifiedPathAsOtherWaypoints already rematched Session slots
          // onto the expanded waypoint path. Re-applying the compact PC1 catalog
          // here index-stamps {decoded:true} onto new interiors and under-counts
          // Decode vs Render (e.g. Decode 4 / render 9 after PC1×10 densify).
          syncManualVolumeScatterHighlight();
          updateGenerateVolumesButtonLabel();
        } else {
          refreshPreservedAnalyzeVolumeDisplay();
        }
      } else {
        pendingDecodedVolumeRemap = null;
        syncManualVolumeScatterHighlight();
        scheduleTrajGlyphOverlaySync();
      }
      if (manualInterpolatedCatalogActive()) {
        setManualInterpolatedTrajectoryStatus();
      } else if (!trajectoryChimeraxJobInFlight()) {
        setTrajStatus("Manual selection ready.", false);
      }
      trajectoryVolumeDisplayReorderPending = false;
      ingestManualCustomPlotRowsFromTrajectoryResponse(res, {
        preserveDirectLineXY: preserveDirectLineXY
      });
      if (densifyPromotedToOther) {
        scheduleManualParticleSetPickerRefresh();
      }
      snapVolumeFocusToActiveTick(lastDisplayedVolumeFocusIndex);
    } else if (anchorKmeansVolumeIds.length >= 2 || manualSelectedVolIds.length >= 2) {
      if (finishAnchorPathOrderVolumePreserveIfPending()) {
        syncManualVolumeScatterHighlight();
        scheduleTrajGlyphOverlaySync();
        setTrajStatus("Anchor path and volumes ready.", false);
      } else if (refreshPreservedAnalyzeVolumeDisplay()) {
        setTrajStatus("Anchor path and volumes ready.", false);
      } else if (deferManualWaypointVolumeRerender()) {
        syncTrajectoryVolumeChrome();
        syncTrajVolBackendChrome();
        prepareDeferredCatalogVolumeChrome();
        updateGenerateVolumesButtonLabel();
      } else {
        syncTrajectoryVolumeChrome();
        syncTrajVolBackendChrome();
        syncAnalyzeVolumeDisplay();
      }
    } else {
      finishAnchorPathOrderVolumePreserveIfPending();
      onTrajectoryPathCoordsReady();
    }
    syncTrajReverseButton();
  }

  function makeLinearEditablePath(firstPt, lastPt, nPoints) {
    return CryoTrajectoryPath.linearXYFromEndpoints(
      firstPt,
      lastPt,
      Math.max(2, parseInt(nPoints, 10) || DEFAULT_DIRECT_TRAJ_N_POINTS)
    );
  }

  function currentTrajectoryPathXY(fallbackCount) {
    if (editableTrajXY && editableTrajXY.length >= 2) {
      return editableTrajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    }
    if (hasAnchorIndices() && anchorTrajXY && anchorTrajXY.length >= 2) {
      return anchorTrajXY.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    }
    var endpoints = currentTrajectoryEndpoints();
    if (endpoints) {
      var n = Math.max(2, parseInt(fallbackCount, 10) || currentVolumeCount());
      return makeLinearEditablePath(endpoints.start, endpoints.end, n);
    }
    return null;
  }

  function resampleTrajectoryPath(path, newCount) {
    if (!path || path.length < 2) return null;
    newCount = Math.max(2, parseInt(newCount, 10) || DEFAULT_DIRECT_TRAJ_N_POINTS);
    if (path.length === newCount) {
      return path.map(function(p) { return [Number(p[0]), Number(p[1])]; });
    }
    var segLens = [0];
    var total = 0;
    for (var i = 1; i < path.length; i++) {
      var dx = Number(path[i][0]) - Number(path[i - 1][0]);
      var dy = Number(path[i][1]) - Number(path[i - 1][1]);
      total += Math.hypot(dx, dy);
      segLens.push(total);
    }
    if (!(total > 0)) {
      return makeLinearEditablePath(path[0], path[path.length - 1], newCount);
    }
    var out = [];
    for (var j = 0; j < newCount; j++) {
      var target = (newCount <= 1) ? 0 : (j / (newCount - 1)) * total;
      var seg = 0;
      while (seg < segLens.length - 1 && segLens[seg + 1] < target) seg++;
      if (seg >= path.length - 1) {
        out.push([Number(path[path.length - 1][0]), Number(path[path.length - 1][1])]);
        continue;
      }
      var segStart = segLens[seg];
      var segEnd = segLens[seg + 1];
      var t = segEnd > segStart ? (target - segStart) / (segEnd - segStart) : 0;
      var x0 = Number(path[seg][0]), y0 = Number(path[seg][1]);
      var x1 = Number(path[seg + 1][0]), y1 = Number(path[seg + 1][1]);
      out.push([x0 + t * (x1 - x0), y0 + t * (y1 - y0)]);
    }
    return out;
  }

  function applyResampledTrajectoryPath(newCount) {
    var path = currentTrajectoryPathXY(newCount);
    if (!path || path.length < 2) return false;
    // Stamp latent XY / path_t onto VolumeState *and* legacy payloads before the
    // polyline length changes so densify can remap decoded interiors by geometry.
    if (editableTrajXY && editableTrajXY.length >= 2) {
      stampTrajectoryVolumeGeometryOntoPath(editableTrajXY);
    }
    var resampled = resampleTrajectoryPath(path, newCount);
    if (!resampled || resampled.length < 2) return false;
    editableTrajXY = resampled;
    startXY = resampled[0].slice();
    endXY = resampled[resampled.length - 1].slice();
    manualInterpTrajectoryCount = resampled.length;
    lastLatentTrajectoryPointCount = resampled.length;
    // Stale nearest particle rows must not keep slider ticks at the old count.
    if (trajectoryMode !== "nearest"
        || !trajPlotRows
        || trajPlotRows.length !== resampled.length) {
      trajPlotRows = null;
    }
    // Keep path object's editable polyline in lockstep with page state so
    // getVolumeSlotIds / sampleCount see the new length immediately.
    var trajPath = activeTrajectoryPath();
    if (trajPath && typeof trajPath.setEditableXY === "function") {
      trajPath.setEditableXY(resampled);
    }
    if (trajPath && typeof trajPath.setInterpolatedCount === "function") {
      trajPath.setInterpolatedCount(resampled.length);
    }
    return true;
  }

  function currentTrajectoryEndpoints() {
    if (editableTrajXY && editableTrajXY.length >= 2) {
      return {
        start: editableTrajXY[0].slice(),
        end: editableTrajXY[editableTrajXY.length - 1].slice()
      };
    }
    if (startXY && endXY) {
      return { start: startXY.slice(), end: endXY.slice() };
    }
    return null;
  }

  function resetDirectTraversalFromCurrentEndpoints() {
    var endpoints = currentTrajectoryEndpoints();
    if (!endpoints) return false;
    var path = activeTrajectoryPath();
    if (path
        && typeof path.setEndpoints === "function"
        && typeof path.buildLinearPath === "function") {
      path.setEndpoints(endpoints.start, endpoints.end);
      return !!path.buildLinearPath(currentNPoints());
    }
    var linearPath = makeLinearEditablePath(
      endpoints.start,
      endpoints.end,
      currentNPoints()
    );
    if (!linearPath || linearPath.length < 2) return false;
    startXY = linearPath[0].slice();
    endXY = linearPath[linearPath.length - 1].slice();
    editableTrajXY = linearPath;
    return true;
  }

  function preservedManualPathPointCount() {
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY.length;
    if (trajPlotRows && trajPlotRows.length >= 2) return trajPlotRows.length;
    if (manualInterpTrajectoryCount >= 2) return manualInterpTrajectoryCount;
    var vc = currentVolumeCount();
    return vc >= 2 ? vc : 0;
  }

  function applyPreservedScatterDirectPath(endpoints, pathPointCount, endpointVolumeIds) {
    if (!endpoints || !endpoints.start || !endpoints.end) return false;
    var n = Math.max(2, parseInt(pathPointCount, 10) || 0);
    nPointsEl.value = String(n);
    syncPointsSelectorRange();
    startXY = endpoints.start.slice();
    endXY = endpoints.end.slice();
    if (!resetDirectTraversalFromCurrentEndpoints()) return false;
    if (endpointVolumeIds && endpointVolumeIds.length >= 2) {
      directEndpointVolumeIds = endpointVolumeIds.slice();
    }
    return true;
  }

  /* ── Mode toggle (also refreshes latent z via coords API) ── */
  function setMode(mode) {
    var prevMode = trajectoryMode;
    if (mode === "manual") {
      enterManualMode(prevMode);
      return;
    }
    if (mode !== "direct") return;
    if (isManualTraversalMode()) {
      // Direct-trace opens on direct interpolation when both axes are PC*/z*;
      // otherwise snap-to-nearest is mandatory (interpolation disabled).
      var enterMode = directTraversalAllowedForAxes(sx.value, sy.value)
        ? "direct"
        : "nearest";
      leaveManualForScatterMode(enterMode);
      return;
    }
    trajModeDirectRadio.checked = true;
    trajModeManualRadio.checked = false;
    syncTraversalAltButtons();
  }
  document.querySelectorAll('input[name="traj-mode"]').forEach(function(radio) {
    radio.addEventListener("change", function() {
      if (!radio.checked) return;
      setMode(radio.value);
    });
  });
  document.querySelectorAll('input[name="traj-scatter-interp"]').forEach(function(radio) {
    radio.addEventListener("change", function() {
      if (!radio.checked) return;
      setScatterInterpolationMode(radio.value);
    });
  });
  btnTrajManualVolume.addEventListener("click", function() {
    if (trajectoryAddPointsBusy()) return;
    setManualInterpolationMode("volume");
  });
  btnTrajManualGraph.addEventListener("click", function() {
    if (trajectoryAddPointsBusy()) return;
    setManualInterpolationMode("graph");
  });
  btnGenerateVolumesEl.addEventListener("click", function() {
    reconcileChimeraxRenderingFlag();
    if (trajectoryVolumeActionBusy()) return;
    if (!decodeRenderVolumesActionEnabled()) return;
    requestDecodeAndRenderVolumes();
  });
  btnSaveVolumesEl.addEventListener("click", function() {
    if (btnSaveVolumesEl.disabled) return;
    saveTrajectoryVolumes();
  });
  btnSaveZpathAs.addEventListener("click", function() {
    if (!lastZPathTxt) return;
    fbSaveName.value = "z-path.txt";
    openFileBrowser("", "save-zpath");
  });
  btnSaveZpathWorkdir.addEventListener("click", function() {
    if (!lastZPathTxt) return;
    fetch(pageCfg.urls.apiTrajectorySaveZpath, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ z_path_txt: lastZPathTxt })
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          setTrajFailure(res.j.error || "Could not save z-path.txt.");
          return;
        }
        var p = res.j.path || (expWorkdir ? expWorkdir + "/z-path.txt" : "z-path.txt");
        setTrajStatus("Saved " + p, false);
      })
      .catch(function(err) {
        console.error(err);
        setTrajStatus("Save failed.", false);
      });
  });

  function existingTrajectoryPlotRowsForAppend() {
    var seen = {};
    var out = [];
    function pushRows(rows) {
      (rows || []).forEach(function(row) {
        row = Number(row);
        if (!Number.isFinite(row) || row < 0 || seen[row]) return;
        seen[row] = true;
        out.push(row);
      });
    }
    if (isManualTraversalMode() || directTraceTraversalMode()) {
      pushRows(manualCatalogSelectedPlotRows());
      pushRows(manualActiveCustomPlotRows);
    }
    if (directTraceTraversalMode()) {
      pushRows(directTraceLivePlotRowsForAppend());
    }
    pushRows(anchorIndicesActive);
    if (trajPlotRows && trajPlotRows.length) {
      pushRows(trajPlotRows);
    }
    return out;
  }

  function directTraceLivePlotRowsForAppend() {
    if (!directTraceTraversalMode()) {
      return [];
    }
    var path = activeTrajectoryPath();
    if (!path || path.kind !== "direct" || typeof path._livePathRowsAndXY !== "function") {
      return [];
    }
    var live = path._livePathRowsAndXY();
    if (live && live.rows && live.rows.length >= 2) return live.rows.slice();
    return [];
  }

  function finishRandomPlotRowAppendUi(opts) {
    opts = opts || {};
    expandManualVolumeDisplayAfterWaypointAppend({
      priorSnapshot: opts.priorSnapshot || null
    });
    syncTraversalAltButtons();
    syncAnchorPathOrderUI();
    syncTrajReverseButton();
    updateGenerateVolumesButtonLabel();
    redrawTrajectoryOverlay();
    scheduleTrajGlyphOverlaySync();
    refreshTrajectoryZPanel();
    // Session append registers Other with skipPickerRebuild; refresh here for
    // choose-waypoints, direct-trace, and snap-to-nearest densify paths.
    scheduleManualParticleSetPickerRefresh();
  }

  function appendRandomPlotRowsToTrajectory(addedRows) {
    addedRows = (addedRows || []).map(Number).filter(function(row) {
      return Number.isFinite(row) && row >= 0;
    });
    if (!addedRows.length) return false;
    ensureExistingWaypointsTrackedBeforeRandomAppend();
    resetAnchorPathOrderToDefault();

    var selectionDriven = isManualTraversalMode() || directTraceTraversalMode();
    var preAppendVolumeSnapshot = null;
    if (selectionDriven) {
      var snapImgs = [];
      if (volumePayload() && Array.isArray(volumeImages())) {
        snapImgs = volumeImages().slice();
      } else if (Array.isArray(trajVolDisplay.chimeraxImages)) {
        snapImgs = trajVolDisplay.chimeraxImages.slice();
      }
      preAppendVolumeSnapshot = {
        ids: (volumeDisplayIds() || []).slice(),
        vols: (volumeSlots() || []).slice(),
        imgs: snapImgs,
        // Direct-trace append keeps the current points in front and adds the
        // new indices after them. Slot ids change (catalog / empty interiors
        // become particle ids), so the later rematch must copy media by
        // position for that prefix, not only by id.
        preservePrefix: directTraceTraversalMode() && !isManualTraversalMode()
      };
    }

    if (selectionDriven) {
      var session = activeTrajectorySession();
      if (!session) {
        session = ensureTrajectorySession();
      }
      if (session) {
        // Silent append: mutation already rebuilds waypoints + aligns slots.
        // Seed Session from the compact catalog first so alignToIds rematches
        // PC volumes and only Other slots stay undecoded (Decode 10, not 20).
        if (isManualTraversalMode()) {
          resetManualInterpolationArmed();
        }
        var appended = session.appendPlotRows(addedRows, { silent: true });
        if (!appended || !appended.ok) return false;
        // Safety net: if rebuild still left geometry empty, repair from overrides
        // then fall back to a server coords refresh.
        if ((!anchorTrajXY || anchorTrajXY.length < 2)
            && anchorIndicesActive && anchorIndicesActive.length >= 2) {
          var repaired = manualPathXYForOrderedAnchorRows(anchorIndicesActive);
          if (repaired && repaired.length === anchorIndicesActive.length) {
            anchorTrajXY = repaired;
          }
        }
        finishRandomPlotRowAppendUi({
          priorSnapshot: preAppendVolumeSnapshot,
          session: session
        });
        if ((!anchorTrajXY || anchorTrajXY.length < 2)
            && (!editableTrajXY || editableTrajXY.length < 2)) {
          fetchTrajectoryCoords({ preserveGeneratedVolumes: true });
        }
        return true;
      }
      if (directTraceTraversalMode()) {
        var directPath = activeTrajectoryPath();
        if (directPath && typeof directPath.appendParticleRows === "function") {
          mergeManualCustomPlotRows(addedRows, {
            activate: true,
            activateNewOnly: true,
            skipPickerRebuild: true
          });
          var directResult = directPath.appendParticleRows(addedRows);
          if (directResult && directResult.ok) {
            finishRandomPlotRowAppendUi({ priorSnapshot: preAppendVolumeSnapshot });
            return true;
          }
          if (directResult && directResult.useRebuild
              && typeof directPath.rebuildFromSelection === "function") {
            directPath.rebuildFromSelection({ force: true });
            finishRandomPlotRowAppendUi({ priorSnapshot: preAppendVolumeSnapshot });
            return true;
          }
        }
      }
    }

    if (directTraceTraversalMode()) {
      return false;
    }

    var existing = existingTrajectoryPlotRowsForAppend();
    var combined = existing.slice();
    var seen = {};
    for (var ei = 0; ei < combined.length; ei++) seen[combined[ei]] = true;
    for (var ai = 0; ai < addedRows.length; ai++) {
      if (seen[addedRows[ai]]) continue;
      seen[addedRows[ai]] = true;
      combined.push(addedRows[ai]);
    }
    if (combined.length < 2) {
      setTrajStatus("Need at least two indices for a trajectory.", false);
      return false;
    }
    anchorIndicesActive = combined.slice();
    anchorTrajXY = null;
    editableTrajXY = null;
    trajPlotRows = null;
    setNPointsDisabled("path", false);
    setTrajectoryModesLockedForAnchors(true);
    updateGenerateVolumesButtonLabel();
    syncAnchorIndicesUI();
    fetchTrajectoryCoords();
    return true;
  }

  function addRandomIndicesToTrajectory() {
    if (trajectoryAddPointsBusy()) return;
    closeFileBrowser();
    var existing = existingTrajectoryPlotRowsForAppend();
    setTrajStatus("Sampling random indices\u2026", false);
    var body = {
      count: 10,
      exclude_indices: existing
    };
    if (sx && sx.value) body.x = sx.value;
    if (sy && sy.value) body.y = sy.value;
    fetch(pageCfg.urls.apiTrajectoryRandomIndices, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body)
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          setTrajFailure((res.j && res.j.error) || "Random indices failed.");
          return;
        }
        var added = (res.j.indices || res.j.anchor_indices || []).map(Number).filter(function(row) {
          return Number.isFinite(row) && row >= 0 && existing.indexOf(row) < 0;
        });
        if (!added.length) {
          setTrajStatus("No unused particle indices available to add.", false);
          return;
        }
        // Cache server XY for indices that may be absent from the scatter subsample
        // so rebuildFromSelection / path overlays can resolve coordinates.
        if (res.j.xy && res.j.xy.length === (res.j.indices || res.j.anchor_indices || []).length) {
          var rawIdx = (res.j.indices || res.j.anchor_indices || []).map(Number);
          rememberPlotRowXYList(rawIdx, res.j.xy);
        } else if (res.j.xy && res.j.xy.length === added.length) {
          rememberPlotRowXYList(added, res.j.xy);
        }
        if (!appendRandomPlotRowsToTrajectory(added)) return;
        var noun = added.length === 1 ? "index" : "indices";
        setTrajStatus("Added " + added.length + " random " + noun + " to the trajectory.", false);
      })
      .catch(function(err) {
        console.error(err);
        setTrajStatus("Random indices request failed.", false);
      });
  }

  function closeTrajAnchorManualModal() {
    CryoDashModal.close(trajAnchorManualModal, { restoreFocus: btnAnchorManualOpen });
  }

  function openTrajAnchorManualModal() {
    CryoDashModal.open(trajAnchorManualModal, { focusEl: anchorIndicesManualEl });
  }

  function parseManualAnchorIndices(raw) {
    var txt = String(raw || "").trim();
    if (!txt) return [];
    txt = txt.replace(/[\[\]\(\)]/g, " ");
    var toks = txt.split(/[\s,;]+/).filter(Boolean);
    var out = [];
    for (var i = 0; i < toks.length; i++) {
      var t = toks[i];
      if (!/^-?[0-9]+$/.test(t)) return null;
      out.push(parseInt(t, 10));
    }
    return out;
  }

  // The notice a list typed again left on the error line, as the text node the line
  // shows. It is about the path as it was: the path's next change takes it off, as it
  // does the Exact notice (resetAnchorPathOrderToDefault), unless a later message is
  // there by then.
  var retypedListNotice = null;

  function forgetRetypedListNotice() {
    var el = document.getElementById("traj-error-status");
    if (retypedListNotice && el && el.firstChild === retypedListNotice) {
      el.textContent = "";
      el.hidden = true;
    }
    retypedListNotice = null;
  }

  function loadManualAnchorIndices() {
    closeFileBrowser();
    var parsed = parseManualAnchorIndices(anchorIndicesManualEl.value);
    if (!parsed || parsed.length < 2) {
      setTrajStatus("Enter at least two integer anchor indices (comma or space separated).", false);
      return;
    }
    // Waypoint tab, beside a particle set: particles all on the path already (active in
    // Other) leave it as it is. Made the path alone, they no longer matched the slider,
    // which kept the set's positions: a decode asked for positions the path did not
    // have, or the volumes were shown at other positions. The error line says why the
    // list typed (in another order, or only some of them) changed nothing.
    var allOnThePath = parsed.every(function(row) {
      return manualActiveCustomPlotRows.indexOf(row) >= 0;
    });
    if (isManualTraversalMode() && manualSelectedVolIds.length && allOnThePath) {
      closeTrajAnchorManualModal();
      setTrajStatus("These particles are already on the path: typing them again cannot "
        + "reorder or remove them; use the visit order or the Other row.", false);
      var errorLine = document.getElementById("traj-error-status");
      retypedListNotice = errorLine && !errorLine.hidden ? errorLine.firstChild : null;
      return;
    }
    resetAnchorPathOrderToDefault();
    anchorIndicesActive = parsed.slice();
    rememberTypedAnchorOrder(parsed);
    anchorTrajXY = null;
    if (isManualTraversalMode()) {
      registerManualCustomPlotRows(parsed.slice(), true);
    } else {
      // The typed particles replace the path: its volume slots start empty.
      // Left in place, the previous path's slots (e.g. PC1 images carried into
      // the direct tab) were read by position and made it look decoded.
      syncPathOwnedVolumeSlots({ replace: true, preview: false, restoreHeap: false });
      // So does the viewer: a partial decode takes the images it shows, by position,
      // as those of the slots it does not decode (a k-means centre's, rendered from
      // its file), and the old path's image there would look rendered.
      trajVolDisplay.loadPayload({ volumes: [], images: [], expectedVolumeCount: null });
    }
    setNPointsDisabled("path", false);
    manualSnapNPointsEl.disabled = false;
    manualGraphNPointsEl.disabled = false;
    if (currentAnchorTraversalMode() === "direct") {
      manualSnapNPointsEl.value = String(DEFAULT_MANUAL_TRAJ_N_POINTS);
    }
    setTrajectoryModesLockedForAnchors(true);
    updateGenerateVolumesButtonLabel();
    syncAnchorIndicesUI();
    closeTrajAnchorManualModal();
    fetchTrajectoryCoords();
  }

  function canRecordTrajectoryGif() {
    if (gifSourceChimeraxImageCount() >= 2) return true;
    if (hasGeneratedTrajectoryVolumes()) {
      return generatedTrajectoryVolumeCount >= 2 || currentVolumeCount() >= 2;
    }
    return false;
  }

  function gifSourceChimeraxImageCount() {
    var payloads = [
      activeVolumePayload(),
      lastVolumePayload,
      volumePayload()
    ];
    for (var i = 0; i < payloads.length; i++) {
      if (!payloads[i]) continue;
      var n = chimeraxImagesFromPayload(payloads[i]).length;
      if (n) return n;
    }
    return 0;
  }

  function canIncludeScatterInTrajectoryGif() {
    return !!(gd.data && gd.data.length && gd._fullLayout);
  }

  function syncTrajGifRecordButton() {
    var ok = canRecordTrajectoryGif();
    btnRecordTrajGif.disabled = !ok;
    btnRecordTrajGif.title = ok
      ? "Assemble volume frames along the trajectory into an animated GIF."
      : "Select and render at least two trajectory volumes first (e.g. PC1, PC2, …).";
  }

  var trajectoryVolumeDisplayReorderPending = false;

  function volumeDisplaySlotCount(payload) {
    var n = 0;
    if (payload) {
      var expected = payload.expected_volume_count != null
        ? Math.floor(Number(payload.expected_volume_count))
        : (payload.expectedVolumeCount != null
          ? Math.floor(Number(payload.expectedVolumeCount))
          : 0);
      if (Number.isFinite(expected) && expected > 0) n = Math.max(n, expected);
      if (Array.isArray(payload.images)) n = Math.max(n, payload.images.length);
      if (Array.isArray(payload.volumes)) n = Math.max(n, payload.volumes.length);
    }
    if (trajVolDisplay.expectedVolumeCount != null) {
      var fromDisplay = Math.floor(Number(trajVolDisplay.expectedVolumeCount));
      if (Number.isFinite(fromDisplay) && fromDisplay > 0) n = Math.max(n, fromDisplay);
    }
    var navCount = Math.floor(Number(trajVolDisplay._volumeNavCount()));
    if (Number.isFinite(navCount) && navCount > 0) n = Math.max(n, navCount);
    var pathN = latentTrajectoryPointCount();
    if (Number.isFinite(pathN) && pathN > 0) n = Math.max(n, pathN);
    var curN = currentVolumeCount();
    if (Number.isFinite(curN) && curN > 0) n = Math.max(n, curN);
    return n;
  }

  function reverseTrajectoryVolumeStaleAt(n) {
    n = Math.max(0, Math.floor(Number(n)));
    if (!n) return;
    remapTrajectoryVolumeStaleAt(reversePermutation(n));
  }

  function remapTrajectoryVolumeStaleAt(perm) {
    if (!perm || perm.length < 2) return;
    var remapped = CryoDirectTraceUiState.remapIndexFlags(directTraceUi.staleAt(), perm);
    replaceTrajVolumeStaleMap(remapped);
  }

  function remapCacheSlotIndices(indices, perm) {
    if (!Array.isArray(indices) || !indices.length || !perm || !perm.length) return indices;
    var n = perm.length;
    return indices.map(function(idx) {
      idx = Math.floor(Number(idx));
      if (!Number.isFinite(idx) || idx < 0 || idx >= n) return idx;
      for (var di = 0; di < n; di++) {
        if (perm[di] === idx) return di;
      }
      return idx;
    });
  }

  function permutationFromListReorder(oldList, newList) {
    if (!oldList || !newList || oldList.length !== newList.length || oldList.length < 2) return null;
    var n = oldList.length;
    var key = function(v) { return String(v); };
    var oldSorted = oldList.map(key).sort().join("\u0000");
    var newSorted = newList.map(key).sort().join("\u0000");
    if (oldSorted !== newSorted) return null;
    var used = {};
    var perm = new Array(n);
    for (var i = 0; i < n; i++) {
      var want = key(newList[i]);
      var src = -1;
      for (var j = 0; j < n; j++) {
        if (used[j]) continue;
        if (key(oldList[j]) === want) {
          src = j;
          break;
        }
      }
      if (src < 0) return null;
      used[src] = true;
      perm[i] = src;
    }
    return perm;
  }

  function snapshotVolumeDisplayPayload(payload) {
    if (!payload) return null;
    return {
      volumes: payload.volumes ? payload.volumes.slice() : [],
      images: payload.images ? payload.images.slice() : [],
      ids: payload.ids ? payload.ids.slice() : [],
      expectedVolumeCount: payload.expectedVolumeCount != null
        ? payload.expectedVolumeCount
        : payload.expected_volume_count
    };
  }

  function volumeDisplaySlotContentKey(payload, idx) {
    if (!payload) return "";
    if (payload.ids && payload.ids[idx]) return "id:" + String(payload.ids[idx]);
    if (payload.images && payload.images[idx]) {
      var img = normalizeChimeraxImageB64(payload.images[idx]);
      if (img) return "img:" + String(img).slice(0, 48);
    }
    if (payload.volumes && payload.volumes[idx] && payload.volumes[idx].volume_b64) {
      return "vol:" + String(payload.volumes[idx].volume_b64).slice(0, 48);
    }
    return "";
  }

  function permutationFromDisplayPayloadReorder(oldPayload, newPayload) {
    var n = volumeDisplaySlotCount(oldPayload);
    if (n < 2 || n !== volumeDisplaySlotCount(newPayload)) return null;
    var perm = permutationFromNonemptyDisplaySlots(oldPayload, newPayload);
    if (perm) return perm;
    var oldKeys = new Array(n);
    var newKeys = new Array(n);
    for (var i = 0; i < n; i++) {
      oldKeys[i] = volumeDisplaySlotContentKey(oldPayload, i);
      newKeys[i] = volumeDisplaySlotContentKey(newPayload, i);
    }
    return permutationFromListReorder(oldKeys, newKeys);
  }

  function permutationFromNonemptyDisplaySlots(oldPayload, newPayload) {
    var n = volumeDisplaySlotCount(oldPayload);
    if (n < 2 || n !== volumeDisplaySlotCount(newPayload)) return null;
    var oldEntries = [];
    var newEntries = [];
    for (var i = 0; i < n; i++) {
      var oldKey = volumeDisplaySlotContentKey(oldPayload, i);
      if (oldKey) oldEntries.push({ key: oldKey, idx: i });
      var newKey = volumeDisplaySlotContentKey(newPayload, i);
      if (newKey) newEntries.push({ key: newKey, idx: i });
    }
    if (oldEntries.length < 2 || oldEntries.length !== newEntries.length) return null;
    oldEntries.sort(function(a, b) { return a.key < b.key ? -1 : (a.key > b.key ? 1 : 0); });
    newEntries.sort(function(a, b) { return a.key < b.key ? -1 : (a.key > b.key ? 1 : 0); });
    for (var k = 0; k < oldEntries.length; k++) {
      if (oldEntries[k].key !== newEntries[k].key) return null;
    }
    var perm = new Array(n);
    for (var j = 0; j < n; j++) perm[j] = j;
    for (var m = 0; m < oldEntries.length; m++) {
      perm[newEntries[m].idx] = oldEntries[m].idx;
    }
    return perm;
  }

  function mapFocusIndexForPermutation(perm, prevFocus) {
    if (!perm || !perm.length) return null;
    if (!Number.isFinite(Number(prevFocus)) || prevFocus < 0 || prevFocus >= perm.length) return null;
    for (var fi = 0; fi < perm.length; fi++) {
      if (perm[fi] === prevFocus) return fi;
    }
    return null;
  }

  function shouldPreserveVolumesOnPathOrderChange() {
    if (hasGeneratedTrajectoryVolumes()) return true;
    if (trajectoryHasDisplayableVolumes()) {
      return true;
    }
    return analyzeVolumeCatalogDisplayReady();
  }

  function shouldPreserveTrajectoryVolumesOnCoordsFetch(opts) {
    opts = opts || {};
    if (opts.preserveGeneratedVolumes) return true;
    if (opts.anchorPathOrderChange && shouldPreserveVolumesOnPathOrderChange()) return true;
    return false;
  }

  var anchorPathOrderVolumeSnapshot = null;
  var anchorPathOrderVolumeRestoreSnap = null;

  function copyPathXY(xy) {
    if (!xy || xy.length < 2) return [];
    return xy.map(function(p) {
      return p && p.length >= 2 ? [Number(p[0]), Number(p[1])] : null;
    });
  }

  function liveTrajectoryPathXY() {
    var xy = activeTrajectoryPathXY();
    if (xy && xy.length >= 2) return xy;
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY;
    if (editableTrajXY && editableTrajXY.length >= 2) return editableTrajXY;
    return null;
  }

  function beginAnchorPathOrderVolumePreserve() {
    anchorPathOrderVolumeSnapshot = null;
    if (!shouldPreserveVolumesOnPathOrderChange()) return;
    trajectoryVolumeDisplayReorderPending = true;
    anchorPathOrderVolumeSnapshot = {
      volIds: isManualTraversalMode() ? manualSelectedVolIds.slice() : [],
      anchorRows: anchorIndicesActive ? anchorIndicesActive.slice() : [],
      kmeansVolIds: anchorKmeansVolumeIds.slice(),
      displayPayload: snapshotVolumeDisplayPayload(lastVolumePayload || volumePayload()),
      pathXY: copyPathXY(liveTrajectoryPathXY())
    };
  }

  function reorderVolumePayloadInMemory(perm) {
    if (!perm || perm.length < 2) return false;
    var displayPayload = lastVolumePayload || volumePayload();
    var focusN = volumeDisplaySlotCount(displayPayload);
    if (focusN < 2 || perm.length !== focusN) return false;
    if (!hasGeneratedTrajectoryVolumes() && !analyzeVolumeCatalogDisplayReady()
        && !(trajectoryHasDisplayableVolumes())) {
      return false;
    }
    var prevFocus = currentVolumeFocusIndex();
    var vs = volumeState();
    var subsetTrackedOnVolume = vs && typeof vs.subsetSlotIndices === "function"
      && vs.subsetSlotIndices() && vs.subsetSlotIndices().length;
    if (vs && vs.slotCount() === focusN && typeof vs.permute === "function") {
      vs.permute(perm);
      syncVolumeCacheFromSession(vs.snapshot());
      if (hasGeneratedTrajectoryVolumes() || lastVolumePayload) {
        assignLastVolumePayloadFromSession(vs.toPayload());
      }
      displayPayload = lastVolumePayload || vs.toPayload();
    } else {
      if (lastVolumePayload) {
        lastVolumePayload = mergeVolumePayload(reorderVolumePayloadFields(lastVolumePayload, perm));
        displayPayload = lastVolumePayload;
      }
      var curPayload = volumePayload();
      if (curPayload) {
        var reordered = reorderVolumePayloadFields(curPayload, perm);
        if (volumeSlots().length === focusN) {
          reordered.volumes = applyArrayPermutation(
            ensureSparseSlotArray(volumeSlots(), focusN),
            perm
          );
        }
        if (volumeDisplayIds().length === focusN) {
          reordered.ids = applyArrayPermutation(
            ensureSparseSlotArray(volumeDisplayIds(), focusN),
            perm
          );
        }
        commitVolumePayload(reordered);
        if (!displayPayload) displayPayload = volumePayload();
      }
    }
    // permute() already moved the volume state's slot list, and the sync above
    // copied it here. Remap the page list only when that state had none.
    if (!subsetTrackedOnVolume
        && Array.isArray(lastTrajectoryVolumeCacheSlotIndices)
        && lastTrajectoryVolumeCacheSlotIndices.length) {
      lastTrajectoryVolumeCacheSlotIndices = remapCacheSlotIndices(
        lastTrajectoryVolumeCacheSlotIndices,
        perm
      );
    }
    remapTrajectoryVolumeStaleAt(perm);
    applyVolumeDisplayReorder(perm, displayPayload, prevFocus);
    return true;
  }

  function reorderManualInterpolatedVolumesForAnchorPermutation(snap) {
    if (!snap || !volumePayload() || !manualInterpolatedCatalogActive()) return false;
    var oldIds = snap.volIds;
    var newIds = manualSelectedVolIds;
    if (oldIds.length < 2 || oldIds.length !== newIds.length) return false;
    var anchorPerm = permutationFromListReorder(oldIds, newIds);
    if (!anchorPerm) return false;
    var nAnchors = oldIds.length;
    var nPoints = currentNPoints();
    var pathLen = volumeDisplaySlotCount(snap.displayPayload || volumePayload());
    var snapPayload = snap.displayPayload || volumePayload();
    var compact = compactManualAnchorVolumesFromSnapshot(snapPayload, nAnchors, nPoints, pathLen);
    var newCompactVols = applyArrayPermutation(
      ensureSparseSlotArray(compact.volumes, nAnchors),
      anchorPerm
    );
    var newCompactImgs = applyArrayPermutation(
      ensureSparseSlotArray(compact.images, nAnchors),
      anchorPerm
    );
    var seeded;
    if (pathLen > nAnchors) {
      seeded = seedManualSnappedPathDisplaySlots(
        newCompactVols,
        newCompactImgs,
        nAnchors,
        nPoints,
        pathLen
      );
    } else {
      seeded = seedManualInterpolatedDisplaySlots(newCompactVols, newCompactImgs, nAnchors, nPoints);
    }
    var nextCount = seeded.expectedVolumeCount || seeded.volumes.length;
    if (pathLen >= 2 && nextCount !== pathLen) return false;
    var targetPayload = {
      volumes: seeded.volumes,
      images: seeded.images,
      ids: seeded.ids && seeded.ids.length === nextCount
        ? seeded.ids.slice()
        : buildExpandedManualVolumeDisplayIds(nAnchors, nPoints),
      expectedVolumeCount: nextCount
    };
    commitVolumePayload(targetPayload, { clearStale: true });
    applyManualInterpolatedVolumeSliderDisplay();
    return true;
  }

  function xyWithinLatentTolerance(a, b) {
    if (!a || !b || a.length < 2 || b.length < 2) return false;
    var dx = Number(a[0]) - Number(b[0]);
    var dy = Number(a[1]) - Number(b[1]);
    var maxAbs = Math.max(
      Math.abs(Number(a[0])), Math.abs(Number(a[1])),
      Math.abs(Number(b[0])), Math.abs(Number(b[1]))
    );
    var atol = maxAbs >= 100 ? 5e-3 : 5e-4;
    return dx * dx + dy * dy <= atol * atol;
  }

  /**
   * Inexact / Exact moves points. Decoded media stays with the point it was
   * made for, matched by latent coordinates, instead of being dropped because
   * the slot id changed.
   */
  function rematchPreservedVolumesByPathXY(snap) {
    if (!snap || !snap.displayPayload || !snap.pathXY || snap.pathXY.length < 2) return false;
    var newXY = liveTrajectoryPathXY();
    if (!newXY || newXY.length < 2) return false;
    var oldXY = snap.pathXY;
    var oldVols = snap.displayPayload.volumes || [];
    var oldImgs = snap.displayPayload.images || [];
    var oldIds = snap.displayPayload.ids || [];
    var n = newXY.length;
    var used = {};
    var vols = new Array(n);
    var imgs = new Array(n);
    var ids = new Array(n);
    var placed = [];
    for (var j = 0; j < n; j++) {
      vols[j] = null;
      imgs[j] = null;
      ids[j] = null;
      var best = -1;
      for (var i = 0; i < oldXY.length; i++) {
        if (used[i]) continue;
        if (!xyWithinLatentTolerance(oldXY[i], newXY[j])) continue;
        var candidate = oldVols[i];
        var hasMedia = (candidate && (candidate.volume_b64 || candidate.decoded === true))
          || !!oldImgs[i];
        if (!hasMedia) continue;
        best = i;
        break;
      }
      if (best < 0) continue;
      used[best] = true;
      if (oldVols[best] && (oldVols[best].volume_b64 || oldVols[best].decoded === true)) {
        vols[j] = oldVols[best];
      }
      if (oldImgs[best]) imgs[j] = oldImgs[best];
      ids[j] = oldIds[best] || null;
      placed.push(j);
    }
    if (!placed.length) return false;
    var curIds = volumeDisplayIds() || [];
    if (curIds.length === n) {
      for (var k = 0; k < n; k++) {
        if (!ids[k] && curIds[k]) ids[k] = curIds[k];
      }
    }
    var session = activeTrajectorySession();
    var sessionVols = session && session.volumes ? session.volumes() : null;
    if (sessionVols && typeof sessionVols.replaceSlots === "function") {
      sessionVols.replaceSlots(ids, vols, imgs, newXY);
      if (typeof sessionVols.setGenerated === "function") {
        var cacheId = sessionVols.cacheId ? sessionVols.cacheId() : "";
        sessionVols.setGenerated(true, cacheId || lastTrajectoryVolumeCacheId || "");
      }
      if (typeof session.syncVolumeCache === "function") session.syncVolumeCache();
    }
    commitVolumePayload({
      volumes: vols,
      images: imgs,
      ids: ids,
      expectedVolumeCount: n
    }, { ready: true });
    trajVolDisplay.volumes = vols.slice();
    trajVolDisplay.chimeraxImages = imgs.slice();
    trajVolDisplay.expectedVolumeCount = n;
    directTraceUi.clearInvalidationAtIndices(placed);
    bindDirectTraceInvalidationAliases();
    for (var pi = 0; pi < placed.length; pi++) delete trajVolumeStaleAt[placed[pi]];
    syncManualVolumeSliderTickLabels();
    updateGenerateVolumesButtonLabel();
    return true;
  }

  function replayAnchorPathOrderVolumeRestore() {
    var snap = anchorPathOrderVolumeRestoreSnap;
    anchorPathOrderVolumeRestoreSnap = null;
    if (!snap) return false;
    return rematchPreservedVolumesByPathXY(snap);
  }

  function completeAnchorPathOrderVolumePreserve(opts) {
    opts = opts || {};
    var snap = anchorPathOrderVolumeSnapshot;
    anchorPathOrderVolumeSnapshot = null;
    if (!trajectoryVolumeDisplayReorderPending) return false;
    var skipFullRerender = !!snap;
    var applied = false;
    if (isManualTraversalMode() && snap && snap.volIds.length >= 2) {
      var volPerm = permutationFromListReorder(snap.volIds, manualSelectedVolIds);
      if (volPerm) {
        var compactDisplayN = volumeDisplaySlotCount(lastVolumePayload || volumePayload());
        if (compactDisplayN === volPerm.length) {
          applied = reorderVolumePayloadInMemory(volPerm) || applied;
        }
      }
    }
    if (!applied && snap && snap.kmeansVolIds.length >= 2
        && anchorKmeansVolumeIds.length === snap.kmeansVolIds.length) {
      var kmPerm = permutationFromListReorder(snap.kmeansVolIds, anchorKmeansVolumeIds);
      if (kmPerm && volumeDisplayIds().length === kmPerm.length) {
        applied = reorderVolumePayloadInMemory(kmPerm) || applied;
      }
    }
    if (!applied && snap && snap.anchorRows.length >= 2 && anchorIndicesActive
        && snap.anchorRows.length === anchorIndicesActive.length) {
      var rowPerm = permutationFromListReorder(snap.anchorRows, anchorIndicesActive);
      if (rowPerm && rowPerm.length === volumeDisplaySlotCount(lastVolumePayload || volumePayload())) {
        applied = reorderVolumePayloadInMemory(rowPerm) || applied;
      }
    }
    if (!applied && snap && manualInterpolatedCatalogActive()) {
      applied = reorderManualInterpolatedVolumesForAnchorPermutation(snap) || applied;
    }
    if (!applied && snap && snap.displayPayload) {
      var payloadPerm = permutationFromDisplayPayloadReorder(
        snap.displayPayload,
        lastVolumePayload || volumePayload()
      );
      if (payloadPerm) applied = reorderVolumePayloadInMemory(payloadPerm) || applied;
    }
    if (!applied && snap) {
      applied = rematchPreservedVolumesByPathXY(snap) || applied;
    }
    if (opts.restoreAfterChrome && snap) anchorPathOrderVolumeRestoreSnap = snap;
    trajectoryVolumeDisplayReorderPending = false;
    return skipFullRerender || applied;
  }

  function finishAnchorPathOrderVolumePreserveIfPending(opts) {
    if (!trajectoryVolumeDisplayReorderPending) return false;
    return completeAnchorPathOrderVolumePreserve(opts);
  }

  function reorderVolumePayloadFields(payload, perm) {
    if (!payload || !perm || perm.length < 2) return payload;
    var n = perm.length;
    var out = Object.assign({}, payload);
    if (out.volumes) {
      out.volumes = applyArrayPermutation(ensureSparseSlotArray(out.volumes, n), perm).map(function(vol, i) {
        if (!vol || typeof vol !== "object") return vol;
        return Object.assign({}, vol, { index: i });
      });
    }
    if (out.images) {
      out.images = applyArrayPermutation(ensureSparseSlotArray(out.images, n), perm);
    }
    if (out.ids) {
      out.ids = applyArrayPermutation(ensureSparseSlotArray(out.ids, n), perm);
    }
    if (out.slots) {
      out.slots = applyArrayPermutation(ensureSparseSlotArray(out.slots, n), perm);
    }
    if (out.traj_rows) {
      out.traj_rows = applyArrayPermutation(ensureSparseSlotArray(out.traj_rows, n), perm);
    }
    if (out.traj_xy) {
      out.traj_xy = applyArrayPermutation(ensureSparseSlotArray(out.traj_xy, n), perm);
    }
    if (out.traj_marker_colors) {
      out.traj_marker_colors = applyArrayPermutation(
        ensureSparseSlotArray(out.traj_marker_colors, n),
        perm
      );
    }
    if (out.expected_volume_count != null) out.expected_volume_count = n;
    if (out.expectedVolumeCount != null) out.expectedVolumeCount = n;
    return out;
  }

  function compactManualAnchorVolumesFromSnapshot(snapPayload, nAnchors, nPoints, pathLen) {
    var vols = (snapPayload && snapPayload.volumes) || [];
    var imgs = (snapPayload && snapPayload.images) || [];
    nAnchors = Math.max(0, Math.floor(Number(nAnchors)));
    nPoints = Math.max(0, parseInt(nPoints, 10) || 0);
    pathLen = Math.max(0, Math.floor(Number(pathLen)));
    var formulaN = nAnchors < 2 ? 0 : ((nAnchors - 1) * (nPoints + 1) + 1);
    if (pathLen > nAnchors && (vols.length === pathLen || (imgs && imgs.length === pathLen)
        || vols.length === formulaN || (imgs && imgs.length === formulaN))) {
      var slots = manualAnchorSlotsOnInterpolatedPath(nAnchors, nPoints);
      var cv = [];
      var ci = [];
      for (var ai = 0; ai < slots.length && ai < nAnchors; ai++) {
        var slot = slots[ai];
        cv.push(slot >= 0 && slot < vols.length ? vols[slot] : null);
        ci.push(imgs && slot >= 0 && slot < imgs.length ? imgs[slot] : null);
      }
      return { volumes: cv, images: ci };
    }
    if (vols.length === nAnchors) {
      var compactImgs = (imgs || []).slice(0, nAnchors);
      if (imgs && imgs.length > nAnchors) {
        compactImgs = compactManualAnchorVolumesAndImages([], imgs, nAnchors, nPoints, pathLen).images;
      }
      return { volumes: vols.slice(), images: compactImgs };
    }
    return compactManualAnchorVolumesAndImages(vols, imgs, nAnchors, nPoints, pathLen);
  }

  function canReverseTrajectory() {
    // Choose-waypoints: selection alone is enough (path preview may lag bootstrap).
    if (isManualTraversalMode()) return manualSelectedVolIds.length >= 2;
    if (hasAnchorIndices()) return true;
    if (editableTrajXY && editableTrajXY.length >= 2) return true;
    if (anchorTrajXY && anchorTrajXY.length >= 2) return true;
    if (trajPlotRows && trajPlotRows.length >= 2) return true;
    if (startXY && endXY) return true;
    if (latentTrajectoryPointCount() >= 2) {
      return true;
    }
    if (hasGeneratedTrajectoryVolumes() && generatedTrajectoryVolumeCount >= 2) return true;
    return false;
  }

  function syncTrajReverseButton() {
    var pathBusy = trajectoryPathRecalcBusy();
    var ok = canReverseTrajectory() && !pathBusy;
    btnReverseTraj.disabled = !ok;
    if (pathBusy && canReverseTrajectory()) {
      btnReverseTraj.title = "Unavailable while generating trajectory\u2026";
    } else if (ok) {
      btnReverseTraj.title = "Reverse traversal order (start \u2194 end and volume frame order).";
    } else {
      btnReverseTraj.title = "Set up a trajectory with at least two points or volumes first.";
    }
  }

  function zNumIdsFromText(text) {
    return String(text || "").split("\n").slice(1).map(function(line) {
      var m = String(line).match(/(PC\d+·\d+|#\d+)/);
      return m ? m[1] : "";
    }).filter(function(id) { return id; });
  }

  function reverseMultilineBody(text) {
    var lines = String(text || "").split("\n");
    if (lines.length < 2) return text;
    var head = lines[0];
    var body = lines.slice(1);
    while (body.length && body[body.length - 1] === "") body.pop();
    if (body.length < 2) return text;
    body.reverse();
    return [head].concat(body).join("\n");
  }

  function restoreReversedZPanelText(numsBefore, preBefore) {
    var beforeIds = zNumIdsFromText(numsBefore);
    if (beforeIds.length < 2) return false;
    var nowIds = zNumIdsFromText(trajZNums.textContent);
    var want = beforeIds.slice().reverse();
    var same = nowIds.length === want.length;
    for (var i = 0; same && i < want.length; i++) {
      if (nowIds[i] !== want[i]) same = false;
    }
    if (same) return false;
    trajZNums.textContent = reverseMultilineBody(numsBefore);
    if (preBefore) trajZPre.textContent = reverseMultilineBody(preBefore);
    lastZPathTxt = trajZPre.textContent;
    trajZPanel.hidden = false;
    return true;
  }

  function reverseTrajectory() {
    if (!canReverseTrajectory()) return;
    clearExactOrderNotice();

    var preserveVolumes = hasGeneratedTrajectoryVolumes();
    var session = activeTrajectorySession();

    if (isManualTraversalMode() && manualSelectedVolIds.length >= 2) {
      if (!session) {
        setTrajStatus("Trajectory session unavailable; reload the page and try again.", false);
        syncTrajReverseButton();
        return;
      }
      var preserveInterpolatedCatalog = manualInterpolatedCatalogActive() && !hasGeneratedTrajectoryVolumes();
      if (preserveInterpolatedCatalog) {
        beginAnchorPathOrderVolumePreserve();
      }
      var zNumsBeforeReverse = trajZNums.textContent;
      var zPreBeforeReverse = trajZPre.textContent;
      // A particle set alone is visited in the order of its selection (as a
      // visit order reorders it): turn the selection with the path. Otherwise
      // the reversed path's ends "differ from the defaults", the set's Render
      // is refused and the next alignment packs the slots back in set order.
      var reverseSelection = manualCompactCatalogSelectionActive();
      session.reverse();
      if (reverseSelection) manualSelectedVolIds = manualSelectedVolIds.slice().reverse();
      holdTrajectoryZPanel = true;
      try {
      refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
      buildManualPickerRows();
      if (manualInterpolationArmed()) {
        syncManualSelectionToAnchors({
          preserveOrder: true,
          forceInterp: true,
          directLine: manualDirectLineDensifyActive(),
          snapVolume: !!manualParticleSnapPathActive
        });
      } else {
        if (preserveInterpolatedCatalog) {
          syncManualInterpolatedScatterVisuals({ immediate: true });
          syncManualVolumeScatterHighlight();
        }
        redrawTrajectoryOverlay();
        scheduleTrajGlyphOverlaySync();
        trajVolDisplay.setChimeraxRendering(false);
        trajVolDisplay._syncVolumeNavChrome();
        updateGenerateVolumesButtonLabel();
      }
      // A refresh during Reverse can rewrite the point list from the catalog.
      // Turn the list that was on screen so it stays with the reversed path.
      restoreReversedZPanelText(zNumsBeforeReverse, zPreBeforeReverse);
      } finally {
        holdTrajectoryZPanel = false;
      }
      syncTrajReverseButton();
      return;
    }

    if (session) {
      var reversePathN = latentTrajectoryPointCount();
      if (reversePathN < 2 && editableTrajXY && editableTrajXY.length >= 2) {
        reversePathN = editableTrajXY.length;
      }
      session.reverse();
      // Path polyline and volume slots reverse together; restamp so path_t /
      // traj_xy match the new indices before any chrome sync remaps by geometry.
      if (editableTrajXY && editableTrajXY.length >= 2) {
        stampTrajectoryVolumeGeometryOntoPath(editableTrajXY);
      }
      if (isScatterDirectOrNearestMode() && reversePathN >= 2) {
        reverseDirectTraceInvalidationMaps(reversePathN);
      } else if (reversePathN >= 2) {
        reverseTrajectoryVolumeStaleAt(reversePathN);
      }
      refreshManualCustomPlotRowsDisplayOrderFromTrajectory();
      redrawTrajectoryOverlay();
      if (isScatterDirectOrNearestMode()) {
        syncDirectTraceVolumeChromeAfterPathMutation({
          forceExpand: true,
          redraw: false
        });
      }
      if (hasAnchorIndices() || (startXY && endXY) || (editableTrajXY && editableTrajXY.length >= 2)) {
        fetchTrajectoryCoords({ preserveGeneratedVolumes: preserveVolumes });
      }
      syncTrajReverseButton();
      return;
    }

    setTrajStatus("Trajectory session unavailable; reload the page and try again.", false);
    syncTrajReverseButton();
  }

  function syncTrajGifScatterOption() {
    var ok = canIncludeScatterInTrajectoryGif();
    trajGifIncludeScatterEl.disabled = !ok;
    trajGifIncludeScatterWrap.classList.toggle("is-disabled", !ok);
    if (!ok) trajGifIncludeScatterEl.checked = false;
  }

  function gifDataUrlToBareB64(dataUrl) {
    var i = String(dataUrl || "").indexOf(",");
    return i >= 0 ? dataUrl.slice(i + 1) : String(dataUrl || "");
  }

  function waitGifPaintFrames(n) {
    return new Promise(function(resolve) {
      var c = 0;
      function tick() {
        c++;
        if (c >= n) resolve();
        else requestAnimationFrame(tick);
      }
      requestAnimationFrame(tick);
    });
  }

  function waitTrajScatterHighlightPaint() {
    syncManualVolumeScatterHighlight();
    syncTrajGlyphOverlay();
    if (!gd.data || !gd.data[0] || gd.data[0].type !== "scattergl") {
      return waitGifPaintFrames(4);
    }
    return new Promise(function(resolve) {
      requestAnimationFrame(function() {
        requestAnimationFrame(function() {
          var dm = gd.layout && gd.layout.dragmode != null ? gd.layout.dragmode : "pan";
          var done = function() {
            waitGifPaintFrames(3).then(resolve);
          };
          try {
            var p = Plotly.relayout(gd, { dragmode: false });
            if (p && typeof p.then === "function") {
              p.then(function() { return Plotly.relayout(gd, { dragmode: dm }); })
                .then(done)
                .catch(done);
            } else {
              try { Plotly.relayout(gd, { dragmode: dm }); } catch (e2) { /* ignore */ }
              done();
            }
          } catch (e) {
            done();
          }
        });
      });
    });
  }

  function trajGifVolumeDisplayRegionRect() {
    var viewport = document.getElementById("vslice-viewport");
    var scroll = viewport && viewport.closest(".cryo-vslice-scroll");
    var shell = document.getElementById("traj-vol-aside-shell");
    var candidates = [
      viewport,
      scroll,
      shell,
      trajVolDisplay.viewportEl
    ];
    for (var i = 0; i < candidates.length; i++) {
      var el = candidates[i];
      if (!el) continue;
      var w = el.offsetWidth;
      var h = el.offsetHeight;
      if (w >= 32 && h >= 32) return { w: w, h: h };
    }
    return { w: 480, h: 480 };
  }

  function clearTrajGifScatterCaptureLocks() {
    trajGifLockedScatterSize = null;
    trajGifPlotStackMap = null;
  }

  function clearTrajGifVolumeAlignmentLocks() {
    trajGifLockedVolumeFrameBounds = null;
    trajGifLockedVolumeContentScale = null;
  }

  function enqueueTrajGifScatterCapture(task) {
    var run = trajGifScatterCaptureChain.then(function() {
      return task();
    });
    trajGifScatterCaptureChain = run.catch(function() {});
    return run;
  }

  function stashTrajGifLiveLayoutBaseline() {
    if (!trajGifLiveLayoutBaseline) {
      trajGifLiveLayoutBaseline = snapshotTrajGifScatterLayout();
    }
  }

  function restoreTrajGifLiveLayoutBaseline() {
    if (!trajGifLiveLayoutBaseline) return Promise.resolve();
    var snap = trajGifLiveLayoutBaseline;
    trajGifLiveLayoutBaseline = null;
    return restoreTrajGifScatterLayout(snap, { skipHighlight: true });
  }

  function trajGifScatterStackDims() {
    if (trajGifLockedScatterSize) return trajGifLockedScatterSize;
    return {
      w: (scatterPlotStack && scatterPlotStack.offsetWidth) || gd.offsetWidth || 640,
      h: (scatterPlotStack && scatterPlotStack.offsetHeight) || gd.offsetHeight || 480
    };
  }

  function snapshotTrajGifPlotStackMap() {
    if (!gd._fullLayout || !gd._fullLayout.xaxis || !gd._fullLayout.yaxis
        || !scatterPlotStack) {
      return null;
    }
    var plotArea = gd.querySelector(".nsewdrag");
    if (!plotArea) return null;
    var plotRect = plotArea.getBoundingClientRect();
    var stackRect = scatterPlotStack.getBoundingClientRect();
    var xr = gd._fullLayout.xaxis.range;
    var yr = gd._fullLayout.yaxis.range;
    if (!xr || xr.length < 2 || !yr || yr.length < 2) return null;
    if (xr[1] === xr[0] || yr[1] === yr[0]) return null;
    return {
      plotLeft: plotRect.left - stackRect.left,
      plotTop: plotRect.top - stackRect.top,
      plotW: plotRect.width,
      plotH: plotRect.height,
      xr: xr.slice(),
      yr: yr.slice()
    };
  }

  function ensureTrajGifPlotStackMap() {
    if (trajGifPlotStackMap) return trajGifPlotStackMap;
    trajGifPlotStackMap = snapshotTrajGifPlotStackMap();
    return trajGifPlotStackMap;
  }

  function trajGifPanelTargetSize() {
    var ref = trajGifVolumeDisplayRegionRect();
    return {
      w: Math.max(64, Math.round(ref.w * TRAJ_GIF_PANEL_SCALE)),
      h: Math.max(64, Math.round(ref.h * TRAJ_GIF_PANEL_SCALE))
    };
  }

  function trajGifStackPixelScale(exportW) {
    var dims = trajGifScatterStackDims();
    return exportW / Math.max(1, dims.w);
  }

  function trajGifPlotLayoutMetrics(exportW, exportH) {
    return {
      drawScale: trajGifStackPixelScale(exportW)
    };
  }

  function dataToTrajGifExportXY(dataX, dataY, exportW, exportH) {
    var m = trajGifPlotStackMap || ensureTrajGifPlotStackMap();
    if (m) {
      var fracX = (dataX - m.xr[0]) / (m.xr[1] - m.xr[0]);
      var fracY = (m.yr[1] - dataY) / (m.yr[1] - m.yr[0]);
      var s = trajGifStackPixelScale(exportW);
      return [
        (m.plotLeft + fracX * m.plotW) * s,
        (m.plotTop + fracY * m.plotH) * s
      ];
    }
    var pt = dataToPlotStackXY(dataX, dataY);
    if (!pt) return null;
    var sFallback = trajGifStackPixelScale(exportW);
    return [pt[0] * sFallback, pt[1] * sFallback];
  }

  function loadTrajGifPngB64(b64) {
    return new Promise(function(resolve, reject) {
      var img = new Image();
      img.onload = function() { resolve(img); };
      img.onerror = function() { reject(new Error("Could not load PNG frame.")); };
      img.src = "data:image/png;base64," + b64;
    });
  }

  function trajGifPngContentBounds(imageData, imgW, imgH) {
    var bgR = TRAJ_GIF_BG_RGB[0];
    var bgG = TRAJ_GIF_BG_RGB[1];
    var bgB = TRAJ_GIF_BG_RGB[2];
    var tol = 14;
    var minX = imgW;
    var minY = imgH;
    var maxX = 0;
    var maxY = 0;
    var found = false;
    for (var y = 0; y < imgH; y++) {
      for (var x = 0; x < imgW; x++) {
        var idx = (y * imgW + x) * 4;
        var r = imageData[idx];
        var g = imageData[idx + 1];
        var b = imageData[idx + 2];
        var a = imageData[idx + 3];
        if (a < 8) continue;
        if (Math.abs(r - bgR) <= tol && Math.abs(g - bgG) <= tol && Math.abs(b - bgB) <= tol) continue;
        found = true;
        if (x < minX) minX = x;
        if (y < minY) minY = y;
        if (x > maxX) maxX = x;
        if (y > maxY) maxY = y;
      }
    }
    if (!found) return null;
    return { minX: minX, minY: minY, maxX: maxX, maxY: maxY };
  }

  function unionTrajGifContentBounds(a, b) {
    if (!a) {
      return b ? { minX: b.minX, minY: b.minY, maxX: b.maxX, maxY: b.maxY } : null;
    }
    if (!b) return { minX: a.minX, minY: a.minY, maxX: a.maxX, maxY: a.maxY };
    return {
      minX: Math.min(a.minX, b.minX),
      minY: Math.min(a.minY, b.minY),
      maxX: Math.max(a.maxX, b.maxX),
      maxY: Math.max(a.maxY, b.maxY)
    };
  }

  function computeTrajGifVolumeFrameBoundsList(volumeImages) {
    if (!volumeImages || !volumeImages.length) return Promise.resolve([]);
    var boundsList = new Array(volumeImages.length);
    var chain = Promise.resolve();
    for (var i = 0; i < volumeImages.length; i++) {
      (function(idx, b64) {
        chain = chain.then(function() {
          return loadTrajGifPngB64(b64).then(function(img) {
            var canvas = document.createElement("canvas");
            canvas.width = img.width;
            canvas.height = img.height;
            var ctx = canvas.getContext("2d");
            if (!ctx) {
              boundsList[idx] = null;
              return;
            }
            ctx.drawImage(img, 0, 0);
            var data = ctx.getImageData(0, 0, img.width, img.height);
            boundsList[idx] = trajGifPngContentBounds(data.data, img.width, img.height);
          });
        });
      })(i, volumeImages[i]);
    }
    return chain.then(function() { return boundsList; });
  }

  function computeTrajGifLockedVolumeContentScale(frameBoundsList, panelW, panelH, paddingFrac) {
    if (!frameBoundsList || !frameBoundsList.length) return null;
    paddingFrac = (paddingFrac == null) ? TRAJ_GIF_VOLUME_PADDING : paddingFrac;
    var union = null;
    for (var i = 0; i < frameBoundsList.length; i++) {
      union = unionTrajGifContentBounds(union, frameBoundsList[i]);
    }
    if (!union) return null;
    var maxW = union.maxX - union.minX + 1;
    var maxH = union.maxY - union.minY + 1;
    if (maxW < 1 || maxH < 1) return null;
    var availW = panelW * (1 - (2 * paddingFrac));
    var availH = panelH * (1 - (2 * paddingFrac));
    return {
      scale: Math.min(availW / maxW, availH / maxH),
      maxContentW: maxW,
      maxContentH: maxH,
      // Shared crop window so every frame has identical whitespace dimensions.
      unionBounds: {
        minX: union.minX,
        minY: union.minY,
        maxX: union.maxX,
        maxY: union.maxY
      }
    };
  }

  function lockTrajGifVolumeAlignment(volumeImages, panel) {
    clearTrajGifVolumeAlignmentLocks();
    return computeTrajGifVolumeFrameBoundsList(volumeImages).then(function(boundsList) {
      trajGifLockedVolumeFrameBounds = boundsList;
      trajGifLockedVolumeContentScale = computeTrajGifLockedVolumeContentScale(
        boundsList,
        panel.w,
        panel.h,
        TRAJ_GIF_VOLUME_PADDING
      );
    });
  }

  function panelCanvasFromCroppedVolume(croppedCanvas, panelW, panelH, fit) {
    var canvas = document.createElement("canvas");
    canvas.width = panelW;
    canvas.height = panelH;
    var ctx = canvas.getContext("2d");
    if (!ctx) throw new Error("Could not scale GIF panel.");
    ctx.fillStyle = "#faf8f4";
    ctx.fillRect(0, 0, panelW, panelH);
    if (fit) {
      ctx.drawImage(croppedCanvas, fit.dx, fit.dy, fit.dw, fit.dh);
    } else {
      var scale = Math.min(panelW / croppedCanvas.width, panelH / croppedCanvas.height);
      var dw = Math.max(1, Math.round(croppedCanvas.width * scale));
      var dh = Math.max(1, Math.round(croppedCanvas.height * scale));
      var dx = Math.round((panelW - dw) / 2);
      var dy = Math.round((panelH - dh) / 2);
      ctx.drawImage(croppedCanvas, dx, dy, dw, dh);
    }
    return gifDataUrlToBareB64(canvas.toDataURL("image/png"));
  }

  function scalePngB64ToPanel(b64, panelW, panelH) {
    return loadTrajGifPngB64(b64).then(function(img) {
      var canvas = document.createElement("canvas");
      canvas.width = img.width;
      canvas.height = img.height;
      var ctx = canvas.getContext("2d");
      if (!ctx) throw new Error("Could not scale GIF panel.");
      ctx.drawImage(img, 0, 0);
      return panelCanvasFromCroppedVolume(canvas, panelW, panelH, null);
    });
  }

  function renderVolumeFrameForGif(img, bounds, placement, panelW, panelH) {
    var canvas = document.createElement("canvas");
    canvas.width = panelW;
    canvas.height = panelH;
    var ctx = canvas.getContext("2d");
    if (!ctx) throw new Error("Could not render GIF volume frame.");
    ctx.fillStyle = "#faf8f4";
    ctx.fillRect(0, 0, panelW, panelH);
    if (!placement || !placement.scale) {
      return gifDataUrlToBareB64(canvas.toDataURL("image/png"));
    }
    // Only crop when a shared union window was locked for the batch. Per-frame
    // content trims produce different whitespace margins and break centering
    // across ChimeraX trajectory frames in the volume viewer / GIF.
    var crop = placement.unionBounds || null;
    var minX, minY, cropW, cropH;
    if (crop) {
      minX = Math.max(0, crop.minX);
      minY = Math.max(0, crop.minY);
      cropW = Math.max(1, Math.min(crop.maxX - crop.minX + 1, img.width - minX));
      cropH = Math.max(1, Math.min(crop.maxY - crop.minY + 1, img.height - minY));
    } else {
      minX = 0;
      minY = 0;
      cropW = img.width;
      cropH = img.height;
    }
    var dw = cropW * placement.scale;
    var dh = cropH * placement.scale;
    var dx = (panelW - dw) / 2;
    var dy = (panelH - dh) / 2;
    ctx.drawImage(img, minX, minY, cropW, cropH, dx, dy, dw, dh);
    return gifDataUrlToBareB64(canvas.toDataURL("image/png"));
  }

  function prepareVolumeFrameForGif(b64, panel, frameIndex) {
    return loadTrajGifPngB64(b64).then(function(img) {
      var bounds = (trajGifLockedVolumeFrameBounds && frameIndex != null)
        ? trajGifLockedVolumeFrameBounds[frameIndex]
        : null;
      return renderVolumeFrameForGif(
        img,
        bounds,
        trajGifLockedVolumeContentScale,
        panel.w,
        panel.h
      );
    });
  }

  function stripTrajGifGlyphLabelHtml(html) {
    return String(html || "").replace(/<[^>]+>/g, "");
  }

  function drawTrajGlyphPathOnGifCanvas(ctx, exportW, exportH) {
    var pathPts = trajectoryOverlayPathPoints();
    if (!pathPts || pathPts.length < 2) return;
    var metrics = trajGifPlotLayoutMetrics(exportW, exportH);
    if (!metrics) return;
    var drawScale = metrics.drawScale || 1;
    var linePts = [];
    for (var pi = 0; pi < pathPts.length; pi++) {
      var pt = dataToTrajGifExportXY(pathPts[pi][0], pathPts[pi][1], exportW, exportH);
      if (pt) linePts.push(pt);
    }
    if (linePts.length < 2) return;
    ctx.save();
    ctx.strokeStyle = "#c4703a";
    ctx.lineWidth = 3 * drawScale;
    ctx.lineCap = "round";
    ctx.lineJoin = "round";
    ctx.setLineDash([7 * drawScale, 5 * drawScale]);
    ctx.shadowColor = "rgba(255, 255, 255, 0.85)";
    ctx.shadowBlur = 1 * drawScale;
    ctx.beginPath();
    ctx.moveTo(linePts[0][0], linePts[0][1]);
    for (var li = 1; li < linePts.length; li++) {
      ctx.lineTo(linePts[li][0], linePts[li][1]);
    }
    ctx.stroke();
    ctx.restore();
  }

  function trajGifGlyphLabelFontSize(ctx, label, sizePx, borderW) {
    // Largest bold digit size whose text bbox still fits inside the circle.
    var innerDiam = Math.max(4, sizePx - (2 * borderW) - 1);
    var maxR = innerDiam * 0.5;
    var maxFs = Math.max(6, Math.floor(innerDiam));
    for (var fs = maxFs; fs >= 6; fs--) {
      ctx.font = "700 " + fs + 'px "Barlow", sans-serif';
      var tw = ctx.measureText(label).width;
      var th = fs * 0.82;
      var halfDiag = 0.5 * Math.sqrt((tw * tw) + (th * th));
      if (halfDiag <= maxR) return fs;
    }
    return 6;
  }

  function drawTrajGlyphSpecOnGifCanvas(ctx, spec, exportW, exportH) {
    var pt = dataToTrajGifExportXY(spec.x, spec.y, exportW, exportH);
    if (!pt) return;
    var metrics = trajGifPlotLayoutMetrics(exportW, exportH);
    var drawScale = (metrics && metrics.drawScale) ? metrics.drawScale : 1;
    var gifNeutral = trajGifGenerationActive();
    var sizePx = Number(spec.size) || TRAJ_MARKER_SIZE_WAYPOINT;
    if (!gifNeutral && spec.focused) {
      sizePx = Math.max(sizePx + 4, Math.round(sizePx * 1.2));
    }
    sizePx *= drawScale;
    var color = spec.color || "#243b53";
    var fillColor = color;
    if (spec.focused) {
      fillColor = trajGlyphFocusHighlightColor(color);
    }
    var borderW = (spec.focused ? 1 : 1.25) * drawScale;
    var half = sizePx * 0.5;
    ctx.save();
    ctx.fillStyle = fillColor;
    ctx.strokeStyle = spec.focused ? "#000000" : "#ffffff";
    ctx.lineWidth = borderW;
    ctx.beginPath();
    ctx.arc(pt[0], pt[1], half, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
    ctx.restore();

    var label = stripTrajGifGlyphLabelHtml(spec.labelHtml);
    if (!label) return;
    var fontSize = trajGifGlyphLabelFontSize(ctx, label, sizePx, borderW);
    ctx.save();
    ctx.font = "700 " + fontSize + 'px "Barlow", sans-serif';
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillStyle = "#ffffff";
    ctx.fillText(label, pt[0], pt[1] + (fontSize * 0.04));
    ctx.restore();
  }

  function drawTrajGlyphsOnGifCanvas(ctx, exportW, exportH) {
    drawTrajGlyphPathOnGifCanvas(ctx, exportW, exportH);
    var specs = collectTrajGlyphSpecs();
    for (var gi = 0; gi < specs.length; gi++) {
      drawTrajGlyphSpecOnGifCanvas(ctx, specs[gi], exportW, exportH);
    }
  }

  function trajGifCloneScaledFont(font, baseSize) {
    var out = {};
    if (font && typeof font === "object") {
      Object.keys(font).forEach(function(key) {
        out[key] = font[key];
      });
    }
    var sz = (out.size != null) ? Number(out.size) : Number(baseSize || 15);
    if (!isFinite(sz)) sz = Number(baseSize || 15);
    out.size = Math.max(8, Math.round(sz * TRAJ_GIF_AXIS_FONT_MULT));
    if (!out.family) out.family = "Barlow, sans-serif";
    if (!out.color) out.color = "#243b53";
    return out;
  }

  function trajGifScatterDataPoints() {
    var pts = [];
    function addPt(x, y) {
      x = Number(x);
      y = Number(y);
      if (isFinite(x) && isFinite(y)) pts.push([x, y]);
    }
    if (gd.data && gd.data[0]) {
      var tr = gd.data[0];
      var n = plotlyArrayLength(tr.x);
      for (var i = 0; i < n; i++) {
        addPt(plotlyAt(tr.x, i), plotlyAt(tr.y, i));
      }
    }
    var pathPts = trajectoryOverlayPathPoints();
    if (pathPts) {
      for (var j = 0; j < pathPts.length; j++) {
        addPt(pathPts[j][0], pathPts[j][1]);
      }
    }
    return pts;
  }

  function trajGifScatterDataRange(paddingFrac) {
    var pts = trajGifScatterDataPoints();
    if (!pts.length) return null;
    var minX = Infinity;
    var maxX = -Infinity;
    var minY = Infinity;
    var maxY = -Infinity;
    for (var i = 0; i < pts.length; i++) {
      minX = Math.min(minX, pts[i][0]);
      maxX = Math.max(maxX, pts[i][0]);
      minY = Math.min(minY, pts[i][1]);
      maxY = Math.max(maxY, pts[i][1]);
    }
    var spanX = maxX - minX;
    var spanY = maxY - minY;
    if (!isFinite(spanX) || spanX <= 0) spanX = 1;
    if (!isFinite(spanY) || spanY <= 0) spanY = 1;
    var padX = spanX * paddingFrac;
    var padY = spanY * paddingFrac;
    return {
      x: [minX - padX, maxX + padX],
      y: [minY - padY, maxY + padY]
    };
  }

  function snapshotTrajGifScatterLayout() {
    var fl = gd._fullLayout;
    if (!fl) return null;
    return {
      xRange: fl.xaxis && fl.xaxis.range ? fl.xaxis.range.slice() : null,
      yRange: fl.yaxis && fl.yaxis.range ? fl.yaxis.range.slice() : null,
      xAutorange: !!(fl.xaxis && fl.xaxis.autorange),
      yAutorange: !!(fl.yaxis && fl.yaxis.autorange),
      xTitleFont: JSON.parse(JSON.stringify(
        (fl.xaxis && fl.xaxis.title && fl.xaxis.title.font) || {}
      )),
      yTitleFont: JSON.parse(JSON.stringify(
        (fl.yaxis && fl.yaxis.title && fl.yaxis.title.font) || {}
      )),
      xTickFont: JSON.parse(JSON.stringify((fl.xaxis && fl.xaxis.tickfont) || {})),
      yTickFont: JSON.parse(JSON.stringify((fl.yaxis && fl.yaxis.tickfont) || {})),
      margin: JSON.parse(JSON.stringify(fl.margin || {}))
    };
  }

  function restoreTrajGifScatterLayout(snap, opts) {
    opts = opts || {};
    if (!snap || typeof Plotly === "undefined" || !Plotly.relayout) {
      return Promise.resolve();
    }
    var patch = {
      "xaxis.title.font": snap.xTitleFont || {},
      "yaxis.title.font": snap.yTitleFont || {},
      "xaxis.tickfont": snap.xTickFont || {},
      "yaxis.tickfont": snap.yTickFont || {}
    };
    if (snap.margin) {
      patch.margin = snap.margin;
    }
    if (snap.xAutorange) patch["xaxis.autorange"] = true;
    else if (snap.xRange) patch["xaxis.range"] = snap.xRange.slice();
    if (snap.yAutorange) patch["yaxis.autorange"] = true;
    else if (snap.yRange) patch["yaxis.range"] = snap.yRange.slice();
    return Plotly.relayout(gd, patch).catch(function() {}).then(function() {
      syncTrajGlyphOverlay();
      if (opts.skipHighlight) return waitGifPaintFrames(2);
      return waitTrajScatterHighlightPaint();
    });
  }

  function clearTrajGifScatterHighlightForCapture() {
    if (!manualScatterHighlightActive) return waitGifPaintFrames(2);
    resetVolumeScatterMarkerAesthetics();
    return waitGifPaintFrames(4);
  }

  function applyTrajGifScatterExportLayout(opts) {
    opts = opts || {};
    var fl = gd._fullLayout;
    var range = trajGifScatterDataRange(TRAJ_GIF_VOLUME_PADDING);
    var xTitleFont = trajGifCloneScaledFont(
      fl.xaxis && fl.xaxis.title && fl.xaxis.title.font, 15
    );
    var yTitleFont = trajGifCloneScaledFont(
      fl.yaxis && fl.yaxis.title && fl.yaxis.title.font, 15
    );
    var xTickFont = trajGifCloneScaledFont(fl.xaxis && fl.xaxis.tickfont, 12);
    var yTickFont = trajGifCloneScaledFont(fl.yaxis && fl.yaxis.tickfont, 12);
    var margin = fl.margin || {};
    var patch = {
      "xaxis.title.font": xTitleFont,
      "yaxis.title.font": yTitleFont,
      "xaxis.tickfont": xTickFont,
      "yaxis.tickfont": yTickFont,
      "margin.l": Math.round((margin.l || 50) * TRAJ_GIF_AXIS_FONT_MULT),
      "margin.r": Math.round((margin.r || 20) * 1.15),
      "margin.t": Math.round((margin.t || 16) * 1.2),
      "margin.b": Math.round((margin.b || 50) * TRAJ_GIF_AXIS_FONT_MULT)
    };
    if (range) {
      patch["xaxis.range"] = range.x.slice();
      patch["yaxis.range"] = range.y.slice();
      patch["xaxis.autorange"] = false;
      patch["yaxis.autorange"] = false;
    }
    return Plotly.relayout(gd, patch).then(function() {
      return waitGifPaintFrames(3);
    }).then(function() {
      if (!trajGifGenerationActive()) {
        applyTrajScatterLegendPosition();
      }
      syncTrajGlyphOverlay();
      if (trajGifGenerationActive()) ensureTrajGifPlotStackMap();
      if (opts.skipHighlight) return waitGifPaintFrames(2);
      return waitTrajScatterHighlightPaint();
    });
  }

  function captureTrajScatterPngB64() {
    if (typeof Plotly === "undefined" || !Plotly.toImage || !gd._fullLayout) {
      return Promise.reject(new Error("Scatter plot is not ready for capture."));
    }
    return enqueueTrajGifScatterCapture(function() {
      var scale = TRAJ_GIF_PLOT_IMAGE_SCALE;
      var stackDims = trajGifScatterStackDims();
      var stackW = stackDims.w;
      var stackH = stackDims.h;
      var exportW = Math.round(stackW * scale);
      var exportH = Math.round(stackH * scale);
      var layoutSnap = snapshotTrajGifScatterLayout();
      var captureOpts = { skipHighlight: true };
      return clearTrajGifScatterHighlightForCapture()
        .then(function() {
          return applyTrajGifScatterExportLayout(captureOpts);
        })
        .then(function() {
          return Plotly.toImage(gd, {
            format: "png",
            width: stackW,
            height: stackH,
            imageScale: scale
          });
        })
        .then(function(dataUrl) {
          return new Promise(function(resolve, reject) {
            var img = new Image();
            img.onload = function() {
              var canvas = document.createElement("canvas");
              canvas.width = exportW;
              canvas.height = exportH;
              var ctx = canvas.getContext("2d");
              if (!ctx) {
                reject(new Error("Could not render scatter frame."));
                return;
              }
              ctx.fillStyle = "#faf8f4";
              ctx.fillRect(0, 0, exportW, exportH);
              ctx.drawImage(img, 0, 0, exportW, exportH);
              drawTrajGlyphsOnGifCanvas(ctx, exportW, exportH);
              drawTrajScatterColorLegendOnGifCanvas(ctx, exportW, exportH);
              resolve(gifDataUrlToBareB64(canvas.toDataURL("image/png")));
            };
            img.onerror = function() { reject(new Error("Could not load scatter frame.")); };
            img.src = (String(dataUrl).indexOf("data:") === 0)
              ? dataUrl
              : ("data:image/png;base64," + dataUrl);
          });
        })
        .catch(function(err) {
          return restoreTrajGifScatterLayout(layoutSnap, captureOpts).then(function() {
            throw err;
          });
        })
        .then(function(frameB64) {
          return restoreTrajGifScatterLayout(layoutSnap, captureOpts).then(function() {
            return frameB64;
          });
        });
    });
  }

  function compositeTrajGifPanels(leftB64, rightB64, panelW, panelH) {
    return Promise.all([
      loadTrajGifPngB64(leftB64),
      loadTrajGifPngB64(rightB64)
    ]).then(function(imgs) {
      var canvas = document.createElement("canvas");
      canvas.width = panelW * 2;
      canvas.height = panelH;
      var ctx = canvas.getContext("2d");
      if (!ctx) throw new Error("Could not composite GIF frames.");
      ctx.fillStyle = "#faf8f4";
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.drawImage(imgs[0], 0, 0, panelW, panelH);
      ctx.drawImage(imgs[1], panelW, 0, panelW, panelH);
      return gifDataUrlToBareB64(canvas.toDataURL("image/png"));
    });
  }

  function setTrajGifMainVeilVisible(visible) {
    trajGifMainVeil.hidden = !visible;
    trajGifMainVeil.setAttribute("aria-hidden", visible ? "false" : "true");
    trajGifRecordModal.classList.toggle("cryo-traj-gif-modal--generating", !!visible);
  }

  function beginTrajGifGeneration() {
    trajGifGenerationDepth++;
    if (trajGifGenerationDepth === 1) setTrajGifMainVeilVisible(true);
  }

  function endTrajGifGeneration() {
    if (trajGifGenerationDepth > 0) trajGifGenerationDepth--;
    if (trajGifGenerationDepth === 0) setTrajGifMainVeilVisible(false);
  }

  function trajGifGenerationActive() {
    return trajGifGenerationDepth > 0;
  }

  function buildTrajectoryGifFrames(volumeImages, includeScatter) {
    var panel = trajGifPanelTargetSize();
    var needsMainVeil = !!(includeScatter && canIncludeScatterInTrajectoryGif());
    if (needsMainVeil) {
      clearTrajGifScatterCaptureLocks();
      trajGifLockedScatterSize = trajGifScatterStackDims();
      stashTrajGifLiveLayoutBaseline();
      beginTrajGifGeneration();
    }
    function finishGifFrames(out) {
      clearTrajGifVolumeAlignmentLocks();
      if (needsMainVeil) {
        clearTrajGifScatterCaptureLocks();
        endTrajGifGeneration();
        return restoreTrajGifLiveLayoutBaseline().then(function() {
          return out;
        });
      }
      return out;
    }
    function failGifFrames(err) {
      clearTrajGifVolumeAlignmentLocks();
      if (needsMainVeil) {
        clearTrajGifScatterCaptureLocks();
        endTrajGifGeneration();
        return restoreTrajGifLiveLayoutBaseline().then(function() {
          throw err;
        });
      }
      throw err;
    }
    if (!includeScatter || !canIncludeScatterInTrajectoryGif()) {
      return lockTrajGifVolumeAlignment(volumeImages, panel).then(function() {
        var volChain = Promise.resolve();
        var volOut = [];
        for (var vi = 0; vi < volumeImages.length; vi++) {
          (function(frameB64, frameIdx) {
            volChain = volChain.then(function() {
              return prepareVolumeFrameForGif(frameB64, panel, frameIdx);
            }).then(function(panelB64) {
              volOut.push(panelB64);
            });
          })(volumeImages[vi], vi);
        }
        return volChain.then(function() { return volOut; });
      }).then(finishGifFrames).catch(failGifFrames);
    }
    return lockTrajGifVolumeAlignment(volumeImages, panel).then(function() {
    var savedFocus = currentVolumeFocusIndex();
    var hadFocusEngaged = volumeDisplayFocusEngaged;
    engageVolumeDisplayFocus();
    var chain = Promise.resolve();
    var out = [];
    for (var i = 0; i < volumeImages.length; i++) {
      (function(frameIdx) {
        chain = chain
          .then(function() {
            trajVolDisplay.setFocusIndex(frameIdx);
            return waitGifPaintFrames(2);
          })
          .then(function() {
            return captureTrajScatterPngB64();
          })
          .then(function(scatterRawB64) {
            return scalePngB64ToPanel(scatterRawB64, panel.w, panel.h)
              .then(function(scatterPanelB64) {
                return prepareVolumeFrameForGif(volumeImages[frameIdx], panel, frameIdx)
                  .then(function(volumePanelB64) {
                    return compositeTrajGifPanels(
                      scatterPanelB64, volumePanelB64, panel.w, panel.h
                    );
                  });
              });
          })
          .then(function(compositeB64) {
            out.push(compositeB64);
          });
      })(i);
    }
    return chain.then(function() {
      trajVolDisplay.setFocusIndex(savedFocus);
      if (!hadFocusEngaged) resetVolumeDisplayFocusEngaged();
      else engageVolumeDisplayFocus();
      syncManualVolumeScatterHighlight();
      syncTrajGlyphOverlay();
      return out;
    }).then(finishGifFrames).catch(failGifFrames);
    });
  }

  function trajGifIncludeScatterSelected() {
    return !!(trajGifIncludeScatterEl.checked
      && canIncludeScatterInTrajectoryGif());
  }

  function trajGifCurrentFps() {
    var fps = parseFloat(trajGifFpsEl.value || "4");
    if (!Number.isFinite(fps) || fps <= 0 || fps > 60) return null;
    return fps;
  }

  function trajGifPreviewScatterKey() {
    return trajGifIncludeScatterSelected() ? "1" : "0";
  }

  function setTrajGifPreviewStatus(msg, isError) {
    trajGifPreviewStatus.textContent = msg || "";
    trajGifPreviewStatus.classList.toggle("is-error", !!isError);
  }

  function clearTrajGifPreviewDisplay() {
    lastTrajGifPreviewB64 = null;
    lastTrajGifPreviewFrames = null;
    lastTrajGifPreviewKey = "";
    lastTrajGifPreviewScatterKey = "";
    trajGifPreviewImg.removeAttribute("src");
    trajGifPreviewImg.hidden = true;
    setTrajGifPreviewStatus("", false);
  }

  function cancelTrajGifPreview() {
    trajGifPreviewGen++;
    if (trajGifPreviewDebounceTimer) {
      clearTimeout(trajGifPreviewDebounceTimer);
      trajGifPreviewDebounceTimer = 0;
    }
  }

  function showTrajGifPreviewB64(gifB64) {
    lastTrajGifPreviewB64 = gifB64;
    trajGifPreviewImg.src = "data:image/gif;base64," + gifB64;
    trajGifPreviewImg.hidden = false;
    setTrajGifPreviewStatus("", false);
  }

  function assembleTrajectoryGifB64(frames, fps) {
    var durationMs = Math.max(1, Math.round(1000.0 / fps));
    return fetch(TRAJ_GIF_ASSEMBLE_URL, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        frames: frames,
        durations_ms: durationMs
      })
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          throw new Error((res.j && res.j.error) ? res.j.error : "Could not assemble GIF preview.");
        }
        if (!res.j || !res.j.gif_b64) {
          throw new Error("Server did not return a GIF preview.");
        }
        return res.j.gif_b64;
      });
  }

  function collectTrajectoryGifFramesForExport() {
    var scatterKey = trajGifPreviewScatterKey();
    if (lastTrajGifPreviewFrames
        && lastTrajGifPreviewFrames.length >= 2
        && lastTrajGifPreviewScatterKey === scatterKey) {
      return Promise.resolve(lastTrajGifPreviewFrames);
    }
    return fetchChimeraxImagesForGif().then(function(images) {
      return buildTrajectoryGifFrames(images, trajGifIncludeScatterSelected());
    }).then(function(frames) {
      lastTrajGifPreviewFrames = frames;
      lastTrajGifPreviewScatterKey = scatterKey;
      return frames;
    });
  }

  function refreshTrajGifPreview() {
    if (trajGifRecordModal.hidden) return;
    var fps = trajGifCurrentFps();
    if (fps == null) {
      clearTrajGifPreviewDisplay();
      setTrajGifPreviewStatus("Enter a valid frames-per-second value (0.5–60).", true);
      trajGifSaveBtn.disabled = true;
      return;
    }
    var scatterKey = trajGifPreviewScatterKey();
    var key = String(fps) + "|" + scatterKey;
    if (key === lastTrajGifPreviewKey && lastTrajGifPreviewB64) {
      showTrajGifPreviewB64(lastTrajGifPreviewB64);
      trajGifSaveBtn.disabled = !!trajGifSaveInFlight;
      return;
    }
    var myGen = ++trajGifPreviewGen;
    trajGifPreviewImg.hidden = true;
    var rebuildingFrames = !(
      lastTrajGifPreviewFrames
      && lastTrajGifPreviewFrames.length >= 2
      && lastTrajGifPreviewScatterKey === scatterKey
    );
    setTrajGifPreviewStatus(
      rebuildingFrames && trajGifIncludeScatterSelected()
        ? "Generating preview with scatter plot…"
        : (rebuildingFrames ? "Generating preview…" : "Updating preview timing…"),
      false
    );
    trajGifSaveBtn.disabled = true;
    var framePromise;
    if (!rebuildingFrames) {
      framePromise = Promise.resolve(lastTrajGifPreviewFrames);
    } else {
      framePromise = fetchChimeraxImagesForGif().then(function(images) {
        return buildTrajectoryGifFrames(images, trajGifIncludeScatterSelected());
      });
    }
    framePromise
      .then(function(frames) {
        if (myGen !== trajGifPreviewGen) return null;
        if (!frames || frames.length < 2) {
          throw new Error("Need at least two frames to preview the GIF.");
        }
        lastTrajGifPreviewFrames = frames;
        lastTrajGifPreviewScatterKey = scatterKey;
        return assembleTrajectoryGifB64(frames, fps);
      })
      .then(function(gifB64) {
        if (!gifB64 || myGen !== trajGifPreviewGen) return;
        lastTrajGifPreviewKey = key;
        showTrajGifPreviewB64(gifB64);
        trajGifSaveBtn.disabled = !!trajGifSaveInFlight;
      })
      .catch(function(err) {
        if (myGen !== trajGifPreviewGen) return;
        console.error(err);
        clearTrajGifPreviewDisplay();
        setTrajGifPreviewStatus(err.message || "Could not generate GIF preview.", true);
        trajGifSaveBtn.disabled = true;
      });
  }

  function scheduleTrajGifPreviewRefresh() {
    if (trajGifPreviewDebounceTimer) clearTimeout(trajGifPreviewDebounceTimer);
    trajGifPreviewDebounceTimer = setTimeout(function() {
      trajGifPreviewDebounceTimer = 0;
      refreshTrajGifPreview();
    }, 400);
  }

  function openTrajGifRecordModal() {
    if (!canRecordTrajectoryGif()) return;
    trajGifGenerationDepth = 0;
    setTrajGifMainVeilVisible(false);
    trajGifSaveName.value = "trajectory.gif";
    if (!trajGifFpsEl.value) trajGifFpsEl.value = "4";
    syncTrajGifScatterOption();
    clearTrajGifPreviewDisplay();
    CryoDashModal.open(trajGifRecordModal);
    loadTrajGifFileBrowserDir(expWorkdir || "");
    refreshTrajGifPreview();
  }

  function closeTrajGifRecordModal() {
    if (trajGifGenerationActive()) return;
    cancelTrajGifPreview();
    CryoDashModal.close(trajGifRecordModal);
    trajGifFbCurrentDir = null;
    clearTrajGifVolumeAlignmentLocks();
    clearTrajGifPreviewDisplay();
  }

  function normalizedTrajGifSaveFilename() {
    var name = String(trajGifSaveName.value || "").trim();
    if (!name) name = "trajectory.gif";
    if (name.indexOf("/") >= 0 || name.indexOf("\\") >= 0) return null;
    if (!/\.gif$/i.test(name)) name = name + ".gif";
    return name;
  }

  function loadTrajGifFileBrowserDir(dir) {
    CryoFileBrowser.loadDir({
      listUrl: pageCfg.urls.apiListServerFiles,
      dir: dir || null,
      listEl: trajGifFbList,
      pathEl: trajGifFbPath,
      onDir: function(next) { loadTrajGifFileBrowserDir(next); },
      onFile: function(path, ent) {
        trajGifSaveName.value = ent.name;
      },
      onLoaded: function(j) { trajGifFbCurrentDir = j.dir; }
    });
  }

  function fetchChimeraxImagesForGif() {
    var payloads = [
      activeVolumePayload(),
      lastVolumePayload,
      volumePayload()
    ];
    for (var i = 0; i < payloads.length; i++) {
      var imgs = chimeraxImagesFromPayload(payloads[i]);
      if (imgs.length >= 2) return Promise.resolve(imgs);
    }
    if (!lastTrajectoryVolumeCacheId) {
      return Promise.reject(new Error("No rendered volume frames available."));
    }
    var rerenderPayload = {
      volume_cache_id: lastTrajectoryVolumeCacheId,
      chimerax_rerender_only: true,
      chimerax_cpus: trajChimeraxCpus,
      render_backend: "chimerax"
    };
    appendChimeraxIsoPayloadFields(rerenderPayload);
    var renderTurns = chimeraxViewTurnsForRender();
    var renderVm = chimeraxViewMatrixForRender();
    if (renderVm) rerenderPayload.view_matrix = renderVm;
    else if (renderTurns.length) rerenderPayload.view_turns = renderTurns;
    return fetch(pageCfg.urls.apiTrajectoryVolumes, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(rerenderPayload)
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          var msg = (res.j && res.j.error) ? res.j.error : "ChimeraX render failed.";
          throw new Error(msg);
        }
        mergeVolumePayload(res.j);
        var fresh = chimeraxImagesFromPayload(res.j);
        if (fresh.length < 2) {
          throw new Error("Need at least two ChimeraX frames to build a GIF.");
        }
        return fresh;
      });
  }

  function saveTrajectoryGifViaModal() {
    if (trajGifSaveInFlight || trajGifGenerationActive()) return;
    if (!trajGifFbCurrentDir) {
      setTrajStatus("Choose a destination folder first.", false);
      return;
    }
    var fname = normalizedTrajGifSaveFilename();
    if (!fname) {
      setTrajStatus("Filename cannot contain path separators.", false);
      return;
    }
    var fps = trajGifCurrentFps();
    if (fps == null) {
      setTrajStatus("Frames per second must be between 0.5 and 60.", false);
      return;
    }
    var outPath = trajGifFbCurrentDir + "/" + fname;
    trajGifSaveInFlight = true;
    trajGifSaveBtn.disabled = true;
    setTrajStatus("Saving trajectory GIF…", false);
    collectTrajectoryGifFramesForExport()
      .then(function(images) {
        return fetch(pageCfg.urls.apiTrajectorySaveGif, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({
            images: images,
            fps: fps,
            out_path: outPath
          })
        }).then(jsonReply);
      })
      .then(function(res) {
        if (!res.ok) {
          throw new Error((res.j && res.j.error) ? res.j.error : "Could not save GIF.");
        }
        closeTrajGifRecordModal();
        setTrajStatus("Saved " + (res.j.path || outPath), false);
      })
      .catch(function(err) {
        console.error(err);
        setTrajFailure(err.message || "GIF save failed.");
      })
      .then(function() {
        trajGifSaveInFlight = false;
        trajGifSaveBtn.disabled = !(lastTrajGifPreviewB64 && trajGifCurrentFps() != null);
      });
  }

  function syncFileBrowserModeUI() {
    var saveMode = fbMode === "save-zpath";
    fbSaveRow.hidden = !saveMode;
  }

  function openFileBrowser(startDir, mode) {
    fbMode = (mode === "save-zpath") ? "save-zpath" : "import";
    trajFileBrowserPanel.hidden = false;
    trajFileBrowserPanel.setAttribute("aria-hidden", "false");
    syncFileBrowserModeUI();
    loadFileBrowserDir(startDir || "");
  }

  function closeFileBrowser() {
    trajFileBrowserPanel.hidden = true;
    trajFileBrowserPanel.setAttribute("aria-hidden", "true");
    fbCurrentDir = null;
    fbMode = "import";
    syncFileBrowserModeUI();
  }

  function normalizedSaveFilename() {
    var name = String(fbSaveName.value || "").trim();
    if (!name) name = "z-path.txt";
    if (name.indexOf("/") >= 0 || name.indexOf("\\") >= 0) return null;
    if (!/\.txt$/i.test(name)) name = name + ".txt";
    return name;
  }

  function saveZPathViaBrowser() {
    if (!lastZPathTxt) {
      setTrajStatus("No latent z path to save yet.", false);
      return;
    }
    if (!fbCurrentDir) {
      setTrajStatus("Choose a destination folder first.", false);
      return;
    }
    var fname = normalizedSaveFilename();
    if (!fname) {
      setTrajStatus("Filename cannot contain path separators.", false);
      return;
    }
    var outPath = fbCurrentDir + "/" + fname;
    setTrajStatus("Saving latent z path…", false);
    fetch(pageCfg.urls.apiTrajectorySaveZpath, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        z_path_txt: lastZPathTxt,
        out_path: outPath
      })
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          setTrajFailure(res.j.error || "Could not save z-path.txt.");
          return;
        }
        closeFileBrowser();
        setTrajStatus("Saved " + (res.j.path || outPath), false);
      })
      .catch(function(err) {
        console.error(err);
        setTrajStatus("Save request failed.", false);
      });
  }

  function loadFileBrowserDir(dir) {
    fbList.innerHTML = "<li class='cryo-file-browser-empty'>Loading…</li>";
    var q = dir ? ("?dir=" + encodeURIComponent(dir)) : "";
    fetch(pageCfg.urls.apiListServerFiles + q)
      .then(function(r) { return r.json(); })
      .then(function(j) {
        if (!j.ok) {
          fbList.innerHTML = "<li class='cryo-file-browser-empty'>" + (j.error || "Error") + "</li>";
          return;
        }
        fbCurrentDir = j.dir;
        fbPath.textContent = j.dir;
        fbPath.title = j.dir;
        fbList.innerHTML = "";
        if (!j.entries || !j.entries.length) {
          fbList.innerHTML = "<li class='cryo-file-browser-empty'>No entries here</li>";
          return;
        }
        j.entries.forEach(function(ent) {
          var li = document.createElement("li");
          var icon = document.createElement("span");
          icon.className = "fb-icon";
          icon.textContent = ent.type === "dir" ? "\uD83D\uDCC1" : "\uD83D\uDCC4";
          var name = document.createElement("span");
          name.className = "fb-name";
          name.textContent = ent.name;
          li.appendChild(icon);
          li.appendChild(name);
          if (ent.type === "dir") {
            li.addEventListener("click", function() {
              loadFileBrowserDir(j.dir + "/" + ent.name);
            });
          } else {
            li.addEventListener("click", function() {
              var fullPath = j.dir + "/" + ent.name;
              if (fbMode === "save-zpath") {
                fbSaveName.value = ent.name;
              } else {
                closeFileBrowser();
                importServerPklFile(fullPath);
              }
            });
          }
          fbList.appendChild(li);
        });
      })
      .catch(function(err) {
        console.error("[cryodrgn] server file listing failed", err);
        fbList.innerHTML = "<li class='cryo-file-browser-empty'>Could not list directory</li>";
      });
  }

  function importServerPklFile(serverPath) {
    setTrajStatus("Loading anchor indices…", false);
    resetAnchorPathOrderToDefault();
    if (isManualTraversalMode()) manualCustomPlotRowsRegisterPending = true;
    var anchorMode = currentAnchorTraversalMode();
    var nPointsReq = requestedAnchorNPoints(anchorMode);
    fetch(pageCfg.urls.apiTrajectoryImportAnchors, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(Object.assign({
        server_path: serverPath,
        x: sx.value,
        y: sy.value,
        mode: anchorMode,
        n_points: nPointsReq,
        max_neighbors: currentMaxNeighbors(),
        avg_neighbors: currentAvgNeighbors()
      }, trajAnchorPathOrderFields()))
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          manualCustomPlotRowsRegisterPending = false;
          setTrajFailure(res.j.error || "Import failed.");
          return;
        }
        onTrajectoryIndicesLoaded(res.j);
      })
      .catch(function(err) {
        manualCustomPlotRowsRegisterPending = false;
        console.error(err);
        setTrajStatus("Import request failed.", false);
      });
  }

  btnTrajVolPickerExpand.addEventListener("click", toggleManualPickerDetailExpanded);
  btnAnchorImportPkl.addEventListener("click", function() {
    openFileBrowser("", "import");
  });
  fbUp.addEventListener("click", function() {
    if (fbCurrentDir) {
      var parent = fbCurrentDir.replace(/\/[^\/]*\/?$/, "") || "/";
      loadFileBrowserDir(parent);
    }
  });
  fbCancel.addEventListener("click", function() {
    closeFileBrowser();
  });
  fbSaveBtn.addEventListener("click", function() {
    saveZPathViaBrowser();
  });
  btnReverseTraj.addEventListener("click", function() {
    if (btnReverseTraj.disabled) return;
    reverseTrajectory();
  });
  btnRecordTrajGif.addEventListener("click", function() {
    if (btnRecordTrajGif.disabled) return;
    openTrajGifRecordModal();
  });
  trajGifFbUp.addEventListener("click", function() {
    if (trajGifFbCurrentDir) {
      loadTrajGifFileBrowserDir(CryoFileBrowser.parentDir(trajGifFbCurrentDir));
    }
  });
  trajGifSaveBtn.addEventListener("click", function() {
    saveTrajectoryGifViaModal();
  });
  trajGifFpsEl.addEventListener("input", scheduleTrajGifPreviewRefresh);
  trajGifFpsEl.addEventListener("change", scheduleTrajGifPreviewRefresh);
  trajGifIncludeScatterEl.addEventListener("change", scheduleTrajGifPreviewRefresh);
  trajGifRecordModal.addEventListener("click", function(ev) {
    if (ev.target && ev.target.getAttribute("data-traj-gif-close")) {
      closeTrajGifRecordModal();
    }
  });
  fbSaveName.addEventListener("keydown", function(evt) {
    if (evt.key === "Enter") {
      evt.preventDefault();
      saveZPathViaBrowser();
    }
  });
  btnAnchorRandom.addEventListener("click", function() {
    addRandomIndicesToTrajectory();
  });
  document.querySelectorAll('input[name="traj-anchor-path-order"]').forEach(function(radio) {
    radio.addEventListener("change", function() {
      if (!radio.checked || radio.disabled) return;
      if (radio.value === "exact") requestExactAnchorPathOrder();
      else if (radio.value === "heuristic") requestHeuristicAnchorPathOrder();
      else if (radio.value === "preserve") requestPreserveAnchorPathOrder();
    });
  });
  btnAnchorManualOpen.addEventListener("click", openTrajAnchorManualModal);
  btnAnchorManualLoad.addEventListener("click", loadManualAnchorIndices);
  anchorIndicesManualEl.addEventListener("keydown", function(evt) {
    if (evt.key === "Enter") {
      evt.preventDefault();
      loadManualAnchorIndices();
    }
  });
  CryoDashModal.wire(trajAnchorManualModal, {
    closeAttr: "data-traj-anchor-manual-close",
    restoreFocusEl: btnAnchorManualOpen
  });
  btnAnchorRemove.addEventListener("click", function() {
    var wasManual = isManualTraversalMode();
    clearAnchorMode();
    clearTrajectoryZPanel();
    if (wasManual) {
      manualDefaultSelectionApplied = false;
      if (manualCatalogLoaded) applyDefaultManualPc1Selection(true);
      else loadManualVolumeCatalog();
      return;
    }
    initDefaultTrajectory(scatterLoadGeneration);
  });

  /* ── Before reloading scatter (axes / color): cancel in-flight requests, clear stale 2D state ── */
  function preparePlotReload(opts) {
    opts = opts || {};
    var preservePathIdentity = !!opts.preservePathIdentity;
    if (!shouldPreserveAnalyzeVolumeDisplayOnCoordsRefresh()) {
      volumeGeneration++;
      stopDecodeProgressPoll();
    }
    coordsRequestId++;
    dragEndpoint = null;
    dragPointIndex = -1;
    clearTrajGlyphOverlay();
    if (!preservePathIdentity) {
      trajPlotRows = null;
    }
    trajMarkerColors = null;
    startXY = null;
    endXY = null;
    anchorTrajXY = null;
    editableTrajXY = null;
    setTrajStatus("", false);
    if (!anchorIndicesActive) {
      trajVolColumn.innerHTML = "";
      clearTrajectoryZPanel();
    }
  }

  function reprojectTrajectoryPathToCurrentAxes() {
    // Catalog / PC waypoints: prefer marker.xy (from z_values.txt projection)
    // over nearest-particle plot rows when rebuilding for new axes.
    if (isManualTraversalMode()
        && manualSelectedVolIds
        && manualSelectedVolIds.length >= 2) {
      var markerXY = [];
      for (var mi = 0; mi < manualSelectedVolIds.length; mi++) {
        var mpt = scatterXYForVolumeId(manualSelectedVolIds[mi]);
        if (!mpt) {
          markerXY = null;
          break;
        }
        markerXY.push(mpt.slice());
      }
      if (markerXY && markerXY.length === manualSelectedVolIds.length) {
        syncManualAnchorsPreview({ skipVolumeSync: true });
        return true;
      }
    }
    var rows = (trajPlotRows && trajPlotRows.length >= 2)
      ? trajPlotRows
      : ((anchorIndicesActive && anchorIndicesActive.length >= 2) ? anchorIndicesActive : null);
    if (!rows || rows.length < 2) return false;
    var xy = trajXYFromPlotRows(rows);
    if (!xy || xy.length !== rows.length) return false;
    // Direct-trace must not populate anchorTrajXY: getPathXY prefers anchors
    // over editable, while glyph markers read editableTrajXY — a nearest fetch
    // then updates only editable and leaves point 1 visually disconnected.
    if (!hasAnchorIndices() && !isManualTraversalMode()) {
      anchorTrajXY = null;
      editableTrajXY = xy.map(function (p) { return [Number(p[0]), Number(p[1])]; });
      startXY = editableTrajXY[0].slice();
      endXY = editableTrajXY[editableTrajXY.length - 1].slice();
    } else {
      anchorTrajXY = xy;
      editableTrajXY = null;
    }
    if (!trajPlotRows || trajPlotRows.length < 2) {
      // Catalog / waypoint preview: keep anchors aligned with reprojected XY.
      if (anchorIndicesActive && anchorIndicesActive.length === xy.length) {
        /* keep existing anchors */
      }
    }
    return true;
  }

  function resetTrajectory() {
    var wasManual = isManualTraversalMode();
    resetDisplayedVolumeFocusIndex();
    clearAnchorMode();
    if (wasManual) {
      manualDefaultSelectionApplied = false;
      if (manualCatalogLoaded) applyDefaultManualPc1Selection(true);
      else loadManualVolumeCatalog();
      // A decode kept (the PC1 volumes' own): a slice or 3-D viewer kept gets its
      // volumes from the cache, as choosing that viewer does (ChimeraX needs none).
      if (hasGeneratedTrajectoryVolumes()) {
        ensureInteractiveBackendVolumes(currentVolumeRenderBackend());
      }
      syncTrajReverseButton();
      return;
    }
    initDefaultTrajectory(scatterLoadGeneration);
    syncTrajReverseButton();
  }
  btnResetEl.addEventListener("click", resetTrajectory);

  /* ── Overlay traces (markers + line) on the scatter ── */
  var TRAJ_MARKER_WAYPOINT = "circle";
  var TRAJ_MARKER_SIZE_WAYPOINT = 18;
  var TRAJ_TEXTFONT_SIZE = 11;
  var TRAJ_ANCHOR_MARKER_SIZE = 18;
  var TRAJ_ANCHOR_TEXTFONT_SIZE = 11;

  function trajectoryLabelCount(pointCount) {
    if (typeof pointCount === "number" && pointCount >= 2) return pointCount;
    if (editableTrajXY && editableTrajXY.length >= 2) return editableTrajXY.length;
    return Math.max(2, currentNPoints());
  }

  function buildTrajectoryPointLabels(pointCount) {
    var n = trajectoryLabelCount(pointCount);
    var labels = [];
    for (var i = 0; i < n; i++) {
      labels.push(String(i + 1));
    }
    return labels;
  }

  function trajColorPayloadFields() {
    var colorCol = sc.value || "none";
    var fields = {
      color: colorCol,
      color_volumes: trajVolumeCovariateColoringEnabled()
    };
    if (colorCol !== "none" && !trajColorByIsDiscrete()) {
      fields.palette = selectedTrajPalette();
    }
    if (colorCol !== "none" && trajColorByIsDiscrete() && trajDiscreteColorOverridesActive()) {
      fields.discrete_label_colors = Object.assign({}, trajDiscreteColorOverrides);
    }
    return fields;
  }

  function trajVolumeColorCovariateCheckbox() {
    return document.getElementById("traj-vol-color-covariate");
  }

  function trajVolumeCovariateColoringEnabled() {
    var el = trajVolumeColorCovariateCheckbox();
    if (!el) return true;
    return !!el.checked;
  }

  function trajVolumeColorsForApiPayload(slotIndices) {
    if (!trajVolumeCovariateColoringEnabled()) return null;
    if (!sc.value || sc.value === "none") return null;
    var n = 0;
    if (Array.isArray(slotIndices) && slotIndices.length) {
      n = slotIndices.length;
    } else if (trajMarkerColors && trajMarkerColors.length) {
      n = trajMarkerColors.length;
    } else if (trajPlotRows && trajPlotRows.length) {
      n = trajPlotRows.length;
    } else {
      n = Math.max(0, Math.floor(Number(currentVolumeCount())) || 0);
    }
    if (n < 1) return null;
    var colors = [];
    var any = false;
    for (var i = 0; i < n; i++) {
      var ti = Array.isArray(slotIndices) && slotIndices.length
        ? Math.floor(Number(slotIndices[i]))
        : i;
      var col = trajCovariateColorAtIndex(ti, null);
      if (col != null && String(col)) {
        colors.push(String(col));
        any = true;
      } else {
        colors.push(null);
      }
    }
    return any ? colors : null;
  }

  function appendTrajVolumeColorPayloadFields(payload, opts) {
    opts = opts || {};
    payload = payload || {};
    Object.assign(payload, trajColorPayloadFields());
    var colors = trajVolumeColorsForApiPayload(opts.slotIndices || null);
    if (colors) payload.volume_colors = colors;
    else delete payload.volume_colors;
    return payload;
  }

  function refreshTrajectoryMarkerColorsFromScatter() {
    if (!sc.value || sc.value === "none") {
      trajMarkerColors = null;
      scheduleTrajGlyphOverlaySync();
      scheduleTrajVolumeCovariateColorRerender();
      return true;
    }
    var rows = (trajPlotRows && trajPlotRows.length >= 2)
      ? trajPlotRows
      : ((anchorIndicesActive && anchorIndicesActive.length >= 2) ? anchorIndicesActive : null);
    if (!rows || rows.length < 2) return false;
    trajMarkerColors = rows.map(function(row) {
      return scatterColorForPlotRow(Number(row), null);
    });
    scheduleTrajGlyphOverlaySync();
    scheduleTrajVolumeCovariateColorRerender();
    return true;
  }

  function trajCovariateColoringActive() {
    if (!sc.value || sc.value === "none") return false;
    if (trajMarkerColors && trajMarkerColors.length >= 1) return true;
    return !!(trajPlotRows && trajPlotRows.length >= 1);
  }

  function trajCovariateColorAtIndex(ti, fallback) {
    if (trajMarkerColors && ti >= 0 && ti < trajMarkerColors.length) {
      var mc = trajMarkerColors[ti];
      if (mc != null && String(mc)) return String(mc);
    }
    if (trajPlotRows && ti >= 0 && ti < trajPlotRows.length) {
      return scatterColorForPlotRow(trajPlotRows[ti], fallback);
    }
    return fallback;
  }

  function anchorGlyphTrajIndexMap(glyphCount, fullTrajLen, nAnchors) {
    var map = [];
    if (!fullTrajLen || fullTrajLen < 2 || glyphCount < 1) {
      for (var z = 0; z < glyphCount; z++) map.push(z);
      return map;
    }
    if (glyphCount >= fullTrajLen) {
      for (var a = 0; a < glyphCount; a++) map.push(Math.min(a, fullTrajLen - 1));
      return map;
    }
    var anchorN = Math.max(2, nAnchors || glyphCount);
    var perSeg = Math.max(1, Math.round((fullTrajLen - 1) / (anchorN - 1)));
    for (var i = 0; i < glyphCount; i++) {
      if (i >= anchorN - 1) map.push(fullTrajLen - 1);
      else map.push(Math.min(i * perSeg, fullTrajLen - 1));
    }
    return map;
  }

  function plotlyColorToCss(c) {
    if (c == null) return null;
    if (typeof c === "string") {
      if (/^#/.test(c) || c.indexOf("rgb") === 0) return c;
      return null;
    }
    if (typeof c === "object" && c.r != null) {
      return "rgb(" + Math.round(c.r) + "," + Math.round(c.g) + "," + Math.round(c.b) + ")";
    }
    return null;
  }

  var TRAJ_GLYPH_FOCUS_NO_COVARIATE_COLOR = "#e53e3e";

  function trajParseCssRgbColor(c) {
    if (c == null) return null;
    var s = String(c).trim();
    if (/^#/.test(s)) {
      var h = s.slice(1);
      if (h.length === 3) {
        h = h[0] + h[0] + h[1] + h[1] + h[2] + h[2];
      }
      if (h.length !== 6) return null;
      var n = parseInt(h, 16);
      if (!isFinite(n)) return null;
      return { r: (n >> 16) & 255, g: (n >> 8) & 255, b: n & 255 };
    }
    var m = s.match(/^rgba?\(\s*([\d.]+)\s*,\s*([\d.]+)\s*,\s*([\d.]+)/i);
    if (m) {
      return { r: Number(m[1]), g: Number(m[2]), b: Number(m[3]) };
    }
    return null;
  }

  function trajRgbToHex(r, g, b) {
    function byte(v) {
      v = Math.max(0, Math.min(255, Math.round(v)));
      var hx = v.toString(16);
      return hx.length < 2 ? "0" + hx : hx;
    }
    return "#" + byte(r) + byte(g) + byte(b);
  }

  function trajInverseCssColor(c) {
    var rgb = trajParseCssRgbColor(c);
    if (!rgb) return TRAJ_GLYPH_FOCUS_NO_COVARIATE_COLOR;
    return trajRgbToHex(255 - rgb.r, 255 - rgb.g, 255 - rgb.b);
  }

  function trajGlyphFocusHighlightColor(covariateColor) {
    if (trajCovariateColoringActive()) {
      return trajInverseCssColor(covariateColor || "#243b53");
    }
    return TRAJ_GLYPH_FOCUS_NO_COVARIATE_COLOR;
  }

  function trajEscapeHtml(s) {
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function trajFormatLegendValue(v) {
    return CryoCcLegendPrimitives.formatThresholdValue(v);
  }

  function trajPaletteLinearGradientCss(pal) {
    var steps = [];
    for (var si = 0; si <= 10; si++) {
      var t = si / 10;
      steps.push(CryoColorCovariateLegend.paletteScaleCSS(pal, t) + " " + (t * 100) + "%");
    }
    return "linear-gradient(to top, " + steps.join(", ") + ")";
  }

  function resetTrajScatterLegendUiIfColumnChanged(col) {
    var cc = col ? String(col) : "";
    if (cc === lastTrajScatterLegendColorCol) return;
    lastTrajScatterLegendColorCol = cc;
    trajScatterLegendUi.xNorm = null;
    trajScatterLegendUi.yNorm = null;
    trajScatterLegendUi.titleOverride = null;
    trajScatterLegendUi.discreteLabels = Object.create(null);
    trajScatterLegendUi.continuousMinLabel = null;
    trajScatterLegendUi.continuousMaxLabel = null;
  }

  function trajScatterLegendTitleText(leg) {
    if (trajScatterLegendUi.titleOverride != null) {
      return String(trajScatterLegendUi.titleOverride);
    }
    return leg.title ? String(leg.title) : String(sc.value || "");
  }

  function trajScatterLegendDiscreteLabelText(catKey, fallback) {
    if (Object.prototype.hasOwnProperty.call(trajScatterLegendUi.discreteLabels, catKey)) {
      return String(trajScatterLegendUi.discreteLabels[catKey]);
    }
    return String(fallback);
  }

  function trajScatterLegendContinuousBoundText(bound, leg) {
    if (bound === "max" && trajScatterLegendUi.continuousMaxLabel != null) {
      return String(trajScatterLegendUi.continuousMaxLabel);
    }
    if (bound === "min" && trajScatterLegendUi.continuousMinLabel != null) {
      return String(trajScatterLegendUi.continuousMinLabel);
    }
    return bound === "max"
      ? trajFormatLegendValue(leg.max)
      : trajFormatLegendValue(leg.min);
  }

  function clampTrajScatterLegendBox(x, y, legW, legH) {
    if (!scatterPlotStack) return { x: x, y: y };
    legW = legW || trajScatterColorLegendEl.offsetWidth || 0;
    legH = legH || trajScatterColorLegendEl.offsetHeight || 0;
    var stackW = scatterPlotStack.clientWidth || 0;
    var stackH = scatterPlotStack.clientHeight || 0;
    var margin = 4;
    if (stackW > 0) {
      x = Math.max(margin, Math.min(x, stackW - legW - margin));
    }
    if (stackH > 0) {
      y = Math.max(margin, Math.min(y, stackH - legH - margin));
    }
    return { x: x, y: y };
  }

  function saveTrajScatterLegendPositionFromDom() {
    if (!scatterPlotStack) return;
    var stackW = scatterPlotStack.clientWidth;
    var stackH = scatterPlotStack.clientHeight;
    if (stackW <= 0 || stackH <= 0) return;
    var x = parseFloat(trajScatterColorLegendEl.style.left);
    var y = parseFloat(trajScatterColorLegendEl.style.top);
    if (!isFinite(x)) x = 0;
    if (!isFinite(y)) y = 0;
    trajScatterLegendUi.xNorm = x / stackW;
    trajScatterLegendUi.yNorm = y / stackH;
  }

  function applyTrajScatterLegendPosition() {
    if (trajScatterColorLegendEl.hidden || !scatterPlotStack) return;
    trajScatterColorLegendEl.style.right = "auto";
    trajScatterColorLegendEl.style.bottom = "auto";
    var stackW = scatterPlotStack.clientWidth;
    var stackH = scatterPlotStack.clientHeight;
    var legW = trajScatterColorLegendEl.offsetWidth;
    var legH = trajScatterColorLegendEl.offsetHeight;
    var margin = 6;
    var x;
    var y;
    if (trajScatterLegendUi.xNorm != null && trajScatterLegendUi.yNorm != null
        && stackW > 0 && stackH > 0) {
      x = trajScatterLegendUi.xNorm * stackW;
      y = trajScatterLegendUi.yNorm * stackH;
    } else {
      x = stackW - legW - margin;
      y = margin;
    }
    var clamped = clampTrajScatterLegendBox(x, y, legW, legH);
    trajScatterColorLegendEl.style.left = Math.round(clamped.x) + "px";
    trajScatterColorLegendEl.style.top = Math.round(clamped.y) + "px";
  }

  function finishTrajScatterLegendTextEdit(el, revertText) {
    if (!el) return;
    if (revertText != null) el.textContent = revertText;
    el.contentEditable = "false";
    el.classList.remove("cryo-traj-scatter-color-legend__editing");
    if (el.classList.contains("cryo-traj-scatter-color-legend__title")) {
      trajScatterLegendUi.titleOverride = String(el.textContent || "").trim();
    } else if (el.classList.contains("cryo-traj-scatter-color-legend__label")) {
      var catKey = el.getAttribute("data-cat-key");
      if (catKey != null) {
        trajScatterLegendUi.discreteLabels[String(catKey)] = String(el.textContent || "").trim();
      }
    } else if (el.classList.contains("cryo-traj-scatter-color-legend__scale-val")) {
      var bound = el.getAttribute("data-legend-bound");
      if (bound === "max") {
        trajScatterLegendUi.continuousMaxLabel = String(el.textContent || "").trim();
      } else if (bound === "min") {
        trajScatterLegendUi.continuousMinLabel = String(el.textContent || "").trim();
      }
    }
    requestAnimationFrame(applyTrajScatterLegendPosition);
  }

  function startTrajScatterLegendTextEdit(el) {
    if (!el || el.classList.contains("cryo-traj-scatter-color-legend__editing")) return;
    var original = el.textContent;
    el.contentEditable = "true";
    el.classList.add("cryo-traj-scatter-color-legend__editing");
    el.focus();
    try {
      var range = document.createRange();
      range.selectNodeContents(el);
      var sel = window.getSelection();
      if (sel) {
        sel.removeAllRanges();
        sel.addRange(range);
      }
    } catch (eSel) { /* ignore */ }
    function onBlur() {
      el.removeEventListener("blur", onBlur);
      el.removeEventListener("keydown", onKey);
      finishTrajScatterLegendTextEdit(el, null);
    }
    function onKey(ev) {
      if (ev.key === "Enter") {
        ev.preventDefault();
        el.blur();
      } else if (ev.key === "Escape") {
        ev.preventDefault();
        el.removeEventListener("blur", onBlur);
        el.removeEventListener("keydown", onKey);
        finishTrajScatterLegendTextEdit(el, original);
      }
    }
    el.addEventListener("blur", onBlur);
    el.addEventListener("keydown", onKey);
  }

  function loadTrajScatterLegendScale() {
    try {
      var raw = sessionStorage.getItem(TRAJ_SCATTER_LEGEND_SCALE_STORAGE);
      if (raw == null || raw === "") {
        raw = sessionStorage.getItem("cryo-discrete-legend-scale");
      }
      if (raw != null && raw !== "") {
        var v = parseFloat(raw);
        if (isFinite(v)) {
          return Math.max(TRAJ_SCATTER_LEGEND_SCALE_MIN, Math.min(TRAJ_SCATTER_LEGEND_SCALE_MAX, v));
        }
      }
    } catch (eLoad) { /* ignore */ }
    return 1;
  }

  trajScatterLegendScale = loadTrajScatterLegendScale();

  function trajScatterLegendSizeControlHtml() {
    var step = String(TRAJ_SCATTER_LEGEND_SCALE_STEP);
    return '<div class="cryo-traj-scatter-color-legend__size-control" role="group" aria-label="Legend size">'
      + '<button type="button" class="cryo-traj-scatter-color-legend__size-btn"'
      + ' data-traj-scatter-legend-size-delta="-' + step + '" aria-label="Decrease legend size">\u2212</button>'
      + '<button type="button" class="cryo-traj-scatter-color-legend__size-btn"'
      + ' data-traj-scatter-legend-size-delta="' + step + '" aria-label="Increase legend size">+</button>'
      + "</div>";
  }

  function trajScatterLegendHeaderHtml(title) {
    return '<div class="cryo-traj-scatter-color-legend__header">'
      + '<div class="cryo-traj-scatter-color-legend__title">' + trajEscapeHtml(title) + "</div>"
      + "</div>";
  }

  function syncTrajScatterLegendSizeButtons() {
    var minus = trajScatterColorLegendEl.querySelector(
      '[data-traj-scatter-legend-size-delta="-' + String(TRAJ_SCATTER_LEGEND_SCALE_STEP) + '"]'
    );
    var plus = trajScatterColorLegendEl.querySelector(
      '[data-traj-scatter-legend-size-delta="' + String(TRAJ_SCATTER_LEGEND_SCALE_STEP) + '"]'
    );
    if (minus) minus.disabled = trajScatterLegendScale <= TRAJ_SCATTER_LEGEND_SCALE_MIN + 1e-6;
    if (plus) plus.disabled = trajScatterLegendScale >= TRAJ_SCATTER_LEGEND_SCALE_MAX - 1e-6;
  }

  function applyTrajScatterLegendScale() {
    trajScatterColorLegendEl.style.setProperty(
      "--cryo-traj-scatter-legend-scale",
      String(trajScatterLegendScale)
    );
    syncTrajScatterLegendSizeButtons();
    requestAnimationFrame(applyTrajScatterLegendPosition);
  }

  function adjustTrajScatterLegendScale(delta) {
    if (!isFinite(delta) || delta === 0) return;
    var next = Math.round((trajScatterLegendScale + delta) * 1000) / 1000;
    next = Math.max(TRAJ_SCATTER_LEGEND_SCALE_MIN, Math.min(TRAJ_SCATTER_LEGEND_SCALE_MAX, next));
    if (Math.abs(next - trajScatterLegendScale) < 1e-6) return;
    trajScatterLegendScale = next;
    try {
      sessionStorage.setItem(TRAJ_SCATTER_LEGEND_SCALE_STORAGE, String(next));
    } catch (eStore) { /* ignore */ }
    applyTrajScatterLegendScale();
  }


  function wireTrajScatterLegendInteraction() {
    if (trajScatterLegendInteractionWired) return;
    trajScatterLegendInteractionWired = true;

    var drag = null;

    function onDocMove(ev) {
      if (!drag && trajScatterLegendPendingDrag) {
        var dx0 = ev.clientX - trajScatterLegendPendingDrag.startX;
        var dy0 = ev.clientY - trajScatterLegendPendingDrag.startY;
        if ((dx0 * dx0 + dy0 * dy0) < 9) return;
        drag = trajScatterLegendPendingDrag;
        trajScatterLegendPendingDrag = null;
        trajScatterColorLegendEl.classList.add("cryo-traj-scatter-color-legend--dragging");
      }
      if (!drag) return;
      var dx = ev.clientX - drag.startX;
      var dy = ev.clientY - drag.startY;
      var clamped = clampTrajScatterLegendBox(drag.origLeft + dx, drag.origTop + dy);
      trajScatterColorLegendEl.style.left = Math.round(clamped.x) + "px";
      trajScatterColorLegendEl.style.top = Math.round(clamped.y) + "px";
      trajScatterColorLegendEl.style.right = "auto";
      trajScatterColorLegendEl.style.bottom = "auto";
    }

    function onDocUp() {
      if (drag) {
        trajScatterColorLegendEl.classList.remove("cryo-traj-scatter-color-legend--dragging");
        saveTrajScatterLegendPositionFromDom();
        drag = null;
      }
      trajScatterLegendPendingDrag = null;
    }

    document.addEventListener("mousemove", onDocMove);
    document.addEventListener("mouseup", onDocUp);

    trajScatterColorLegendEl.addEventListener("click", function(ev) {
      var sizeBtn = ev.target.closest("[data-traj-scatter-legend-size-delta]");
      if (!sizeBtn || !trajScatterColorLegendEl.contains(sizeBtn)) return;
      ev.preventDefault();
      ev.stopPropagation();
      adjustTrajScatterLegendScale(parseFloat(sizeBtn.getAttribute("data-traj-scatter-legend-size-delta")));
    });

    trajScatterColorLegendEl.addEventListener("dblclick", function(ev) {
      var t = ev.target;
      if (!t || !t.classList) return;
      if (t.classList.contains("cryo-traj-scatter-color-legend__title")
          || t.classList.contains("cryo-traj-scatter-color-legend__label")
          || t.classList.contains("cryo-traj-scatter-color-legend__scale-val")) {
        ev.preventDefault();
        ev.stopPropagation();
        trajScatterLegendPendingDrag = null;
        drag = null;
        trajScatterColorLegendEl.classList.remove("cryo-traj-scatter-color-legend--dragging");
        startTrajScatterLegendTextEdit(t);
      }
    });

    trajScatterColorLegendEl.addEventListener("mousedown", function(ev) {
      if (ev.button !== 0) return;
      if (ev.target && ev.target.closest
          && (ev.target.closest(".cryo-traj-scatter-color-legend__size-control")
            || ev.target.closest(".cryo-traj-scatter-color-legend__editing"))) {
        return;
      }
      ev.preventDefault();
      ev.stopPropagation();
      if (!scatterPlotStack) return;
      var stackRect = scatterPlotStack.getBoundingClientRect();
      var legRect = trajScatterColorLegendEl.getBoundingClientRect();
      trajScatterLegendPendingDrag = {
        startX: ev.clientX,
        startY: ev.clientY,
        origLeft: legRect.left - stackRect.left,
        origTop: legRect.top - stackRect.top
      };
    });
  }

  function trajEffectiveColorLegendMeta() {
    var leg = gd.layout && gd.layout.meta && gd.layout.meta.cdrgn_color_legend;
    if (!leg) return null;
    if (leg.type !== "discrete" || !leg.items || !trajDiscreteColorOverridesActive()) {
      return leg;
    }
    var items = [];
    for (var i = 0; i < leg.items.length; i++) {
      var it = leg.items[i];
      if (!it) continue;
      var lbl = String(it.label);
      var ov = trajDiscreteColorOverrides[lbl];
      items.push({
        label: lbl,
        color: ov ? String(ov) : String(it.color || "#888888"),
        count: it.count
      });
    }
    return { type: "discrete", title: leg.title, items: items };
  }

  function syncTrajScatterColorLegend() {
    resetTrajScatterLegendUiIfColumnChanged(sc.value);
    var hasColor = !!(sc.value && sc.value !== "none");
    var leg = hasColor ? trajEffectiveColorLegendMeta() : null;
    if (!leg) {
      trajScatterColorLegendEl.hidden = true;
      trajScatterColorLegendEl.setAttribute("aria-hidden", "true");
      trajScatterColorLegendEl.innerHTML = "";
      trajScatterColorLegendEl.className = "cryo-traj-scatter-color-legend";
      return;
    }
    var title = trajScatterLegendTitleText(leg);
    var html = "";
    if (leg.type === "continuous") {
      var pal = selectedTrajPalette();
      var grad = trajPaletteLinearGradientCss(pal);
      trajScatterColorLegendEl.className =
        "cryo-traj-scatter-color-legend cryo-traj-scatter-color-legend--continuous";
      html += '<div class="cryo-traj-scatter-color-legend__inner">';
      html += trajScatterLegendHeaderHtml(title);
      html += '<div class="cryo-traj-scatter-color-legend__continuous-row">';
      html += '<div class="cryo-traj-scatter-color-legend__scale">';
      html += '<span class="cryo-traj-scatter-color-legend__scale-val" data-legend-bound="max">'
        + trajEscapeHtml(trajScatterLegendContinuousBoundText("max", leg)) + "</span>";
      html += '<span class="cryo-traj-scatter-color-legend__scale-val" data-legend-bound="min">'
        + trajEscapeHtml(trajScatterLegendContinuousBoundText("min", leg)) + "</span>";
      html += "</div>";
      html += '<div class="cryo-traj-scatter-color-legend__bar" style="background:'
        + grad + '"></div>';
      html += "</div></div>";
      html += trajScatterLegendSizeControlHtml();
    } else if (leg.type === "discrete" && leg.items && leg.items.length) {
      trajScatterColorLegendEl.className =
        "cryo-traj-scatter-color-legend cryo-traj-scatter-color-legend--discrete";
      html += '<div class="cryo-traj-scatter-color-legend__inner">';
      html += trajScatterLegendHeaderHtml(title);
      html += '<div class="cryo-traj-scatter-color-legend__items">';
      for (var di = 0; di < leg.items.length; di++) {
        var dit = leg.items[di];
        if (!dit || dit.label == null) continue;
        var catKey = String(dit.label);
        var dcol = dit.color ? String(dit.color) : "#888888";
        var dispLbl = trajScatterLegendDiscreteLabelText(catKey, catKey);
        html += '<div class="cryo-traj-scatter-color-legend__item">';
        html += '<span class="cryo-traj-scatter-color-legend__swatch" style="background-color:'
          + trajEscapeHtml(dcol) + '"></span>';
        html += '<span class="cryo-traj-scatter-color-legend__label" data-cat-key="'
          + trajEscapeHtml(catKey) + '">' + trajEscapeHtml(dispLbl) + "</span>";
        html += "</div>";
      }
      html += "</div></div>";
      html += trajScatterLegendSizeControlHtml();
    } else {
      trajScatterColorLegendEl.hidden = true;
      trajScatterColorLegendEl.setAttribute("aria-hidden", "true");
      trajScatterColorLegendEl.innerHTML = "";
      return;
    }
    trajScatterColorLegendEl.hidden = false;
    trajScatterColorLegendEl.setAttribute("aria-hidden", "false");
    trajScatterColorLegendEl.innerHTML = html;
    wireTrajScatterLegendInteraction();
    applyTrajScatterLegendScale();
    requestAnimationFrame(function() {
      applyTrajScatterLegendPosition();
    });
  }

  function drawTrajScatterLegendRoundedBox(ctx, x0, y0, boxW, boxH, scale) {
    var s = scale || 1;
    ctx.fillStyle = "rgba(250, 248, 244, 0.92)";
    ctx.strokeStyle = "rgba(36, 59, 83, 0.12)";
    ctx.lineWidth = Math.max(1, s);
    var r = 4 * s;
    ctx.beginPath();
    ctx.moveTo(x0 + r, y0);
    ctx.lineTo(x0 + boxW - r, y0);
    ctx.quadraticCurveTo(x0 + boxW, y0, x0 + boxW, y0 + r);
    ctx.lineTo(x0 + boxW, y0 + boxH - r);
    ctx.quadraticCurveTo(x0 + boxW, y0 + boxH, x0 + boxW - r, y0 + boxH);
    ctx.lineTo(x0 + r, y0 + boxH);
    ctx.quadraticCurveTo(x0, y0 + boxH, x0, y0 + boxH - r);
    ctx.lineTo(x0, y0 + r);
    ctx.quadraticCurveTo(x0, y0, x0 + r, y0);
    ctx.closePath();
    ctx.fill();
    ctx.stroke();
  }

  function drawTrajScatterColorLegendOnGifCanvas(ctx, exportW, exportH) {
    if (trajScatterColorLegendEl.hidden || !scatterPlotStack) return;
    var innerEl = trajScatterColorLegendEl.querySelector(".cryo-traj-scatter-color-legend__inner");
    if (!innerEl) return;
    var s = trajGifStackPixelScale(exportW);
    var legendLeft = parseFloat(trajScatterColorLegendEl.style.left) || 0;
    var legendTop = parseFloat(trajScatterColorLegendEl.style.top) || 0;
    var innerLeft = innerEl.offsetLeft;
    var innerTop = innerEl.offsetTop;
    var x0 = (legendLeft + innerLeft) * s;
    var y0 = (legendTop + innerTop) * s;
    var boxW = innerEl.offsetWidth * s;
    var boxH = innerEl.offsetHeight * s;
    if (boxW <= 0 || boxH <= 0) return;

    drawTrajScatterLegendRoundedBox(ctx, x0, y0, boxW, boxH, s);
    ctx.save();
    ctx.fillStyle = "#243b53";
    ctx.textAlign = "left";

    function relY(node) {
      return y0 + ((node.offsetTop - innerTop) * s);
    }
    function relX(node) {
      return x0 + ((node.offsetLeft - innerLeft) * s);
    }
    function relH(node) {
      return node.offsetHeight * s;
    }
    function relW(node) {
      return node.offsetWidth * s;
    }
    function fontSizePx(node) {
      var fs = window.getComputedStyle(node).fontSize;
      var n = parseFloat(fs);
      return (isFinite(n) ? n : 10) * s;
    }

    var titleEl = trajScatterColorLegendEl.querySelector(".cryo-traj-scatter-color-legend__title");
    if (titleEl) {
      ctx.font = "600 " + fontSizePx(titleEl) + 'px Barlow, sans-serif';
      ctx.textBaseline = "top";
      ctx.fillText(titleEl.textContent || "", relX(titleEl), relY(titleEl));
    }

    var barEl = trajScatterColorLegendEl.querySelector(".cryo-traj-scatter-color-legend__bar");
    if (barEl) {
      var barX = relX(barEl);
      var barY = relY(barEl);
      var barW = relW(barEl);
      var barH = relH(barEl);
      var pal = selectedTrajPalette();
      var grad = ctx.createLinearGradient(barX, barY + barH, barX, barY);
      for (var gi = 0; gi <= 10; gi++) {
        var t = gi / 10;
        grad.addColorStop(t, CryoColorCovariateLegend.paletteScaleCSS(pal, t));
      }
      ctx.fillStyle = grad;
      ctx.fillRect(barX, barY, barW, barH);
      ctx.strokeStyle = "rgba(36, 59, 83, 0.15)";
      ctx.lineWidth = Math.max(1, s);
      ctx.strokeRect(barX, barY, barW, barH);
      ctx.fillStyle = "#243b53";
      var scaleVals = trajScatterColorLegendEl.querySelectorAll(
        ".cryo-traj-scatter-color-legend__scale-val"
      );
      for (var si = 0; si < scaleVals.length; si++) {
        var sv = scaleVals[si];
        ctx.font = fontSizePx(sv) + 'px Barlow, sans-serif';
        var bound = sv.getAttribute("data-legend-bound");
        ctx.textAlign = "right";
        ctx.textBaseline = bound === "min" ? "bottom" : "top";
        ctx.fillText(sv.textContent || "", relX(sv) + relW(sv), relY(sv) + (bound === "min" ? relH(sv) : 0));
      }
    }

    var itemEls = trajScatterColorLegendEl.querySelectorAll(".cryo-traj-scatter-color-legend__item");
    for (var ii = 0; ii < itemEls.length; ii++) {
      var itemEl = itemEls[ii];
      var swatchEl = itemEl.querySelector(".cryo-traj-scatter-color-legend__swatch");
      var labelEl = itemEl.querySelector(".cryo-traj-scatter-color-legend__label");
      if (swatchEl) {
        var sw = relW(swatchEl);
        var sh = relH(swatchEl);
        var sx = relX(swatchEl);
        var sy = relY(swatchEl);
        var bg = window.getComputedStyle(swatchEl).backgroundColor || "#888888";
        ctx.fillStyle = bg;
        ctx.fillRect(sx, sy, sw, sh);
        ctx.strokeStyle = "rgba(36, 59, 83, 0.15)";
        ctx.lineWidth = Math.max(1, s);
        ctx.strokeRect(sx, sy, sw, sh);
      }
      if (labelEl) {
        ctx.fillStyle = "#243b53";
        ctx.font = fontSizePx(labelEl) + 'px Barlow, sans-serif';
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(
          labelEl.textContent || "",
          relX(labelEl),
          relY(labelEl) + relH(labelEl) * 0.5
        );
      }
    }
    ctx.restore();
  }

  function scatterColorMode() {
    var meta = gd.layout && gd.layout.meta;
    if (meta && meta.cdrgn_color_mode) return String(meta.cdrgn_color_mode);
    var mc = gd.data && gd.data[0] && gd.data[0].marker && gd.data[0].marker.color;
    var mcLen = plotlyArrayLength(mc);
    if (isPlotlyArray(mc) && mcLen > 0 && typeof plotlyAt(mc, 0) === "string" && /^#/.test(String(plotlyAt(mc, 0)))) {
      return "discrete";
    }
    return "continuous";
  }

  function discreteScatterColorMap() {
    var out = Object.create(null);
    var leg = gd.layout && gd.layout.meta && gd.layout.meta.cdrgn_color_legend;
    if (!leg || leg.type !== "discrete" || !leg.items) return out;
    for (var li = 0; li < leg.items.length; li++) {
      var it = leg.items[li];
      if (!it || it.label == null || !it.color) continue;
      out[String(it.label)] = String(it.color);
    }
    return out;
  }

  function continuousHexFromCovariateValue(val) {
    if (typeof val !== "number" || !isFinite(val)) return null;
    var trace = gd.data && gd.data[0];
    var mk = (trace && trace.marker) || {};
    var cmin = mk.cmin;
    var cmax = mk.cmax;
    var leg = gd.layout && gd.layout.meta && gd.layout.meta.cdrgn_color_legend;
    if (leg && leg.type === "continuous") {
      if (cmin == null || !isFinite(cmin)) cmin = leg.min;
      if (cmax == null || !isFinite(cmax)) cmax = leg.max;
    }
    cmin = typeof cmin === "number" && isFinite(cmin) ? cmin : 0;
    cmax = typeof cmax === "number" && isFinite(cmax) ? cmax : 1;
    var span = cmax - cmin;
    var t = span > 0 ? (val - cmin) / span : 0.5;
    t = Math.max(0, Math.min(1, t));
    var pal = selectedTrajPalette();
    if (CryoColorCovariateLegend.hasPalette(pal)) {
      return CryoColorCovariateLegend.paletteScaleCSS(pal, t);
    }
    return null;
  }

  var PLOTLY = CryoPlotlyArrays;
  var customdataLength = PLOTLY.customdataLength;
  var plotlyArrayLength = PLOTLY.length;
  var isPlotlyArray = PLOTLY.isArray;
  var plotlyDataRowAsArray = PLOTLY.rowAsArray;

  // O(1) plot-row → scatter trace index. Linear scans per waypoint are
  // unusable on large stacks (rebuild / highlight / glyphs).
  var scatterRowToTraceIndexMap = null;
  var scatterRowToTraceIndexMapCd = null;
  var scatterRowToTraceIndexMapLen = -1;

  function invalidateScatterRowToTraceIndexMap() {
    scatterRowToTraceIndexMap = null;
    scatterRowToTraceIndexMapCd = null;
    scatterRowToTraceIndexMapLen = -1;
  }

  function ensureScatterRowToTraceIndexMap() {
    if (!gd.data || !gd.data[0] || !gd.data[0].customdata) {
      invalidateScatterRowToTraceIndexMap();
      return null;
    }
    var cd = gd.data[0].customdata;
    var len = customdataLength(cd);
    if (scatterRowToTraceIndexMap
        && scatterRowToTraceIndexMapCd === cd
        && scatterRowToTraceIndexMapLen === len) {
      return scatterRowToTraceIndexMap;
    }
    var map = new Map();
    for (var i = 0; i < len; i++) {
      var row = plotlyDataRowAsArray(PLOTLY.rowAt(cd, i));
      if (row.length < 2) continue;
      var rn = Number(row[1]);
      if (!Number.isFinite(rn) || map.has(rn)) continue;
      map.set(rn, i);
    }
    scatterRowToTraceIndexMap = map;
    scatterRowToTraceIndexMapCd = cd;
    scatterRowToTraceIndexMapLen = len;
    return map;
  }

  function scatterRowToTraceIndex(plotRow) {
    var want = Number(plotRow);
    if (!Number.isFinite(want)) return -1;
    var map = ensureScatterRowToTraceIndexMap();
    if (!map) return -1;
    var ti = map.get(want);
    return ti == null ? -1 : ti;
  }

  function rowFromPlotlyPointTraj(pt) {
    if (!pt) return NaN;
    var ptRow = plotlyDataRowAsArray(pt.customdata);
    if (ptRow.length > 1) {
      var r0 = Number(ptRow[1]);
      if (isFinite(r0)) return r0;
    }
    if (pt.pointIndex != null && gd.data && gd.data[0] && gd.data[0].customdata) {
      var row = plotlyDataRowAsArray(PLOTLY.rowAt(gd.data[0].customdata, pt.pointIndex));
      if (row.length > 1) {
        var r1 = Number(row[1]);
        if (isFinite(r1)) return r1;
      }
    }
    return NaN;
  }

  var pendingScatterPick = null;
  var queuedScatterPickNoteOn = false;
  var flushQueuedScatterPick = function() {};

  function directTraceClickXY(ev, pt) {
    var clickXY = (pt && pt.x != null && pt.y != null)
      ? [Number(pt.x), Number(pt.y)]
      : null;
    if (!clickXY || !Number.isFinite(clickXY[0]) || !Number.isFinite(clickXY[1])) {
      clickXY = ev && ev.event ? plotClickToData(ev.event, true) : null;
    }
    if (!clickXY || !Number.isFinite(clickXY[0]) || !Number.isFinite(clickXY[1])) return null;
    return [clickXY[0], clickXY[1]];
  }

  function showQueuedScatterPickNote(text) {
    queuedScatterPickNoteOn = true;
    plotStatusEl.textContent = text;
    plotStatusEl.style.display = "";
  }

  function clearQueuedScatterPickNote() {
    if (!queuedScatterPickNoteOn) return;
    queuedScatterPickNoteOn = false;
    plotStatusEl.textContent = "";
    plotStatusEl.style.display = "none";
  }

  function queueScatterPick(pick) {
    pendingScatterPick = pick;
    if (pick.kind === "direct") {
      showQueuedScatterPickNote(
        "This point will be added once the trajectory update finishes."
      );
      return;
    }
    showQueuedScatterPickNote(
      "The change to particle #" + String(pick.row)
      + " will be applied once the trajectory update finishes."
    );
  }

  function wireManualScatterParticlePick() {
    if (manualScatterPickWired) return;
    manualScatterPickWired = true;

    gd.on("plotly_hover", function(ev) {
      if (!ev || !ev.points || !ev.points.length) return;
      var pt = ev.points[0];
      if (pt.curveNumber !== 0) return;
      var row = rowFromPlotlyPointTraj(pt);
      trajScatterHoverPlotRow = isFinite(row) ? row : null;
    });
    gd.on("plotly_unhover", function() {
      trajScatterHoverPlotRow = null;
    });

    function handleWaypointScatterPick(row) {
      if (!isFinite(row)) return;
      if (manualCustomPlotRows.indexOf(row) >= 0) {
        toggleManualCustomPlotRowSelection(row);
        return;
      }
      var path = activeTrajectoryPath();
      if (path && path.kind === "waypoint" && typeof path.addParticleRow === "function") {
        path.addParticleRow(row, { activate: true });
        return;
      }
      registerManualCustomPlotRows([row], true);
    }

    function handleDirectTraceDoubleClick(ev, dataPt) {
      var path = activeTrajectoryPath();
      if (!path || path.kind !== "direct" || typeof path.addCoordinate !== "function") return;
      // Prefer exact click coordinates; fall back to the hovered particle XY.
      var xy = dataPt;
      if (!xy && Number.isFinite(trajScatterHoverPlotRow)) {
        xy = scatterXYForPlotRow(trajScatterHoverPlotRow);
      }
      if (!xy && ev && ev.event) {
        xy = plotClickToData(ev.event, true);
      }
      if (!xy) return;
      var result = path.addCoordinate(xy, {
        nPoints: currentNPoints(),
        nearestSegment: true
      });
      if (!result || !result.ok) return;
      resetAnchorPathOrderToDefault();
      syncDirectTraceVolumeChromeAfterPathMutation({
        forceExpand: true,
        ensureEndpointIds: true
      });
      fetchTrajectoryCoords();
    }

    flushQueuedScatterPick = function() {
      if (!pendingScatterPick || trajectoryAddPointsBusy()) return;
      var pick = pendingScatterPick;
      pendingScatterPick = null;
      clearQueuedScatterPickNote();
      if (pick.kind === "waypoint") handleWaypointScatterPick(pick.row);
      else if (pick.kind === "direct") handleDirectTraceDoubleClick(null, pick.xy);
    };

    gd.on("plotly_click", function(ev) {
      if (!ev.points || !ev.points.length) return;
      var pt = ev.points[0];
      if (pt.curveNumber !== 0) return;
      var row = rowFromPlotlyPointTraj(pt);
      var now = Date.now();
      var isDouble = (now - trajScatterLastClickAt) <= TRAJ_SCATTER_DOUBLE_CLICK_MS
        && (isFinite(row) ? row === trajScatterLastClickRow : !isFinite(trajScatterLastClickRow));
      trajScatterLastClickAt = now;
      trajScatterLastClickRow = row;

      if (trajectoryAddPointsBusy()) {
        // The plot stays usable for looking. A double-click that would change the
        // path is kept and applied when the in-flight update finishes.
        if (isManualTraversalMode() && isDouble) {
          var queuedRow = Number.isFinite(trajScatterHoverPlotRow)
            ? trajScatterHoverPlotRow
            : row;
          if (Number.isFinite(queuedRow)) queueScatterPick({ kind: "waypoint", row: queuedRow });
        } else if (directTraceTraversalMode() && isDouble) {
          var queuedXY = directTraceClickXY(ev, pt);
          if (queuedXY) queueScatterPick({ kind: "direct", xy: queuedXY });
        }
        return;
      }
      pendingScatterPick = null;
      clearQueuedScatterPickNote();

      if (isManualTraversalMode()) {
        // Choosing-waypoints mode: double-click adds the hovered (or clicked)
        // particle, or toggles an already-registered custom point.
        if (!isDouble) return;
        var addRow = Number.isFinite(trajScatterHoverPlotRow)
          ? trajScatterHoverPlotRow
          : row;
        handleWaypointScatterPick(addRow);
        return;
      }

      if (directTraceTraversalMode() && isDouble) {
        handleDirectTraceDoubleClick(ev, directTraceClickXY(ev, pt));
      }
    });
  }

  var TRAJ_MANUAL_SCATTER_DIM_OP = 0.12;
  var TRAJ_MANUAL_SCATTER_FOCUS_SIZE = 9;
  var TRAJ_SCATTER_MARKER_SIZE = 1.8;
  var TRAJ_SCATTER_MARKER_OPACITY = 0.5;
  var trajScatterBaseMarkerSize = TRAJ_SCATTER_MARKER_SIZE;

  function captureTrajScatterBaseMarkerSize(trace) {
    if (!trace || !trace.marker) return;
    var s = trace.marker.size;
    if (isPlotlyArray(s)) {
      var v = plotlyAt(s, 0);
      if (Number.isFinite(Number(v))) trajScatterBaseMarkerSize = Number(v);
      return;
    }
    if (Number.isFinite(Number(s))) trajScatterBaseMarkerSize = Number(s);
  }

  function traceBaseMarkerSize(trace) {
    if (trajScatterBaseMarkerSize != null && Number.isFinite(trajScatterBaseMarkerSize)) {
      return trajScatterBaseMarkerSize;
    }
    captureTrajScatterBaseMarkerSize(trace);
    return trajScatterBaseMarkerSize || TRAJ_SCATTER_MARKER_SIZE;
  }

  var manualScatterHighlightKey = "";
  var manualScatterHighlightActive = false;
  var volumeDisplayFocusEngaged = false;
  /** Last volume/slider focus used for scatter highlight; survives render resets. */
  var lastDisplayedVolumeFocusIndex = 0;
  /** True while snapVolumeFocusToActiveTick moves the display: the focus changes that causes are a
   *  stand-in, not a choice, and must not replace lastDisplayedVolumeFocusIndex. */
  var volumeFocusSnapInProgress = false;
  var volumeScatterHighlightRestyleGen = 0;

  function resetVolumeDisplayFocusEngaged() {
    volumeDisplayFocusEngaged = false;
  }

  function resetDisplayedVolumeFocusIndex() {
    lastDisplayedVolumeFocusIndex = 0;
    resetVolumeDisplayFocusEngaged();
  }

  function engageVolumeDisplayFocus() {
    volumeDisplayFocusEngaged = true;
    // Do not restore here: slider / keyboard focus changes call engage via
    // onFocusChange after setFocusIndex; restoring would snap back to the
    // previously remembered tick (often 0 on initial load).
    rememberDisplayedVolumeFocusIndex(currentVolumeFocusIndex());
  }

  function rememberDisplayedVolumeFocusIndex(idx) {
    idx = Math.floor(Number(idx));
    if (!Number.isFinite(idx) || idx < 0) return;
    if (volumeFocusSnapInProgress) return;
    lastDisplayedVolumeFocusIndex = idx;
  }

  /** The remembered focus is a volume of the current set that has not arrived yet. */
  function rememberedVolumeFocusPending() {
    var want = lastDisplayedVolumeFocusIndex;
    return want >= 0 && want < trajVolDisplay._volumeNavCount() && !trajVolDisplay._slotTickReadyAt(want);
  }

  /**
   * Move the display's focus to the nearest volume that is ready, starting from ``preferredIdx`` (default:
   * the remembered focus), and remember ``preferredIdx`` unless it lies outside the volume set. While
   * volumes still arrive, in whatever order their requests finish, the display may stand on a neighbour
   * for a moment; remembering the requested index (not the stand-in) lets a later arrival bring the
   * focus back, so the result does not depend on the arrival order.
   */
  function snapVolumeFocusToActiveTick(preferredIdx) {
    var preferred = preferredIdx != null ? preferredIdx : lastDisplayedVolumeFocusIndex;
    preferred = Math.floor(Number(preferred));
    if (!Number.isFinite(preferred) || preferred < 0) preferred = 0;
    var snapped;
    volumeFocusSnapInProgress = true;
    try {
      snapped = trajVolDisplay.snapFocusToReadyTick(preferred);
    } finally {
      volumeFocusSnapInProgress = false;
    }
    if (snapped >= 0) {
      rememberDisplayedVolumeFocusIndex(
        preferred < trajVolDisplay._volumeNavCount() ? preferred : snapped
      );
    }
    return snapped;
  }

  function trajectoryPathPointCountForHighlight() {
    var pts = trajXYPointsForHighlight();
    if (pts && pts.length >= 2) return pts.length;
    if (editableTrajXY && editableTrajXY.length >= 2) return editableTrajXY.length;
    if (anchorTrajXY && anchorTrajXY.length >= 2) return anchorTrajXY.length;
    if (startXY && endXY) return 2;
    return 0;
  }

  function clampTrajectoryHighlightIndex(idx, n) {
    n = Math.max(0, Math.floor(Number(n)) || 0);
    if (n < 1) return -1;
    idx = Math.floor(Number(idx));
    if (!Number.isFinite(idx) || idx < 0) return 0;
    return Math.max(0, Math.min(n - 1, idx));
  }

  function effectiveVolumeFocusIndex() {
    var n = trajectoryPathPointCountForHighlight();
    if (n < 1 && hasVolumeFocusDisplay()) {
      n = Math.max(n, currentVolumeCount() || 0);
    }
    if (n < 1) return -1;
    var idx;
    if (volumeDisplayFocusEngaged && hasVolumeFocusDisplay()) {
      idx = currentVolumeFocusIndex();
    } else if (volumeDisplayFocusEngaged) {
      idx = lastDisplayedVolumeFocusIndex;
    } else {
      // Initial load / while volumes render: keep a point highlighted.
      idx = lastDisplayedVolumeFocusIndex;
    }
    return clampTrajectoryHighlightIndex(idx, n);
  }

  function currentVolumeFocusIndex() {
    return trajVolDisplay.getFocusIndex();
  }

  function plotRowForAnalyzeVolumeId(volId) {
    volId = String(volId);
    if (isManualTraversalMode()) {
      var marker = manualMarkersByVolId[volId];
      if (!marker || marker.plot_row == null || !isFinite(Number(marker.plot_row))) return null;
      return Number(marker.plot_row);
    }
    if (anchorKmeansVolumeIds.length >= 2 && anchorIndicesActive) {
      for (var i = 0; i < anchorKmeansVolumeIds.length; i++) {
        if (String(anchorKmeansVolumeIds[i]) === volId && i < anchorIndicesActive.length) {
          return Number(anchorIndicesActive[i]);
        }
      }
    }
    return null;
  }

  function focusedAnalyzeVolumePlotRow() {
    var ids = activeAnalyzeVolumeIds();
    if (!ids.length) return null;
    var idx = effectiveVolumeFocusIndex();
    if (idx < 0 || idx >= ids.length) return null;
    return plotRowForAnalyzeVolumeId(ids[idx]);
  }

  function analyzeVolumeCatalogDisplayReady() {
    return volumesDisplayReady()
      || trajVolDisplay.hasChimeraxImages()
      || trajVolDisplay.hasInteractiveVolumes();
  }

  function analyzeVolumeHighlightTraceIndicesAllSelected() {
    var indices = [];
    var seen = {};
    var ids = activeAnalyzeVolumeIds();
    for (var i = 0; i < ids.length; i++) {
      var plotRow = plotRowForAnalyzeVolumeId(ids[i]);
      if (plotRow == null) continue;
      var ti = scatterRowToTraceIndex(plotRow);
      if (ti < 0 || seen[ti]) continue;
      seen[ti] = true;
      indices.push(ti);
    }
    if (isManualTraversalMode()) {
      for (var ci = 0; ci < manualActiveCustomPlotRows.length; ci++) {
        var customTi = scatterRowToTraceIndex(manualActiveCustomPlotRows[ci]);
        if (customTi < 0 || seen[customTi]) continue;
        seen[customTi] = true;
        indices.push(customTi);
      }
    }
    return indices;
  }

  function volumeDisplayBackendActive() {
    if (trajVolDisplay.backend) return trajVolDisplay.backend;
    return currentVolumeRenderBackend();
  }

  function hasVolumeFocusDisplay() {
    var backend = volumeDisplayBackendActive();
    if (backend === "chimerax") {
      return !!(trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages.length);
    }
    if (backend === "vtk") {
      return !!(trajVolDisplay.volumes && trajVolDisplay.volumes.length);
    }
    return false;
  }

  function manualVolumeHighlightTraceIndicesAllSelected() {
    return analyzeVolumeHighlightTraceIndicesAllSelected();
  }

  function trajectoryVolumeHighlightTraceIndices() {
    var focus = effectiveVolumeFocusIndex();
    if (focus < 0) return [];
    var ti = trajectoryHighlightTraceIndexAt(focus);
    return ti >= 0 ? [ti] : [];
  }

  function trajXYPointsForHighlight() {
    var payload = activeVolumePayload() || lastVolumePayload || {};
    if (payload.traj_xy && payload.traj_xy.length) return payload.traj_xy;
    if (anchorTrajXY && anchorTrajXY.length) return anchorTrajXY;
    if (editableTrajXY && editableTrajXY.length) return editableTrajXY;
    return null;
  }

  function trajectoryHighlightTraceIndexAt(pointIdx) {
    if (pointIdx < 0) return -1;
    var payload = activeVolumePayload() || lastVolumePayload || {};
    var rows = (payload.traj_rows && payload.traj_rows.length)
      ? payload.traj_rows
      : (trajPlotRows && trajPlotRows.length ? trajPlotRows : null);
    if (rows && pointIdx < rows.length) {
      var fromRow = scatterRowToTraceIndex(rows[pointIdx]);
      if (fromRow >= 0) return fromRow;
    }
    return nearestTraceIndexForTrajXYPoint(pointIdx);
  }

  function nearestTraceIndexForTrajXYPoint(pointIdx) {
    var pts = trajXYPointsForHighlight();
    if (!pts || pointIdx < 0 || pointIdx >= pts.length || !gd.data || !gd.data[0]) {
      return -1;
    }
    var px = Number(pts[pointIdx][0]);
    var py = Number(pts[pointIdx][1]);
    if (!isFinite(px) || !isFinite(py)) return -1;
    var trace = gd.data[0];
    var xs = trace.x;
    var ys = trace.y;
    var n = plotlyArrayLength(xs);
    if (!n) return -1;
    var best = -1;
    var bestD = Infinity;
    for (var i = 0; i < n; i++) {
      var x = Number(plotlyAt(xs, i));
      var y = Number(plotlyAt(ys, i));
      if (!isFinite(x) || !isFinite(y)) continue;
      var d = (x - px) * (x - px) + (y - py) * (y - py);
      if (d < bestD) {
        bestD = d;
        best = i;
      }
    }
    return best;
  }

  function trajectoryVolumeNavActive() {
    var nav = document.getElementById("traj-vol-volume-nav");
    if (!nav || nav.hidden || nav.getAttribute("aria-disabled") === "true") return false;
    if (isManualTraversalMode()) return true;
    if (analyzeVolumeCatalogSelectionActive() && hasVolumeFocusDisplay()) return true;
    return decodedTrajectoryVolumesVisible();
  }

  function volumeFocusHighlightTraceIndices() {
    var focus = effectiveVolumeFocusIndex();
    if (focus < 0) return null;
    if (analyzeVolumeCatalogSelectionActive()) {
      if (analyzeVolumeCatalogDisplayReady() && volumeDisplayFocusEngaged) {
        // Interpolated manual path: interior slider ticks have null volume ids but
        // still map to trajectory samples via traj_rows / traj_xy.
        if (isManualTraversalMode() && manualInterpolationArmed()) {
          return trajectoryVolumeHighlightTraceIndices();
        }
        if (isManualTraversalMode() && manualInterpolatedCatalogActive()
            && trajPlotRows && trajPlotRows.length > manualSelectedVolIds.length) {
          return trajectoryVolumeHighlightTraceIndices();
        }
        var plotRow = focusedAnalyzeVolumePlotRow();
        if (plotRow != null) {
          var focusedTi = scatterRowToTraceIndex(plotRow);
          if (focusedTi >= 0) return [focusedTi];
        }
      }
      // Catalog selected but volumes still rendering / focus not engaged yet:
      // fall through to trajectory-path highlight so a point stays selected.
    }
    if (trajectoryPathPointCountForHighlight() >= 2) {
      return trajectoryVolumeHighlightTraceIndices();
    }
    if ((hasGeneratedTrajectoryVolumes() || decodedTrajectoryVolumesVisible())
        && hasVolumeFocusDisplay()) {
      return trajectoryVolumeHighlightTraceIndices();
    }
    return null;
  }

  function manualVolumeHighlightTraceIndices() {
    var focused = volumeFocusHighlightTraceIndices();
    if (focused !== null) return focused;
    if (isManualTraversalMode() && volumeDisplayFocusEngaged) {
      return manualVolumeHighlightTraceIndicesAllSelected();
    }
    if (trajectoryPathPointCountForHighlight() >= 2) {
      return trajectoryVolumeHighlightTraceIndices();
    }
    return [];
  }

  function trajectoryVolumeFocusIndexForGlyphs() {
    var idx = effectiveVolumeFocusIndex();
    if (idx < 0) return -1;
    if (isManualTraversalMode() || anchorKmeansVolumeIds.length >= 2) {
      if (anchorTrajXY && anchorTrajXY.length >= 2) {
        if (anchorKmeansVolumeIds.length >= 2 && anchorIndicesActive && anchorIndicesActive.length >= 2
            && idx < anchorIndicesActive.length
            && anchorTrajXY.length > anchorIndicesActive.length) {
          return Math.max(0, Math.min(anchorIndicesActive.length - 1, idx));
        }
        return Math.max(0, Math.min(anchorTrajXY.length - 1, idx));
      }
      return idx;
    }
    return Math.max(0, idx);
  }

  function shouldSyncManualVolumeScatterHighlight() {
    if (isManualTraversalMode() && manualInterpolatedCatalogActive()) {
      // Still highlight the active trajectory sample on the path overlay /
      // nearest scatter point while interpolated volumes render.
      return trajectoryPathPointCountForHighlight() >= 2;
    }
    if (trajectoryPathPointCountForHighlight() >= 2) return true;
    if (!trajectoryVolumeNavActive()) return false;
    var backend = volumeDisplayBackendActive();
    if (backend !== "vtk" && backend !== "chimerax") return false;
    if (analyzeVolumeCatalogSelectionActive()) return analyzeVolumeCatalogDisplayReady();
    if (decodedTrajectoryVolumesVisible()) return true;
    return false;
  }

  function volumeScatterHighlightSelectionRestyle(indices) {
    var baseSize = traceBaseMarkerSize(gd.data[0]);
    // Waypoints and direct-trace: keep the particle-cloud size/opacity fixed.
    // Visit-order / volume-focus changes must only move trajectory glyphs, not
    // dim or enlarge scatter points.
    if (isManualTraversalMode()
        || (directTraceTraversalMode())) {
      return {
        selectedpoints: [indices.slice()],
        "marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
        "marker.size": [baseSize],
        "unselected.marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
        "selected.marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
        "selected.marker.size": [baseSize]
      };
    }
    return {
      selectedpoints: [indices.slice()],
      "marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
      "marker.size": [baseSize],
      "unselected.marker.opacity": [TRAJ_MANUAL_SCATTER_DIM_OP],
      "selected.marker.opacity": [1],
      "selected.marker.size": [TRAJ_MANUAL_SCATTER_FOCUS_SIZE]
    };
  }

  function resetVolumeScatterMarkerAesthetics() {
    volumeScatterHighlightRestyleGen++;
    manualScatterHighlightKey = "";
    manualScatterHighlightActive = false;
    if (!gd.data || !gd.data[0]) return;
    var trace = gd.data[0];
    var baseSize = traceBaseMarkerSize(trace);
    var restyle = {
      selectedpoints: [null],
      "marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
      "marker.size": [baseSize],
      "unselected.marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
      "selected.marker.opacity": [TRAJ_SCATTER_MARKER_OPACITY],
      "selected.marker.size": [baseSize]
    };
    if (trace.type === "scattergl") {
      var n = plotlyArrayLength(trace.x);
      if (n) {
        var mo = trace.marker && trace.marker.opacity;
        var ms = trace.marker && trace.marker.size;
        var perPointOp = mo && isPlotlyArray(mo) && plotlyArrayLength(mo) === n;
        var perPointSize = ms && isPlotlyArray(ms) && plotlyArrayLength(ms) === n;
        if (perPointOp) {
          var ops = new Array(n);
          for (var oi = 0; oi < n; oi++) ops[oi] = TRAJ_SCATTER_MARKER_OPACITY;
          restyle["marker.opacity"] = [ops];
        }
        if (perPointSize) {
          var sizes = new Array(n);
          for (var si = 0; si < n; si++) sizes[si] = baseSize;
          restyle["marker.size"] = [sizes];
        }
      }
    }
    try {
      var p = Plotly.restyle(gd, restyle, [0]);
      if (p && typeof p.then === "function") {
        p.then(function() { scheduleTrajScatterglPaintFlush(); });
      } else {
        scheduleTrajScatterglPaintFlush();
      }
    } catch (e) { /* ignore */ }
  }

  function clearManualVolumeScatterHighlight() {
    resetVolumeScatterMarkerAesthetics();
  }

  function scheduleTrajScatterglPaintFlush() {
    if (!gd.data || !gd.data[0] || gd.data[0].type !== "scattergl") return;
    var dm = gd.layout && gd.layout.dragmode != null ? gd.layout.dragmode : "pan";
    requestAnimationFrame(function() {
      requestAnimationFrame(function() {
        try {
          Plotly.relayout(gd, { dragmode: false });
          Plotly.relayout(gd, { dragmode: dm });
        } catch (e) {
          try {
            Plotly.relayout(gd, { dragmode: "pan" });
            Plotly.relayout(gd, { dragmode: dm });
          } catch (e2) { /* ignore */ }
        }
      });
    });
  }

  function applyVolumeFocusScatterHighlight(restyle) {
    if (!gd.data || !gd.data[0]) return;
    var gen = ++volumeScatterHighlightRestyleGen;
    try {
      var p = Plotly.restyle(gd, restyle, [0]);
      if (p && typeof p.then === "function") {
        p.then(function() {
          if (gen !== volumeScatterHighlightRestyleGen) return null;
          scheduleTrajScatterglPaintFlush();
        }).catch(function() { /* ignore */ });
      } else {
        scheduleTrajScatterglPaintFlush();
      }
    } catch (e) { /* ignore */ }
  }

  function syncManualVolumeScatterHighlight() {
    if (!shouldSyncManualVolumeScatterHighlight()) {
      if (manualScatterHighlightActive) {
        resetVolumeScatterMarkerAesthetics();
      }
      return;
    }
    var indices = manualVolumeHighlightTraceIndices();
    var focus = effectiveVolumeFocusIndex();
    // (while the remembered volume is still arriving, the display may stand on a neighbour: keep it)
    if (focus >= 0 && !rememberedVolumeFocusPending()) rememberDisplayedVolumeFocusIndex(focus);
    var key = String(focus) + ":" + indices.slice().sort(function(a, b) { return a - b; }).join(",");
    if (key === manualScatterHighlightKey) return;
    if (!indices.length) {
      if (manualScatterHighlightActive) {
        resetVolumeScatterMarkerAesthetics();
      }
      return;
    }
    manualScatterHighlightKey = key;
    manualScatterHighlightActive = true;
    applyVolumeFocusScatterHighlight(volumeScatterHighlightSelectionRestyle(indices));
  }

  function plotlyAt(arr, idx) {
    return PLOTLY.valueAt(arr, idx);
  }

  function scatterMarkerFillHexAtTraceIndex(ti) {
    if (ti < 0 || !gd.data || !gd.data[0]) return null;
    var full = gd._fullData && gd._fullData[0];
    if (full && full.marker && isPlotlyArray(full.marker.color)) {
      var fromFullVal = plotlyAt(full.marker.color, ti);
      if (fromFullVal != null) {
        var fromFull = plotlyColorToCss(fromFullVal);
        if (fromFull) return fromFull;
      }
    }
    var trace = gd.data[0];
    var mc = trace.marker && trace.marker.color;
    if (isPlotlyArray(mc)) {
      var directVal = plotlyAt(mc, ti);
      if (directVal != null) {
        var direct = plotlyColorToCss(directVal);
        if (direct) return direct;
        if (typeof directVal === "string" && /^#/.test(directVal)) return directVal;
      }
    }
    var cd = trace.customdata;
    var row = plotlyDataRowAsArray(PLOTLY.rowAt(cd, ti));
    var covKey = row.length >= 3 && row[2] != null ? String(row[2]) : "";
    if (scatterColorMode() === "discrete") {
      if (covKey && discreteScatterColorMap()[covKey]) return discreteScatterColorMap()[covKey];
      var dVal = plotlyAt(mc, ti);
      if (isPlotlyArray(mc) && dVal != null && typeof dVal === "string") return dVal;
    } else if (covKey !== "") {
      var cVal = parseFloat(covKey);
      if (isFinite(cVal)) {
        var fromVal = continuousHexFromCovariateValue(cVal);
        if (fromVal) return fromVal;
      }
      var cMc = plotlyAt(mc, ti);
      if (isPlotlyArray(mc) && cMc != null && typeof cMc === "number" && isFinite(cMc)) {
        return continuousHexFromCovariateValue(cMc);
      }
    }
    return null;
  }

  function scatterColorForPlotRow(plotRow, fallbackHex) {
    var ti = scatterRowToTraceIndex(plotRow);
    if (ti < 0) return fallbackHex;
    return scatterMarkerFillHexAtTraceIndex(ti) || fallbackHex;
  }

  function defaultTrajectoryPointColor(i, n, opts) {
    opts = opts || {};
    return "#243b53";
  }

  function buildTrajectoryMarkerArrays(pointCount, trajIndexMap, opts) {
    opts = opts || {};
    var n = (typeof pointCount === "number" && pointCount >= 2) ? pointCount : trajectoryLabelCount();
    var symbols = [];
    var colors = [];
    var sizes = [];
    var useCovColors = trajCovariateColoringActive();
    for (var ii = 0; ii < n; ii++) {
      var ti = (trajIndexMap && trajIndexMap[ii] != null) ? trajIndexMap[ii] : ii;
      symbols.push(TRAJ_MARKER_WAYPOINT);
      sizes.push(TRAJ_MARKER_SIZE_WAYPOINT);
      var fallback = defaultTrajectoryPointColor(ii, n, opts);
      if (useCovColors) {
        colors.push(trajCovariateColorAtIndex(ti, fallback));
      } else {
        colors.push(fallback);
      }
    }
    return { symbol: symbols, color: colors, size: sizes };
  }

  function clearTrajGlyphOverlay() {
    trajGlyphOverlayEl.innerHTML = "";
  }

  function glyphMarkerClass(symbol) {
    if (symbol === "square") return "cryo-traj-glyph-marker--square";
    if (symbol === "diamond") return "cryo-traj-glyph-marker--diamond";
    return "cryo-traj-glyph-marker--circle";
  }

  function activeTrajectoryPathXY() {
    var path = activeTrajectoryPath();
    if (path && typeof path.getPathXY === "function") {
      var pathXY = path.getPathXY();
      if (pathXY && pathXY.length >= 2) return pathXY;
    }
    return null;
  }

  function trajectoryOverlayPathPoints() {
    if (!isManualTraversalMode()) {
      ensureWaypointPathXYForOverlay();
    }
    if (isManualTraversalMode() && manualInterpolatedPathExpansionArmed()) {
      var manualPts = activeManualTrajectoryXY();
      if (manualPts && manualPts.length >= 2) return manualPts;
    }
    if (isManualTraversalMode()
        && (manualInterpolatedSnapArmed() || manualTrajectoryHasInteriorSamples())) {
      var manualPts = activeManualTrajectoryXY();
      if (manualPts && manualPts.length >= 2) return manualPts;
    }
    var pathXY = activeTrajectoryPathXY();
    if (pathXY && pathXY.length >= 2) {
      if (anchorIndicesActive || isManualTraversalMode() || !hasAnchorIndices()) return pathXY;
    }
    if (anchorTrajXY && anchorTrajXY.length >= 2) {
      if (anchorIndicesActive || isManualTraversalMode()) return anchorTrajXY;
    }
    if (!hasAnchorIndices() && editableTrajXY && editableTrajXY.length >= 2) {
      return editableTrajXY;
    }
    if (!hasAnchorIndices() && startXY && endXY) return [startXY, endXY];
    return null;
  }

  function anchorOnlyTrajXY(fullTraj, nAnchors) {
    if (!fullTraj || fullTraj.length < 2 || nAnchors < 2) return fullTraj;
    if (fullTraj.length <= nAnchors) return fullTraj;
    var perSeg = Math.max(1, Math.round((fullTraj.length - 1) / (nAnchors - 1)));
    var out = [];
    for (var i = 0; i < nAnchors; i++) {
      var idx = Math.min(i * perSeg, fullTraj.length - 1);
      out.push(fullTraj[idx]);
    }
    out[out.length - 1] = fullTraj[fullTraj.length - 1];
    return out;
  }

  function glyphColorForTrajectoryIndex(pathIdx, fallback) {
    if (trajMarkerColors && pathIdx >= 0 && pathIdx < trajMarkerColors.length
        && trajMarkerColors[pathIdx]) {
      return trajMarkerColors[pathIdx];
    }
    var ti = trajectoryHighlightTraceIndexAt(pathIdx);
    if (ti >= 0) return scatterMarkerFillHexAtTraceIndex(ti) || fallback;
    return fallback;
  }

  function trajAxisRangesFromRelayoutEvent(evt) {
    if (!evt || typeof evt !== "object") return null;
    var x0 = evt["xaxis.range[0]"];
    var x1 = evt["xaxis.range[1]"];
    var y0 = evt["yaxis.range[0]"];
    var y1 = evt["yaxis.range[1]"];
    if (x0 == null || x1 == null || y0 == null || y1 == null) return null;
    x0 = Number(x0);
    x1 = Number(x1);
    y0 = Number(y0);
    y1 = Number(y1);
    if (!Number.isFinite(x0) || !Number.isFinite(x1)
        || !Number.isFinite(y0) || !Number.isFinite(y1)) return null;
    if (x1 === x0 || y1 === y0) return null;
    return { xr: [x0, x1], yr: [y0, y1] };
  }

  function scheduleTrajGlyphOverlaySync() {
    if (trajGlyphOverlayRaf) cancelAnimationFrame(trajGlyphOverlayRaf);
    trajGlyphOverlayRaf = requestAnimationFrame(function() {
      trajGlyphOverlayRaf = 0;
      syncTrajGlyphOverlay();
    });
  }

  function appendTrajectoryGlyphPath(container) {
    // Always draw the dotted path in the HTML overlay so it sits above the
    // Scattergl particle cloud. Plotly SVG line traces render under WebGL.
    var pathPts = trajectoryOverlayPathPoints();
    if (!pathPts || pathPts.length < 2 || !container) return;
    var svgPts = [];
    for (var pi = 0; pi < pathPts.length; pi++) {
      var pt = dataToPlotStackXY(pathPts[pi][0], pathPts[pi][1]);
      if (pt) svgPts.push(pt[0].toFixed(2) + "," + pt[1].toFixed(2));
    }
    // Create the SVG element even when there are too few valid points for
    // a meaningful polyline segment; the dashboard smoke test asserts
    // presence of the element in the DOM.
    if (svgPts.length < 1) return;
    var svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
    svg.setAttribute("class", "cryo-traj-glyph-path-layer");
    svg.setAttribute("aria-hidden", "true");
    var poly = document.createElementNS("http://www.w3.org/2000/svg", "polyline");
    poly.setAttribute("class", "cryo-traj-glyph-path");
    poly.setAttribute("points", svgPts.join(" "));
    svg.appendChild(poly);
    container.appendChild(svg);
  }

  function collectTrajGlyphSpecs() {
    var specs = [];
    if (!isManualTraversalMode()) {
      ensureWaypointPathXYForOverlay();
    }
    ensureManualInterpolatedScatterPath();
    var manualPathXY = isManualTraversalMode() ? activeManualTrajectoryXY() : null;
    var pathXY = activeTrajectoryPathXY();
    var basePathXY = (manualPathXY && manualPathXY.length >= 2)
      ? manualPathXY
      : ((pathXY && pathXY.length >= 2) ? pathXY : anchorTrajXY);
    if (basePathXY && basePathXY.length >= 2 && (anchorIndicesActive || isManualTraversalMode())) {
      var glyphXY = basePathXY;
      var interpolated = isManualTraversalMode() && (
        (manualInterpolatedSnapArmed())
        || manualTrajectoryHasInteriorSamples()
        || manualVolumeSnapActive
        || manualParticleSnapPathActive
      );
      if (!interpolated && glyphXY.length > 40 && anchorIndicesActive && anchorIndicesActive.length >= 2) {
        glyphXY = anchorOnlyTrajXY(basePathXY, anchorIndicesActive.length);
      } else if (!interpolated && glyphXY.length > 40) {
        return specs;
      }
      var focusIdx = trajectoryVolumeFocusIndexForGlyphs();
      if (interpolated) {
        var interpLabels = buildTrajectoryPointLabels(glyphXY.length);
        var mkInterp = buildTrajectoryMarkerArrays(glyphXY.length, null, { endpointStyle: true });
        for (var ii = 0; ii < glyphXY.length; ii++) {
          specs.push({
            x: glyphXY[ii][0],
            y: glyphXY[ii][1],
            labelHtml: interpLabels[ii],
            color: glyphColorForTrajectoryIndex(ii, mkInterp.color[ii]),
            symbol: mkInterp.symbol[ii],
            size: mkInterp.size[ii],
            labelSize: TRAJ_TEXTFONT_SIZE,
            focused: focusIdx >= 0 && ii === focusIdx
          });
        }
        return specs;
      }
      var trajMap = anchorGlyphTrajIndexMap(
        glyphXY.length,
        basePathXY.length,
        anchorIndicesActive ? anchorIndicesActive.length : glyphXY.length
      );
      var anchorMk = buildTrajectoryMarkerArrays(glyphXY.length, trajMap, { focusIdx: focusIdx });
      var anchorLabels = buildTrajectoryPointLabels(glyphXY.length);
      for (var ai = 0; ai < glyphXY.length; ai++) {
        specs.push({
          x: glyphXY[ai][0],
          y: glyphXY[ai][1],
          labelHtml: anchorLabels[ai] || String(ai + 1),
          color: anchorMk.color[ai],
          symbol: anchorMk.symbol[ai],
          size: TRAJ_ANCHOR_MARKER_SIZE,
          labelSize: TRAJ_ANCHOR_TEXTFONT_SIZE,
          labelClass: "cryo-traj-glyph-label--inset",
          focused: ai === focusIdx
        });
      }
      return specs;
    }
    if (!hasAnchorIndices() && editableTrajXY && editableTrajXY.length >= 2) {
      var n = editableTrajXY.length;
      var labels = buildTrajectoryPointLabels(n);
      var glyphFocusIdx = trajectoryVolumeFocusIndexForGlyphs();
      var mkOpts = glyphFocusIdx >= 0 ? { focusIdx: glyphFocusIdx } : { endpointStyle: true };
      var mk = buildTrajectoryMarkerArrays(n, null, mkOpts);
      for (var ei = 0; ei < n; ei++) {
        specs.push({
          x: editableTrajXY[ei][0],
          y: editableTrajXY[ei][1],
          labelHtml: labels[ei],
          color: mk.color[ei],
          symbol: mk.symbol[ei],
          size: mk.size[ei],
          labelSize: TRAJ_TEXTFONT_SIZE,
          focused: glyphFocusIdx >= 0 && ei === glyphFocusIdx
        });
      }
      return specs;
    }
    if (startXY && endXY) {
      var nLbl = trajectoryLabelCount();
      var lastTrajIdx = (trajPlotRows && trajPlotRows.length >= 2)
        ? trajPlotRows.length - 1
        : 1;
      var mkEp = buildTrajectoryMarkerArrays(2, [0, lastTrajIdx], { endpointStyle: true });
      var epLabels = buildTrajectoryPointLabels(2);
      if (nLbl > 2) epLabels = ["1", String(nLbl)];
      specs.push({
        x: startXY[0],
        y: startXY[1],
        labelHtml: epLabels[0],
        color: mkEp.color[0],
        symbol: mkEp.symbol[0],
        size: mkEp.size[0],
        labelSize: TRAJ_TEXTFONT_SIZE
      });
      specs.push({
        x: endXY[0],
        y: endXY[1],
        labelHtml: epLabels[1],
        color: mkEp.color[1],
        symbol: mkEp.symbol[1],
        size: mkEp.size[1],
        labelSize: TRAJ_TEXTFONT_SIZE
      });
    }
    return specs;
  }

  function syncTrajGlyphOverlay() {
    clearTrajGlyphOverlay();
    if (!gd._fullLayout) return;
    appendTrajectoryGlyphPath(trajGlyphOverlayEl);
    var specs = collectTrajGlyphSpecs();
    var stableGlyphFocus = manualInterpolatedCatalogActive();
    for (var i = 0; i < specs.length; i++) {
      var spec = specs[i];
      var pt = dataToPlotStackXY(spec.x, spec.y);
      if (!pt) continue;
      var sizePx = Number(spec.size) || TRAJ_MARKER_SIZE_WAYPOINT;
      if (spec.focused && !stableGlyphFocus) {
        sizePx = Math.max(sizePx + 4, Math.round(sizePx * 1.2));
      }
      var baseColor = spec.color || "#243b53";
      var displayColor = spec.focused
        ? trajGlyphFocusHighlightColor(baseColor)
        : baseColor;
      var markerEl = document.createElement("div");
      markerEl.className = "cryo-traj-glyph-marker " + glyphMarkerClass(spec.symbol);
      if (spec.focused && !stableGlyphFocus) markerEl.classList.add("cryo-traj-glyph-marker--focus");
      markerEl.style.left = pt[0] + "px";
      markerEl.style.top = pt[1] + "px";
      markerEl.style.width = sizePx + "px";
      markerEl.style.height = sizePx + "px";
      markerEl.style.backgroundColor = displayColor;
      var numEl = document.createElement("span");
      numEl.className = "cryo-traj-glyph-marker__num";
      var rawLabel = String(spec.labelHtml || "").replace(/<[^>]*>/g, "").trim();
      numEl.textContent = rawLabel || String(i + 1);
      var fontPx = Math.max(9, Math.min(14, Math.round(sizePx * 0.55)));
      if (rawLabel.length >= 2) fontPx = Math.max(8, fontPx - 1);
      numEl.style.fontSize = fontPx + "px";
      markerEl.appendChild(numEl);
      trajGlyphOverlayEl.appendChild(markerEl);
    }
  }

  function wireTrajectoryGlyphOverlayHook() {
    if (trajOutlineHookWired) return;
    trajOutlineHookWired = true;
    gd.on("plotly_afterplot", scheduleTrajGlyphOverlaySync);
    gd.on("plotly_relayout", function() {
      trajGlyphPanAxisRanges = null;
      scheduleTrajGlyphOverlaySync();
    });
    gd.on("plotly_relayouting", function(evt) {
      var ranges = trajAxisRangesFromRelayoutEvent(evt);
      if (ranges) {
        trajGlyphPanAxisRanges = ranges;
        scheduleTrajGlyphOverlaySync();
      }
    });
  }

  function finishTrajectoryOverlayDraw(plotPromise) {
    wireTrajectoryGlyphOverlayHook();
    function run() {
      scheduleTrajGlyphOverlaySync();
    }
    if (plotPromise && typeof plotPromise.then === "function") {
      plotPromise.then(run);
    } else {
      run();
    }
  }

  function removeOverlayTraces() {
    clearTrajGlyphOverlay();
    if (!gd.data) return;
    var toRemove = [];
    for (var i = gd.data.length - 1; i >= 1; i--) toRemove.push(i);
    if (toRemove.length) {
      try { Plotly.deleteTraces(gd, toRemove); } catch (e) { /* ignore */ }
    }
  }

  function drawTrajLineTrace(xs, ys, lineWidth) {
    return {
      x: xs,
      y: ys,
      mode: "lines",
      type: "scatter",
      // Keep a Plotly line trace for geometry/state, but hide it: Scattergl
      // paints above SVG traces, so the visible dotted path is the HTML overlay.
      line: { color: "#c4703a", width: lineWidth || 2.2, dash: "dot" },
      opacity: 0,
      hoverinfo: "skip",
      showlegend: false
    };
  }

  function drawAnchorPolyline(traj_xy) {
    if (!gd.data || !traj_xy || traj_xy.length < 2) return;
    removeOverlayTraces();
    var xs = traj_xy.map(function(p) { return p[0]; });
    var ys = traj_xy.map(function(p) { return p[1]; });
    finishTrajectoryOverlayDraw(Plotly.addTraces(gd, [drawTrajLineTrace(xs, ys, 2.5)]));
  }

  function drawLineAndEndpoints(sx, sy, ex, ey) {
    removeOverlayTraces();
    finishTrajectoryOverlayDraw(Plotly.addTraces(gd, [
      drawTrajLineTrace([sx, ex], [sy, ey], 2.5)
    ]));
  }

  function drawEditableTrajectory(points) {
    if (!gd.data || !points || points.length < 2) return;
    removeOverlayTraces();
    var xs = points.map(function(p) { return p[0]; });
    var ys = points.map(function(p) { return p[1]; });
    finishTrajectoryOverlayDraw(Plotly.addTraces(gd, [drawTrajLineTrace(xs, ys, 2.2)]));
  }

  function applyTrajectoryCoordsPayload(j, opts) {
    if (!j || !j.ok) return;
    opts = opts || {};
    if (opts.colorsOnly) {
      if (j.traj_marker_colors && j.traj_marker_colors.length) {
        trajMarkerColors = j.traj_marker_colors.map(function(c) {
          return (c == null || c === "") ? null : String(c);
        });
      } else if (!sc.value || sc.value === "none") {
        trajMarkerColors = null;
      }
      scheduleTrajGlyphOverlaySync();
      return;
    }
    // Volume/coords APIs return particle-plot XY for anchors; keep the client
    // direct-line densify (PC/catalog marker polyline) unless explicitly replaced.
    var preserveDirectXY = shouldPreserveManualDirectLinePathXY(opts);
    // nearest↔direct mode switch: keep the live polyline so rendered volumes
    // are not reseated onto rounded / rebuilt coordinates.
    if (opts.preserveDirectTracePathXY) preserveDirectXY = true;
    var preservedDirectXY = preserveDirectXY && snapshotManualDirectLinePathXY();
    if (opts.preserveDirectTracePathXY && editableTrajXY && editableTrajXY.length >= 2) {
      preservedDirectXY = editableTrajXY.map(function(p) {
        return [Number(p[0]), Number(p[1])];
      });
    }
    var preserveWaypointGeometry = !!opts.preserveWaypointGeometry
      || !!opts.preserveDirectTracePathXY;
    onAnchorPathOrderResponse(j);
    if (!preserveWaypointGeometry) removeTrajectorySampleMarkersOnly();
    var path = activeTrajectoryPath();
    if (path && typeof path.applyCoordsPayload === "function") {
      path.applyCoordsPayload(j, { preserveWaypointGeometry: preserveWaypointGeometry });
    } else {
      if (j.traj_marker_colors && j.traj_marker_colors.length) {
        trajMarkerColors = j.traj_marker_colors.map(function(c) {
          return (c == null || c === "") ? null : String(c);
        });
      } else if (!sc.value || sc.value === "none") {
        trajMarkerColors = null;
      }
      if (!preserveWaypointGeometry && j.traj_rows && j.traj_rows.length) {
        trajPlotRows = j.traj_rows.map(function(r) { return Number(r); });
      } else if (!preserveWaypointGeometry && trajectoryMode !== "nearest") {
        trajPlotRows = null;
      }
      if (hasAnchorIndices() && j.traj_xy) {
        if (preserveWaypointGeometry) {
          // Decode-only responses may carry server-sampled traj_xy. Do not let
          // them promote waypoint paths into densified sample paths.
        } else {
          anchorTrajXY = j.traj_xy.map(function(p) { return [Number(p[0]), Number(p[1])]; });
        }
        if (!preserveWaypointGeometry && j.traj_rows && j.traj_rows.length >= 2) {
          trajPlotRows = j.traj_rows.map(function(r) { return Number(r); });
          if (j.traj_xy.length === trajPlotRows.length) {
            manualInterpTrajectoryCount = anchorTrajXY.length;
          } else {
            var rebuilt = trajXYFromPlotRows(trajPlotRows);
            if (rebuilt && rebuilt.length === trajPlotRows.length) {
              anchorTrajXY = rebuilt;
              manualInterpTrajectoryCount = anchorTrajXY.length;
            }
          }
        } else if (!preserveWaypointGeometry) {
          manualInterpTrajectoryCount = anchorTrajXY.length;
        }
        if (!preserveWaypointGeometry) {
          lastLatentTrajectoryPointCount = manualInterpTrajectoryCount;
          editableTrajXY = null;
          if (!isManualTraversalMode()) redrawTrajectoryOverlay();
        }
      } else if (!preserveWaypointGeometry && j.traj_xy && j.traj_xy.length) {
        editableTrajXY = j.traj_xy.map(function(p) { return [Number(p[0]), Number(p[1])]; });
        lastLatentTrajectoryPointCount = editableTrajXY.length;
        redrawTrajectoryOverlay();
      }
    }
    if (preservedDirectXY && !opts.preserveDirectTracePathXY) {
      restoreManualDirectLinePathXY(preservedDirectXY);
    }
    if (opts.preserveDirectTracePathXY && preservedDirectXY && preservedDirectXY.length >= 2) {
      editableTrajXY = preservedDirectXY.map(function(p) {
        return [Number(p[0]), Number(p[1])];
      });
      startXY = editableTrajXY[0].slice();
      endXY = editableTrajXY[editableTrajXY.length - 1].slice();
      lastLatentTrajectoryPointCount = editableTrajXY.length;
      var keepPath = activeTrajectoryPath();
      if (keepPath && typeof keepPath.setEditableXY === "function") {
        keepPath.setEditableXY(editableTrajXY);
        if (typeof keepPath.setEndpoints === "function") {
          keepPath.setEndpoints(startXY, endXY);
        }
      }
    }
    if (!preserveWaypointGeometry && anchorTrajXY && anchorTrajXY.length) {
      lastLatentTrajectoryPointCount = Math.max(
        lastLatentTrajectoryPointCount || 0,
        anchorTrajXY.length
      );
    } else if (!preserveWaypointGeometry && editableTrajXY && editableTrajXY.length) {
      lastLatentTrajectoryPointCount = Math.max(
        lastLatentTrajectoryPointCount || 0,
        editableTrajXY.length
      );
    }
    if (!preserveWaypointGeometry && j.z_traj && j.z_traj.length >= 2) {
      lastLatentTrajectoryPointCount = Math.max(
        lastLatentTrajectoryPointCount || 0,
        j.z_traj.length
      );
    }
    if (j.z_path_txt) {
      applyTrajectoryZPanelFromPayload(j);
    } else {
      clearTrajectoryZPanel();
    }
    if (!isManualTraversalMode() || preservedDirectXY) {
      redrawTrajectoryOverlay();
      scheduleTrajGlyphOverlaySync();
    }
    // Nearest mode re-snaps to particles: invalidate only samples that moved.
    // Already-on-particle points (and their ticks) keep decoded status.
    // Direct mode keeps freely moved points marked as detached (traj-vol labels).
    if (trajectoryMode === "nearest"
        && !preserveWaypointGeometry
        && ((j.traj_rows && j.traj_rows.length >= 2)
            || (editableTrajXY && editableTrajXY.length >= 2))) {
      reconcileDecodedVolumesToLivePathXY(
        editableTrajXY
          || (j.traj_xy
            ? j.traj_xy.map(function(p) { return [Number(p[0]), Number(p[1])]; })
            : null)
      );
    } else if (opts.restampDirectEndpointCatalog
        && isScatterDirectOrNearestMode() && !hasAnchorIndices()) {
      syncDirectTraceEndpointCatalogFromPath({
        handoffOrReset: true,
        syncSession: opts.syncSessionOnEndpointRestamp !== false
      });
      syncManualVolumeSliderTickLabels();
    } else {
      syncManualVolumeSliderTickLabels();
    }
    // Keep a trajectory sample highlighted whenever the path exists, including
    // while volumes are still rendering (defaults to first / last-displayed).
    if (trajectoryPathPointCountForHighlight() >= 2
        || ((hasGeneratedTrajectoryVolumes() || decodedTrajectoryVolumesVisible())
            && hasVolumeFocusDisplay())) {
      syncManualVolumeScatterHighlight();
      syncTrajGlyphOverlay();
    }
    if (trajectoryVolumeDisplayReorderPending && !isManualTraversalMode()) {
      if (j.anchor_indices && j.anchor_indices.length >= 2) {
        anchorIndicesActive = j.anchor_indices.map(function(r) { return Number(r); });
      }
      if (j.kmeans_volume_ids && j.kmeans_volume_ids.length >= 2) {
        anchorKmeansVolumeIds = j.kmeans_volume_ids.slice();
      }
      finishAnchorPathOrderVolumePreserveIfPending({ restoreAfterChrome: true });
    }
    if (!preserveWaypointGeometry && j.traj_rows && j.traj_xy
        && j.traj_rows.length === j.traj_xy.length
        && j.traj_rows.length >= 2) {
      rememberPlotRowXYList(j.traj_rows, j.traj_xy);
    }
    var registeredDirectTraceOther = false;
    if (trajectoryMode === "nearest"
        && !preserveWaypointGeometry
        && directTraceTraversalMode()) {
      var snapRows = (j.traj_rows && j.traj_rows.length >= 2)
        ? j.traj_rows
        : (trajPlotRows && trajPlotRows.length >= 2 ? trajPlotRows : null);
      if (snapRows) {
        registeredDirectTraceOther = registerDirectTraceSnappedPathAsOtherWaypoints(snapRows);
      }
    }
    if (trajectoryMode === "nearest"
        && ((manualVolumeSelectionActive())
            || registeredDirectTraceOther
            || (manualCustomPlotRows && manualCustomPlotRows.length > 0))) {
      scheduleManualParticleSetPickerRefresh();
    }
  }

  function scheduleCoordsAfterDrag() {
    if (anchorIndicesActive && anchorIndicesActive.length >= 2) return;
    if (coordsDragTimer) {
      clearTimeout(coordsDragTimer);
      coordsDragTimer = 0;
    }
    coordsDragTimer = setTimeout(function() {
      coordsDragTimer = 0;
      fetchTrajectoryCoords({
        preserveGeneratedVolumes: hasNonStaleDecodedTrajectoryVolumes()
      });
    }, 300);
  }

  function fetchTrajectoryCoords(opts) {
    opts = opts || {};
    var colorsOnly = !!opts.colorsOnly;
    if (!colorsOnly
        && !shouldPreserveTrajectoryVolumesOnCoordsFetch(opts)
        && !shouldPreserveAnalyzeVolumeDisplayOnCoordsRefresh()
        && !trajectoryVolumeFetchInFlight
        && !hasNonStaleDecodedTrajectoryVolumes()) {
      setGeneratedVolumesState("", 0);
    }
    if (hasAnchorIndices()) {
      var myIdA = ++coordsRequestId;
      beginTrajectoryCoordsFetch();
      var anchorBody;
      if (colorsOnly) {
        // Colour refresh must keep the existing path length / particle slots.
        var colorPathXY = (activeTrajectoryPathXY())
          || ((anchorTrajXY && anchorTrajXY.length >= 2) ? anchorTrajXY : null);
        var colorRows = (trajPlotRows && trajPlotRows.length >= 2)
          ? trajPlotRows
          : anchorIndicesActive;
        anchorBody = Object.assign({
          anchor_indices: colorRows && colorRows.length >= 2
            ? colorRows
            : anchorIndicesActive,
          mode: "direct",
          n_points: 0,
          x: sx.value,
          y: sy.value
        }, trajColorPayloadFields(), { anchor_path_order: "preserve" });
        if (colorPathXY && colorPathXY.length >= 2) {
          anchorBody.traj_xy = colorPathXY;
        }
      } else {
        anchorBody = Object.assign({
          anchor_indices: anchorIndicesActive,
          mode: currentAnchorTraversalMode(),
          n_points: requestedAnchorNPoints(currentAnchorTraversalMode()),
          max_neighbors: currentMaxNeighbors(),
          avg_neighbors: currentAvgNeighbors(),
          x: sx.value,
          y: sy.value
        }, trajColorPayloadFields(), trajAnchorPathOrderFields(), manualTrajectorySnapFields());
      }
      fetch(pageCfg.urls.apiTrajectoryCoords, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(anchorBody)
      })
        .then(jsonReply)
        .then(function(res) {
          if (myIdA !== coordsRequestId) return;
          if (!res.ok) {
            trajectoryVolumeDisplayReorderPending = false;
            anchorPathOrderVolumeSnapshot = null;
            cancelAnchorPathOrderRequest();
            setTrajFailure(res.j.error || "Could not compute latent z.");
            return;
          }
          applyTrajectoryCoordsPayload(res.j, {
            colorsOnly: colorsOnly,
            anchorPathOrderChange: !!opts.anchorPathOrderChange,
            preserveDirectLineXY: opts.preserveDirectLineXY,
            replacePathXY: !!opts.replacePathXY
          });
          if (!colorsOnly) {
            redrawTrajectoryOverlay();
            onTrajectoryPathCoordsReady();
          }
        })
        .catch(function(err) {
          if (myIdA !== coordsRequestId) return;
          console.error(err);
          trajectoryVolumeDisplayReorderPending = false;
          anchorPathOrderVolumeSnapshot = null;
          cancelAnchorPathOrderRequest();
          setTrajStatus("Latent z request failed.", false);
        })
        .finally(function() {
          endTrajectoryCoordsFetch();
        });
      return;
    }
    if (!startXY || !endXY) return;
    var myId = ++coordsRequestId;
    beginTrajectoryCoordsFetch();
    // Arm from the polyline we are about to send so reconcile compares against
    // the true pre-snap samples (mode switch / drag), not a stale snapshot.
    if (!colorsOnly && trajectoryMode === "nearest") {
      armNearestSnapVolumeReconcile(editableTrajXY);
    }
    var payload = Object.assign({
      mode: colorsOnly ? "direct" : trajectoryMode,
      start: startXY,
      end: endXY,
      x: sx.value,
      y: sy.value,
      n_points: Math.max(
        2,
        currentNPoints(),
        (editableTrajXY && editableTrajXY.length) || 0
      )
    }, trajColorPayloadFields());
    if (editableTrajXY && editableTrajXY.length >= 2) {
      payload.traj_xy = editableTrajXY;
    }
    fetch(pageCfg.urls.apiTrajectoryCoords, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload)
    })
      .then(jsonReply)
      .then(function(res) {
        if (myId !== coordsRequestId) return;
        if (!res.ok) {
          trajectoryVolumeDisplayReorderPending = false;
          anchorPathOrderVolumeSnapshot = null;
          cancelAnchorPathOrderRequest();
          setTrajFailure(res.j.error || "Could not compute latent z.");
          return;
        }
        applyTrajectoryCoordsPayload(res.j, {
          colorsOnly: colorsOnly,
          preserveDirectLineXY: opts.preserveDirectLineXY,
          preserveDirectTracePathXY: !!opts.preserveDirectTracePathXY,
          replacePathXY: !!opts.replacePathXY
        });
        if (!colorsOnly) onTrajectoryPathCoordsReady();
      })
      .catch(function(err) {
        if (myId !== coordsRequestId) return;
        console.error(err);
        trajectoryVolumeDisplayReorderPending = false;
        anchorPathOrderVolumeSnapshot = null;
        cancelAnchorPathOrderRequest();
        setTrajStatus("Latent z request failed.", false);
      })
      .finally(function() {
        endTrajectoryCoordsFetch();
      });
  }

  /* ── Volume column ── */
  function reversePermutation(n) {
    n = Math.floor(Number(n));
    if (!Number.isFinite(n) || n < 2) return [];
    var perm = new Array(n);
    for (var i = 0; i < n; i++) perm[i] = n - 1 - i;
    return perm;
  }

  function applyArrayPermutation(arr, perm) {
    if (!arr || !perm || !perm.length) return arr ? arr.slice() : [];
    var n = perm.length;
    var out = new Array(n);
    for (var i = 0; i < n; i++) {
      var src = perm[i];
      out[i] = (src >= 0 && src < arr.length) ? arr[src] : null;
    }
    return out;
  }

  function ensureSparseSlotArray(arr, n) {
    n = Math.max(0, Math.floor(Number(n)));
    var out = Array.isArray(arr) ? arr.slice() : [];
    while (out.length < n) out.push(null);
    if (out.length > n) out.length = n;
    return out;
  }

  function volumeColumnEntriesFromDom() {
    var entries = [];
    var cells = trajVolColumn.children;
    for (var i = 0; i < cells.length; i++) {
      entries.push({
        mainImg: cells[i].querySelector(".cryo-traj-vol-main"),
        meta: cells[i].querySelector(".cryo-traj-vol-meta"),
        inset: cells[i].querySelector(".cryo-traj-vol-inset"),
        insetImg: cells[i].querySelector(".cryo-traj-vol-inset img")
      });
    }
    return entries;
  }

  function refreshVolumeColumnFromPayload(payload, slotCount) {
    if (!payload) return;
    slotCount = Math.max(0, Math.floor(Number(slotCount)));
    if (!slotCount) return;
    var imgs = ensureSparseSlotArray(payload.images || [], slotCount);
    var cells = trajVolColumn.children;
    if (cells.length === slotCount) {
      var entries = volumeColumnEntriesFromDom();
      for (var i = 0; i < entries.length && i < imgs.length; i++) {
        entries[i].mainImg.src = imgs[i] ? chimeraxImageSrc(imgs[i]) : "";
      }
      applyVolumeCellAnnotations(entries, payload);
      return;
    }
    renderChimeraxVolumeGallery(payload);
  }

  function applyVolumeDisplayReorder(perm, payload, prevFocus) {
    if (!perm || perm.length < 2) return;
    payload = payload || lastVolumePayload || volumePayload();
    if (!payload) return;
    var n = perm.length;
    var nextFocus = mapFocusIndexForPermutation(perm, prevFocus);
    var navN = trajVolDisplay._volumeNavCount();
    if (!navN && trajVolDisplay.volumes && trajVolDisplay.volumes.length) {
      navN = trajVolDisplay.volumes.length;
    }
    if (!navN && trajVolDisplay.chimeraxImages && trajVolDisplay.chimeraxImages.length) {
      navN = trajVolDisplay.chimeraxImages.length;
    }
    if (navN === n) {
      trajVolDisplay.reorderVolumeSlots(perm, { focusIndex: nextFocus });
      if (bottomVolExpanded) {
        refreshVolumeColumnFromPayload(payload, n);
      }
      syncManualVolumeScatterHighlight();
      syncTrajGlyphOverlay();
      refreshChimeraxWarning();
      return;
    }
    var vols = ensureSparseSlotArray(payload.volumes || [], n);
    var imgs = ensureSparseSlotArray(payload.images || [], n);
    trajVolDisplay.loadPayload({
      volumes: vols,
      images: imgs,
      expectedVolumeCount: n
    }, { deferRender: true });
    if (nextFocus != null) {
      trajVolDisplay.setFocusIndex(nextFocus);
    } else if (trajVolDisplay.backend === "chimerax") {
      trajVolDisplay._renderChimerax();
    } else if (trajVolDisplay.backend === "vtk") {
      trajVolDisplay._renderVtk();
    } else {
      trajVolDisplay._renderCurrent();
    }
    if (bottomVolExpanded) {
      refreshVolumeColumnFromPayload(payload, n);
    }
    syncManualVolumeScatterHighlight();
    syncTrajGlyphOverlay();
    refreshChimeraxWarning();
  }

  function buildVolumeColumn(n) {
    revokeChimeraxGalleryObjectUrls();
    trajVolColumn.innerHTML = "";
    var entries = [];
    for (var i = 0; i < n; i++) {
      var cell = document.createElement("div");
      cell.className = "cryo-traj-vol-cell";
      var mainImg = document.createElement("img");
      mainImg.className = "cryo-traj-vol-main";
      mainImg.src = "";
      mainImg.alt = "Volume " + (i + 1);
      var lbl = document.createElement("span");
      lbl.className = "cryo-traj-vol-label";
      lbl.textContent = String(i + 1);
      var meta = document.createElement("div");
      meta.className = "cryo-traj-vol-meta";
      meta.setAttribute("aria-hidden", "true");
      var inset = document.createElement("div");
      inset.className = "cryo-traj-vol-inset";
      var insetImg = document.createElement("img");
      insetImg.alt = "";
      inset.appendChild(insetImg);
      cell.appendChild(mainImg);
      cell.appendChild(lbl);
      cell.appendChild(meta);
      cell.appendChild(inset);
      trajVolColumn.appendChild(cell);
      entries.push({
        mainImg: mainImg,
        meta: meta,
        inset: inset,
        insetImg: insetImg
      });
    }
    return entries;
  }

  /* ── Generate trajectory volumes ── */


  function commitScatterEndpointSeed(vols, imgs, ids, expectedN, opts) {
    opts = opts || {};
    var patch = { expectedVolumeCount: expectedN };
    if (Array.isArray(vols)) patch.volumes = vols.slice();
    if (Array.isArray(imgs)) patch.images = imgs.slice();
    if (Array.isArray(ids)) patch.ids = ids.slice();
    patchVolumePayload(patch, Object.assign({ skipLastPayload: true }, opts));
  }

  function generateTrajectory() {
    var endpointSeedVols = null;
    var endpointSeedImgs = null;
    // Snapshot of the previous ChimeraX volume-cache token before we start
    // a partial decode. We may need this to re-render tail indices that
    // should already have PNGs.
    var preDecodeTrajectoryVolumeCacheId = lastTrajectoryVolumeCacheId;
    var preDecodeTrajectoryVolumeCacheSlotIndices = lastTrajectoryVolumeCacheSlotIndices;
    // Snapshot of already-ready ChimeraX PNGs before starting a partial decode.
    // For partial decode, the backend returns `null` placeholders for indices
    // that are already decoded; we must preserve those indices by overlaying
    // onto this pre-decode snapshot.
    var preDecodeChimeraxImagesSnapshot = null;
    // Capture ChimeraX images before Generate expands the path so a prior
    // Render (e.g. PC1 × 10) survives into the post-Generate Render count.
    if (Array.isArray(trajVolDisplay.chimeraxImages)
        && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages) > 0) {
      preDecodeChimeraxImagesSnapshot = trajVolDisplay.chimeraxImages.slice();
    } else if (volumePayload()
        && Array.isArray(volumeImages())
        && countNonemptyChimeraxSlots(volumeImages()) > 0) {
      preDecodeChimeraxImagesSnapshot = volumeImages().slice();
    }
    // Direct-trace endpoint catalog: expand sparse endpoint volumes/images onto
    // the live path length (same role as forceExpand for choose-waypoints).
    if (isScatterDirectOrNearestMode() && !hasAnchorIndices()
        && (directEndpointPathConfigured() || volumePayload())) {
      if (directEndpointVolumeIds.length < 2) ensureDirectEndpointVolumeIds();
      syncManualInterpolatedVolumeCatalogForCount({ forceExpand: true });
      var directSessionSeed = syncSessionVolumesToPath({ seedCatalog: true });
      if (directSessionSeed) {
        endpointSeedVols = (directSessionSeed.volumes || []).slice();
        endpointSeedImgs = (directSessionSeed.images || []).slice();
        if (directSessionSeed.ids && directSessionSeed.ids.length) {
          commitScatterEndpointSeed(
            endpointSeedVols,
            endpointSeedImgs,
            directSessionSeed.ids,
            latentTrajectoryPointCount()
          );
        }
      }
      if (volumePayload() && (!endpointSeedVols || !endpointSeedVols.length)) {
        endpointSeedVols = (volumeSlots() || []).slice();
        endpointSeedImgs = (volumeImages() || []).slice();
      }
      if (preDecodeChimeraxImagesSnapshot
          && countNonemptyChimeraxSlots(endpointSeedImgs || [])
            < countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot)) {
        var directPathLen = Math.max(
          latentTrajectoryPointCount(),
          (endpointSeedImgs && endpointSeedImgs.length) || 0,
          preDecodeChimeraxImagesSnapshot.length
        );
        if (preDecodeChimeraxImagesSnapshot.length === directPathLen) {
          endpointSeedImgs = preDecodeChimeraxImagesSnapshot.slice();
          if (!Array.isArray(endpointSeedVols) || endpointSeedVols.length !== directPathLen) {
            endpointSeedVols = endpointSeedFromSparseArrays(
              endpointSeedVols, endpointSeedImgs, directPathLen
            ).volumes;
          }
        } else {
          var directRemapped = endpointSeedFromSparseArrays(
            endpointSeedVols,
            preDecodeChimeraxImagesSnapshot,
            directPathLen
          );
          endpointSeedVols = directRemapped.volumes;
          endpointSeedImgs = directRemapped.images;
        }
        preDecodeChimeraxImagesSnapshot = Array.isArray(endpointSeedImgs)
          ? endpointSeedImgs.slice()
          : preDecodeChimeraxImagesSnapshot;
        if (volumePayload() || endpointSeedImgs) {
          commitScatterEndpointSeed(
            endpointSeedVols,
            endpointSeedImgs,
            null,
            directPathLen
          );
        }
      }
    } else if (isManualTraversalMode() && manualInterpolatedCatalogActive()) {
      syncManualInterpolatedVolumeCatalogForCount({ forceExpand: true });
      var sessionSeedSnap = syncSessionVolumesToPath({ seedCatalog: true });
      if (sessionSeedSnap) {
        endpointSeedVols = (sessionSeedSnap.volumes || []).slice();
        endpointSeedImgs = (sessionSeedSnap.images || []).slice();
        if (sessionSeedSnap.ids && sessionSeedSnap.ids.length) {
          commitScatterEndpointSeed(
            endpointSeedVols,
            endpointSeedImgs,
            sessionSeedSnap.ids,
            latentTrajectoryPointCount()
          );
        }
      }
      if (volumePayload()) {
        if (!endpointSeedVols) endpointSeedVols = (volumeSlots() || []).slice();
        if (!endpointSeedImgs) endpointSeedImgs = (volumeImages() || []).slice();
      }
      // Prefer the richer pre-expand snapshot if expand lost images — but never
      // reinstate a packed 0..nAnchors-1 layout on a densified path (that leaves
      // the upper PC1 anchors blank after Decode+Render).
      if (preDecodeChimeraxImagesSnapshot
          && countNonemptyChimeraxSlots(endpointSeedImgs) < countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot)) {
        var pathLenSeed = Math.max(
          latentTrajectoryPointCount(),
          (endpointSeedImgs && endpointSeedImgs.length) || 0,
          preDecodeChimeraxImagesSnapshot.length,
          manualSelectedVolIds.length
        );
        var remappedSeed;
        remappedSeed = expandCatalogMediaToDensifiedPath(
          endpointSeedVols,
          preDecodeChimeraxImagesSnapshot,
          pathLenSeed
        );
        var remappedSeedImgs = remappedSeed && remappedSeed.images
          ? remappedSeed.images.slice()
          : null;
        if (!remappedSeedImgs
            || countNonemptyChimeraxSlots(remappedSeedImgs)
              < countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot)) {
          remappedSeedImgs = new Array(pathLenSeed);
          for (var rsi = 0; rsi < pathLenSeed; rsi++) remappedSeedImgs[rsi] = null;
          if (manualSelectedVolIds.length
              && preDecodeChimeraxImagesSnapshot.length === manualSelectedVolIds.length) {
            var aSlots = manualInterpolatedAnchorSlotIndices(pathLenSeed);
            if (!aSlots.length) {
              aSlots = manualAnchorSlotsOnInterpolatedPath(
                manualSelectedVolIds.length, currentNPoints()
              );
            }
            for (var rai = 0; rai < aSlots.length && rai < preDecodeChimeraxImagesSnapshot.length; rai++) {
              var rslot = aSlots[rai];
              if (rslot >= 0 && rslot < pathLenSeed) {
                remappedSeedImgs[rslot] = preDecodeChimeraxImagesSnapshot[rai];
              }
            }
          } else if (preDecodeChimeraxImagesSnapshot.length === pathLenSeed
              && !catalogChimeraXImagesArePackedPrefix(
                preDecodeChimeraxImagesSnapshot, pathLenSeed, manualSelectedVolIds.length
              )) {
            remappedSeedImgs = preDecodeChimeraxImagesSnapshot.slice();
          } else if (catalogChimeraXImagesArePackedPrefix(
              preDecodeChimeraxImagesSnapshot, pathLenSeed, manualSelectedVolIds.length
            )) {
            var packSlots = manualAnchorSlotsOnInterpolatedPath(
              manualSelectedVolIds.length, currentNPoints()
            );
            for (var pai = 0; pai < packSlots.length && pai < manualSelectedVolIds.length; pai++) {
              var pslot = packSlots[pai];
              if (pslot >= 0 && pslot < pathLenSeed) {
                remappedSeedImgs[pslot] = preDecodeChimeraxImagesSnapshot[pai] || null;
              }
            }
          } else {
            for (var rci = 0; rci < pathLenSeed && rci < preDecodeChimeraxImagesSnapshot.length; rci++) {
              remappedSeedImgs[rci] = preDecodeChimeraxImagesSnapshot[rci] || null;
            }
          }
        }
        endpointSeedImgs = remappedSeedImgs;
        if (remappedSeed && remappedSeed.volumes
            && remappedSeed.volumes.length === pathLenSeed) {
          endpointSeedVols = remappedSeed.volumes.slice();
        }
        if (volumePayload() || remappedSeedImgs) {
          commitScatterEndpointSeed(
            endpointSeedVols,
            remappedSeedImgs,
            remappedSeed && remappedSeed.ids ? remappedSeed.ids : null,
            pathLenSeed
          );
        }
        preDecodeChimeraxImagesSnapshot = remappedSeedImgs.slice();
      } else if (endpointSeedImgs
          && catalogChimeraXImagesArePackedPrefix(
            endpointSeedImgs,
            Math.max(latentTrajectoryPointCount(), endpointSeedImgs.length),
            manualSelectedVolIds.length
          )) {
        var packedPathN = Math.max(
          latentTrajectoryPointCount(),
          endpointSeedImgs.length,
          manualSelectedVolIds.length
        );
        var unpacked = expandCatalogMediaToDensifiedPath(
          endpointSeedVols, endpointSeedImgs, packedPathN
        );
        endpointSeedImgs = unpacked.images.slice();
        endpointSeedVols = unpacked.volumes.slice();
        commitScatterEndpointSeed(
          endpointSeedVols,
          endpointSeedImgs,
          unpacked.ids && unpacked.ids.length === packedPathN ? unpacked.ids : null,
          packedPathN
        );
        preDecodeChimeraxImagesSnapshot = endpointSeedImgs.slice();
      }
    }
    // Keep directEndpointVolumeIds across Generate so endpoint catalog VTK
    // identity (and tick labels) survive the same way waypoint selection does.
    pendingDirectEndpointSnapshot = null;
    pendingDirectModeHandoff = null;
    // Do not clear drag/stale invalidation here. That wiped the debt mask before
    // missingIndices was computed; heap/catalog leftovers then looked "ready"
    // and Decode+Render after moving a path point became a no-op. Invalidation
    // is cleared on successful decode/render via clearTrajectoryVolumeInvalidation*.
    trajVolDisplay.setIncompleteVolumeOverlay(false);
    var useAnchors = hasAnchorIndices();
    if (!useAnchors && !isManualTraversalMode() && (!startXY || !endXY)) {
      trajVolDisplay.setChimeraxRendering(false);
      return;
    }
    if (isManualTraversalMode() && !useAnchors && !manualInterpolatedCatalogActive()) {
      // Compact catalog (PC1×10) used to skip Generate entirely. VTK / 2D still
      // need Decode for interiors that lack volume_b64 (endpoints may already
      // be hydrated).
      var interactiveNeedsDecode = isInteractiveVolumeBackend()
        && trajectoryVolumesToGenerateCount() > 0;
      if (!interactiveNeedsDecode) {
        trajVolDisplay.setChimeraxRendering(false);
        return;
      }
    }
    if (isManualTraversalMode() && manualInterpolatedCatalogActive()) {
      forceManualInterpolatedScatterPathIfNeeded();
    }
    var pathN = trajectoryDebtPathLength();
    var slotN = trajectorySliderSlotCount();
    var displayN = (pathN >= 2
        && (manualInterpolatedCatalogActive() || manualInterpolationArmed() || manualTrajectoryHasInteriorSamples()))
      ? pathN
      : (slotN > 0 ? slotN : pathN);
    var decodeTotal = pathN >= 2 ? pathN : displayN;
    var missingIndices = trajectoryDecodeVolumeIndices(decodeTotal);
    var toGenerate = trajectoryVolumesToGenerateCount();
    if (!Number.isFinite(toGenerate) || toGenerate < 1) {
      toGenerate = missingIndices.length > 0 ? missingIndices.length : 0;
    }
    if (toGenerate < 1 || !missingIndices.length) {
      trajVolDisplay.setChimeraxRendering(false);
      updateGenerateVolumesButtonLabel();

      if (allTrajectorySlotsVtkDecoded() && trajectoryVolumesToRenderCount() > 0) {
        setTrajStatus(
          pendingCombinedRenderAfterDecode
            ? "Volumes decoded — rendering ChimeraX images\u2026"
            : "Volumes decoded — ChimeraX images still needed.",
          false
        );
      }
      return;
    }
    var myGen = ++volumeGeneration;
    // Preserve the last displayed volume focus across the render; highlight
    // stays on that sample (or the first point on initial load) while decoding.
    resetVolumeDisplayFocusEngaged();
    resetVtkNavigationCamera();
    if (displayN >= 2 || pathN >= 2) {
      rememberDisplayedVolumeFocusIndex(
        clampTrajectoryHighlightIndex(lastDisplayedVolumeFocusIndex, displayN || pathN)
      );
      syncManualVolumeScatterHighlight();
      syncTrajGlyphOverlay();
    }
    var partialDecode = pathN > 0
      && missingIndices.length > 0
      && missingIndices.length < pathN;
    var decodeCount = toGenerate;
    beginActiveVolumeJob("decode", decodeCount);
    if (partialDecode) {
      // Preserve the existing *slot-aligned* images/volumes when only a subset
      // of trajectory points are being decoded.
      //
      // Prefer a pre-expand / catalog Render snapshot when it has more ChimeraX
      // images than the live viewer (Generate may have switched to VTK briefly).
      var preferSeedImgs = Array.isArray(endpointSeedImgs)
        && countNonemptyChimeraxSlots(endpointSeedImgs) > 0;
      var preferSnapImgs = Array.isArray(preDecodeChimeraxImagesSnapshot)
        && countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot) > 0;
      if (Array.isArray(trajVolDisplay.chimeraxImages)
          && countNonemptyChimeraxSlots(trajVolDisplay.chimeraxImages)
            >= Math.max(
              preferSeedImgs ? countNonemptyChimeraxSlots(endpointSeedImgs) : 0,
              preferSnapImgs ? countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot) : 0
            )) {
        endpointSeedImgs = trajVolDisplay.chimeraxImages.slice();
        preDecodeChimeraxImagesSnapshot = trajVolDisplay.chimeraxImages.slice();
      } else if (preferSnapImgs
          && (!preferSeedImgs
            || countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot)
              >= countNonemptyChimeraxSlots(endpointSeedImgs))) {
        endpointSeedImgs = preDecodeChimeraxImagesSnapshot.slice();
      } else if (preferSeedImgs) {
        preDecodeChimeraxImagesSnapshot = endpointSeedImgs.slice();
      } else if (lastVolumePayload && Array.isArray(lastVolumePayload.images)) {
        endpointSeedImgs = lastVolumePayload.images.slice();
      }
      if (Array.isArray(trajVolDisplay.volumes)) {
        endpointSeedVols = trajVolDisplay.volumes.slice();
      } else if (lastVolumePayload && Array.isArray(lastVolumePayload.volumes)) {
        endpointSeedVols = lastVolumePayload.volumes.slice();
      }

      if (!Array.isArray(endpointSeedVols)) endpointSeedVols = [];
      if (endpointSeedVols.length !== pathN) {
        var volsResized = new Array(pathN);
        for (var ri = 0; ri < pathN; ri++) {
          volsResized[ri] = ri < endpointSeedVols.length ? endpointSeedVols[ri] : null;
        }
        endpointSeedVols = volsResized;
      }
      if (!Array.isArray(endpointSeedImgs)) endpointSeedImgs = [];

      // Some upstream / prior UI merges store ready ChimeraX PNGs as a compact
      // list (nulls removed) instead of an index-aligned sparse array. During
      // partial decode we must preserve already-ready indices, so
      // reconstruct an index-aligned sparse baseline using `missingIndices`
      // as the truth mask.
      // Only rebuild when `endpointSeedImgs` is not already an index-aligned
      // sparse array for the full `pathN` space. If it is already aligned,
      // rebuilding again can accidentally re-map null/non-null positions.
      if (pathN > 0
          && Array.isArray(missingIndices)
          && missingIndices.length > 0
          && Array.isArray(endpointSeedImgs)
          && endpointSeedImgs.length !== pathN) {
        var missingAt = new Array(pathN);
        for (var mi2 = 0; mi2 < missingIndices.length; mi2++) {
          var m = missingIndices[mi2];
          if (m >= 0 && m < pathN) missingAt[m] = true;
        }
        var readyIndices = [];
        for (var ri2 = 0; ri2 < pathN; ri2++) {
          if (!missingAt[ri2]) readyIndices.push(ri2);
        }
        var expectedReadyCount = readyIndices.length;
        var compactImgs = [];
        for (var ci2 = 0; ci2 < endpointSeedImgs.length && compactImgs.length < expectedReadyCount; ci2++) {
          var img = endpointSeedImgs[ci2];
          if (img == null) continue;
          if (typeof img === "string" && !img.trim()) continue;
          compactImgs.push(img);
        }
        if (expectedReadyCount > 0 && compactImgs.length === expectedReadyCount) {
          var sparseImgs = new Array(pathN);
          for (var si2 = 0; si2 < pathN; si2++) sparseImgs[si2] = null;
          for (var kj = 0; kj < expectedReadyCount; kj++) {
            sparseImgs[readyIndices[kj]] = compactImgs[kj];
          }
          endpointSeedImgs = sparseImgs;
        }
      }

      if (endpointSeedImgs.length !== pathN) {
        if (isManualTraversalMode()
            && manualInterpolatedCatalogActive()) {
          var expandedSeeds = expandCatalogMediaToDensifiedPath(
            endpointSeedVols, endpointSeedImgs, pathN
          );
          endpointSeedImgs = expandedSeeds.images.slice();
          if (expandedSeeds.volumes && expandedSeeds.volumes.length === pathN) {
            endpointSeedVols = expandedSeeds.volumes.slice();
          }
        } else {
          var imgsResized = new Array(pathN);
          for (var mi = 0; mi < pathN; mi++) {
            imgsResized[mi] = mi < endpointSeedImgs.length ? endpointSeedImgs[mi] : null;
          }
          endpointSeedImgs = imgsResized;
        }
      } else if (isManualTraversalMode()
          && manualInterpolatedCatalogActive()
          && catalogChimeraXImagesArePackedPrefix(
            endpointSeedImgs, pathN, manualSelectedVolIds.length
          )) {
        var unpackedSeeds = expandCatalogMediaToDensifiedPath(
          endpointSeedVols, endpointSeedImgs, pathN
        );
        endpointSeedImgs = unpackedSeeds.images.slice();
        if (unpackedSeeds.volumes && unpackedSeeds.volumes.length === pathN) {
          endpointSeedVols = unpackedSeeds.volumes.slice();
        }
      }

      // Ensure the restoration baseline is index-aligned with the slider /
      // trajectory index space. Keep a richer pre-expand snapshot when the
      // reconstructed seed list is emptier.
      if (Array.isArray(endpointSeedImgs)) {
        if (!Array.isArray(preDecodeChimeraxImagesSnapshot)
            || countNonemptyChimeraxSlots(endpointSeedImgs)
              >= countNonemptyChimeraxSlots(preDecodeChimeraxImagesSnapshot)) {
          preDecodeChimeraxImagesSnapshot = endpointSeedImgs.slice();
        }
      }
    }
    var endpointSeeds = trajectorySeedsForGeneration(endpointSeedVols, endpointSeedImgs, pathN);
    closeTrajVolPopoutModal();
    var decodeJobId = newDecodeJobId();
    activeVolumeJobId = decodeJobId;
    beginActiveVolumeJob("decode", decodeCount);

    trajDecodeFetchContext = {
      myGen: myGen,
      partialDecode: partialDecode,
      missingIndices: missingIndices.slice(),
      decodeCount: decodeCount,
      decodeJobId: decodeJobId,
      endpointSeeds: endpointSeeds,
      endpointSeedVols: endpointSeedVols,
      endpointSeedImgs: endpointSeedImgs,
      preDecodeChimeraxImagesSnapshot: preDecodeChimeraxImagesSnapshot,
      preDecodeTrajectoryVolumeCacheId: preDecodeTrajectoryVolumeCacheId,
      preDecodeTrajectoryVolumeCacheSlotIndices: preDecodeTrajectoryVolumeCacheSlotIndices,
      pathN: pathN
    };

    var session = ensureTrajectorySession();
    if (!session) {
      trajDecodeFetchContext = null;
      setTrajStatus("Trajectory session unavailable for volume decode.", false);
      return;
    }
    hydrateVolumeStateFromPage();
    ensureSessionSlotsAlignedToPath(decodeTotal >= 2 ? decodeTotal : pathN);
    return session.decodeVolumes({ indices: missingIndices.slice() });
  }

  /**
   * The decode's volumes in the order the path visits them now: cache entry k is
   * drawn at slot lastTrajectoryVolumeCacheSlotIndices[k], which follows Reverse
   * and the visit orders. Null unless that list still has a slot for every volume
   * of the decode (a point invalidated since takes its entry out): the server then
   * numbers the files in the order of the decode.
   */
  function cachedVolumeOrderAlongPath() {
    var slots = lastTrajectoryVolumeCacheSlotIndices;
    var decoded = decodedCacheVolumes[String(lastTrajectoryVolumeCacheId)];
    if (!Array.isArray(slots) || !slots.length || !decoded || slots.length !== decoded.length) {
      return null;
    }
    if (!slots.every(function(slot) { return Number.isFinite(Number(slot)); })) return null;
    var order = slots.map(function(_slot, k) { return k; });
    order.sort(function(a, b) { return Number(slots[a]) - Number(slots[b]); });
    return order;
  }

  function saveTrajectoryVolumes() {
    if (!lastTrajectoryVolumeCacheId) {
      setTrajStatus("Generate volumes first.", false);
      return;
    }
    var n = generatedTrajectoryVolumeCount > 0 ? generatedTrajectoryVolumeCount : currentVolumeCount();
    var suggestedDir = expWorkdir ? String(expWorkdir).replace(/\/+$/, "") + "/trajectory_volumes" : "";
    var outDir = window.prompt("Choose server folder for saving " + n + " .mrc files:", suggestedDir);
    if (outDir == null) return;
    outDir = String(outDir || "").trim();
    if (!outDir) {
      setTrajStatus("Choose an output folder.", false);
      return;
    }
    setTrajStatus("Saving " + n + " volumes\u2026", false);
    var saveBody = {
      volume_cache_id: lastTrajectoryVolumeCacheId,
      out_dir: outDir
    };
    var cacheOrder = cachedVolumeOrderAlongPath();
    if (cacheOrder) saveBody.cache_order = cacheOrder;
    fetch(pageCfg.urls.apiTrajectorySaveVolumes, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(saveBody)
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          var msg = res.j && res.j.error ? String(res.j.error) : "Could not save volumes.";
          setTrajFailure(msg);
          forgetDecodeWhoseCacheIsGone(res.j, saveBody.volume_cache_id);
          return;
        }
        var savedN = Number(res.j.n_saved || 0);
        var out = res.j.out_dir || outDir;
        setTrajStatus("Saved " + savedN + " volumes to " + out, false);
      })
      .catch(function(err) {
        console.error(err);
        setTrajStatus("Save request failed.", false);
      });
  }

  function initDefaultTrajectory(gen) {
    var q = "x=" + encodeURIComponent(sx.value) + "&y=" + encodeURIComponent(sy.value);
    fetch(pageCfg.urls.apiDefaultTrajectoryEndpoints + "?" + q)
      .then(jsonReply)
      .then(function(res) {
        if (gen !== scatterLoadGeneration) return;
        if (!res.ok || !res.j.ok || !res.j.start || !res.j.end) {
          if (plotStatus) {
            showTrajError((res.j && res.j.error)
              ? String(res.j.error)
              : "Could not compute default trajectory for these axes.", true);
          }
          return;
        }
        /* New default path (load / axis change / reset): drop stale thumbnails; drag/mode/n alone do not. */
        clearVolumeMontage();
        resetDisplayedVolumeFocusIndex();
        clearTrajectoryTickDetachedFromParticle();
        startXY = res.j.start.slice();
        endXY = res.j.end.slice();
        editableTrajXY = null;
        if (!isManualTraversalMode() && trajectoryMode === "direct") {
          resetDirectTraversalFromCurrentEndpoints();
        }
        redrawTrajectoryOverlay();
        fetchTrajectoryCoords({ restampDirectEndpointCatalog: true });
        syncManualVolumeScatterHighlight();
        syncTrajGlyphOverlay();
        if (plotStatus) {
          plotStatus.textContent = "Default trajectory on long axis — press Generate to decode volumes.";
        }
      })
      .catch(function(err) {
        if (gen !== scatterLoadGeneration) return;
        console.error("[cryodrgn] default trajectory request failed", err);
        if (plotStatus) plotStatus.textContent = "Could not load default trajectory.";
      });
  }

  /* ── Scatter plot load ── */
  function loadPlot(opts) {
    var preserveTrajectoryState = !!(opts && opts.preserveTrajectoryState);
    var reprojectPath = !!(opts && opts.reprojectPath);
    var gen = ++scatterLoadGeneration;
    dragEndpoint = null;
    cancelPendingTrajScatterAfterPlot();
    clearTrajScatterPlotWatchdog();
    setRendering(true);
    if (plotStatus) plotStatus.textContent = "";
    trajScatterPlotWatchdog = setTimeout(function() {
      trajScatterPlotWatchdog = null;
      if (gen !== scatterLoadGeneration) return;
      if (!overlay.classList.contains("cryo-plot-rendering-overlay--show")) return;
      cancelPendingTrajScatterAfterPlot();
      setRendering(false);
      if (plotStatus) plotStatus.textContent = "Plot took too long — try a hard refresh.";
    }, TRAJ_SCATTER_PLOT_TIMEOUT_MS);
    var x = sx.value, y = sy.value, c = sc.value;
    if (c === CryoCovariatePklLoader.LOAD_OPTION_VALUE) {
      setRendering(false);
      return;
    }
    var q = "x=" + encodeURIComponent(x)
      + "&y=" + encodeURIComponent(y)
      + "&color=" + encodeURIComponent(c)
      + "&marker_size=" + encodeURIComponent(String(TRAJ_SCATTER_MARKER_SIZE))
      + "&marker_opacity=" + encodeURIComponent(String(TRAJ_SCATTER_MARKER_OPACITY))
      + "&max_points=60000"
      + "&palette=" + encodeURIComponent(selectedTrajPalette());
    if (trajColorByIsDiscrete() && trajDiscreteColorOverridesActive()) {
      q += "&discrete_label_colors="
        + encodeURIComponent(JSON.stringify(trajDiscreteColorOverrides));
    }
    requestAnimationFrame(function() {
      requestAnimationFrame(function() {
        /* Compact column format: a colour-only change downloads just the colour. */
        CryoFigureColumns.fetchFigure(
          pageCfg.urls.apiScatter + "?" + q, null, "trajectory-scatter",
          "Scatter API did not return JSON"
        )
          .then(function(fig) {
            if (gen !== scatterLoadGeneration) return;
            fig.layout.title = "";
            fig.layout.margin = Object.assign(fig.layout.margin || {}, {t: 16});
            fig.layout.dragmode = "pan";
            var axFont = {size: 15, family: "Barlow, sans-serif", color: "#243b53"};
            fig.layout.xaxis = Object.assign(fig.layout.xaxis || {}, {title: {text: x, font: axFont}});
            fig.layout.yaxis = Object.assign(fig.layout.yaxis || {}, {title: {text: y, font: axFont}});
            if (/^umap/i.test(x)) fig.layout.xaxis.showticklabels = false;
            if (/^umap/i.test(y)) fig.layout.yaxis.showticklabels = false;
            function afterPlot() {
              if (gen !== scatterLoadGeneration) return;
              cancelPendingTrajScatterAfterPlot();
              clearTrajScatterPlotWatchdog();
              trajScatterRenderingEverCompleted = true;
              setRendering(false);
              maybeMarkTrajDecodeRenderChromeReady();
              if (gd.data && gd.data[0]) {
                captureTrajScatterBaseMarkerSize(gd.data[0]);
              }
              window.setTimeout(function() {
                if (gen !== scatterLoadGeneration) return;
                wireUpPlotDrag();
                wireManualScatterParticlePick();
                wireTrajectoryGlyphOverlayHook();
                syncTrajGlyphOverlay();
                syncTrajScatterColorLegend();
                syncScatterControlsAlignment();
                // Points being added: the path is their preview until the reply, or
                // the path given back, shows the volumes (laid onto the preview, they
                // would lose their places on the path).
                if (isManualTraversalMode() && !manualCoordsInFlight) {
                  syncManualModeInitialVolumeChrome();
                }
                // Colour / axis changes must keep path length + particle identity.
                // Never fall through to fetchTrajectoryCoords() / initDefault here —
                // those densify or rebuild the path.
                if (preserveTrajectoryState || reprojectPath) {
                  function finishPreservedPath() {
                    if (gen !== scatterLoadGeneration) return;
                    var preserved = false;
                    if (reprojectPath && reprojectTrajectoryPathToCurrentAxes()) {
                      preserved = true;
                    } else if (anchorTrajXY && anchorTrajXY.length >= 2) {
                      preserved = true;
                    } else if (editableTrajXY && editableTrajXY.length >= 2) {
                      preserved = true;
                    } else if (reprojectTrajectoryPathToCurrentAxes()) {
                      preserved = true;
                    } else if (isManualTraversalMode() && !manualCoordsInFlight
                        && manualSelectedVolIds.length >= 2) {
                      // Catalog preview only — never forceInterp on style/axis reload.
                      syncManualAnchorsPreview();
                      preserved = true;
                    }
                    if (preserved) {
                      redrawTrajectoryOverlay();
                      refreshTrajectoryMarkerColorsFromScatter();
                      // Non-PC*/z* axis changes force nearest; refresh latent path
                      // now that reprojected endpoints exist again.
                      if (!isManualTraversalMode() && trajectoryMode === "nearest"
                          && startXY && endXY) {
                        fetchTrajectoryCoords({ preserveGeneratedVolumes: true });
                      }
                    }
                    requestAnimationFrame(function() {
                      try { Plotly.Plots.resize(gd); } catch (e) { /* ignore */ }
                      scheduleTrajGlyphOverlaySync();
                    });
                  }
                  // Refresh PC marker xy from z_values.txt for the new axes before
                  // rebuilding catalog trajectory geometry.
                  if (reprojectPath
                      && manualCatalogLoaded) {
                    refreshAnalyzeMarkersForCurrentAxes().then(finishPreservedPath);
                  } else {
                    finishPreservedPath();
                  }
                  return;
                }
                if (anchorIndicesActive && anchorIndicesActive.length >= 2) {
                  if (anchorTrajXY && anchorTrajXY.length >= 2) {
                    redrawTrajectoryOverlay();
                    syncTrajGlyphOverlay();
                  } else if (reprojectTrajectoryPathToCurrentAxes()) {
                    redrawTrajectoryOverlay();
                    syncTrajGlyphOverlay();
                  } else if (!isManualTraversalMode()) {
                    fetchTrajectoryCoords();
                  } else if (manualBootstrapPending || (!manualBootstrapDone && manualSelectedVolIds.length >= 2)) {
                    scheduleManualBootstrap();
                  } else if (!manualCoordsInFlight && manualSelectedVolIds.length >= 2) {
                    // Never force re-interpolation on scatter reload; rebuild
                    // catalog preview geometry only.
                    syncManualAnchorsPreview();
                  }
                } else if (isManualTraversalMode()) {
                  startXY = null;
                  endXY = null;
                  editableTrajXY = null;
                  if (manualBootstrapPending || (!manualBootstrapDone && manualSelectedVolIds.length >= 2)) {
                    scheduleManualBootstrap();
                  } else if (anchorTrajXY && anchorTrajXY.length >= 2) {
                    redrawTrajectoryOverlay();
                    syncTrajGlyphOverlay();
                  }
                } else {
                  initDefaultTrajectory(gen);
                }
                if (!manualCatalogLoaded && !manualCatalogLoading) {
                  loadManualVolumeCatalog();
                }
                requestAnimationFrame(function() {
                  try { Plotly.Plots.resize(gd); } catch (e) { /* ignore */ }
                  syncTrajGlyphOverlay();
                  if (manualBootstrapDone || manualSelectedVolIds.length) {
                    syncManualVolumeScatterHighlight();
                  }
                });
              }, 0);
            }
            // A double click adds a particle to the path: Plotly's own (back to the
            // whole plot) is off, as on the explorer's plot.
            var plotOpts = {responsive: true, doubleClick: false};
            var p;
            if (!gd.data || gd.data.length === 0) {
              p = Plotly.newPlot(gd, fig.data, fig.layout, plotOpts);
            } else {
              p = Plotly.react(gd, fig.data, fig.layout, plotOpts);
            }
            pendingTrajScatterAfterPlot = afterPlot;
            gd.on("plotly_afterplot", pendingTrajScatterAfterPlot);
            setTimeout(function() {
              if (gen !== scatterLoadGeneration) return;
              if (pendingTrajScatterAfterPlot && gd.data && gd.data.length) afterPlot();
            }, 800);
            if (p && typeof p.then === "function") {
              return p.catch(function(err) {
                cancelPendingTrajScatterAfterPlot();
                throw err;
              });
            }
            return Promise.resolve();
          })
          .catch(function(e) {
            console.error(e);
            cancelPendingTrajScatterAfterPlot();
            clearTrajScatterPlotWatchdog();
            if (gen === scatterLoadGeneration) setRendering(false);
            if (plotStatus) showTrajError(e.message || "Could not load scatter.", true);
          });
      });
    });
  }

  /* ── Drag handles (Start / End) ── */
  function wireUpPlotDrag() {
    if (dragListenersWired) return;
    dragListenersWired = true;
    gd.addEventListener("mousedown", function(evt) {
      if (!scatterTrajectoryDragEnabled()) return;
      if (editableTrajXY && editableTrajXY.length >= 2) {
        var pClickM = [evt.clientX, evt.clientY];
        var bestI = -1;
        var bestD = Infinity;
        for (var mi = 0; mi < editableTrajXY.length; mi++) {
          var pp = dataToPixelXY(editableTrajXY[mi][0], editableTrajXY[mi][1]);
          if (!pp) continue;
          var dd = pixelDist(pClickM[0], pClickM[1], pp[0], pp[1]);
          if (dd < bestD) { bestD = dd; bestI = mi; }
        }
        if (bestI >= 0 && bestD <= DRAG_HANDLE_PX) {
          dragPointIndex = bestI;
          clearDirectTraceDragInvalidation();
          evt.preventDefault();
          evt.stopPropagation();
          return;
        }
      }
      if (anchorIndicesActive && anchorIndicesActive.length >= 2) return;
      if (!startXY || !endXY) return;
      var pClick = [evt.clientX, evt.clientY];
      var pS = dataToPixelXY(startXY[0], startXY[1]);
      var pE = dataToPixelXY(endXY[0], endXY[1]);
      if (!pS || !pE) return;
      var ds = pixelDist(pClick[0], pClick[1], pS[0], pS[1]);
      var de = pixelDist(pClick[0], pClick[1], pE[0], pE[1]);
      if (ds <= DRAG_HANDLE_PX && ds <= de) {
        dragEndpoint = "start";
        clearDirectTraceDragInvalidation();
        removeTrajectorySampleMarkersOnly();
        evt.preventDefault();
        evt.stopPropagation();
      } else if (de <= DRAG_HANDLE_PX) {
        dragEndpoint = "end";
        clearDirectTraceDragInvalidation();
        removeTrajectorySampleMarkersOnly();
        evt.preventDefault();
        evt.stopPropagation();
      }
    }, true);
    window.addEventListener("mousemove", function(evt) {
      if (!scatterTrajectoryDragEnabled()) return;
      if (dragPointIndex >= 0) {
        var ptd = plotClickToData(evt, true);
        if (!ptd || !editableTrajXY || !editableTrajXY.length) return;
        if (!invalidateDraggedTrajectoryVolumeTick() && lastTrajectoryVolumeCacheId) {
          setGeneratedVolumesState("", 0);
        }
        var lastIdx = editableTrajXY.length - 1;
        editableTrajXY[dragPointIndex] = [ptd[0], ptd[1]];
        startXY = editableTrajXY[0].slice();
        endXY = editableTrajXY[lastIdx].slice();
        scheduleEditableTrajectoryRestyle();
        return;
      }
      if (!dragEndpoint) return;
      var pt = plotClickToData(evt, true);
      if (!pt) return;
      if (!invalidateDraggedTrajectoryVolumeTick() && lastTrajectoryVolumeCacheId) {
        setGeneratedVolumesState("", 0);
      }
      if (dragEndpoint === "start") {
        startXY = [pt[0], pt[1]];
        if (editableTrajXY && editableTrajXY.length) {
          editableTrajXY[0] = startXY.slice();
        }
      } else {
        endXY = [pt[0], pt[1]];
        if (editableTrajXY && editableTrajXY.length) {
          editableTrajXY[editableTrajXY.length - 1] = endXY.slice();
        }
      }
      if (editableTrajXY && editableTrajXY.length >= 2) {
        scheduleEditableTrajectoryRestyle();
      } else {
        scheduleTrajectoryRestyle();
      }
    });
    window.addEventListener("mouseup", function() {
      if (!scatterTrajectoryDragEnabled()) {
        dragEndpoint = null;
        dragPointIndex = -1;
        return;
      }
      if (dragPointIndex >= 0) {
        cancelEditableDragRaf();
        restyleEditableTrajectoryFromState();
        dragPointIndex = -1;
        clearDirectTraceDragInvalidation();
        syncManualVolumeSliderTickLabels();
        updateGenerateVolumesButtonLabel();
        syncDirectTraceEndpointVolumesInViewer();
        scheduleCoordsAfterDrag();
        return;
      }
      if (!dragEndpoint) return;
      var hadDrag = dragEndpoint;
      dragEndpoint = null;
      clearDirectTraceDragInvalidation();
      cancelDragRestyleRaf();
      if (editableTrajXY && editableTrajXY.length >= 2) {
        restyleEditableTrajectoryFromState();
      } else {
        restyleTrajectoryLineOnly();
      }
      syncManualVolumeSliderTickLabels();
      updateGenerateVolumesButtonLabel();
      if (!anchorIndicesActive && (hadDrag === "start" || hadDrag === "end") && startXY && endXY) {
        syncDirectTraceEndpointVolumesInViewer();
        scheduleCoordsAfterDrag();
      }
    });
  }

  /* ── Axis/color change ── */
  function triggerRedraw() {
    // Axis changes must keep particle identity / path length fixed and only
    // reproject existing path rows into the new scatter coordinates.
    // Force-rebind onto particles present in the mounted scatter subsample —
    // server nearest rows can lie outside that subsample and then fail to
    // reproject after the axis change.
    ensureTrajectoryPlotRowsFromCurrentPath({ force: true });
    preparePlotReload({ preservePathIdentity: true });
    if (hasAnchorIndices() || (isManualTraversalMode() && manualSelectedVolIds.length >= 3)) {
      resetAnchorPathOrderToDefault();
    }
    syncTraversalModeButtonStates();
    loadPlot({ preserveTrajectoryState: true, reprojectPath: true });
  }
  [sx, sy].forEach(function(s) {
    s.addEventListener("change", triggerRedraw);
  });
  sc.addEventListener("change", function() {
    if (sc.value === CryoCovariatePklLoader.LOAD_OPTION_VALUE) {
      return;
    }
    if (sc.value !== lastTrajColorColumn) {
      trajDiscreteColorOverrides = {};
      lastTrajColorColumn = sc.value;
    }
    syncTrajColorControls();
    // Path geometry must stay fixed; afterPlot refreshes marker colours only.
    loadPlot({ preserveTrajectoryState: true });
  });
  CryoColorCovariateLegend.wirePaletteSelect({
    toggle: trajPaletteToggle,
    options: trajPaletteOptions,
    select: trajPaletteSelect,
    hiddenClass: "traj-palette-select--hidden-during-plot-render"
  });
  trajColorLegend = new CryoColorCovariateLegend({
    legendContextUrl: legendContextUrl,
    getDiscreteColorOverrides: function() { return trajDiscreteColorOverrides; },
    discreteChipMatplotlibBlend: false,
    notifyOnRefresh: false,
    hideLegendPanelWhenNoCovariate: true,
    covariateDisplayMap: covariateDisplayMap,
    getColorColumn: function() { return sc.value; },
    getPaletteName: selectedTrajPalette,
    panel: trajColorLegendPanel,
    continuousWrap: null,
    discreteWrap: trajColorDiscreteWrap,
    discreteSwitches: document.getElementById("traj-color-discrete-switches"),
    invertBtn: null,
    discreteCollapseHeading: false,
    vertical: false,
    onModeChange: function() {
      syncTrajPaletteFieldset();
    },
    onDiscreteLayout: function() {
      restoreTrajMenuScroll();
    },
    onDiscreteColorChange: function(evt) {
      if (evt && evt.catKey && evt.hex) {
        trajDiscreteColorOverrides[String(evt.catKey)] = String(evt.hex);
        loadPlot({ preserveTrajectoryState: true });
      }
    },
    onFilterChange: function() { /* colour-only controls; no scatter filtering */ }
  });
  document.querySelectorAll("input[name=\"traj_palette\"]").forEach(function(inp) {
    inp.addEventListener("change", function() {
      loadPlot({ preserveTrajectoryState: true });
    });
  });
  function onManualInterpPointsChanged(which) {
    if (trajectoryAddPointsBusy()) return;
    syncPointsSelectorRange();
    updateGenerateVolumesButtonLabel();
    removeTrajectorySampleMarkersOnly();
    if (!isManualTraversalMode() || !hasAnchorIndices() || !manualInterpolationArmed()) return;
    resetAnchorPathOrderToDefault();
    if (which === "snap" && manualVolumeSnapActive) {
      syncManualSelectionToAnchors({ forceInterp: true, directLine: true, snapVolume: false });
    } else if (which === "graph" && graphTraversalActive) {
      syncManualSelectionToAnchors({
        forceInterp: true,
        directLine: false,
        snapVolume: false
      });
    }
  }

  ["focus", "pointerdown"].forEach(function(type) {
    nPointsEl.addEventListener(type, function() {
      nPointsValueBeforeChange = nPointsEl.value;
    });
  });
  nPointsEl.addEventListener("change", function() {
    if (trajectoryAddPointsBusy()) {
      // The menu is locked while busy (syncPointsMenuBusyLock); a change that gets in
      // before the lock goes back, so the menu keeps the count the path has.
      if (nPointsValueBeforeChange != null) nPointsEl.value = nPointsValueBeforeChange;
      syncPointsMenuBusyLock();
      return;
    }
    nPointsValueBeforeChange = nPointsEl.value;
    if (isManualTraversalMode()) return;
    syncPointsSelectorRange();
    updateGenerateVolumesButtonLabel();
    removeTrajectorySampleMarkersOnly();
    if (hasAnchorIndices() && isGraphTraversalActive()) return;
    resetAnchorPathOrderToDefault();
    var newCount = currentNPoints();
    if (hasAnchorIndices()) {
      // Catalog particle-set paths keep one point per selected volume
      // (choose-waypoints parity) — do not densify via the Points control.
      if (particleSetDrivenDirectPath()) {
        return;
      }
      fetchTrajectoryCoords();
      return;
    }
    if (startXY && endXY) {
      if (!applyResampledTrajectoryPath(newCount)
          && trajectoryMode === "direct"
          && resetDirectTraversalFromCurrentEndpoints()) {
        /* Fallback when no prior path exists yet. */
      }
    } else if (typeof lastLatentTrajectoryPointCount === "number") {
      // Pre-path / catalog-only boot: still honour the new control length.
      lastLatentTrajectoryPointCount = newCount;
      manualInterpTrajectoryCount = newCount;
    }
    // Control owns length — always resize volume chrome (even before endpoints).
    syncDirectTraceVolumeChromeAfterPathMutation({
      forceExpand: true,
      alignControls: false,
      pathN: newCount
    });
    if (startXY && endXY) {
      redrawTrajectoryOverlay();
      syncTrajGlyphOverlay();
      fetchTrajectoryCoords({
        preserveGeneratedVolumes: hasNonStaleDecodedTrajectoryVolumes()});
    }
  });
  manualSnapNPointsEl.addEventListener("change", function() {
    if (restoreSelectIfAddPointsBusy(manualSnapNPointsEl)) return;
    onManualInterpPointsChanged("snap");
  });
  manualGraphNPointsEl.addEventListener("change", function() {
    if (restoreSelectIfAddPointsBusy(manualGraphNPointsEl)) return;
    onManualInterpPointsChanged("graph");
  });
  maxNeighborsEl.addEventListener("change", function() {
    if (restoreSelectIfAddPointsBusy(maxNeighborsEl)) return;
    if (retryFailedGraphTraversal()) return;
    if (!graphTraversalActive) return;
    if (isManualTraversalMode() && hasAnchorIndices()) {
      syncManualSelectionToAnchors({
        forceInterp: true,
        directLine: false,
        snapVolume: false
      });
      return;
    }
    fetchTrajectoryCoords();
  });
  avgNeighborsEl.addEventListener("change", function() {
    if (restoreSelectIfAddPointsBusy(avgNeighborsEl)) return;
    if (retryFailedGraphTraversal()) return;
    if (!graphTraversalActive) return;
    if (isManualTraversalMode() && hasAnchorIndices()) {
      syncManualSelectionToAnchors({
        forceInterp: true,
        directLine: false,
        snapVolume: false
      });
      return;
    }
    fetchTrajectoryCoords();
  });

  updateGenerateVolumesButtonLabel();
  syncTrajGifRecordButton();
  syncTrajReverseButton();
  syncAnchorIndicesUI();
  syncManualPickerExpandUI();
  if (isManualTraversalMode()) {
    resetManualInterpNPoints();
  }
  syncTraversalModeButtonStates();
  syncScatterControlsAlignment();
  lastTrajColorColumn = sc.value;
  syncTrajColorControls();
  wireTrajScatterLegendInteraction();
  var covariatePklLoader = CryoCovariatePklLoader.create({
    listFilesUrl: pageCfg.urls.apiListServerFiles,
    loadCovariateUrl: pageCfg.urls.apiLoadCovariatePkl,
    applyLoaded: function(j) {
      if (j.color_cols || j.numeric_cols) {
        colorCols = (j.color_cols || j.numeric_cols).slice();
      }
      if (j.discrete_color_columns) {
        discreteColorCols = j.discrete_color_columns.slice();
      }
      if (j.covariate_display_map) {
        Object.assign(covariateDisplayMap, j.covariate_display_map);
      }
      fillSelect(sc, colorCols, true);
      covariatePklLoader.wireSelect(sc);
      if (j.primary_column) sc.value = j.primary_column;
    },
    onLoaded: function() {
      sc.dispatchEvent(new Event("change"));
    },
    onError: function(msg) {
      setTrajFailure(msg);
    }
  });
  covariatePklLoader.wireSelect(sc);
  requestAnimationFrame(function() {
    requestAnimationFrame(function() {
      ensureTrajectorySession();
      loadPlot();
    });
  });
})();
