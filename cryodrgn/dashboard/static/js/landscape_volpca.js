(function() {
  var PLOTLY = window.CryoPlotlyArrays;
  var SHARED = window.CryoLandscapeVolShared;
  if (!SHARED) {
    throw new Error("CryoLandscapeVolShared is required (load landscape_vol_shared.js first).");
  }
  var postJson = SHARED.postJson;
  var plotlyTraceLength = SHARED.plotlyTraceLength;
  var normalizeViewDegrees = SHARED.normalizeViewDegrees;
  var mat3Identity = SHARED.mat3Identity;
  var mat3Mul = SHARED.mat3Mul;
  var mat3ForAxisTurn = SHARED.mat3ForAxisTurn;
  var shufflePick = SHARED.shufflePick;
  var montageLabelAt = SHARED.montageLabelAt;
  var validateViewMatrixText = SHARED.validateViewMatrixText;
  var attachOverlayClock = SHARED.attachOverlayClock;

  var gd = document.getElementById("volsketch");
  var plotStatusEl = document.getElementById("volsketch-plot-status");
  var animateStatusEl = document.getElementById("volsketch-animate-status");
  var animateProgressEl = document.getElementById("volsketch-animate-progress");
  var selSummaryEl = document.getElementById("volsketch-sel-summary");
  var selIndicesDetails = document.getElementById("volsketch-sel-indices-details");
  var selIndicesSummaryLabel = document.getElementById("volsketch-sel-indices-summary-label");
  var selIndicesList = document.getElementById("volsketch-sel-indices-list");
  var pcx = document.getElementById("volsketch-pcx");
  var pcy = document.getElementById("volsketch-pcy");
  var colorSel = document.getElementById("volsketch-color");
  var gifModeDescEl = document.getElementById("volsketch-mode-desc");
  var gifFrames = document.getElementById("volsketch-gif-frames");
  var gifFramesWrap = document.getElementById("volsketch-gif-frames-wrap");
  var previewGrid = document.getElementById("volsketch-preview-grid");
  var previewWrap = document.getElementById("volsketch-preview-wrap");
  var randomSelBtn = document.getElementById("volsketch-random-sel");
  var saveGifBtn = document.getElementById("volsketch-save-gif");
  var viewRotateRow = document.querySelector(".volsketch-view-rotate-row");
  var viewRotateAngleEl = document.getElementById("volsketch-view-rotate-angle");
  var viewMatrixInputEl = document.getElementById("volsketch-view-matrix-input");
  var viewMatrixApplyBtn = document.getElementById("volsketch-view-matrix-apply");
  var viewRotateBtns = Array.from(document.querySelectorAll("[data-volsketch-view-axis]"));

  function teardownVolsketchPreviews() {
    if (!previewGrid) return;
    previewGrid.querySelectorAll(".volsketch-anim-wrap").forEach(function(w) {
      if (w._volsketchCancelOverlay) {
        w._volsketchCancelOverlay();
        w._volsketchCancelOverlay = null;
      }
    });
  }

  function clearVolsketchPreviewGrid() {
    teardownVolsketchPreviews();
    if (previewGrid) previewGrid.innerHTML = "";
    syncPreviewRegion();
    syncViewRotationControls();
  }

  function volsketchHex6ToRgba(hex, a) {
    var m = /^#([0-9a-fA-F]{6})$/.exec(hex);
    if (!m) return null;
    var x = parseInt(m[1], 16);
    var r = (x >> 16) & 255;
    var g = (x >> 8) & 255;
    var b = x & 255;
    return "rgba(" + r + "," + g + "," + b + "," + a + ")";
  }

  function volsketchIsCircledMontageGlyphText(text) {
    var s = text == null ? "" : String(text);
    if (!s) return false;
    var code = s.charCodeAt(0);
    return code >= 0x24b6 && code <= 0x24cf;
  }

  /** Volume colour → circled glyph tint or round letter chip; covariate badges stay rectangular. */
  function volsketchApplyBadgeBackground(badge, color) {
    badge.style.color = "#1a1a1a";
    badge.style.backgroundColor = "";
    badge.style.borderColor = "";
    badge.classList.remove("volsketch-gif-overlay--on-tint");
    badge.classList.remove("volsketch-gif-overlay--circle-chip");
    if (typeof color !== "string" || !color.trim()) {
      return;
    }
    var c = color.trim();
    var rgba = null;
    if (/^#([0-9a-fA-F]{6})$/.test(c)) {
      rgba = volsketchHex6ToRgba(c, 0.88);
    } else {
      var rm = /^rgba?\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)/i.exec(c);
      if (rm) rgba = "rgba(" + rm[1] + "," + rm[2] + "," + rm[3] + ",0.88)";
    }
    if (!rgba) return;
    var label = badge.textContent || "";
    if (volsketchIsCircledMontageGlyphText(label)) {
      badge.style.color = rgba;
      return;
    }
    badge.classList.add("volsketch-gif-overlay--circle-chip");
    badge.style.backgroundColor = rgba;
    badge.style.borderColor = "rgba(27, 31, 36, 0.28)";
    badge.classList.add("volsketch-gif-overlay--on-tint");
  }

  function volsketchResetBadgeChrome(badge) {
    badge.style.backgroundColor = "";
    badge.style.borderColor = "";
    badge.style.color = "#1a1a1a";
    badge.classList.remove("volsketch-gif-overlay--on-tint");
    badge.classList.remove("volsketch-gif-overlay--circle-chip");
  }

  /** Keep pan/zoom across ``Plotly.restyle`` when selection styling updates (2-D scattergl). */
  function snapshotVolsketchAxesView(gd) {
    try {
      var fl = gd._fullLayout;
      if (!fl) return null;
      function copyRange(axis) {
        if (!axis || !axis.range || axis.range.length < 2) return null;
        return [axis.range[0], axis.range[1]];
      }
      return {
        xrange: copyRange(fl.xaxis),
        yrange: copyRange(fl.yaxis),
      };
    } catch (e) {
      return null;
    }
  }

  function restoreVolsketchAxesView(gd, snap) {
    if (!snap || typeof Plotly === "undefined" || !Plotly.relayout) {
      return Promise.resolve();
    }
    var patch = {};
    if (snap.xrange) patch["xaxis.range"] = snap.xrange;
    if (snap.yrange) patch["yaxis.range"] = snap.yrange;
    if (!Object.keys(patch).length) return Promise.resolve();
    return Plotly.relayout(gd, patch).catch(function() {});
  }

  /** In-dashboard labels only; GIF bytes on disk / save API stay unannotated. */
  function mountVolsketchPreviewOverlay(wrap, badge, covBadge, covVarEl, covValEl, img, spec) {
    wrap._volsketchCancelOverlay = null;
    function hideCov() {
      covVarEl.textContent = "";
      covValEl.textContent = "";
      covVarEl.hidden = true;
      covBadge.hidden = true;
      volsketchResetBadgeChrome(covBadge);
    }
    if (!spec || !spec.style) {
      badge.textContent = "";
      badge.hidden = true;
      volsketchResetBadgeChrome(badge);
      hideCov();
      return;
    }
    if (spec.style === "static") {
      badge.textContent = spec.text || "";
      badge.hidden = !badge.textContent;
      volsketchApplyBadgeBackground(badge, spec.badge_background);
      var ctext = spec.covariate_text != null ? String(spec.covariate_text).trim() : "";
      if (ctext) {
        var vLabStatic = (
          spec.covariate_variable_label != null
            ? String(spec.covariate_variable_label).trim()
            : ""
        );
        covVarEl.textContent = vLabStatic;
        covVarEl.hidden = !vLabStatic;
        covValEl.textContent = ctext;
        covBadge.hidden = false;
        volsketchApplyBadgeBackground(
          covBadge,
          spec.covariate_badge_background != null ? spec.covariate_badge_background : ""
        );
      } else {
        hideCov();
      }
      return;
    }
    if (spec.style === "rotate_frames") {
      var frameTexts = spec.frame_covariate_texts || [];
      var frameBgs = spec.frame_badge_backgrounds || [];
      var covVarRotate = (
        spec.covariate_variable_label != null
          ? String(spec.covariate_variable_label).trim()
          : ""
      );
      var fdRot = Math.max(1, parseInt(spec.frame_duration_ms, 10) || 100);
      var totalRot = Math.max(
        1,
        parseInt(spec.total_frames, 10) || frameTexts.length || 1
      );
      badge.textContent = spec.text || "";
      badge.hidden = !badge.textContent;
      volsketchApplyBadgeBackground(badge, spec.badge_background || "");
      if (!frameTexts.length) {
        hideCov();
        return;
      }
      function applyRotateFrameIdx(fi) {
        fi = Math.max(0, Math.min(frameTexts.length - 1, fi | 0));
        var covt = frameTexts[fi] != null ? String(frameTexts[fi]).trim() : "";
        var bg = frameBgs[fi] != null ? frameBgs[fi] : "";
        covVarEl.textContent = covVarRotate;
        covVarEl.hidden = !covVarRotate;
        if (covt) {
          covValEl.textContent = covt;
          covBadge.hidden = false;
          volsketchApplyBadgeBackground(covBadge, bg);
        } else {
          hideCov();
        }
      }
      attachOverlayClock(wrap, {
        frameDurationMs: fdRot,
        totalFrames: totalRot,
        cancelProp: "_volsketchCancelOverlay",
        applyFrameIdx: applyRotateFrameIdx,
        indexFromFrame: function (frameIdx) {
          return Math.min(
            frameTexts.length - 1,
            Math.floor((frameIdx * frameTexts.length) / totalRot)
          );
        }
      }).startOnImage(img);
      return;
    }
    if (spec.style !== "cycle_segments") {
      badge.hidden = true;
      volsketchResetBadgeChrome(badge);
      hideCov();
      return;
    }
    var labels = spec.segment_labels || [];
    var segBgs = spec.segment_backgrounds || [];
    var segCovBgs = spec.segment_covariate_backgrounds || [];
    var segCov = spec.segment_covariate_texts || [];
    var covVarLabelCycle = (
      spec.covariate_variable_label != null
        ? String(spec.covariate_variable_label).trim()
        : ""
    );
    var fpv = Math.max(1, parseInt(spec.frames_per_segment, 10) || 8);
    var fd = Math.max(1, parseInt(spec.frame_duration_ms, 10) || 100);
    if (!labels.length) {
      badge.hidden = true;
      volsketchResetBadgeChrome(badge);
      hideCov();
      return;
    }
    badge.hidden = false;
    var totalF = Math.max(1, parseInt(spec.total_frames, 10) || labels.length * fpv);
    function applySegmentIdx(idx) {
      idx = Math.max(0, Math.min(labels.length - 1, idx | 0));
      badge.textContent = labels[idx] || "";
      var bg = segBgs[idx] != null ? segBgs[idx] : "";
      volsketchApplyBadgeBackground(badge, bg);
      var covt = "";
      if (segCov.length > idx && segCov[idx] != null) {
        covt = String(segCov[idx]).trim();
      }
      covVarEl.textContent = covVarLabelCycle;
      covVarEl.hidden = !covVarLabelCycle;
      if (covt) {
        covValEl.textContent = covt;
        covBadge.hidden = false;
        var covBg = segCovBgs.length > idx && segCovBgs[idx] != null ? segCovBgs[idx] : bg;
        volsketchApplyBadgeBackground(covBadge, covBg);
      } else {
        covVarEl.hidden = true;
        covVarEl.textContent = "";
        covValEl.textContent = "";
        covBadge.hidden = true;
        volsketchResetBadgeChrome(covBadge);
      }
    }
    attachOverlayClock(wrap, {
      frameDurationMs: fd,
      totalFrames: totalF,
      cancelProp: "_volsketchCancelOverlay",
      applyFrameIdx: applySegmentIdx,
      indexFromFrame: function (frameIdx) {
        return Math.min(labels.length - 1, Math.floor(frameIdx / fpv));
      }
    }).startOnImage(img);
  }

  var GIF_MODE_DESC = {
    cycle: (
      "Single GIF, fixed camera: steps through your selected volumes. "
      + "If you select more than fit, up to <strong>50</strong> are chosen at random for the cycle."
    ),
    rotate_each: (
      "One rotating GIF per selected sketch. "
      + "If you select more than fit, up to <strong>5</strong> volumes are chosen at random."
    ),
    disabled: (
      "No ChimeraX GIF previews — click or lasso volumes on the scatter plot to select them only."
    ),
  };

  function currentGifMode() {
    var el = document.querySelector('input[name="volsketch-gif-mode"]:checked');
    return el ? el.value : "disabled";
  }

  var viewGif = {
    viewRotations: { x: 0, y: 0, z: 0 },
    lastChimeraxViewMatrix: "",
    chimeraxViewMatrixUnavailable: false,
    appliedViewMatrix: "",
    viewMatrixInputDirty: false,
    viewMatrixFieldFocused: false,
    landscapeAnimInFlight: false,
    lastAnimToken: null,
    lastBatchMode: null
  };
  var viewGifHooks = {
    getGifMode: function () { return currentGifMode(); },
    getSelectedVols: function () { return selectedVols; },
    getMeta: function () { return META; },
    clearPreviewGrid: function () { clearVolsketchPreviewGrid(); },
    cancelPendingGifWork: function () { cancelPendingGifWork(); },
    scheduleAutoGif: function (reason) { scheduleAutoGif(reason); },
    syncAnimOutputControls: function () { syncAnimOutputControls(); }
  };
  var viewGifControls = SHARED.createViewGifControls({
    state: viewGif,
    els: {
      animateStatusEl: animateStatusEl,
      animateProgressEl: animateProgressEl,
      saveGifBtn: saveGifBtn,
      randomSelBtn: randomSelBtn,
      previewGrid: previewGrid,
      viewRotateRow: viewRotateRow,
      viewRotateAngleEl: viewRotateAngleEl,
      viewMatrixInputEl: viewMatrixInputEl,
      viewMatrixApplyBtn: viewMatrixApplyBtn,
      viewRotateBtns: viewRotateBtns
    },
    hooks: viewGifHooks
  });
  var syncSaveGifButton = viewGifControls.syncSaveGifButton;
  var syncViewRotationControls = viewGifControls.syncViewRotationControls;
  var setAnimateStatus = viewGifControls.setAnimateStatus;
  var showAnimBusySelectionMsg = viewGifControls.showAnimBusySelectionMsg;
  var clearAnimPreviewState = viewGifControls.clearAnimPreviewState;
  var finishSelectionWithoutAnimation = viewGifControls.finishSelectionWithoutAnimation;
  var maxSelectable = viewGifControls.maxSelectable;
  var syncRandomSelButton = viewGifControls.syncRandomSelButton;
  var applyViewMatrixFromField = viewGifControls.applyViewMatrixFromField;
  var applyViewRotation = viewGifControls.applyViewRotation;
  var clearAppliedViewMatrix = viewGifControls.clearAppliedViewMatrix;
  var syncViewMatrixField = viewGifControls.syncViewMatrixField;
  var animationsEnabled = viewGifControls.animationsEnabled;
  var currentViewRotationPayload = viewGifControls.currentViewRotationPayload;

  function cancelPendingGifWork() {
    if (debounceGifTimer) {
      debounceGifTimer.cancel();
      debounceGifTimer = null;
    }
    gifReqGen++;
    viewGif.landscapeAnimInFlight = false;
  }

  function syncAnimOutputControls() {
    syncGifModeDescription();
    syncGifFramesVisibility();
    syncPreviewRegion();
    if (randomSelBtn && META) {
      randomSelBtn.disabled = viewGif.landscapeAnimInFlight;
      if (viewGif.landscapeAnimInFlight) {
        randomSelBtn.title = "Wait for ChimeraX to finish the current animation preview.";
      } else {
        randomSelBtn.removeAttribute("title");
      }
    }
    syncViewRotationControls();
  }

  function syncGifModeDescription() {
    if (!gifModeDescEl) return;
    var m = currentGifMode();
    gifModeDescEl.innerHTML = GIF_MODE_DESC[m] || GIF_MODE_DESC.cycle;
  }

  function syncPreviewRegion() {
    if (!previewGrid) return;
    var cycle = currentGifMode() === "cycle";
    previewGrid.classList.toggle("volsketch-preview-grid--cycle", cycle);
    var n = previewGrid.querySelectorAll("figure").length;
    var show = animationsEnabled() && n > 0;
    var cols = 1;
    if (show) {
      cols = cycle || n <= 1 ? 1 : 2;
    }
    previewGrid.style.setProperty("--volsketch-preview-cols", String(cols));
    if (previewWrap) {
      previewWrap.hidden = !show;
      previewWrap.style.setProperty("--volsketch-preview-cols", String(cols));
    }
  }

  function syncGifFramesVisibility() {
    if (!gifFramesWrap) return;
    var m = currentGifMode();
    var showRot = m === "rotate_each";
    gifFramesWrap.style.display = showRot ? "block" : "none";
    syncPreviewRegion();
  }
  syncAnimOutputControls();

  var META = null;
  var selectedVols = new Set();
  /** Stable A/B/… label per sketch volume id (order of first selection). */
  var volMontageLabel = {};
  var nextMontageLabelIdx = 0;
  /** Ignore ``plotly_selected`` until this timestamp (click-toggle vs Plotly re-select race). */
  var suppressPlotlySelectedUntil = 0;
  /** True while the user is drawing a lasso/box (``plotly_selecting``); false for click-only selects. */
  var volLassoBoxGestureActive = false;
  var volsketchSelectingDimTok = 0;
  /** True during lasso/box drag — suppress mid-gesture selection commits. */
  var volsketchLassoDimArmed = false;
  var volsketchLassoDimPreviewDone = false;
  var volsketchLassoSelectTimer = null;
  /** Last opacity dimming index set applied (committed selection / clear). */
  var volsketchLastDimIndicesKey = "";
  var volsketchDimRestyleBusy = false;
  var volsketchDimRestyleQueued = null;
  /** Bumped on click-toggle; stale GIF responses must not rewrite ``selectedVols``. */
  var volSelectionEpoch = 0;
  var volSelectionOverlayTraceName = "cdrgnVolSelectionOverlay";
  var volSelectionOverlayTraceAdded = false;
  /** Sketch volume id → plot trace point index (rebuilt after each scatter load). */
  var volIdToPointIndex = {};
  var clickTimer = null;
  var clickLastVol = null;
  var debounceGifTimer = null;
  var gifReqGen = 0;
  var debouncedGifReason = "selection";

  /** Vol index as in ``vol_NNN.mrc`` (``:03d`` in Python). */
  function volSketchFilenameIndex(v) {
    var n = typeof v === "number" ? v : parseInt(String(v), 10);
    if (isNaN(n)) return String(v);
    return String(n).padStart(3, "0");
  }

  function setPlotStatus(msg, isErr) {
    if (!plotStatusEl) return;
    plotStatusEl.textContent = msg || "";
    plotStatusEl.style.color = isErr ? "var(--error, #b42318)" : "";
  }

  function customDataRowAsArray(row) {
    return PLOTLY ? PLOTLY.rowAsArray(row) : (Array.isArray(row) ? row : []);
  }

  function volIdAtPointIndex(trace, i) {
    if (trace.ids && PLOTLY.rowsEqualLength(trace.ids, trace.x)) {
      var idVal = PLOTLY.valueAt(trace.ids, i);
      if (idVal != null && idVal !== "") {
        var vid = parseInt(String(idVal), 10);
        if (!isNaN(vid)) return vid;
      }
    }
    var cd = trace.customdata;
    if (cd && PLOTLY.rowsEqualLength(cd, trace.x)) {
      var row = customDataRowAsArray(PLOTLY.rowAt(cd, i));
      if (row.length) return parseInt(String(row[0]), 10);
    }
    return NaN;
  }

  function allPlotVolIds() {
    if (!gd || !gd.data || !gd.data[0]) return [];
    var trace = gd.data[0];
    var n = plotlyTraceLength(trace, "x");
    if (!n) return [];
    var s = new Set();
    for (var i = 0; i < n; i++) {
      var v = volIdAtPointIndex(trace, i);
      if (!isNaN(v)) s.add(v);
    }
    return Array.from(s).sort(function(a, b) { return a - b; });
  }

  function resetVolMontageLabels() {
    volMontageLabel = {};
    nextMontageLabelIdx = 0;
  }

  /** Fresh A/B/… in sorted sketch-volume order (each new lasso/box selection). */
  function assignVolMontageLabelsSorted() {
    resetVolMontageLabels();
    var sorted = Array.from(selectedVols).sort(function(a, b) { return a - b; });
    for (var li = 0; li < sorted.length; li++) {
      volMontageLabel[sorted[li]] = montageLabelAt(li);
    }
    nextMontageLabelIdx = sorted.length;
  }

  function syncStableSelectionLabels() {
    if (!selectedVols.size) {
      resetVolMontageLabels();
      return;
    }
    var k;
    var toDrop = [];
    for (k in volMontageLabel) {
      if (!Object.prototype.hasOwnProperty.call(volMontageLabel, k)) continue;
      var vk = parseInt(k, 10);
      if (!selectedVols.has(vk)) toDrop.push(k);
    }
    for (var di = 0; di < toDrop.length; di++) {
      delete volMontageLabel[toDrop[di]];
    }
    selectedVols.forEach(function(v) {
      if (volMontageLabel[v] === undefined) {
        volMontageLabel[v] = montageLabelAt(nextMontageLabelIdx++);
      }
    });
  }

  function montageLabelForVol(v) {
    syncStableSelectionLabels();
    return volMontageLabel[v] != null ? volMontageLabel[v] : "";
  }

  function clearVolsketchGeometricSelection() {
    if (!gd) return;
    try {
      Plotly.relayout(gd, {
        selections: [],
        selectionrevision: (gd.layout && gd.layout.selectionrevision != null
          ? gd.layout.selectionrevision + 1
          : Date.now())
      });
    } catch (e) { /* ignore */ }
  }

  function updateSelLabel() {
    syncStableSelectionLabels();
    var arr = Array.from(selectedVols).sort(function(a,b){ return a-b; });
    var nTotal = META && META.n_volumes != null ? Number(META.n_volumes) : NaN;
    if (selSummaryEl) {
      if (!isNaN(nTotal) && nTotal >= 0) {
        selSummaryEl.textContent = arr.length + "/" + nTotal + " sketched volumes selected";
      } else {
        selSummaryEl.textContent = arr.length
          ? (arr.length + " sketched volumes selected")
          : "No sketched volumes selected";
      }
    }
    if (selIndicesDetails && selIndicesList && selIndicesSummaryLabel) {
      selIndicesList.innerHTML = "";
      if (!arr.length) {
        selIndicesDetails.hidden = true;
        selIndicesDetails.open = false;
      } else {
        selIndicesDetails.hidden = false;
        selIndicesSummaryLabel.textContent = (
          "Selected volume indices (" + arr.length + ")"
        );
        var listParts = [];
        arr.forEach(function(v) {
          listParts.push(volSketchFilenameIndex(v) + " (" + montageLabelForVol(v) + ")");
        });
        var listLabel = listParts.join(", ");
        selIndicesList.setAttribute(
          "aria-label",
          "Selected sketch volume indices: " + listLabel
        );
        arr.forEach(function(v) {
          var li = document.createElement("li");
          li.textContent = volSketchFilenameIndex(v) + " (" + montageLabelForVol(v) + ")";
          selIndicesList.appendChild(li);
        });
      }
    }
  }

  function traceForPlotlyPoint(pt) {
    if (!gd || !gd.data || !pt) return null;
    var cn = pt.curveNumber;
    if (cn != null && gd.data[cn]) return gd.data[cn];
    return gd.data[0] || null;
  }

  function volFromPoint(pt) {
    if (!pt) return NaN;
    if (pt.id != null && String(pt.id) !== "") {
      var idv = parseInt(String(pt.id), 10);
      if (!isNaN(idv)) return idv;
    }
    var row = customDataRowAsArray(pt.customdata);
    if (row.length) {
      var cdv = parseInt(String(row[0]), 10);
      if (!isNaN(cdv)) return cdv;
    }
    var trace = traceForPlotlyPoint(pt);
    if (trace && pt.pointNumber != null && pt.pointNumber >= 0) {
      var vi = volIdAtPointIndex(trace, pt.pointNumber);
      if (!isNaN(vi)) return vi;
    }
    return NaN;
  }

  function baseTracePointsFromSelectedEvent(ev) {
    var pts = (ev && ev.points) ? ev.points : [];
    if (!pts.length) return [];
    var overlayIdx = volSelectionOverlayTraceIndex();
    var out = [];
    var pi;
    for (pi = 0; pi < pts.length; pi++) {
      var pt = pts[pi];
      if (overlayIdx != null && pt.curveNumber === overlayIdx) continue;
      if (pt.curveNumber === 0 || pt.curveNumber == null) out.push(pt);
    }
    return out.length ? out : pts;
  }

  function _hexToRgbVs(hex) {
    var m = /^#([0-9a-f]{3}|[0-9a-f]{6})$/i.exec(String(hex || "").trim());
    if (!m) return null;
    var s = m[1];
    if (s.length === 3) {
      return {
        r: parseInt(s[0] + s[0], 16),
        g: parseInt(s[1] + s[1], 16),
        b: parseInt(s[2] + s[2], 16),
      };
    }
    return {
      r: parseInt(s.slice(0, 2), 16),
      g: parseInt(s.slice(2, 4), 16),
      b: parseInt(s.slice(4, 6), 16),
    };
  }

  function _parseRgbLikeVs(s) {
    var m = /^rgba?\(\s*(\d+)[\s,]+(\d+)[\s,]+(\d+)/i.exec(String(s || "").trim());
    if (!m) return null;
    return { r: +m[1], g: +m[2], b: +m[3] };
  }

  function _fillRelLumVs(css) {
    var rgb = _hexToRgbVs(css) || _parseRgbLikeVs(css);
    if (!rgb) return 0.5;
    function lin(u) {
      u /= 255;
      return u <= 0.03928 ? u / 12.92 : Math.pow((u + 0.055) / 1.055, 2.4);
    }
    var R = lin(rgb.r);
    var G = lin(rgb.g);
    var B = lin(rgb.b);
    return 0.2126 * R + 0.7152 * G + 0.0722 * B;
  }

  function markerFillCssAtIndexVs(trace, gd, i) {
    var full = gd._fullData && gd._fullData[0];
    var expanded = full && full.marker && full.marker.color;
    if (PLOTLY.isArray(expanded)) {
      var exVal = PLOTLY.valueAt(expanded, i);
      if (exVal != null && typeof exVal === "string") return exVal;
    }
    var mk = trace.marker || {};
    var mc = mk.color;
    if (typeof mc === "string") return mc;
    if (PLOTLY.isArray(mc)) {
      var mcStr = PLOTLY.valueAt(mc, i);
      if (mcStr != null && typeof mcStr === "string") return mcStr;
    }
    return "#4a5568";
  }

  function selectionOutlineForFillVs(fillCss) {
    return _fillRelLumVs(fillCss) < 0.34 ? "#f1f5f9" : "#0f172a";
  }

  /** Match ``latent3d_landscape_vol_animations.js`` — keep selection overlay sizes tied to API trace. */
  function referenceScatter3dBaseMarkerSize(trace, graphDiv) {
    var full = graphDiv && graphDiv._fullData && graphDiv._fullData[0];
    var marker = (full && full.marker) || (trace && trace.marker);
    if (!marker || marker.size == null) return null;
    var sz = marker.size;
    if (typeof sz === "number" && isFinite(sz) && sz > 0) return sz;
    if (PLOTLY.isArray(sz) && PLOTLY.length(sz)) {
      var minS = Infinity;
      var si;
      var szLen = PLOTLY.length(sz);
      for (si = 0; si < szLen; si++) {
        var one = PLOTLY.valueAt(sz, si);
        if (typeof one === "number" && isFinite(one) && one > 0 && one < minS) minS = one;
      }
      if (minS < Infinity) return minS;
    }
    return null;
  }

  function rebuildVolIdPointIndexMap() {
    volIdToPointIndex = {};
    if (!gd || !gd.data || !gd.data[0]) return;
    var trace = gd.data[0];
    var n = plotlyTraceLength(trace, "x");
    var hasIds = trace.ids && PLOTLY.rowsEqualLength(trace.ids, trace.x);
    var cd = trace.customdata;
    if (!hasIds && (!cd || !PLOTLY.rowsEqualLength(cd, trace.x))) return;
    for (var i = 0; i < n; i++) {
      var v = volIdAtPointIndex(trace, i);
      if (!isNaN(v)) volIdToPointIndex[v] = i;
    }
  }

  function volSelectionOverlayTraceIndex() {
    if (!gd || !gd.data) return null;
    for (var i = 0; i < gd.data.length; i++) {
      if (gd.data[i] && gd.data[i].name === volSelectionOverlayTraceName) return i;
    }
    return null;
  }

  function volSelectionHiMarkerSize(trace, graphDiv) {
    var mkFallback = 9 * (1 - 0.13);
    var refSz = referenceScatter3dBaseMarkerSize(trace, graphDiv);
    return refSz != null ? Math.max(3, refSz * (11 / 9)) : Math.max(3, mkFallback * (11 / 9));
  }

  function ensureVolSelectionOverlayTrace(baseTrace) {
    var idx = volSelectionOverlayTraceIndex();
    if (idx != null) return idx;
    if (!gd || !baseTrace) return null;
    var baseMarker = baseTrace.marker || {};
    var overlayMarker = {
      size: volSelectionHiMarkerSize(baseTrace, gd),
      opacity: 0.86 * 0.8,
      line: { width: 1, color: "#0f172a" },
    };
    overlayMarker.color = overlayMarker.color || "#4a5568";
    if (baseMarker.color != null && typeof baseMarker.color === "string") {
      overlayMarker.color = baseMarker.color;
    }
    var tf = {
      size: 12,
      color: "#1a1a1a",
      family: "system-ui, Segoe UI, sans-serif",
    };
    var overlay = {
      name: volSelectionOverlayTraceName,
      // SVG scatter overlay: Scattergl + text restyle can trip WebGL (glText) in headless runs.
      type: "scatter",
      x: [],
      y: [],
      mode: "markers+text",
      text: [],
      textposition: "top center",
      textfont: tf,
      customdata: [],
      marker: overlayMarker,
      hovertemplate: baseTrace.hovertemplate,
      showlegend: false,
    };
    try { Plotly.addTraces(gd, [overlay]); } catch (e) { /* ignore */ }
    idx = volSelectionOverlayTraceIndex();
    volSelectionOverlayTraceAdded = idx != null;
    return idx;
  }

  /** Match baseline ``landscape_volpca`` per-point opacities (``baseOp`` / ``dimOp``). */
  var VOLSKETCH_SCATTER_BASE_OP = 0.75 * 0.8;
  var VOLSKETCH_SCATTER_DIM_OP = 0.66 * 0.8;
  var VOLSKETCH_LASSO_DEBOUNCE_MS = 200;

  function volsketchDimIndicesKey(indices) {
    if (!indices || !indices.length) return "";
    var sorted = indices.slice().sort(function(a, b) { return a - b; });
    return sorted.join(",");
  }

  /**
   * Start lasso/box drag: drop committed per-point opacity arrays so Plotly ``selectedpoints``
   * preview stays stable (matches particle explorer scattergl dimming).
   */
  function beginVolsketchLassoDimmingGesture() {
    if (volsketchLassoDimPreviewDone) return;
    volsketchLassoDimPreviewDone = true;
    if (!gd || !gd.data || !gd.data[0] || gd.data[0].type !== "scattergl") return;
    var trace = gd.data[0];
    var n = plotlyTraceLength(trace, "x");
    if (!n) return;
    var mo = trace.marker && trace.marker.opacity;
    var perPoint =
      mo != null &&
      typeof mo !== "number" &&
      PLOTLY.isArray(mo) &&
      PLOTLY.length(mo) === n;
    var patch = {
      selectedpoints: [null],
      "unselected.marker.opacity": [VOLSKETCH_SCATTER_DIM_OP],
    };
    if (perPoint) patch["marker.opacity"] = [VOLSKETCH_SCATTER_BASE_OP];
    try {
      Plotly.restyle(gd, patch, [0]);
    } catch (e) { /* ignore */ }
  }

  /** Committed selection / clear: scattergl ``selectedpoints`` dimming (no per-point opacity arrays). */
  function applyBaseTraceOpacityDimming(pointIndices, opts) {
    opts = opts || {};
    if (!gd || !gd.data || !gd.data[0]) return Promise.resolve();
    var trace = gd.data[0];
    var n = plotlyTraceLength(trace, "x");
    if (!n) return Promise.resolve();
    var indices = pointIndices || [];
    if (opts.skipEmpty && !indices.length) return Promise.resolve();
    var key = volsketchDimIndicesKey(indices);
    if (opts.dedupe && key === volsketchLastDimIndicesKey) return Promise.resolve();
    if (volsketchDimRestyleBusy) {
      volsketchDimRestyleQueued = {
        pointIndices: indices.slice(),
        opts: opts,
      };
      return Promise.resolve();
    }
    volsketchDimRestyleBusy = true;
    var hasSel = indices.length > 0;
    var restyle;
    if (!hasSel) {
      restyle = {
        selectedpoints: [null],
        "marker.opacity": [VOLSKETCH_SCATTER_BASE_OP],
        "unselected.marker.opacity": [VOLSKETCH_SCATTER_BASE_OP],
      };
    } else {
      restyle = {
        selectedpoints: [indices.slice()],
        "marker.opacity": [VOLSKETCH_SCATTER_BASE_OP],
        "unselected.marker.opacity": [VOLSKETCH_SCATTER_DIM_OP],
      };
    }
    function finishDimRestyle() {
      volsketchDimRestyleBusy = false;
      volsketchLastDimIndicesKey = key;
      var queued = volsketchDimRestyleQueued;
      volsketchDimRestyleQueued = null;
      if (queued) {
        applyBaseTraceOpacityDimming(queued.pointIndices, queued.opts);
      }
    }
    try {
      var p = Plotly.restyle(gd, restyle, [0]);
      if (p && typeof p.then === "function") {
        return p.then(finishDimRestyle).catch(function() {
          finishDimRestyle();
          return null;
        });
      }
    } catch (e) { /* ignore */ }
    finishDimRestyle();
    return Promise.resolve();
  }

  /** Scattergl may keep selection paint until dragmode is nudged (see particle explorer). */
  function scheduleVolsketchScatterglPaintFlush() {
    CryoPagePending.scatterglPaintFlush(gd, { dragmode: "lasso" });
  }

  function updateVolSelectionOverlay(pointIndices, labelByVol, baseTrace) {
    pointIndices = pointIndices || [];
    labelByVol = labelByVol || {};
    if (!gd || !baseTrace) return Promise.resolve();
    var overlayIdx = ensureVolSelectionOverlayTrace(baseTrace);
    if (overlayIdx == null) return Promise.resolve();
    var xAll = baseTrace.x;
    var yAll = baseTrace.y;
    var cdAll = baseTrace.customdata;
    var hiSize = volSelectionHiMarkerSize(baseTrace, gd);
    var hiOp = 0.86 * 0.8;
    var tf = {
      size: 12,
      color: "#1a1a1a",
      family: "system-ui, Segoe UI, sans-serif",
    };
    if (!pointIndices.length) {
      return Plotly.restyle(
        gd,
        {
          x: [[]],
          y: [[]],
          text: [[]],
          customdata: [[]],
          "marker.size": [[hiSize]],
          "marker.opacity": [[hiOp]],
        },
        [overlayIdx]
      ).catch(function() { return null; });
    }
    var k = pointIndices.length;
    var xSel = new Array(k);
    var ySel = new Array(k);
    var texts = new Array(k);
    var cdSel = new Array(k);
    var sizes = new Array(k);
    var opacities = new Array(k);
    var lineWidths = new Array(k);
    var lineColors = new Array(k);
    var markerColors = null;
    var mcAll = baseTrace.marker ? baseTrace.marker.color : null;
    if (mcAll != null && typeof mcAll !== "string" && PLOTLY.isArray(mcAll)) {
      markerColors = new Array(k);
    }
    for (var ki = 0; ki < k; ki++) {
      var ti = pointIndices[ki];
      xSel[ki] = xAll ? PLOTLY.valueAt(xAll, ti) : null;
      ySel[ki] = yAll ? PLOTLY.valueAt(yAll, ti) : null;
      cdSel[ki] = cdAll ? PLOTLY.rowAt(cdAll, ti) : null;
      var v = volIdAtPointIndex(baseTrace, ti);
      texts[ki] = !isNaN(v) && labelByVol[v] != null ? labelByVol[v] : "";
      sizes[ki] = hiSize;
      opacities[ki] = hiOp;
      lineWidths[ki] = 1;
      lineColors[ki] = selectionOutlineForFillVs(markerFillCssAtIndexVs(baseTrace, gd, ti));
      if (markerColors) markerColors[ki] = PLOTLY.valueAt(mcAll, ti);
    }
    var upd = {
      x: [xSel],
      y: [ySel],
      text: [texts],
      customdata: [cdSel],
      "marker.size": [sizes],
      "marker.opacity": [opacities],
      "marker.line.width": [lineWidths],
      "marker.line.color": [lineColors],
      mode: "markers+text",
      textposition: "top center",
      textfont: tf,
    };
    if (markerColors) upd["marker.color"] = [markerColors];
    return Plotly.restyle(gd, upd, [overlayIdx]).catch(function() { return null; });
  }

  function refreshSelectionHighlight() {
    if (volsketchLassoDimArmed) return;
    if (!gd || !gd.data || !gd.data[0]) return;
    var trace = gd.data[0];
    var snap = snapshotVolsketchAxesView(gd);
    syncStableSelectionLabels();
    var sortedSel = Array.from(selectedVols).sort(function(a, b) { return a - b; });
    var labelByVol = {};
    var pointIndices = [];
    for (var li = 0; li < sortedSel.length; li++) {
      var vid = sortedSel[li];
      labelByVol[vid] = montageLabelForVol(vid);
      var pi = volIdToPointIndex[vid];
      if (pi != null) pointIndices.push(pi);
    }
    var flushDim = !pointIndices.length;
    if (flushDim) volsketchLastDimIndicesKey = "";
    var dimP = applyBaseTraceOpacityDimming(pointIndices, {
      dedupe: false,
      skipEmpty: false,
    });
    if (flushDim && dimP && typeof dimP.then === "function") {
      dimP = dimP.then(function() {
        scheduleVolsketchScatterglPaintFlush();
        return null;
      });
    } else if (flushDim) {
      scheduleVolsketchScatterglPaintFlush();
    }
    var overlayP = updateVolSelectionOverlay(pointIndices, labelByVol, trace);
    function finish() {
      restoreVolsketchAxesView(gd, snap);
    }
    var jobs = [];
    if (dimP && typeof dimP.then === "function") jobs.push(dimP);
    if (overlayP && typeof overlayP.then === "function") jobs.push(overlayP);
    if (jobs.length) {
      Promise.all(jobs).then(finish).catch(finish);
    } else {
      CryoPagePending.frame(finish, "selection highlight");
    }
  }

  function plotlySelectedSuppressed() {
    return Date.now() < suppressPlotlySelectedUntil || clickTimer !== null;
  }

  function beginClickToggleSelection() {
    volLassoBoxGestureActive = false;
    volsketchLassoDimArmed = false;
    volsketchLassoDimPreviewDone = false;
    suppressPlotlySelectedUntil = Date.now() + 1000;
    volSelectionEpoch++;
    cancelPendingGifWork();
    clearVolsketchGeometricSelection();
  }

  function volFromClickEvent(ev) {
    if (!ev || !ev.points || !ev.points.length) return NaN;
    var pi;
    var overlayIdx = volSelectionOverlayTraceIndex();
    if (overlayIdx != null) {
      for (pi = 0; pi < ev.points.length; pi++) {
        if (ev.points[pi].curveNumber === overlayIdx) {
          var vOv = volFromPoint(ev.points[pi]);
          if (!isNaN(vOv)) return vOv;
        }
      }
    }
    for (pi = 0; pi < ev.points.length; pi++) {
      var pt = ev.points[pi];
      if (pt.curveNumber !== 0 && pt.curveNumber != null) continue;
      var v = volFromPoint(pt);
      if (!isNaN(v)) return v;
    }
    for (pi = 0; pi < ev.points.length; pi++) {
      var v2 = volFromPoint(ev.points[pi]);
      if (!isNaN(v2)) return v2;
    }
    return NaN;
  }

  function plotlySelectedFromLassoOrBox(ev, fromLassoBoxGesture) {
    if (!ev || !ev.points || !ev.points.length) return false;
    if (plotlySelectedSuppressed()) return false;
    if (fromLassoBoxGesture) return true;
    return ev.points.length > 1;
  }

  function toggleVol(v) {
    if (viewGif.landscapeAnimInFlight) {
      showAnimBusySelectionMsg();
      return;
    }
    if (selectedVols.has(v)) {
      selectedVols.delete(v);
    } else {
      if (selectedVols.size >= maxSelectable()) {
        setAnimateStatus("Selection capped at the number of sketch volumes.", false, true);
        return;
      }
      selectedVols.add(v);
    }
    setPlotStatus("", false);
    setAnimateStatus("", false, false);
    updateSelLabel();
    refreshSelectionHighlight();
    scheduleAutoGif("selection");
  }

  function scheduleAutoGif(reason) {
    reason = reason || "selection";
    debouncedGifReason = reason;
    if (debounceGifTimer) debounceGifTimer.cancel();
    if (!animationsEnabled()) {
      debounceGifTimer = CryoPagePending.later(function() {
        debounceGifTimer = null;
        finishSelectionWithoutAnimation(reason);
      }, 600, "selection settles");
      return;
    }
    debounceGifTimer = CryoPagePending.later(function() {
      debounceGifTimer = null;
      var r = debouncedGifReason;
      debouncedGifReason = "selection";
      runAutoGif(r);
    }, 600, "selection settles");
  }

  function runAutoGif(reason) {
    reason = reason || "selection";
    if (!animationsEnabled()) {
      finishSelectionWithoutAnimation(reason);
      return;
    }
    var vols = Array.from(selectedVols).sort(function(a,b){ return a-b; });
    if (!vols.length) {
      viewGif.landscapeAnimInFlight = false;
      clearAnimPreviewState();
      setAnimateStatus("", false, false);
      syncSaveGifButton();
      return;
    }
    var myGen = ++gifReqGen;
    var epochAtRequest = volSelectionEpoch;
    viewGif.landscapeAnimInFlight = true;
    viewGif.lastChimeraxViewMatrix = "";
    viewGif.chimeraxViewMatrixUnavailable = false;
    syncSaveGifButton();
    syncViewMatrixField();
    var cpus = META && META.chimerax_cpus != null ? Number(META.chimerax_cpus) : 1;
    var cpuPhrase = cpus === 1 ? "1 CPU" : cpus + " CPUs";
    var keepPreviews = previewGrid && previewGrid.children.length > 0 && (
      reason === "color" || reason === "gif_mode" || reason === "gif_frames"
      || reason === "view_rotation" || reason === "view_matrix"
    );
    var statusMsg = keepPreviews
      ? ("Re-rendering volume previews with " + cpus + " CPUs")
      : ("Rendering GIFs with ChimeraX (using " + cpuPhrase + ")…");
    setAnimateStatus(statusMsg, true, false);
    if (!keepPreviews) {
      teardownVolsketchPreviews();
      previewGrid.innerHTML = "";
      syncPreviewRegion();
    }
    // The letters on the plot, so that each preview carries its volume's letter (the
    // server's own lettering follows the volume numbers, not the order chosen).
    var volLabels = {};
    vols.forEach(function(v) {
      if (volMontageLabel[v] !== undefined) volLabels[v] = volMontageLabel[v];
    });
    var animPayload = {
      vol_indices: vols,
      vol_labels: volLabels,
      mode: currentGifMode(),
      gif_frames: parseInt(gifFrames.value, 10) || 20,
      chimerax_cpus: cpus,
      color_mode: colorSel.value,
    };
    if (viewGif.appliedViewMatrix) {
      animPayload.view_matrix = viewGif.appliedViewMatrix;
    } else {
      animPayload.view_rotations = currentViewRotationPayload();
    }
    if (
      reason !== "color"
      && currentGifMode() === "cycle"
      && viewGif.lastAnimToken
      && viewGif.lastBatchMode === "rotate_each"
    ) {
      animPayload.reuse_rotate_keyframes_token = viewGif.lastAnimToken;
    }
    postJson("/api/landscape_volpca/generate_animations", animPayload).then(function(j) {
      if (myGen !== gifReqGen) return;
      viewGif.landscapeAnimInFlight = false;
      viewGif.lastAnimToken = j.token;
      viewGif.lastBatchMode = j.batch_mode != null ? j.batch_mode : null;
      viewGif.lastChimeraxViewMatrix = j.view_matrix != null ? String(j.view_matrix).trim() : "";
      if (!viewGif.lastChimeraxViewMatrix && j.items && j.items.length && j.items[0].view_matrix != null) {
        viewGif.lastChimeraxViewMatrix = String(j.items[0].view_matrix).trim();
      }
      viewGif.chimeraxViewMatrixUnavailable = !viewGif.lastChimeraxViewMatrix;
      viewGif.viewMatrixInputDirty = false;
      syncViewMatrixField();
      var ds = j.duration_s != null ? Number(j.duration_s) : NaN;
      var doneMsg = !isNaN(ds)
        ? ("Finished animating in " + Math.round(ds) + " s.")
        : "Finished animating.";
      // Volumes that show nothing at the contour level: their frames are white.
      if (j.warning) doneMsg += " " + j.warning;
      setAnimateStatus(doneMsg, false, false);
      if (!j.items || !j.items.length) {
        syncPreviewRegion();
        syncSaveGifButton();
        return;
      }
      teardownVolsketchPreviews();
      previewGrid.innerHTML = "";
      j.items.forEach(function(it) {
        var fig = document.createElement("figure");
        var wrap = document.createElement("div");
        wrap.className = "volsketch-anim-wrap";
        var badge = document.createElement("span");
        badge.className = "volsketch-gif-overlay";
        var covBadge = document.createElement("span");
        covBadge.className = "volsketch-gif-overlay volsketch-gif-overlay--cov";
        var covVarEl = document.createElement("span");
        covVarEl.className = "volsketch-gif-cov-var";
        covVarEl.hidden = true;
        var covValEl = document.createElement("span");
        covValEl.className = "volsketch-gif-cov-val";
        covBadge.appendChild(covVarEl);
        covBadge.appendChild(covValEl);
        var img = document.createElement("img");
        img.alt = "";
        img.src = "data:image/gif;base64," + it.gif_b64;
        wrap.appendChild(img);
        wrap.appendChild(badge);
        wrap.appendChild(covBadge);
        fig.appendChild(wrap);
        mountVolsketchPreviewOverlay(wrap, badge, covBadge, covVarEl, covValEl, img, it.preview_overlay);
        previewGrid.appendChild(fig);
      });
      syncPreviewRegion();
      if (
        j.rendered_vol_indices
        && j.rendered_vol_indices.length
        && epochAtRequest === volSelectionEpoch
      ) {
        var synced = new Set();
        j.rendered_vol_indices.forEach(function(x) {
          var v = parseInt(x, 10);
          if (!isNaN(v)) synced.add(v);
        });
        selectedVols = synced;
        updateSelLabel();
        refreshSelectionHighlight();
      }
      syncSaveGifButton();
    }).catch(function(e) {
      if (myGen !== gifReqGen) return;
      viewGif.landscapeAnimInFlight = false;
      viewGif.chimeraxViewMatrixUnavailable = false;
      syncViewMatrixField();
      setAnimateStatus(String(e), false, true);
      syncSaveGifButton();
    });
  }

  function allVolsketchAxisValues() {
    var out = [];
    var j;
    var nPc = META && META.n_pc != null ? META.n_pc : 0;
    var nUm = META && META.n_umap != null ? META.n_umap : 0;
    for (j = 0; j < nPc; j++) out.push("pc:" + j);
    for (j = 0; j < nUm; j++) out.push("umap:" + j);
    return out;
  }

  function bumpVolsketchYIfSameAxis() {
    var vals = allVolsketchAxisValues();
    if (vals.length < 2 || pcx.value !== pcy.value) return;
    var ix = vals.indexOf(pcx.value);
    var next = (ix + 1) % vals.length;
    pcy.value = vals[next];
  }

  function fillAxisSelects() {
    if (!META) return;
    var nPc = META.n_pc || 0;
    var nUm = META.n_umap || 0;
    var evr = META.explained_variance_ratio || null;
    var prevX = pcx.value;
    var prevY = pcy.value;
    pcx.innerHTML = "";
    pcy.innerHTML = "";
    function appendOptions(sel) {
      var j;
      for (j = 0; j < nPc; j++) {
        var ox = document.createElement("option");
        ox.value = "pc:" + j;
        var lab = "Vol PC" + (j + 1);
        if (evr && j < evr.length) {
          lab += " (" + (100 * Number(evr[j])).toFixed(1) + "%)";
        }
        ox.textContent = lab;
        sel.appendChild(ox);
      }
      for (j = 0; j < nUm; j++) {
        var ou = document.createElement("option");
        ou.value = "umap:" + j;
        ou.textContent = "UMAP" + (j + 1);
        sel.appendChild(ou);
      }
    }
    appendOptions(pcx);
    appendOptions(pcy);
    var vals = allVolsketchAxisValues();
    if (!vals.length) return;
    pcx.value = vals.indexOf(prevX) >= 0 ? prevX : vals[0];
    pcy.value = vals.indexOf(prevY) >= 0 ? prevY : vals[Math.min(1, vals.length - 1)];
    bumpVolsketchYIfSameAxis();
  }

  function fillColorSelect(meta) {
    var opts = meta.color_options || [];
    var prev = colorSel.value;
    colorSel.innerHTML = "";
    opts.forEach(function(o) {
      var el = document.createElement("option");
      el.value = o.value;
      el.textContent = o.label;
      if (o.value === "state" && !meta.has_state_color) el.disabled = true;
      colorSel.appendChild(el);
    });
    var want = prev;
    if (want === "state" && !meta.has_state_color) want = "none";
    var ok = false;
    for (var i = 0; i < colorSel.options.length; i++) {
      var opt = colorSel.options[i];
      if (opt.value === want && !opt.disabled) { ok = true; break; }
    }
    colorSel.value = ok ? want : "none";
  }

  function loadMeta(cb) {
    fetch("/api/landscape_volpca/meta")
      .then(function(r) { return r.json(); })
      .then(function(j) {
        if (!j.ok) {
          setPlotStatus(j.error || "Meta failed", true);
          if (randomSelBtn) {
            randomSelBtn.disabled = true;
            randomSelBtn.textContent = "Choose volumes at random";
          }
          return;
        }
        META = j;
        fillAxisSelects();
        fillColorSelect(j);
        syncRandomSelButton();
        updateSelLabel();
        if (cb) cb();
      })
      .catch(function(e) {
        setPlotStatus(String(e), true);
        if (randomSelBtn) {
          randomSelBtn.disabled = true;
          randomSelBtn.textContent = "Choose volumes at random";
        }
      });
  }

  function handleVolSketchPlotlySelected(ev, fromLassoBox) {
    if (viewGif.landscapeAnimInFlight) {
      showAnimBusySelectionMsg();
      return;
    }
    if (!ev || !ev.points || !ev.points.length) return;
    if (!plotlySelectedFromLassoOrBox(ev, fromLassoBox)) return;
    var selPts = baseTracePointsFromSelectedEvent(ev);
    if (!selPts.length) return;
    selectedVols.clear();
    selPts.forEach(function(pt) {
      var v = volFromPoint(pt);
      if (!isNaN(v)) selectedVols.add(v);
    });
    if (selectedVols.size > maxSelectable()) {
      var arr = Array.from(selectedVols).sort(function(a,b){ return a-b; });
      selectedVols = new Set(arr.slice(0, maxSelectable()));
      setAnimateStatus("Selection capped at the number of sketch volumes.", false, true);
    } else {
      setAnimateStatus("", false, false);
    }
    assignVolMontageLabelsSorted();
    updateSelLabel();
    refreshSelectionHighlight();
    scheduleAutoGif("selection");
  }

  /* Plotly.react / restyle keep the gd.on listeners; only Plotly.purge drops them. Bind once,
     and again only after a purge, or every colour change stacks another set of handlers. */
  var plotEventsBound = false;

  /* Plotly sends ``plotly_selected`` a moment after a lasso is let go, once it has
     finished selecting: the selection is owed from the release until then (at most a
     second; not ``plotly_deselect``, which Plotly may send just before it). */
  var lassoReleaseOwed = null;
  var lassoReleaseWatched = false;

  function lassoReleaseArrived() {
    if (!lassoReleaseOwed) return;
    lassoReleaseOwed.cancel();
    lassoReleaseOwed = null;
  }

  function bindPlotEvents() {
    if (!lassoReleaseWatched) {
      lassoReleaseWatched = true;
      // (on the document: while dragging, Plotly covers the page with its drag layer)
      document.addEventListener("pointerup", function() {
        if (!volLassoBoxGestureActive || lassoReleaseOwed) return;
        lassoReleaseOwed = CryoPagePending.later(function() {
          lassoReleaseOwed = null;
        }, 1000, "lasso release");
      }, true);
    }
    if (plotEventsBound) return;
    plotEventsBound = true;
    gd.on("plotly_selecting", function() {
      volLassoBoxGestureActive = true;
      beginVolsketchLassoDimmingGesture();
      volsketchLassoDimArmed = true;
      if (volsketchLassoSelectTimer) {
        volsketchLassoSelectTimer.cancel();
        volsketchLassoSelectTimer = null;
      }
    });
    gd.on("plotly_deselect", function() {
      /* Do not clear ``volLassoBoxGestureActive`` here — Plotly often emits deselect
         immediately before ``plotly_selected`` on lasso/box release. */
    });
    gd.on("plotly_selected", function(ev) {
      lassoReleaseArrived();
      if (plotlySelectedSuppressed()) return;
      volsketchSelectingDimTok++;
      var fromLassoBox = volLassoBoxGestureActive;
      if (volsketchLassoDimArmed || fromLassoBox) {
        if (volsketchLassoSelectTimer) volsketchLassoSelectTimer.cancel();
        volsketchLassoSelectTimer = CryoPagePending.later(function() {
          volsketchLassoSelectTimer = null;
          volsketchLassoDimArmed = false;
          volsketchLassoDimPreviewDone = false;
          volLassoBoxGestureActive = false;
          handleVolSketchPlotlySelected(ev, true);
        }, VOLSKETCH_LASSO_DEBOUNCE_MS, "lasso selection");
        return;
      }
      volLassoBoxGestureActive = false;
      volsketchLassoDimArmed = false;
      volsketchLassoDimPreviewDone = false;
      handleVolSketchPlotlySelected(ev, fromLassoBox);
    });
    gd.on("plotly_click", function(ev) {
      var v = volFromClickEvent(ev);
      if (isNaN(v)) return;
      if (clickTimer === null) {
        suppressPlotlySelectedUntil = Date.now() + 1000;
      }
      if (clickTimer !== null && clickLastVol === v) {
        clearTimeout(clickTimer);
        clickTimer = null;
        clickLastVol = null;
        if (viewGif.landscapeAnimInFlight) {
          showAnimBusySelectionMsg();
          return;
        }
        beginClickToggleSelection();
        toggleVol(v);
        return;
      }
      clickLastVol = v;
      if (clickTimer) clearTimeout(clickTimer);
      clickTimer = setTimeout(function() {
        clickTimer = null;
        clickLastVol = null;
      }, 320);
    });
  }

  function reloadScatter(scatterOpts) {
    scatterOpts = scatterOpts || {};
    if (!META) return;
    var x = pcx.value;
    var y = pcy.value;
    var c = colorSel.value;
    var url = "/api/landscape_volpca/scatter?axis_x=" + encodeURIComponent(x)
      + "&axis_y=" + encodeURIComponent(y) + "&color=" + encodeURIComponent(c);
    setPlotStatus("Loading scatter…", false);
    fetch(url)
      .then(function(r) {
        if (!r.ok) return r.json().then(function(j) { throw new Error(j.error || r.status); });
        return r.json();
      })
      .then(function(fig) {
        var plotOpts = { responsive: true, displayModeBar: true, doubleClick: false };
        var afterColor = !!scatterOpts.afterColorChange;
        var hasPlot = !!(gd && gd.data && gd.data.length);
        var prevSelections = null;
        if (afterColor && gd && gd.layout && gd.layout.selections && gd.layout.selections.length) {
          try {
            prevSelections = JSON.parse(JSON.stringify(gd.layout.selections));
          } catch (err) {
            prevSelections = null;
          }
        }
        var plotPromise;
        function redrawFull() {
          volSelectionOverlayTraceAdded = false;
          if (afterColor && hasPlot && typeof Plotly.react === "function") {
            return Plotly.react(gd, fig.data, fig.layout, plotOpts);
          }
          Plotly.purge(gd);
          plotEventsBound = false;
          return Plotly.newPlot(gd, fig.data, fig.layout, plotOpts);
        }

        var usedFullRedraw = false;
        if (afterColor && hasPlot && fig.data && fig.data[0] && gd.data && gd.data[0]) {
          var g0 = gd.data[0];
          var d0 = fig.data[0];
          var nOld = plotlyTraceLength(g0, "x");
          var nNew = plotlyTraceLength(d0, "x");
          if (nOld === nNew && typeof Plotly.restyle === "function") {
            plotPromise = Plotly.restyle(
              gd,
              {
                // restyle takes one value per trace: an array of rows unwrapped
                // would give every point the first row.
                marker: [d0.marker],
                hovertemplate: [d0.hovertemplate],
                customdata: [d0.customdata],
              },
              [0]
            ).catch(function() {
              usedFullRedraw = true;
              return redrawFull();
            });
          } else {
            usedFullRedraw = true;
            plotPromise = redrawFull();
          }
        } else {
          usedFullRedraw = true;
          plotPromise = redrawFull();
        }
        return plotPromise
          .then(function() {
            if (usedFullRedraw && prevSelections && prevSelections.length) {
              return Plotly.relayout(gd, { selections: prevSelections }).catch(
                function() { /* older Plotly or incompatible selection payload */ }
              );
            }
          })
          .then(function() {
            setPlotStatus("", false);
            bindPlotEvents();
            rebuildVolIdPointIndexMap();
            refreshSelectionHighlight();
            Plotly.Plots.resize(gd);
            if (scatterOpts.afterColorChange && selectedVols.size > 0) {
              scheduleAutoGif("color");
            }
          });
      })
      .catch(function(e) { setPlotStatus(String(e), true); });
  }

  pcx.addEventListener("change", function() {
    if (!META) return;
    bumpVolsketchYIfSameAxis();
    reloadScatter();
  });
  pcy.addEventListener("change", function() {
    if (!META) return;
    if (pcx.value === pcy.value) {
      var vals = allVolsketchAxisValues();
      if (vals.length >= 2) {
        var iy = vals.indexOf(pcy.value);
        pcx.value = vals[(iy + 1) % vals.length];
      }
    }
    reloadScatter();
  });
  colorSel.addEventListener("change", function() {
    reloadScatter({ afterColorChange: true });
  });

  document.getElementById("volsketch-clear-sel").addEventListener("click", function() {
    selectedVols.clear();
    resetVolMontageLabels();
    volsketchLastDimIndicesKey = "";
    volsketchLassoDimArmed = false;
    volsketchLassoDimPreviewDone = false;
    volLassoBoxGestureActive = false;
    if (volsketchLassoSelectTimer) {
      volsketchLassoSelectTimer.cancel();
      volsketchLassoSelectTimer = null;
    }
    volsketchSelectingDimTok++;
    clearVolsketchGeometricSelection();
    updateSelLabel();
    refreshSelectionHighlight();
    setAnimateStatus("", false, false);
    scheduleAutoGif("selection");
  });

  document.querySelectorAll('input[name="volsketch-gif-mode"]').forEach(function(radio) {
    radio.addEventListener("change", function() {
      syncAnimOutputControls();
      scheduleAutoGif("gif_mode");
    });
  });
  gifFrames.addEventListener("change", function() {
    scheduleAutoGif("gif_frames");
  });
  document.querySelectorAll("[data-volsketch-view-axis]").forEach(function(btn) {
    btn.addEventListener("click", function() {
      var axis = String(btn.getAttribute("data-volsketch-view-axis") || "").toLowerCase();
      if (axis === "x" || axis === "y" || axis === "z") {
        applyViewRotation(axis);
      }
    });
  });
  if (viewMatrixInputEl) {
    viewMatrixInputEl.addEventListener("focus", function() {
      viewGif.viewMatrixFieldFocused = true;
    });
    viewMatrixInputEl.addEventListener("blur", function() {
      viewGif.viewMatrixFieldFocused = false;
      syncViewMatrixField();
    });
    viewMatrixInputEl.addEventListener("input", function() {
      viewGif.viewMatrixInputDirty = true;
    });
  }
  if (viewMatrixApplyBtn) {
    viewMatrixApplyBtn.addEventListener("click", applyViewMatrixFromField);
  }
  syncViewMatrixField();

  if (randomSelBtn) {
    randomSelBtn.addEventListener("click", function() {
      if (viewGif.landscapeAnimInFlight) {
        showAnimBusySelectionMsg();
        return;
      }
      var ids = allPlotVolIds();
      if (!ids.length) {
        setAnimateStatus("Wait for the scatter plot to finish loading.", false, true);
        return;
      }
      if (debounceGifTimer) {
        debounceGifTimer.cancel();
        debounceGifTimer = null;
      }
      gifReqGen++;
      viewGif.landscapeAnimInFlight = false;
      clearVolsketchPreviewGrid();
      viewGif.lastAnimToken = null;
      viewGif.lastBatchMode = null;
      setAnimateStatus("", false, false);
      syncSaveGifButton();
      function applyRandomPickAndHighlight() {
        var k = META && META.chimerax_cpus != null ? Number(META.chimerax_cpus) : 1;
        k = Math.max(1, Math.min(k, ids.length, maxSelectable()));
        selectedVols.clear();
        shufflePick(ids, k).forEach(function(v) { selectedVols.add(v); });
        assignVolMontageLabelsSorted();
        updateSelLabel();
        refreshSelectionHighlight();
        scheduleAutoGif("selection");
      }
      if (gd && typeof Plotly !== "undefined" && Plotly.relayout) {
        var rp = Plotly.relayout(gd, { selections: [] });
        var p = rp && typeof rp.then === "function" ? rp.catch(function() {}) : Promise.resolve();
        p.then(applyRandomPickAndHighlight);
      } else {
        applyRandomPickAndHighlight();
      }
    });
  }

  document.getElementById("volsketch-save-gif").addEventListener("click", function() {
    if (!viewGif.lastAnimToken) {
      setAnimateStatus("Select volumes and wait for previews to finish rendering.", false, true);
      return;
    }
    var custom = window.prompt(
      "Save folder (leave empty for default: this run’s landscape k-means directory):",
      ""
    );
    if (custom === null) return;
    setAnimateStatus("Saving…", true, false);
    var body = { token: viewGif.lastAnimToken };
    if (custom && custom.trim()) body.out_dir = custom.trim();
    postJson("/api/landscape_volpca/save_animations", body)
      .then(function(j) {
        setAnimateStatus("Saved: " + (j.paths || []).join(", "), false, false);
      })
      .catch(function(e) { setAnimateStatus(String(e), false, true); });
  });

  window.addEventListener("resize", function() {
    if (gd && gd.layout) Plotly.Plots.resize(gd);
  });

  loadMeta(reloadScatter);
  updateSelLabel();
  syncViewMatrixField();
  syncSaveGifButton();
})();
