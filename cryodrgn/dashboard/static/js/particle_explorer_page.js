/* Particle explorer page script. Values come from window.CRYO_EXPLORER_CFG. */
(function() {
  var pageCfg = window.CRYO_EXPLORER_CFG;


// Particle explorer inline script fragment (sidebar + scatter viewport).
  var cols = pageCfg.numericCols;
  var colorCols = pageCfg.colorCols;
  var covariateDisplayMap = pageCfg.covariateDisplayMap;
  var dx = pageCfg.defaultX;
  var dy = pageCfg.defaultY;
  var initialRows = pageCfg.initialRows;
  var totalParticles = pageCfg.totalParticles;
  var workdirForSaveHint = pageCfg.workdir;
  var showVolumeExplorer = pageCfg.showVolumeExplorer;
  var preloadCpus = pageCfg.preloadCpus;
  /** Match ``api_scatter`` when ``explorer_scatter=1`` (``--filter-max`` or 200k default). */
  var explorerScatterMaxPoints = pageCfg.explorerScatterMaxPoints;
  var explorerScatterCapFromEnv = pageCfg.explorerScatterCapFromEnv;
  /** ``min(len(plot_df), scatter cap)`` from the server — stable cache-size ceiling (matches HTML ``max``). */
  var explorerScatterPlottedN = pageCfg.scatterPlottedN;

  /** A fetch reply as ``{ ok, j }``: whether it succeeded, and its JSON body. */
  function jsonReply(r) {
    return r.json().then(function(j) { return { ok: r.ok, j: j }; });
  }
  /** While montage preload overlay is up: show this requested ``cache_size`` in the number field. */
  var preloadRequestedCacheTarget = null;
  /** Original selection-add count; frozen label on the button until that preload finishes. */
  var selectionCacheAdditionFreezeCount = null;
  var intFormatter = new Intl.NumberFormat("en-US", {maximumFractionDigits: 0});
  var PLOTLY = CryoPlotlyArrays;
  var customdataLength = PLOTLY.customdataLength;
  var plotlyArrayLength = PLOTLY.length;
  var isPlotlyArray = PLOTLY.isArray;
  var plotlyDataRowAsArray = PLOTLY.rowAsArray;

  function fmtInt(value) {
    var num = Number(value);
    if (!Number.isFinite(num)) return "0";
    return intFormatter.format(Math.round(num));
  }

  /** Thousands-formatted count for scatter region badges (e.g. ``4,678 pts``). */
  function fmtRegionPtsLabel(n) {
    return fmtInt(n) + " pts";
  }

  var preselectRowsForNextFetch = (initialRows && initialRows.length && initialRows.length <= 5000)
    ? initialRows.slice() : [];
  var saveSelectionRows = [];
  var selectionTooltipText = "";
  var activeSelectionMode = "";
  var imagesViewEnabled = false;
  var particleSelFs = document.getElementById("particle-sel-fieldset");
  var clearExplorerSelectionBtn = document.getElementById("clear-explorer-selection");
  var selCountRowEl = document.getElementById("sel-count-row");
  var selCountEl = document.getElementById("sel-count");
  var selCountFootnoteEl = document.getElementById("sel-count-footnote");
  var selPieEl = document.getElementById("sel-pie");
  var selPiePctEl = document.getElementById("sel-pie-pct");
  var imageCacheProgressEl = document.getElementById("image-cache-progress");
  var imageCacheProgressBarEl = document.getElementById("image-cache-progress-bar");
  var imageCacheProgressLabelEl = document.getElementById("image-cache-progress-label");
  var montageGridRegionEl = document.querySelector(".cryo-dash-montage-grid-region");
  var montagePreloadOverlayEl = document.getElementById("montage-preload-overlay");
  var montagePreloadOverlayLabel = document.getElementById("montage-preload-overlay-label");
  var btnExpandCache = document.getElementById("btn-expand-cache");
  var btnViewImages = document.getElementById("btn-view-images");
  var btnVolumeGenerate = document.getElementById("btn-volume-generate");
  var btnVolumeAnimate = document.getElementById("btn-volume-animate");
  var volumeStatusEl = document.getElementById("volume-status");
  var volumeStatusProgressEl = document.getElementById("volume-status-progress");
  var gridSizeSelect = document.getElementById("grid-size");
  var cachePanelToggle = document.getElementById("cache-panel-toggle");
  var cachePanelBody = document.getElementById("cryo-explorer-cache-panel-body");
  var colorSelectionPanelToggle = document.getElementById("color-selection-panel-toggle");
  var colorSelectionPanelBody = document.getElementById("color-selection-panel-body");
  var colorSelectionInactiveNote = document.getElementById("color-selection-inactive-note");
  var volumesPanelToggle = document.getElementById("volumes-panel-toggle");
  var volumesPanelBody = document.getElementById("volumes-panel-body");
  var volumesInactiveNote = document.getElementById("volumes-inactive-note");
  var colorSelectionPanelShell = document.getElementById("color-selection-panel-shell");
  var volumesPanelShell = document.getElementById("volumes-panel-shell");
  var imageGridPanelShell = document.getElementById("image-grid-panel-shell");
  var imageGridMenuToggle = document.getElementById("image-grid-menu-toggle");
  var imageGridToolbarControls = document.getElementById("image-grid-toolbar-controls");
  var imageGridInvertCheck = document.getElementById("image-grid-invert-check");
  var btnMontageResampleCache = document.getElementById("btn-montage-resample-cache");
  var montageResampleFitTimer = null;
  var imageGridMenuBody = document.getElementById("image-grid-menu-body");
  var imageGridInactiveNote = document.getElementById("image-grid-inactive-note");
  var scatterControlsCard = document.getElementById("scatter-controls-card");
  var scatterControlsSide = scatterControlsCard.closest(".cryo-dash-side");
  var scatterPlotStack = document.getElementById("scatter-plot-stack");
  var boxSelectTooltipEl = document.getElementById("box-select-tooltip");
  var montageActionsEl = document.getElementById("montage-actions");
  var montageAsideEl = document.querySelector(".cryo-dash-page--particle-explorer .cryo-dash-montage");
  var montageMenuScrollEl = montageAsideEl
    ? montageAsideEl.querySelector(".cryo-explorer-menu-scroll")
    : null;
  var montageMenuScrollPreserveTop = null;
  var montageMenuScrollRestorePending = false;

  var montageDisplayMode = "images";
  var volumeStaticDataUrls = null;
  var volumeStaticKey = null;
  var volumeGifDataUrls = null;
  var volumeGifsKey = null;
  var EXPLORER_CHIMERAX_CPUS = 16;
  /** Must match ``EXPLORER_GIF_DURATION_S`` in ``chimerax_animation.py`` (seconds). */
  var EXPLORER_GIF_LOOP_MS = 4000;
  var volumeGifLeaderStartMs = null;
  var volumeGifSyncTimerIds = [];
  var lastMontageRows = [];
  var volumeCacheId = null;
  var volumeAnimateGeneration = 0;
  var colorSelectionPanelWasActivated = false;

  function explorerPanelIsOpen(toggleEl) {
    return !!(toggleEl && toggleEl.getAttribute("aria-expanded") === "true");
  }

  function syncExplorerPanelInactiveNote(inactiveNoteEl, activated) {
    if (!inactiveNoteEl) return;
    inactiveNoteEl.hidden = !!activated;
  }

  function syncExplorerPanelShellInactive(shellEl, activated) {
    if (!shellEl) return;
    shellEl.classList.toggle("cryo-explorer-panel-shell--inactive", !activated);
  }

  function syncExplorerPanelToggleInactive(toggleEl, shellEl, activated) {
    if (!toggleEl) return;
    if (shellEl) syncExplorerPanelShellInactive(shellEl, activated);
    toggleEl.setAttribute("aria-disabled", activated ? "false" : "true");
  }

  function colorSelectionPanelActivated() {
    return !!(sc.value && sc.value !== "none");
  }

  function imageGridPanelActivated() {
    return !!(preloaded || imagesViewEnabled);
  }

  function volumesPanelActivated() {
    return imageGridPanelActivated() && !!(lastMontageRows && lastMontageRows.length);
  }

  function syncExplorerMontagePanelReadiness() {
    var colorAct = colorSelectionPanelActivated();
    syncExplorerPanelToggleInactive(
      colorSelectionPanelToggle,
      colorSelectionPanelShell,
      colorAct
    );
    syncExplorerPanelInactiveNote(colorSelectionInactiveNote, colorAct);
    if (!colorAct && explorerPanelIsOpen(colorSelectionPanelToggle)) {
      setExplorerPanelOpen(colorSelectionPanelToggle, colorSelectionPanelBody, false);
    } else if (
      colorAct
      && !colorSelectionPanelWasActivated
    ) {
      setExplorerPanelOpen(colorSelectionPanelToggle, colorSelectionPanelBody, true);
      syncParticleExplorerRowExpandForColorHist();
    }
    colorSelectionPanelWasActivated = colorAct;

    var gridAct = imageGridPanelActivated();
    syncExplorerPanelToggleInactive(imageGridMenuToggle, imageGridPanelShell, gridAct);
    syncExplorerPanelInactiveNote(imageGridInactiveNote, gridAct);
    if (!gridAct && imageGridMenuIsOpen()) {
      setImageGridMenuOpen(false);
    }

    if (volumesPanelToggle && volumesPanelBody) {
      var volAct = volumesPanelActivated();
      syncExplorerPanelToggleInactive(volumesPanelToggle, volumesPanelShell, volAct);
      syncExplorerPanelInactiveNote(volumesInactiveNote, volAct);
      if (!volAct && explorerPanelIsOpen(volumesPanelToggle)) {
        setExplorerPanelOpen(volumesPanelToggle, volumesPanelBody, false);
      }
    }
  }

  function setExplorerPanelOpen(toggleEl, bodyEl, open) {
    if (!toggleEl || !bodyEl) return;
    var isOpen = !!open;
    toggleEl.setAttribute("aria-expanded", isOpen ? "true" : "false");
    bodyEl.hidden = !isOpen;
  }

  function ensureLoadImagesPanelOpen() {
    if (!explorerPanelIsOpen(cachePanelToggle)) {
      setExplorerPanelOpen(cachePanelToggle, cachePanelBody, true);
    }
  }

  function wireExplorerPanelToggle(toggleEl, bodyEl, isReadyFn, defaultOpen, onChange) {
    if (!toggleEl || !bodyEl) return;
    setExplorerPanelOpen(toggleEl, bodyEl, !!defaultOpen);
    toggleEl.addEventListener("click", function() {
      if (isReadyFn && !isReadyFn()) return;
      var next = !explorerPanelIsOpen(toggleEl);
      setExplorerPanelOpen(toggleEl, bodyEl, next);
      if (onChange) onChange(next);
    });
  }

  function imageGridMenuIsOpen() {
    return !!(imageGridMenuToggle.getAttribute("aria-expanded") === "true");
  }

  function syncMontagePanelGridSplit() {
    if (!montageAsideEl) return;
    montageAsideEl.classList.toggle(
      "cryo-dash-montage--image-grid-expanded",
      imageGridMenuIsOpen()
    );
  }

  function setImageGridMenuOpen(open) {
    var isOpen = !!open;
    if (isOpen) ensureLoadImagesPanelOpen();
    imageGridMenuToggle.setAttribute("aria-expanded", isOpen ? "true" : "false");
    imageGridToolbarControls.hidden = !isOpen;
    imageGridMenuBody.hidden = !isOpen;
    syncMontagePanelGridSplit();
    if (!isOpen) {
      updateMontage([]);
    } else if (imagesViewEnabled && preloaded && preloaded.traceMap) {
      showRandomPreloaded();
    }
    syncHighlightTraceAnnotations();
    if (isOpen) {
      requestAnimationFrame(function() {
        requestAnimationFrame(function() {
          syncMontageResampleFromCacheButton();
          scheduleFitMontageResampleCacheButton();
          scheduleSyncMontageGridRegionLayout();
        });
      });
    } else {
      scheduleSyncMontageGridRegionLayout();
    }
  }

  function syncImageGridInactiveNote() {
    syncExplorerMontagePanelReadiness();
  }

  function montageResampleFromCachePool() {
    if (!preloaded || !preloaded.traceMap || !preloaded.traceMap.length) return null;
    return preloaded.traceMap;
  }

  var RESAMPLE_CACHE_BTN_LINE_HEIGHT = 1;
  var RESAMPLE_CACHE_BTN_MAX_LINES = 2;
  var RESAMPLE_CACHE_BTN_TOOLBAR_WIDTH_FRAC = 0.23 * 1.16;
  var resampleCacheMeasureCanvas = null;

  function resampleCacheToolbarButtonWidthPx() {
    var tw = imageGridToolbarControls.clientWidth;
    if (tw < 8) return 0;
    return Math.max(1, Math.floor(tw * RESAMPLE_CACHE_BTN_TOOLBAR_WIDTH_FRAC));
  }

  function resampleCacheLabelLineEls(labelEl) {
    if (!labelEl) return [];
    var lines = labelEl.querySelectorAll(".cryo-image-grid-resample-btn__line");
    if (lines.length) return Array.prototype.slice.call(lines);
    return [labelEl];
  }

  function resampleCacheBtnFontSpec(btnEl) {
    var btnStyle = window.getComputedStyle(btnEl);
    var fontSize = parseFloat(btnStyle.fontSize) || 12;
    var fontWeight = btnStyle.fontWeight || "600";
    var fontFamily = btnStyle.fontFamily || "sans-serif";
    return { fontSize: fontSize, fontWeight: fontWeight, fontFamily: fontFamily };
  }

  function measureResampleCacheTextWidth(text, fontPx, fontWeight, fontFamily) {
    if (!text) return 0;
    if (!resampleCacheMeasureCanvas) {
      resampleCacheMeasureCanvas = document.createElement("canvas");
    }
    var ctx = resampleCacheMeasureCanvas.getContext("2d");
    if (!ctx) return text.length * fontPx * 0.55;
    ctx.font = fontWeight + " " + fontPx + "px " + fontFamily;
    return ctx.measureText(text).width;
  }

  function applyResampleCacheLabelFontPx(labelEl, lineEls, fontPx) {
    var px = Math.max(4, Math.round(fontPx)) + "px";
    var lh = String(RESAMPLE_CACHE_BTN_LINE_HEIGHT);
    labelEl.style.fontSize = px;
    labelEl.style.lineHeight = lh;
    labelEl.style.maxHeight = "";
    for (var i = 0; i < lineEls.length; i++) {
      lineEls[i].style.fontSize = px;
      lineEls[i].style.lineHeight = lh;
    }
  }

  function resampleCacheLabelFits(btnEl, labelEl, lineEls, fontPx, maxW, maxH, fontWeight, fontFamily) {
    applyResampleCacheLabelFontPx(labelEl, lineEls, fontPx);
    var textW = 0;
    for (var i = 0; i < lineEls.length; i++) {
      var lineText = (lineEls[i].textContent || "").trim();
      textW = Math.max(textW, measureResampleCacheTextWidth(lineText, fontPx, fontWeight, fontFamily));
    }
    var lineCount = Math.max(1, lineEls.length);
    var textH = fontPx * RESAMPLE_CACHE_BTN_LINE_HEIGHT * lineCount;
    if (textW > maxW + 0.1) return false;
    if (textH > maxH + 0.1) return false;
    return true;
  }

  function fitMontageResampleCacheButtonFont() {
    if (imageGridToolbarControls.hidden) return;
    var label = btnMontageResampleCache.querySelector(".cryo-image-grid-resample-btn__label");
    if (!label) return;
    var lineEls = resampleCacheLabelLineEls(label);
    var btnW = resampleCacheToolbarButtonWidthPx();
    if (btnW >= 8) {
      btnMontageResampleCache.style.flex = "0 0 auto";
      btnMontageResampleCache.style.width = btnW + "px";
      btnMontageResampleCache.style.maxWidth = btnW + "px";
    } else {
      btnMontageResampleCache.style.flex = "";
      btnMontageResampleCache.style.maxWidth = "";
      btnMontageResampleCache.style.width = "";
    }
    label.style.fontSize = "";
    label.style.maxHeight = "";
    label.style.lineHeight = "";
    btnMontageResampleCache.style.height = "";
    for (var li = 0; li < lineEls.length; li++) {
      lineEls[li].style.fontSize = "";
      lineEls[li].style.lineHeight = "";
    }
    void btnMontageResampleCache.offsetWidth;
    var btnStyle = window.getComputedStyle(btnMontageResampleCache);
    var bw = btnMontageResampleCache.clientWidth;
    if (bw < 10) return;
    var padX = (parseFloat(btnStyle.paddingLeft) || 0) + (parseFloat(btnStyle.paddingRight) || 0);
    var padY = (parseFloat(btnStyle.paddingTop) || 0) + (parseFloat(btnStyle.paddingBottom) || 0);
    var maxHCap = parseFloat(btnStyle.maxHeight);
    if (!(maxHCap > 0)) {
      maxHCap = 26.4 * 1.16;
    }
    var maxW = Math.max(1, bw - padX);
    var maxH = Math.max(1, maxHCap - padY);
    var fontSpec = resampleCacheBtnFontSpec(btnMontageResampleCache);
    var hi = Math.min(
      72,
      Math.max(4, Math.floor(maxH / (RESAMPLE_CACHE_BTN_LINE_HEIGHT * RESAMPLE_CACHE_BTN_MAX_LINES)))
    );
    var lo = 4;
    var best = lo;
    while (lo <= hi) {
      var mid = Math.floor((lo + hi) / 2);
      if (resampleCacheLabelFits(
        btnMontageResampleCache,
        label,
        lineEls,
        mid,
        maxW,
        maxH,
        fontSpec.fontWeight,
        fontSpec.fontFamily
      )) {
        best = mid;
        lo = mid + 1;
      } else {
        hi = mid - 1;
      }
    }
    while (best > 4 && !resampleCacheLabelFits(
      btnMontageResampleCache,
      label,
      lineEls,
      best,
      maxW,
      maxH,
      fontSpec.fontWeight,
      fontSpec.fontFamily
    )) {
      best -= 1;
    }
    applyResampleCacheLabelFontPx(label, lineEls, best);
    var lineCount = Math.max(1, lineEls.length);
    var contentH = best * RESAMPLE_CACHE_BTN_LINE_HEIGHT * lineCount;
    var fitH = Math.ceil(contentH + padY);
    if (fitH > Math.ceil(maxHCap)) {
      fitH = Math.ceil(maxHCap);
    }
    if (fitH < 1) {
      fitH = 1;
    }
    btnMontageResampleCache.style.height = fitH + "px";
    void btnMontageResampleCache.offsetWidth;
  }

  function applyMontageResampleCacheButtonLabel(n) {
    var nStr = fmtInt(Math.max(1, Math.floor(Number(n) || 1)));
    var label = btnMontageResampleCache.querySelector(".cryo-image-grid-resample-btn__label");
    if (label) {
      var lineEls = resampleCacheLabelLineEls(label);
      if (lineEls.length >= 2) {
        lineEls[0].textContent = "Randomly reselect";
        lineEls[1].textContent = nStr + " grid images";
        lineEls[1].hidden = false;
      } else if (lineEls[0]) {
        lineEls[0].textContent = "Randomly reselect " + nStr + " grid images";
      }
    }
    btnMontageResampleCache.setAttribute(
      "aria-label",
      "Randomly reselect " + nStr + " grid images"
    );
  }

  function syncMontageResampleFromCacheButton() {
    applyMontageResampleCacheButtonLabel(gridSize * gridSize);
    var pool = montageResampleFromCachePool();
    var poolOk = !!(pool && pool.length);
    btnMontageResampleCache.disabled = !!gridSizeSelect.disabled || !poolOk;
    scheduleFitMontageResampleCacheButton();
  }

  function scheduleFitMontageResampleCacheButton() {
    if (montageResampleFitTimer) clearTimeout(montageResampleFitTimer);
    montageResampleFitTimer = setTimeout(function() {
      montageResampleFitTimer = null;
      requestAnimationFrame(function() {
        requestAnimationFrame(fitMontageResampleCacheButtonFont);
      });
    }, 50);
  }

  function montageRowsOrderKey() {
    return lastMontageRows.length ? lastMontageRows.join(",") : "";
  }

  function montagePreloadOverlayIsShown() {
    return !!montagePreloadOverlayEl.classList.contains("cryo-plot-rendering-overlay--show");
  }

  function setMontagePreloadOverlay(on, label) {
    if (label) {
      montagePreloadOverlayLabel.textContent = label;
    }
    montagePreloadOverlayEl.classList.toggle("cryo-plot-rendering-overlay--show", !!on);
    montagePreloadOverlayEl.setAttribute("aria-hidden", on ? "false" : "true");
    if (!on) preloadRequestedCacheTarget = null;
  }

  function setVolumeStatus(msg, showProgress) {
    if (volumeStatusEl) volumeStatusEl.textContent = msg || "";
    if (volumeStatusProgressEl) volumeStatusProgressEl.hidden = !showProgress;
  }

  function invalidateVolumeArtifacts() {
    if (!showVolumeExplorer) return;
    volumeStaticDataUrls = null;
    volumeStaticKey = null;
    volumeGifDataUrls = null;
    volumeGifsKey = null;
    volumeGifLeaderStartMs = null;
    clearVolumeGifSyncTimers();
    volumeCacheId = null;
    volumeAnimateGeneration++;
    montageDisplayMode = "images";
    setVolumeStatus("", false);
    syncVolumeExploreButtons();
  }

  function syncVolumeExploreButtons() {
    if (!showVolumeExplorer) return;
    var hasGrid = lastMontageRows && lastMontageRows.length > 0;
    var key = montageRowsOrderKey();
    var hasStatic = volumeStaticDataUrls && volumeStaticKey === key && volumeStaticDataUrls.length;
    var hasCache = !!(volumeCacheId && volumeStaticKey === key);
    if (btnVolumeGenerate) {
      btnVolumeGenerate.disabled = !plotHasScatterData();
    }
    if (btnVolumeAnimate) {
      btnVolumeAnimate.disabled = !hasGrid || !hasStatic || !hasCache;
      btnVolumeAnimate.title = btnVolumeAnimate.disabled
        ? "Generate volumes for the current image grid before animating."
        : "";
    }
  }

  function showImagesInMontageFromCache() {
    if (!preloaded || !lastMontageRows.length) return;
    montageDisplayMode = "images";
    for (var i = 0; i < montageCells.length; i++) {
      if (i < lastMontageRows.length) {
        var r = lastMontageRows[i];
        var src = preloaded.rowToSrc.get(r);
        montageCells[i].row = r;
        montageCells[i].lowestDoseSrc = src || "";
        if (src) montageCells[i].img.src = src;
        applyCellTiltImage(i);
      }
    }
    syncVolumeExploreButtons();
  }

  function clearVolumeGifSyncTimers() {
    for (var ti = 0; ti < volumeGifSyncTimerIds.length; ti++) {
      clearTimeout(volumeGifSyncTimerIds[ti]);
    }
    volumeGifSyncTimerIds = [];
  }

  function preloadMontageGifUrl(url) {
    return new Promise(function(resolve, reject) {
      if (!url) {
        resolve();
        return;
      }
      var img = new Image();
      img.onload = function() { resolve(); };
      img.onerror = function() { reject(new Error("GIF preload failed")); };
      img.src = url;
    });
  }

  function msUntilNextGifLoopPhase(leaderStartMs) {
    var elapsed = (Date.now() - leaderStartMs) % EXPLORER_GIF_LOOP_MS;
    return elapsed === 0 ? 0 : EXPLORER_GIF_LOOP_MS - elapsed;
  }

  /** Cell 0: show GIF immediately and record loop phase for followers. */
  function startMontageGifLeader(cellIndex, url, generation) {
    return preloadMontageGifUrl(url).then(function() {
      if (generation != null && generation !== volumeAnimateGeneration) return;
      return new Promise(function(resolve) {
        requestAnimationFrame(function() {
          if (generation != null && generation !== volumeAnimateGeneration) {
            resolve();
            return;
          }
          if (cellIndex < montageCells.length) montageCells[cellIndex].img.src = url;
          volumeGifLeaderStartMs = Date.now();
          montageDisplayMode = "volumes";
          syncVolumeExploreButtons();
          resolve();
        });
      });
    });
  }

  /** Later cells: wait until the leader's next frame-0 tick, then assign ``src``. */
  function showMontageCellGifSynced(cellIndex, url, leaderStartMs, generation) {
    return preloadMontageGifUrl(url).then(function() {
      if (generation != null && generation !== volumeAnimateGeneration) return;
      var delay = msUntilNextGifLoopPhase(leaderStartMs);
      return new Promise(function(resolve) {
        var tid = setTimeout(function() {
          requestAnimationFrame(function() {
            if (generation != null && generation !== volumeAnimateGeneration) {
              resolve();
              return;
            }
            if (cellIndex < montageCells.length) montageCells[cellIndex].img.src = url;
            montageDisplayMode = "volumes";
            syncVolumeExploreButtons();
            resolve();
          });
        }, delay);
        volumeGifSyncTimerIds.push(tid);
      });
    });
  }

  function showAllCachedVolumeGifsPhaseSynced(urls, generation) {
    var n = Math.min(
      montageCells.length,
      lastMontageRows.length,
      urls ? urls.length : 0
    );
    if (!n || !urls[0]) return Promise.resolve();
    return startMontageGifLeader(0, urls[0], generation).then(function() {
      if (generation != null && generation !== volumeAnimateGeneration) return;
      var leader = volumeGifLeaderStartMs;
      if (leader == null) return;
      var jobs = [];
      for (var ci = 1; ci < n; ci++) {
        if (urls[ci]) jobs.push(showMontageCellGifSynced(ci, urls[ci], leader, generation));
      }
      return Promise.all(jobs);
    });
  }

  function showVolumesInMontage() {
    if (!lastMontageRows.length) return;
    var key = montageRowsOrderKey();
    if (!(volumeStaticDataUrls && volumeStaticKey === key && volumeStaticDataUrls.length)) return;
    montageDisplayMode = "volumes";
    syncTiltPickClass();
    for (var hideTilt = 0; hideTilt < montageCells.length; hideTilt++) {
      if (montageCells[hideTilt].nav) montageCells[hideTilt].nav.hidden = true;
    }
    if (volumeGifDataUrls && volumeGifsKey === key) {
      showAllCachedVolumeGifsPhaseSynced(volumeGifDataUrls).catch(function() {
        setVolumeStatus("Could not load volume GIFs.", false);
        syncVolumeExploreButtons();
      });
      return;
    }
    var n = Math.min(montageCells.length, lastMontageRows.length, volumeStaticDataUrls.length);
    for (var i = 0; i < montageCells.length; i++) {
      if (i < n) {
        var g = volumeGifDataUrls && volumeGifDataUrls[i];
        var s = volumeStaticDataUrls[i];
        montageCells[i].img.src = g || s || "";
      } else {
        montageCells[i].img.src = "";
      }
    }
    syncVolumeExploreButtons();
  }

  function updateParticleSelFieldset() {
    var n = saveSelectionRows.length;
    var nFmt = fmtInt(n);
    var totalFmt = fmtInt(totalParticles);
    var plotCap = scatterSubsetRowCount();
    var plotCapFmt = fmtInt(plotCap);
    var curtailed = totalParticles > plotCap;
    selCountEl.textContent = "Selected: " + nFmt + "/" + totalFmt + " particles";
    if (curtailed) {
      var foot = explorerScatterCapFromEnv
        ? "Scatter only shows " + plotCapFmt + " particles due to `--filter-max`."
        : "Scatter only shows " + plotCapFmt + " particles (default cap).";
      selCountFootnoteEl.textContent = foot;
      selCountFootnoteEl.hidden = false;
    } else {
      selCountFootnoteEl.textContent = "";
      selCountFootnoteEl.hidden = true;
    }
    var frac = 0;
    var pctStr = "0.0%";
    if (totalParticles > 0) {
      frac = Math.min(1, Math.max(0, n / totalParticles));
      pctStr = (100 * frac).toFixed(1) + "%";
    }
    selPiePctEl.textContent = pctStr;
    applySelectionPieVisual(frac, pctStr);
    var scatterHint = "";
    if (curtailed) {
      scatterHint = "Lasso and box apply only to plotted points.";
    }
    if (selectionTooltipText && scatterHint) {
      selCountRowEl.title = selectionTooltipText + " — " + scatterHint;
    } else {
      selCountRowEl.title = selectionTooltipText || scatterHint;
    }
    var aria = "Selected " + nFmt + " of " + totalFmt + " particles, " + pctStr;
    if (curtailed) {
      aria += "; scatter " + plotCapFmt + " of " + totalFmt;
    }
    selCountRowEl.setAttribute("aria-label", aria);
    particleSelFs.disabled = (n === 0);
    var nRegClear = 0;
    try {
      if (typeof committedScatterRegions !== "undefined" && committedScatterRegions
          && committedScatterRegions.length) {
        nRegClear = committedScatterRegions.length;
      }
    } catch (eReg) { /* ignore */ }
    var hasLegendFilter = colorThresholdLevel != null || colorThresholdRange != null;
    var canClear = n > 0 || nRegClear > 0 || hasLegendFilter;
    clearExplorerSelectionBtn.disabled = !canClear;
    clearExplorerSelectionBtn.title = canClear
      ? "Clear plot selection, geometric regions, and colour-threshold filters."
      : "No selection or region filters to clear.";
    syncCacheSelectionUncachedButton();
    syncLeadSelectionModeHighlight();
  }

  function countUncachedSelectionRows() {
    if (!saveSelectionRows || !saveSelectionRows.length) return 0;
    var n = 0;
    for (var i = 0; i < saveSelectionRows.length; i++) {
      var r = saveSelectionRows[i];
      if (!preloaded || !preloaded.rows || !preloaded.rows.has(r)) n++;
    }
    return n;
  }

  function syncCacheSelectionUncachedButton() {
    if (selectionCacheAdditionFreezeCount != null && !montagePreloadOverlayIsShown()) {
      selectionCacheAdditionFreezeCount = null;
      btnCacheSelectionUncached.classList.remove("cryo-explorer-cache-selection-btn--busy");
    }
    var busy = montagePreloadOverlayIsShown();
    var nUnc = countUncachedSelectionRows();
    if (selectionCacheAdditionFreezeCount != null && busy) {
      var nf = fmtInt(selectionCacheAdditionFreezeCount);
      var addingText = "Adding " + nf + " selection images to the cache";
      var addingHtml = "Adding " + nf + "<br/>selection images to the cache";
      btnCacheSelectionUncached.disabled = true;
      btnCacheSelectionUncached.innerHTML = addingHtml;
      btnCacheSelectionUncached.setAttribute("aria-label", addingText);
      btnCacheSelectionUncached.title = "Loading thumbnails for " + nf + " selected particle"
        + (selectionCacheAdditionFreezeCount === 1 ? "" : "s") + "…";
      btnCacheSelectionUncached.classList.add("cryo-explorer-cache-selection-btn--busy");
      return;
    }
    btnCacheSelectionUncached.classList.remove("cryo-explorer-cache-selection-btn--busy");
    var can = !!(
      saveSelectionRows
      && saveSelectionRows.length
      && nUnc > 0
      && totalParticles
      && plotHasScatterData()
      && !busy
    );
    btnCacheSelectionUncached.disabled = !can;
    var addText = "Add " + fmtInt(nUnc) + " selection images to cache";
    btnCacheSelectionUncached.innerHTML = "Add " + fmtInt(nUnc) + "<br/>selection images to cache";
    btnCacheSelectionUncached.setAttribute("aria-label", addText);
    btnCacheSelectionUncached.title = !saveSelectionRows || !saveSelectionRows.length
      ? "Select particles on the plot or via color controls first."
      : nUnc === 0
        ? "All selected particles are already in the image cache."
        : "Fetch thumbnails for " + fmtInt(nUnc) + " selected particle"
          + (nUnc === 1 ? "" : "s") + " not yet cached.";
  }

  function loadUncachedSelectionIntoCache() {
    if (!saveSelectionRows || !saveSelectionRows.length) return;
    var uncached = [];
    for (var i = 0; i < saveSelectionRows.length; i++) {
      var r = saveSelectionRows[i];
      if (!preloaded || !preloaded.rows || !preloaded.rows.has(r)) uncached.push(r);
    }
    if (!uncached.length) return;
    var have = preloaded ? cachedImageCount() : 0;
    var target = have + uncached.length;
    var overlayLabel = "Caching " + fmtInt(uncached.length) + " selected image"
      + (uncached.length === 1 ? "" : "s") + "…";
    preloadImagesInChunksToTarget({
      finalTarget: target,
      overlayLabel: overlayLabel,
      enableImages: true,
      restrictToScatterPlot: true,
      selectedRows: uncached,
      selectionAdditionTotal: uncached.length
    }).catch(function(e) {
      console.error("cache selection failed", e);
    });
  }

  /** A–Z omitting I, O, U (easier to read vs 1/0 and avoids ambiguous glyphs). */
  var SAFE_LETTERS = (function() {
    var out = [];
    for (var c = 65; c <= 90; c++) {
      if (c !== 73 && c !== 79 && c !== 85) out.push(String.fromCharCode(c));
    }
    return out;
  })();

  /**
   * Generate labels for the current grid.
   * ≤26 images: first labels are single safe letters; any past 23 use pairs (AA, AB, …).
   * >26 images: row letter from safe alphabet × column number (e.g. A1…An, B1…Bn).
   */
  function makeLabels(gridSz) {
    var k = gridSz * gridSz;
    function labelAt(idx) {
      if (idx < SAFE_LETTERS.length) return SAFE_LETTERS[idx];
      var j = idx - SAFE_LETTERS.length;
      return SAFE_LETTERS[Math.floor(j / SAFE_LETTERS.length)]
        + SAFE_LETTERS[j % SAFE_LETTERS.length];
    }
    if (k <= 26) {
      var out = [];
      for (var i = 0; i < k; i++) out.push(labelAt(i));
      return out;
    }
    var out2 = [];
    for (var row = 0; row < gridSz; row++) {
      var letter = SAFE_LETTERS[row];
      for (var col = 0; col < gridSz; col++) {
        out2.push(letter + (col + 1));
      }
    }
    return out2;
  }

  function selectedScatterPalette() {
    var r = document.querySelector("input[name=\"scatter_palette\"]:checked");
    var v = r && r.value ? String(r.value) : "Viridis";
    return CryoColorCovariateLegend.hasPalette(v) ? v : "Viridis";
  }
  function covariateScaleCSS(t) {
    return CryoColorCovariateLegend.paletteScaleCSS(selectedScatterPalette(), t);
  }
  var ACCENT = "#c4703a";

  var gridSize = 3;
  var neighborK = gridSize * gridSize;
  var labels = makeLabels(gridSize);
  /** Top annotation band height as a fraction of square thumbnail width (see particle_explorer.css 19cqw). */
  var MONTAGE_META_TOP_FRAC = 0.19;
  /** Grid letter label height as a fraction of the meta band (see .cryo-montage-label height). */
  var MONTAGE_LABEL_META_HEIGHT_FRAC = 0.7885; /* 95% × 0.83 — 17% shorter than prior target */
  /** Approx cap-height / font-size for Georgia on grid letters. */
  var MONTAGE_GEORGIA_CAP_HEIGHT_EM = 0.715;
  /** Vertical padding on light montage cells (1px top + bottom). */
  var MONTAGE_CELL_PAD_Y = 2;
  /** Gap between meta band and thumbnail in the fitted grid. */
  var MONTAGE_META_IMG_GAP = 1;

  /* ---------- montage grid DOM ---------- */
  var gridEl = document.getElementById("montage-grid");
  var montageImageInvert = false;

  function applyMontageImageInvert() {
    gridEl.classList.toggle("cryo-montage-grid--invert-particles", montageImageInvert);
  }
  var montageCells = [];  /* [{img, idx, covar, cell}] */
  var tiltPickEnabled = false;
  var tiltChoiceByRow = {};
  var tiltCountByRow = {};
  var tiltJpegCache = {};

  function syncTiltPickClass() {
    gridEl.classList.toggle(
      "cryo-montage-grid--tilt-pick",
      !!(pageCfg.hasTiltMontage && tiltPickEnabled && montageDisplayMode === "images")
    );
  }

  function tiltOffsetForRow(row) {
    if (!pageCfg.hasTiltMontage || !tiltPickEnabled) return 0;
    var n = Number(tiltChoiceByRow[row]);
    return Number.isFinite(n) && n > 0 ? n : 0;
  }

  function setTiltNav(cell, offset, nTilts) {
    if (!cell || !cell.nav) return;
    var picking = !!(
      pageCfg.hasTiltMontage &&
      tiltPickEnabled &&
      montageDisplayMode === "images" &&
      cell.row != null
    );
    cell.nav.hidden = !picking;
    if (!picking) return;
    var n = nTilts || tiltCountByRow[cell.row] || 0;
    cell.tiltPrev.disabled = offset <= 0;
    cell.tiltNext.disabled = !(n > 0 && offset < n - 1);
    cell.tiltLabel.textContent = offset <= 0
      ? "Lowest dose"
      : ("Tilt " + (offset + 1) + " of " + n);
  }

  function fetchCellTilt(i, row, offset) {
    var cell = montageCells[i];
    if (!cell || !pageCfg.urls || !pageCfg.urls.apiParticleTiltImage) return;
    var gen = (cell.tiltGen || 0) + 1;
    cell.tiltGen = gen;
    var url = pageCfg.urls.apiParticleTiltImage
      + "?row=" + encodeURIComponent(row)
      + "&tilt=" + encodeURIComponent(offset);
    fetch(url).then(function(r) {
      return r.json().then(function(data) {
        return {ok: r.ok, data: data};
      });
    }).then(function(res) {
      if (!cell || cell.tiltGen !== gen || cell.row !== row) return;
      if (!res.ok || !res.data || !res.data.image) return;
      tiltCountByRow[row] = res.data.n_tilts;
      var src = "data:image/jpeg;base64," + res.data.image;
      tiltJpegCache[row + ":" + res.data.tilt] = src;
      if (tiltOffsetForRow(row) !== res.data.tilt) return;
      if (montageDisplayMode !== "images") return;
      cell.img.src = res.data.tilt === 0 && cell.lowestDoseSrc ? cell.lowestDoseSrc : src;
      setTiltNav(cell, res.data.tilt, res.data.n_tilts);
    }).catch(function() {});
  }

  function applyCellTiltImage(i) {
    var cell = montageCells[i];
    if (!cell) return;
    syncTiltPickClass();
    var row = cell.row;
    var offset = row == null ? 0 : tiltOffsetForRow(row);
    if (offset === 0) {
      if (montageDisplayMode === "images" && cell.lowestDoseSrc) {
        cell.img.src = cell.lowestDoseSrc;
      }
      setTiltNav(cell, 0, row == null ? 0 : tiltCountByRow[row]);
      if (
        pageCfg.hasTiltMontage && tiltPickEnabled &&
        montageDisplayMode === "images" && row != null && !tiltCountByRow[row]
      ) {
        fetchCellTilt(i, row, 0);
      }
      return;
    }
    var cached = tiltJpegCache[row + ":" + offset];
    if (cached && montageDisplayMode === "images") {
      cell.img.src = cached;
      setTiltNav(cell, offset, tiltCountByRow[row]);
      return;
    }
    setTiltNav(cell, offset, tiltCountByRow[row]);
    fetchCellTilt(i, row, offset);
  }

  function stepCellTilt(i, delta) {
    var cell = montageCells[i];
    if (!cell || cell.row == null || !tiltPickEnabled) return;
    var row = cell.row;
    var n = tiltCountByRow[row] || 0;
    var next = tiltOffsetForRow(row) + delta;
    if (!n || next < 0 || next >= n) return;
    tiltChoiceByRow[row] = next;
    applyCellTiltImage(i);
  }

  function rebuildGrid() {
    neighborK = gridSize * gridSize;
    labels = makeLabels(gridSize);
    gridEl.innerHTML = "";
    gridEl.style.gridTemplateColumns = "repeat(" + gridSize + ", 1fr)";
    gridEl.style.gridTemplateRows = "";
    montageCells = [];
    for (var i = 0; i < neighborK; i++) {
      var cell = document.createElement("div");
      cell.className = "cryo-montage-cell cryo-montage-cell--light";

      var meta = document.createElement("div");
      meta.className = "cryo-montage-meta";
      meta.style.boxSizing = "border-box";
      meta.style.alignItems = "center";
      meta.style.gap = "0";

      var lbl = document.createElement("span");
      lbl.className = "cryo-montage-label";
      var labStr = labels[i];
      lbl.textContent = labStr;
      lbl.style.lineHeight = String(MONTAGE_GEORGIA_CAP_HEIGHT_EM);
      lbl.style.display = "inline-flex";
      lbl.style.alignItems = "center";
      lbl.style.alignSelf = "center";
      lbl.style.boxSizing = "border-box";

      var rightMeta = document.createElement("div");
      rightMeta.className = "cryo-montage-meta-right";
      var covar = document.createElement("span");
      covar.className = "cryo-montage-covar";
      var idxSpan = document.createElement("div");
      idxSpan.className = "cryo-montage-idx";
      rightMeta.appendChild(covar);
      rightMeta.appendChild(idxSpan);

      meta.appendChild(lbl);
      meta.appendChild(rightMeta);

      var wrap = document.createElement("div");
      wrap.className = "cryo-montage-img-wrap";
      var img = document.createElement("img");
      img.src = ""; img.alt = "";
      var nav = document.createElement("div");
      nav.className = "cryo-montage-tilt-nav";
      nav.hidden = true;
      var tiltPrev = document.createElement("button");
      tiltPrev.type = "button";
      tiltPrev.className = "cryo-montage-tilt-btn";
      tiltPrev.setAttribute("aria-label", "Previous tilt");
      tiltPrev.textContent = "\u2039";
      var tiltLabel = document.createElement("span");
      tiltLabel.className = "cryo-montage-tilt-label";
      var tiltNext = document.createElement("button");
      tiltNext.type = "button";
      tiltNext.className = "cryo-montage-tilt-btn";
      tiltNext.setAttribute("aria-label", "Next tilt");
      tiltNext.textContent = "\u203A";
      nav.appendChild(tiltPrev);
      nav.appendChild(tiltLabel);
      nav.appendChild(tiltNext);
      wrap.appendChild(img);
      wrap.appendChild(nav);

      cell.appendChild(meta);
      cell.appendChild(wrap);
      gridEl.appendChild(cell);
      montageCells.push({
        img: img, idx: idxSpan, covar: covar, cell: cell, lbl: lbl, wrap: wrap, meta: meta,
        nav: nav, tiltPrev: tiltPrev, tiltNext: tiltNext, tiltLabel: tiltLabel,
        row: null, lowestDoseSrc: ""
      });
      (function(cellIndex, prevBtn, nextBtn) {
        prevBtn.addEventListener("click", function(ev) {
          ev.preventDefault();
          ev.stopPropagation();
          stepCellTilt(cellIndex, -1);
        });
        nextBtn.addEventListener("click", function(ev) {
          ev.preventDefault();
          ev.stopPropagation();
          stepCellTilt(cellIndex, 1);
        });
      })(i, tiltPrev, tiltNext);
    }
    scheduleSyncMontageGridRegionLayout();
  }
  rebuildGrid();
  var tiltSwitchWrap = document.getElementById("image-grid-tilt-switch");
  var tiltSwitch = document.getElementById("image-grid-tilt-check");
  if (pageCfg.hasTiltMontage) tiltSwitchWrap.hidden = false;
  tiltSwitch.addEventListener("change", function() {
    tiltPickEnabled = !!tiltSwitch.checked;
    syncTiltPickClass();
    for (var tiltCell = 0; tiltCell < montageCells.length; tiltCell++) {
      if (montageCells[tiltCell].row != null) applyCellTiltImage(tiltCell);
    }
  });

  function applyMontageMetaTypography(cellW) {
    cellW = Math.max(1, Math.round(Number(cellW) || 0));
    var metaH = cellW * MONTAGE_META_TOP_FRAC;
    var letterBandPx = metaH * MONTAGE_LABEL_META_HEIGHT_FRAC;
    var annPx = metaH * 0.418;
    for (var mi = 0; mi < montageCells.length; mi++) {
      var mc = montageCells[mi];
      if (!mc.lbl) continue;
      var labStr = mc.lbl.textContent || "";
      var letterFontPx = letterBandPx / MONTAGE_GEORGIA_CAP_HEIGHT_EM;
      if (labStr.length > 1) {
        letterFontPx *= Math.min(0.92, 1.22 / labStr.length);
      }
      mc.lbl.style.height = letterBandPx.toFixed(2) + "px";
      mc.lbl.style.maxHeight = letterBandPx.toFixed(2) + "px";
      mc.lbl.style.fontSize = letterFontPx.toFixed(2) + "px";
      mc.lbl.style.lineHeight = String(MONTAGE_GEORGIA_CAP_HEIGHT_EM);
      mc.lbl.style.transform = "translate(" + (letterFontPx * 0.11).toFixed(2) + "px,0)";
      if (mc.covar) mc.covar.style.fontSize = annPx.toFixed(2) + "px";
      if (mc.idx) mc.idx.style.fontSize = annPx.toFixed(2) + "px";
    }
  }

  var montageGridLayoutTimer = null;
  function resetMontageGridRegionLayout() {
    gridEl.style.width = "";
    gridEl.style.maxWidth = "";
    gridEl.style.marginLeft = "";
    gridEl.style.marginRight = "";
    gridEl.style.gridTemplateColumns = "repeat(" + gridSize + ", 1fr)";
    gridEl.style.gridTemplateRows = "";
    for (var ri = 0; ri < montageCells.length; ri++) {
      var mc = montageCells[ri];
      if (mc.wrap) {
        mc.wrap.style.width = "";
        mc.wrap.style.height = "";
        mc.wrap.style.flex = "";
      }
      if (mc.meta) {
        mc.meta.style.height = "";
        mc.meta.style.minHeight = "";
        mc.meta.style.maxHeight = "";
      }
    }
  }
  function montageRowExtraPx() {
    return MONTAGE_CELL_PAD_Y + MONTAGE_META_IMG_GAP;
  }
  function captureMontageMenuScroll() {
    if (!montageMenuScrollEl) return;
    montageMenuScrollPreserveTop = montageMenuScrollEl.scrollTop;
    montageMenuScrollRestorePending = true;
  }

  function restoreMontageMenuScroll() {
    if (!montageMenuScrollRestorePending || montageMenuScrollEl == null
        || montageMenuScrollPreserveTop == null) {
      return;
    }
    montageMenuScrollEl.scrollTop = montageMenuScrollPreserveTop;
  }

  function finishMontageMenuScrollRestore() {
    montageMenuScrollRestorePending = false;
    montageMenuScrollPreserveTop = null;
  }

  function scheduleRestoreMontageMenuScroll() {
    requestAnimationFrame(function() {
      requestAnimationFrame(restoreMontageMenuScroll);
    });
  }

  function montageGridLayoutAvailWidth() {
    var availW = imageGridMenuBody.clientWidth;
    if (availW < 8 && montageGridRegionEl) {
      availW = montageGridRegionEl.clientWidth;
    }
    if (availW < 8 && montageAsideEl) {
      var asideStyle = window.getComputedStyle(montageAsideEl);
      var asidePadX = (parseFloat(asideStyle.paddingLeft) || 0)
        + (parseFloat(asideStyle.paddingRight) || 0);
      availW = Math.max(0, montageAsideEl.clientWidth - asidePadX);
    }
    return availW;
  }
  function syncMontageGridRegionLayout() {
    if (!montageAsideEl) return;
    syncMontagePanelGridSplit();
    if (!imageGridMenuIsOpen() || imageGridMenuBody.hidden) {
      resetMontageGridRegionLayout();
      return;
    }
    resetMontageGridRegionLayout();
    var n = gridSize;
    var availW = montageGridLayoutAvailWidth();
    if (availW < 8 || !montageCells.length) return;
    var gridStyle = window.getComputedStyle(gridEl);
    var gap = parseFloat(gridStyle.columnGap || gridStyle.gap) || 4;
    var rowExtra = montageRowExtraPx();
    var cellW = Math.floor((availW - gap * (n - 1)) / n);
    if (cellW < 1) cellW = 1;
    var metaH = Math.round(cellW * MONTAGE_META_TOP_FRAC);
    var rowH = cellW + metaH + rowExtra;
    var gridW = cellW * n + gap * (n - 1);
    gridEl.style.width = gridW + "px";
    gridEl.style.maxWidth = "100%";
    gridEl.style.gridTemplateColumns = "repeat(" + n + ", " + cellW + "px)";
    gridEl.style.gridTemplateRows = "repeat(" + n + ", " + rowH + "px)";
    for (var gi = 0; gi < montageCells.length; gi++) {
      var mcLay = montageCells[gi];
      if (mcLay.meta) {
        mcLay.meta.style.height = metaH + "px";
        mcLay.meta.style.minHeight = metaH + "px";
        mcLay.meta.style.maxHeight = metaH + "px";
      }
      if (mcLay.wrap) {
        mcLay.wrap.style.width = cellW + "px";
        mcLay.wrap.style.height = cellW + "px";
        mcLay.wrap.style.flex = "0 0 auto";
      }
    }
    applyMontageMetaTypography(cellW);
    restoreMontageMenuScroll();
    if (montageMenuScrollRestorePending) finishMontageMenuScrollRestore();
  }
  function scheduleSyncMontageGridRegionLayout() {
    if (montageGridLayoutTimer) clearTimeout(montageGridLayoutTimer);
    montageGridLayoutTimer = setTimeout(function() {
      montageGridLayoutTimer = null;
      window.requestAnimationFrame(function() {
        window.requestAnimationFrame(syncMontageGridRegionLayout);
      });
    }, 50);
  }

  gridSizeSelect.addEventListener("change", function() {
    gridSize = parseInt(this.value) || 3;
    rebuildGrid();
    refillMontageForNewGridSize();
    syncMontageResampleFromCacheButton();
  });

  imageGridInvertCheck.addEventListener("change", function() {
    montageImageInvert = !!imageGridInvertCheck.checked;
    applyMontageImageInvert();
  });

  function fillSelect(sel, values, includeNone) {
    CryoCovariateSelects.fillSelect(sel, values, includeNone, covariateDisplayMap);
  }

  var sx = document.getElementById("sx");
  var sy = document.getElementById("sy");
  var sc = document.getElementById("sc");
  fillSelect(sx, cols, false);
  fillSelect(sy, cols, false);
  fillSelect(sc, colorCols, true);
  sx.value = cols.indexOf(dx) >= 0 ? dx : cols[0];
  sy.value = cols.indexOf(dy) >= 0 ? dy : cols[Math.min(1, cols.length - 1)];
  var renderedScatterAxes = {x: sx.value, y: sy.value};

  var gd = document.getElementById("scatter");
  var colorHistPanel = document.getElementById("color-hist-panel");
  var colorHistDiv = document.getElementById("color-hist");
  var colorContinuousWrap = document.getElementById("color-continuous-hist-wrap");
  var colorDiscreteWrap = document.getElementById("color-discrete-wrap");
  var colorDiscreteSwitches = document.getElementById("color-discrete-switches");
  var btnDiscreteInvertSelection = document.getElementById("btn-discrete-invert-selection");
  var btnCacheSelectionUncached = document.getElementById("btn-cache-selection-uncached");
  var btnClearImageCache = document.getElementById("btn-clear-image-cache");
  var colorHistModeCheck = document.getElementById("color-hist-mode-check");
  var colorHistModeCheckCaption = document.getElementById("color-hist-mode-check-caption");
  var colorHistModeCheckWasRange = false;
  var colorThresholdStatus = document.getElementById("color-threshold-status");
  var scatterPaletteToggle = document.getElementById("scatter-palette-toggle");
  var scatterPaletteOptions = document.getElementById("scatter-palette-options");
  var colorThresholdLevel = null;
  var colorThresholdRange = null;
  /* The box under the histogram ("use as maximum" / "invert") as the selection was made
     with it. The legend shares the box and unticks it when it is hidden for a redraw;
     this is what the redraw ticks it back to. */
  var colorThresholdBoxTicked = false;
  var colorThresholdColorCol = null;
  var latestFilterRequest = window.CryoDashboardRequests.createLatest();
  var explorerColorLegend = null;
  var explorerDiscreteLabelColors = {};
  var explorerCcLegendPrevMode = null;
  var leadModeLassoEl = document.getElementById("lead-mode-lasso");
  var leadModeThresholdEl = document.getElementById("lead-mode-threshold");
  var leadModeDiscreteEl = document.getElementById("lead-mode-discrete");

  function syncLeadSelectionModeHighlight() {
    var mode = activeSelectionMode || "";
    leadModeLassoEl.classList.toggle("cryo-explorer-lead-item--active", mode === "lasso");
    leadModeThresholdEl.classList.toggle("cryo-explorer-lead-item--active", mode === "threshold");
    leadModeDiscreteEl.classList.toggle("cryo-explorer-lead-item--active", mode === "discrete");
  }

  function setActiveSelectionMode(mode) {
    activeSelectionMode = mode || "";
    syncLeadSelectionModeHighlight();
  }

  function syncScatterControlsAlignment() {
    if (!scatterControlsSide) return;
    var minGapPx = 8;
    var stackRect = scatterPlotStack.getBoundingClientRect();
    var sideRect = scatterControlsSide.getBoundingClientRect();
    if (!stackRect || stackRect.height <= 0 || !sideRect) {
      scatterControlsCard.style.marginTop = "0px";
      return;
    }
    var previousMargin = scatterControlsCard.style.marginTop;
    scatterControlsCard.style.marginTop = "0px";
    var baseTop = scatterControlsCard.offsetTop;
    var cardHalf = scatterControlsCard.offsetHeight * 0.5;
    scatterControlsCard.style.marginTop = previousMargin;
    var plotCenterLocal = (stackRect.top + stackRect.height * 0.5) - sideRect.top;
    var desiredTop = plotCenterLocal - cardHalf;
    var px = Math.max(minGapPx, desiredTop - baseTop);
    scatterControlsCard.style.marginTop = Math.round(px) + "px";
  }

  function equalizeMontageActionButtonWidths() {
    /* Load-images toolbar: equal width via flex CSS; volume buttons via .cryo-explorer-volume-actions grid. */
    var clearWidthBtns = montageActionsEl.querySelectorAll(
      ".cryo-explorer-load-images-toolbar .cryo-explorer-action-row__btn .btn,"
        + " .cryo-explorer-volume-actions .cryo-explorer-action-row__btn .btn"
    );
    for (var li = 0; li < clearWidthBtns.length; li++) {
      clearWidthBtns[li].style.width = "";
      clearWidthBtns[li].style.maxWidth = "";
    }
  }

  var plotlyStackEl = gd.parentElement;
  if (montageAsideEl) {
    CryoResizeObserverUtils.observeResize(
      [
        montageAsideEl,
        imageGridPanelShell,
        imageGridToolbarControls,
        btnMontageResampleCache,
        imageGridMenuBody,
        montageGridRegionEl
      ],
      function() {
        scheduleSyncMontageGridRegionLayout();
        scheduleFitMontageResampleCacheButton();
      }
    );
  }
  if (plotlyStackEl) {
    CryoResizeObserverUtils.observeResize(
      [plotlyStackEl],
      function() {
        window.requestAnimationFrame(function() {
          syncScatterControlsAlignment();
          scheduleSyncMontageGridRegionLayout();
          equalizeMontageActionButtonWidths();
          if (!gd.data || !gd.data.length) return;
          try { Plotly.Plots.resize(gd); } catch (e) { /* ignore */ }
          if (!colorHistPanel.hidden) {
            try { Plotly.Plots.resize(colorHistDiv); } catch (e2) { /* ignore */ }
          }
        });
      }
    );
  }
  var overlay = document.getElementById("scatter-rendering-overlay");
  var scatterRenderingEverCompleted = false;
  var paletteFieldset = document.getElementById("scatter-palette-radios");
  var plotStatus = document.getElementById("scatter-plot-status");
  var preloadStatus = document.getElementById("preload-status");
  var scatterPlotWatchdog = null;
  var SCATTER_PLOT_TIMEOUT_MS = 90000;
  var scatterLoadGeneration = 0;
  var pendingScatterAfterPlot = null;
  var highlightTraceAdded = false;
  var suppressPlotGridHighlights = false;
  var suppressSelectionEvents = false;
  /* Test/debug readiness: true while programmatic restyles must ignore plotly_selected. */
  Object.defineProperty(window, "__cryodrgnSelectionEventsSuppressed", {
    configurable: true,
    enumerable: false,
    get: function() { return !!suppressSelectionEvents; }
  });
  /* True only when a new synthetic/user selection may be committed safely. */
  Object.defineProperty(window, "__cryodrgnSelectionEventsReady", {
    configurable: true,
    enumerable: false,
    get: function() {
      return !suppressSelectionEvents
        && (typeof lassoSelectionDebounceTimer === "undefined"
            || !lassoSelectionDebounceTimer);
    }
  });

  var selFileBrowserPanel = document.getElementById("sel-file-browser-panel");
  var selFbList = document.getElementById("sel-fb-list");
  var selFbPath = document.getElementById("sel-fb-path");
  var selFbUp = document.getElementById("sel-fb-up");
  var selFbSaveName = document.getElementById("sel-fb-save-name");
  var selFbSaveBtn = document.getElementById("sel-fb-save-btn");
  var selFbCurrentDir = null;
  /** When set, ``saveSelectionViaBrowser`` saves these rows (single region) instead of full selection. */
  var pendingRegionSaveRows = null;

  function scatterTraceCustomdata() {
    if (!gd.data || !gd.data[0]) return null;
    if (gd._fullData && gd._fullData[0] && gd._fullData[0].customdata) {
      return gd._fullData[0].customdata;
    }
    if (gd.data[0].customdata) return gd.data[0].customdata;
    return null;
  }

  function plotHasScatterData() {
    if (!gd.data || !gd.data[0]) return false;
    var trace = gd.data[0];
    if (plotlyArrayLength(trace.x) > 0) return true;
    var cd = scatterTraceCustomdata();
    if (!cd) return false;
    if (plotlyArrayLength(cd) > 0) return true;
    var input = cd._inputArray;
    return !!(input && typeof input.length === "number" && input.length > 0);
  }

  function shuffleInPlace(arr) {
    for (var i = arr.length - 1; i > 0; i--) {
      var j = Math.floor(Math.random() * (i + 1));
      var t = arr[i];
      arr[i] = arr[j];
      arr[j] = t;
    }
    return arr;
  }

  function allPlotRowsFromTrace() {
    var cd = scatterTraceCustomdata();
    if (!cd) return [];
    var out = [];
    var len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var rowData = PLOTLY.rowAt(cd, i);
      if (rowData.length > 1) out.push(rowData[1]);
    }
    return out;
  }

  function scatterPlottedRowBudget() {
    var n = Math.max(0, Number(totalParticles) || 0);
    return Math.min(n, explorerScatterMaxPoints);
  }

  /** Rows in the scatter subsample (matches server ``restrict_to_scatter_plot`` pool). */
  function scatterSubsetRowCount() {
    var budget = scatterPlottedRowBudget();
    if (!gd.data || !gd.data[0]) return budget;
    var trace = gd.data[0];
    var nX = plotlyArrayLength(trace.x);
    if (nX > 0) return Math.min(nX, budget);
    var cd = scatterTraceCustomdata();
    var nCd = customdataLength(cd);
    if (nCd > 0) return Math.min(nCd, budget);
    return budget;
  }

  /**
   * Maximum cache target (first build or expand), from server ``scatter_plotted_n``.
   * Do not use live trace length here — Plotly v6 binary arrays can mis-report ``.length``
   * and would clamp a user-entered 5000 down to one HTTP chunk (~256 on 8 cores).
   */
  function scatterCacheSizeCap() {
    var serverCap = Math.max(0, Math.floor(Number(explorerScatterPlottedN) || 0));
    if (serverCap > 0) return serverCap;
    return scatterPlottedRowBudget();
  }

  /** Largest power of 10 ≤ 5% of plotted count (matches ``explorer_cache_size_power10_step``). */
  function cacheSizePower10StepFromCap(cap) {
    cap = Math.max(0, Math.floor(Number(cap) || 0));
    if (cap === 0) return 1;
    var x = 0.05 * cap;
    if (x < 1) return 1;
    var k = Math.floor(Math.log10(x));
    var step = Math.pow(10, k);
    return Math.max(1, Math.floor(step));
  }

  /** 10^floor(log10(n)) — same power-of-ten scale as *n* (arrow / spinner snap lattice). */
  function cacheSizeArrowSnapStep(n) {
    n = Math.max(1, Math.floor(Number(n) || 1));
    if (n <= 1) return 1;
    return Math.pow(10, Math.floor(Math.log10(n)));
  }

  function cacheSizeArrowSnapBump(raw, direction) {
    raw = Math.max(1, Math.floor(Number(raw) || 1));
    var step = cacheSizeArrowSnapStep(raw);
    if (direction > 0) {
      if (raw % step === 0) {
        return raw + step;
      }
      return Math.ceil((raw + 1) / step) * step;
    }
    if (raw % step === 0) {
      return Math.max(1, raw - step);
    }
    var prev = Math.floor((raw - 1) / step) * step;
    return prev < 1 ? 1 : prev;
  }

  function parseMontageCacheSizeFieldValue(el) {
    if (!el) return NaN;
    return parseInt(String(el.value).replace(/\s/g, "").replace(/,/g, ""), 10);
  }

  function montageCacheSizeFieldBounds() {
    var cap = scatterCacheSizeCap();
    if (!preloaded) return { min: 1, max: cap };
    var have = cachedImageCount();
    if (have >= cap) return { min: cap, max: cap };
    return { min: Math.min(have + 1, cap), max: cap };
  }

  function clampMontageCacheSizeFieldValue(val) {
    var b = montageCacheSizeFieldBounds();
    if (!isFinite(val)) return b.min;
    return Math.min(b.max, Math.max(b.min, Math.floor(Number(val))));
  }

  /** Keep step=1 so manual entry stays free; arrow/spinner snapping is handled in JS. */
  function syncMontageCacheSizeArrowStep(el) {
    if (!el || el.disabled) return;
    el.setAttribute("step", "1");
  }

  function bumpMontageCacheSizeField(direction) {
    var el = document.getElementById("montage-cache-size-input");
    if (!el || el.disabled) return;
    var raw = parseMontageCacheSizeFieldValue(el);
    if (!isFinite(raw)) raw = montageCacheSizeFieldBounds().min;
    el.value = String(clampMontageCacheSizeFieldValue(cacheSizeArrowSnapBump(raw, direction)));
    syncMontageCacheSizeArrowStep(el);
  }

  /**
   * Valid integer range for the cache size field (snap lattice step is always 1).
   */
  function montageCacheSizeStepperGrid(cap) {
    cap = Math.max(0, Math.floor(Number(cap) || 0));
    if (cap === 0) return { minG: 0, step: 1 };
    if (!preloaded) {
      return { minG: 1, step: 1 };
    }
    var have = cachedImageCount();
    if (have >= cap) return { minG: cap, step: 1 };
    return { minG: Math.min(have + 1, cap), step: 1 };
  }

  function snapMontageCacheSizeToGridNearest(val, cap, grid) {
    var minG = grid.minG;
    var step = grid.step;
    cap = Math.max(0, Math.floor(Number(cap) || 0));
    if (cap === 0) return 0;
    if (!isFinite(val)) val = minG;
    val = Math.floor(Number(val));
    val = Math.min(cap, Math.max(minG, val));
    if (step <= 1) return val;
    var k = Math.round((val - minG) / step);
    if (!isFinite(k)) k = 0;
    var out = minG + k * step;
    if (out > cap) out = minG + Math.floor((cap - minG) / step) * step;
    if (out < minG) out = minG;
    return out;
  }

  /** Round to the nearest multiple of 1000 (used for expand-cache default suggestions). */
  function nearestThousand(val) {
    var n = Number(val);
    if (!isFinite(n)) return 0;
    return Math.round(n / 1000) * 1000;
  }

  /** Default first-build target: power-of-ten step, capped at plotted count (matches server ``preload_image_limit``). */
  function firstBuildCacheSizeDefault() {
    var cap = scatterCacheSizeCap();
    if (cap === 0) return 1;
    var step = cacheSizePower10StepFromCap(cap);
    return Math.min(cap, Math.max(1, step));
  }

  /**
   * Suggested new cache total when expanding: nearest thousand to 2× the current cache,
   * at least one image above the current total, capped at plotted count.
   */
  function defaultMontageNewCacheSizeSuggestion() {
    if (!preloaded) return firstBuildCacheSizeDefault();
    var have = cachedImageCount();
    var cap = scatterCacheSizeCap();
    if (have >= cap) return cap;
    var floor = Math.min(have + 1, cap);
    var target = nearestThousand(2 * have);
    if (target < floor) {
      target = Math.ceil(floor / 1000) * 1000;
    }
    return Math.min(cap, Math.max(floor, target));
  }

  function syncMontageCacheSizeLabelEl() {
    var sp = document.getElementById("montage-cache-size-label-text");
    var inp = document.getElementById("montage-cache-size-input");
    if (sp) sp.textContent = preloaded ? "New size" : "Cache size";
    if (inp) {
      inp.title = preloaded
        ? "Total cached images to grow toward (must be greater than the current cache; capped at plotted points)"
        : "Number of thumbnails to fetch when you build new cache (capped at plotted scatter points)";
    }
  }

  /** Keep min/max/value in range; during preload overlay show requested target (disabled). */
  function syncMontageNewCacheSizeField() {
    var el = document.getElementById("montage-cache-size-input");
    if (!el) return;
    var cap = scatterCacheSizeCap();
    var grid = montageCacheSizeStepperGrid(cap);
    el.setAttribute("min", String(grid.minG));
    el.setAttribute("max", String(cap));
    syncMontageCacheSizeLabelEl();
    if (montagePreloadOverlayIsShown()) {
      el.disabled = true;
      if (preloadRequestedCacheTarget != null) {
        var tgt = snapMontageCacheSizeToGridNearest(preloadRequestedCacheTarget, cap, grid);
        el.value = String(tgt);
      }
      syncMontageCacheSizeArrowStep(el);
      return;
    }
    var have = cachedImageCount();
    if (preloaded && have >= cap) {
      el.disabled = true;
      el.setAttribute("min", String(cap));
      el.setAttribute("step", "1");
      el.value = String(cap);
      return;
    }
    el.disabled = false;
    if (!preloaded) {
      var d0 = firstBuildCacheSizeDefault();
      var raw0 = parseMontageCacheSizeFieldValue(el);
      if (!isFinite(raw0) || raw0 < 0 || raw0 > cap) raw0 = d0;
      var snapped0 = snapMontageCacheSizeToGridNearest(raw0, cap, grid);
      if (snapped0 < 1) snapped0 = snapMontageCacheSizeToGridNearest(d0, cap, grid);
      if (snapped0 < 1) snapped0 = 1;
      el.value = String(Math.min(cap, snapped0));
      syncMontageCacheSizeArrowStep(el);
      return;
    }
    var suggestion = defaultMontageNewCacheSizeSuggestion();
    var raw = parseMontageCacheSizeFieldValue(el);
    var floor = Math.min(have + 1, cap);
    if (!isFinite(raw) || raw <= floor || raw > cap) raw = suggestion;
    var snapped = snapMontageCacheSizeToGridNearest(raw, cap, grid);
    if (snapped < floor) snapped = snapMontageCacheSizeToGridNearest(suggestion, cap, grid);
    el.value = String(Math.min(cap, Math.max(floor, snapped)));
    syncMontageCacheSizeArrowStep(el);
  }

  /** Target cache size from field (first build: [1, cap]; expand: (have, cap]). */
  function readMontageCacheSizeInput() {
    var cap = scatterCacheSizeCap();
    var el = document.getElementById("montage-cache-size-input");
    var raw = el ? parseInt(String(el.value).replace(/\s/g, "").replace(/,/g, ""), 10) : NaN;
    var grid = montageCacheSizeStepperGrid(cap);
    if (!preloaded) {
      if (!isFinite(raw)) raw = firstBuildCacheSizeDefault();
      var v = snapMontageCacheSizeToGridNearest(raw, cap, grid);
      if (v < 1) v = snapMontageCacheSizeToGridNearest(firstBuildCacheSizeDefault(), cap, grid);
      return Math.min(cap, Math.max(1, v));
    }
    var have = cachedImageCount();
    var floor = have >= cap ? cap : have + 1;
    if (!isFinite(raw) || raw <= floor) raw = defaultMontageNewCacheSizeSuggestion();
    var v2 = snapMontageCacheSizeToGridNearest(raw, cap, grid);
    return Math.min(cap, Math.max(floor, v2));
  }

  function rowToTraceIndex(row) {
    var want = Number(row);
    if (!isFinite(want)) return -1;
    var cd = scatterTraceCustomdata();
    if (!cd) return -1;
    var len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var rowData = PLOTLY.rowAt(cd, i);
      if (Number(rowData[1]) === want) return i;
    }
    return -1;
  }

  function montageItemForRow(r) {
    var rn = Number(r);
    if (!isFinite(rn)) return null;
    var ti = rowToTraceIndex(rn);
    if (ti < 0) return null;
    var src = "";
    if (preloaded && preloaded.rowToSrc) {
      // Check both numeric and string keys since row IDs may be stored as either
      src = preloaded.rowToSrc.get(rn) || preloaded.rowToSrc.get(String(rn)) || preloaded.rowToSrc.get(r) || "";
    }
    return { ti: ti, row: rn, src: src };
  }

  /** Random grid: prefer lasso/box selection, pad from full plot if needed. */
  function pickRandomMontageItemsFilled(want) {
    if (!plotHasScatterData()) return [];
    var primary = [];
    if (saveSelectionRows && saveSelectionRows.length) {
      primary = saveSelectionRows.slice();
      shuffleInPlace(primary);
    } else {
      primary = allPlotRowsFromTrace();
      shuffleInPlace(primary);
    }
    var seen = new Set();
    var out = [];
    for (var a = 0; a < primary.length && out.length < want; a++) {
      var r = primary[a];
      if (seen.has(r)) continue;
      var it = montageItemForRow(r);
      if (!it) continue;
      seen.add(r);
      out.push(it);
    }
    if (out.length < want) {
      var fallback = allPlotRowsFromTrace();
      shuffleInPlace(fallback);
      for (var b = 0; b < fallback.length && out.length < want; b++) {
        var r2 = fallback[b];
        if (seen.has(r2)) continue;
        var it2 = montageItemForRow(r2);
        if (!it2) continue;
        seen.add(r2);
        out.push(it2);
      }
    }
    return out;
  }

  /* ---------- preloaded image cache ---------- */
  var preloaded = null;

  function cachedImageCount() {
    return preloaded && preloaded.rows ? preloaded.rows.size : 0;
  }

  /** Cached rows that also appear on the current scatter trace (subsample may omit most dataset rows). */
  function traceMapCachedCount() {
    return preloaded && preloaded.traceMap ? preloaded.traceMap.length : 0;
  }

  function formatCachedSelectionStatusCore(activeInSelection) {
    var nPlot = traceMapCachedCount();
    var nTot = cachedImageCount();
    var nSelFmt = fmtInt(activeInSelection);
    var nPlotFmt = fmtInt(nPlot);
    var nTotFmt = fmtInt(nTot);
    if (!nTot) return "";
    if (nPlot === nTot) {
      return nSelFmt + " of " + nTotFmt + " cached images in selection";
    }
    return nSelFmt + " of " + nPlotFmt + " on-scatter cached in selection ("
      + nTotFmt + " thumbnails loaded)";
  }

  function setPreloadStatusCachedTotalOnly() {
    if (!preloaded) return;
    var n = cachedImageCount();
    preloadStatus.textContent = n ? fmtInt(n) + " images cached." : "";
  }

  function allImagesCached() {
    return cachedImageCount() >= scatterCacheSizeCap();
  }

  function syncExpandCacheButton(loading) {
    syncMontageCacheSizeLabelEl();
    if (loading) {
      btnExpandCache.disabled = true;
      return;
    }
    if (!preloaded) {
      btnExpandCache.classList.add("cryo-explorer-expand-cache-btn--compact");
      btnExpandCache.textContent = "Build new cache\nwith " + fmtInt(readMontageCacheSizeInput()) + " images";
      var capB = scatterCacheSizeCap();
      var canBuild = !!(totalParticles && plotHasScatterData() && capB > 0);
      btnExpandCache.disabled = !canBuild;
      btnExpandCache.title = !totalParticles
        ? "No particles in this experiment."
        : !plotHasScatterData()
          ? "Wait for the scatter plot to finish loading."
          : "Fetch up to " + fmtInt(capB)
            + " thumbnails (see cache size).";
      return;
    }
    btnExpandCache.classList.add("cryo-explorer-expand-cache-btn--compact");
    btnExpandCache.textContent = "Expand cache by\n" + fmtInt(Math.max(0,
      readMontageCacheSizeInput() - cachedImageCount()
    )) + " random images";
    var have = cachedImageCount();
    var want = readMontageCacheSizeInput();
    var cap = scatterCacheSizeCap();
    var canExpand = !!(want > have && have < cap);
    btnExpandCache.disabled = !canExpand;
    if (have >= cap) {
      btnExpandCache.title = "All plotted particle images are already cached.";
    } else if (want <= have) {
      btnExpandCache.title = "Set new cache size above " + fmtInt(have) + " to expand.";
    } else {
      btnExpandCache.title = "Fetch thumbnails up to the new cache size (now " + fmtInt(have) +
        " cached).";
    }
  }

  function remainingScatterImagesToLoad() {
    var cap = scatterCacheSizeCap();
    var have = cachedImageCount();
    return Math.max(0, cap - have);
  }

  function syncClearCacheButton(loading) {
    var cacheReadyToClear = !!(preloaded && !montagePreloadOverlayIsShown());
    btnClearImageCache.disabled = !!(loading || !cacheReadyToClear);
    btnClearImageCache.title = !preloaded
      ? "Build new cache before you can clear one."
      : montagePreloadOverlayIsShown()
        ? "Wait until loading finishes."
        : "Discard all downloaded thumbnails from this explorer session.";
  }

  /** Drop server PRELOAD_CACHE for this epoch so chunked rebuild stays in sync after a clear. */
  function invalidateServerPreloadCache() {
    return fetch(pageCfg.urls.apiPreloadImages, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ invalidate_cache: true }),
      keepalive: true
    }).catch(function() {});
  }

  function clearExplorerImageCache() {
    if (!preloaded) return;
    invalidateServerPreloadCache().finally(function flushLocalExplorerPreloadAfterServer() {
      if (!preloaded) return;
      selectionCacheAdditionFreezeCount = null;
      btnCacheSelectionUncached.classList.remove("cryo-explorer-cache-selection-btn--busy");
      preloaded = null;
      imagesViewEnabled = false;
      imageGridInvertCheck.checked = false;
      montageImageInvert = false;
      applyMontageImageInvert();
      gridSizeSelect.disabled = true;
      setImageGridMenuOpen(false);
      lastMontageRows = [];
      activePool = null;
      preloadRequestedCacheTarget = null;
      setMontagePreloadOverlay(false);
      setImageCacheProgress(false);
      preloadStatus.textContent = "";
      montageDisplayMode = "images";
      invalidateVolumeArtifacts();
      updateMontage([]);
      syncMontageNewCacheSizeField();
      syncImageCacheButton(false);
      syncHighlightTraceAnnotations();
      syncVolumeExploreButtons();
    });
  }

  function syncImageCacheButton(loading) {
    if (!preloaded) {
      btnViewImages.textContent = "Load all\n" + fmtInt(scatterCacheSizeCap()) + " images";
    } else if (allImagesCached()) {
      btnViewImages.textContent = "Load remaining\n" + fmtInt(0) + " images";
    } else {
      var rem = remainingScatterImagesToLoad();
      btnViewImages.textContent = "Load remaining\n" + fmtInt(rem) + " images";
    }
    btnViewImages.disabled = !!loading || !preloaded || allImagesCached();
    btnViewImages.setAttribute("aria-label", btnViewImages.textContent);
    btnViewImages.title = !preloaded
      ? "Build new cache first."
      : allImagesCached()
        ? "All particle images on the current scatter are loaded."
        : (btnViewImages.disabled ? "Finish loading cache first." : "");
    syncMontageNewCacheSizeField();
    syncExpandCacheButton(loading);
    syncClearCacheButton(loading);
    syncCacheSelectionUncachedButton();
    syncImageGridInactiveNote();
    syncMontageResampleFromCacheButton();
  }

  function syncImageCacheLoadPanelVsProgress() {
    var fs = document.getElementById("cryo-explorer-image-cache-fieldset");
    var wrap = document.getElementById("cryo-explorer-cache-load-progress-wrap");
    var show = !imageCacheProgressEl.hidden;
    if (fs) fs.classList.toggle("cryo-explorer-montage-group--image-cache-loading", show);
    if (wrap) {
      wrap.hidden = !show;
      wrap.setAttribute("aria-hidden", show ? "false" : "true");
    }
    imageCacheProgressEl.setAttribute("aria-hidden", show ? "false" : "true");
  }

  function setImageCacheProgress(on, current, total) {
    if (!on) {
      imageCacheProgressEl.hidden = true;
      imageCacheProgressEl.setAttribute("aria-valuenow", "0");
      imageCacheProgressBarEl.style.width = "0%";
      imageCacheProgressLabelEl.textContent = "0%";
      syncImageCacheLoadPanelVsProgress();
      return;
    }
    total = Math.max(1, Number(total) || 1);
    current = Math.max(0, Math.min(Number(current) || 0, total));
    var pct = Math.round((current / total) * 100);
    imageCacheProgressEl.hidden = false;
    imageCacheProgressEl.setAttribute("aria-valuenow", String(pct));
    imageCacheProgressBarEl.style.width = pct + "%";
    imageCacheProgressLabelEl.textContent = pct + "% loaded ("
      + fmtInt(current) + " / "
      + fmtInt(total) + ")";
    syncImageCacheLoadPanelVsProgress();
  }

  /** Max new thumbnails per HTTP preload round-trip (JSON + base64 payload size). */
  var IMAGE_CACHE_HTTP_CHUNK_MAX = 400;

  function imageCacheChunkSize(total) {
    total = Math.max(0, Number(total) || 0);
    if (!total) return 0;
    var cpus = Math.max(1, Number(preloadCpus) || 1);
    var parallelThreshold = Math.max(128, cpus * 32);
    var minChunk = cpus > 1 ? parallelThreshold : 250;
    var targetChunk = Math.ceil(total / 200);
    return Math.min(IMAGE_CACHE_HTTP_CHUNK_MAX, 5000, Math.max(minChunk, targetChunk));
  }

  function preloadFetchErrorMessage(err) {
    var msg = err && err.message ? String(err.message) : "";
    if (msg === "Failed to fetch" || /networkerror/i.test(msg)) {
      return "Image cache request failed (network or timeout). Try a smaller new cache size.";
    }
    return msg || "Image cache failed.";
  }

  /** Next absolute ``cache_size`` for one preload request when growing toward ``finalTarget``. */
  function computeNextCacheChunkTarget(before, finalTarget, scatterTotalForStepping) {
    if (before >= finalTarget) return before;
    var step;
    if (scatterTotalForStepping != null) {
      var st = scatterTotalForStepping;
      step = imageCacheChunkSize(st);
      var userTarget = readMontageCacheSizeInput();
      var roomTowardUser = userTarget - before;
      if (roomTowardUser > 0) {
        step = Math.max(1, Math.min(step, roomTowardUser));
      } else {
        step = Math.max(1, Math.min(step, st - before));
      }
      return Math.min(finalTarget, Math.min(st, before + step));
    }
    step = imageCacheChunkSize(finalTarget);
    step = Math.max(1, Math.min(step, finalTarget - before));
    return Math.min(finalTarget, before + step);
  }

  function refreshPreloadStatusAfterChunkedLoad() {
    setPreloadStatusCachedTotalOnly();
  }

  /**
   * Grow the server+client cache toward ``finalTarget`` with chunked requests so the
   * progress bar updates during build, expand, selection fetch, and load-all.
   */
  function preloadImagesInChunksToTarget(opts) {
    opts = opts || {};
    var finalTarget = Math.max(0, Number(opts.finalTarget) || 0);
    var overlayLabel = opts.overlayLabel || "Loading image cache...";
    var scatterTotalForStepping = opts.scatterTotalForStepping != null
      ? opts.scatterTotalForStepping
      : null;
    var enableImages = opts.enableImages !== false;
    var restrictToScatterPlot = !!opts.restrictToScatterPlot;
    var scatterMaxPoints = opts.scatterMaxPoints;
    var selectedRows = opts.selectedRows || null;
    var suppressHighlightsDuring = !!opts.suppressHighlightsDuring;
    var suppressMontageRefresh = !!opts.suppressMontageRefresh;
    var fullLoad = !!opts.fullLoad;
    var selAddN = opts.selectionAdditionTotal != null ? Math.round(Number(opts.selectionAdditionTotal)) : 0;
    var trackSelectionAdditionFreeze = selAddN > 0;

    if (finalTarget < 1) {
      return Promise.resolve(null);
    }

    preloadRequestedCacheTarget = finalTarget;

    var progressStartCount = cachedImageCount();
    var progressTotal = progressStartCount > 0
      ? Math.max(1, finalTarget - progressStartCount)
      : Math.max(1, finalTarget);

    function updateImageCacheChunkProgress() {
      var added = Math.max(0, cachedImageCount() - progressStartCount);
      setImageCacheProgress(true, added, progressTotal);
    }

    if (trackSelectionAdditionFreeze) {
      selectionCacheAdditionFreezeCount = selAddN;
    }

    setMontagePreloadOverlay(true, overlayLabel);
    if (opts.clearStatusAtStart) preloadStatus.textContent = "";
    updateImageCacheChunkProgress();
    if (suppressHighlightsDuring) {
      suppressPlotGridHighlights = true;
      syncHighlightTraceAnnotations();
    }
    syncImageCacheButton(true);

    function doneWithSelectionAdditionFreeze() {
      if (trackSelectionAdditionFreeze) {
        selectionCacheAdditionFreezeCount = null;
      }
    }

    function finishSuccess() {
      doneWithSelectionAdditionFreeze();
      setMontagePreloadOverlay(false);
      setImageCacheProgress(false);
      if (suppressHighlightsDuring) {
        suppressPlotGridHighlights = false;
        syncHighlightTraceAnnotations();
      }
      refreshPreloadStatusAfterChunkedLoad();
      if (!suppressMontageRefresh) showRandomPreloaded();
      syncImageCacheButton(false);
      syncVolumeExploreButtons();
    }

    /** Server returned OK but added no new thumbnails (common for selection vs scatter subsample). */
    function finishPlateauNoNewImages() {
      doneWithSelectionAdditionFreeze();
      setMontagePreloadOverlay(false);
      var n = cachedImageCount();
      setImageCacheProgress(false);
      if (suppressHighlightsDuring) {
        suppressPlotGridHighlights = false;
        syncHighlightTraceAnnotations();
      }
      refreshPreloadStatusAfterChunkedLoad();
      if (n < finalTarget) {
        preloadStatus.textContent = fmtInt(n) + " images cached.";
        preloadStatus.title = "Could not add more (off-scatter selection, already cached, or server cache cap).";
      } else {
        preloadStatus.title = "";
      }
      if (!suppressMontageRefresh) showRandomPreloaded();
      syncImageCacheButton(false);
      syncVolumeExploreButtons();
    }

    function nextChunk() {
      var before = cachedImageCount();
      if (before >= finalTarget) {
        finishSuccess();
        return Promise.resolve(null);
      }
      var target = computeNextCacheChunkTarget(before, finalTarget, scatterTotalForStepping);
      if (target <= before) {
        finishSuccess();
        return Promise.resolve(null);
      }
      var isDelta = !!preloaded;
      return fetchPreload(sx.value, sy.value, null, {
        cacheSize: target,
        enableImages: enableImages,
        delta: isDelta,
        fullLoad: fullLoad,
        keepOverlayAfterSuccess: true,
        suppressStatus: true,
        suppressMontageUpdate: true,
        restrictToScatterPlot: restrictToScatterPlot,
        scatterMaxPoints: scatterMaxPoints,
        selectedRows: selectedRows,
        overlayLabel: overlayLabel
      }).then(function() {
        if (cachedImageCount() <= before) {
          if (isDelta) {
            finishPlateauNoNewImages();
            return Promise.resolve(null);
          }
          throw new Error("Image cache did not advance.");
        }
        updateImageCacheChunkProgress();
        return nextChunk();
      });
    }

    return nextChunk()
      .catch(function(e) {
        console.error("chunked preload failed", e);
        doneWithSelectionAdditionFreeze();
        setImageCacheProgress(false);
        if (suppressHighlightsDuring) {
          suppressPlotGridHighlights = false;
          syncHighlightTraceAnnotations();
        }
        preloadStatus.textContent = preloadFetchErrorMessage(e);
        setMontagePreloadOverlay(false);
        syncImageCacheButton(false);
        syncVolumeExploreButtons();
        throw e;
      });
  }

  function fetchPreload(xcol, ycol, onDone, opts) {
    opts = opts || {};
    var cacheSize = opts.cacheSize || scatterSubsetRowCount();
    preloadRequestedCacheTarget = cacheSize;
    var plottedCap = scatterSubsetRowCount();
    var overlayLabel = opts.overlayLabel
      ? opts.overlayLabel
      : (opts.fullLoad
        ? "Loading all " + fmtInt(plottedCap) + " plotted particle images..."
        : "Loading image cache...");
    setMontagePreloadOverlay(true, overlayLabel);
    syncImageCacheButton(true);
    var body = { x: xcol, y: ycol, cache_size: cacheSize };
    if (opts.delta) {
      body.response_mode = "delta";
      // What this page holds: the server's own list is kept per pair of axes and
      // outlives a reload, so it cannot tell what to add from that list alone.
      if (preloaded && preloaded.rows) body.have_rows = Array.from(preloaded.rows);
    }
    if (opts.restrictToScatterPlot) {
      body.restrict_to_scatter_plot = true;
      body.scatter_max_points = opts.scatterMaxPoints != null
        ? opts.scatterMaxPoints
        : explorerScatterMaxPoints;
    }
    if (opts.initialRows && opts.initialRows.length) {
      body.initial_rows = opts.initialRows.slice();
    }
    if (opts.selectedRows && opts.selectedRows.length) {
      body.selected_rows = opts.selectedRows.map(Number).filter(function(x) {
        return isFinite(x);
      });
    }
    return fetch(pageCfg.urls.apiPreloadImages, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          var msg = (res.j && res.j.error) ? res.j.error : "Image cache request failed.";
          preloadStatus.textContent = msg;
          setMontagePreloadOverlay(false);
          if (onDone) onDone(new Error(msg));
          throw new Error(msg);
        }
        var data = res.j;
        if (!data.rows || !data.images || (!data.rows.length && !opts.delta)) {
          preloadStatus.textContent = "No images available.";
          setMontagePreloadOverlay(false);
          if (onDone) onDone(new Error("no images"));
          throw new Error("no images");
        }
        var rowToSrc = (opts.delta && preloaded && preloaded.rowToSrc)
          ? new Map(preloaded.rowToSrc)
          : new Map();
        var rowsSet = (opts.delta && preloaded && preloaded.rows)
          ? new Set(preloaded.rows)
          : new Set();
        data.rows.forEach(function(r, i) {
          rowToSrc.set(r, "data:image/jpeg;base64," + data.images[i]);
          rowsSet.add(r);
        });
        preloaded = {rows: rowsSet, rowToSrc: rowToSrc, traceMap: null};
        if (opts.enableImages) {
          imagesViewEnabled = true;
          gridSizeSelect.disabled = false;
          setImageGridMenuOpen(true);
        }
        buildTraceMap();
        /* Lasso/box before image display only set saveSelectionRows — rebuild activePool for montage + clicks. */
        if (saveSelectionRows && saveSelectionRows.length) {
          var sset = new Set(saveSelectionRows);
          var ap = preloaded.traceMap.filter(function(item) {
            return sset.has(item.row);
          });
          if (ap.length) {
            activePool = ap;
            lassoSelectedRowSet = new Set();
            for (var li = 0; li < ap.length; li++) {
              lassoSelectedRowSet.add(ap[li].row);
            }
          }
        }
        if (!opts.suppressStatus) {
          setPreloadStatusCachedTotalOnly();
          preloadStatus.title = "";
        }
        if (!opts.keepOverlayAfterSuccess) {
          setMontagePreloadOverlay(false);
        }
        if (!opts.suppressMontageUpdate) {
          showRandomPreloaded();
        }
        syncImageCacheButton(!!opts.keepOverlayAfterSuccess);
        if (onDone) onDone(null);
        return data;
      })
      .catch(function(e) {
        console.error("preload failed", e);
        preloadStatus.textContent = preloadFetchErrorMessage(e);
        setMontagePreloadOverlay(false);
        syncImageCacheButton(false);
        if (onDone) onDone(e);
        if (onDone) return null;
        throw e;
      });
  }

  function expandImageCacheToTarget() {
    if (!preloaded) return;
    var target = readMontageCacheSizeInput();
    var before = cachedImageCount();
    if (target <= before) return;
    var label = "Expanding cache to " + fmtInt(target) + " images…";
    preloadImagesInChunksToTarget({
      finalTarget: target,
      overlayLabel: label,
      enableImages: true,
      restrictToScatterPlot: true
    }).catch(function(e) {
      console.error("expand cache failed", e);
    });
  }

  function buildInitialImageCache() {
    if (preloaded || !totalParticles || !plotHasScatterData()) return;
    if (scatterCacheSizeCap() < 1) return;
    var sz = readMontageCacheSizeInput();
    preloadImagesInChunksToTarget({
      finalTarget: sz,
      overlayLabel: "Building cache (" + fmtInt(sz) + " images)…",
      enableImages: true,
      restrictToScatterPlot: true
    }).catch(function(e) {
      console.error("build cache failed", e);
    });
  }

  function initializeExplorerView() {
    loadPlot(true);
  }

  function loadAllImagesInChunks() {
    var total = scatterCacheSizeCap();
    return preloadImagesInChunksToTarget({
      finalTarget: total,
      scatterTotalForStepping: total,
      overlayLabel: "Loading all " + fmtInt(total) + " plotted particle images...",
      enableImages: true,
      restrictToScatterPlot: true,
      suppressHighlightsDuring: true,
      fullLoad: true,
      clearStatusAtStart: true
    })
      .catch(function(e) {
        console.error("load all images failed", e);
      });
  }

  btnExpandCache.addEventListener("click", function() {
    if (!preloaded) {
      buildInitialImageCache();
    } else {
      expandImageCacheToTarget();
    }
  });
  btnClearImageCache.addEventListener("click", function() {
    clearExplorerImageCache();
  });
  btnCacheSelectionUncached.addEventListener("click", function() {
    loadUncachedSelectionIntoCache();
  });

  var montageCacheSizeInput = document.getElementById("montage-cache-size-input");
  var montageCacheSizeInputPrev = null;
  var montageCacheOverlayBusy = function() {
    return !!montagePreloadOverlayEl.classList.contains("cryo-plot-rendering-overlay--show");
  };
  montageCacheSizeInput.addEventListener("keydown", function(ev) {
    if (ev.key !== "ArrowUp" && ev.key !== "ArrowDown") return;
    if (montageCacheOverlayBusy() || montageCacheSizeInput.disabled) return;
    ev.preventDefault();
    bumpMontageCacheSizeField(ev.key === "ArrowUp" ? 1 : -1);
    montageCacheSizeInputPrev = parseMontageCacheSizeFieldValue(montageCacheSizeInput);
    syncExpandCacheButton(montageCacheOverlayBusy());
  });
  montageCacheSizeInput.addEventListener("focus", function() {
    montageCacheSizeInputPrev = parseMontageCacheSizeFieldValue(montageCacheSizeInput);
    syncMontageCacheSizeArrowStep(montageCacheSizeInput);
  });
  montageCacheSizeInput.addEventListener("input", function() {
    var raw = parseMontageCacheSizeFieldValue(montageCacheSizeInput);
    if (isFinite(montageCacheSizeInputPrev) && isFinite(raw) && raw !== montageCacheSizeInputPrev) {
      var delta = raw - montageCacheSizeInputPrev;
      var stepPrev = cacheSizeArrowSnapStep(montageCacheSizeInputPrev);
      if (delta === stepPrev || delta === -stepPrev || delta === 1 || delta === -1) {
        var dir = delta > 0 ? 1 : -1;
        var snapped = clampMontageCacheSizeFieldValue(
          cacheSizeArrowSnapBump(montageCacheSizeInputPrev, dir)
        );
        if (snapped !== raw) {
          montageCacheSizeInput.value = String(snapped);
          raw = snapped;
        }
      }
    }
    montageCacheSizeInputPrev = raw;
    syncExpandCacheButton(montageCacheOverlayBusy());
  });
  montageCacheSizeInput.addEventListener("change", function() {
    syncMontageNewCacheSizeField();
    syncExpandCacheButton(montageCacheOverlayBusy());
  });
  montageCacheSizeInput.addEventListener("blur", function() {
    syncMontageNewCacheSizeField();
    syncExpandCacheButton(montageCacheOverlayBusy());
  });

  btnViewImages.addEventListener("click", function() {
    if (imagesViewEnabled && preloaded && montageDisplayMode === "volumes" && allImagesCached()) {
      showImagesInMontageFromCache();
      return;
    }
    if (imagesViewEnabled && preloaded && allImagesCached()) {
      gridSizeSelect.disabled = false;
      setImageGridMenuOpen(true);
      buildTraceMap();
      if (montageDisplayMode === "images") {
        restoreMontageAfterScatterReload();
      }
      if (preloaded.rows) {
        setPreloadStatusCachedTotalOnly();
        preloadStatus.title = "Images already in cache (no reload).";
      }
      syncVolumeExploreButtons();
      return;
    }
    btnViewImages.disabled = true;
    loadAllImagesInChunks();
  });

  // ``key``: the grid asked for. A reply for a grid the user has left by then is not
  // shown, nor said anything of.
  function postVolumeStatic(key) {
    return fetch(pageCfg.urls.apiExplorerVolumeMedia, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        rows: lastMontageRows.slice(),
        // The cells' labels, by which the reply names a volume that shows nothing.
        labels: labels.slice(0, lastMontageRows.length),
        mode: "static",
        chimerax_cpus: EXPLORER_CHIMERAX_CPUS,
      }),
    })
      .then(jsonReply)
      .then(function(res) {
        if (montageRowsOrderKey() !== key) return null;
        if (!res.ok) {
          if (res.j.need_chimerax) {
            window.alert(res.j.error || "Set CHIMERAX_PATH to your ChimeraX executable and try again.");
            setVolumeStatus("", false);
          } else {
            setVolumeStatus(res.j.error || "Volume request failed.", false);
          }
          return null;
        }
        return res.j;
      });
  }

  function postVolumeAnimateCell(cacheId, cellIndex) {
    return fetch(pageCfg.urls.apiExplorerVolumeMedia, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        mode: "animate",
        volume_cache_id: cacheId,
        cell_index: cellIndex,
        rows: lastMontageRows.slice(),
        labels: labels.slice(0, lastMontageRows.length),
        chimerax_cpus: EXPLORER_CHIMERAX_CPUS,
      }),
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          if (res.j.need_chimerax) {
            window.alert(res.j.error || "Set CHIMERAX_PATH to your ChimeraX executable and try again.");
            setVolumeStatus("", false);
          } else {
            setVolumeStatus(res.j.error || "Animate request failed.", false);
          }
          return null;
        }
        return res.j;
      });
  }

  /** The words of the replies' warnings, in one sentence for the cells ``names``. */
  function nothingShownWarning(names) {
    if (!names.length) return "";
    if (names.length === 1) {
      return "Volume " + names[0] + " shows nothing at this contour level: its frame is white.";
    }
    return "Volumes " + names.slice(0, -1).join(", ") + " and " + names[names.length - 1]
      + " show nothing at this contour level: their frames are white.";
  }

  function runVolumeAnimateSequential() {
    var key = montageRowsOrderKey();
    if (!volumeCacheId || !lastMontageRows.length || volumeStaticKey !== key) return;
    var n = lastMontageRows.length;
    volumeAnimateGeneration++;
    var myGen = volumeAnimateGeneration;
    clearVolumeGifSyncTimers();
    volumeGifLeaderStartMs = null;
    btnVolumeAnimate.disabled = true;
    if (btnVolumeGenerate) btnVolumeGenerate.disabled = true;
    volumeGifDataUrls = new Array(n);
    volumeGifsKey = null;
    montageDisplayMode = "volumes";
    showVolumesInMontage();
    var i = 0;
    // The cells whose GIFs the replies say are white: their volumes show nothing.
    var white = [];
    function step() {
      if (myGen !== volumeAnimateGeneration) return;
      if (i >= n) {
        volumeGifsKey = key;
        setVolumeStatus(nothingShownWarning(white), false);
        syncVolumeExploreButtons();
        return;
      }
      var cellIndex = i;
      setVolumeStatus("GIF " + (cellIndex + 1) + " / " + n + "…", false);
      postVolumeAnimateCell(volumeCacheId, cellIndex)
        .then(function(j) {
          if (myGen !== volumeAnimateGeneration) return;
          if (!j || !j.image) {
            syncVolumeExploreButtons();
            return;
          }
          var url = "data:image/gif;base64," + j.image;
          volumeGifDataUrls[cellIndex] = url;
          if (j.warning) white.push(labels[cellIndex]);
          var showP;
          if (cellIndex === 0) {
            showP = startMontageGifLeader(cellIndex, url, myGen);
          } else if (volumeGifLeaderStartMs != null) {
            showP = showMontageCellGifSynced(
              cellIndex, url, volumeGifLeaderStartMs, myGen
            );
          } else {
            showP = Promise.resolve();
          }
          showP.catch(function() {
            if (myGen === volumeAnimateGeneration) {
              setVolumeStatus("Could not show volume GIF.", false);
            }
          }).then(function() {
            if (myGen !== volumeAnimateGeneration) return;
            i++;
            step();
          });
        })
        .catch(function() {
          if (myGen === volumeAnimateGeneration) {
            setVolumeStatus("Request failed.", false);
          }
          syncVolumeExploreButtons();
        });
    }
    step();
  }

  if (showVolumeExplorer && btnVolumeGenerate) {
    btnVolumeGenerate.addEventListener("click", function() {
      if (!plotHasScatterData()) return;
      if (!lastMontageRows.length) {
        ensureHighlightTrace();
        var picked = pickRandomMontageItemsFilled(neighborK);
        if (!picked.length) return;
        gridSizeSelect.disabled = false;
        updateMontage(picked);
      }
      if (!lastMontageRows.length) return;
      var key = montageRowsOrderKey();
      btnVolumeGenerate.disabled = true;
      if (btnVolumeAnimate) btnVolumeAnimate.disabled = true;
      setVolumeStatus("Decoding volumes and rendering (ChimeraX)…", true);
      postVolumeStatic(key)
        .then(function(j) {
          if (!j || !j.images || !j.volume_cache_id) {
            syncVolumeExploreButtons();
            return;
          }
          volumeStaticDataUrls = j.images.map(function(b) { return "data:image/png;base64," + b; });
          volumeStaticKey = key;
          volumeGifDataUrls = null;
          volumeGifsKey = null;
          volumeCacheId = j.volume_cache_id;
          showVolumesInMontage();
          // Volumes that show nothing at the contour level: their frames are white.
          setVolumeStatus(j.warning || "", false);
        })
        .catch(function() {
          if (montageRowsOrderKey() === key) setVolumeStatus("Request failed.", false);
        })
        .then(function() { syncVolumeExploreButtons(); });
    });
  }

  if (showVolumeExplorer && btnVolumeAnimate) {
    btnVolumeAnimate.addEventListener("click", function() {
      runVolumeAnimateSequential();
    });
  }

  function scatterTraceColorMode() {
    var meta = gd.layout && gd.layout.meta;
    var m = meta && meta.cdrgn_color_mode;
    if (m === "discrete" || m === "continuous") return m;
    var mc = gd.data && gd.data[0] && gd.data[0].marker && gd.data[0].marker.color;
    var mcLen = plotlyArrayLength(mc);
    if (isPlotlyArray(mc) && mcLen > 0 && typeof PLOTLY.valueAt(mc, 0) === "string" && /^#/.test(String(PLOTLY.valueAt(mc, 0)))) {
      return "discrete";
    }
    return "continuous";
  }

  function escapeHtmlText(s) {
    return String(s).replace(/[&<>"']/g, function(ch) {
      return {"&": "&amp;", "<": "&lt;", ">": "&gt;", "\"": "&quot;", "'": "&#39;"}[ch];
    });
  }


  function traceColorNumericValue(ti) {
    if (!gd.data || !gd.data[0]) return null;
    var trace = gd.data[0];
    var markerColors = trace.marker ? trace.marker.color : null;
    if (isPlotlyArray(markerColors)) {
      var mv = Number(PLOTLY.valueAt(markerColors, ti));
      if (isFinite(mv)) return mv;
    }
    var cd = trace.customdata;
    var cdLen = customdataLength(cd);
    if (cd && ti < cdLen) {
      var row = plotlyDataRowAsArray(PLOTLY.rowAt(cd, ti));
      if (row.length > 2) {
        var dv = Number(row[2]);
        if (isFinite(dv)) return dv;
      }
    }
    return null;
  }

  function currentColorValueItems() {
    if (!gd.data || !gd.data[0] || !gd.data[0].customdata) return [];
    if (!sc.value || sc.value === "none") return [];
    var cd = gd.data[0].customdata;
    var out = [];
    var len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var row = PLOTLY.rowValue(cd, i, 1);
      var val = traceColorNumericValue(i);
      if (row != null && val != null) out.push({ti: i, row: row, value: val});
    }
    return out;
  }

  function syncParticleExplorerRowExpandForColorHist() {
    window.requestAnimationFrame(function() {
      syncScatterControlsAlignment();
      scheduleSyncMontageGridRegionLayout();
      try {
        if (gd.data && gd.data.length) Plotly.Plots.resize(gd);
      } catch (e) { /* ignore */ }
      if (!colorHistPanel.hidden) {
        try {
          Plotly.Plots.resize(colorHistDiv);
        } catch (e2) { /* ignore */ }
      }
      equalizeMontageActionButtonWidths();
      if (explorerColorLegend) {
        explorerColorLegend.fitDiscreteSwitchColumnWidths();
        explorerColorLegend.fitDiscreteLegendScrollRegion();
      }
    });
  }

  function hideColorHistogram() {
    if (explorerColorLegend) {
      explorerColorLegend.hide();
    }
    colorHistPanel.hidden = true;
    colorHistPanel.setAttribute("aria-hidden", "true");
    colorThresholdStatus.textContent = "";
    colorContinuousWrap.hidden = false;
    colorDiscreteWrap.hidden = true;
    colorDiscreteWrap.classList.remove("cryo-color-discrete-wrap--show");
    colorDiscreteWrap.classList.remove("cryo-cc-discrete-wrap--show");
    colorDiscreteSwitches.innerHTML = "";
    colorDiscreteWrap.classList.remove("cryo-discrete-legend--collapsed");
    syncDiscreteInvertSelectionButton();
    syncParticleExplorerRowExpandForColorHist();
  }

  function discreteCategoryKeyFromCustomRow(cdrow) {
    var row = plotlyDataRowAsArray(cdrow);
    if (row.length < 3) return "__na__";
    var v = row[2];
    if (v == null || v === "") return "__na__";
    if (typeof v === "number" && !isFinite(v)) return "__na__";
    return String(v);
  }

  function syncDiscreteInvertSelectionButton() {
    var inputs = colorDiscreteSwitches.querySelectorAll("input[type=\"checkbox\"]");
    var anyChecked = false;
    for (var sx = 0; sx < inputs.length; sx++) {
      if (inputs[sx].checked) {
        anyChecked = true;
        break;
      }
    }
    if (!anyChecked) {
      btnDiscreteInvertSelection.disabled = true;
      btnDiscreteInvertSelection.textContent = "no selection made!";
      return;
    }
    btnDiscreteInvertSelection.disabled = false;
    btnDiscreteInvertSelection.textContent = "Invert selection";
  }

  function explorerApplyDiscreteMarkerColoursFromOverrides() {
    if (!gd.data || !gd.data[0] || scatterTraceColorMode() !== "discrete") return;
    var tr = gd.data[0];
    var cd = tr.customdata || [];
    var mcSrc = tr.marker && tr.marker.color ? tr.marker.color : null;
    var cdLen = customdataLength(cd);
    if (!cdLen || !isPlotlyArray(mcSrc) || plotlyArrayLength(mcSrc) !== cdLen) return;
    var mc = PLOTLY.slice(mcSrc);
    var changed = false;
    for (var pi = 0; pi < cdLen; pi++) {
      var pk = discreteCategoryKeyFromCustomRow(PLOTLY.rowAt(cd, pi));
      var cand = explorerDiscreteLabelColors[String(pk)];
      var hx =
        cand
          ? CryoColorCovariateLegend.normalizeDiscreteLegendHex(String(cand))
          : "";
      if (hx && mc[pi] !== hx) {
        mc[pi] = hx;
        changed = true;
      }
    }
    if (!changed) return;
    try {
      Plotly.restyle(gd, { "marker.color": [mc] }, [0]);
    } catch (re0) { /* ignore */ }
    explorerMontageReloadAfterDiscretePaletteEdit();
  }

  function explorerMontageReloadAfterDiscretePaletteEdit() {
    if (!lastMontageRows || !lastMontageRows.length) return;
    var items = [];
    for (var mm = 0; mm < lastMontageRows.length; mm++) {
      var mw = montageItemForRow(lastMontageRows[mm]);
      if (mw) items.push(mw);
    }
    if (items.length) updateMontage(items);
  }

  function explorerLegendContextData() {
    if (!gd.data || !gd.data[0] || !sc.value || sc.value === "none") return {};
    if (scatterTraceColorMode() === "discrete") {
      var meta = gd.layout && gd.layout.meta;
      var datasetCounts = (meta && meta.cdrgn_discrete_category_counts) || {};
      var cd = gd.data[0].customdata || [];
      var markerColors = (gd.data[0].marker && gd.data[0].marker.color) || null;
      var colorByKey = {};
      var tracedCountByKey = {};
      var len = customdataLength(cd);
      for (var i = 0; i < len; i++) {
        var fk = discreteCategoryKeyFromCustomRow(PLOTLY.rowAt(cd, i));
        tracedCountByKey[fk] = (tracedCountByKey[fk] || 0) + 1;
        if (!colorByKey[fk] && isPlotlyArray(markerColors)) {
          var cval = PLOTLY.valueAt(markerColors, i);
          if (typeof cval === "string" && /^#/.test(cval)) colorByKey[fk] = cval;
        }
      }
      var keyUnion = {};
      var kk;
      for (kk in datasetCounts) {
        if (Object.prototype.hasOwnProperty.call(datasetCounts, kk)) keyUnion[kk] = true;
      }
      for (kk in tracedCountByKey) {
        if (Object.prototype.hasOwnProperty.call(tracedCountByKey, kk)) keyUnion[kk] = true;
      }
      var allKeys = Object.keys(keyUnion);
      var sortFn =
        CryoColorCovariateLegend.sortDiscreteKeys ||
        function (keys) {
          return keys.slice().sort();
        };
      var sortedKeys = sortFn(allKeys);
      var cats = [];
      for (var j = 0; j < sortedKeys.length; j++) {
        var k = sortedKeys[j];
        var cnt =
          datasetCounts[k] != null
            ? Number(datasetCounts[k])
            : tracedCountByKey[k] || 0;
        var colHx = colorByKey[k];
        var ovh = explorerDiscreteLabelColors[String(k)];
        if (ovh) colHx = String(ovh);
        cats.push({ key: k, color: colHx || "#aab4bf", count: cnt });
      }
      return {mode: "discrete", categories: cats};
    }
    return {
      mode: "continuous",
      values: currentColorValueItems().map(function(item) { return item.value; })
    };
  }

  function setExplorerLegendDiscreteKeysForSelection() {
    if (!explorerColorLegend || !gd.data || !gd.data[0] || scatterTraceColorMode() !== "discrete") return;
    var cd = gd.data[0].customdata || [];
    var sel = new Set(saveSelectionRows || []);
    var keyToRows = new Map();
    var len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var k = discreteCategoryKeyFromCustomRow(PLOTLY.rowAt(cd, i));
      var row = PLOTLY.rowValue(cd, i, 1);
      if (!keyToRows.has(k)) keyToRows.set(k, []);
      keyToRows.get(k).push(row);
    }
    var checkedKeys = [];
    keyToRows.forEach(function(rows, key) {
      if (rows.length && rows.every(function(r) { return sel.has(r); })) checkedKeys.push(key);
    });
    explorerColorLegend.setDiscreteCheckedKeys(checkedKeys);
  }

  function applyExplorerDiscreteFilter(filter) {
    if (!gd.data || !gd.data[0] || scatterTraceColorMode() !== "discrete") return;
    var keys = filter && Array.isArray(filter.keys) ? filter.keys : [];
    var keySet = new Set(keys.map(function(k) { return String(k); }));
    clearScatterGeometricSelectionSuppressed();
    colorThresholdLevel = null;
    colorThresholdRange = null;
    colorThresholdColorCol = null;
    colorThresholdStatus.textContent = "";
    if (!keySet.size) {
      applyRowsSelection([], "Discrete");
      return;
    }
    var cd = gd.data[0].customdata || [];
    var rows = [];
    var len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var k = discreteCategoryKeyFromCustomRow(PLOTLY.rowAt(cd, i));
      if (keySet.has(k)) rows.push(PLOTLY.rowValue(cd, i, 1));
    }
    applyRowsSelection(rows, "Discrete");
    setExplorerLegendDiscreteKeysForSelection();
  }

  function applyExplorerContinuousFilter(filter) {
    var items = currentColorValueItems();
    if (!filter || !items.length) return;
    cancelLassoSelectionDebounce();
    if (explorerColorLegend) explorerColorLegend.setDiscreteCheckedKeys([]);
    clearScatterGeometricSelectionSuppressed();
    var body = {column: sc.value};
    var fallbackRows;
    if (filter.kind === "threshold") {
      var level = Number(filter.level);
      if (!isFinite(level)) return;
      colorThresholdLevel = level;
      colorThresholdRange = null;
      colorThresholdColorCol = sc.value;
      body.level = level;
      body.use_max = !!filter.use_max;
      colorThresholdBoxTicked = body.use_max;
      fallbackRows = function() {
        return rowsMatchingColorThresholdFromTrace(items, level, !!filter.use_max);
      };
    } else if (filter.kind === "range") {
      var lo = Number(filter.range_min);
      var hi = Number(filter.range_max);
      if (!isFinite(lo) || !isFinite(hi)) return;
      var loN = Math.min(lo, hi);
      var hiN = Math.max(lo, hi);
      colorThresholdLevel = null;
      colorThresholdRange = {lo: loN, hi: hiN};
      colorThresholdColorCol = sc.value;
      body.range_min = loN;
      body.range_max = hiN;
      body.invert_range = !!filter.invert_range;
      colorThresholdBoxTicked = body.invert_range;
      fallbackRows = function() {
        return rowsMatchingColorRangeFromTrace(items, loN, hiN, !!filter.invert_range);
      };
    } else {
      return;
    }
    syncColorHistModeCheckboxCaption();
    var isCurrent = latestFilterRequest("threshold");
    function stillSelected() {
      return isCurrent() && sc.value === body.column && colorThresholdColorCol === body.column;
    }
    window.CryoDashboardRequests.postJson(pageCfg.urls.apiCovariateThresholdRows, body)
      .then(function(res) {
        if (!stillSelected()) return;
        var rows = (res.ok && res.j && Array.isArray(res.j.rows)) ? res.j.rows : fallbackRows();
        applyRowsSelection(rows, "Color threshold");
      })
      .catch(function() {
        if (!stillSelected()) return;
        applyRowsSelection(fallbackRows(), "Color threshold");
      });
  }


// Particle explorer inline script fragment (colour legend + montage + volumes).
  function handleExplorerLegendFilter(filter) {
    if (!filter) return;
    if (filter.kind === "discrete") {
      applyExplorerDiscreteFilter(filter);
    } else {
      applyExplorerContinuousFilter(filter);
    }
  }

  function onExplorerContinuousHistogramLayout() {
    syncParticleExplorerRowExpandForColorHist();
  }

  function syncColorCovariateSidePanel() {
    if (!plotHasScatterData() || !sc.value || sc.value === "none") {
      hideColorHistogram();
      return;
    }
    if (explorerColorLegend) {
      explorerColorLegend.refresh().then(function() {
        if (explorerColorLegend) {
          explorerColorLegend.syncThresholdMirrorFromHost({
            thresholdCol: sc.value,
            level: colorThresholdLevel,
            range: colorThresholdRange,
            useMaxChecked: colorThresholdBoxTicked
          });
        }
      }).catch(function() { /* refresh failed */ });
    }
    syncParticleExplorerRowExpandForColorHist();
  }

  function colorHistContinuousRangeModeActive() {
    return colorThresholdRange != null && colorThresholdColorCol === sc.value;
  }

  /** One shared checkbox: threshold mode → “use as maximum (≤)”; range mode → invert outside range. */
  function syncColorHistModeCheckboxCaption() {
    var rangeMode = colorHistContinuousRangeModeActive();
    colorHistModeCheckCaption.textContent = rangeMode
      ? "Invert range selection"
      : "Use as maximum (≤)";
    if (colorHistModeCheckWasRange !== rangeMode) {
      colorHistModeCheck.checked = false;
    }
    colorHistModeCheckWasRange = rangeMode;
  }

  /**
   * Lasso/box selection invalidates color-threshold mode. Drop the threshold guide
   * and status text without rebuilding the violin (avoids O(n log n) histogram work).
   */
  function clearColorHistogramThresholdForGeometricSelection() {
    colorThresholdLevel = null;
    colorThresholdRange = null;
    colorThresholdColorCol = null;
    if (explorerColorLegend) explorerColorLegend.clearThreshold();
    colorThresholdStatus.textContent = "";
    syncColorHistModeCheckboxCaption();
    if (explorerColorLegend) explorerColorLegend.setDiscreteCheckedKeys([]);
  }

  function plotlyAt(arr, idx) {
    return PLOTLY.valueAt(arr, idx);
  }

  function scatterPlotCustomdata() {
    if (!gd.data || !gd.data[0]) return null;
    return (gd._fullData && gd._fullData[0] && gd._fullData[0].customdata)
      || gd.data[0].customdata
      || null;
  }

  function traceCustomdataColorDisp(ti) {
    var cd = scatterPlotCustomdata();
    var len = plotlyArrayLength(cd);
    if (!cd || ti < 0 || ti >= len) return null;
    var row = plotlyDataRowAsArray(PLOTLY.rowAt(cd, ti));
    if (row.length > 2 && row[2] != null && row[2] !== "") return row[2];
    return null;
  }

  /** Parse #rgb / #rrggbb → {r,g,b} or null. */
  function parseMarkerHexRgb(hex) {
    if (typeof hex !== "string") return null;
    var h = hex.trim();
    if (h.charAt(0) !== "#") return null;
    h = h.slice(1);
    var r;
    var g;
    var b;
    if (h.length === 3) {
      r = parseInt(h.charAt(0) + h.charAt(0), 16);
      g = parseInt(h.charAt(1) + h.charAt(1), 16);
      b = parseInt(h.charAt(2) + h.charAt(2), 16);
    } else if (h.length === 6) {
      r = parseInt(h.slice(0, 2), 16);
      g = parseInt(h.slice(2, 4), 16);
      b = parseInt(h.slice(4, 6), 16);
    } else {
      return null;
    }
    if (!isFinite(r) || !isFinite(g) || !isFinite(b)) return null;
    return { r: r, g: g, b: b };
  }

  /**
   * k-means / discrete ChimeraX colors: lightly pastel cell fill (small blend toward white)
   * plus a darker saturated tint for the covariate line so it stays readable on the chip.
   */
  function discreteLabelMontageStyles(hex) {
    var rgb = parseMarkerHexRgb(hex);
    if (!rgb) return { bg: "", covarColor: "" };
    var r = rgb.r;
    var g = rgb.g;
    var b = rgb.b;
    var towardWhite = 0.3;
    var rf = Math.round(r * (1 - towardWhite) + 255 * towardWhite);
    var gf = Math.round(g * (1 - towardWhite) + 255 * towardWhite);
    var bf = Math.round(b * (1 - towardWhite) + 255 * towardWhite);
    rf = Math.max(0, Math.min(255, rf));
    gf = Math.max(0, Math.min(255, gf));
    bf = Math.max(0, Math.min(255, bf));
    var textDim = 0.46;
    var rt = Math.max(0, Math.min(255, Math.round(r * textDim)));
    var gt = Math.max(0, Math.min(255, Math.round(g * textDim)));
    var bt = Math.max(0, Math.min(255, Math.round(b * textDim)));
    return {
      bg: "rgb(" + rf + "," + gf + "," + bf + ")",
      covarColor: "rgb(" + rt + "," + gt + "," + bt + ")"
    };
  }

  /** Parse ``rgb(r, g, b)`` from a CSS colour string. */
  function parseRgbCssTriplet(css) {
    var m = String(css || "").trim().match(/^rgb\s*\(\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)\s*$/i);
    if (!m) return null;
    return { r: +m[1], g: +m[2], b: +m[3] };
  }

  /** Pastel cell fill + readable annotation tints from a continuous-palette sample (same blend as discrete). */
  function continuousMontageStylesFromT(t) {
    var css = covariateScaleCSS(t);
    var rgb = parseRgbCssTriplet(css);
    if (!rgb) return { bg: css, covarColor: "", borderCss: css, idxColor: "" };
    var r = rgb.r;
    var g = rgb.g;
    var b = rgb.b;
    var towardWhite = 0.3;
    var rf = Math.round(r * (1 - towardWhite) + 255 * towardWhite);
    var gf = Math.round(g * (1 - towardWhite) + 255 * towardWhite);
    var bf = Math.round(b * (1 - towardWhite) + 255 * towardWhite);
    rf = Math.max(0, Math.min(255, rf));
    gf = Math.max(0, Math.min(255, gf));
    bf = Math.max(0, Math.min(255, bf));
    var textDim = 0.46;
    var rt = Math.max(0, Math.min(255, Math.round(r * textDim)));
    var gt = Math.max(0, Math.min(255, Math.round(g * textDim)));
    var bt = Math.max(0, Math.min(255, Math.round(b * textDim)));
    var cov = "rgb(" + rt + "," + gt + "," + bt + ")";
    return {
      bg: "rgb(" + rf + "," + gf + "," + bf + ")",
      covarColor: cov,
      borderCss: css,
      idxColor: cov
    };
  }

  function discreteMontageSortKey(ti) {
    var d = traceCustomdataColorDisp(ti);
    if (d == null) return { n: NaN, s: "" };
    if (typeof d === "number" && isFinite(d)) return { n: d, s: String(d) };
    var sn = String(d);
    var pn = parseFloat(sn);
    if (sn !== "" && isFinite(pn) && String(pn) === sn) return { n: pn, s: sn };
    return { n: NaN, s: sn };
  }

  /** Covariate colour for montage card border + scatter grid-letter marker outline (CSS colour string). */
  function montageCovariateBorderCss(ti, colorMode, markerColors, cmin, cmax) {
    var mcLen = plotlyArrayLength(markerColors);
    if (!isPlotlyArray(markerColors) || ti < 0 || ti >= mcLen) return ACCENT;
    if (colorMode === "discrete") {
      var hx = plotlyAt(markerColors, ti);
      return typeof hx === "string" && hx.charAt(0) === "#" ? hx : String(hx || ACCENT);
    }
    var val = plotlyAt(markerColors, ti);
    var t = cmax > cmin && typeof val === "number" && isFinite(val)
      ? (val - cmin) / (cmax - cmin)
      : 0.5;
    return covariateScaleCSS(t);
  }

  /**
   * Grid-letter scatter overlay (trace 1): constant marker opacity; selection is shown only by filled vs hollow
   * markers; each point keeps a white marker ring; fill reflects covariate / selection.
   * When no selection exists yet, every annotated grid point is drawn filled (same as “in selection”).
   * (cryo-grid-highlight-marker-policy)
   */
  var GRID_HIGHLIGHT_CLEAR_FILL = "rgba(0,0,0,0)";
  var GRID_HIGHLIGHT_LINE_WIDTH = 2.5;
  /** White ring around grid-letter marker circles (fill still reflects covariate / selection). */
  var GRID_HIGHLIGHT_MARKER_LINE_COLOR = "#ffffff";
  var GRID_HIGHLIGHT_MARKER_OPACITY = 0.53;
  /** Grid letters on the scatter plot (HTML overlay + Plotly trace) are always white. */
  var GRID_HIGHLIGHT_TEXT_COLOR = "#ffffff";
  var gridLetterGlyphsOverlayEl = document.getElementById("scatter-grid-letter-glyphs-overlay");
  var gridLetterGlyphHookWired = false;

  /**
   * Keep grid-letter trace (index 1) from inheriting scattergl selection dimming when trace 0 has
   * ``selectedpoints`` — use SVG scatter + explicit ``unselected`` opacities (cryo-grid-highlight-no-dim).
   */
  /** Image grid row count for highlight sizing (1–8). */
  function gridHighlightRowsForSizing(gridSz) {
    var n = parseInt(gridSz, 10);
    if (!isFinite(n) || n < 1) n = 1;
    if (n > 8) n = 8;
    return n;
  }

  /** Marker diameter: 24 at 1×1, −1 per row (17 at 8×8). */
  function gridHighlightMarkerSizePx(gridSz) {
    return 25 - gridHighlightRowsForSizing(gridSz);
  }

  /** Plot letter size: 16 at 1×1, −1 per row (9 at 8×8). */
  function gridHighlightTextSizePx(gridSz) {
    return 17 - gridHighlightRowsForSizing(gridSz);
  }

  function explorerDataToPlotStackXY(dataX, dataY) {
    var fl = gd._fullLayout;
    if (!fl || !fl.xaxis || !fl.yaxis) return null;
    var plotArea = gd.querySelector(".nsewdrag");
    if (!plotArea) return null;
    var plotRect = plotArea.getBoundingClientRect();
    var stackEl = gridLetterGlyphsOverlayEl.parentElement;
    if (!stackEl) return null;
    var stackRect = stackEl.getBoundingClientRect();
    var xr = fl.xaxis.range;
    var yr = fl.yaxis.range;
    if (!xr || xr.length < 2 || !yr || yr.length < 2) return null;
    if (xr[1] === xr[0] || yr[1] === yr[0]) return null;
    var fracX = (dataX - xr[0]) / (xr[1] - xr[0]);
    var fracY = (yr[1] - dataY) / (yr[1] - yr[0]);
    return [
      plotRect.left - stackRect.left + fracX * plotRect.width,
      plotRect.top - stackRect.top + fracY * plotRect.height
    ];
  }

  function clearGridLetterGlyphOverlay() {
    gridLetterGlyphsOverlayEl.innerHTML = "";
  }

  function syncGridLetterGlyphOverlay() {
    clearGridLetterGlyphOverlay();
    if (!gd._fullLayout || !showGridHighlightsOnPlot()) {
      gridLetterGlyphsOverlayEl.setAttribute("aria-hidden", "true");
      return;
    }
    var tr = gd.data && gd.data[1];
    var trXLen = plotlyArrayLength(tr && tr.x);
    if (!tr || !isPlotlyArray(tr.x) || !trXLen) {
      gridLetterGlyphsOverlayEl.setAttribute("aria-hidden", "true");
      return;
    }
    gridLetterGlyphsOverlayEl.setAttribute("aria-hidden", "false");
    var fontSize = gridHighlightTextSizePx(gridSize);
    if (tr.textfont && typeof tr.textfont.size === "number" && isFinite(tr.textfont.size)) {
      fontSize = tr.textfont.size;
    }
    var fontFamily = (tr.textfont && tr.textfont.family)
      ? String(tr.textfont.family)
      : "Georgia, 'Times New Roman', serif";
    for (var gi = 0; gi < trXLen; gi++) {
      var lab = "";
      if (isPlotlyArray(tr.text) && PLOTLY.valueAt(tr.text, gi) != null) {
        lab = String(PLOTLY.valueAt(tr.text, gi));
      } else if (gi < labels.length) {
        lab = String(labels[gi]);
      }
      if (!lab) continue;
      var pt = explorerDataToPlotStackXY(
        PLOTLY.valueAt(tr.x, gi),
        PLOTLY.valueAt(tr.y, gi)
      );
      if (!pt) continue;
      var glyph = document.createElement("span");
      glyph.className = "cryo-explorer-grid-letter-glyph";
      glyph.style.left = pt[0].toFixed(2) + "px";
      glyph.style.top = pt[1].toFixed(2) + "px";
      glyph.style.fontSize = fontSize + "px";
      glyph.style.fontFamily = fontFamily;
      glyph.style.color = GRID_HIGHLIGHT_TEXT_COLOR;
      glyph.textContent = lab;
      gridLetterGlyphsOverlayEl.appendChild(glyph);
    }
  }

  function wireGridLetterGlyphOverlayHook() {
    if (gridLetterGlyphHookWired) return;
    gridLetterGlyphHookWired = true;
    gd.on("plotly_afterplot", syncGridLetterGlyphOverlay);
    gd.on("plotly_relayout", syncGridLetterGlyphOverlay);
  }

  function stampHighlightTraceAntiDim(restyleData) {
    if (!restyleData) return;
    restyleData.selectedpoints = [null];
    restyleData["unselected.marker.opacity"] = [1];
    restyleData["unselected.textfont.opacity"] = [1];
  }

  /* The nudge below is a full redraw of the scatter (it restyles ``type``). It is needed
     after a selection restyle or a selection / shape relayout, which can leave the SVG
     highlight trace dimmed; a call that follows nothing of the kind since the last full
     draw would redraw every point for no visible change, so it is skipped. */
  var highlightNudgePending = false;

  function markHighlightNudgeNeeded() {
    highlightNudgePending = true;
  }

  function nudgeHighlightTraceAfterScatterglSelectRestyle() {
    if (!highlightTraceAdded || !gd.data || gd.data.length < 2) return;
    if (!highlightNudgePending) return;
    highlightNudgePending = false;
    try {
      Plotly.restyle(
        gd,
        {
          type: "scatter",
          selectedpoints: [null],
          "unselected.marker.opacity": [1],
          "unselected.textfont.opacity": [1]
        },
        [1]
      );
    } catch (e) {
      try {
        Plotly.restyle(
          gd,
          {
            selectedpoints: [null],
            "unselected.marker.opacity": [1],
            "unselected.textfont.opacity": [1]
          },
          [1]
        );
      } catch (e2) { /* ignore */ }
    }
  }

  function appendGridHighlightMarkerRestyle(
    restyleData,
    nbs,
    hasColor,
    colorMode,
    markerColors,
    cmin,
    cmax
  ) {
    var selRows = saveSelectionRows || [];
    var treatAllGridPointsAsSelected = !selRows.length;
    var selSet = null;
    if (!treatAllGridPointsAsSelected) {
      selSet = new Set();
      for (var sri = 0; sri < selRows.length; sri++) {
        var sn = Number(selRows[sri]);
        if (isFinite(sn)) selSet.add(sn);
      }
      if (!selSet.size) selSet = null;
    }
    var treatAll = !selSet;
    var fillColors = [];
    var lineColors = [];
    var textFontColors = [];
    var multiGeom = committedScatterRegions && committedScatterRegions.length >= 2;
    for (var hk = 0; hk < nbs.length; hk++) {
      var tiH = nbs[hk].ti;
      var rowH = nbs[hk].row;
      var rowN = Number(rowH);
      var inSel = treatAll || (isFinite(rowN) && selSet.has(rowN));
      var rIdxgeom = (!hasColor && multiGeom) ? selectionRegionIndexForRow(rowH) : -1;
      lineColors.push(GRID_HIGHLIGHT_MARKER_LINE_COLOR);
      if (!hasColor) {
        if (multiGeom && rIdxgeom >= 0) {
          var stRg = selectionRegionMontageStyles(rIdxgeom);
          fillColors.push(inSel ? stRg.bg : GRID_HIGHLIGHT_CLEAR_FILL);
          textFontColors.push(GRID_HIGHLIGHT_TEXT_COLOR);
        } else if (multiGeom && rIdxgeom < 0) {
          fillColors.push(GRID_HIGHLIGHT_CLEAR_FILL);
          textFontColors.push(GRID_HIGHLIGHT_TEXT_COLOR);
        } else {
          fillColors.push(inSel ? ACCENT : GRID_HIGHLIGHT_CLEAR_FILL);
          textFontColors.push(GRID_HIGHLIGHT_TEXT_COLOR);
        }
      } else if (colorMode === "discrete") {
        fillColors.push(inSel ? String(plotlyAt(markerColors, tiH)) : GRID_HIGHLIGHT_CLEAR_FILL);
        textFontColors.push(GRID_HIGHLIGHT_TEXT_COLOR);
      } else {
        fillColors.push(
          inSel ? montageCovariateBorderCss(tiH, colorMode, markerColors, cmin, cmax) : GRID_HIGHLIGHT_CLEAR_FILL
        );
        textFontColors.push(GRID_HIGHLIGHT_TEXT_COLOR);
      }
    }
    restyleData["marker.color"] = [fillColors];
    restyleData["marker.line.color"] = [lineColors];
    restyleData["marker.line.width"] = [GRID_HIGHLIGHT_LINE_WIDTH];
    restyleData["marker.size"] = [gridHighlightMarkerSizePx(gridSize)];
    restyleData["marker.opacity"] = [GRID_HIGHLIGHT_MARKER_OPACITY];
    restyleData["textfont.size"] = [gridHighlightTextSizePx(gridSize)];
    restyleData["textfont.color"] = [textFontColors];
    stampHighlightTraceAntiDim(restyleData);
  }

  function montageItemsFromLastRows() {
    var out = [];
    if (!lastMontageRows || !lastMontageRows.length) return out;
    for (var li = 0; li < lastMontageRows.length; li++) {
      var it = montageItemForRow(lastMontageRows[li]);
      if (it) out.push(it);
    }
    return out;
  }

  /**
   * After lasso/threshold selection changes without replacing montage rows, keep grid-letter marker fill/hollow
   * state in sync with ``saveSelectionRows``.
   */
  function refreshGridHighlightMarkerStylesFromLastRows() {
    if (!showGridHighlightsOnPlot()) return;
    if (!highlightTraceAdded || !gd.data || !gd.data[0] || !gd.data[1]) return;
    var items = montageItemsFromLastRows();
    if (!items.length) return;
    var markerColors = gd.data[0].marker ? gd.data[0].marker.color : null;
    var colorCol = sc.value;
    var hasColor = colorCol !== "none" && isPlotlyArray(markerColors);
    var colorMode = hasColor ? scatterTraceColorMode() : "continuous";
    var cmin = Infinity;
    var cmax = -Infinity;
    if (hasColor && colorMode === "continuous") {
      var mcLen = plotlyArrayLength(markerColors);
      for (var ci = 0; ci < mcLen; ci++) {
        var vci = plotlyAt(markerColors, ci);
        if (typeof vci === "number" && isFinite(vci)) {
          if (vci < cmin) cmin = vci;
          if (vci > cmax) cmax = vci;
        }
      }
    }
    var patch = {};
    appendGridHighlightMarkerRestyle(patch, items, hasColor, colorMode, markerColors, cmin, cmax);
    queueHighlightRestyle(patch);
  }

  // row (plot_df row index) → trace index lookup for the current scatter load.
  // This removes repeated O(N) scans during selection + geometry bucketing.
  var rowToTraceIndexMap = null;

  function buildTraceMap() {
    if (!gd.data || !gd.data[0]) return;
    var trace = gd.data[0];
    var cd = (gd._fullData && gd._fullData[0] && gd._fullData[0].customdata)
      || trace.customdata;
    if (!cd) return;
    rowToTraceIndexMap = new Map();
    var tm = [];
    var hasPreloaded = !!preloaded;
    var len = plotlyArrayLength(trace.x);
    if (!len) len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var rowData = PLOTLY.rowAt(cd, i);
      if (!rowData.length) continue;
      var row = rowData[1];
      var rowN = Number(row);
      if (isFinite(rowN)) rowToTraceIndexMap.set(rowN, i);
      if (hasPreloaded) {
        // Check for row in both original form and as string/number
        var rowKey = preloaded.rows.has(row) ? row : (preloaded.rows.has(String(row)) ? String(row) : (preloaded.rows.has(rowN) ? rowN : null));
        if (rowKey !== null) {
          tm.push({ti: i, src: preloaded.rowToSrc.get(rowKey) || preloaded.rowToSrc.get(row) || preloaded.rowToSrc.get(String(row)) || preloaded.rowToSrc.get(rowN) || "", row: rowN});
        }
      }
    }
    if (hasPreloaded) {
      preloaded.traceMap = tm;
      syncMontageResampleFromCacheButton();
    }
  }

  /** Montage chip border: top stays thin; left, right, and bottom 50% thicker (3px vs 2px). */
  function setMontageCellSelectionBorderStyle(cellEl, colorCss) {
    cellEl.style.boxSizing = "border-box";
    cellEl.style.borderStyle = "solid";
    cellEl.style.borderColor = colorCss;
    cellEl.style.borderWidth = "2px 3px 3px 3px";
  }

  /**
   * Pick up to ``want`` cached scatter points: shuffle selected-in-cache first, then pad from the
   * rest of the cache so the grid stays full when the selection has fewer cached thumbnails.
   */
  function pickMontageItemsSelectionFirstFromCache(want) {
    if (!preloaded || !preloaded.traceMap || !preloaded.traceMap.length) return [];
    var w = Math.floor(Number(want));
    if (!isFinite(w) || w < 1) w = neighborK;
    w = Math.min(w, neighborK, preloaded.traceMap.length);
    var tm = preloaded.traceMap;
    var rowSet = null;
    if (saveSelectionRows && saveSelectionRows.length) {
      rowSet = new Set();
      for (var rs = 0; rs < saveSelectionRows.length; rs++) {
        var rsn = Number(saveSelectionRows[rs]);
        if (isFinite(rsn)) rowSet.add(rsn);
      }
      if (!rowSet.size) rowSet = null;
    }
    var primary = [];
    if (rowSet && rowSet.size) {
      for (var pi = 0; pi < tm.length; pi++) {
        var rtm = Number(tm[pi].row);
        if (isFinite(rtm) && rowSet.has(rtm)) primary.push(tm[pi]);
      }
      shuffleInPlace(primary);
    }
    var out = [];
    var seen = new Set();
    for (var a = 0; a < primary.length && out.length < w; a++) {
      var rpa = Number(primary[a].row);
      if (!isFinite(rpa) || seen.has(rpa)) continue;
      seen.add(rpa);
      out.push(primary[a]);
    }
    if (out.length < w) {
      var fallback = tm.slice();
      shuffleInPlace(fallback);
      for (var b = 0; b < fallback.length && out.length < w; b++) {
        var rfb = Number(fallback[b].row);
        if (!isFinite(rfb) || seen.has(rfb)) continue;
        seen.add(rfb);
        out.push(fallback[b]);
      }
    }
    return out;
  }

  /**
   * Keep existing montage items (e.g. after axis reload) and top up to ``want`` using the same
   * selection-first + cache-fill rule, without duplicating rows already in ``haveItems``.
   */
  function completeMontageItemsSelectionFirstPartial(haveItems, want) {
    if (!preloaded || !preloaded.traceMap) return (haveItems || []).slice();
    want = Math.min(Math.floor(Number(want)) || neighborK, neighborK, preloaded.traceMap.length);
    var out = (haveItems || []).slice();
    var seen = new Set();
    for (var u = 0; u < out.length; u++) {
      var ru = Number(out[u].row);
      if (isFinite(ru)) seen.add(ru);
    }
    var rowSet = null;
    if (saveSelectionRows && saveSelectionRows.length) {
      rowSet = new Set();
      for (var rs2 = 0; rs2 < saveSelectionRows.length; rs2++) {
        var rsn2 = Number(saveSelectionRows[rs2]);
        if (isFinite(rsn2)) rowSet.add(rsn2);
      }
      if (!rowSet.size) rowSet = null;
    }
    var primary = [];
    if (rowSet && rowSet.size) {
      for (var pi = 0; pi < preloaded.traceMap.length; pi++) {
        var it = preloaded.traceMap[pi];
        var rIt = Number(it.row);
        if (isFinite(rIt) && rowSet.has(rIt) && !seen.has(rIt)) primary.push(it);
      }
      shuffleInPlace(primary);
    }
    for (var a = 0; a < primary.length && out.length < want; a++) {
      var rpa2 = Number(primary[a].row);
      if (!isFinite(rpa2)) continue;
      seen.add(rpa2);
      out.push(primary[a]);
    }
    if (out.length < want) {
      var rest = [];
      for (var ri = 0; ri < preloaded.traceMap.length; ri++) {
        var it2 = preloaded.traceMap[ri];
        var r2n = Number(it2.row);
        if (!isFinite(r2n) || seen.has(r2n)) continue;
        rest.push(it2);
      }
      shuffleInPlace(rest);
      for (var b = 0; b < rest.length && out.length < want; b++) {
        var rbn = Number(rest[b].row);
        if (!isFinite(rbn)) continue;
        seen.add(rbn);
        out.push(rest[b]);
      }
    }
    return out;
  }

  function montageResampleSuppressed() {
    return Date.now() < suppressMontageResampleUntil;
  }

  function armMontageResampleSuppress(extraMs) {
    var ms = extraMs != null ? Number(extraMs) : 0;
    if (!isFinite(ms) || ms < 0) ms = 0;
    suppressMontageResampleUntil = Math.max(suppressMontageResampleUntil, Date.now() + ms);
  }

  function showRandomPreloaded() {
    if (montageResampleSuppressed()) return;
    if (!preloaded || !preloaded.traceMap) return;
    var items = pickMontageItemsSelectionFirstFromCache(neighborK);
    if (!items.length) return;
    updateMontage(items);
  }

  function updateMontage(nbs) {
    if (montageResampleSuppressed()) return;
    nbs = nbs.slice();
    if (!showGridHighlightsEnabled()) {
      updateMontageOrdered([]);
      return;
    }
    var markerColors = gd.data && gd.data[0] && gd.data[0].marker ? gd.data[0].marker.color : null;
    var colorCol = sc.value;
    var hasColor = colorCol !== "none" && isPlotlyArray(markerColors);
    var colorMode = hasColor ? scatterTraceColorMode() : "continuous";
    if (hasColor && colorMode === "discrete") {
      nbs = nbs.slice().sort(function(a, b) {
        var ka = discreteMontageSortKey(a.ti);
        var kb = discreteMontageSortKey(b.ti);
        if (isFinite(ka.n) && isFinite(kb.n) && ka.n !== kb.n) return ka.n - kb.n;
        if (ka.s !== kb.s) return ka.s < kb.s ? -1 : ka.s > kb.s ? 1 : 0;
        return a.row - b.row;
      });
    } else if (
      !hasColor &&
      committedScatterRegions.length > 1 &&
      imagesViewEnabled &&
      preloaded &&
      preloaded.traceMap
    ) {
      nbs = nbs.slice().sort(function(a, b) {
        var ra = selectionRegionIndexForRow(a.row);
        var rb = selectionRegionIndexForRow(b.row);
        if (ra !== rb) return ra - rb;
        return a.row - b.row;
      });
    } else if (hasColor) {
      nbs = nbs.slice().sort(function(a, b) {
        return plotlyAt(markerColors, a.ti) - plotlyAt(markerColors, b.ti);
      });
    } else {
      var xs = gd.data && gd.data[0] ? gd.data[0].x : null;
      nbs = nbs.slice().sort(function(a, b) {
        var ax = xs ? (PLOTLY.valueAt(xs, a.ti) || 0) : 0;
        var bx = xs ? (PLOTLY.valueAt(xs, b.ti) || 0) : 0;
        if (ax !== bx) return ax - bx;
        return a.row - b.row;
      });
    }
    updateMontageOrdered(nbs);
  }

  /** Paint montage cells in caller order (no covariate / region re-sort). */
  function montageCellStyleContext() {
    var colorCol = sc.value;
    var colorColLabel = covariateDisplayMap[colorCol] || colorCol;
    var markerColors = gd.data && gd.data[0] && gd.data[0].marker ? gd.data[0].marker.color : null;
    var hasColor = colorCol !== "none" && isPlotlyArray(markerColors);
    var colorMode = hasColor ? scatterTraceColorMode() : "continuous";
    var cmin = Infinity;
    var cmax = -Infinity;
    if (hasColor && colorMode === "continuous") {
      var mcLen = plotlyArrayLength(markerColors);
      for (var ci = 0; ci < mcLen; ci++) {
        var vci = plotlyAt(markerColors, ci);
        if (typeof vci === "number" && isFinite(vci)) {
          if (vci < cmin) cmin = vci;
          if (vci > cmax) cmax = vci;
        }
      }
    }
    var selMem = null;
    if (saveSelectionRows && saveSelectionRows.length) {
      selMem = new Set();
      for (var sm = 0; sm < saveSelectionRows.length; sm++) {
        var snm = Number(saveSelectionRows[sm]);
        if (isFinite(snm)) selMem.add(snm);
      }
      if (!selMem.size) selMem = null;
    }
    return {
      colorCol: colorCol,
      colorColLabel: colorColLabel,
      markerColors: markerColors,
      hasColor: hasColor,
      colorMode: colorMode,
      cmin: cmin,
      cmax: cmax,
      selMem: selMem
    };
  }

  function clearMontageCellAtIndex(i) {
    if (i < 0 || i >= montageCells.length) return;
    montageCells[i].img.src = "";
    montageCells[i].img.style.opacity = "";
    montageCells[i].row = null;
    montageCells[i].lowestDoseSrc = "";
    if (montageCells[i].nav) montageCells[i].nav.hidden = true;
    if (montageCells[i].tiltLabel) montageCells[i].tiltLabel.textContent = "";
    montageCells[i].idx.textContent = "";
    montageCells[i].idx.style.color = "";
    montageCells[i].covar.textContent = "";
    montageCells[i].covar.style.color = "";
    montageCells[i].cell.style.background = "";
    montageCells[i].cell.style.border = "";
    if (montageCells[i].lbl) montageCells[i].lbl.style.color = "";
  }

  function paintMontageCellAtIndex(i, item, ctx) {
    if (i < 0 || i >= montageCells.length || !item) return;
    ctx = ctx || montageCellStyleContext();
    var hasColor = ctx.hasColor;
    var colorMode = ctx.colorMode;
    var markerColors = ctx.markerColors;
    var cmin = ctx.cmin;
    var cmax = ctx.cmax;
    var selMem = ctx.selMem;
    var colorCol = ctx.colorCol;
    var colorColLabel = ctx.colorColLabel;
    montageCells[i].row = item.row;
    montageCells[i].lowestDoseSrc = item.src || "";
    montageCells[i].img.src = item.src || "";
    montageCells[i].idx.textContent = "idx " + item.row;
    montageCells[i].cell.classList.add("cryo-montage-cell--light");
    if (montageCells[i].lbl) montageCells[i].lbl.style.color = "";
    if (hasColor) {
      var ti = item.ti;
      var dispVal = traceCustomdataColorDisp(ti);
      if (dispVal == null && colorMode === "continuous") {
        var vmc = plotlyAt(markerColors, ti);
        dispVal = typeof vmc === "number" && isFinite(vmc) ? vmc : vmc;
      }
      var dispStr = dispVal == null ? "—" : (
        typeof dispVal === "number" && isFinite(dispVal) ? dispVal.toFixed(2) : String(dispVal)
      );
      montageCells[i].covar.textContent = colorCol === "labels"
        ? ("k-means cluster = " + dispStr)
        : (colorColLabel + "=" + dispStr);
      if (colorMode === "discrete") {
        var hexCol = plotlyAt(markerColors, ti);
        var dStyles = discreteLabelMontageStyles(String(hexCol));
        montageCells[i].cell.style.background = dStyles.bg;
        setMontageCellSelectionBorderStyle(montageCells[i].cell, String(hexCol));
        montageCells[i].covar.style.color = dStyles.covarColor || "";
        montageCells[i].idx.style.color = dStyles.covarColor || "";
      } else {
        var valC = plotlyAt(markerColors, ti);
        var tCell = cmax > cmin && typeof valC === "number" && isFinite(valC)
          ? (valC - cmin) / (cmax - cmin)
          : 0.5;
        var cStyles = continuousMontageStylesFromT(tCell);
        montageCells[i].cell.style.background = cStyles.bg;
        setMontageCellSelectionBorderStyle(
          montageCells[i].cell,
          cStyles.borderCss || cStyles.bg
        );
        montageCells[i].covar.style.color = cStyles.covarColor || "";
        montageCells[i].idx.style.color = cStyles.idxColor || cStyles.covarColor || "";
      }
    } else {
      montageCells[i].covar.textContent = "";
      montageCells[i].covar.style.color = "";
      montageCells[i].idx.style.color = "";
      montageCells[i].cell.style.background = "";
      var borderNoCov = ACCENT;
      if (imagesViewEnabled && preloaded && preloaded.traceMap && committedScatterRegions.length) {
        var ridxM = selectionRegionIndexForRow(item.row);
        if (ridxM >= 0) {
          borderNoCov = scatterRegionPlotStyle(ridxM).line;
          var rsMont = selectionRegionMontageStyles(ridxM);
          montageCells[i].cell.style.background = rsMont.bg;
          montageCells[i].covar.style.color = rsMont.covarColor || "";
          montageCells[i].idx.style.color = rsMont.covarColor || "";
          if (committedScatterRegions.length > 1) {
            montageCells[i].covar.textContent = "Region " + (ridxM + 1);
          }
          if (montageCells[i].lbl && committedScatterRegions.length >= 2) {
            montageCells[i].lbl.style.color = rsMont.covarColor || "";
          }
        } else if (committedScatterRegions.length > 1) {
          borderNoCov = "#94a3b8";
          montageCells[i].cell.style.background = "";
          montageCells[i].covar.textContent = "";
          montageCells[i].covar.style.color = "";
          montageCells[i].idx.style.color = "#64748b";
          if (montageCells[i].lbl) montageCells[i].lbl.style.color = "#64748b";
        }
      }
      setMontageCellSelectionBorderStyle(montageCells[i].cell, borderNoCov);
    }
    var rowNj = Number(item.row);
    var inScatterSel = !selMem || (isFinite(rowNj) && selMem.has(rowNj));
    if (imagesViewEnabled && selMem) {
      montageCells[i].img.style.opacity = inScatterSel ? "1" : "0.5";
      if (!inScatterSel) {
        setMontageCellSelectionBorderStyle(montageCells[i].cell, "#94a3b8");
        if (montageCells[i].lbl) montageCells[i].lbl.style.color = "#64748b";
        montageCells[i].idx.style.color = "#64748b";
        if (hasColor) {
          montageCells[i].covar.style.color = "#64748b";
        }
      } else if (montageCells[i].lbl && hasColor) {
        montageCells[i].lbl.style.color = "";
      } else if (montageCells[i].lbl && !hasColor && committedScatterRegions.length <= 1) {
        montageCells[i].lbl.style.color = "";
      }
    } else {
      montageCells[i].img.style.opacity = "";
    }
    applyCellTiltImage(i);
  }

  function syncHighlightTraceFromMontageItems(items) {
    if (!highlightTraceAdded || !gd.data || !gd.data[0] || !items.length) return;
    var ctx = montageCellStyleContext();
    var nx = [], ny = [], txt = [];
    var showPlotHighlights = showGridHighlightsOnPlot();
    for (var k = 0; k < items.length; k++) {
      nx.push(PLOTLY.traceValueAt(gd, 0, "x", items[k].ti));
      ny.push(PLOTLY.traceValueAt(gd, 0, "y", items[k].ti));
      if (showPlotHighlights) txt.push(labels[k]);
    }
    var restyleData = {
      x: [nx],
      y: [ny],
      mode: ["markers"],
      text: [txt],
      visible: [showPlotHighlights]
    };
    appendGridHighlightMarkerRestyle(
      restyleData,
      items,
      ctx.hasColor,
      ctx.colorMode,
      ctx.markerColors,
      ctx.cmin,
      ctx.cmax
    );
    queueHighlightRestyle(restyleData);
    syncGridLetterGlyphOverlay();
  }

  function updateMontageOrdered(nbs) {
    nbs = nbs.slice();
    cancelPendingHighlightRestyle();
    if (!showGridHighlightsEnabled()) {
      nbs = [];
    }
    var newOrdered = nbs.map(function(x) { return x.row; }).join(",");
    var oldOrdered = lastMontageRows.join(",");
    var newStable = nbs.map(function(x) { return x.row; }).slice().sort(function(a, b) { return a - b; }).join(",");
    var oldStable = lastMontageRows.length
      ? lastMontageRows.slice().sort(function(a, b) { return a - b; }).join(",")
      : "";
    if (newOrdered !== oldOrdered || newStable !== oldStable) {
      invalidateVolumeArtifacts();
    }
    var ctx = montageCellStyleContext();
    for (var i = 0; i < montageCells.length; i++) {
      if (i < nbs.length) {
        paintMontageCellAtIndex(i, nbs[i], ctx);
      } else {
        clearMontageCellAtIndex(i);
      }
    }
    syncHighlightTraceFromMontageItems(nbs);
    lastMontageRows = [];
    for (var mi = 0; mi < nbs.length; mi++) {
      lastMontageRows.push(nbs[mi].row);
    }
    if (montageDisplayMode === "volumes") {
      var vkey = montageRowsOrderKey();
      if (volumeStaticDataUrls && volumeStaticKey === vkey && volumeStaticDataUrls.length) {
        showVolumesInMontage();
      } else {
        syncVolumeExploreButtons();
      }
    } else {
      syncVolumeExploreButtons();
    }
    scheduleSyncMontageGridRegionLayout();
    syncExplorerMontagePanelReadiness();
  }

  /** Replace one montage letter slot; other cells are left unchanged (double-click → A). */
  function replaceMontageSlotAt(slotIndex, item) {
    if (!item || slotIndex !== 0 || !showGridHighlightsEnabled()) return;
    if (slotIndex >= montageCells.length) return;
    var prevRow = lastMontageRows.length ? lastMontageRows[0] : undefined;
    if (prevRow != null && Number(prevRow) !== Number(item.row)) {
      invalidateVolumeArtifacts();
    }
    if (!lastMontageRows.length) {
      lastMontageRows = [item.row];
    } else {
      lastMontageRows[0] = item.row;
    }
    var ctx = montageCellStyleContext();
    paintMontageCellAtIndex(slotIndex, item, ctx);
    if (montageDisplayMode === "volumes") {
      var vkey = montageRowsOrderKey();
      if (volumeStaticDataUrls && volumeStaticKey === vkey && volumeStaticDataUrls.length) {
        montageCells[slotIndex].img.src = volumeStaticDataUrls[slotIndex] || "";
      } else {
        syncVolumeExploreButtons();
      }
    }
    syncHighlightTraceAfterSlotReplace(slotIndex, item);
    syncVolumeExploreButtons();
  }

  /** Update grid-letter overlay for one slot; keep other highlight positions when possible. */
  function syncHighlightTraceAfterSlotReplace(slotIndex, item) {
    if (!highlightTraceAdded || !gd.data || !gd.data[0] || !gd.data[1] || !item) return;
    var n = lastMontageRows.length;
    if (!n) return;
    var trace = gd.data[1];
    var oldX = isPlotlyArray(trace.x) ? PLOTLY.slice(trace.x) : [];
    var oldY = isPlotlyArray(trace.y) ? PLOTLY.slice(trace.y) : [];
    var oldText = isPlotlyArray(trace.text) ? PLOTLY.slice(trace.text) : [];
    if (oldX.length !== n || slotIndex >= n) {
      syncHighlightTraceFromMontageItems(montageItemsFromLastRows());
      return;
    }
    var items = [];
    for (var hi = 0; hi < n; hi++) {
      if (hi === slotIndex) {
        items.push(item);
        continue;
      }
      var keptHi = montageItemForRow(lastMontageRows[hi]);
      if (!keptHi) {
        syncHighlightTraceFromMontageItems(montageItemsFromLastRows());
        return;
      }
      items.push(keptHi);
    }
    oldX[slotIndex] = PLOTLY.traceValueAt(gd, 0, "x", item.ti);
    oldY[slotIndex] = PLOTLY.traceValueAt(gd, 0, "y", item.ti);
    var showPlotHighlights = showGridHighlightsOnPlot();
    var ctx = montageCellStyleContext();
    var restyleData = {
      x: [oldX],
      y: [oldY],
      mode: ["markers"],
      text: [showPlotHighlights ? oldText : []],
      visible: [showPlotHighlights]
    };
    appendGridHighlightMarkerRestyle(
      restyleData,
      items,
      ctx.hasColor,
      ctx.colorMode,
      ctx.markerColors,
      ctx.cmin,
      ctx.cmax
    );
    queueHighlightRestyle(restyleData);
    syncGridLetterGlyphOverlay();
  }

  function rowFromPlotlyPoint(pt) {
    if (!pt) return NaN;
    var ptRow = plotlyDataRowAsArray(pt.customdata);
    if (ptRow.length > 1) {
      var r0 = Number(ptRow[1]);
      if (isFinite(r0)) return r0;
    }
    var pi = pt.pointIndex;
    if (pi != null && scatterPlotCustomdata()) {
      var row = plotlyDataRowAsArray(PLOTLY.rowAt(scatterPlotCustomdata(), pi));
      if (row.length > 1) {
        var r1 = Number(row[1]);
        if (isFinite(r1)) return r1;
      }
    }
    return NaN;
  }

  function ensureRowCachedForMontage(row) {
    row = Number(row);
    if (!isFinite(row)) return Promise.reject(new Error("invalid row"));
    if (preloaded && preloaded.rows && preloaded.rows.has(row)) {
      buildTraceMap();
      return Promise.resolve();
    }
    var have = preloaded ? cachedImageCount() : 0;
    return preloadImagesInChunksToTarget({
      finalTarget: have + 1,
      overlayLabel: "Caching 1 image…",
      enableImages: true,
      selectedRows: [row],
      restrictToScatterPlot: true,
      suppressMontageRefresh: true
    });
  }

  function assignScatterRowToMontageSlotA(row) {
    return ensureRowCachedForMontage(row).then(function() {
      if (!showGridHighlightsEnabled()) return;
      var item = montageItemForRow(row);
      if (item) replaceMontageSlotAt(0, item);
    });
  }

  /** After color-only scatter reload: same particles, pad from lasso pool or full cache if grid needs more. */
  function restoreMontageAfterScatterReload() {
    if (!preloaded || !preloaded.traceMap) return;
    var rowToItem = new Map();
    for (var ri = 0; ri < preloaded.traceMap.length; ri++) {
      var it0 = preloaded.traceMap[ri];
      rowToItem.set(it0.row, it0);
    }
    var want = neighborK;
    var items = [];
    if (lastMontageRows && lastMontageRows.length) {
      for (var i = 0; i < lastMontageRows.length && items.length < want; i++) {
        var found = rowToItem.get(lastMontageRows[i]);
        if (found) items.push(found);
      }
    }
    items = completeMontageItemsSelectionFirstPartial(items, want);
    if (items.length) {
      updateMontage(items);
    } else {
      showRandomPreloaded();
    }
  }

  /** After grid size change: keep current rows where possible; top up from cache (selection-first when applicable). */
  function refillMontageForNewGridSize() {
    var want = neighborK;
    if (!preloaded || !preloaded.traceMap) {
      if (!plotHasScatterData() || !lastMontageRows.length) return;
      ensureHighlightTrace();
      var picked = pickRandomMontageItemsFilled(want);
      if (picked.length) updateMontage(picked);
      return;
    }
    if (!preloaded.traceMap.length) return;
    var byRow = new Map();
    for (var pi = 0; pi < preloaded.traceMap.length; pi++) {
      byRow.set(preloaded.traceMap[pi].row, preloaded.traceMap[pi]);
    }
    var items = [];
    if (lastMontageRows && lastMontageRows.length) {
      for (var i = 0; i < lastMontageRows.length && items.length < want; i++) {
        var it = byRow.get(lastMontageRows[i]);
        if (it) items.push(it);
      }
    }
    items = completeMontageItemsSelectionFirstPartial(items, want);
    if (items.length) {
      updateMontage(items);
    } else if (preloaded.traceMap.length >= want) {
      showRandomPreloaded();
    }
    if (highlightTraceAdded && lastMontageRows && lastMontageRows.length) {
      refreshGridHighlightMarkerStylesFromLastRows();
      syncGridLetterGlyphOverlay();
    }
  }

  /* ---------- rendering overlay ---------- */
  function cancelPendingScatterAfterPlot() {
    if (pendingScatterAfterPlot) {
      gd.removeListener("plotly_afterplot", pendingScatterAfterPlot);
      pendingScatterAfterPlot = null;
    }
  }
  function clearScatterPlotWatchdog() {
    if (scatterPlotWatchdog) { clearTimeout(scatterPlotWatchdog); scatterPlotWatchdog = null; }
  }
  function discreteLegendWrapIsActive() {
    return colorDiscreteWrap.classList.contains("cryo-cc-discrete-wrap--show")
      || colorDiscreteWrap.classList.contains("cryo-color-discrete-wrap--show");
  }

  /** True whenever the sequential palette UI is irrelevant (K-means, labels, …) — not only ``labels``. */
  function scatterColorByIsDiscrete() {
    if (discreteLegendWrapIsActive()) return true;
    try {
      if (gd.data && gd.data[0]) {
        return scatterTraceColorMode() === "discrete";
      }
    } catch (e) { /* ignore */ }
    return sc.value === "labels";
  }

  function syncScatterLegendToggleCaption() {
    var labelSpan = document.getElementById("scatter-palette-toggle-label");
    if (labelSpan) labelSpan.textContent = "Choose palette";
    scatterPaletteToggle.setAttribute("aria-controls", "scatter-palette-options");
  }

  function syncScatterPaletteFieldset() {
    var rendering = !!overlay.classList.contains("cryo-plot-rendering-overlay--show");
    var hasColor = sc.value && sc.value !== "none";
    var suppress = rendering || !hasColor;
    paletteFieldset.classList.toggle("scatter-palette-radios--suppressed", suppress);
    paletteFieldset.classList.toggle(
      "cryo-explorer-scatter-palette-heading-toggle-host--suppressed",
      suppress
    );
    syncScatterLegendToggleCaption();
    syncScatterPaletteOptions();
    colorHistPanel.classList.toggle(
      "cryo-explorer-discrete-hides-scatter-palette-radios",
      hasColor && !rendering && scatterColorByIsDiscrete()
    );
    var paletteExpanded = !!(scatterPaletteToggle.getAttribute("aria-expanded") === "true");
    colorHistPanel.classList.toggle(
      "cryo-explorer-continuous-palette-pane-collapsed",
      hasColor && !rendering && !scatterColorByIsDiscrete() && !paletteExpanded
    );
  }
  function syncScatterPaletteOptions() {
    if (paletteFieldset.classList.contains("scatter-palette-radios--suppressed")) {
      scatterPaletteOptions.classList.add("cryo-palette-select__options--collapsed");
      return;
    }
    var expanded = !!(scatterPaletteToggle.getAttribute("aria-expanded") === "true");
    if (scatterColorByIsDiscrete()) {
      scatterPaletteOptions.classList.add("cryo-palette-select__options--collapsed");
      return;
    }
    if (explorerColorLegend) {
      explorerColorLegend.setDiscretePanelCollapsed(false);
    } else {
      colorDiscreteWrap.classList.remove("cryo-discrete-legend--collapsed");
      colorDiscreteWrap.classList.remove("cryo-cc-discrete-panel--collapsed");
    }
    scatterPaletteOptions.classList.toggle("cryo-palette-select__options--collapsed", !expanded);
  }
  function setRendering(on) {
    if (on) {
      if (scatterRenderingEverCompleted) {
        overlay.classList.add("cryo-plot-rendering-overlay--nonblocking");
      } else {
        overlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
      }
    } else {
      overlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
    }
    overlay.classList.toggle("cryo-plot-rendering-overlay--show", on);
    overlay.setAttribute("aria-hidden", on ? "false" : "true");
    syncScatterPaletteFieldset();
  }

  var scatterSelectionRenderingDepth = 0;

  function beginScatterSelectionRenderingOverlay() {
    if (!scatterRenderingEverCompleted) return;
    scatterSelectionRenderingDepth++;
    if (scatterSelectionRenderingDepth !== 1) return;
    overlay.classList.add("cryo-plot-rendering-overlay--nonblocking");
    overlay.classList.add("cryo-plot-rendering-overlay--show");
    overlay.setAttribute("aria-hidden", "false");
    var lab = overlay.querySelector(".cryo-plot-rendering-overlay__label");
    if (lab) lab.textContent = "Rendering\u2026";
  }

  function endScatterSelectionRenderingOverlay() {
    if (!scatterRenderingEverCompleted) {
      scatterSelectionRenderingDepth = Math.max(0, scatterSelectionRenderingDepth - 1);
      return;
    }
    scatterSelectionRenderingDepth = Math.max(0, scatterSelectionRenderingDepth - 1);
    if (scatterSelectionRenderingDepth > 0) return;
    window.requestAnimationFrame(function() {
      window.requestAnimationFrame(function() {
        if (scatterSelectionRenderingDepth > 0) return;
        if (!overlay.classList.contains("cryo-plot-rendering-overlay--nonblocking")) return;
        overlay.classList.remove("cryo-plot-rendering-overlay--show");
        overlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
        overlay.setAttribute("aria-hidden", "true");
        syncScatterPaletteFieldset();
      });
    });
  }

  /* ---------- lasso / selection state (shared by scatter load + events) ---------- */
  var activePool = null;
  var lassoSelectedRowSet = null;
  var lassoSelectionDebounceTimer = null;
  var LASSO_SELECTION_DEBOUNCE_MS = 200;
  /** While set, skip full-grid montage resamples (e.g. during double-click → slot A). */
  var suppressMontageResampleUntil = 0;
  var highlightRestyleRaf = null;
  var pendingHighlightRestyle = null;

  /* ---------- scattergl selection highlight (``selectedpoints`` dimming; trace map for O(1) row→index) ---------- */
  /**
   * Finished lasso/box regions: raw ``layout.selections``-style objects plus particle count.
   * Drawn as ``layout.shapes`` / ``layout.annotations`` so they survive while a new selection is in progress.
   */
  var committedScatterRegions = [];
  var committedScatterOverlayRaf = null;

  function cloneScatterSelectionShapes(arr) {
    try {
      return JSON.parse(JSON.stringify(arr || []));
    } catch (e) {
      return [];
    }
  }

  function scatterSelectionShapesEqual(a, b) {
    try {
      return JSON.stringify(a) === JSON.stringify(b);
    } catch (e) {
      return false;
    }
  }

  function scatterSelectionsPrefixMatches(full, prefix) {
    if (prefix.length > full.length) return false;
    for (var i = 0; i < prefix.length; i++) {
      if (!scatterSelectionShapesEqual(full[i], prefix[i])) return false;
    }
    return true;
  }

  /** Drop consecutive duplicate shapes (Plotly sometimes re-emits an unchanged lasso path). */
  function dedupeConsecutiveEqualScatterShapes(arr) {
    if (!arr || !arr.length) return [];
    var out = [cloneScatterSelectionShapes([arr[0]])[0]];
    for (var i = 1; i < arr.length; i++) {
      if (!scatterSelectionShapesEqual(arr[i], out[out.length - 1])) {
        out.push(cloneScatterSelectionShapes([arr[i]])[0]);
      }
    }
    return out;
  }

  /**
   * Plotly may either append to ``layout.selections`` or replace it with the latest shape only.
   * Merge ``fromPlotly`` into ``prevPersisted`` so we keep every completed region on screen.
   */
  function mergePersistedScatterSelectionShapes(prevPersisted, fromPlotly) {
    fromPlotly = fromPlotly || [];
    prevPersisted = prevPersisted || [];
    if (!fromPlotly.length) return cloneScatterSelectionShapes(prevPersisted);
    if (fromPlotly.length >= prevPersisted.length
        && scatterSelectionsPrefixMatches(fromPlotly, prevPersisted)) {
      return cloneScatterSelectionShapes(fromPlotly);
    }
    return prevPersisted.concat(cloneScatterSelectionShapes(fromPlotly));
  }

  /**
   * True for filled region overlays we draw on the scatter (``scatterRawSelectionToCommitShape``):
   * named ``cdrgn_commit_shape_*``, or ``layer: "between"`` ``path``/``rect`` on the main ``x``/``y`` axes
   * (the explorer does not use other ``between`` shapes on that subplot).
   */
  function shapeMatchesCryoCommittedScatterRegion(sh) {
    if (!sh) return false;
    var nm = String(sh.name || "");
    if (nm.indexOf("cdrgn_commit_shape") === 0) return true;
    if (sh.layer !== "between") return false;
    if (sh.type !== "path" && sh.type !== "rect") return false;
    var xr = String(sh.xref || "");
    var yr = String(sh.yref || "");
    var onAxes = (xr === "x" || (xr.length && xr.charAt(0) === "x"))
      && (yr === "y" || (yr.length && yr.charAt(0) === "y"));
    return onAxes;
  }

  function scatterExplorerBaseShapes() {
    var raw = (gd.layout && gd.layout.shapes) ? gd.layout.shapes : [];
    var out = [];
    for (var si = 0; si < raw.length; si++) {
      var sh = raw[si];
      if (!sh) continue;
      if (String(sh.name || "").indexOf("cdrgn_commit") === 0) continue;
      if (shapeMatchesCryoCommittedScatterRegion(sh)) continue;
      out.push(sh);
    }
    return out;
  }

  /**
   * Drop transient scatter selection paths, explorer-committed region fills, and anything
   * matching our committed overlay signature so ``layout.shapes`` cannot keep drawing after a clear.
   */
  function scatterExplorerShapesPurgeForGeometryClear(rawShapes) {
    rawShapes = rawShapes || [];
    var out = [];
    for (var si = 0; si < rawShapes.length; si++) {
      var sh = rawShapes[si];
      if (!sh) continue;
      if (String(sh.name || "").indexOf("cdrgn_commit") === 0) continue;
      if (shapeMatchesCryoCommittedScatterRegion(sh)) continue;
      var nm = String(sh.name || "");
      if (!nm && (sh.type === "path" || sh.type === "rect")) {
        var xr = String(sh.xref || "");
        var yr = String(sh.yref || "");
        var onAxes = (xr === "x" || (xr.length && xr.charAt(0) === "x"))
          && (yr === "y" || (yr.length && yr.charAt(0) === "y"));
        if (onAxes) continue;
      }
      out.push(sh);
    }
    return out;
  }

  /** Region count badges on the scatter (``cdrgn_commit_lbl_*`` or same styling without ``name``). */
  function annotationMatchesCryoCommittedRegionLabel(an) {
    if (!an) return false;
    var nm = String(an.name || "");
    if (nm.indexOf("cdrgn_commit_lbl_") === 0) return true;
    if (an.showarrow) return false;
    var fn = an.font && an.font.family;
    if (!fn || String(fn).indexOf("Barlow") === -1) return false;
    var sz = an.font && an.font.size;
    if (Number(sz) !== 8 && String(sz) !== "8") return false;
    if (an.bgcolor && an.xref === "x" && an.yref === "y") return true;
    return false;
  }

  function scatterExplorerBaseAnnotations() {
    var raw = (gd.layout && gd.layout.annotations) ? gd.layout.annotations : [];
    var out = [];
    for (var ai = 0; ai < raw.length; ai++) {
      var an = raw[ai];
      if (!an) continue;
      if (String(an.name || "").indexOf("cdrgn_commit") === 0) continue;
      if (annotationMatchesCryoCommittedRegionLabel(an)) continue;
      out.push(an);
    }
    return out;
  }

  function scatterRawSelectionCentroid(raw) {
    if (!raw) return null;
    if (raw.type === "rect" || (raw.x0 != null && raw.x1 != null && raw.y0 != null && raw.y1 != null)) {
      var x0 = Number(raw.x0), x1 = Number(raw.x1), y0 = Number(raw.y0), y1 = Number(raw.y1);
      if (!isFinite(x0 + x1 + y0 + y1)) return null;
      return { x: (x0 + x1) / 2, y: (y0 + y1) / 2 };
    }
    if (raw.type === "path" && raw.path) {
      var nums = String(raw.path).match(/-?\d*\.?\d+(?:e[-+]?\d+)?/gi);
      if (!nums || nums.length < 2) return null;
      var sx = 0, sy = 0, nk = 0;
      for (var k = 0; k + 1 < nums.length; k += 2) {
        var px = parseFloat(nums[k]), py = parseFloat(nums[k + 1]);
        if (isFinite(px) && isFinite(py)) {
          sx += px;
          sy += py;
          nk++;
        }
      }
      if (!nk) return null;
      return { x: sx / nk, y: sy / nk };
    }
    return null;
  }

  /**
   * Ordered palette: region 0 always gets index 0, region 1 index 1, … (same colours every time).
   * Used for scatter overlay shapes/labels and for montage chips when colour covariate is ``none``.
   */
  var SCATTER_REGION_GRID_HEX = [
    "#b45309", "#1d4ed8", "#0f766e", "#86198f", "#b91c1c", "#365314", "#a16207"
  ];

  function buildMultiRegionSelPieBackground() {
    if (!committedScatterRegions || committedScatterRegions.length < 2) {
      return null;
    }
    if (!totalParticles || totalParticles <= 0) return null;
    var stops = ["from -90deg"];
    var acc = 0;
    for (var ri = 0; ri < committedScatterRegions.length; ri++) {
      var nPr = committedScatterRegions[ri].nParticles || 0;
      if (!nPr) continue;
      var fracR = Math.min(1, Math.max(0, nPr / totalParticles));
      var col = scatterRegionPlotStyle(ri).line;
      var startPct = acc * 100;
      acc += fracR;
      var endPct = acc * 100;
      stops.push(col + " " + startPct + "% " + endPct + "%");
    }
    if (stops.length < 2) return null;
    var grey = "rgba(36, 59, 83, 0.14)";
    var unionFrac = 0;
    if (saveSelectionRows && saveSelectionRows.length && totalParticles > 0) {
      unionFrac = Math.min(1, Math.max(0, saveSelectionRows.length / totalParticles));
    }
    if (unionFrac < 1) {
      stops.push(grey + " " + (unionFrac * 100) + "% 100%");
    }
    return "conic-gradient(" + stops.join(", ") + ")";
  }

  function applySelectionPieVisual(frac, pctStr) {
    var multi = committedScatterRegions && committedScatterRegions.length >= 2;
    var bg = multi ? buildMultiRegionSelPieBackground() : null;
    if (multi && bg) {
      selPieEl.classList.add("cryo-explorer-sel-pie--multi-region");
      selPieEl.style.background = bg;
      selPieEl.style.removeProperty("--sel-frac");
    } else {
      selPieEl.classList.remove("cryo-explorer-sel-pie--multi-region");
      selPieEl.style.removeProperty("background");
      selPieEl.style.setProperty("--sel-frac", String(frac));
    }
    selPieEl.title = pctStr + " of dataset particles selected";
    selPiePctEl.style.color = multi ? "#1a2332" : "";
  }

  function scatterRegionPlotStyle(regionIdx) {
    var hex = "";
    try {
      if (
        committedScatterRegions[regionIdx]
        && committedScatterRegions[regionIdx].colorHex
      ) {
        hex = CryoColorCovariateLegend.normalizeDiscreteLegendHex(
          String(committedScatterRegions[regionIdx].colorHex)
        ) || "";
      }
    } catch (eHx) {
      hex = "";
    }
    if (!hex) {
      hex = SCATTER_REGION_GRID_HEX[
        Math.max(0, regionIdx) % SCATTER_REGION_GRID_HEX.length
      ];
    }
    var rgb = parseMarkerHexRgb(hex);
    var border = "rgba(255, 255, 255, 0.5)";
    if (!rgb) {
      return {
        line: "#b45309",
        fill: "rgba(180, 83, 9, 0.1)",
        badgeBg: "rgba(180, 83, 9, 0.9)",
        labelFont: "rgba(255, 255, 255, 0.98)",
        border: border
      };
    }
    return {
      line: hex,
      fill: "rgba(" + rgb.r + "," + rgb.g + "," + rgb.b + ",0.11)",
      badgeBg: "rgba(" + rgb.r + "," + rgb.g + "," + rgb.b + ",0.88)",
      labelFont: "#ffffff",
      border: border
    };
  }

  /** Ray-cast ``(x,y)`` vs closed polygon (Plotly lasso ``path`` vertices in data space). */
  function pointInPolygonXY(x, y, polyX, polyY) {
    var n = polyX.length;
    if (n < 3) return false;
    var inside = false;
    for (var i = 0, j = n - 1; i < n; j = i++) {
      var xi = polyX[i], yi = polyY[i];
      var xj = polyX[j], yj = polyY[j];
      var dy = yj - yi;
      if (Math.abs(dy) < 1e-12) continue;
      if ((yi > y) === (yj > y)) continue;
      var xinters = ((xj - xi) * (y - yi)) / dy + xi;
      if (x < xinters) inside = !inside;
    }
    return inside;
  }

  /**
   * Whether ``(xd,yd)`` lies inside a committed lasso/box shape (``layout.selections``-style).
   */
  function scatterRawShapeContainsDataXY(raw, xd, yd) {
    if (!raw || !isFinite(xd) || !isFinite(yd)) return false;
    if (raw.type === "rect" || (raw.x0 != null && raw.x1 != null && raw.y0 != null && raw.y1 != null)) {
      var x0 = Number(raw.x0), x1 = Number(raw.x1), y0 = Number(raw.y0), y1 = Number(raw.y1);
      if (!isFinite(x0 + x1 + y0 + y1)) return false;
      var xmin = Math.min(x0, x1), xmax = Math.max(x0, x1);
      var ymin = Math.min(y0, y1), ymax = Math.max(y0, y1);
      return xd >= xmin && xd <= xmax && yd >= ymin && yd <= ymax;
    }
    if (raw.type === "path" && raw.path) {
      var nums = String(raw.path).match(/-?\d*\.?\d+(?:e[-+]?\d+)?/gi);
      if (!nums || nums.length < 6) return false;
      var vx = [], vy = [];
      for (var k = 0; k + 1 < nums.length; k += 2) {
        var px = parseFloat(nums[k]), py = parseFloat(nums[k + 1]);
        if (isFinite(px) && isFinite(py)) {
          vx.push(px);
          vy.push(py);
        }
      }
      return pointInPolygonXY(xd, yd, vx, vy);
    }
    return false;
  }

  function traceIndexForPlotDfRow(row) {
    if (!rowToTraceIndexMap) return -1;
    var r = Number(row);
    if (!isFinite(r)) return -1;
    var ti = rowToTraceIndexMap.get(r);
    return ti === undefined ? -1 : ti;
  }

  /**
   * Fill ``committedScatterRegions[*].rows`` from ``saveSelectionRows`` + region geometry.
   * Plotly merge logic only tags ``rowsSnap`` onto the last shape; without this, montage /
   * grid-letter colours cannot resolve which region a particle belongs to after multi-lasso.
   * Overlapping lassos: each region keeps every selected particle inside its geometry (no
   * redistribution when a newer lasso overlaps an older one).
   */
  function recomputeCommittedScatterRegionRowsFromGeometry() {
    if (!gd.data || !gd.data[0] || !committedScatterRegions || !committedScatterRegions.length) {
      return;
    }
    var rowsSel = saveSelectionRows && saveSelectionRows.length ? saveSelectionRows : [];
    var nReg = committedScatterRegions.length;
    var buckets = new Array(nReg);
    for (var bi = 0; bi < nReg; bi++) {
      buckets[bi] = [];
    }
    if (!rowsSel.length) {
      for (var ej = 0; ej < nReg; ej++) {
        committedScatterRegions[ej].rows = [];
        committedScatterRegions[ej].nParticles = 0;
      }
      return;
    }
    for (var ri = 0; ri < nReg; ri++) {
      var raw = committedScatterRegions[ri].raw;
      for (var si = 0; si < rowsSel.length; si++) {
        var row = rowsSel[si];
        var rNum = Number(row);
        if (!isFinite(rNum)) continue;
        var ti = traceIndexForPlotDfRow(row);
        if (ti < 0) continue;
        var xd = PLOTLY.traceValueAt(gd, 0, "x", ti);
        var yd = PLOTLY.traceValueAt(gd, 0, "y", ti);
        if (!isFinite(xd) || !isFinite(yd)) continue;
        if (scatterRawShapeContainsDataXY(raw, xd, yd)) {
          buckets[ri].push(rNum);
        }
      }
    }
    for (var rj = 0; rj < nReg; rj++) {
      committedScatterRegions[rj].rows = buckets[rj];
      committedScatterRegions[rj].nParticles = buckets[rj].length;
    }
  }

  /** Union of ``committedScatterRegions[*].rows`` after geometry bucketing (drops off-shape rows). */
  function rowsUnionFromCommittedScatterRegions() {
    if (!committedScatterRegions || !committedScatterRegions.length) return [];
    var u = new Set();
    for (var ri = 0; ri < committedScatterRegions.length; ri++) {
      var rw = committedScatterRegions[ri].rows;
      if (!rw || !rw.length) continue;
      for (var j = 0; j < rw.length; j++) u.add(rw[j]);
    }
    return Array.from(u);
  }

  function selectionRegionIndexForRow(row) {
    if (!committedScatterRegions.length) return -1;
    var r = Number(row);
    if (!isFinite(r)) return -1;
    for (var ri = committedScatterRegions.length - 1; ri >= 0; ri--) {
      var rs = committedScatterRegions[ri].rows;
      if (!rs || !rs.length) continue;
      for (var j = 0; j < rs.length; j++) {
        if (Number(rs[j]) === r) return ri;
      }
    }
    return -1;
  }

  function selectionRegionMontageStyles(regionIdx) {
    var lineHex = scatterRegionPlotStyle(regionIdx).line;
    return discreteLabelMontageStyles(lineHex);
  }

  /** Completed lasso/box overlay outline (~30% thinner than the prior 2.25px stroke). */
  var CDRGN_COMMIT_REGION_LINE_WIDTH = 1.575;

  function scatterRawSelectionToCommitShape(raw, idx) {
    if (!raw) return null;
    var st = scatterRegionPlotStyle(idx);
    var base = {
      name: "cdrgn_commit_shape_" + idx,
      /* Draw selection fill between grid and traces so grid-letter markers stay visible on top. */
      layer: "between",
      line: { color: st.line, width: CDRGN_COMMIT_REGION_LINE_WIDTH, dash: "6 4" },
      fillcolor: st.fill,
      xref: raw.xref || "x",
      yref: raw.yref || "y"
    };
    if (raw.type === "path" && raw.path) {
      return Object.assign({}, base, { type: "path", path: raw.path });
    }
    return Object.assign({}, base, {
      type: "rect",
      x0: raw.x0,
      x1: raw.x1,
      y0: raw.y0,
      y1: raw.y1
    });
  }

  /**
   * Plotly.js can leave stale SVG shape nodes if ``shapes`` is only patched in place.
   * Clear the array first, then apply the intended ``layout`` patch.
   */
  function plotlyRelayoutShapesHardReplaceThenPatch(layoutPatch) {
    if (!layoutPatch) return;
    try {
      var cur = (gd.layout && gd.layout.shapes) ? gd.layout.shapes : [];
      if (cur && cur.length) {
        var patchDel = {};
        for (var si = cur.length - 1; si >= 0; si--) {
          patchDel["shapes[" + si + "]"] = null;
        }
        Plotly.relayout(gd, patchDel);
      } else {
        Plotly.relayout(gd, { shapes: [] });
      }
    } catch (e0) {
      try { Plotly.relayout(gd, { shapes: [] }); } catch (e0b) { /* ignore */ }
    }
    try {
      Plotly.relayout(gd, layoutPatch);
    } catch (e1) {
      try {
        Plotly.relayout(gd, layoutPatch);
      } catch (e2) { /* ignore */ }
    }
  }

  /**
   * opts: optional ``clearSelections`` (boolean) — when true, clear Plotly ``layout.selections``.
   */
  function syncCommittedScatterRegionOverlays(opts) {
    opts = opts || {};
    var clearSel = !!opts.clearSelections;
    var nReg = committedScatterRegions.length;
    var baseShapes;
    if (clearSel) {
      var raw0 = (gd.layout && gd.layout.shapes) ? gd.layout.shapes.slice() : [];
      baseShapes = scatterExplorerShapesPurgeForGeometryClear(raw0);
    } else {
      baseShapes = scatterExplorerBaseShapes();
    }
    var overlayShapes = [];
    for (var ri = 0; ri < nReg; ri++) {
      var rawDraw = committedScatterRegions[ri].raw;
      if (!rawDraw) continue;
      var sh = scatterRawSelectionToCommitShape(rawDraw, ri);
      if (sh) overlayShapes.push(sh);
    }
    var shapesOut = baseShapes.concat(overlayShapes);
    var annBase = scatterExplorerBaseAnnotations();
    /* Multi-region counts + solo / colour controls: HTML chips (``#scatter-region-chips-overlay``), not Plotly text. */
    var annOver = [];
    var patch = {
      shapes: shapesOut,
      annotations: annBase.concat(annOver),
      selectionrevision: (gd.layout && gd.layout.selectionrevision != null
        ? gd.layout.selectionrevision + 1
        : Date.now())
    };
    if (clearSel) patch.selections = [];
    /* The layout already shows exactly these shapes and annotations and has no selection
       geometry to clear (the usual case right after a plot was drawn): each relayout here
       would redraw the whole scatter for nothing. */
    if (scatterLayoutAlreadyShows(patch.shapes, patch.annotations, clearSel)) {
      scheduleScatterRegionLabelChipsSync();
      return;
    }
    markHighlightNudgeNeeded();
    if (!plotlyPatchRegionLayoutWithHighlightNudge(patch, clearSel)) {
      try {
        if (clearSel) {
          plotlyRelayoutShapesHardReplaceThenPatch(patch);
        } else {
          Plotly.relayout(gd, patch);
        }
      } catch (e) { /* ignore */ }
      nudgeHighlightTraceAfterScatterglSelectRestyle();
    }
    scheduleScatterRegionLabelChipsSync();
  }

  /**
   * Apply a shapes / annotations / selections ``layoutPatch`` together with the
   * highlight-trace nudge, in one ``Plotly.update``.
   *
   * Done separately, the relayout and the nudge each redraw every point. Existing shapes
   * are still deleted first when ``hardReplace`` is set (see
   * ``plotlyRelayoutShapesHardReplaceThenPatch``), which redraws no points. Returns false,
   * having changed nothing, when there is no highlight trace to nudge.
   */
  function plotlyPatchRegionLayoutWithHighlightNudge(layoutPatch, hardReplace) {
    if (!highlightTraceAdded || !gd.data || gd.data.length < 2) return false;
    if (hardReplace) {
      try {
        var cur = (gd.layout && gd.layout.shapes) ? gd.layout.shapes : [];
        if (cur && cur.length) {
          var patchDel = {};
          for (var si = cur.length - 1; si >= 0; si--) {
            patchDel["shapes[" + si + "]"] = null;
          }
          Plotly.relayout(gd, patchDel);
        }
      } catch (e0) {
        try { Plotly.relayout(gd, { shapes: [] }); } catch (e0b) { /* ignore */ }
      }
    }
    try {
      Plotly.update(
        gd,
        {
          type: "scatter",
          selectedpoints: [null],
          "unselected.marker.opacity": [1],
          "unselected.textfont.opacity": [1]
        },
        layoutPatch,
        [1]
      );
    } catch (e1) {
      /* Fall back to the two separate calls. */
      try { Plotly.relayout(gd, layoutPatch); } catch (e2) { /* ignore */ }
      nudgeHighlightTraceAfterScatterglSelectRestyle();
      return true;
    }
    highlightNudgePending = false;
    return true;
  }

  function jsonEqualOrEmpty(a, b) {
    a = a || [];
    b = b || [];
    if (!a.length && !b.length) return true;
    if (a.length !== b.length) return false;
    try {
      return JSON.stringify(a) === JSON.stringify(b);
    } catch (eJson) {
      return false;
    }
  }

  /** True when ``gd.layout`` holds these shapes and annotations (and, if asked, no selections). */
  function scatterLayoutAlreadyShows(shapes, annotations, requireNoSelections) {
    var lay = gd.layout;
    if (!lay || !gd._fullLayout) return false;
    if (requireNoSelections) {
      if (lay.selections && lay.selections.length) return false;
      if (gd._fullLayout.selections && gd._fullLayout.selections.length) return false;
    }
    return jsonEqualOrEmpty(lay.shapes, shapes) && jsonEqualOrEmpty(lay.annotations, annotations);
  }

  /** Overlay shapes of the committed lasso / box regions, in drawing order. */
  function committedScatterRegionOverlayShapes() {
    var out = [];
    for (var ri = 0; ri < committedScatterRegions.length; ri++) {
      var rawDraw = committedScatterRegions[ri].raw;
      if (!rawDraw) continue;
      var sh = scatterRawSelectionToCommitShape(rawDraw, ri);
      if (sh) out.push(sh);
    }
    return out;
  }

  var scatterRegionChipsOverlay = null;
  var scatterRegionChipsSyncQueued = false;

  function scheduleScatterRegionLabelChipsSync() {
    if (scatterRegionChipsSyncQueued) return;
    scatterRegionChipsSyncQueued = true;
    requestAnimationFrame(function() {
      scatterRegionChipsSyncQueued = false;
      syncScatterRegionLabelChips();
    });
  }

  function soloCommittedScatterRegion(regionIdx) {
    if (!committedScatterRegions.length) return;
    if (regionIdx < 0 || regionIdx >= committedScatterRegions.length) return;
    var keep = committedScatterRegions[regionIdx];
    var rawClone = cloneScatterSelectionShapes([keep.raw])[0];
    committedScatterRegions = [{
      raw: rawClone,
      nParticles: 0,
      rows: [],
      labelX: keep.labelX,
      labelY: keep.labelY,
      colorHex: keep.colorHex
    }];
    recomputeCommittedScatterRegionRowsFromGeometry();
    var rows = (committedScatterRegions[0].rows && committedScatterRegions[0].rows.slice)
      ? committedScatterRegions[0].rows.slice()
      : [];
    applyRowsSelection(rows, "Lasso", LASSO_SELECTION_DEBOUNCE_MS + 120);
    recomputeCommittedScatterRegionRowsFromGeometry();
    syncCommittedScatterRegionOverlays({ clearSelections: true });
  }

  function removeCommittedScatterRegion(regionIdx) {
    if (!committedScatterRegions.length) return;
    if (regionIdx < 0 || regionIdx >= committedScatterRegions.length) return;
    committedScatterRegions.splice(regionIdx, 1);
    if (!committedScatterRegions.length) {
      applyRowsSelection([], "Lasso", LASSO_SELECTION_DEBOUNCE_MS + 120);
      syncCommittedScatterRegionOverlays({ clearSelections: true });
      return;
    }
    recomputeCommittedScatterRegionRowsFromGeometry();
    var merged = new Set();
    for (var ri = 0; ri < committedScatterRegions.length; ri++) {
      var rs = committedScatterRegions[ri].rows;
      if (!rs || !rs.length) continue;
      for (var rj = 0; rj < rs.length; rj++) merged.add(rs[rj]);
    }
    applyRowsSelection(Array.from(merged), "Lasso", LASSO_SELECTION_DEBOUNCE_MS + 120);
    recomputeCommittedScatterRegionRowsFromGeometry();
    syncCommittedScatterRegionOverlays({ clearSelections: true });
  }

  function syncScatterRegionLabelChips() {
    if (!scatterRegionChipsOverlay) {
      scatterRegionChipsOverlay = document.getElementById("scatter-region-chips-overlay");
    }
    if (!scatterRegionChipsOverlay) return;
    scatterRegionChipsOverlay.innerHTML = "";
    var nReg = committedScatterRegions.length;
    if (nReg < 2) {
      scatterRegionChipsOverlay.setAttribute("aria-hidden", "true");
      return;
    }
    scatterRegionChipsOverlay.setAttribute("aria-hidden", "false");
    var rectO = scatterRegionChipsOverlay.getBoundingClientRect();
    if (!rectO.width || !rectO.height) return;
    for (var aj = 0; aj < nReg; aj++) {
      (function (regionIdx) {
        var reg = committedScatterRegions[regionIdx];
        var c0 = scatterRawSelectionCentroid(reg.raw);
        if (!c0 || !isFinite(c0.x) || !isFinite(c0.y)) return;
        var useX = reg.labelX != null && isFinite(reg.labelX) ? reg.labelX : c0.x;
        var useY = reg.labelY != null && isFinite(reg.labelY) ? reg.labelY : c0.y;
        var px = scatterPlotClientXYFromData(useX, useY);
        if (!px) return;
        var pst = scatterRegionPlotStyle(regionIdx);
        var catKey = "__cdrgnScatterRegion:" + regionIdx;
        var cell = document.createElement("div");
        cell.className =
          "cryo-cc-discrete-cell cryo-cc-discrete-cell--plastic cryo-explorer-scatter-region-chip";
        cell.setAttribute("data-region-idx", String(regionIdx));
        cell.title = "Region " + (regionIdx + 1) + " — drag count to reposition";

        var rowInner = document.createElement("div");
        rowInner.className = "cryo-explorer-scatter-region-chip__row";

        var sw = document.createElement("div");
        sw.className = "cryo-cc-discrete-switch";
        var sp = document.createElement("span");
        sp.className = "cryo-cc-discrete-switch-label";
        sp.setAttribute("aria-hidden", "true");
        sp.textContent = "\u00a0";
        var cn = document.createElement("span");
        cn.className = "cryo-cc-discrete-switch-count";
        cn.textContent = fmtRegionPtsLabel(reg.nParticles);
        sw.appendChild(sp);
        sw.appendChild(cn);

        var actions = document.createElement("div");
        actions.className = "cryo-explorer-scatter-region-chip__actions";

        var wheelSolo = document.createElement("div");
        wheelSolo.className = "cryo-explorer-scatter-region-chip__wheel-solo";

        var wheelSlot = document.createElement("div");
        wheelSlot.className = "cryo-cc-discrete-wheel-slot";
        var pick = document.createElement("button");
        pick.type = "button";
        pick.className = "cryo-cc-discrete-colorwheel-btn";
        pick.title = "Choose colour…";
        pick.setAttribute(
          "aria-label",
          "Choose colour for selection region " + (regionIdx + 1)
        );
        pick.innerHTML = CryoColorCovariateLegend.discreteColorWheelSvgInnerHTML().replace(
          /cryo-cc-rainbow/g,
          "cryo-cc-rainbow-r" + regionIdx + "-" + String(Math.random()).slice(2, 8)
        );
        pick.addEventListener("mousedown", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
        });
        pick.addEventListener("click", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
          if (!explorerColorLegend) return;
          var hx = pst.line;
          explorerColorLegend._openDiscreteColorPopover(pick, cell, catKey, hx);
        });
        wheelSlot.appendChild(pick);

        var soloBtn = document.createElement("button");
        soloBtn.type = "button";
        soloBtn.className = "cryo-cc-discrete-solo-btn";
        soloBtn.title = "Keep only this lasso/box region";
        soloBtn.setAttribute(
          "aria-label",
          "Select only region " + (regionIdx + 1)
        );
        soloBtn.textContent = "1";
        soloBtn.addEventListener("mousedown", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
        });
        soloBtn.addEventListener("click", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
          soloCommittedScatterRegion(regionIdx);
        });

        wheelSolo.appendChild(wheelSlot);
        wheelSolo.appendChild(soloBtn);

        var saveBtn = document.createElement("button");
        saveBtn.type = "button";
        saveBtn.className = "cryo-explorer-scatter-region-chip__save";
        saveBtn.title = "Save this region's indices as…";
        saveBtn.setAttribute(
          "aria-label",
          "Save indices for region " + (regionIdx + 1) + " as…"
        );
        CryoDashboardIcons.decorateSaveButton(saveBtn, { iconOnly: true });
        saveBtn.addEventListener("mousedown", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
        });
        saveBtn.addEventListener("click", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
          saveCommittedScatterRegion(regionIdx);
        });

        var rmBtn = document.createElement("button");
        rmBtn.type = "button";
        rmBtn.className = "cryo-explorer-scatter-region-chip__remove";
        rmBtn.title = "Remove this region from the selection";
        rmBtn.setAttribute("aria-label", "Remove region " + (regionIdx + 1) + " from selection");
        rmBtn.textContent = "\u00d7";
        rmBtn.addEventListener("mousedown", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
        });
        rmBtn.addEventListener("click", function (ev) {
          ev.preventDefault();
          ev.stopPropagation();
          removeCommittedScatterRegion(regionIdx);
        });

        actions.appendChild(wheelSolo);
        actions.appendChild(saveBtn);
        actions.appendChild(rmBtn);

        rowInner.appendChild(sw);
        rowInner.appendChild(actions);
        cell.appendChild(rowInner);

        if (explorerColorLegend) {
          explorerColorLegend._applyDiscreteCellPaint(cell, pst.line);
        }

        cell.addEventListener("pointerdown", scatterRegionChipPointerDown);

        var left = px.clientX - rectO.left;
        var top = px.clientY - rectO.top;
        cell.style.position = "absolute";
        cell.style.left = left + "px";
        cell.style.top = top + "px";
        cell.style.transform = "translate(-50%, -50%)";

        scatterRegionChipsOverlay.appendChild(cell);
      })(aj);
    }
  }

  function scheduleCommittedScatterRegionOverlaySync() {
    if (committedScatterOverlayRaf != null) return;
    committedScatterOverlayRaf = requestAnimationFrame(function() {
      committedScatterOverlayRaf = null;
      syncCommittedScatterRegionOverlays({ clearSelections: false });
    });
  }

  var scatterglSelectionPaintFlushTok = 0;

  /**
   * Scattergl often keeps lasso/box selection paint until the drag layer resets.
   * Nudge ``dragmode`` through ``false`` then back so the WebGL selection overlay is dropped.
   */
  function pulseScatterglDragmodeToFlushSelectionPaint() {
    if (!gd.data || !gd.data[0] || gd.data[0].type !== "scattergl") return;
    var dm = gd.layout && gd.layout.dragmode != null ? gd.layout.dragmode : "zoom";
    markHighlightNudgeNeeded();
    try {
      Plotly.relayout(gd, { selections: [], dragmode: false });
      Plotly.relayout(gd, { dragmode: dm });
    } catch (e) {
      try {
        Plotly.relayout(gd, { dragmode: "pan" });
        Plotly.relayout(gd, { dragmode: dm });
      } catch (e2) { /* ignore */ }
    }
    nudgeHighlightTraceAfterScatterglSelectRestyle();
  }

  /** After ``relayout``, scattergl may repaint the selection mask on the next tick — pulse a few times. */
  function scheduleScatterglSelectionPaintFlushAfterClear() {
    scatterglSelectionPaintFlushTok++;
    var tok = scatterglSelectionPaintFlushTok;
    function run() {
      if (tok !== scatterglSelectionPaintFlushTok) return;
      pulseScatterglDragmodeToFlushSelectionPaint();
    }
    window.requestAnimationFrame(function() {
      window.requestAnimationFrame(function() {
        run();
        window.setTimeout(run, 0);
        window.setTimeout(run, 95);
        window.setTimeout(run, 210);
      });
    });
  }

  /** True when the plot shows a lasso / box outline or holds Plotly selection geometry. */
  function scatterHasSelectionGeometryOnPlot() {
    var lay = gd.layout || {};
    var full = gd._fullLayout || {};
    if ((lay.selections && lay.selections.length) || (full.selections && full.selections.length)) {
      return true;
    }
    try {
      return !!gd.querySelector(".select-outline, .selectionlayer path");
    } catch (eSel) {
      return true;
    }
  }

  function clearScatterGeometricSelection() {
    if (committedScatterOverlayRaf != null) {
      cancelAnimationFrame(committedScatterOverlayRaf);
      committedScatterOverlayRaf = null;
    }
    var hadRegions = committedScatterRegions.length > 0;
    committedScatterRegions = [];
    var rawShapes = (gd.layout && gd.layout.shapes) ? gd.layout.shapes.slice() : [];
    var basesh = scatterExplorerShapesPurgeForGeometryClear(rawShapes);
    /* No region, no region shape and no lasso / box outline on the plot (e.g. a selection
       made with the legend): there is nothing geometric to remove. The relayouts below and
       the selection-paint flush after them redraw the whole scatter about ten times. */
    if (!hadRegions && basesh.length === rawShapes.length && !scatterHasSelectionGeometryOnPlot()) {
      syncScatterRegionLabelChips();
      return;
    }
    var annb = scatterExplorerBaseAnnotations();
    var selRev = (gd.layout && gd.layout.selectionrevision != null
      ? gd.layout.selectionrevision + 1
      : Date.now());
    markHighlightNudgeNeeded();
    try {
      plotlyRelayoutShapesHardReplaceThenPatch({
        shapes: basesh,
        annotations: annb,
        selections: [],
        selectionrevision: selRev
      });
    } catch (e) {
      try {
        Plotly.relayout(gd, { selections: [], selectionrevision: Date.now() });
      } catch (e2) { /* ignore */ }
    }
    nudgeHighlightTraceAfterScatterglSelectRestyle();
    scheduleScatterglSelectionPaintFlushAfterClear();
    /* No region is left, so there is no chip to place: take the old ones off now instead of
       on the next frame, so that the page never shows chips of regions it no longer has. */
    syncScatterRegionLabelChips();
  }

  /* Set while a cleared selection is still drawn on a plot that is being replaced. */
  var scatterGeometryClearDeferred = false;

  /**
   * Forget the committed regions when a new scatter is about to replace the plot.
   *
   * ``clearScatterGeometricSelection`` removes the shapes and the selection paint from the
   * plot on screen with a dozen relayouts and redraws spread over 0.3 s. When the plot is
   * replaced anyway that work is thrown away, and with many points it holds back the
   * request for the new figure. The new figure is drawn without the old geometry
   * (``explorerCompleteFigureForOneDraw``); if it never arrives, ``loadPlot`` clears
   * the old plot after all.
   */
  function clearScatterGeometricSelectionBeforeReload() {
    if (committedScatterOverlayRaf != null) {
      cancelAnimationFrame(committedScatterOverlayRaf);
      committedScatterOverlayRaf = null;
    }
    committedScatterRegions = [];
    /* Cancel selection-paint flushes still queued for the old plot. */
    scatterglSelectionPaintFlushTok++;
    scatterGeometryClearDeferred = true;
    /* The region outlines do have to be taken off the plot here. Plotly leaves the SVG node
       of a shape drawn between grid and traces in place when a later draw merely has fewer
       shapes, so they are deleted one by one, which redraws no points. */
    try {
      var cur = (gd.layout && gd.layout.shapes) ? gd.layout.shapes : [];
      var keep = scatterExplorerShapesPurgeForGeometryClear(cur.slice());
      if (keep.length !== cur.length) {
        plotlyRelayoutShapesHardReplaceThenPatch({ shapes: keep });
      }
    } catch (eShapes) { /* ignore */ }
    syncScatterRegionLabelChips();
  }

  /**
   * Clear geometric selections without allowing a follow-up ``plotly_deselect``
   * to reset legend-driven threshold / range state.
   *
   * The timer turns selection events back on only if this call turned them off. When
   * they were off already, whoever turned them off (the selection of an earlier legend
   * filter, a redraw) turns them back on; turning them off again here could come after
   * that, and the plot then ignored every later lasso or box (a category switched on
   * and straight off again did this).
   */
  function clearScatterGeometricSelectionSuppressed() {
    var wasSuppressed = suppressSelectionEvents;
    suppressSelectionEvents = true;
    clearScatterGeometricSelection();
    setTimeout(function() {
      if (!wasSuppressed) suppressSelectionEvents = false;
    }, LASSO_SELECTION_DEBOUNCE_MS + 80);
  }

  function applyPreselectedTraceIndices() {
    var meta = gd.layout && gd.layout.meta;
    var pre = meta && meta.cdrgn_preselected;
    if (!pre || !pre.length) return;
    try {
      applyScatterSelectionHighlight(pre);
    } catch (err) {
      console.error(err);
    }
    nudgeHighlightTraceAfterScatterglSelectRestyle();
  }

  function applySavedSelectionToCurrentTrace() {
    if (!gd.data || !gd.data[0] || !gd.data[0].customdata) return;
    var rows = saveSelectionRows && saveSelectionRows.length ? saveSelectionRows : [];
    if (!rows.length) {
      beginScatterSelectionRenderingOverlay();
      try { clearScatterSelectionHighlight(false); } catch (err) { /* ignore */ }
      finally { endScatterSelectionRenderingOverlay(); }
      lassoSelectedRowSet = null;
      nudgeHighlightTraceAfterScatterglSelectRestyle();
      refreshGridHighlightMarkerStylesFromLastRows();
      return;
    }
    var cd = gd.data[0].customdata;
    var selected = selectionRowsToTraceIndices(rows);
    beginScatterSelectionRenderingOverlay();
    try {
      applyScatterSelectionHighlight(selected);
    } catch (err) {
      console.error(err);
    } finally {
      endScatterSelectionRenderingOverlay();
    }
    lassoSelectedRowSet = new Set();
    for (var si = 0; si < selected.length; si++) {
      var r = PLOTLY.rowValue(cd, selected[si], 1);
      lassoSelectedRowSet.add(r);
    }
    nudgeHighlightTraceAfterScatterglSelectRestyle();
    refreshGridHighlightMarkerStylesFromLastRows();
  }

  /* ---------- highlight trace + montage grid coupling ---------- */
  function showGridHighlightsEnabled() {
    if (!imageGridMenuIsOpen()) return false;
    return !!(imagesViewEnabled && preloaded && preloaded.traceMap && preloaded.traceMap.length);
  }

  function showGridHighlightsOnPlot() {
    return !suppressPlotGridHighlights && showGridHighlightsEnabled();
  }

  function syncHighlightTraceAnnotations() {
    if (!highlightTraceAdded || !gd.data || !gd.data[1]) return;
    var showHighlights = showGridHighlightsOnPlot();
    var text = [];
    if (showHighlights && lastMontageRows && lastMontageRows.length) {
      for (var i = 0; i < lastMontageRows.length && i < labels.length; i++) {
        text.push(labels[i]);
      }
    }
    /* Restyling this small trace still makes Plotly redraw every point of the scatter, so
       it is skipped when the trace already has this state (e.g. hidden with no labels,
       as on an axis change that is about to replace the plot anyway). */
    if (!highlightTraceAlreadyAnnotated(text, showHighlights)) {
      try {
        Plotly.restyle(gd, {
          mode: ["markers"],
          text: [text],
          visible: [showHighlights],
          selectedpoints: [null],
          "unselected.marker.opacity": [1],
          "unselected.textfont.opacity": [1]
        }, [1]);
      } catch (err) {
        console.error(err);
      }
    }
    refreshGridHighlightMarkerStylesFromLastRows();
    syncGridLetterGlyphOverlay();
  }

  function highlightTraceAlreadyAnnotated(text, visible) {
    var tr = gd.data ? gd.data[1] : null;
    if (!tr || tr.mode !== "markers") return false;
    if ((tr.visible === undefined ? true : tr.visible) !== visible) return false;
    if (tr.selectedpoints != null) return false;
    var un = tr.unselected || {};
    if (!un.marker || un.marker.opacity !== 1 || !un.textfont || un.textfont.opacity !== 1) return false;
    var cur = tr.text || [];
    if (typeof cur === "string" || cur.length !== text.length) return false;
    for (var i = 0; i < text.length; i++) {
      if (String(cur[i]) !== String(text[i])) return false;
    }
    return true;
  }

  /** The (initially empty) trace that marks the image-grid particles on the scatter. */
  function highlightTraceSpec() {
    return {
      type: "scatter",
      x: [], y: [],
      mode: "markers",
      text: [],
      textposition: "middle center",
      textfont: {
        size: gridHighlightTextSizePx(gridSize),
        color: GRID_HIGHLIGHT_TEXT_COLOR,
        family: "Georgia, 'Times New Roman', serif"
      },
      selectedpoints: null,
      unselected: { marker: { opacity: 1 }, textfont: { opacity: 1 } },
      marker: {
        size: gridHighlightMarkerSizePx(gridSize),
        opacity: GRID_HIGHLIGHT_MARKER_OPACITY,
        color: ACCENT,
        line: {width: GRID_HIGHLIGHT_LINE_WIDTH, color: GRID_HIGHLIGHT_MARKER_LINE_COLOR}
      },
      visible: showGridHighlightsOnPlot(),
      hoverinfo: "skip",
      showlegend: false
    };
  }

  function ensureHighlightTrace() {
    if (highlightTraceAdded) return;
    highlightTraceAdded = true;
    wireGridLetterGlyphOverlayHook();
    Plotly.addTraces(gd, [highlightTraceSpec()]);
    syncGridLetterGlyphOverlay();
  }

  /**
   * Complete a scatter figure from the server so that one draw shows the final state.
   *
   * After drawing the server's figure the page used to add the highlight trace, re-apply
   * the saved selection and re-draw the region overlays, each as a separate Plotly call
   * that redraws every point. Putting the same things into the figure first makes those
   * calls find nothing left to do. Returns what was added, for ``loadPlot`` to record.
   */
  function explorerCompleteFigureForOneDraw(fig) {
    var done = { highlightTrace: false };
    if (!fig || !fig.data || fig.data.length !== 1 || !fig.layout) return done;
    var tr = fig.data[0];

    /* Saved selection -> ``selectedpoints`` (what ``applySavedSelectionToCurrentTrace`` sets). */
    var rows = preselectRowsForNextFetch.length
      ? preselectRowsForNextFetch
      : (saveSelectionRows && saveSelectionRows.length ? saveSelectionRows : []);
    if (rows.length && tr.customdata) {
      var want = new Set();
      for (var ri = 0; ri < rows.length; ri++) {
        var rn = Number(rows[ri]);
        if (isFinite(rn)) want.add(rn);
      }
      var cd = tr.customdata;
      var n = customdataLength(cd);
      var picked = [];
      for (var i = 0; i < n; i++) {
        var rv = PLOTLY.rowValue(cd, i, 1);
        var rvn = rv == null ? NaN : Number(rv);
        if (isFinite(rvn) && want.has(rvn)) picked.push(i);
      }
      if (picked.length) tr.selectedpoints = picked;
    }

    /* Region overlays, and no selection geometry carried over from the previous plot
       (a new ``selectionrevision`` stops Plotly from restoring it). */
    var baseShapes = scatterExplorerShapesPurgeForGeometryClear(fig.layout.shapes || []);
    fig.layout.shapes = baseShapes.concat(committedScatterRegionOverlayShapes());
    fig.layout.selections = [];
    fig.layout.selectionrevision = Date.now();

    fig.data = [tr, highlightTraceSpec()];
    done.highlightTrace = true;
    return done;
  }

  /**
   * Fix the axes to the range Plotly gave the particles. The grid letters are a second
   * trace, empty when a figure is drawn and filled later: with autorange on, a letter on
   * an outermost point widens the axes (Plotly pads by marker size), so the plot would
   * move whenever the grid draws other particles. The layout is changed in place, with
   * no redraw; axes the user has zoomed are left alone, and the next figure from the
   * server replaces the layout (an axis change autoranges again).
   */
  function pinScatterAxesToParticles() {
    var full = gd._fullLayout;
    if (!full || !gd.layout) return;
    ["xaxis", "yaxis"].forEach(function(name) {
      var ax = full[name];
      if (!ax || !Array.isArray(ax.range) || ax.range.length !== 2) return;
      var own = gd.layout[name] || (gd.layout[name] = {});
      if (own.autorange === false) return;
      own.range = ax.range.slice();
      own.autorange = false;
    });
  }

  /* ---------- scatter load ---------- */
  function loadPlot(axesChanged) {
    var gen = ++scatterLoadGeneration;
    if (axesChanged) {
      committedScatterRegions = [];
    }
    var preservedDragMode = (
      gd.layout && gd.layout.dragmode
    ) ? String(gd.layout.dragmode) : "";
    var hasActiveSelection = !!(saveSelectionRows && saveSelectionRows.length);
    suppressSelectionEvents = true;
    highlightTraceAdded = false;
    clearGridLetterGlyphOverlay();
    cancelLassoSelectionDebounce();
    cancelPendingHighlightRestyle();
    cancelPendingScatterAfterPlot();
    clearScatterPlotWatchdog();
    plotStatus.textContent = "";
    hideColorHistogram();
    setRendering(true);
    scatterPlotWatchdog = setTimeout(function() {
      scatterPlotWatchdog = null;
      if (!overlay.classList.contains("cryo-plot-rendering-overlay--show")) return;
      cancelPendingScatterAfterPlot();
      setRendering(false);
      suppressSelectionEvents = false;
      plotStatus.textContent = "Plot took too long — try a hard refresh.";
    }, SCATTER_PLOT_TIMEOUT_MS);
    var x = sx.value, y = sy.value, c = sc.value;
    var q = "x=" + encodeURIComponent(x)
      + "&y=" + encodeURIComponent(y)
      + "&color=" + encodeURIComponent(c)
      + "&explorer_scatter=1"
      + "&marker_size=2"
      + "&palette=" + encodeURIComponent(selectedScatterPalette());
    if (preselectRowsForNextFetch.length) {
      q += "&preselect_rows=" + preselectRowsForNextFetch.map(Number).join(",");
    }
    requestAnimationFrame(function() {
      requestAnimationFrame(function() {
        /* Compact column format: a colour-only change downloads just the colour. */
        CryoFigureColumns.fetchFigure(
          pageCfg.urls.apiScatter + "?" + q, null, "explorer-scatter",
          "Scatter API did not return JSON"
        )
          .then(function(fig) {
            /* A newer request has been issued since this one (two quick axis or colour
               changes): drop this figure so it cannot replace the newer one. */
            if (gen !== scatterLoadGeneration) return;
            fig.layout.title = "";
            fig.layout.margin = Object.assign({}, fig.layout.margin || {}, {
              l: 38,
              r: 10,
              t: 4,
              b: 38,
              pad: 0
            });
            var nextDragMode = preservedDragMode;
            if (hasActiveSelection) {
              if (nextDragMode !== "lasso" && nextDragMode !== "select") {
                nextDragMode = "select";
              }
            }
            if (nextDragMode) {
              fig.layout.dragmode = nextDragMode;
            }
            var axFont = {size: 21.45, family: "Barlow, sans-serif", color: "#243b53", weight: 700};
            fig.layout.xaxis = Object.assign(fig.layout.xaxis || {}, {
              title: { text: "<b>" + escapeHtmlText(x) + "</b>", font: axFont }
            });
            fig.layout.yaxis = Object.assign(fig.layout.yaxis || {}, {
              title: { text: "<b>" + escapeHtmlText(y) + "</b>", font: axFont }
            });
            if (/^umap/i.test(x)) fig.layout.xaxis.showticklabels = false;
            if (/^umap/i.test(y)) fig.layout.yaxis.showticklabels = false;
            function finishScatterDraw() {
              if (gen !== scatterLoadGeneration) return;
              cancelPendingScatterAfterPlot();
              pinScatterAxesToParticles();
              if (highlightTraceAdded && (!gd.data || gd.data.length < 2)) {
                highlightTraceAdded = false;
              }
              wireUpPlotlyEvents();
              suppressSelectionEvents = true;
              renderedScatterAxes = {x: x, y: y};
              clearScatterPlotWatchdog();
              scatterRenderingEverCompleted = true;
              setRendering(false);
              buildTraceMap();
              updateParticleSelFieldset();
              if (preselectRowsForNextFetch.length) {
                saveSelectionRows = preselectRowsForNextFetch.slice();
                updateParticleSelFieldset();
                applyPreselectedTraceIndices();
                preselectRowsForNextFetch = [];
              }
              applySavedSelectionToCurrentTrace();
              syncCommittedScatterRegionOverlays({ clearSelections: true });
              syncColorCovariateSidePanel();
              if (imagesViewEnabled && preloaded && preloaded.traceMap) {
                if (lassoSelectedRowSet && lassoSelectedRowSet.size) {
                  activePool = preloaded.traceMap.filter(function(item) {
                    return lassoSelectedRowSet.has(item.row);
                  });
                  if (activePool.length) {
                    preloadStatus.textContent = formatCachedSelectionStatusCore(activePool.length) + ".";
                  } else {
                    setPreloadStatusCachedTotalOnly();
                  }
                }
                if (lastMontageRows.length) {
                  restoreMontageAfterScatterReload();
                } else {
                  showRandomPreloaded();
                }
              } else if (!imagesViewEnabled) {
                if (lastMontageRows.length) {
                  ensureHighlightTrace();
                  var keepItems = [];
                  for (var li = 0; li < lastMontageRows.length; li++) {
                    var itKeep = montageItemForRow(lastMontageRows[li]);
                    if (itKeep) keepItems.push(itKeep);
                  }
                  if (keepItems.length) updateMontage(keepItems);
                } else {
                  updateMontage([]);
                }
              }
              if (showVolumeExplorer) syncVolumeExploreButtons();
              var montageOverlayBusy = montagePreloadOverlayEl.classList.contains("cryo-plot-rendering-overlay--show");
              if (!montageOverlayBusy) syncImageCacheButton(false);
              // Re-check button state with retries to handle race condition
              // where plot data isn't fully populated when finishScatterDraw runs.
              // Plotly may use TypedArrays instead of regular JS arrays.
              var retries = 0;
              function retrySyncCacheButton() {
                if (montageOverlayBusy || retries >= 10) return;
                retries++;
                var hasData = plotHasScatterData();
                if (!hasData) {
                  setTimeout(retrySyncCacheButton, 200);
                } else {
                  syncImageCacheButton(false);
                }
              }
              setTimeout(retrySyncCacheButton, 100);
              syncScatterControlsAlignment();
              requestAnimationFrame(function() {
                try { Plotly.Plots.resize(gd); } catch (e) { /* ignore */ }
                if (!colorHistPanel.hidden) {
                  try { Plotly.Plots.resize(colorHistDiv); } catch (e2) { /* ignore */ }
                }
              });
              explorerApplyDiscreteMarkerColoursFromOverrides();
              setTimeout(function() { suppressSelectionEvents = false; }, 0);
            }
            var opts = {responsive: true, doubleClick: false};
            var p;
            var oneDraw = explorerCompleteFigureForOneDraw(fig);
            if (!gd.data || gd.data.length === 0) {
              p = Plotly.newPlot(gd, fig.data, fig.layout, opts);
            } else {
              p = Plotly.react(gd, fig.data, fig.layout, opts);
            }
            /* The highlight trace came with the figure, and a full draw leaves it
               correctly styled: nothing for ``ensureHighlightTrace`` or the nudge to do. */
            if (oneDraw.highlightTrace) {
              highlightTraceAdded = true;
              wireGridLetterGlyphOverlayHook();
            }
            highlightNudgePending = false;
            scatterGeometryClearDeferred = false;
            pendingScatterAfterPlot = finishScatterDraw;
            gd.on("plotly_afterplot", pendingScatterAfterPlot);
            setTimeout(function() {
              if (gen !== scatterLoadGeneration) return;
              if (pendingScatterAfterPlot && gd.data && gd.data.length) finishScatterDraw();
            }, 800);
            if (p && typeof p.then === "function") {
              return p.catch(function(err) { cancelPendingScatterAfterPlot(); throw err; });
            }
            return Promise.resolve();
          })
          .catch(function(e) {
            console.error(e);
            /* A failed request that has been superseded must not end the newer
               request's loading state. */
            if (gen !== scatterLoadGeneration) return;
            cancelPendingScatterAfterPlot();
            clearScatterPlotWatchdog();
            setRendering(false);
            suppressSelectionEvents = false;
            if (!gd.data || gd.data.length < 2) highlightTraceAdded = false;
            /* The old plot stays on screen: now clear the selection geometry on it that
               ``triggerRedraw`` left for the new plot to replace. */
            if (scatterGeometryClearDeferred) {
              scatterGeometryClearDeferred = false;
              try { clearScatterGeometricSelection(); } catch (eClr) { /* ignore */ }
            }
            plotStatus.textContent = e.message || "Could not load scatter.";
          });
      });
    });
  }

  function cancelLassoSelectionDebounce() {
    if (lassoSelectionDebounceTimer) {
      clearTimeout(lassoSelectionDebounceTimer);
      lassoSelectionDebounceTimer = null;
    }
  }

  function cancelPendingHighlightRestyle() {
    if (highlightRestyleRaf != null) {
      cancelAnimationFrame(highlightRestyleRaf);
      highlightRestyleRaf = null;
    }
    pendingHighlightRestyle = null;
  }

  /** Copy indices immediately — Plotly may reuse the event object on the next tick. */


  function snapshotRowsFromPoints(ev) {
    var set = new Set();
    if (ev && ev.points) {
      for (var i = 0; i < ev.points.length; i++) {
        var p = ev.points[i];
        if (p.curveNumber !== 0) continue;
        var snapRow = plotlyDataRowAsArray(p.customdata);
        if (snapRow.length > 1) {
          var rSnap = Number(snapRow[1]);
          if (isFinite(rSnap)) set.add(rSnap);
        }
      }
    }
    return Array.from(set);
  }

  function selectionRowsToTraceIndices(rows) {
    rows = rows || [];
    if (rowToTraceIndexMap) {
      var selected = [];
      var seen = new Set();
      for (var rti = 0; rti < rows.length; rti++) {
        var rtv = Number(rows[rti]);
        if (!isFinite(rtv)) continue;
        var ti = rowToTraceIndexMap.get(rtv);
        if (ti === undefined) continue;
        if (seen.has(ti)) continue;
        seen.add(ti);
        selected.push(ti);
      }
      return selected;
    }
    if (!gd.data || !gd.data[0] || !gd.data[0].customdata) return [];
    // Fallback: O(N) scan when the lookup map hasn't been built yet.
    var rowSet = new Set();
    for (var rti = 0; rti < rows.length; rti++) {
      var rtv = Number(rows[rti]);
      if (isFinite(rtv)) rowSet.add(rtv);
    }
    var selected = [];
    var cd = scatterPlotCustomdata();
    if (!cd) return [];
    var len = customdataLength(cd);
    for (var i = 0; i < len; i++) {
      var row = PLOTLY.rowValue(cd, i, 1);
      var rowN = row == null ? NaN : Number(row);
      if (isFinite(rowN) && rowSet.has(rowN)) selected.push(i);
    }
    return selected;
  }

  /** True when trace 0 already has exactly these ``selectedpoints`` (in any order). */
  function scatterSelectedPointsAlready(traceIndices) {
    var cur = gd.data && gd.data[0] ? gd.data[0].selectedpoints : null;
    var nCur = cur && cur.length ? cur.length : 0;
    var nNew = traceIndices && traceIndices.length ? traceIndices.length : 0;
    if (!nCur && !nNew) return true;
    if (nCur !== nNew) return false;
    var have = new Set();
    for (var i = 0; i < nCur; i++) have.add(Number(cur[i]));
    if (have.size !== nCur) return false;
    for (var j = 0; j < nNew; j++) {
      if (!have.has(Number(traceIndices[j]))) return false;
    }
    return true;
  }

  /** Scattergl dimming via ``selectedpoints`` (compact index list; preserves per-point colours). */
  function applyScatterSelectionHighlight(traceIndices) {
    if (!gd.data || !gd.data[0]) return null;
    traceIndices = traceIndices || [];
    /* Restyling ``selectedpoints`` redraws every point: skip it when nothing would change. */
    if (scatterSelectedPointsAlready(traceIndices)) return null;
    markHighlightNudgeNeeded();
    try {
      return Plotly.restyle(
        gd,
        { selectedpoints: [traceIndices.length ? traceIndices : null] },
        [0]
      );
    } catch (e) {
      return null;
    }
  }

  function clearScatterSelectionHighlight(flushScatterglPaint) {
    if (!gd.data || !gd.data[0]) return null;
    var ret = null;
    if (!scatterSelectedPointsAlready(null)) {
      markHighlightNudgeNeeded();
      try {
        ret = Plotly.restyle(gd, { selectedpoints: [null] }, [0]);
      } catch (e) { /* ignore */ }
    }
    /* The flush drops the lasso / box outline scattergl keeps painting; it redraws the
       scatter several times, so it is not run for a selection that had no geometry
       (one made with the legend's switches or the colour threshold). */
    if (
      flushScatterglPaint
      && gd.data[0].type === "scattergl"
      && (committedScatterRegions.length || scatterHasSelectionGeometryOnPlot())
    ) {
      scheduleScatterglSelectionPaintFlushAfterClear();
    }
    return ret;
  }

  function applyRowsSelection(rows, statusPrefix, holdSuppressMs) {
    rows = rows || [];
    cancelLassoSelectionDebounce();
    var rowSet = new Set(rows);
    var mode = "";
    if (rowSet.size) {
      if (statusPrefix === "Color threshold") mode = "threshold";
      else if (statusPrefix === "Discrete") mode = "discrete";
      else mode = "lasso";
    }
    setActiveSelectionMode(mode);
    saveSelectionRows = Array.from(rowSet);
    selectionTooltipText = "";
    updateParticleSelFieldset();
    var selectedTi = selectionRowsToTraceIndices(saveSelectionRows);
    suppressSelectionEvents = true;
    beginScatterSelectionRenderingOverlay();
    try {
      if (!saveSelectionRows.length) {
        clearScatterSelectionHighlight(true);
      } else {
        applyScatterSelectionHighlight(selectedTi);
      }
    } catch (err) {
      console.error(err);
    } finally {
      endScatterSelectionRenderingOverlay();
    }
    var sp = gd.data && gd.data[0] ? gd.data[0].selectedpoints : null;
    if (sp) nudgeHighlightTraceAfterScatterglSelectRestyle();
    /* Legend-driven discrete/threshold restyles still emit plotly_selected after a tick; its
       debounced handler (200ms) would overwrite saveSelectionRows and clear toggle checkboxes
       unless we keep suppression past that window. */
    var suppressClearMs = 0;
    if (selectedTi.length && (statusPrefix === "Discrete" || statusPrefix === "Color threshold")) {
      suppressClearMs = LASSO_SELECTION_DEBOUNCE_MS + 100;
    }
    if (holdSuppressMs != null && isFinite(Number(holdSuppressMs))) {
      suppressClearMs = Math.max(suppressClearMs, Number(holdSuppressMs));
    }
    setTimeout(function() { suppressSelectionEvents = false; }, suppressClearMs);

    if (!saveSelectionRows.length) {
      activePool = null;
      lassoSelectedRowSet = null;
      if (imagesViewEnabled && preloaded) {
        setPreloadStatusCachedTotalOnly();
      }
      invalidateVolumeArtifacts();
      syncMontageResampleFromCacheButton();
      return;
    }

    lassoSelectedRowSet = new Set(saveSelectionRows);
    if (imagesViewEnabled && preloaded && preloaded.traceMap) {
      activePool = preloaded.traceMap.filter(function(item) {
        return rowSet.has(item.row);
      });
      preloadStatus.textContent = (statusPrefix || "Selection") + ": "
        + formatCachedSelectionStatusCore(activePool.length) + ".";
      if (activePool.length) {
        showRandomFromPool();
      } else {
        invalidateVolumeArtifacts();
        var fillSel = pickMontageItemsSelectionFirstFromCache(neighborK);
        if (fillSel.length) updateMontage(fillSel);
      }
    } else if (lastMontageRows.length || montageDisplayMode === "volumes") {
      ensureHighlightTrace();
      var picked = pickRandomMontageItemsFilled(neighborK);
      if (picked.length) updateMontage(picked);
      else invalidateVolumeArtifacts();
    } else {
      invalidateVolumeArtifacts();
    }
    syncMontageResampleFromCacheButton();
  }

  function clearExplorerSelection() {
    cancelLassoSelectionDebounce();
    hideBoxSelectTooltip();
    selectionTooltipText = "";
    setActiveSelectionMode("");
    colorThresholdLevel = null;
    colorThresholdRange = null;
    colorThresholdColorCol = null;
    if (explorerColorLegend) {
      explorerColorLegend.clearThreshold();
      explorerColorLegend.setDiscreteCheckedKeys([]);
    }
    colorThresholdStatus.textContent = "";
    syncColorHistModeCheckboxCaption();
    /* Empty rows first so deselect/selected handlers see no saved selection; hold ``suppress``
       past the lasso debounce so a stale ``plotly_selected`` timer cannot re-commit regions. */
    applyRowsSelection([], undefined, LASSO_SELECTION_DEBOUNCE_MS + 120);
    clearScatterGeometricSelection();
    syncCommittedScatterRegionOverlays({ clearSelections: true });
    if (imagesViewEnabled && preloaded) {
      showRandomPreloaded();
    } else if (imagesViewEnabled && lastMontageRows.length) {
      ensureHighlightTrace();
      var pickedClearMontage = pickRandomMontageItemsFilled(neighborK);
      if (pickedClearMontage.length) updateMontage(pickedClearMontage);
    }
    syncMontageResampleFromCacheButton();
    updateParticleSelFieldset();
  }

  function rowsMatchingColorThresholdFromTrace(items, level, useMax) {
    var rows = [];
    for (var i = 0; i < items.length; i++) {
      if (useMax ? items[i].value <= level : items[i].value >= level) rows.push(items[i].row);
    }
    return rows;
  }

  function rowsMatchingColorRangeFromTrace(items, lo, hi, invert) {
    var rows = [];
    var a = Math.min(lo, hi);
    var b = Math.max(lo, hi);
    for (var j = 0; j < items.length; j++) {
      var v = items[j].value;
      var inside = v >= a && v <= b;
      if (invert ? !inside : inside) rows.push(items[j].row);
    }
    return rows;
  }


  function queueHighlightRestyle(restyleData) {
    if (!restyleData) return;
    /*
     * A later call may enqueue only a styling "patch" (e.g.
     * refreshGridHighlightMarkerStylesFromLastRows()) right after updateMontage()
     * enqueued a full payload (including x/y positions).
     *
     * If we replaced pendingHighlightRestyle, we'd drop the x/y update and the
     * highlighted points would no longer correspond to the image-grid rows.
     */
    if (highlightRestyleRaf != null && pendingHighlightRestyle) {
      for (var k in restyleData) {
        if (Object.prototype.hasOwnProperty.call(restyleData, k)) {
          pendingHighlightRestyle[k] = restyleData[k];
        }
      }
    } else {
      pendingHighlightRestyle = restyleData;
    }
    if (highlightRestyleRaf != null) return;
    highlightRestyleRaf = requestAnimationFrame(function() {
      highlightRestyleRaf = null;
      var payload = pendingHighlightRestyle;
      pendingHighlightRestyle = null;
      if (!payload || !highlightTraceAdded || !gd.data || !gd.data[0]) return;
      stampHighlightTraceAntiDim(payload);
      beginScatterSelectionRenderingOverlay();
      try {
        Plotly.restyle(gd, payload, [1]);
      } catch (err) {
        console.error(err);
      } finally {
        endScatterSelectionRenderingOverlay();
        syncGridLetterGlyphOverlay();
      }
    });
  }

  function formatSelectionBound(v) {
    var n = Number(v);
    if (!isFinite(n)) return String(v);
    return Number(n.toPrecision(6)).toString();
  }

  function boxSelectionTooltip(ev) {
    if (!ev || !ev.range || !ev.range.x || !ev.range.y) return "";
    var xr = ev.range.x.slice().sort(function(a, b) { return a - b; });
    var yr = ev.range.y.slice().sort(function(a, b) { return a - b; });
    if (xr.length < 2 || yr.length < 2) return "";
    return "Box filter: "
      + formatSelectionBound(xr[0]) + " <= val_x <= " + formatSelectionBound(xr[1])
      + "; "
      + formatSelectionBound(yr[0]) + " <= val_y <= " + formatSelectionBound(yr[1])
      + " (val_x = " + sx.value + ", val_y = " + sy.value + ")";
  }

  function hideBoxSelectTooltip() {
    boxSelectTooltipEl.hidden = true;
    boxSelectTooltipEl.textContent = "";
  }

  function showBoxSelectTooltip(ev) {
    var text = boxSelectionTooltip(ev);
    if (!text) {
      hideBoxSelectTooltip();
      return;
    }
    var rect = scatterPlotStack.getBoundingClientRect();
    var src = ev && ev.event ? ev.event : null;
    var left = src && typeof src.clientX === "number" ? src.clientX - rect.left : 12;
    var top = src && typeof src.clientY === "number" ? src.clientY - rect.top : 12;
    left = Math.max(8, Math.min(left, rect.width - 24));
    top = Math.max(8, Math.min(top, rect.height - 8));
    boxSelectTooltipEl.textContent = text;
    boxSelectTooltipEl.style.left = left + "px";
    boxSelectTooltipEl.style.top = top + "px";
    boxSelectTooltipEl.hidden = false;
  }

  function findKNearestInPool(px, py, k) {
    var items = (preloaded && preloaded.traceMap && preloaded.traceMap.length)
      ? preloaded.traceMap
      : (activePool || []);
    if (!items.length) return [];
    var best = [];
    for (var j = 0; j < items.length; j++) {
      var ti = items[j].ti;
      var ddx = PLOTLY.traceValueAt(gd, 0, "x", ti) - px;
      var ddy = PLOTLY.traceValueAt(gd, 0, "y", ti) - py;
      var d2 = ddx * ddx + ddy * ddy;
      if (best.length < k) {
        best.push({j: j, d: d2});
        if (best.length === k) best.sort(function(a, b) { return a.d - b.d; });
      } else if (d2 < best[k - 1].d) {
        best[k - 1] = {j: j, d: d2};
        best.sort(function(a, b) { return a.d - b.d; });
      }
    }
    return best.map(function(b) { return items[b.j]; });
  }

  var scatterRegionLabelDrag = null;
  var scatterRegionLabelDragRaf = false;
  var scatterRegionLabelDocListeners = false;

  function scatterPlotDataXYFromClient(clientX, clientY) {
    if (!gd._fullLayout) return null;
    var rect = gd.getBoundingClientRect();
    var xpx = clientX - rect.left;
    var ypx = clientY - rect.top;
    var xa = gd._fullLayout.xaxis;
    var ya = gd._fullLayout.yaxis;
    if (!xa || !ya || !isFinite(xa._length) || !isFinite(ya._length) || xa._length <= 0 || ya._length <= 0) {
      return null;
    }
    var xfrac = (xpx - xa._offset) / xa._length;
    var yfrac = (ypx - ya._offset) / ya._length;
    if (xfrac < -0.02 || xfrac > 1.02 || yfrac < -0.02 || yfrac > 1.02) return null;
    xfrac = Math.max(0, Math.min(1, xfrac));
    yfrac = Math.max(0, Math.min(1, yfrac));
    var xr = Array.isArray(xa.range) ? xa.range.map(Number) : [0, 1];
    var yr = Array.isArray(ya.range) ? ya.range.map(Number) : [0, 1];
    var x0 = xr[0];
    var x1 = xr[1];
    var y0 = yr[0];
    var y1 = yr[1];
    var dx = x1 - x0;
    var dy = y1 - y0;
    var xd = dx === 0 ? x0 : x0 + xfrac * dx;
    var yd = dy === 0 ? y0 : y1 - yfrac * dy;
    return { x: xd, y: yd };
  }

  function scatterPlotClientXYFromData(xd, yd) {
    if (!gd._fullLayout) return null;
    var rect = gd.getBoundingClientRect();
    var xa = gd._fullLayout.xaxis;
    var ya = gd._fullLayout.yaxis;
    if (!xa || !ya || !isFinite(xa._length) || !isFinite(ya._length) || xa._length <= 0 || ya._length <= 0) {
      return null;
    }
    var xr = xa.range.map(Number);
    var yr = ya.range.map(Number);
    var x0 = xr[0];
    var x1 = xr[1];
    var y0 = yr[0];
    var y1 = yr[1];
    var dx = x1 - x0;
    var dy = y1 - y0;
    var xfrac = dx === 0 ? 0.5 : (xd - x0) / dx;
    var yfrac = dy === 0 ? 0.5 : (y1 - yd) / dy;
    xfrac = Math.max(0, Math.min(1, xfrac));
    yfrac = Math.max(0, Math.min(1, yfrac));
    return {
      clientX: rect.left + xa._offset + xfrac * xa._length,
      clientY: rect.top + ya._offset + yfrac * ya._length
    };
  }

  function scatterRegionChipPointerDown(ev) {
    if (suppressSelectionEvents || committedScatterRegions.length < 2) return;
    if (ev.pointerType === "mouse" && ev.button !== 0) return;
    if (
      ev.target
      && (ev.target.closest(".cryo-cc-discrete-colorwheel-btn")
        || ev.target.closest(".cryo-cc-discrete-solo-btn")
        || ev.target.closest(".cryo-explorer-scatter-region-chip__save")
        || ev.target.closest(".cryo-explorer-scatter-region-chip__remove"))
    ) {
      return;
    }
    var chip = ev.currentTarget;
    var idx = parseInt(chip.getAttribute("data-region-idx"), 10);
    if (!isFinite(idx) || idx < 0 || idx >= committedScatterRegions.length) return;
    ev.preventDefault();
    ev.stopPropagation();
    scatterRegionLabelDrag = { idx: idx, pointerId: ev.pointerId, captureEl: chip };
    try {
      chip.setPointerCapture(ev.pointerId);
    } catch (eCap) { /* ignore */ }
    ensureScatterRegionLabelDocListeners();
  }

  function onScatterRegionLabelPointerMove(ev) {
    if (!scatterRegionLabelDrag || ev.pointerId !== scatterRegionLabelDrag.pointerId) return;
    var xy = scatterPlotDataXYFromClient(ev.clientX, ev.clientY);
    if (!xy) return;
    committedScatterRegions[scatterRegionLabelDrag.idx].labelX = xy.x;
    committedScatterRegions[scatterRegionLabelDrag.idx].labelY = xy.y;
    if (!scatterRegionLabelDragRaf) {
      scatterRegionLabelDragRaf = true;
      requestAnimationFrame(function() {
        scatterRegionLabelDragRaf = false;
        if (scatterRegionLabelDrag) {
          syncCommittedScatterRegionOverlays({ clearSelections: false });
        }
      });
    }
  }

  function onScatterRegionLabelPointerUp(ev) {
    if (!scatterRegionLabelDrag) return;
    if (ev.pointerId != null && ev.pointerId !== scatterRegionLabelDrag.pointerId) return;
    var cap = scatterRegionLabelDrag.captureEl;
    scatterRegionLabelDrag = null;
    try {
      if (ev.pointerId != null && cap) cap.releasePointerCapture(ev.pointerId);
    } catch (eRel) { /* ignore */ }
    syncCommittedScatterRegionOverlays({ clearSelections: false });
  }

  function bindScatterRegionPlotPostRenderChipsOnce() {
    if (gd._cdrgnRegionChipsAfterPlotBound) return;
    gd._cdrgnRegionChipsAfterPlotBound = true;
    gd.on("plotly_afterplot", function() {
      scheduleScatterRegionLabelChipsSync();
    });
  }

  function ensureScatterRegionLabelDocListeners() {
    if (scatterRegionLabelDocListeners) return;
    scatterRegionLabelDocListeners = true;
    document.addEventListener("pointermove", onScatterRegionLabelPointerMove, true);
    document.addEventListener("pointerup", onScatterRegionLabelPointerUp, true);
    document.addEventListener("pointercancel", onScatterRegionLabelPointerUp, true);
  }

  /* ---------- plot events ---------- */
  var plotlyEventsWired = false;
  var scatterClickTimer = null;
  var scatterClickLastRow = null;
  var scatterClickPendingXY = null;
  var scatterBlockSingleClickUntil = 0;

  function suppressSelectionAfterScatterDoubleClick() {
    suppressSelectionEvents = true;
    setTimeout(function() {
      suppressSelectionEvents = false;
    }, LASSO_SELECTION_DEBOUNCE_MS + 500);
  }

  function handleScatterPointDoubleClick(pt) {
    var row = rowFromPlotlyPoint(pt);
    if (!isFinite(row)) return;
    cancelLassoSelectionDebounce();
    armMontageResampleSuppress(LASSO_SELECTION_DEBOUNCE_MS + 800);
    scatterBlockSingleClickUntil = Date.now() + 400;
    suppressSelectionAfterScatterDoubleClick();
    assignScatterRowToMontageSlotA(row)
      .finally(function() {
        armMontageResampleSuppress(400);
      })
      .catch(function(e) {
      console.error("montage slot A assign failed", e);
    });
  }

  function wireUpPlotlyEvents() {
    /* Each redraw replaces the traces, so the highlight trace is re-added every time
       (guarded by highlightTraceAdded, which loadPlot resets). The gd.on handlers below
       survive Plotly.react / newPlot, so they are attached once for the page's lifetime. */
    ensureHighlightTrace();
    bindScatterRegionPlotPostRenderChipsOnce();
    if (plotlyEventsWired) return;
    plotlyEventsWired = true;
    gd.on("plotly_click", function(ev) {
      if (!ev.points || !ev.points.length) return;
      var pt = ev.points[0];
      if (pt.curveNumber !== 0) return;
      var row = rowFromPlotlyPoint(pt);
      if (!isFinite(row)) return;
      if (scatterClickTimer !== null && scatterClickLastRow === row) {
        clearTimeout(scatterClickTimer);
        scatterClickTimer = null;
        scatterClickLastRow = null;
        scatterClickPendingXY = null;
        handleScatterPointDoubleClick(pt);
        return;
      }
      scatterClickLastRow = row;
      scatterClickPendingXY = { x: pt.x, y: pt.y };
      if (scatterClickTimer) clearTimeout(scatterClickTimer);
      scatterClickTimer = setTimeout(function() {
        scatterClickTimer = null;
        scatterClickLastRow = null;
        var snap = scatterClickPendingXY;
        scatterClickPendingXY = null;
        if (!snap) return;
        if (Date.now() < scatterBlockSingleClickUntil) return;
        if (!imagesViewEnabled || !preloaded || !preloaded.traceMap) return;
        if (!showGridHighlightsEnabled()) return;
        var nbs = findKNearestInPool(snap.x, snap.y, neighborK);
        if (nbs.length) updateMontage(nbs);
      }, 320);
    });
    gd.on("plotly_doubleclick", function() {
      suppressSelectionAfterScatterDoubleClick();
    });
    gd.on("plotly_selecting", function(ev) {
      if (suppressSelectionEvents) return;
      showBoxSelectTooltip(ev);
      if (committedScatterRegions.length) scheduleCommittedScatterRegionOverlaySync();
    });
    function applyLassoSelectionFromSnapshot() {
      if (!preloaded || !preloaded.traceMap) return;
      if (!saveSelectionRows || !saveSelectionRows.length) {
        activePool = null;
        lassoSelectedRowSet = null;
        setPreloadStatusCachedTotalOnly();
        return;
      }
      var rowSet = new Set();
      for (var rai = 0; rai < saveSelectionRows.length; rai++) {
        var rv = Number(saveSelectionRows[rai]);
        if (isFinite(rv)) rowSet.add(rv);
      }
      activePool = preloaded.traceMap.filter(function(item) {
        return rowSet.has(Number(item.row));
      });
      lassoSelectedRowSet = new Set();
      for (var lp = 0; lp < activePool.length; lp++) {
        lassoSelectedRowSet.add(Number(activePool[lp].row));
      }
      preloadStatus.textContent = formatCachedSelectionStatusCore(activePool.length) + ".";
      ensureHighlightTrace();
      if (montageResampleSuppressed()) {
        if (lastMontageRows.length && highlightTraceAdded) {
          refreshGridHighlightMarkerStylesFromLastRows();
        }
        return;
      }
      if (activePool.length) {
        showRandomFromPool();
      } else {
        var fillLasso = pickMontageItemsSelectionFirstFromCache(neighborK);
        if (fillLasso.length) updateMontage(fillLasso);
      }
    }

    gd.on("plotly_selected", function(ev) {
      markHighlightNudgeNeeded();
      if (suppressSelectionEvents) return;
      clearColorHistogramThresholdForGeometricSelection();
      var rowsSnap = snapshotRowsFromPoints(ev);
      /* ``layout.selections`` is often cleared or replaced after ``Plotly.restyle(selectedpoints)``.
         Snapshot synchronously on ``plotly_selected`` so the debounced merge still sees every
         lasso/box geometry when appending a new region to an existing multi-region selection. */
      var selectionsSnapshotForCommit = cloneScatterSelectionShapes(gd.layout && gd.layout.selections);
      /* Lasso stroke in progress: geometry exists but no plot_df rows yet — do not debounce-clear. */
      if (
        !rowsSnap.length
        && selectionsSnapshotForCommit.length
        && !(saveSelectionRows && saveSelectionRows.length)
      ) {
        return;
      }
      if (
        !rowsSnap.length
        && !selectionsSnapshotForCommit.length
        && !(saveSelectionRows && saveSelectionRows.length)
      ) {
        return;
      }
      var prevMode = activeSelectionMode || "";
      var baseRows = prevMode === "lasso" && saveSelectionRows && saveSelectionRows.length
        ? saveSelectionRows.slice()
        : [];
      var willHaveSelection = baseRows.length || rowsSnap.length;
      selectionTooltipText = boxSelectionTooltip(ev);
      setActiveSelectionMode(willHaveSelection ? "lasso" : "");
      hideBoxSelectTooltip();
      cancelLassoSelectionDebounce();
      lassoSelectionDebounceTimer = setTimeout(function() {
        lassoSelectionDebounceTimer = null;
        var mergedSet = new Set(baseRows);
        for (var i = 0; i < rowsSnap.length; i++) mergedSet.add(rowsSnap[i]);
        saveSelectionRows = Array.from(mergedSet);
        if (!saveSelectionRows.length) {
          clearScatterGeometricSelection();
          setActiveSelectionMode("");
        } else {
          var fromPlotly = selectionsSnapshotForCommit.length
            ? selectionsSnapshotForCommit
            : cloneScatterSelectionShapes(gd.layout && gd.layout.selections);
          var prevSnap = committedScatterRegions.map(function(r) {
            return {
              raw: cloneScatterSelectionShapes([r.raw])[0],
              n: r.nParticles,
              rows: (r.rows && r.rows.slice) ? r.rows.slice() : [],
              labelX: r.labelX,
              labelY: r.labelY,
              colorHex: r.colorHex
            };
          });
          var mergedRaw = dedupeConsecutiveEqualScatterShapes(
            mergePersistedScatterSelectionShapes(
              prevSnap.map(function(s) { return s.raw; }),
              fromPlotly
            )
          );
          var uniqSnapCount = rowsSnap.length;
          committedScatterRegions = [];
          for (var ci = 0; ci < mergedRaw.length; ci++) {
            var rawI = cloneScatterSelectionShapes([mergedRaw[ci]])[0];
            var np;
            var rowArr;
            var labelX;
            var labelY;
            var colorHex;
            if (ci < prevSnap.length && scatterSelectionShapesEqual(prevSnap[ci].raw, rawI)) {
              labelX = prevSnap[ci].labelX;
              labelY = prevSnap[ci].labelY;
              colorHex = prevSnap[ci].colorHex;
              rowArr = prevSnap[ci].rows.slice();
              np = prevSnap[ci].n;
            } else {
              labelX = undefined;
              labelY = undefined;
              colorHex = undefined;
              if (ci === mergedRaw.length - 1) {
                rowArr = rowsSnap.slice();
                np = uniqSnapCount;
              } else {
                rowArr = [];
                np = 0;
              }
            }
            committedScatterRegions.push({
              raw: rawI,
              nParticles: np,
              rows: rowArr,
              labelX: labelX,
              labelY: labelY,
              colorHex: colorHex
            });
          }
          saveSelectionRows = rowsUnionFromCommittedScatterRegions();
          if (!saveSelectionRows.length) {
            clearScatterGeometricSelection();
            setActiveSelectionMode("");
          } else {
            syncCommittedScatterRegionOverlays({ clearSelections: true });
          }
        }
        updateParticleSelFieldset();
        /* Re-apply accumulated union after region geometry is committed (restyle can clear ``layout.selections``). */
        var selectedTi = selectionRowsToTraceIndices(saveSelectionRows);
        suppressSelectionEvents = true;
        beginScatterSelectionRenderingOverlay();
        try {
          var geomAtCommit = gd.layout && gd.layout.selections && gd.layout.selections.length;
          if (!saveSelectionRows.length) {
            /* Empty enclosure with shape still on canvas — still drawing, not a user clear. */
            if (!(geomAtCommit && !rowsSnap.length)) {
              clearScatterSelectionHighlight(true);
            }
          } else {
            applyScatterSelectionHighlight(selectedTi);
          }
        } catch (err) {
          console.error(err);
        } finally {
          endScatterSelectionRenderingOverlay();
        }
        nudgeHighlightTraceAfterScatterglSelectRestyle();
        setTimeout(function() { suppressSelectionEvents = false; }, 0);
        if (scatterTraceColorMode() === "discrete") setExplorerLegendDiscreteKeysForSelection();
        if (imagesViewEnabled && preloaded && preloaded.traceMap) {
          applyLassoSelectionFromSnapshot();
        }
        if (lastMontageRows && lastMontageRows.length && highlightTraceAdded) {
          refreshGridHighlightMarkerStylesFromLastRows();
        }
      }, LASSO_SELECTION_DEBOUNCE_MS);
    });
    gd.on("plotly_deselect", function() {
      markHighlightNudgeNeeded();
      if (suppressSelectionEvents) return;
      hideBoxSelectTooltip();
      // Keep the accumulated lasso/box selection unless the explicit "Clear selection"
      // button clears it (Plotly emits deselect events as part of selection edits).
      if (saveSelectionRows && saveSelectionRows.length) {
        var selectedTi = selectionRowsToTraceIndices(saveSelectionRows);
        suppressSelectionEvents = true;
        beginScatterSelectionRenderingOverlay();
        try {
          applyScatterSelectionHighlight(selectedTi);
        } catch (err) {
          console.error(err);
        } finally {
          endScatterSelectionRenderingOverlay();
        }
        nudgeHighlightTraceAfterScatterglSelectRestyle();
        setTimeout(function() { suppressSelectionEvents = false; }, 0);
        syncCommittedScatterRegionOverlays({ clearSelections: false });
      }
    });
    gd.addEventListener("mouseleave", hideBoxSelectTooltip);
  }

  function showRandomFromPool() {
    showRandomPreloaded();
  }

  function triggerRedraw(preserveSelectionAndMontage) {
    var axesChanged = sx.value !== renderedScatterAxes.x || sy.value !== renderedScatterAxes.y;
    var keepState = !!preserveSelectionAndMontage && !axesChanged;
    if (keepState) {
      /* Re-apply selection highlight after color-only redraw (keep URI size bounded). */
      preselectRowsForNextFetch = (saveSelectionRows && saveSelectionRows.length && saveSelectionRows.length <= 5000)
        ? saveSelectionRows.slice()
        : [];
    } else {
      saveSelectionRows = [];
      preselectRowsForNextFetch = [];
      activePool = null;
      lassoSelectedRowSet = null;
      selectionTooltipText = "";
      setActiveSelectionMode("");
      /* A new scatter replaces this plot right below, selection geometry included. */
      clearScatterGeometricSelectionBeforeReload();
      lastMontageRows = [];
      colorThresholdLevel = null;
      colorThresholdRange = null;
      colorThresholdColorCol = null;
    }
    updateParticleSelFieldset();
    invalidateVolumeArtifacts();
    if (axesChanged) {
      setImageCacheProgress(false);
      if (preloaded) {
        syncImageCacheButton(false);
        setPreloadStatusCachedTotalOnly();
      } else {
        imagesViewEnabled = false;
        gridSizeSelect.disabled = true;
        setImageGridMenuOpen(false);
        syncImageCacheButton(false);
        preloadStatus.textContent = "";
      }
    }
    cancelLassoSelectionDebounce();
    cancelPendingHighlightRestyle();
    if (axesChanged) initializeExplorerView();
    else loadPlot(axesChanged);
  }

  function saveInverseChecked() {
    var el = document.getElementById("save-inverse");
    return el && el.checked;
  }

  function clearPendingRegionSave() {
    pendingRegionSaveRows = null;
  }

  function saveCommittedScatterRegion(regionIdx) {
    if (!committedScatterRegions || regionIdx < 0 || regionIdx >= committedScatterRegions.length) {
      return;
    }
    var reg = committedScatterRegions[regionIdx];
    var regRows = reg && reg.rows && reg.rows.length ? reg.rows.slice() : [];
    if (!regRows.length) {
      var statusEmpty = document.getElementById("save-status");
      if (statusEmpty) {
        statusEmpty.textContent = "Region " + (regionIdx + 1) + " has no particles to save.";
        statusEmpty.title = statusEmpty.textContent;
      }
      return;
    }
    openRegionSelectionFileBrowser(regionIdx, regRows);
  }

  var selFbModalTitle = document.getElementById("sel-fb-modal-title");
  var selectionSaveModalTriggerEl = null;

  function syncSelectionSaveModalTitle() {
    if (pendingRegionSaveRows && pendingRegionSaveRows.length) {
      selFbModalTitle.textContent = "Save region selection";
    } else {
      selFbModalTitle.textContent = "Save selection";
    }
  }

  function openRegionSelectionFileBrowser(regionIdx, regRows) {
    pendingRegionSaveRows = regRows.slice();
    selFbSaveName.value = "indices_region_" + (regionIdx + 1) + ".pkl";
    var status = document.getElementById("save-status");
    if (status) {
      status.textContent = "";
      status.title = "";
    }
    openSelectionFileBrowser(workdirForSaveHint || "", { keepPendingRegionRows: true });
  }

  function openSelectionFileBrowser(startDir, opts) {
    opts = opts || {};
    if (!opts.keepPendingRegionRows) {
      clearPendingRegionSave();
    }
    if (!String(selFbSaveName.value || "").trim()) {
      selFbSaveName.value = "indices.pkl";
    }
    syncSelectionSaveModalTitle();
    selectionSaveModalTriggerEl = document.activeElement;
    CryoDashModal.open(selFileBrowserPanel, { focusEl: selFbSaveName });
    loadSelectionFileBrowserDir(startDir || "");
  }

  function closeSelectionFileBrowser() {
    CryoDashModal.close(selFileBrowserPanel, { restoreFocus: selectionSaveModalTriggerEl });
    selFbCurrentDir = null;
    clearPendingRegionSave();
    selectionSaveModalTriggerEl = null;
  }

  function normalizedSelectionBasename() {
    var raw = String(selFbSaveName.value || "").trim();
    if (!raw) raw = "indices.pkl";
    if (raw.indexOf("/") >= 0 || raw.indexOf("\\") >= 0) return null;
    if (!/\.pkl$/i.test(raw)) raw += ".pkl";
    var base = raw.replace(/\.pkl$/i, "");
    return base || "indices";
  }

  function loadSelectionFileBrowserDir(dir) {
    CryoFileBrowser.loadDir({
      listUrl: pageCfg.urls.apiListServerFiles,
      dir: dir || null,
      listEl: selFbList,
      pathEl: selFbPath,
      onDir: function(next) { loadSelectionFileBrowserDir(next); },
      onFile: function(path, ent) {
        selFbSaveName.value = ent.name;
      },
      onLoaded: function(j) { selFbCurrentDir = j.dir; }
    });
  }

  function saveSelectionViaBrowser() {
    var status = document.getElementById("save-status");
    if (!selFbCurrentDir) {
      status.textContent = "Choose a destination folder first.";
      return;
    }
    var basename = normalizedSelectionBasename();
    if (!basename) {
      status.textContent = "Filename cannot contain path separators.";
      return;
    }
    var payload = { force: false, sel_dir: selFbCurrentDir, basename: basename };
    if (pendingRegionSaveRows && pendingRegionSaveRows.length) {
      payload.rows = pendingRegionSaveRows.slice();
      payload.save_inverse = false;
    }
    clearPendingRegionSave();
    closeSelectionFileBrowser();
    postSaveSelection(payload);
  }

  function postSaveSelection(payload) {
    var status = document.getElementById("save-status");
    status.textContent = "";
    status.title = "";
    var rows = payload.rows != null ? payload.rows : saveSelectionRows;
    if (!rows || !rows.length) {
      status.textContent = "Select particles (plot, color histogram, or discrete toggles) before saving.";
      status.title = status.textContent;
      return;
    }
    payload.rows = rows;
    if (payload.save_inverse == null) {
      payload.save_inverse = saveInverseChecked();
    }
    fetch(pageCfg.urls.apiSaveSelection, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload)
    })
      .then(jsonReply)
      .then(function(res) {
        if (!res.ok) {
          status.textContent = res.j.error || "Save failed.";
          status.title = status.textContent;
          return;
        }
        var msg = "Saved " + res.j.n_selected + " indices to " + res.j.path;
        if (res.j.inverse_path) {
          msg += "; inverse to " + res.j.inverse_path;
        }
        status.textContent = msg + ".";
        status.title = status.textContent;
      })
      .catch(function() {
        status.textContent = "Request failed.";
        status.title = status.textContent;
      });
  }

  document.getElementById("save-indices-pkl").addEventListener("click", function() {
    postSaveSelection({ force: true, sel_dir: "", basename: "indices" });
  });
  clearExplorerSelectionBtn.addEventListener("click", function() {
    clearExplorerSelection();
  });
  document.getElementById("save-indices-custom").addEventListener("click", function() {
    selFbSaveName.value = "indices.pkl";
    openSelectionFileBrowser(workdirForSaveHint || "");
  });
  selFbUp.addEventListener("click", function() {
    if (selFbCurrentDir) {
      loadSelectionFileBrowserDir(CryoFileBrowser.parentDir(selFbCurrentDir));
    }
  });
  CryoDashModal.wire(selFileBrowserPanel, {
    closeAttr: "data-sel-fb-close",
    cancelId: "sel-fb-cancel",
    onClose: function() {
      selFbCurrentDir = null;
      clearPendingRegionSave();
      var restore = selectionSaveModalTriggerEl;
      selectionSaveModalTriggerEl = null;
      if (restore && typeof restore.focus === "function") {
        try { restore.focus(); } catch (eRestore) { /* ignore */ }
      }
    }
  });
  selFbSaveBtn.addEventListener("click", function() {
    saveSelectionViaBrowser();
  });
  selFbSaveName.addEventListener("keydown", function(evt) {
    if (evt.key === "Enter") {
      evt.preventDefault();
      saveSelectionViaBrowser();
    }
  });

  explorerColorLegend = new CryoColorCovariateLegend({
    legendContextUrl: pageCfg.urls.apiCovariateLegendContext,
    getLegendContextData: explorerLegendContextData,
    getDiscreteColorOverrides: function() { return explorerDiscreteLabelColors; },
    discreteChipMatplotlibBlend: false,
    covariateDisplayMap: covariateDisplayMap,
    regionHeadingEl: document.getElementById("color-legend-region-heading"),
    regionHeadingContinuousText: "Range selection",
    discreteCollapseHeading: false,
    getColorColumn: function() { return sc.value; },
    getPaletteName: selectedScatterPalette,
    panel: colorHistPanel,
    continuousWrap: colorContinuousWrap,
    discreteWrap: colorDiscreteWrap,
    histDiv: colorHistDiv,
    thresholdUseMax: colorHistModeCheck,
    thresholdModeCaption: colorHistModeCheckCaption,
    thresholdStatus: colorThresholdStatus,
    discreteSwitches: colorDiscreteSwitches,
    invertHeadingSlotEl: document.getElementById("color-legend-region-invert-slot"),
    invertBtn: btnDiscreteInvertSelection,
    vertical: false,
    histPlotVertical: false,
    discreteCheckedDefault: false,
    allDiscreteSelectedIsNull: false,
    noDiscreteSelectionText: "no selection made!",
    thresholdEmptyStatusText: "no selection made!",
    notifyOnRefresh: false,
    onContinuousHistogramLayout: onExplorerContinuousHistogramLayout,
    onDiscreteLayout: syncParticleExplorerRowExpandForColorHist,
    onModeChange: function(mode) {
      var prev = explorerCcLegendPrevMode;
      explorerCcLegendPrevMode = mode;
      if (prev === "discrete" && mode === "continuous") {
        if (activeSelectionMode === "discrete") {
          applyRowsSelection([], "Covariate change");
        }
      } else if (prev === "continuous" && mode === "discrete") {
        if (activeSelectionMode === "threshold") {
          applyRowsSelection([], "Covariate change");
        }
        colorThresholdLevel = null;
        colorThresholdRange = null;
        colorThresholdColorCol = null;
        colorThresholdStatus.textContent = "";
        syncColorHistModeCheckboxCaption();
      }
      if (mode === "discrete") {
        setExplorerLegendDiscreteKeysForSelection();
        if (prev !== "discrete" && explorerColorLegend) {
          explorerColorLegend.setDiscretePanelCollapsed(false);
        }
      }
      syncScatterPaletteFieldset();
      syncExplorerMontagePanelReadiness();
    },
    onDiscreteColorChange: function(evt) {
      if (!evt || !evt.catKey || !evt.hex) return;
      var ck = String(evt.catKey);
      if (ck.indexOf("__cdrgnScatterRegion:") === 0) {
        var rj = parseInt(ck.slice("__cdrgnScatterRegion:".length), 10);
        if (isFinite(rj) && committedScatterRegions[rj]) {
          committedScatterRegions[rj].colorHex = String(evt.hex).toLowerCase();
          syncCommittedScatterRegionOverlays({ clearSelections: false });
        }
        return;
      }
      explorerDiscreteLabelColors[ck] = String(evt.hex);
      triggerRedraw(true);
    },
    onFilterChange: handleExplorerLegendFilter
  });

  [sx, sy].forEach(function(s) {
    s.addEventListener("change", function() { triggerRedraw(false); });
  });
  sc.addEventListener("change", function() {
    colorThresholdLevel = null;
    colorThresholdRange = null;
    colorThresholdColorCol = null;
    explorerDiscreteLabelColors = {};
    if (activeSelectionMode === "discrete" || activeSelectionMode === "threshold") {
      applyRowsSelection([], "Covariate change");
    }
    triggerRedraw(true);
    syncExplorerMontagePanelReadiness();
  });
  document.querySelectorAll("input[name=\"scatter_palette\"]").forEach(function(inp) {
    inp.addEventListener("change", function() { triggerRedraw(true); });
  });
  scatterPaletteToggle.addEventListener("click", function() {
    var expanded = scatterPaletteToggle.getAttribute("aria-expanded") === "true";
    scatterPaletteToggle.setAttribute("aria-expanded", expanded ? "false" : "true");
    syncScatterPaletteFieldset();
  });
  wireExplorerPanelToggle(cachePanelToggle, cachePanelBody, null, true);
  wireExplorerPanelToggle(
    colorSelectionPanelToggle,
    colorSelectionPanelBody,
    colorSelectionPanelActivated,
    colorSelectionPanelActivated(),
    function(open) {
      if (open) syncParticleExplorerRowExpandForColorHist();
    }
  );
  if (volumesPanelToggle && volumesPanelBody) {
    wireExplorerPanelToggle(volumesPanelToggle, volumesPanelBody, volumesPanelActivated, false, function(open) {
      if (open) ensureLoadImagesPanelOpen();
    });
  }
  imageGridMenuToggle.addEventListener("click", function() {
    if (!imageGridPanelActivated()) return;
    setImageGridMenuOpen(!imageGridMenuIsOpen());
  });
  syncExplorerMontagePanelReadiness();
  btnMontageResampleCache.addEventListener("mousedown", function(e) {
    if (btnMontageResampleCache.disabled) return;
    /* Keep focus off the button so the menu panel does not scroll it into view. */
    e.preventDefault();
  });
  btnMontageResampleCache.addEventListener("click", function() {
    if (btnMontageResampleCache.disabled) return;
    captureMontageMenuScroll();
    showRandomPreloaded();
    scheduleRestoreMontageMenuScroll();
  });
  updateParticleSelFieldset();
  if (showVolumeExplorer) syncVolumeExploreButtons();
  syncScatterControlsAlignment();
  equalizeMontageActionButtonWidths();
  syncMontageResampleFromCacheButton();
  syncMontagePanelGridSplit();
  scheduleSyncMontageGridRegionLayout();
  window.addEventListener("resize", equalizeMontageActionButtonWidths);
  window.addEventListener("resize", scheduleFitMontageResampleCacheButton);
  window.addEventListener("resize", scheduleSyncMontageGridRegionLayout);
  window.addEventListener("resize", scheduleScatterRegionLabelChipsSync);
  syncScatterPaletteFieldset();
  var covariatePklLoader = CryoCovariatePklLoader.create({
    listFilesUrl: pageCfg.urls.apiListServerFiles,
    loadCovariateUrl: pageCfg.urls.apiLoadCovariatePkl,
    applyLoaded: function(j) {
      if (j.color_cols || j.numeric_cols) {
        colorCols = (j.color_cols || j.numeric_cols).slice();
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
      plotStatus.textContent = msg;
    }
  });
  covariatePklLoader.wireSelect(sc);
  initializeExplorerView();

})();
