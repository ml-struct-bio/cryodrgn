/* Latent 3D page script. Values come from window.CRYO_LATENT3D_CFG. */

(function() {
  var pageCfg = window.CRYO_LATENT3D_CFG;

  var axisCols = pageCfg.axisCols;
  var cols = pageCfg.numericCols;
  var covariateDisplayMap = pageCfg.covariateDisplayMap;
  var dx = pageCfg.defaultX;
  var dy = pageCfg.defaultY;
  var dz = pageCfg.defaultZ;

  function fillAxisSelect(sel, val) {
    CryoCovariateSelects.fillAxisSelect(sel, axisCols, val, covariateDisplayMap);
  }

  function fillColorSelect(sel) {
    CryoCovariateSelects.fillColorSelect(sel, cols, covariateDisplayMap);
  }

  var sx = document.getElementById("sx");
  var sy = document.getElementById("sy");
  var sz = document.getElementById("sz");
  var sc = document.getElementById("sc");
  fillAxisSelect(sx, dx);
  fillAxisSelect(sy, dy);
  fillAxisSelect(sz, dz);
  fillColorSelect(sc);

  var gd = document.getElementById("latent3d");
  var scatter3dUrl = pageCfg.scatter3dUrl;
  var latent3dVolAnimApi = null;
  var latent3dNeedVolAnimColorRefresh = false;
  var legendContextUrl = pageCfg.urls.apiCovariateLegendContext;
  var legendContextBodyExtra = pageCfg.legendContextBodyExtra;
  var overlay = document.getElementById("latent3d-rendering-overlay");
  var latent3dPreviewAnimOverlay = document.getElementById("l3dva-preview-anim-overlay");
  function setLatent3dPreviewAnimLoading(on) {
    if (!latent3dPreviewAnimOverlay) return;
    latent3dPreviewAnimOverlay.classList.toggle("l3dva-preview-anim-overlay--show", !!on);
    latent3dPreviewAnimOverlay.setAttribute("aria-hidden", on ? "false" : "true");
  }
  var latent3dPaletteSelect = document.getElementById("latent3d-palette-select");
  var latent3dPaletteToggle = document.getElementById("latent3d-palette-toggle");
  var latent3dPaletteOptions = document.getElementById("latent3d-palette-options");
  var latent3dColorHist = document.getElementById("latent3d-color-hist");
  // The volume-animation panel shares the side column, so the histogram gets less height.
  var latent3dLegendHistHeightScale = pageCfg.showLandscapeVolAnimations ? 0.8 : 1;
  var latent3dLegendHistMinHeightPx = pageCfg.showLandscapeVolAnimations ? 58 : 72;
  var controlsCard = document.getElementById("latent3d-controls-card");
  var controlsSide = controlsCard.closest(".cryo-dash-side");
  var plotStack = document.getElementById("latent3d-plot-stack");
  var P3S = window.CryoPlotlyScatter3dScene;
  var latent3dScatterLoadGen = 0;
  var lastLatent3dAxesKey = null;
  /** User orbit pin — only updated after pointer interaction, never from post-redraw snapshots. */
  var lastLatent3dPersistedSceneSnap = null;
  /** Frozen pin for the current ``loadPlot``; re-applied until ``latent3dSceneHoldUntil``. */
  var latent3dLoadScenePin = null;
  var latent3dSceneHoldUntil = 0;

  function latent3dSceneSnapHasCamera(snap) {
    return P3S.snapHasCamera(snap);
  }

  function latent3dCloneScenePin(snap) {
    return P3S.cloneSnap(snap);
  }

  function latent3dCommitScenePin(snap) {
    var cloned = latent3dCloneScenePin(snap);
    if (!cloned) return;
    lastLatent3dPersistedSceneSnap = cloned;
    P3S.setPinnedSnap(gd, cloned);
  }

  function latent3dBeginSceneHold(pin, durationMs) {
    var cloned = latent3dCloneScenePin(pin);
    if (!cloned) return;
    latent3dLoadScenePin = cloned;
    latent3dSceneHoldUntil = Date.now() + (durationMs || 6000);
    gd._cryoLatent3dLoadScenePin = cloned;
    gd._cryoLatent3dSceneHoldUntil = latent3dSceneHoldUntil;
  }

  function latent3dExtendSceneHold(durationMs) {
    if (!gd._cryoLatent3dLoadScenePin) return;
    latent3dLoadScenePin = gd._cryoLatent3dLoadScenePin;
    latent3dSceneHoldUntil = Date.now() + (durationMs || 5000);
    gd._cryoLatent3dSceneHoldUntil = latent3dSceneHoldUntil;
  }

  function latent3dSceneHoldActive() {
    var until = gd._cryoLatent3dSceneHoldUntil || latent3dSceneHoldUntil;
    var pin = gd._cryoLatent3dLoadScenePin || latent3dLoadScenePin;
    return !!(pin && Date.now() < until);
  }

  function latent3dGetScenePin() {
    var pinned = P3S.getPinnedSnap(gd);
    if (latent3dSceneSnapHasCamera(pinned)) return pinned;
    return latent3dSceneSnapHasCamera(lastLatent3dPersistedSceneSnap)
      ? lastLatent3dPersistedSceneSnap
      : null;
  }

  /** Live orbit on the graph div beats stored pin (first-load enforce can leave a stale default). */
  function latent3dCaptureScenePinPreferLive() {
    var live = null;
    if (
      gd._fullLayout
      && gd._fullLayout.scene
    ) {
      try {
        live = P3S.snapshot(gd);
      } catch (eLive) { /* ignore */ }
    }
    if (latent3dSceneSnapHasCamera(live)) {
      return live;
    }
    return latent3dGetScenePin();
  }

  function latent3dPlotlyConfig() {
    var cfg = {
      responsive: false,
      modeBarButtonsToRemove: [
        "lasso2d",
        "select2d",
        "lasso3d",
        "select3d",
        "selectCartesian",
        "lassoCartesian",
        "select",
        "lasso",
      ],
    };
    if (pageCfg.showLandscapeVolAnimations) {
    cfg.doubleClick = false;
    }
    return cfg;
  }

  function latent3dDisableSceneLasso() {
    if (typeof Plotly === "undefined" || !Plotly.relayout) {
      return Promise.resolve();
    }
    var patch = P3S.disableSceneSelectionRelayoutPatch();
    /* Already orbiting with nothing selected (the usual case): this relayout would
       only make Plotly rebuild the whole scene, so it is skipped. */
    return P3S.relayoutSceneIfNeeded(gd, patch);
  }

  function latent3dApplyFigurePreservingScene(fig, sceneSnap, sameAxes) {
    var pin = latent3dCloneScenePin(sceneSnap) || sceneSnap;
    /* The pin was taken before the figure was requested. If the user has orbited while
       it was on its way, keep the view that is on screen now. */
    if (pin && P3S.snapIsStale(gd, pin)) {
      var liveSnap = null;
      try { liveSnap = P3S.snapshot(gd); } catch (eLiveSnap) { /* ignore */ }
      if (latent3dSceneSnapHasCamera(liveSnap)) {
        pin = sameAxes
          ? liveSnap
          : P3S.cameraOnlySnap(liveSnap) || liveSnap;
      }
    }
    var hasLivePlot = gd.data && gd.data[0] && gd._fullLayout && gd._fullLayout.scene;
    var viewPin = pin;
    if (
      sameAxes
      && hasLivePlot
    ) {
      viewPin = P3S.prepareFigureSceneForPinnedViewRedraw(fig, gd, pin) || pin;
    }

    function finishRedraw() {
      if (viewPin) return latent3dEnforceScenePin(viewPin);
      return latent3dDisableSceneLasso();
    }

    if (sameAxes && hasLivePlot) {
      // A restyle keeps the layout of the first draw. Its meta (the colour mode and
      // legend that latent3d_plot_gif.js reads) must follow this figure.
      if (fig.layout && gd.layout) gd.layout.meta = fig.layout.meta;
      var markerRestyle = viewPin
        ? P3S.traceMarkerRestylePreservingCamera(fig, gd, viewPin)
        : P3S.traceRestyleFromFigure(fig, gd);
      return markerRestyle.then(function(didMarkerOnly) {
        if (didMarkerOnly) {
          return latent3dDisableSceneLasso();
        }
        if (typeof Plotly === "undefined" || !Plotly.restyle) {
          return finishRedraw();
        }
        var coordUpd = P3S.traceCoordsRestyleFromFigure(fig);
        var pCoords = Plotly.restyle(gd, coordUpd, [0]);
        var cCoords = pCoords && typeof pCoords.then === "function"
          ? pCoords.catch(function() {})
          : Promise.resolve();
        if (!viewPin || typeof Plotly.relayout !== "function") {
          return cCoords.then(finishRedraw);
        }
        var axisPatch = P3S.relayoutPreserveViewPatch(viewPin);
        return cCoords
          .then(function() {
            if (!axisPatch || !Object.keys(axisPatch).length) return;
            return P3S.relayoutSceneIfNeeded(gd, axisPatch);
          })
          .then(finishRedraw);
      });
    }

    if (viewPin && !sameAxes) {
      P3S.applySnapshotCameraOnlyToFigureLayout(fig, viewPin);
    }
    var pReact = Plotly.react(gd, fig.data, fig.layout, latent3dPlotlyConfig());
    var reactDrew = true;
    var chainR = pReact && typeof pReact.then === "function"
      ? pReact.catch(function() { reactDrew = false; })
      : Promise.resolve();
    return chainR.then(function() {
      /* The server sends no axis limits, so Plotly has just autoranged the scene. Fix the
         axes to the limits now shown (no redraw): Plotly forgets an autorange result as
         soon as it re-derives the layout, and a view snapshot would then pin a placeholder. */
      if (reactDrew) {
        try { P3S.pinAutorangedSceneAxes(gd); } catch (ePinAx) { /* ignore */ }
      }
      return latent3dDisableSceneLasso().then(finishRedraw);
    });
  }

  /**
   * After the loading overlay is removed, legend chrome and plot size change — resize then
   * re-pin the camera (this is when users see the snap if we restore too early).
   */
  function latent3dStabilizeSceneAfterOverlay(pin, onDone, opts) {
    opts = opts || {};
    // Resizes and view restores over several frames: the page owes them till onDone.
    var release = CryoPagePending.hold("scene settles");
    var done = onDone;
    onDone = function() {
      release();
      if (typeof done === "function") done();
    };
    syncControlsAlignment();
    syncLatent3dAsideLayout();
    if (opts.light) {
      requestAnimationFrame(function() {
        try {
          Plotly.Plots.resize(gd);
        } catch (eRszLight) { /* ignore */ }
        if (typeof onDone === "function") {
          try { onDone(); } catch (eDoneLight) { /* ignore */ }
        }
      });
      return;
    }
    if (pin) latent3dExtendSceneHold(6000);
    requestAnimationFrame(function() {
      requestAnimationFrame(function() {
        try {
          Plotly.Plots.resize(gd);
        } catch (eRsz0) { /* ignore */ }
        if (!pin) {
          if (typeof onDone === "function") {
            try { onDone(); } catch (eDone) { /* ignore */ }
          }
          return;
        }
        latent3dEnforceScenePin(pin, function() {
          requestAnimationFrame(function() {
            try {
              Plotly.Plots.resize(gd);
            } catch (eRsz1) { /* ignore */ }
            latent3dEnforceScenePin(pin, function() {
              setTimeout(function() {
                try {
                  Plotly.Plots.resize(gd);
                } catch (eRsz2) { /* ignore */ }
                latent3dEnforceScenePin(pin, onDone);
              }, 120);
            });
          });
        });
      });
    });
  }

  function latent3dEnforceScenePin(pin, onDone) {
    if (!pin) {
      if (typeof onDone === "function") {
        try { onDone(); } catch (eDone) { /* ignore */ }
      }
      return Promise.resolve();
    }
    return new Promise(function(res) {
      P3S.scheduleEnforceCamera(gd, pin, function() {
        if (typeof onDone === "function") {
          try { onDone(); } catch (eDone) { /* ignore */ }
        }
        res();
      });
    });
  }

  function latent3dPersistSceneAfterUserOrbit() {
    if (P3S.isRestoring(gd)) return;
    if (!gd._fullLayout || !gd._fullLayout.scene) return;
    try {
      var s = P3S.snapshot(gd);
      if (!latent3dSceneSnapHasCamera(s)) return;
      latent3dCommitScenePin(s);
      if (latent3dSceneHoldActive()) {
        var holdPin = latent3dCloneScenePin(s);
        if (holdPin) {
          latent3dLoadScenePin = holdPin;
          gd._cryoLatent3dLoadScenePin = holdPin;
        }
      }
    } catch (eSnap) { /* ignore */ }
  }

  /* Lets the view-pinning helpers stand back while the user is orbiting. */
  P3S.trackUserInput(gd);
  gd.addEventListener("pointerup", function() {
    if (overlay.classList.contains("cryo-plot-rendering-overlay--show")) return;
    CryoPagePending.later(latent3dPersistSceneAfterUserOrbit, 40, "view kept");
  }, true);
  gd.addEventListener("mouseup", function() {
    if (overlay.classList.contains("cryo-plot-rendering-overlay--show")) return;
    CryoPagePending.later(latent3dPersistSceneAfterUserOrbit, 40, "view kept");
  }, true);

  var latent3dResizeRestoreTimer = null;

  function syncControlsAlignment() {
    if (!controlsSide) return;
    var minGapPx = 8;
    var stackRect = plotStack.getBoundingClientRect();
    var sideRect = controlsSide.getBoundingClientRect();
    if (!stackRect || stackRect.height <= 0 || !sideRect) {
      controlsCard.style.marginTop = "0px";
      return;
    }
    var previousMargin = controlsCard.style.marginTop;
    controlsCard.style.marginTop = "0px";
    var baseTop = controlsCard.offsetTop;
    var cardHalf = controlsCard.offsetHeight * 0.5;
    controlsCard.style.marginTop = previousMargin;
    var plotCenterLocal = (stackRect.top + stackRect.height * 0.5) - sideRect.top;
    var desiredTop = plotCenterLocal - cardHalf;
    var px = Math.max(minGapPx, desiredTop - baseTop);
    controlsCard.style.marginTop = Math.round(px) + "px";
  }

  function fitLatent3dLegendHeadingTitle() {
    var panel = document.getElementById("latent3d-color-legend-panel");
    var title = document.getElementById("latent3d-cc-legend-heading-title");
    if (!panel || !title) {
      return;
    }
    if (panel.hidden || panel.getAttribute("aria-hidden") === "true") {
      title.style.fontSize = "";
      return;
    }
    var heading = title.closest(".cryo-cc-legend__heading");
    if (!heading || heading.clientWidth < 4) {
      return;
    }
    var maxW = heading.clientWidth;
    var lo = 4;
    var hi = 56;
    var i;
    for (i = 0; i < 24; i++) {
      var mid = (lo + hi) * 0.5;
      title.style.fontSize = mid + "px";
      if (title.scrollWidth <= maxW) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    title.style.fontSize = Math.max(4, lo) + "px";
  }

  function scheduleLatent3dLegendHeadingTitleFit() {
    requestAnimationFrame(function() {
      requestAnimationFrame(fitLatent3dLegendHeadingTitle);
    });
  }

  var latent3dPaletteMenu = CryoColorCovariateLegend.wirePaletteSelect({
    toggle: latent3dPaletteToggle,
    options: latent3dPaletteOptions,
    select: latent3dPaletteSelect,
    hiddenClass: "latent3d-palette-select--hidden-during-plot-render"
  });

  function syncLatent3dPaletteFieldset() {
    var hasColor = sc.value && sc.value !== "none";
    var disc = document.getElementById("latent3d-color-discrete-wrap");
    var discreteVisible = !!(disc && !disc.hidden && disc.classList.contains("cryo-cc-discrete-wrap--show"));
    var rendering = !!overlay.classList.contains("cryo-plot-rendering-overlay--show");
    // Keep palette hidden while rendering — revealing it when the overlay appears resizes chrome
    // and resets the scatter3d camera (notably on first continuous covariate selection).
    var suppress = !hasColor || discreteVisible || rendering;
    latent3dPaletteSelect.classList.toggle("latent3d-palette-select--hidden-during-plot-render", suppress);
    if (suppress) latent3dPaletteMenu.close();
    else latent3dPaletteMenu.sync();
  }

  var latent3dLegendMiddleWidthPx = null;

  function syncLatent3dDiscreteLegendTargetWidth() {
    var panelLegend = document.getElementById("latent3d-color-legend-panel");
    var disc = document.getElementById("latent3d-color-discrete-wrap");
    if (!panelLegend) {
      return;
    }
    var showDiscrete =
      disc && !disc.hidden && disc.classList.contains("cryo-cc-discrete-wrap--show");
    if (showDiscrete) {
      if (latent3dIsVolanimLayout()) {
        panelLegend.style.removeProperty("--cryo-discrete-legend-w");
      } else {
        var pw = plotStack.getBoundingClientRect().width;
        if (pw > 1) {
          panelLegend.style.setProperty(
            "--cryo-discrete-legend-w",
            Math.max(1, Math.floor(pw * 0.9)) + "px"
          );
        }
      }
    } else {
      panelLegend.style.removeProperty("--cryo-discrete-legend-w");
    }
  }

  function syncLatent3dLegendMiddleWidth() {
    syncLatent3dDiscreteLegendTargetWidth();
    var panel = document.getElementById("latent3d-color-legend-panel");
    var sw = document.getElementById("latent3d-color-discrete-switches");
    var disc = document.getElementById("latent3d-color-discrete-wrap");
    if (!panel || !sw) {
      return;
    }
    if (disc && !disc.hidden && disc.classList.contains("cryo-cc-discrete-wrap--show")) {
      var w = sw.offsetWidth;
      if (w > 0) {
        latent3dLegendMiddleWidthPx = w;
      }
    }
    if (latent3dLegendMiddleWidthPx != null && latent3dLegendMiddleWidthPx > 0) {
      var halfW = Math.max(1, Math.round(latent3dLegendMiddleWidthPx * 0.5));
      panel.style.setProperty("--pair-legend-middle-w", halfW + "px");
    } else {
      panel.style.removeProperty("--pair-legend-middle-w");
    }
    scheduleLatent3dLegendHeadingTitleFit();
    if (typeof latent3dColorLegend !== "undefined" && latent3dColorLegend) {
      if (typeof latent3dColorLegend.fitDiscreteSwitchColumnWidths === "function") {
        latent3dColorLegend.fitDiscreteSwitchColumnWidths();
      }
      if (typeof latent3dColorLegend.fitDiscreteLegendScrollRegion === "function") {
        latent3dColorLegend.fitDiscreteLegendScrollRegion();
      }
      if (typeof latent3dColorLegend.scheduleInvertTypographyFit === "function") {
        latent3dColorLegend.scheduleInvertTypographyFit();
      }
    }
  }

  function latent3dIsVolanimLayout() {
    return !!document.querySelector(".cryo-dash-row--latent3d-volanim");
  }

  function syncLatent3dVolanimViewportHeight() {
    if (!latent3dIsVolanimLayout()) {
      return;
    }
    var header = document.querySelector("header.nav");
    var main = document.querySelector("main");
    if (!header || !main) {
      return;
    }
    var navH = Math.ceil(header.getBoundingClientRect().height);
    if (navH > 0) {
      main.style.setProperty("--cryo-dash-volanim-nav-h", navH + "px");
    }
  }

  function syncLatent3dVolanimGridColumns() {
    if (!latent3dIsVolanimLayout()) {
      return;
    }
    var row = document.querySelector(".cryo-dash-row--latent3d-volanim");
    if (!row) {
      return;
    }
    var side = row.querySelector(".cryo-dash-side");
    var band = row.querySelector(".latent3d-plot-legend-band");
    var legendAside = band && band.querySelector(".latent3d-color-legend-aside");
    if (!side || !band) {
      return;
    }
    var rowW = row.clientWidth;
    var rowH = row.clientHeight;
    if (rowW < 1 || rowH < 1) {
      return;
    }
    var leftW = side.offsetWidth;
    if (leftW < 1) {
      leftW = side.scrollWidth;
    }
    var sideMarginR = parseFloat(getComputedStyle(side).marginRight) || 0;
    var rootPx = parseFloat(getComputedStyle(document.documentElement).fontSize) || 16;
    var legendW = 9.25 * rootPx;
    if (legendAside && legendAside.offsetWidth > 0) {
      legendW = legendAside.offsetWidth;
    }
    var minPlotSide = 11.25 * rootPx;

    function applyPlotAndColumns(plotSide) {
      plotSide = Math.max(minPlotSide, plotSide);
      row.style.setProperty("--latent3d-volanim-plot-side", Math.round(plotSide) + "px");
      if (legendAside && legendAside.offsetWidth > 0) {
        legendW = legendAside.offsetWidth;
      }
      var bandW = plotSide + legendW;
      var rightW = Math.max(0, rowW - leftW - sideMarginR - bandW);
      row.style.setProperty("--latent3d-band-w", Math.round(bandW) + "px");
      row.style.setProperty("--latent3d-right-w", Math.round(rightW) + "px");
    }

    // Size the square plot to the full row height first, then clamp only if panels won't fit.
    var plotSide = rowH;
    var maxPlotSide = rowW - leftW - sideMarginR - legendW;
    if (maxPlotSide < plotSide) {
      plotSide = maxPlotSide;
    }
    applyPlotAndColumns(plotSide);
    requestAnimationFrame(function() {
      if (!latent3dIsVolanimLayout()) {
        return;
      }
      if (legendAside && legendAside.offsetWidth > 0) {
        legendW = legendAside.offsetWidth;
      }
      leftW = side.offsetWidth;
      if (leftW < 1) {
        leftW = side.scrollWidth;
      }
      sideMarginR = parseFloat(getComputedStyle(side).marginRight) || 0;
      rowW = row.clientWidth;
      rowH = row.clientHeight;
      if (rowW < 1 || rowH < 1) {
        return;
      }
      plotSide = rowH;
      maxPlotSide = rowW - leftW - sideMarginR - legendW;
      if (maxPlotSide < plotSide) {
        plotSide = maxPlotSide;
      }
      applyPlotAndColumns(plotSide);
    });
  }

  function syncLatent3dVolanimPlotGeometry() {
    syncLatent3dVolanimViewportHeight();
    syncLatent3dVolanimGridColumns();
    if (!latent3dIsVolanimLayout()) {
      return;
    }
    try {
      if (window.Plotly) {
        window.Plotly.Plots.resize(gd);
      }
    } catch (e0) { /* ignore */ }
  }

  function syncLatent3dHistVerticalMetrics() {
    var histEl = latent3dColorHist;
    if (!histEl || !histEl.classList.contains("cryo-cc-hist--pair-vertical")) {
      return;
    }
    var panel = document.getElementById("latent3d-color-legend-panel");
    if (panel && (panel.hidden || panel.getAttribute("aria-hidden") === "true")) {
      return;
    }
    var wrap = document.getElementById("latent3d-color-continuous-wrap");
    if (!wrap || wrap.hidden) {
      return;
    }
    var minH = latent3dLegendHistMinHeightPx;
    if (latent3dIsVolanimLayout()) {
      histEl.style.maxWidth = "";
      var vh = window.innerHeight || document.documentElement.clientHeight || 0;
      var mainEl = document.querySelector("main");
      var fadeH = 21.6;
      if (mainEl) {
        var fadeVar = parseFloat(
          getComputedStyle(mainEl).getPropertyValue("--cryo-dash-menu-scroll-fade-h")
        );
        if (!(fadeVar > 0)) {
          fadeVar = parseFloat(
            getComputedStyle(mainEl).getPropertyValue("--latent3d-volanim-panel-fade-h")
          );
        }
        if (fadeVar > 0) {
          fadeH = fadeVar;
        }
      }
      var targetBottom = vh - fadeH;
      if (mainEl) {
        var mainBottom = mainEl.getBoundingClientRect().bottom;
        if (mainBottom > 0 && mainBottom <= vh) {
          targetBottom = mainBottom - fadeH;
        }
      }
      var stack = histEl.closest(".pair-legend-continuous-stack");
      var footer = stack && stack.querySelector(".cryo-cc-legend__footer--continuous");
      var footerReserve = footer ? footer.offsetHeight + 8 : 0;
      var padding = 6;
      var rect = histEl.getBoundingClientRect();
      var h = Math.floor(
        (targetBottom - rect.top - padding - footerReserve) * latent3dLegendHistHeightScale
      );
      if (h < minH) {
        h = minH;
      }
      histEl.style.height = h + "px";
      histEl.style.minHeight = minH + "px";
      try {
        if (window.Plotly && histEl.data && histEl.data.length) {
          window.Plotly.Plots.resize(histEl);
        }
      } catch (e0) { /* ignore */ }
      return;
    }
    var vw = window.innerWidth || document.documentElement.clientWidth || 0;
    var vh = window.innerHeight || document.documentElement.clientHeight || 0;
    if (vw < 1 || vh < 1) {
      return;
    }
    histEl.style.maxWidth = "";
    var rect = histEl.getBoundingClientRect();
    var targetBottom = vh * 0.9;
    var padding = 6;
    var h = Math.floor((targetBottom - rect.top - padding) * latent3dLegendHistHeightScale);
    if (h < minH) {
      h = minH;
    }
    var maxH = Math.floor(vh * 0.92 * latent3dLegendHistHeightScale);
    if (h > maxH) {
      h = maxH;
    }
    histEl.style.height = h + "px";
    histEl.style.minHeight = minH + "px";
    try {
      if (window.Plotly && histEl.data && histEl.data.length) {
        window.Plotly.Plots.resize(histEl);
      }
    } catch (e0) { /* ignore */ }
  }

  function syncLatent3dContinuousHistogramLayout() {
    syncLatent3dLegendMiddleWidth();
    syncLatent3dHistVerticalMetrics();
    scheduleLatent3dLegendHeadingTitleFit();
  }

  function syncLatent3dAsideLayout() {
    syncLatent3dLegendMiddleWidth();
    syncLatent3dHistVerticalMetrics();
    syncLatent3dVolanimPlotGeometry();
    scheduleLatent3dLegendHeadingTitleFit();
  }

  function setRendering(on, opts) {
    opts = opts || {};
    if (!on) {
      overlay.classList.remove("cryo-plot-rendering-overlay--show");
      overlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
      overlay.setAttribute("aria-hidden", "true");
      syncLatent3dPaletteFieldset();
      return Promise.resolve();
    }
    // Do not relayout the camera before showing the badge — a stale pin snaps the view back to
    // the initial load orbit while the WebGL scene still shows the user's drag orientation.
    overlay.classList.toggle("cryo-plot-rendering-overlay--nonblocking", !!opts.nonblocking);
    overlay.classList.add("cryo-plot-rendering-overlay--show");
    overlay.setAttribute("aria-hidden", "false");
    syncLatent3dPaletteFieldset();
    return Promise.resolve();
  }

  function selectedLatentPalette() {
    var r = document.querySelector("input[name=\"latent3d_palette\"]:checked");
    var v = r && r.value ? String(r.value) : "Viridis";
    return CryoColorCovariateLegend.hasPalette(v) ? v : "Viridis";
  }

  // Store discrete color overrides for 3D plot
  var latent3dDiscreteColorOverrides = {};

  var latent3dColorLegend = new CryoColorCovariateLegend({
    legendContextUrl: legendContextUrl,
    legendContextBodyExtra: legendContextBodyExtra,
    getDiscreteColorOverrides: function() { return latent3dDiscreteColorOverrides; },
    discreteChipMatplotlibBlend: false,
    notifyOnRefresh: false,
    // Hide the legend panel until a colour covariate is chosen
    // (see ``#latent3d-color-legend-panel[hidden]`` CSS).
    hideLegendPanelWhenNoCovariate: true,
    covariateDisplayMap: covariateDisplayMap,
    getColorColumn: function() { return sc.value; },
    getPaletteName: selectedLatentPalette,
    panel: document.getElementById("latent3d-color-legend-panel"),
    continuousWrap: document.getElementById("latent3d-color-continuous-wrap"),
    discreteWrap: document.getElementById("latent3d-color-discrete-wrap"),
    histDiv: document.getElementById("latent3d-color-hist"),
    thresholdUseMax: document.getElementById("latent3d-color-threshold-use-max"),
    thresholdModeCaption: document.getElementById("latent3d-color-threshold-mode-caption"),
    thresholdStatus: document.getElementById("latent3d-color-threshold-status"),
    discreteSwitches: document.getElementById("latent3d-color-discrete-switches"),
    invertHeadingSlotEl: document.getElementById("latent3d-color-discrete-invert-slot"),
    invertHeadingRowEl: document.getElementById("latent3d-color-discrete-heading-row"),
    invertBtn: document.getElementById("latent3d-btn-discrete-invert"),
    vertical: true,
    histPlotVertical: true,
    histVerticalMargins: { l: 16, r: 36 },
    histTickFontSize: pageCfg.showLandscapeVolAnimations ? 12.6 : undefined,
    onContinuousHistogramLayout: syncLatent3dContinuousHistogramLayout,
    onDiscreteLayout: syncLatent3dLegendMiddleWidth,
    onModeChange: function() {
      syncLatent3dPaletteFieldset();
    },
    onDiscreteColorChange: function(evt) {
      if (evt && evt.catKey && evt.hex) {
        latent3dDiscreteColorOverrides[String(evt.catKey)] = String(evt.hex);
        loadPlot();
      }
    },
    onFilterChange: function() {
      loadPlot();
    }
  });

  function buildLatent3dPostPayload(extra) {
    extra = extra || {};
    var x = sx.value;
    var y = sy.value;
    var z = sz.value;
    var c = sc.value;
    var cf = null;
    if (c !== "none") {
      cf = Object.prototype.hasOwnProperty.call(extra, "color_filter")
        ? extra.color_filter
        : latent3dColorLegend.getFilterForApi();
    }
    var payload = {
      x: x,
      y: y,
      z: z,
      color: c,
      palette: selectedLatentPalette(),
      color_filter: cf || null
    };
    var hasOverrides = false;
    for (var ko in latent3dDiscreteColorOverrides) {
      if (Object.prototype.hasOwnProperty.call(latent3dDiscreteColorOverrides, ko)) {
        hasOverrides = true;
        break;
      }
    }
    if (hasOverrides) {
      payload.discrete_label_colors = latent3dDiscreteColorOverrides;
    }
    if (Array.isArray(extra.discrete_keys)) {
      payload.discrete_keys = extra.discrete_keys;
    }
    if (extra.frame_duration_ms != null && extra.frame_duration_ms !== undefined) {
      payload.frame_duration_ms = Number(extra.frame_duration_ms);
    }
    if (extra.discrete_level_gif_frame) {
      payload.discrete_level_gif_frame = true;
    }
    return payload;
  }

  var plotGifApi = null;

  function loadPlot() {
    var x = sx.value;
    var y = sy.value;
    var z = sz.value;
    var axesKey = x + "\u0001" + y + "\u0001" + z;
    var latent3dSameAxesAsLast = (
      typeof lastLatent3dAxesKey === "string" && lastLatent3dAxesKey === axesKey
    );
    if (typeof lastLatent3dAxesKey === "string" && lastLatent3dAxesKey !== axesKey) {
      lastLatent3dPersistedSceneSnap = null;
      latent3dLoadScenePin = null;
      latent3dSceneHoldUntil = 0;
      gd._cryoLatent3dLoadScenePin = null;
      gd._cryoLatent3dSceneHoldUntil = 0;
      gd._cryoLatent3dScenePin = null;
    }
    var sceneSnap;
    var hasLivePlot = gd.data && gd.data[0] && gd._fullLayout && gd._fullLayout.scene;
    if (latent3dSameAxesAsLast && hasLivePlot) {
      sceneSnap = latent3dCaptureScenePinPreferLive();
      if (!latent3dSceneSnapHasCamera(sceneSnap)) {
        sceneSnap = latent3dLoadScenePin || lastLatent3dPersistedSceneSnap;
      }
      latent3dSceneHoldUntil = 0;
      gd._cryoLatent3dSceneHoldUntil = 0;
    } else if (latent3dSceneHoldActive() && latent3dLoadScenePin) {
      sceneSnap = latent3dLoadScenePin;
    } else {
      sceneSnap = latent3dCaptureScenePinPreferLive();
      /* Other axes than the plot on screen: carry the orbit over, but not the axis limits,
         which belong to the columns being replaced. Pinning them made the new columns
         inherit the old ranges (cutting off points beyond them). */
      if (!latent3dSameAxesAsLast) {
        sceneSnap = P3S.cameraOnlySnap(sceneSnap);
      }
      if (latent3dSceneSnapHasCamera(sceneSnap)) {
        latent3dCommitScenePin(sceneSnap);
        latent3dBeginSceneHold(sceneSnap, 12000);
        sceneSnap = latent3dLoadScenePin;
      } else {
        latent3dLoadScenePin = null;
        latent3dSceneHoldUntil = 0;
      }
    }
    var st = document.getElementById("z3-axis-status");
    if (x === y || x === z || y === z) {
      if (st) st.textContent = "Choose three different latent axes.";
      setRendering(false);
      return Promise.resolve();
    }
    var myGen = ++latent3dScatterLoadGen;
    if (st) st.textContent = "";
    var payload = buildLatent3dPostPayload({});
    var useNonblockingOverlay = !!(
      latent3dSameAxesAsLast
      && sceneSnap
      && latent3dSceneSnapHasCamera(sceneSnap)
    );
    return setRendering(true, { nonblocking: useNonblockingOverlay }).then(function() {
    return new Promise(function(resolve, reject) {
      requestAnimationFrame(function() {
        requestAnimationFrame(function() {
          /* Compact column format: a colour, palette or legend-filter change
             downloads just the colour columns. */
          CryoFigureColumns.fetchFigure(scatter3dUrl, {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify(payload)
          }, "latent3d:" + scatter3dUrl, "API did not return JSON")
            .then(function(fig) {
              if (myGen !== latent3dScatterLoadGen) {
                return Promise.resolve();
              }
              return latent3dApplyFigurePreservingScene(
                fig,
                sceneSnap,
                latent3dSameAxesAsLast
              );
            })
            .then(function() {
              if (myGen !== latent3dScatterLoadGen) {
                return;
              }
              lastLatent3dAxesKey = axesKey;
              syncControlsAlignment();
              requestAnimationFrame(function() {
                function runLatent3dPostResizeTail() {
                  syncLatent3dAsideLayout();
                  // ``refresh`` returns a Promise (histogram fetch / Plotly draw). If we run the
                  // vol-anim ``afterPlotRedraw`` chain before it settles, the aside can resize
                  // afterward and Plotly's responsive autosize knocks the scatter3d camera back
                  // to defaults — especially when the colour covariate changes.
                  var pRefresh = latent3dColorLegend.refresh({ suppressNotify: true });
                  var cRefresh = pRefresh && typeof pRefresh.then === "function"
                    ? pRefresh.catch(function() {})
                    : Promise.resolve();
                  cRefresh.then(function() {
                    requestAnimationFrame(function() {
                      if (myGen !== latent3dScatterLoadGen) {
                        resolve();
                        return;
                      }
                      syncLatent3dAsideLayout();
                      if (plotGifApi && typeof plotGifApi.syncUi === "function") {
                        plotGifApi.syncUi();
                      }
                      if (latent3dNeedVolAnimColorRefresh && latent3dVolAnimApi
                          && typeof latent3dVolAnimApi.onColorOrPaletteChanged === "function") {
                        latent3dNeedVolAnimColorRefresh = false;
                        latent3dVolAnimApi.onColorOrPaletteChanged();
                      }
                      if (myGen !== latent3dScatterLoadGen) {
                        resolve();
                        return;
                      }
                      var finishPin = latent3dLoadScenePin
                        || sceneSnap
                        || latent3dCaptureScenePinPreferLive();
                      setRendering(false);
                      latent3dStabilizeSceneAfterOverlay(
                        finishPin,
                        function() {
                        if (myGen !== latent3dScatterLoadGen) {
                          resolve();
                          return;
                        }
                        var pAfter = Promise.resolve();
                        if (latent3dVolAnimApi
                            && typeof latent3dVolAnimApi.afterPlotRedraw === "function") {
                          pAfter = latent3dVolAnimApi.afterPlotRedraw();
                        }
                        var cAfter = pAfter && typeof pAfter.then === "function"
                          ? pAfter.catch(function() {})
                          : Promise.resolve();
                        cAfter.then(function() {
                          if (myGen === latent3dScatterLoadGen) {
                            resolve();
                          }
                        });
                      },
                        { light: useNonblockingOverlay }
                      );
                    });
                  });
                }
                requestAnimationFrame(runLatent3dPostResizeTail);
              });
            })
            .catch(function(e) {
              console.error(e);
              if (myGen === latent3dScatterLoadGen) {
                setRendering(false);
              }
              var st2 = document.getElementById("z3-axis-status");
              if (st2) st2.textContent = e.message || "Could not draw plot.";
              reject(e);
            });
        });
      });
    });
    });
  }

  if (pageCfg.showVolLandscapeQuickActions) {
    if (window.CryoLatent3dPlotGif && typeof window.CryoLatent3dPlotGif.boot === "function") {
      plotGifApi = window.CryoLatent3dPlotGif.boot({
        gd: gd,
        assembleUrl: pageCfg.urls.apiLatent3dPlotGifFromPngFrames,
        discreteGifServerUrl: pageCfg.latent3dDiscreteGifUrl,
        sx: sx,
        sy: sy,
        sz: sz,
        sc: sc,
        covariateDisplayMap: covariateDisplayMap,
        buildPayload: buildLatent3dPostPayload,
        statusEl: document.getElementById("z3-axis-status")
      });
      if (plotGifApi && typeof plotGifApi.syncUi === "function") {
        plotGifApi.syncUi();
      }
    }
  }

  [sx, sy, sz].forEach(function(s) {
    s.addEventListener("change", loadPlot);
  });
  sc.addEventListener("change", function() {
    latent3dNeedVolAnimColorRefresh = true;
    latent3dDiscreteColorOverrides = {};
    latent3dPersistSceneAfterUserOrbit();
    var preLegendPin = latent3dCaptureScenePinPreferLive();
    if (latent3dSceneSnapHasCamera(preLegendPin)) {
      latent3dCommitScenePin(preLegendPin);
      latent3dBeginSceneHold(preLegendPin, 12000);
    }
    // Legend layout runs once in ``loadPlot``'s post-resize tail — refreshing here resizes the
    // aside before the pin is applied and resets the scatter3d camera to the initial load view.
    loadPlot();
  });
  document.querySelectorAll("input[name=\"latent3d_palette\"]").forEach(function(inp) {
    inp.addEventListener("change", function() {
      latent3dNeedVolAnimColorRefresh = true;
      latent3dColorLegend.refreshHistogramColors();
      loadPlot();
    });
  });
  window.addEventListener("resize", function() {
    syncControlsAlignment();
    syncLatent3dAsideLayout();
    try {
      Plotly.Plots.resize(gd);
    } catch (e) { /* ignore */ }
    var pin = latent3dGetScenePin();
    if (pin) latent3dEnforceScenePin(pin);
  });
  if (window.CryoResizeObserverUtils) {
    var panelEl = document.getElementById("latent3d-color-legend-panel");
    if (panelEl) {
      window.CryoResizeObserverUtils.observeResize([panelEl], function() {
        scheduleLatent3dLegendHeadingTitleFit();
      });
    }
  }
  if (window.CryoResizeObserverUtils) {
    window.CryoResizeObserverUtils.observeResize([plotStack], function() {
      syncControlsAlignment();
      syncLatent3dAsideLayout();
      syncLatent3dVolanimPlotGeometry();
      if (overlay.classList.contains("cryo-plot-rendering-overlay--show")) return;
      var pin = latent3dLoadScenePin || latent3dGetScenePin();
      if (!pin) return;
      if (latent3dResizeRestoreTimer) latent3dResizeRestoreTimer.cancel();
      latent3dResizeRestoreTimer = CryoPagePending.later(function() {
        latent3dResizeRestoreTimer = null;
        latent3dEnforceScenePin(pin);
      }, 80, "view after resize");
    });
  }
  syncLatent3dPaletteFieldset();
  syncControlsAlignment();
  syncLatent3dAsideLayout();
  if (pageCfg.showLandscapeVolAnimations) {
    if (window.CryoLatent3dVolLandscapeAnim && typeof window.CryoLatent3dVolLandscapeAnim.boot === "function") {
      latent3dVolAnimApi = window.CryoLatent3dVolLandscapeAnim.boot({
        gd: gd,
        getColorMode: function() { return sc.value; },
        getPalette: selectedLatentPalette,
        setPreviewAnimLoading: setLatent3dPreviewAnimLoading
      });
    }
  }
  if (window.CryoCovariatePklLoader) {
    var covariatePklLoader = CryoCovariatePklLoader.create({
      listFilesUrl: pageCfg.urls.apiListServerFiles,
      loadCovariateUrl: pageCfg.urls.apiLoadCovariatePkl,
      applyLoaded: function(j) {
        if (j.color_cols || j.numeric_cols) {
          // The reply lists the run's columns. Keep those this page offers beside
          // them (the volume PC columns of a landscape's sampled table).
          var replyCols = (j.color_cols || j.numeric_cols).slice();
          cols = cols.concat(replyCols.filter(function(c) {
            return cols.indexOf(c) === -1;
          }));
        }
        if (j.covariate_display_map) {
          Object.assign(covariateDisplayMap, j.covariate_display_map);
        }
        fillColorSelect(sc);
        covariatePklLoader.wireSelect(sc);
        if (j.primary_column) sc.value = j.primary_column;
      },
      onLoaded: function() {
        sc.dispatchEvent(new Event("change"));
      },
      onError: function(msg) {
        var st = document.getElementById("z3-axis-status");
        if (st) st.textContent = msg;
      }
    });
    covariatePklLoader.wireSelect(sc);
  }
  loadPlot();
})();
