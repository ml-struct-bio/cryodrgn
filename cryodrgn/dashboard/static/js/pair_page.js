/* Pair-plot page script. Values come from window.CRYO_PAIR_CFG. */

(function() {
  var pageCfg = window.CRYO_PAIR_CFG;

  var el = document.getElementById("pairplot");
  var status = document.getElementById("pair-status");
  var viewport = document.getElementById("pairplot-viewport");
  var stack = document.getElementById("pairplot-stack");
  var skel = document.getElementById("pairplot-skeleton");
  var renderOverlay = document.getElementById("pairplot-rendering-overlay");
  var pairPaletteSelect = document.getElementById("pairplot-palette-select");
  var pairPaletteToggle = document.getElementById("pair-palette-toggle");
  var pairPaletteOptions = document.getElementById("pair-palette-options");
  var pairColorHist = document.getElementById("pair-color-hist");
  var controlsCard = document.getElementById("pair-controls-card");
  var controlsSide = controlsCard.closest(".cryo-dash-side");
  var hasUmap = pageCfg.hasUmap;
  var zdim = pageCfg.zdim;
  var pairplotObjectUrl = null;
  /**
   * When true, ignore naturalWidth/height so we size from pairplotFigAspect
   * (avoids stale intrinsics after src change).
   */
  var pairplotImgIntrinsicStale = false;
  /** Settings of the image on screen. */
  var lastPayload = null;
  /**
   * The request in flight, if any: its number (replies of older numbers are dropped),
   * settings, abort handle, and the image it is loading (``nextUrl``, replacing
   * ``prevUrl``) once its reply has arrived.
   */
  var pairRequestSeq = 0;
  var pendingPayload = null;
  var pendingAbort = null;
  var pendingImage = null;

  /**
   * Lay the legend out for the colour now chosen, then run ``afterLayout`` (which draws
   * the grid). The page is held until the legend is laid out: from a covariate's change
   * to the grid's request is otherwise only scripted work that no request shows.
   */
  function refreshLegendThen(afterLayout) {
    var refreshed = pairColorLegend.refresh({ afterLayout: afterLayout });

    return window.CryoPagePending
      ? window.CryoPagePending.until(refreshed, "pair grid")
      : refreshed;
  }

  /** ``fn`` two animation frames from now, the page held until it has run. */
  function inTwoFrames(fn) {
    if (window.CryoPagePending) {
      window.CryoPagePending.frame(fn, "pair grid", 2);
      return;
    }
    requestAnimationFrame(function() {
      requestAnimationFrame(fn);
    });
  }
  var placeholderCells = pageCfg.skeletonPlaceholderCells;
  var pairplotFigAspect = pageCfg.pairplotFigAspect;
  var pairplotMarginFracs = pageCfg.pairplotMarginFractions;
  var activeCellLayout = placeholderCells;
  var saveDefaultName = pageCfg.pairplotSaveDefaultName;
  var saveDefaultDir = pageCfg.pairplotSaveDefaultDir;
  var saveBtn = document.getElementById("save-pairplot-png");
  var covariateDisplayMap = pageCfg.covariateDisplayMap;
  var legendContextUrl = pageCfg.urls.apiCovariateLegendContext;

  function checkedVal(name) {
    var r = document.querySelector("input[name=\"" + name + "\"]:checked");
    return r ? r.value : null;
  }

  var pairPaletteMenu = CryoColorCovariateLegend.wirePaletteSelect({
    toggle: pairPaletteToggle,
    options: pairPaletteOptions,
    select: pairPaletteSelect,
    hiddenClass: "pairplot-palette-select--hidden-during-plot-render"
  });
  // The open menu takes room from the histogram above it: fit the histogram (drawn at a
  // height in pixels) to what is left, or it is drawn over the menu's first entries.
  // (Plotly redraws it a moment later; until then the box clips it, see pair_grid.html.)
  if (pairPaletteToggle) {
    pairPaletteToggle.addEventListener("click", syncPairContinuousHistogramLayout);
  }

  /** Pixel width of the discrete 2-col switch grid; drives continuous histogram column width. */
  var pairLegendMiddleWidthPx = null;

  /**
   * Legend column width: 77% × ((viewport width − left controls panel width)
   * − (viewport height − nav header height)), clamped so the plot column keeps room.
   */
  function syncPairplotTripleGridColumns() {
    var row = document.querySelector(".cryo-dash-page--pairplot .cryo-dash-row--plot-triple");
    var side = row && row.querySelector(":scope > .cryo-dash-side");
    var nav = document.querySelector("header.nav");
    if (!row || !side) return;
    var vw = document.documentElement.clientWidth || window.innerWidth || 0;
    var vh = window.innerHeight || document.documentElement.clientHeight || 0;
    if (vw < 320) return;
    var sideW = Math.max(0, Math.round(side.getBoundingClientRect().width));
    var headerH = nav ? Math.round(nav.getBoundingClientRect().height) : 0;
    var belowHeader = Math.max(0, vh - headerH);
    var raw = (vw - sideW) - belowHeader;
    var minLegend = 160;
    var legendW = Math.round(0.77 * raw);
    if (!isFinite(legendW) || legendW < minLegend) legendW = minLegend;
    var gapApprox = 32;
    var minPlot = 240;
    var maxLegend = Math.max(minLegend, vw - sideW - gapApprox - minPlot);
    if (legendW > maxLegend) legendW = maxLegend;
    row.style.gridTemplateColumns =
      "minmax(0," + sideW + "px) minmax(0,1fr) minmax(0," + legendW + "px)";
  }

  /**
   * The colour legend fills the screen. Its top lines up with the left menu
   * card, and the gap under it equals that same distance from the top of the
   * screen, measured with the page scrolled to the top so scrolling does not
   * change the size.
   */
  function syncPairLegendScreenHeight() {
    var card = document.getElementById("pair-controls-card");
    var aside = document.querySelector(".pairplot-color-legend-aside");
    var panel = document.getElementById("pair-color-legend-panel");
    if (!card || !aside || !panel) return;
    var vh = window.innerHeight || document.documentElement.clientHeight || 0;
    if (vh < 1) return;
    var scrollY = window.scrollY || window.pageYOffset || 0;
    var margin = Math.max(0, Math.round(card.getBoundingClientRect().top + scrollY));
    var asideTop = aside.getBoundingClientRect().top + scrollY;
    var shift = Math.max(0, Math.round(margin - asideTop));
    var height = Math.max(160, Math.round(vh - 2 * margin));
    panel.style.marginTop = shift + "px";
    panel.style.top = margin + "px";
    panel.style.height = height + "px";
    panel.style.maxHeight = height + "px";
  }

  /**
   * A continuous legend starts at the top of the page content, not down at
   * the left menu card, and runs to just above the bottom of the screen.
   * The histogram fills that panel above its controls.
   */
  function fillPairContinuousLegendSpan() {
    var panel = document.getElementById("pair-color-legend-panel");
    var wrap = document.getElementById("pair-color-continuous-wrap");
    var row = document.querySelector(".cryo-dash-page--pairplot .cryo-dash-row");
    if (!panel || panel.hidden || !wrap || wrap.hidden || !row) return;
    panel.style.marginTop = "0px";
    var top = row.getBoundingClientRect().top;
    var vh = window.innerHeight || document.documentElement.clientHeight || 0;
    var scrollY = window.scrollY || window.pageYOffset || 0;
    var room = Math.max(160, Math.floor(vh - top - 12));
    panel.style.top = Math.max(0, Math.round(top + scrollY)) + "px";
    panel.style.height = room + "px";
    panel.style.maxHeight = room + "px";
  }

  /**
   * The symmetric screen height can be shorter than the k-means cells. When
   * those cells fit between the legend's top and the bottom of the screen,
   * grow the legend so every cell is on screen. A longer list still scrolls,
   * inside a legend that uses the rest of the screen.
   */
  function growPairLegendForDiscreteCells() {
    var panel = document.getElementById("pair-color-legend-panel");
    var sw = document.getElementById("pair-color-discrete-switches");
    var disc = document.getElementById("pair-color-discrete-wrap");
    if (!panel || panel.hidden || !sw || !disc || disc.hidden) return;
    if (!disc.classList.contains("cryo-cc-discrete-wrap--show")) return;
    sw.style.maxHeight = "none";
    var natural = sw.scrollHeight;
    if (natural <= sw.clientHeight + 1) return;
    var chrome = Math.max(0, panel.clientHeight - sw.clientHeight);
    var needed = natural + chrome + 8;
    var top = panel.getBoundingClientRect().top;
    var vh = window.innerHeight || document.documentElement.clientHeight || 0;
    var room = Math.max(0, Math.floor(vh - top - 12));
    var current = panel.clientHeight;
    if (needed <= current || room <= current) return;
    var next = Math.min(needed, room);
    panel.style.height = next + "px";
    panel.style.maxHeight = next + "px";
  }

  function syncPairDiscreteLegendTargetWidth() {
    var panelLegend = document.getElementById("pair-color-legend-panel");
    var viewportCol = document.querySelector(".cryo-dash-page--pairplot .pairplot-viewport-col");
    var disc = document.getElementById("pair-color-discrete-wrap");
    if (!panelLegend || !viewportCol) {
      return;
    }
    var showDiscrete =
      disc && !disc.hidden && disc.classList.contains("cryo-cc-discrete-wrap--show");
    if (showDiscrete) {
      var pw = viewportCol.getBoundingClientRect().width;
      if (pw > 1) {
        panelLegend.style.setProperty(
          "--cryo-discrete-legend-w",
          Math.max(1, Math.floor(pw * 0.9)) + "px"
        );
      }
    } else {
      panelLegend.style.removeProperty("--cryo-discrete-legend-w");
    }
  }

  function syncPairLegendMiddleWidth() {
    syncPairLegendScreenHeight();
    syncPairDiscreteLegendTargetWidth();
    var panel = document.getElementById("pair-color-legend-panel");
    var sw = document.getElementById("pair-color-discrete-switches");
    var disc = document.getElementById("pair-color-discrete-wrap");
    if (!panel || !sw) {
      return;
    }
    if (disc && !disc.hidden && disc.classList.contains("cryo-cc-discrete-wrap--show")) {
      var w = sw.offsetWidth;
      if (w > 0) {
        pairLegendMiddleWidthPx = w;
      }
    }
    if (pairLegendMiddleWidthPx != null && pairLegendMiddleWidthPx > 0) {
      panel.style.setProperty("--pair-legend-middle-w", pairLegendMiddleWidthPx + "px");
    } else {
      panel.style.removeProperty("--pair-legend-middle-w");
    }
    if (typeof pairColorLegend !== "undefined" && pairColorLegend) {
      if (typeof pairColorLegend.fitDiscreteSwitchColumnWidths === "function") {
        pairColorLegend.fitDiscreteSwitchColumnWidths();
      }
      growPairLegendForDiscreteCells();
      if (sw) void sw.offsetHeight;
      growPairLegendForDiscreteCells();
      if (sw) sw.style.maxHeight = "none";
      if (typeof pairColorLegend.scheduleInvertTypographyFit === "function") {
        pairColorLegend.scheduleInvertTypographyFit();
      }
    }
  }

  function syncPairHistVerticalMetrics() {
    var histEl = pairColorHist;
    if (!histEl || !histEl.classList.contains("cryo-cc-hist--pair-vertical")) {
      return;
    }
    var panel = document.getElementById("pair-color-legend-panel");
    if (panel && (panel.hidden || panel.getAttribute("aria-hidden") === "true")) {
      return;
    }
    var wrap = document.getElementById("pair-color-continuous-wrap");
    if (!wrap || wrap.hidden) {
      return;
    }
    syncPairLegendScreenHeight();
    fillPairContinuousLegendSpan();
    if (histEl.parentElement) void histEl.parentElement.offsetHeight;
    histEl.style.maxWidth = "";
    histEl.style.height = "100%";
    histEl.style.minHeight = "0";
    var track = histEl.parentElement;
    var h = track ? track.clientHeight : 0;
    var minH = 120;
    if (h < minH) h = minH;
    histEl.style.height = h + "px";
    histEl.style.minHeight = minH + "px";
    try {
      if (window.Plotly && histEl.data && histEl.data.length) {
        window.Plotly.Plots.resize(histEl);
      }
    } catch (e1) { /* ignore */ }
  }

  function syncPairContinuousHistogramLayout() {
    syncPairLegendMiddleWidth();
    syncPairHistVerticalMetrics();
  }

  // Store discrete color overrides for pair plot
  var pairDiscreteColorOverrides = {};

  var pairColorLegend = new CryoColorCovariateLegend({
    legendContextUrl: legendContextUrl,
    getDiscreteColorOverrides: function() { return pairDiscreteColorOverrides; },
    covariateDisplayMap: covariateDisplayMap,
    /** ``afterLayout`` / control handlers call ``draw()``; skip extra draws from ``refresh()`` completion. */
    notifyOnRefresh: false,
    getColorColumn: function() { return checkedVal("color_cov"); },
    getPaletteName: function() { return checkedVal("pairplot_palette") || "Viridis"; },
    panel: document.getElementById("pair-color-legend-panel"),
    continuousWrap: document.getElementById("pair-color-continuous-wrap"),
    discreteWrap: document.getElementById("pair-color-discrete-wrap"),
    histDiv: document.getElementById("pair-color-hist"),
    thresholdUseMax: document.getElementById("pair-color-threshold-use-max"),
    thresholdModeCaption: document.getElementById("pair-color-threshold-mode-caption"),
    thresholdStatus: document.getElementById("pair-color-threshold-status"),
    discreteSwitches: document.getElementById("pair-color-discrete-switches"),
    invertHeadingSlotEl: document.getElementById("pair-color-discrete-invert-slot"),
    invertHeadingRowEl: document.getElementById("pair-color-discrete-heading-row"),
    invertBtn: document.getElementById("pair-btn-discrete-invert"),
    discreteChipMatplotlibBlend: false,
    vertical: true,
    histPlotVertical: true,
    onContinuousHistogramLayout: syncPairContinuousHistogramLayout,
    onDiscreteLayout: syncPairLegendMiddleWidth,
    onDiscreteColorChange: function(evt) {
      if (evt && evt.catKey && evt.hex) {
        pairDiscreteColorOverrides[String(evt.catKey)] = String(evt.hex);
        draw();
      }
    },
    onFilterChange: function() {
      draw();
    }
  });

  var pairColorGrid = document.getElementById("pair-color-grid");
  if (window.CryoCovariatePklLoader) {
    var covariatePklLoader = CryoCovariatePklLoader.create({
      listFilesUrl: pageCfg.urls.apiListServerFiles,
      loadCovariateUrl: pageCfg.urls.apiLoadCovariatePkl,
      applyLoaded: function(j) {
        if (j.covariate_display_map) {
          Object.assign(covariateDisplayMap, j.covariate_display_map);
        }
        covariatePklLoader.appendPairGridRadios(
          pairColorGrid,
          j.columns,
          j.covariate_display_map,
          j.primary_column
        );
      },
      onLoaded: function(j) {
        pairDiscreteColorOverrides = {};
        if (j.primary_column) {
          var inp = pairColorGrid.querySelector(
            'input[name="color_cov"][value="' + j.primary_column + '"]'
          );
          if (inp) inp.checked = true;
        }
        refreshLegendThen(draw);
      },
      onPairColorChange: function() {
        pairDiscreteColorOverrides = {};
        refreshLegendThen(draw);
      },
      onError: function(msg) {
        status.textContent = msg;
      }
    });
    covariatePklLoader.wirePairGrid(
      pairColorGrid,
      function() { return checkedVal("color_cov"); }
    );
  }

  function currentPayload() {
    var cf = pairColorLegend.getFilterForApi();
    var payload = {
      color_col: checkedVal("color_cov"),
      diagonal_emb: checkedVal("diag_emb") || (hasUmap ? "umap" : "pc"),
      upper_style: checkedVal("upper_style") || "scatter",
      palette: checkedVal("pairplot_palette") || "Viridis",
      color_filter: cf || null
    };
    // Include discrete color overrides if any exist
    var hasOverrides = false;
    for (var k in pairDiscreteColorOverrides) {
      if (Object.prototype.hasOwnProperty.call(pairDiscreteColorOverrides, k)) {
        hasOverrides = true;
        break;
      }
    }
    if (hasOverrides) {
      payload.discrete_label_colors = pairDiscreteColorOverrides;
    }
    return payload;
  }

  function syncPairplotEdgeLabels(cells) {
    var wrap = document.getElementById("pairplot-skel-edge-labels");
    if (!wrap || !cells || cells.length !== zdim * zdim) {
      return;
    }
    var m = pairplotMarginFracs;
    if (!m || typeof m.left_m !== "number") {
      return;
    }
    var eg = m.edge_gap;
    var rg = m.right_gap;
    var leftM = m.left_m;
    var topM = m.top_m;
    var bottomM = m.bottom_m;
    var rightAxes = m.right_axes;
    function cellAt(row, col) {
      return cells[row * zdim + col];
    }
    var parts = [];
    var j;
    var i;
    var c;
    var fx;
    var fy;
    for (j = 1; j < zdim; j++) {
      c = cellAt(0, j);
      fx = (c.x0 + c.x1) / 2;
      fy = topM + eg;
      parts.push({
        text: "zdim " + (j + 1),
        left_pct: fx * 100,
        top_pct: (1 - fy) * 100,
        transform: "translate(-50%, -100%)",
        origin: "center bottom"
      });
    }
    for (j = 0; j < zdim - 1; j++) {
      c = cellAt(zdim - 1, j);
      fx = (c.x0 + c.x1) / 2;
      fy = bottomM - eg;
      parts.push({
        text: "zdim " + (j + 1),
        left_pct: fx * 100,
        top_pct: (1 - fy) * 100,
        transform: "translate(-50%, 0)",
        origin: "center top"
      });
    }
    for (i = 0; i < zdim - 1; i++) {
      c = cellAt(i, zdim - 1);
      fy = (c.y0 + c.y1) / 2;
      fx = rightAxes + rg;
      parts.push({
        text: "zdim " + (i + 1),
        left_pct: fx * 100,
        top_pct: (1 - fy) * 100,
        transform: "translate(0, -50%) rotate(-90deg)",
        origin: "left center"
      });
    }
    for (i = 1; i < zdim; i++) {
      c = cellAt(i, 0);
      fy = (c.y0 + c.y1) / 2;
      fx = leftM - eg;
      parts.push({
        text: "zdim " + (i + 1),
        left_pct: fx * 100,
        top_pct: (1 - fy) * 100,
        transform: "translate(0, -50%) rotate(90deg)",
        origin: "right center"
      });
    }
    wrap.innerHTML = "";
    for (var p = 0; p < parts.length; p++) {
      var sp = document.createElement("span");
      sp.className = "pairplot-skel-edge-label";
      sp.setAttribute("aria-hidden", "true");
      var pr = parts[p];
      sp.style.left = pr.left_pct + "%";
      sp.style.top = pr.top_pct + "%";
      sp.style.transform = pr.transform;
      sp.style.transformOrigin = pr.origin;
      sp.textContent = pr.text;
      wrap.appendChild(sp);
    }
  }

  function applyCellLayout(cells, opts) {
    opts = opts || {};
    if (!cells || !cells.length) {
      return;
    }
    cells.forEach(function(c, idx) {
      var cell = skel.querySelector("[data-idx=\"" + idx + "\"]");
      if (!cell) {
        return;
      }
      var x0 = c.x0;
      var x1 = c.x1;
      var y0 = c.y0;
      var y1 = c.y1;
      cell.style.left = (x0 * 100) + "%";
      cell.style.width = ((x1 - x0) * 100) + "%";
      cell.style.top = ((1 - y1) * 100) + "%";
      cell.style.height = ((y1 - y0) * 100) + "%";
    });
    if (opts.edgeLabels === false) {
      var edgeWrap = document.getElementById("pairplot-skel-edge-labels");
      if (edgeWrap) {
        edgeWrap.innerHTML = "";
      }
    } else {
      syncPairplotEdgeLabels(cells);
    }
  }

  function gridVerticalInsetsFromCells(cells) {
    if (!cells || !cells.length) {
      return { top: 0, bottom: 0 };
    }
    var minTop = 1;
    var minBottom = 1;
    cells.forEach(function(c) {
      var topInset = 1 - c.y1;
      var bottomInset = c.y0;
      if (topInset < minTop) {
        minTop = topInset;
      }
      if (bottomInset < minBottom) {
        minBottom = bottomInset;
      }
    });
    if (!isFinite(minTop) || !isFinite(minBottom)) {
      return { top: 0, bottom: 0 };
    }
    return {
      top: Math.max(0, Math.min(1, minTop)),
      bottom: Math.max(0, Math.min(1, minBottom))
    };
  }

  function readCssLengthPx(elem, prop) {
    if (!elem) {
      return null;
    }
    var raw = window.getComputedStyle(elem)[prop];
    if (!raw || raw === "none") {
      return null;
    }
    var m = /^([\d.]+)px$/.exec(raw);
    if (!m) {
      return null;
    }
    var x = parseFloat(m[1]);
    return isFinite(x) && x > 0 ? x : null;
  }

  /**
   * Scale the pairplot PNG to use stack width and viewport height while keeping
   * aspect ratio (square cells in the figure stay square on screen).
   */
  function syncPairplotImgScale() {
    var maxW = stack.clientWidth;
    if (!maxW) {
      return;
    }
    var cssCap =
      readCssLengthPx(viewport, "maxHeight") ||
      readCssLengthPx(stack, "maxHeight") ||
      Math.min(window.innerHeight * 0.88, 1200);
    var palH = 0;
    var maxH = Math.max(160, cssCap - palH - 10);
    var nw;
    var nh;
    if (
      pairplotObjectUrl &&
      el.naturalWidth &&
      el.naturalHeight &&
      !pairplotImgIntrinsicStale
    ) {
      nw = el.naturalWidth;
      nh = el.naturalHeight;
    } else if (pairplotFigAspect && isFinite(pairplotFigAspect) && pairplotFigAspect > 0) {
      nh = 1000;
      nw = 1000 * pairplotFigAspect;
    } else {
      el.style.width = "";
      el.style.height = "";
      return;
    }
    var scale = Math.min(maxW / nw, maxH / nh);
    if (!isFinite(scale) || scale <= 0) {
      return;
    }
    el.style.width = Math.round(nw * scale) + "px";
    el.style.height = Math.round(nh * scale) + "px";
  }

  function syncSkeletonBounds() {
    syncPairLegendMiddleWidth();
    syncPairHistVerticalMetrics();
    syncPairplotImgScale();
    var stackRect = stack.getBoundingClientRect();
    if (!stackRect.width || !stackRect.height) {
      return;
    }
    var imgRect = el.getBoundingClientRect();
    var useImgRect = imgRect.width > 0 && imgRect.height > 0;
    var left = 0;
    var top = 0;
    var width = stackRect.width;
    var height = stackRect.height;
    if (useImgRect) {
      left = imgRect.left - stackRect.left;
      top = imgRect.top - stackRect.top;
      width = imgRect.width;
      height = imgRect.height;
    }
    skel.style.left = left + "px";
    skel.style.top = top + "px";
    skel.style.width = width + "px";
    skel.style.height = height + "px";
  }

  function syncControlsAlignment(cells) {
    if (!controlsSide) {
      return;
    }
    var minGapPx = 8;
    var insets = gridVerticalInsetsFromCells(cells || placeholderCells);
    var imgRect = el.getBoundingClientRect();
    var sideRect = controlsSide.getBoundingClientRect();
    if (!imgRect || imgRect.height <= 0 || !sideRect) {
      controlsCard.style.marginTop = "0px";
      return;
    }
    var previousMargin = controlsCard.style.marginTop;
    controlsCard.style.marginTop = "0px";
    var baseTop = controlsCard.offsetTop;
    var cardHalf = controlsCard.offsetHeight * 0.5;
    controlsCard.style.marginTop = previousMargin;
    var plotCenterGlobal = imgRect.top + imgRect.height * (insets.top + (1 - insets.top - insets.bottom) * 0.5);
    var plotCenterLocal = plotCenterGlobal - sideRect.top;
    var desiredTop = plotCenterLocal - cardHalf;
    var px = Math.max(minGapPx, desiredTop - baseTop);
    controlsCard.style.marginTop = Math.round(px) + "px";
  }

  function discreteLabelColorsSig(p) {
    var d = (p && p.discrete_label_colors) || {};
    if (!d || typeof d !== "object") {
      return "";
    }
    var ks = Object.keys(d).sort();
    var parts = [];
    var ki;
    for (ki = 0; ki < ks.length; ki++) {
      parts.push(ks[ki] + "=" + String(d[ks[ki]]));
    }
    return parts.join("|");
  }

  function dirtyIndices(prev, cur) {
    if (!prev) {
      var all = [];
      for (var t = 0; t < zdim * zdim; t++) {
        all.push(t);
      }
      return all;
    }
    var palPrev = prev.palette || "Viridis";
    var palCur = cur.palette || "Viridis";
    var cfPrev = JSON.stringify(prev.color_filter != null ? prev.color_filter : null);
    var cfCur = JSON.stringify(cur.color_filter != null ? cur.color_filter : null);
    if (cfPrev !== cfCur) {
      var allF = [];
      for (var tf = 0; tf < zdim * zdim; tf++) {
        allF.push(tf);
      }
      return allF;
    }
    if (discreteLabelColorsSig(prev) !== discreteLabelColorsSig(cur)) {
      var allD = [];
      for (var td = 0; td < zdim * zdim; td++) {
        allD.push(td);
      }
      return allD;
    }
    if (
      prev.color_col === cur.color_col
      && prev.diagonal_emb === cur.diagonal_emb
      && prev.upper_style === cur.upper_style
      && palPrev === palCur
    ) {
      return [];
    }
    if (palPrev !== palCur) {
      var allPal = [];
      for (var tp = 0; tp < zdim * zdim; tp++) {
        allPal.push(tp);
      }
      return allPal;
    }
    var s = new Set();
    if (prev.color_col !== cur.color_col) {
      for (var i = 0; i < zdim; i++) {
        for (var j = 0; j < zdim; j++) {
          if (i > j) {
            s.add(i * zdim + j);
          }
        }
      }
    }
    if (prev.diagonal_emb !== cur.diagonal_emb) {
      for (var k = 0; k < zdim; k++) {
        s.add(k * zdim + k);
      }
    }
    if (prev.upper_style !== cur.upper_style) {
      for (var ii = 0; ii < zdim; ii++) {
        for (var jj = 0; jj < zdim; jj++) {
          if (ii < jj) {
            s.add(ii * zdim + jj);
          }
        }
      }
    }
    return Array.from(s);
  }

  function applyBusy(indices) {
    var busy = new Set(indices);
    skel.querySelectorAll(".pairplot-skel-cell").forEach(function(cell) {
      var idx = parseInt(cell.getAttribute("data-idx"), 10);
      var on = busy.has(idx);
      cell.classList.toggle("pairplot-skel-cell--busy", on);
    });
  }

  function setPairLoading(on, opts) {
    opts = opts || {};
    var keepImageVisible = !!opts.keepImageVisible;
    /** First PNG load: no grid skeleton — only the full-stack overlay message. */
    var simpleInitialLoad = on && !keepImageVisible;
    viewport.setAttribute("aria-busy", on ? "true" : "false");
    /** PNG already includes axis labels — drop any HTML copies before showing skeleton on top. */
    if (on && keepImageVisible) {
      var edgeLabEarly = document.getElementById("pairplot-skel-edge-labels");
      if (edgeLabEarly) {
        edgeLabEarly.innerHTML = "";
      }
    }
    skel.classList.toggle("pairplot-skeleton--show", on && !simpleInitialLoad);
    if (!on) {
      applyBusy([]);
    }
    if (simpleInitialLoad) {
      renderOverlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
      renderOverlay.classList.add("cryo-plot-rendering-overlay--show");
      renderOverlay.setAttribute("aria-hidden", "false");
    } else if (on && keepImageVisible) {
      renderOverlay.classList.add("cryo-plot-rendering-overlay--nonblocking");
      renderOverlay.classList.add("cryo-plot-rendering-overlay--show");
      renderOverlay.setAttribute("aria-hidden", "false");
    } else {
      renderOverlay.classList.remove("cryo-plot-rendering-overlay--show");
      renderOverlay.classList.remove("cryo-plot-rendering-overlay--nonblocking");
      renderOverlay.setAttribute("aria-hidden", "true");
    }
    if (on) {
      if (!keepImageVisible) {
        el.classList.remove("pairplot-img--ready");
      }
    } else {
      el.classList.add("pairplot-img--ready");
    }
    pairPaletteSelect.classList.toggle("pairplot-palette-select--hidden-during-plot-render", on);
    if (!on) pairPaletteMenu.close();
  }

  applyCellLayout(placeholderCells);
  syncSkeletonBounds();
  syncControlsAlignment(placeholderCells);

  /**
   * Drop the request in flight: its reply is ignored, and an image it has started to
   * load is swapped back for the one it was replacing.
   */
  function cancelPendingPairplot() {
    pairRequestSeq++;
    if (pendingAbort) {
      try { pendingAbort.abort(); } catch (eAbort) { /* already settled */ }
    }
    pendingAbort = null;
    pendingPayload = null;
    if (pendingImage) {
      el.onload = null;
      el.onerror = null;
      if (pendingImage.prevUrl) {
        el.src = pendingImage.prevUrl;
      } else {
        el.removeAttribute("src");
      }
      pairplotObjectUrl = pendingImage.prevUrl || null;
      URL.revokeObjectURL(pendingImage.nextUrl);
      pendingImage = null;
      pairplotImgIntrinsicStale = false;
    }
  }

  function draw() {
    var colorCol = checkedVal("color_cov");
    if (!colorCol || colorCol === "none") {
      cancelPendingPairplot();
      status.textContent = "Pick a color covariate.";
      setPairLoading(false);
      lastPayload = null;
      if (pairplotObjectUrl) {
        URL.revokeObjectURL(pairplotObjectUrl);
        pairplotObjectUrl = null;
      }
      pairplotImgIntrinsicStale = false;
      el.removeAttribute("src");
      el.style.width = "";
      el.style.height = "";
      el.classList.remove("pairplot-img--ready");
      syncSkeletonBounds();
      syncControlsAlignment(placeholderCells);
      return;
    }
    var payload = currentPayload();
    status.textContent = "";
    var dirty = dirtyIndices(lastPayload, payload);
    if (dirty.length === 0) {
      /* The image on screen already has these settings. A request still in flight is
         for others (Hex, then straight back to Scatter): without dropping it, its image
         would land under controls that no longer match it. */
      if (pendingPayload) {
        cancelPendingPairplot();
        setPairLoading(false);
        syncSkeletonBounds();
        syncControlsAlignment(activeCellLayout);
      }
      return;
    }
    if (pendingPayload && dirtyIndices(pendingPayload, payload).length === 0) {
      return; /* the request in flight is for exactly these settings */
    }
    cancelPendingPairplot();
    var seq = ++pairRequestSeq;
    pendingPayload = payload;
    pendingAbort = typeof AbortController === "function" ? new AbortController() : null;
    var hasRenderableImg = !!(pairplotObjectUrl && el.complete && el.naturalWidth > 0);
    if (hasRenderableImg) {
      applyBusy(dirty);
    } else {
      applyBusy([]);
    }
    setPairLoading(true, {
      keepImageVisible: hasRenderableImg
    });
    syncSkeletonBounds();
    syncControlsAlignment(activeCellLayout);
    var prevUrl = pairplotObjectUrl;
    /** PNG already has Matplotlib axis labels — skip HTML duplicates during incremental refresh. */
    var skipHtmlEdgeLabels = hasRenderableImg;
    inTwoFrames(function() {
      if (seq !== pairRequestSeq) return;
      fetch(pageCfg.urls.apiPairplot, {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload),
        signal: pendingAbort ? pendingAbort.signal : undefined
      })
        .then(function(r) {
          return r.text().then(function(text) {
            var data;
            try {
              data = JSON.parse(text);
            } catch (parseErr) {
              throw new Error(
                r.ok
                  ? "Invalid JSON from server."
                  : "Server error (non-JSON — check terminal / logs)."
              );
            }
            if (!r.ok) {
              throw new Error((data && data.error) || r.statusText || "Request failed");
            }
            if (!data.png_b64 || !data.cells) {
              throw new Error("Invalid pairplot response.");
            }
            return data;
          });
        })
        .then(function(data) {
          if (seq !== pairRequestSeq) return; /* superseded by a newer request */
          pendingAbort = null;
          applyCellLayout(data.cells, {
            edgeLabels: !skipHtmlEdgeLabels
          });
          activeCellLayout = data.cells;
          syncControlsAlignment(data.cells);
          syncPairplotImgScale();
          syncSkeletonBounds();
          var bin = atob(data.png_b64);
          var bytes = new Uint8Array(bin.length);
          for (var b = 0; b < bin.length; b++) {
            bytes[b] = bin.charCodeAt(b);
          }
          var blob = new Blob([bytes], { type: "image/png" });
          var nextUrl = URL.createObjectURL(blob);
          pairplotObjectUrl = nextUrl;
          pairplotImgIntrinsicStale = true;
          pendingImage = { nextUrl: nextUrl, prevUrl: prevUrl };
          el.onload = function() {
            if (prevUrl) {
              URL.revokeObjectURL(prevUrl);
            }
            el.onload = null;
            pendingImage = null;
            pendingPayload = null;
            pairplotImgIntrinsicStale = false;
            lastPayload = payload;
            setPairLoading(false);
            syncPairplotImgScale();
            syncSkeletonBounds();
            syncControlsAlignment(data.cells);
            el.classList.add("pairplot-img--ready");
          };
          el.onerror = function() {
            el.onerror = null;
            el.onload = null;
            pendingImage = null;
            pendingPayload = null;
            URL.revokeObjectURL(nextUrl);
            pairplotObjectUrl = prevUrl || null;
            pairplotImgIntrinsicStale = false;
            setPairLoading(false);
            status.textContent = "Image failed to load.";
          };
          el.src = nextUrl;
          syncPairplotImgScale();
          syncSkeletonBounds();
          syncControlsAlignment(data.cells);
          /* Do not call ``onload`` from ``complete``/``naturalWidth`` here — right after a new
             ``blob:`` ``src`` those fields can still describe the *previous* image, so a manual
             ``onload`` runs too early: ``lastPayload`` updates while the bitmap is stale, and the
             next discrete toggle can look like a no-op (``dirtyIndices`` thinks nothing changed). */
        })
        .catch(function(e) {
          if (seq !== pairRequestSeq) return; /* aborted or superseded */
          pendingAbort = null;
          pendingPayload = null;
          setPairLoading(false);
          status.textContent = e.message || "Failed.";
        });
    });
  }

  document.querySelectorAll("input[name=\"color_cov\"]").forEach(function(inp) {
    inp.addEventListener("change", function() {
      pairDiscreteColorOverrides = {};
      refreshLegendThen(draw);
    });
  });
  document.querySelectorAll(".cryo-dash-controls input[type=radio]").forEach(function(inp) {
    if (inp.name === "color_cov") {
      return;
    }
    inp.addEventListener("change", draw);
  });
  document.querySelectorAll("#pairplot-palette-select input[name=\"pairplot_palette\"]").forEach(function(inp) {
    inp.addEventListener("change", function() {
      pairColorLegend.refreshHistogramColors();
      draw();
    });
  });
  saveBtn.addEventListener("click", function() {
    var payload = currentPayload();
    if (!payload.color_col || payload.color_col === "none") {
      status.textContent = "Pick a color covariate before saving.";
      return;
    }
    var entered = window.prompt(
      "PNG filename (saved under: " + saveDefaultDir + ")",
      saveDefaultName
    );
    if (entered === null) return;
    var filename = String(entered).trim() || saveDefaultName;
    saveBtn.disabled = true;
    status.textContent = "Saving PNG…";
    var saveBody = {
      color_col: payload.color_col,
      diagonal_emb: payload.diagonal_emb,
      upper_style: payload.upper_style,
      palette: payload.palette || "Viridis",
      color_filter: payload.color_filter || null,
      filename: filename
    };
    if (payload.discrete_label_colors) {
      saveBody.discrete_label_colors = payload.discrete_label_colors;
    }
    fetch(pageCfg.urls.apiSavePairplotPng, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(saveBody)
    })
      .then(function(r) { return r.json().then(function(j) { return { ok: r.ok, j: j }; }); })
      .then(function(res) {
        if (!res.ok) {
          status.textContent = (res.j && res.j.error) ? res.j.error : "Save failed.";
          return;
        }
        status.textContent = "Saved PNG to " + res.j.path;
      })
      .catch(function(err) {
        status.textContent = (err && err.message) ? err.message : "Save failed.";
      })
      .finally(function() {
        saveBtn.disabled = false;
      });
  });
  window.addEventListener("resize", syncSkeletonBounds);
  /**
   * Lay out the grid's columns, centre the menu card on the grid, then place the
   * legend: it takes the card's top, so it comes after the card has moved.
   */
  function syncPairLayout() {
    syncPairplotTripleGridColumns();
    syncSkeletonBounds();
    syncControlsAlignment(activeCellLayout);
    syncPairContinuousHistogramLayout();
  }
  window.addEventListener("resize", syncPairLayout);
  if (window.CryoResizeObserverUtils) {
    var pairTripleRow = document.querySelector(
      ".cryo-dash-page--pairplot .cryo-dash-row--plot-triple"
    );
    /* The side column is as tall as its row, so text above the card that re-wraps
       (when the web font arrives, say) moves the card without resizing it or the
       row: its children are watched as well. */
    var sideBlocks = controlsSide ? Array.prototype.slice.call(controlsSide.children) : [];
    window.CryoResizeObserverUtils.observeResize(
      [stack, el, pairTripleRow].concat(sideBlocks),
      syncPairLayout
    );
    /* The header moves the whole row when its height changes (its text re-wraps when
       the bold web font arrives), and resizes none of the above. */
    window.CryoResizeObserverUtils.observePageShift(syncPairLayout);
  }
  requestAnimationFrame(function() {
    requestAnimationFrame(function() {
      syncPairplotTripleGridColumns();
      syncPairLegendScreenHeight();
      syncPairLegendMiddleWidth();
    });
  });
  refreshLegendThen(function() {
    if (checkedVal("color_cov") && checkedVal("color_cov") !== "none") {
      draw();
    }
  });
})();
