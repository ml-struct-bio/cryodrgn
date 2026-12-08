"""The particle explorer (``/explorer``) as a user has it in front of them.

``ExplorerPage.state()`` is what the page shows: the menus, the scatter, the selection
and its counter, the colour legend, the image cache and the image grid. The methods are
what a user does with them, and each waits until the page has done it. Journeys in
``tests/dashboard/test_dashboard_particle_explorer.py`` act, then compare that state with what the
run holds. The actions on the colour legend and in the two file dialogs are the ones
every page with a legend has (``ColourLegend`` and ``FileDialog`` in ``controls.py``).

Regions of the plot are given as fractions of its axis ranges (``x0``, ``x1`` from the
left, ``y0``, ``y1`` from the bottom), so a test names the same part of the plot
whatever the size of the page.
"""

from __future__ import annotations

import json
from urllib.parse import parse_qs, urlsplit

from tests.dashboard.interface_pages import DashboardPage
from tests.dashboard.interface_pages.controls import ColourLegend, FileDialog, LegendIds

# The route of the volume panel: "Generate volumes" and "Animate volumes" ask it.
_VOLUME_MEDIA = "/api/explorer_volume_media"


def _asks_for_volumes(response) -> bool:
    return response.url.endswith(_VOLUME_MEDIA)


# What the user sees of the explorer.
_STATE_JS = """() => {
  var $ = function (id) { return document.getElementById(id); };
  var P = window.CryoPlotlyArrays;
  var all = function (root, selector) {
    return Array.from((root || document).querySelectorAll(selector));
  };
  var text = function (el) {
    return el ? (el.textContent || '').replace(/\\s+/g, ' ').trim() : '';
  };
  var shown = function (el) {
    return !!(el && !el.hidden && el.getClientRects().length);
  };
  var shownText = function (id) { return shown($(id)) ? text($(id)) : ''; };
  var number = function (s) {
    var m = /-?[\\d,]+/.exec(s || '');
    return m ? parseInt(m[0].replace(/,/g, ''), 10) : null;
  };
  var button = function (id) {  // the line breaks of a label read as spaces
    var b = $(id);
    var label = b.innerHTML.replace(/<br[^>]*>/gi, ' ').replace(/<[^>]*>/g, '');
    return { label: label.replace(/\\s+/g, ' ').trim(), enabled: !b.disabled };
  };
  var busy = function (id) {
    return $(id).classList.contains('cryo-plot-rendering-overlay--show');
  };
  var axisTitle = function (axis) {
    return String(((axis || {}).title || {}).text || '').replace(/<[^>]*>/g, '');
  };

  var gd = $('scatter');
  var layout = gd.layout || {};
  var full = gd._fullLayout || {};
  var meta = layout.meta || {};
  var points = (gd.data || [])[0] || {};
  var scene = full._plots && full._plots.xy ? full._plots.xy._scene : null;

  // The colour menu entry that carries the title of the plot's colour legend.
  var colourMenu = $('sc');
  var legendTitle = (meta.cdrgn_color_legend || {}).title;
  var plotColour = 'none';
  if (legendTitle != null) {
    var entry = all(colourMenu, 'option').find(function (o) {
      return o.textContent === legendTitle;
    });
    plotColour = entry ? entry.value : legendTitle;
  }
  // The colour the points of each category have on the plot.
  var categoryColours = null;
  var markerColours = (points.marker || {}).color;
  if (meta.cdrgn_color_mode === 'discrete' && P.isArray(markerColours)) {
    categoryColours = {};
    for (var i = 0, n = P.length(points.x); i < n; i++) {
      var key = String(P.rowAt(points.customdata, i)[2]);
      var colour = String(P.valueAt(markerColours, i)).toLowerCase();
      var mixed = key in categoryColours && categoryColours[key] !== colour;
      categoryColours[key] = mixed ? 'mixed' : colour;
    }
  }
  var regions = (layout.shapes || []).filter(function (s) {
    return String(s.name || '').indexOf('cdrgn_commit_shape') === 0;
  });
  var madeWith = { 'lead-mode-lasso': 'region', 'lead-mode-threshold': 'threshold',
                   'lead-mode-discrete': 'categories' };
  var lead = all(document, '.cryo-explorer-lead-item--active')[0];

  var legendKind = null;
  if (shown($('color-hist-panel'))) {
    legendKind = shown($('color-discrete-wrap')) ? 'categories'
      : shown($('color-continuous-hist-wrap')) ? 'histogram' : null;
  }
  var histogram = $('color-hist')._fullLayout;
  var invert = all($('color-legend-region-invert-slot'), '[data-invert-cell]')[0];
  var palette = document.querySelector('input[name="scatter_palette"]:checked');

  var limit = number($('montage-cache-size-input').getAttribute('max')) || 0;
  var loadAll = button('btn-view-images');
  var left = /^Load remaining/.test(loadAll.label) ? number(loadAll.label) : null;

  var dialog = null;
  [['save', 'sel-file-browser-panel', 'sel-fb-modal-title', 'sel-fb-path',
    'sel-fb-list'],
   ['covariate', 'covariate-pkl-browser-panel', 'covariate-pkl-modal-title',
    'covariate-pkl-path', 'covariate-pkl-list']].forEach(function (d) {
    if (!shown($(d[1]))) return;
    dialog = {
      kind: d[0],
      title: text($(d[2])),
      folder: text($(d[3])),
      entries: all($(d[4]), 'li .fb-name').map(text),
      listed: !all($(d[4]), 'li').some(function (li) {
        return /^Loading/.test(text(li));
      }),
      name: d[0] === 'save' ? $('sel-fb-save-name').value : null,
      note: d[0] === 'covariate' ? text($('covariate-pkl-status')) : null
    };
  });

  return {
    x: $('sx').value,
    y: $('sy').value,
    colour: colourMenu.value,
    axes: all($('sx'), 'option').map(function (o) { return o.value; }),
    colours: all(colourMenu, 'option').map(function (o) { return o.value; })
      .filter(function (v) { return v !== 'none' && v.indexOf('__') !== 0; }),
    plot: {
      x: axisTitle(layout.xaxis),
      y: axisTitle(layout.yaxis),
      colour: plotColour,
      colour_kind: meta.cdrgn_color_mode || 'none',
      category_colours: categoryColours,
      points: points.x ? P.length(points.x) : 0,
      drawing: busy('scatter-rendering-overlay'),
      note: text($('scatter-plot-status')),
      x_range: full.xaxis ? full.xaxis.range.slice() : null,
      y_range: full.yaxis ? full.yaxis.range.slice() : null,
      marked: points.selectedpoints ? points.selectedpoints.length : 0,
      regions: regions.map(function (s) {
        return { colour: (s.line || {}).color || null,
                 under_points: s.layer === 'between' };
      }),
      region_outlines: all(gd, 'g[class*="shapelayer"] path[data-index]').length,
      pending_outlines: (layout.selections || []).length,
      letters: all(document, '.cryo-explorer-grid-letter-glyph').map(text),
      webgl: !!(scene && scene.scatter2d) && !gd.querySelector('.no-webgl')
    },
    selection: {
      count: number(text($('sel-count'))),
      of: number(text($('sel-count')).split('/')[1]),
      share: text($('sel-pie-pct')),
      footnote: shownText('sel-count-footnote'),
      made_with: lead ? madeWith[lead.id] : null,
      can_clear: !$('clear-explorer-selection').disabled,
      can_save: !$('particle-sel-fieldset').disabled,
      chips: all(document, '.cryo-explorer-scatter-region-chip').map(function (chip) {
        var count = chip.querySelector('.cryo-cc-discrete-switch-count');
        return { region: Number(chip.getAttribute('data-region-idx')),
                 particles: number(text(count)) };
      }),
      save_note: text($('save-status')),
      tooltip: shownText('box-select-tooltip')
    },
    legend: {
      open: $('color-selection-panel-toggle').getAttribute('aria-expanded') === 'true',
      kind: legendKind,
      heading: shownText('color-legend-region-heading'),
      categories: all(
        $('color-discrete-switches'), '.cryo-cc-discrete-cell[data-cat-key]'
      ).map(function (cell) {
        var count = cell.querySelector('.cryo-cc-discrete-switch-count');
        return {
          key: cell.getAttribute('data-cat-key'),
          label: text(cell.querySelector('.cryo-cc-discrete-switch-label')),
          particles: number(text(count)),
          on: cell.querySelector('input[type="checkbox"]').checked
        };
      }),
      invert: invert && shown(invert) ? text(invert) : null,
      values: legendKind === 'histogram' && histogram
        ? histogram.xaxis.range.slice() : null,
      threshold: text($('color-threshold-status')),
      box: { label: text($('color-hist-mode-check-caption')),
             ticked: $('color-hist-mode-check').checked },
      palette: palette ? palette.value : null
    },
    cache: {
      size: number($('montage-cache-size-input').value),
      size_label: text($('montage-cache-size-label-text')),
      limit: limit,
      images: left == null ? 0 : limit - left,
      note: text($('preload-status')),
      build: button('btn-expand-cache'),
      load_all: loadAll,
      add_selection: button('btn-cache-selection-uncached'),
      can_clear: !$('btn-clear-image-cache').disabled,
      loading: busy('montage-preload-overlay') || shown($('image-cache-progress'))
    },
    grid: {
      open: $('image-grid-menu-toggle').getAttribute('aria-expanded') === 'true',
      hint: shownText('image-grid-inactive-note'),
      size: Number($('grid-size').value),
      can_resample: !$('btn-montage-resample-cache').disabled,
      resample_label: text($('btn-montage-resample-cache')),
      inverted: $('montage-grid').classList
        .contains('cryo-montage-grid--invert-particles'),
      choose_tilt: shown($('image-grid-tilt-switch'))
        ? $('image-grid-tilt-check').checked : null,
      cells: all($('montage-grid'), '.cryo-montage-cell').map(function (cell) {
        var image = cell.querySelector('img');
        var arrows = cell.querySelector('.cryo-montage-tilt-nav');
        var stepping = !arrows.hidden;
        var buttons = all(arrows, '.cryo-montage-tilt-btn');
        var tilt = text(arrows.querySelector('.cryo-montage-tilt-label'));
        return {
          letter: text(cell.querySelector('.cryo-montage-label')),
          row: number(text(cell.querySelector('.cryo-montage-idx'))),
          image: /^data:image/.test(image.getAttribute('src') || ''),
          kind: (/^data:image\\/(\\w+)/.exec(image.getAttribute('src') || '') || [])[1]
            || null,
          caption: text(cell.querySelector('.cryo-montage-covar')),
          faded: image.style.opacity === '0.5',
          tilt: stepping ? tilt : null,
          earlier: stepping && !buttons[0].disabled,
          later: stepping && !buttons[1].disabled
        };
      })
    },
    notices: {
      images: text($('particle-images-notice')),
      saving: text($('selection-export-notice'))
    },
    volumes_panel: !!$('volumes-panel-toggle'),
    volumes: !$('volumes-panel-toggle') ? null : {
      open: $('volumes-panel-toggle').getAttribute('aria-expanded') === 'true',
      status: text($('volume-status')),
      working: !$('volume-status-progress').hidden,
      generate: button('btn-volume-generate'),
      animate: button('btn-volume-animate'),
      animate_hint: $('btn-volume-animate').title
    },
    dialog: dialog
  };
}"""

# Hand Plotly's "selected" event to the page, with the geometry Plotly would have put in
# ``layout.selections``. A mouse drag cannot do this in a browser without working WebGL
# (see ``drag_region``). The page's handler takes the shapes from the layout and the
# rows from the event's points, so both are provided here. The geometry is assigned, not
# passed through ``Plotly.relayout``, which would re-enter Plotly's own reselect path.
_SELECT_JS = """(spec) => {
  var gd = document.getElementById('scatter');
  var P = window.CryoPlotlyArrays;
  var xRange = gd._fullLayout.xaxis.range, yRange = gd._fullLayout.yaxis.range;
  var at = function (range, f) { return range[0] + (range[1] - range[0]) * f; };
  var corners = spec.corners.map(function (c) {
    return [at(xRange, c[0]), at(yRange, c[1])];
  });
  var inside, shape, event = {};
  if (spec.kind === 'box') {
    var x = [corners[0][0], corners[2][0]].sort(function (a, b) { return a - b; });
    var y = [corners[0][1], corners[2][1]].sort(function (a, b) { return a - b; });
    shape = { type: 'rect', xref: 'x', yref: 'y',
              x0: x[0], x1: x[1], y0: y[0], y1: y[1] };
    event.range = { x: x, y: y };
    inside = function (px, py) {
      return px >= x[0] && px <= x[1] && py >= y[0] && py <= y[1];
    };
  } else {
    var path = corners.map(function (c) { return c[0] + ',' + c[1]; }).join('L');
    shape = { type: 'path', xref: 'x', yref: 'y', path: 'M' + path + 'Z' };
    inside = function (px, py) {
      var hit = false;
      for (var i = 0, j = corners.length - 1; i < corners.length; j = i++) {
        var a = corners[i], b = corners[j];
        var crosses = (a[1] > py) !== (b[1] > py)
          && px < (b[0] - a[0]) * (py - a[1]) / (b[1] - a[1]) + a[0];
        if (crosses) hit = !hit;
      }
      return hit;
    };
  }
  var trace = gd.data[0];
  event.points = [];
  for (var k = 0, n = P.length(trace.x); k < n; k++) {
    var px = P.valueAt(trace.x, k), py = P.valueAt(trace.y, k);
    if (!inside(px, py)) continue;
    event.points.push({ curveNumber: 0, pointIndex: k, x: px, y: py,
                        customdata: P.rowAt(trace.customdata, k) });
  }
  gd.layout.dragmode = spec.kind === 'box' ? 'select' : 'lasso';
  if (!Array.isArray(gd.layout.selections)) gd.layout.selections = [];
  gd.layout.selections.push(shape);
  gd.emit('plotly_selected', event);
  return { corners: corners,
           rows: event.points.map(function (p) { return Number(p.customdata[1]); }) };
}"""

# Hand Plotly's "click" event for the point of one particle to the page, once or twice.
_POINT_EVENT_JS = """([row, times]) => {
  var gd = document.getElementById('scatter');
  var P = window.CryoPlotlyArrays;
  var trace = gd.data[0];
  for (var i = 0, n = P.length(trace.x); i < n; i++) {
    var custom = P.rowAt(trace.customdata, i);
    if (Number(custom[1]) !== row) continue;
    var point = { curveNumber: 0, pointIndex: i, x: P.valueAt(trace.x, i),
                  y: P.valueAt(trace.y, i), customdata: custom };
    for (var k = 0; k < times; k++) gd.emit('plotly_click', { points: [point] });
    return true;
  }
  return false;
}"""

_SELECTED_ROWS_JS = """() => {
  var trace = document.getElementById('scatter').data[0];
  var P = window.CryoPlotlyArrays;
  return (trace.selectedpoints || []).map(function (i) {
    return Number(P.rowAt(trace.customdata, i)[1]);
  });
}"""

_PLOT_AREA_JS = """() => {
  var gd = document.getElementById('scatter');
  var rect = gd.getBoundingClientRect();
  var x = gd._fullLayout.xaxis, y = gd._fullLayout.yaxis;
  return { left: rect.left + x._offset, top: rect.top + y._offset,
           width: x._length, height: y._length };
}"""

_CHIP_PLACES_JS = """() => {
  var places = {};
  var chips = document.querySelectorAll('.cryo-explorer-scatter-region-chip');
  Array.from(chips).forEach(function (chip) {
    var r = chip.getBoundingClientRect();
    places[chip.getAttribute('data-region-idx')] =
      [r.left + r.width / 2, r.top + r.height / 2];
  });
  return places;
}"""

_GRID_IMAGES_JS = """() => {
  var cells = document.querySelectorAll('#montage-grid .cryo-montage-cell');
  return Array.from(cells).map(function (cell) {
    var row = /\\d+/.exec(cell.querySelector('.cryo-montage-idx').textContent);
    return [row ? Number(row[0]) : null, cell.querySelector('img').getAttribute('src')];
  });
}"""

# Every Plotly call that redraws the scatter, recorded from before the page's own script
# runs: the plotting library is wrapped at the moment the page defines it. This is a
# measurement that one journey compares (which calls, in which order, on the scatter
# alone), put on a tab only for that journey. ``PlotWatch`` of the 3-D and the landscape
# pages wraps the same library for another purpose, a wait (is any call on any plot in
# progress or recent, whichever it is), and takes hold of each call's promise to tell;
# so the two are kept apart.
_COUNT_DRAWS_JS = """(() => {
  var names = ['newPlot', 'react', 'restyle', 'relayout', 'update', 'addTraces',
               'deleteTraces', 'redraw'];
  var plotly;
  window.__explorerDraws = { calls: [], seen: 0, since: 0 };
  Object.defineProperty(window, 'Plotly', {
    configurable: true,
    get: function () { return plotly; },
    set: function (library) {
      plotly = library;
      names.forEach(function (name) {
        var draw = library && library[name];
        if (typeof draw !== 'function' || draw.counted) return;
        library[name] = function (gd) {
          var el = typeof gd === 'string' ? document.getElementById(gd) : gd;
          if (el && el.id === 'scatter') window.__explorerDraws.calls.push(name);
          return draw.apply(this, arguments);
        };
        library[name].counted = true;
      });
    }
  });
})()"""

_DRAWS_AT_REST_JS = """(quiet) => {
  var d = window.__explorerDraws;
  var now = performance.now();
  if (d.seen !== d.calls.length || !d.since) { d.seen = d.calls.length; d.since = now; }
  return now - d.since >= quiet;
}"""

_TAKE_DRAWS_JS = """() => {
  var d = window.__explorerDraws;
  d.seen = 0;
  d.since = 0;
  return d.calls.splice(0);
}"""


class ExplorerPage(ColourLegend, FileDialog, DashboardPage):
    """The particle explorer of one run, in a browser."""

    path = "/explorer"
    plot_id = "scatter"
    STATE_JS = _STATE_JS
    legend = LegendIds(
        panel="color-hist-panel",
        switches="color-discrete-switches",
        histogram="color-hist",
        box="color-hist-mode-check",
        palette="scatter",
    )
    histogram_upright = False

    def __init__(self, page, base_url: str, *, timeout_ms: int = 30_000) -> None:
        super().__init__(page, base_url, timeout_ms=timeout_ms)
        self._replies: list[dict] = []
        self._unread: list = []
        self._waits = 0
        page.on("response", self._note_response)

    def close(self) -> None:
        """Stop noting the tab's replies; other drivers may go on using the tab."""
        self.page.remove_listener("response", self._note_response)

    # -- getting there and waiting -----------------------------------------------------

    def open(self, path: str | None = None):
        self._read_replies()  # their bodies are gone once the page is left
        return super().open(path)

    def wait_ready(self) -> None:
        """The scatter is drawn and its controls answer."""
        # The second trace carries the grid letters; with it the plot's events are set.
        self.wait_for_plot(min_traces=2)
        self.wait_state("s.cache.build.enabled")
        self.wait_idle()

    def wait_idle(self) -> None:
        """Nothing is being drawn or loaded, and the plot takes a new selection.

        The page ignores selection events for a moment after it changed the selection
        itself; it says when it listens again.
        """
        self.wait_state(
            "!s.plot.drawing && !s.cache.loading"
            " && window.__cryodrgnSelectionEventsReady === true"
            " && !(window.CryoPagePending && window.CryoPagePending.count())"
        )

    def wait_shown(self) -> None:
        """The plot shows the axes and the colour the menus name."""
        self.wait_state(
            "s.plot.x === s.x && s.plot.y === s.y && s.plot.colour === s.colour"
        )
        self.wait_idle()

    def wait_still(self, quiet_ms: int = 400) -> None:
        """Wait until what the user sees has not changed for ``quiet_ms``, from now."""
        self._waits += 1
        self.page.wait_for_function(
            f"""([quiet, wait]) => {{
              var w = window.__explorerStill;
              var now = performance.now();
              var seen = JSON.stringify(({self.STATE_JS})());
              if (!w || w.wait !== wait || w.seen !== seen) {{
                window.__explorerStill = {{ wait: wait, seen: seen, since: now }};
                return false;
              }}
              return now - w.since >= quiet;
            }}""",
            arg=[quiet_ms, self._waits],
            timeout=self.timeout_ms,
        )

    # -- what the server and the page told each other ----------------------------------

    def _note_response(self, response) -> None:
        if "/api/" in response.url:
            self._unread.append(response)

    def _read_replies(self) -> None:
        unread, self._unread = self._unread, []
        for response in unread:
            url = urlsplit(response.url)
            asked = {key: values[-1] for key, values in parse_qs(url.query).items()}
            if response.request.method == "POST":
                try:
                    asked = json.loads(response.request.post_data or "{}")
                except ValueError:
                    asked = {}
            try:
                reply = response.json()
            except Exception:
                reply = None
            self._replies.append(
                {
                    "route": url.path,
                    "asked": asked,
                    "status": response.status,
                    "reply": reply,
                }
            )

    def replies(self, route: str) -> list[dict]:
        """The page's requests to ``route`` so far, oldest first.

        Each is ``{"asked", "status", "reply"}``: the JSON body sent (for a GET, its
        query), the HTTP status, and the JSON that came back (``None`` if it was none).
        """
        self._read_replies()
        return [reply for reply in self._replies if reply["route"] == route]

    # -- the points --------------------------------------------------------------------

    def points(self) -> dict:
        """The plotted particles: ``{row: (x, y)}``."""
        trace = self.trace(0, keys=("x", "y", "customdata"))
        return {
            int(custom[1]): (x, y)
            for x, y, custom in zip(trace["x"], trace["y"], trace["customdata"])
        }

    def selected_rows(self) -> list:
        """The rows of the particles the plot marks as selected, in ascending order."""
        return sorted(self.page.evaluate(_SELECTED_ROWS_JS))

    def letter_places(self) -> list:
        """Where each grid letter sits on the plot: ``[letter, x, y]`` in plot units."""
        letters = self.trace(1, keys=("x", "y", "text"))
        return [
            list(place) for place in zip(letters["text"], letters["x"], letters["y"])
        ]

    # -- axes and colour ---------------------------------------------------------------

    def choose_x(self, column: str) -> None:
        self.choose("sx", column)
        self.wait_shown()

    def choose_y(self, column: str) -> None:
        self.choose("sy", column)
        self.wait_shown()

    def choose_colour(self, column: str) -> None:
        self.choose("sc", column)
        self._wait_coloured()

    def _wait_coloured(self) -> None:
        """The plot shows the colour of the menu, and the legend is drawn for it."""
        self.wait_shown()
        self.wait_state(
            "s.colour === 'none' ? s.legend.kind === null"
            " : s.legend.values !== null || s.legend.categories.length > 0"
        )

    # -- selecting on the plot ---------------------------------------------------------

    def select_region(self, x0: float, x1: float, y0: float, y1: float) -> dict:
        """Select the particles of a box.

        Returns ``{"rows", "corners"}``: the rows the page found in it, and its corners
        in plot units.
        """
        corners = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
        return self._select({"kind": "box", "corners": corners})

    def lasso_region(self, corners: list) -> dict:
        """Select the particles inside a lasso drawn through ``corners``."""
        return self._select({"kind": "lasso", "corners": corners})

    def _select(self, spec: dict) -> dict:
        self.wait_idle()
        before = len(self.state()["plot"]["regions"])
        picked = self.page.evaluate(_SELECT_JS, spec)
        assert picked["rows"], f"no particle lies in the region {spec['corners']}"
        self._wait_regions(before + 1)
        return picked

    def drag_region(self, x0: float, x1: float, y0: float, y1: float) -> str:
        """Select a box with the mouse: the Box Select tool, then a drag over the plot.
        Returns the tooltip shown half-way through the drag.

        Needs a scatter that is really drawn by WebGL (``state()["plot"]["webgl"]``).
        """
        self.wait_idle()
        before = len(self.state()["plot"]["regions"])
        self.click('#scatter .modebar-btn[data-val="select"]')
        area = self.page.evaluate(_PLOT_AREA_JS)
        start = (
            area["left"] + x0 * area["width"],
            area["top"] + (1 - y0) * area["height"],
        )
        end = (
            area["left"] + x1 * area["width"],
            area["top"] + (1 - y1) * area["height"],
        )
        self.page.mouse.move(*start)
        self.page.mouse.down()
        self.page.mouse.move((start[0] + end[0]) / 2, (start[1] + end[1]) / 2, steps=8)
        self.wait_state("s.selection.tooltip !== ''")
        tooltip = self.state()["selection"]["tooltip"]
        self.page.mouse.move(*end, steps=8)
        self.page.mouse.up()
        self._wait_regions(before + 1)
        return tooltip

    def _wait_regions(self, count: int) -> None:
        self.wait_state(f"s.plot.regions.length === {count}")
        self.wait_idle()
        # Region counters and grid letters are placed a frame after what they follow.
        self.wait_drawn()

    def click_off_the_points(self) -> None:
        """A click on the empty plot while selecting: Plotly reports a deselect."""
        self.wait_idle()
        self.page.evaluate(
            "() => document.getElementById('scatter').emit('plotly_deselect', {})"
        )
        self.wait_idle()
        self.wait_drawn()

    def click_point(self, row: int) -> None:
        """Click the point of a particle the grid does not show: the grid moves to the
        cached images around it."""
        shown = [cell["row"] for cell in self.state()["grid"]["cells"]]
        assert row not in shown, f"row {row} is in the grid already"
        self._click_point(row, times=1)
        self.wait_state(
            f"s.grid.cells.some(function (c) {{ return c.row === {row} && c.image; }})"
        )
        self.wait_idle()

    def double_click_point(self, row: int) -> None:
        """Double-click the point of one particle: its image goes to cell A."""
        self._click_point(row, times=2)
        self.wait_state(f"s.grid.cells[0].row === {row} && s.grid.cells[0].image")
        self.wait_idle()

    def _click_point(self, row: int, *, times: int) -> None:
        clicked = self.page.evaluate(_POINT_EVENT_JS, [row, times])
        assert clicked, f"row {row} is not plotted"

    def clear_selection(self) -> None:
        self.click("#clear-explorer-selection")
        self.wait_state(
            "s.selection.count === 0 && s.plot.regions.length === 0"
            " && !s.selection.can_clear"
        )
        self.wait_idle()

    def remove_region(self, region: int) -> None:
        before = len(self.state()["plot"]["regions"])
        self._chip(region, ".cryo-explorer-scatter-region-chip__remove").click()
        self._wait_regions(before - 1)

    def keep_only_region(self, region: int) -> None:
        self._chip(region, ".cryo-cc-discrete-solo-btn").click()
        self._wait_regions(1)

    def drag_chip(self, region: int, dx: float, dy: float) -> list:
        """Drag a region's counter by its number. Returns where it was dropped (the
        counter is then centred there), in page pixels."""
        self.wait_idle()
        box = self._chip(region, ".cryo-cc-discrete-switch-count").bounding_box()
        x, y = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
        self.page.mouse.move(x, y)
        self.page.mouse.down()
        self.page.mouse.move(x + dx / 2, y + dy / 2, steps=4)
        self.page.mouse.move(x + dx, y + dy, steps=4)
        self.page.mouse.up()
        self.wait_idle()
        self.wait_drawn()
        return [x + dx, y + dy]

    def chip_controls(self, region: int) -> list:
        """The titles of the buttons a region's counter offers, in their order."""
        buttons = self._chip(region, "button")
        return buttons.evaluate_all("(all) => all.map((button) => button.title)")

    def chip_places(self) -> dict:
        """Where each region's counter sits: ``{region: [x, y]}`` in page pixels."""
        places = self.page.evaluate(_CHIP_PLACES_JS)
        return {int(region): place for region, place in places.items()}

    def _chip(self, region: int, part: str):
        return self.page.locator(
            f'.cryo-explorer-scatter-region-chip[data-region-idx="{region}"] {part}'
        )

    # -- saving a selection ------------------------------------------------------------

    def also_save_inverse(self, on: bool = True) -> None:
        self.page.set_checked("#save-inverse", on)

    def save_as_indices_pkl(self) -> str:
        """The one-click button: ``indices.pkl`` in the run's folder. Gives its note."""
        return self._saved(lambda: self.click("#save-indices-pkl"))

    def open_save_dialog(self) -> None:
        """The dialog that saves under a name and in a folder of the user's choice;
        walk it with the actions of ``FileDialog``."""
        self.click("#save-indices-custom")
        self._wait_listed("save")

    def open_region_save_dialog(self, region: int) -> None:
        self._chip(region, ".cryo-explorer-scatter-region-chip__save").click()
        self._wait_listed("save")

    def save_here(self, name: str | None = None, *, with_enter: bool = False) -> str:
        """Name the file in the open dialog and save. Returns the note of the page."""
        if name is not None:
            self.page.fill("#sel-fb-save-name", name)
        if with_enter:
            return self._saved(lambda: self.page.press("#sel-fb-save-name", "Enter"))
        return self._saved(lambda: self.click("#sel-fb-save-btn"))

    def _saved(self, act) -> str:
        act()
        self.settle(100)  # the save request, when one was made, has been answered
        self.wait_state("s.selection.save_note !== ''")
        return self.state()["selection"]["save_note"]

    # -- what the page does after a change to its legend, or a file picked -------------
    # (the actions themselves are ``ColourLegend`` and ``FileDialog``)

    def _legend_changed_by(self, act) -> None:
        """A switch selects its particles on the page; the server is asked nothing."""
        act()
        self.wait_idle()

    def _threshold_changed_by(self, act) -> None:
        """The page asks the server which rows pass: wait for the answer."""
        with self.page.expect_response(
            lambda r: urlsplit(r.url).path == "/api/covariate_threshold_rows",
            timeout=self.timeout_ms,
        ):
            act()
        self.wait_idle()

    def _palette_changed_by(self, act) -> None:
        act()
        self._wait_coloured()

    def _category_recoloured_by(self, act, key: str, colour: str) -> None:
        act()
        self.wait_state(
            f"(s.plot.category_colours || {{}})[{json.dumps(key)}]"
            f" === {json.dumps(colour)}"
        )

    def recolour_category(self, key: str, colour: str) -> None:
        super().recolour_category(key, colour)
        self.wait_shown()  # the redraw for the new colour has come to its end

    def _enter_colour(self, wheel, colour: str) -> None:
        """Set the wheel's three sliders."""
        for channel, start in (("r", 1), ("g", 3), ("b", 5)):
            slider = wheel.locator(f'input[type="range"][data-channel="{channel}"]')
            slider.fill(str(int(colour[start : start + 2], 16)))

    def _file_picked_by(self, pick) -> None:
        pick()
        if self._dialog() is None:  # the covariate was loaded: the plot takes it
            self._wait_coloured()

    # -- the image cache ---------------------------------------------------------------

    def set_cache_size(self, images: int) -> None:
        self.page.fill("#montage-cache-size-input", str(images))
        self.page.locator("#montage-cache-size-input").blur()

    def press_in_cache_size(self, key: str) -> int:
        """Press ``ArrowUp`` or ``ArrowDown`` in the size field. Returns its value."""
        self.page.press("#montage-cache-size-input", key)
        return self.state()["cache"]["size"]

    def press_build(self, images: int) -> None:
        """Ask for a cache of ``images`` (or its expansion to them), and do not wait."""
        self.set_cache_size(images)
        self.click("#btn-expand-cache")

    def build_cache(self, images: int) -> None:
        """Build the cache, or expand it when there is one, to ``images`` in all."""
        self.press_build(images)
        self._wait_cached(f"s.cache.images >= {images}")

    def load_all_images(self) -> None:
        self.click("#btn-view-images")
        self._wait_cached("s.cache.images === s.cache.limit")

    def add_selection_images(self) -> None:
        self.click("#btn-cache-selection-uncached")
        self._wait_cached("/^Add 0 /.test(s.cache.add_selection.label)")

    def clear_cache(self) -> None:
        self.click("#btn-clear-image-cache")
        self.wait_state("s.cache.images === 0 && !s.cache.can_clear && !s.grid.open")
        self.wait_idle()

    def _wait_cached(self, condition: str) -> None:
        self.wait_state(f"!s.cache.loading && {condition}")
        self.wait_state("s.grid.cells.some(function (c) { return c.image; })")
        self.wait_idle()
        self.wait_drawn()

    # -- the image grid ----------------------------------------------------------------

    def set_grid_size(self, side: int) -> None:
        self.choose("grid-size", str(side))
        self.wait_state(f"s.grid.cells.length === {side * side}")
        self.wait_idle()
        self.wait_drawn()

    def resample_grid(self) -> None:
        self.click("#btn-montage-resample-cache")
        self.wait_idle()
        self.wait_drawn()

    def invert_contrast(self) -> None:
        self.click("#image-grid-invert-wrap")

    def grid_images(self) -> dict:
        """The image each grid cell shows, by plot row: ``{row: data URL}``."""
        cells = self.page.evaluate(_GRID_IMAGES_JS)
        return {row: src for row, src in cells if row is not None and src}

    def choose_tilt(self, on: bool = True) -> None:
        """The switch that lets each cell step through the tilts of its particle."""
        if self.state()["grid"]["choose_tilt"] != on:
            self.click("#image-grid-tilt-switch")
        self.wait_state(
            "s.grid.cells.every(function (c) {"
            f" return c.row === null || (c.tilt !== null) === {json.dumps(on)}; }})"
        )
        self.settle(150)  # each cell asks how many tilts its particle has

    def press_tilt_arrow(self, cell: int, step: int) -> None:
        """Press a cell's arrow (``+1``: next higher dose, ``-1``: back); no waiting."""
        arrows = self.page.locator("#montage-grid .cryo-montage-cell").nth(cell)
        arrows.locator(".cryo-montage-tilt-btn").nth(1 if step > 0 else 0).click()

    def step_tilt(self, cell: int, step: int) -> None:
        """Step a cell to the next higher dose (``+1``) or back (``-1``)."""
        before = self.state()["grid"]["cells"][cell]["tilt"]
        self.press_tilt_arrow(cell, step)
        self.wait_state(f"s.grid.cells[{cell}].tilt !== {json.dumps(before)}")
        self.settle(150)  # the image of a tilt not shown before is fetched

    # -- the volume panel --------------------------------------------------------------

    def open_volumes_panel(self) -> None:
        """Unfold "Display reconstructed volumes" (offered to a run that can decode)."""
        if not self.state()["volumes"]["open"]:
            self.click("#volumes-panel-toggle")

        self.wait_state("s.volumes.open")

    def generate_volumes(self) -> dict:
        """Press "Generate volumes": the particles of the image grid are decoded and
        drawn. Waits until each cell shows its particle's volume, or the panel says why
        not, and returns the request's reply as ``replies`` gives it.
        """
        with self.page.expect_response(_asks_for_volumes, timeout=self.timeout_ms):
            self.click("#btn-volume-generate")
        self._wait_volumes("png")

        return self.replies(_VOLUME_MEDIA)[-1]

    def animate_volumes(self, *, timeout_ms: int | None = None) -> list:
        """Press "Animate volumes": each cell's volume turns, one request a cell. Waits
        until every cell shows its animation, or the panel says why not, and returns
        those requests' replies.
        """
        before = len(self.replies(_VOLUME_MEDIA))
        self.click("#btn-volume-animate")
        self._wait_volumes("gif", timeout_ms=timeout_ms)

        return self.replies(_VOLUME_MEDIA)[before:]

    def _wait_volumes(self, kind: str, *, timeout_ms: int | None = None) -> None:
        """Until the panel is done: every cell shows a ``kind`` image (png, gif), or the
        status line says what went wrong. It may name volumes that show nothing at the
        contour level, the images all there. While the animations come it counts them
        ("GIF 2 / 4…"), and the page makes "Generate volumes" usable again before they
        are all there.
        """
        done = (
            "!s.volumes.working && ("
            f"s.grid.cells.every(function (c) {{ return c.kind === '{kind}'; }})"
            " || (s.volumes.status !== ''"
            " && !/^GIF \\d+ \\/ \\d+/.test(s.volumes.status)"
            " && !/nothing at this contour level/.test(s.volumes.status)))"
        )
        self.page.wait_for_function(
            f"() => {{ var s = ({self.STATE_JS})(); return {done}; }}",
            timeout=timeout_ms or self.timeout_ms,
        )

    # -- how often the scatter is drawn ------------------------------------------------

    def count_draws(self) -> None:
        """Record every Plotly call that redraws the scatter.

        Call it before ``open``, on a tab of the test's own: it stays in force for every
        page the tab loads afterwards.
        """
        self.page.add_init_script(_COUNT_DRAWS_JS)

    def draws(self, quiet_ms: int = 1000) -> list:
        """The Plotly calls on the scatter since the last time this was asked.

        Waits until none has been made for ``quiet_ms``: after a draw the page has a
        fallback timer of 0.8 s and a few frames in which it may draw again.
        """
        self.page.wait_for_function(
            _DRAWS_AT_REST_JS, arg=quiet_ms, timeout=self.timeout_ms
        )
        return self.page.evaluate(_TAKE_DRAWS_JS)
