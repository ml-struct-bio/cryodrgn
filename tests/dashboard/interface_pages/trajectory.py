"""The trajectory creator (``/trajectory``) as a user has it in front of them.

``state()`` is what the page shows: the tab, the path drawn on the plot, the list of
latent vectors, the volume slider and its positions, the buttons with their labels, the
messages. The methods are a user's actions, each returning once the page has come to rest.

With the stand-in decoder and renderer (``tests/dashboard/stand_ins.py``) every image names
the volume it stands for, so ``shown_volumes()`` tells which volume the page shows at each
position of the slider, and ``gallery()`` which one each cell of the pop-out shows.
"""

from __future__ import annotations

import json
from contextlib import contextmanager

import numpy as np

from tests.dashboard.browser_support import PageStuck
from tests.dashboard.conftest import skip_where_the_3d_viewer_draws_in_software
from tests.dashboard.interface_pages import DashboardPage
from tests.dashboard.stand_ins import read_identity

#: The tabs by the names used in the tests, and the values of the page's radio buttons.
TABS = {"waypoint": "manual", "direct": "direct"}
_LEGEND = "#traj-scatter-color-legend"


def _quoted(text: str) -> str:
    """``text`` as a string of a Playwright selector."""
    return json.dumps(text, ensure_ascii=False)


_STATE_JS = r"""() => {
  var $ = function (id) { return document.getElementById(id); };
  var text = function (el) {
    return el ? (el.textContent || '').replace(/\s+/g, ' ').trim() : '';
  };
  var shown = function (el) {
    return !!(el && !el.hidden && el.getClientRects().length
      && getComputedStyle(el).visibility !== 'hidden');
  };
  var checked = function (name) {
    var el = document.querySelector('input[name="' + name + '"]:checked');
    return el ? el.value : null;
  };
  var usable = function (el) { return !!(el && !el.disabled && shown(el)); };
  var all = function (selector, root) {
    return Array.from((root || document).querySelectorAll(selector));
  };
  var tickIs = function (el, kind) {
    return el.classList.contains('cryo-vslice-volume-slider-tick--' + kind);
  };

  var gd = $('scatter');
  var traces = (gd && gd.data) || [];
  var path = traces.slice(1).find(function (t) {
    return t && t.mode && t.mode.indexOf('lines') >= 0 && t.x;
  }) || {};
  var meta = (gd && gd.layout && gd.layout.meta) || {};

  var listLines = ($('traj-z-nums').textContent || '').split('\n');
  var listIds = listLines.slice(1).map(function (line) {
    var m = line.match(/^\s*\d+\s+(\S+)\s+\(/);
    return m ? m[1] : '';
  }).filter(Boolean);
  var listXy = listLines.slice(1).filter(function (line) {
    return /^\s*\d+\s+\S+\s+\(/.test(line);
  }).map(function (line) {
    var m = line.match(/\(([^,]*),\s*([^)]*)\)\s*$/);
    var xy = m ? [Number(m[1]), Number(m[2])] : [NaN, NaN];
    return isFinite(xy[0]) && isFinite(xy[1]) ? xy : null;
  });
  var listZ = ($('traj-z-pre').textContent || '').trim().split('\n').slice(1)
    .filter(Boolean).map(function (line) { return line.trim().split(/\s+/).map(Number); });

  var ticks = all('.cryo-vslice-volume-slider-tick');
  var slider = $('traj-vol-volume-slider');
  var preview = $('vslice-chimerax-preview');
  var showing = '';
  if (preview && shown(preview) && /^data:image/.test(preview.src || '')) showing = 'image';
  else if (shown($('vslice-vtk-container'))) showing = '3d';
  else if (shown($('vslice-canvas'))) showing = 'slices';

  var decode = $('btn-generate-volumes');
  var busy = [];
  if ($('scatter-rendering-overlay').classList.contains('cryo-plot-rendering-overlay--show')) {
    busy.push('plot');
  }
  if (shown($('traj-controls-busy-overlay'))) busy.push('path');
  // The markers are drawn a frame after the plot: read them once they are.
  if ($('traj-glyph-overlay').dataset.owed) busy.push('markers');
  var order = document.querySelector('input[name="traj-anchor-path-order"]:checked');
  if (order && order.disabled) busy.push('visit order');
  if (/^(Decoding|Rendering)/.test(text(decode))) busy.push('volumes');
  // Work the page has scheduled and not done yet (cryo_page_pending.js).
  var pending = window.CryoPagePending;
  if (pending && pending.count()) busy.push('pending: ' + pending.reasons().join(', '));
  var viewerOverlay = $('vslice-rendering-overlay');

  var dialogs = [];
  [['anchors', 'traj-anchor-manual-modal'], ['files', 'traj-file-browser-panel'],
   ['gif', 'traj-gif-record-modal'], ['gallery', 'traj-vol-popout-modal']
  ].forEach(function (d) { if (shown($(d[1]))) dialogs.push(d[0]); });

  var legend = $('traj-scatter-color-legend');
  var save = $('btn-save-volumes');
  var error = $('traj-error-status');
  var note = $('traj-default-fallback-note');

  var sets = all('#traj-vol-picker-compact-btns .cryo-traj-vol-group-btn');
  var isOn = function (b) { return b.classList.contains('cryo-vslice-vol-btn--active'); };

  return {
    tab: checked('traj-mode') === 'manual' ? 'waypoint' : checked('traj-mode'),
    viewer: checked('traj-vol-backend'),
    panel: $('traj-vol-aside-shell').getAttribute('data-vol-backend'),
    viewers: all('input[name="traj-vol-backend"]').filter(function (el) {
      return !el.disabled;
    }).map(function (el) { return el.value; }).sort(),
    axes: [$('sx').value, $('sy').value],
    colour: $('sc').value,
    plot_colour: (meta.cdrgn_color_legend || {}).title || null,
    points_menu: $('n-points').value,
    interpolation: shown($('traj-scatter-interp-fieldset'))
      ? checked('traj-scatter-interp') : null,
    visit_order: checked('traj-anchor-path-order'),
    add_pressed: [['line', 'btn-traj-manual-volume'], ['graph', 'btn-traj-manual-graph']]
      .filter(function (b) {
        return shown($(b[1])) && $(b[1]).getAttribute('aria-pressed') === 'true';
      }).map(function (b) { return b[0]; }),

    path_points: path.x ? path.x.length : 0,
    path_xy: path.x ? Array.from(path.x).map(function (x, k) {
      return [Number(x), Number(path.y[k])];
    }) : [],
    markers: all('#traj-glyph-overlay .cryo-traj-glyph-marker').map(text),
    highlighted: all('#traj-glyph-overlay .cryo-traj-glyph-marker--focus').map(text),
    list_shown: shown($('traj-z-panel')),
    list_heading: listLines[0].replace(/\s+/g, ' ').trim(),
    list_ids: listIds,
    list_z: listZ,
    list_xy: listXy,

    slider_shown: shown(slider),
    positions: ticks.map(function (t) {
      return text(t.querySelector('.cryo-vslice-volume-slider-tick-label'));
    }),
    ready: ticks.map(function (t) { return !(tickIs(t, 'inactive') || t.disabled); }),
    ticks: ticks.length,
    slider_stops: slider ? Number(slider.max) + 1 : 0,
    active_tick: ticks.findIndex(function (t) { return tickIs(t, 'active'); }),
    pending_ticks: ticks.filter(function (t) { return tickIs(t, 'pending'); }).length,
    showing: showing,
    viewer_message: shown(viewerOverlay)
      ? text(viewerOverlay.querySelector('.cryo-plot-rendering-overlay__label')) : '',
    level_slider: shown($('vslice-iso-level')) ? Number($('vslice-iso-level').value) : null,

    decode: text(decode),
    save_volumes: text(save),
    save_volumes_hint: save ? save.title : '',
    enabled: {
      decode: usable(decode),
      save_volumes: usable(save),
      points: usable($('n-points')),
      remove_indices: usable($('btn-anchor-remove')),
      random: usable($('btn-anchor-random')),
      import: usable($('btn-anchor-import-pkl')),
      reverse: usable($('btn-reverse-traj')),
      visit_order: usable(order),
      snap: usable(document.querySelector('input[name="traj-scatter-interp"]:checked')),
      gif: usable($('btn-record-traj-gif')),
      gallery: usable($('btn-traj-vol-dock-below')),
      rotate: usable(document.querySelector('[data-traj-chimerax-view-axis="x"]')),
      slider: usable(slider),
      neighbours: usable($('max-neighbors'))
    },

    particle_sets: sets.map(function (b) {
      var mark = isOn(b) ? ' (all)'
        : (b.classList.contains('cryo-vslice-vol-btn--partial') ? ' (some)' : '');
      return text(b) + mark;
    }),
    locked_sets: sets.filter(function (b) {
      return b.disabled && !b.classList.contains('cryo-vslice-vol-btn--placeholder');
    }).map(text),
    picker: shown($('traj-vol-picker-detail'))
      ? all('#vslice-volume-picker-rows .cryo-vslice-vol-btn').map(function (b) {
        return { label: text(b), on: isOn(b), enabled: !b.disabled,
                 row: b.dataset.plotRow ? Number(b.dataset.plotRow) : null };
      }) : [],
    discrete_legend_shown: shown($('traj-color-discrete-wrap')),
    legend: shown(legend) ? {
      title: text(legend.querySelector('.cryo-traj-scatter-color-legend__title')),
      labels: all('.cryo-traj-scatter-color-legend__label', legend).map(text),
      range: all('.cryo-traj-scatter-color-legend__scale-val', legend).map(text)
    } : null,

    busy: busy,
    dialogs: dialogs,
    error_line: shown(error) ? text(error) : '',
    note: shown(note) ? text(note) : '',
    plot_note: shown($('scatter-plot-status')) ? text($('scatter-plot-status')) : ''
  };
}"""

_PATH_JS = """() => {
  var gd = document.getElementById('scatter');
  var path = ((gd && gd.data) || []).slice(1).find(function (t) {
    return t && t.mode && t.mode.indexOf('lines') >= 0 && t.x;
  });
  return path ? [Array.from(path.x), Array.from(path.y)] : [[], []];
}"""

# Whether the path drawn goes through ``points`` ([x, y] each), in order, each to
# ``within``.
_PATH_THROUGH_JS = """([points, within]) => {
  var gd = document.getElementById('scatter');
  var path = ((gd && gd.data) || []).slice(1).find(function (t) {
    return t && t.mode && t.mode.indexOf('lines') >= 0 && t.x;
  });
  var x = path ? Array.from(path.x) : [], y = path ? Array.from(path.y) : [];
  return x.length === points.length && points.every(function (p, i) {
    return Math.abs(x[i] - p[0]) <= within && Math.abs(y[i] - p[1]) <= within;
  });
}
"""

# The image at the slider's position ``j``, read once the page has painted it: the same
# source in two successive animation frames.
_SHOWN_IMAGE_JS = """(j) => new Promise(function (resolve) {
  var frames = 0, last = null;
  function look() {
    var tick = document.querySelectorAll('.cryo-vslice-volume-slider-tick')[j];
    var img = document.getElementById('vslice-chimerax-preview');
    var at = !!(tick && tick.classList.contains('cryo-vslice-volume-slider-tick--active'));
    var src = at && img && !img.hidden && !img.dataset.cropOwed
      && /^data:image/.test(img.src || '') ? img.src : null;
    if (src && src === last) return resolve(src);
    last = src;
    if (++frames > 240) return resolve(null);
    requestAnimationFrame(look);
  }
  look();
})"""

_DOUBLE_CLICK_JS = """([named, onThePathToo, listed]) => {
  var gd = document.getElementById('scatter');
  var P = window.CryoPlotlyArrays;
  var trace = gd.data[0];
  var taken = {};
  document.querySelectorAll('[data-plot-row]').forEach(function (el) {
    taken[el.getAttribute('data-plot-row')] = true;
  });
  (listed || []).forEach(function (row) { taken[String(row)] = true; });
  for (var i = 0; i < P.length(trace.x); i++) {
    var custom = Array.prototype.slice.call(P.rowAt(trace.customdata, i));
    var row = Number(custom[1]);
    if (!isFinite(row) || (taken[String(row)] && !onThePathToo)) continue;
    if (named != null && row !== named) continue;
    var point = { curveNumber: 0, pointIndex: i, customdata: custom,
                  x: P.valueAt(trace.x, i), y: P.valueAt(trace.y, i) };
    gd.emit('plotly_click', { points: [point] });
    gd.emit('plotly_click', { points: [point] });
    return row;
  }
  return null;
}"""

# The ranges of the plot's axes: what part of the plot is in view.
_PLOT_VIEW_JS = """() => {
  var layout = document.getElementById('scatter')._fullLayout;
  return [layout.xaxis.range.slice(), layout.yaxis.range.slice()];
}"""

# Both axes narrowed to the middle half of their ranges, as a box drawn with the pointer
# ends: Plotly sets the ranges of the axes.
_ZOOM_IN_JS = """() => {
  var gd = document.getElementById('scatter');
  var xr = gd._fullLayout.xaxis.range, yr = gd._fullLayout.yaxis.range;
  var wx = xr[1] - xr[0], wy = yr[1] - yr[0];
  return Plotly.relayout(gd, {
    'xaxis.range': [xr[0] + wx / 4, xr[1] - wx / 4],
    'yaxis.range': [yr[0] + wy / 4, yr[1] - wy / 4]
  }).then(function () { return true; });
}"""

# A particle off the path that lies in view, and where on the screen a pointer reaches
# it alone: the plot is uncovered there, and no other point is drawn within 10 pixels.
# Without WebGL Plotly lays a "WebGL is not supported" box over the plot, which opens a
# web page when clicked: it is taken away first, as a browser with WebGL never shows it.
_POINTER_TARGET_JS = """() => {
  var gd = document.getElementById('scatter');
  gd.querySelectorAll('.no-webgl').forEach(function (box) { box.remove(); });
  var gl = gd.querySelector('.gl-container');
  if (gl) gl.onclick = null;
  var P = window.CryoPlotlyArrays;
  var xr = gd._fullLayout.xaxis.range, yr = gd._fullLayout.yaxis.range;
  var plot = gd.querySelector('.nsewdrag').getBoundingClientRect();
  var onScreen = function (x, y) {
    return [plot.left + plot.width * (x - xr[0]) / (xr[1] - xr[0]),
            plot.top + plot.height * (yr[1] - y) / (yr[1] - yr[0])];
  };
  var drawn = [];
  gd.data.forEach(function (trace) {
    for (var i = 0; trace && i < P.length(trace.x); i++) {
      var x = P.valueAt(trace.x, i), y = P.valueAt(trace.y, i);
      if (x != null && y != null) drawn.push(onScreen(Number(x), Number(y)));
    }
  });
  var taken = {};
  document.querySelectorAll('[data-plot-row]').forEach(function (el) {
    taken[el.getAttribute('data-plot-row')] = true;
  });
  var particles = gd.data[0];
  for (var i = 0; i < P.length(particles.x); i++) {
    var row = Number(Array.prototype.slice.call(P.rowAt(particles.customdata, i))[1]);
    if (!isFinite(row) || taken[String(row)]) continue;
    var at = onScreen(Number(P.valueAt(particles.x, i)),
                      Number(P.valueAt(particles.y, i)));
    if (at[0] < plot.left + 10 || at[0] > plot.right - 10
        || at[1] < plot.top + 10 || at[1] > plot.bottom - 10) continue;
    var under = document.elementFromPoint(at[0], at[1]);
    if (!under || !under.classList.contains('nsewdrag')) continue;
    var near = drawn.filter(function (p) {
      return Math.hypot(p[0] - at[0], p[1] - at[1]) < 10;
    });
    if (near.length === 1) return { row: row, x: at[0], y: at[1] };
  }
  return null;
}"""

# Press the pointer on point ``j`` of the path drawn on the plot, move it by ``dx``,
# ``dy`` pixels (or to the place ``to`` of the plot, in the units of its axes) and let
# go, as the mouse events the page listens to: on the plot for the press, on the window
# for the moves and the release.
_DRAG_PATH_POINT_JS = """([j, dx, dy, to]) => {
  var gd = document.getElementById('scatter');
  var path = ((gd && gd.data) || []).slice(1).find(function (t) {
    return t && t.mode && t.mode.indexOf('lines') >= 0 && t.x;
  });
  var box = gd.querySelector('.nsewdrag').getBoundingClientRect();
  var xr = gd._fullLayout.xaxis.range, yr = gd._fullLayout.yaxis.range;
  var pixel = function (x, y) {
    return [box.left + box.width * (x - xr[0]) / (xr[1] - xr[0]),
            box.top + box.height * (yr[1] - y) / (yr[1] - yr[0])];
  };
  var from = pixel(Number(Array.from(path.x)[j]), Number(Array.from(path.y)[j]));
  if (to) {
    var end = pixel(Number(to[0]), Number(to[1]));
    dx = end[0] - from[0];
    dy = end[1] - from[1];
  }
  var send = function (target, type, k) {
    target.dispatchEvent(new MouseEvent(type, {
      bubbles: true, cancelable: true, button: 0, buttons: type === 'mouseup' ? 0 : 1,
      clientX: from[0] + dx * k / 5, clientY: from[1] + dy * k / 5
    }));
  };
  send(gd, 'mousedown', 0);
  for (var k = 1; k <= 5; k++) send(window, 'mousemove', k);
  send(window, 'mouseup', 5);
}"""

# The gallery's images are object URLs: read each back as a data URL.
_GALLERY_JS = """() => Promise.all(Array.from(
  document.querySelectorAll('#traj-vol-column .cryo-traj-vol-cell')
).map(function (cell) {
  var img = cell.querySelector('img.cryo-traj-vol-main');
  var label = (cell.querySelector('.cryo-traj-vol-label') || {}).textContent || '';
  if (!img || !img.getAttribute('src')) return { label: label.trim(), src: '' };
  return fetch(img.src).then(function (r) { return r.blob(); }).then(function (blob) {
    return new Promise(function (resolve) {
      var reader = new FileReader();
      reader.onload = function () { resolve({ label: label.trim(), src: reader.result }); };
      reader.readAsDataURL(blob);
    });
  });
}))"""

# The slice viewer's montage after the next paint: one card per volume, drawn on one canvas
# with gaps between the cards. Each card is read in the middle of its picture, where a slice
# is dark with a bright blob and an empty card evenly light.
_SLICE_CARDS_JS = """() => new Promise(function (resolve) {
  requestAnimationFrame(function () { requestAnimationFrame(function () {
    var canvas = document.getElementById('vslice-canvas');
    if (!canvas || canvas.hidden || !canvas.width) return resolve([]);
    var w = canvas.width, h = canvas.height;
    var px = canvas.getContext('2d').getImageData(0, 0, w, h).data;
    var runs = function (n, filled) {
      var out = [], start = -1;
      for (var i = 0; i <= n; i++) {
        var on = i < n && filled(i);
        if (on && start < 0) start = i;
        if (!on && start >= 0) { out.push([start, i]); start = -1; }
      }
      return out;
    };
    var cols = runs(w, function (x) {
      for (var y = 0; y < h; y++) if (px[4 * (y * w + x) + 3]) return true;
      return false;
    });
    var rows = runs(h, function (y) {
      for (var x = 0; x < w; x++) if (px[4 * (y * w + x) + 3]) return true;
      return false;
    });
    var box = canvas.getBoundingClientRect();
    var scale = box.width / w;
    var cards = [];
    rows.forEach(function (r) {
      cols.forEach(function (c) {
        var side = c[1] - c[0], n = 0, sum = 0, hash = 0;
        for (var y = Math.round(r[1] - 0.8 * side); y < r[1] - 0.2 * side; y++) {
          for (var x = Math.round(c[0] + 0.2 * side); x < c[1] - 0.2 * side; x++) {
            var grey = px[4 * (y * w + x)];
            n++;
            sum += grey;
            hash = (hash * 31 + grey) | 0;
          }
        }
        var drawn = n > 0 && sum / n < 200;
        cards.push({
          slice: drawn ? hash : null,
          brightness: drawn ? sum / n : null,
          x: box.x + scale * (c[0] + c[1]) / 2,
          y: box.y + scale * (r[1] - 0.5 * side)
        });
      });
    });
    resolve(cards);
  }); });
})"""


class TrajectoryPage(DashboardPage):
    """The trajectory creator in a browser. ``zdim`` is needed to read stand-in images."""

    path = "/trajectory"
    plot_id = "scatter"
    STATE_JS = _STATE_JS

    def __init__(self, page, base_url: str, *, zdim: int = 0, **kwargs) -> None:
        super().__init__(page, base_url, **kwargs)
        self.zdim = zdim
        self._waits = True

    # -- getting there ---------------------------------------------------------------

    def open_from_landing(self):
        """Arrive as a user does: the landing page, then its "Trajectory creator" card."""
        self.page.goto(
            self.base_url + "/", wait_until="domcontentloaded", timeout=self.timeout_ms
        )
        self.page.click('a.landing-card-link[href="/trajectory"]')
        self.wait_ready()
        return self

    def open_until(self, condition: str):
        """Go to the page and wait for ``condition`` (as in ``wait_state``) instead of for
        a page that can be used: for journeys in which it does not get that far. Inside
        ``overlapping()`` it does not wait for the requests to rest either: for journeys
        that hold one the page makes as it opens.
        """
        self.page.goto(
            self.base_url + self.path,
            wait_until="domcontentloaded",
            timeout=self.timeout_ms,
        )
        self.wait_for_plot()
        self.wait_state(condition)
        self._rest()
        return self

    def wait_ready(self) -> None:
        """The plot is drawn, the default path is on it and nothing is still loading."""
        self.wait_for_plot()
        self.wait_state("s.path_points >= 2 && s.ticks >= 2 && s.particle_sets.length")
        self.settle()

    def settle(self, quiet_ms: int = 200) -> None:
        """Requests at rest, and no path, visit order, decode or render in progress.

        The message the viewer shows while it works (``viewer_message``) is not waited
        for: a test that expects it gone says so.
        """
        idle = "!s.busy.length && !s.pending_ticks"
        for _ in range(50):
            self.requests.wait_until_quiet(quiet_ms, timeout_ms=self.timeout_ms)
            quiet_since = self.requests.last_change
            # On a busy machine the quiet can end while the page still handles a reply
            # that then asks for more (Exact asks for the list of latent vectors); the
            # idle check runs after it: at rest only if nothing started meanwhile.
            if self._holds(idle) and self.requests.last_change == quiet_since:
                return

            self.wait_state(idle)
        raise PageStuck("the page went on starting work and did not come to rest")

    @contextmanager
    def slowed_down(self, rate: float):
        """Inside, the page runs ``rate`` times slower (Chromium's CPU throttling), as on
        a busy or slow computer: the page handles each reply late.
        """
        devtools = self.page.context.new_cdp_session(self.page)
        devtools.send("Emulation.setCPUThrottlingRate", {"rate": rate})
        try:
            yield self
        finally:
            devtools.send("Emulation.setCPUThrottlingRate", {"rate": 1})
            devtools.detach()

    @contextmanager
    def overlapping(self):
        """Inside, actions return at once instead of waiting for the page to come to rest:
        for tests in which a second action meets the first one's requests."""
        self._waits = False
        try:
            yield self
        finally:
            self._waits = True

    def _rest(self, quiet_ms: int = 200) -> None:
        if self._waits:
            self.settle(quiet_ms)

    def wait_state(self, condition: str) -> None:
        """Wait until ``condition``, a JavaScript expression over the state ``s``, holds."""
        try:
            self.wait_until(
                f"() => {{ var s = ({self.STATE_JS})(); return {condition}; }}"
            )
        except Exception as err:
            if type(err).__name__ != "TimeoutError":
                raise
            state = self.state()
            for long in ("list_z", "list_xy", "path_xy"):
                del state[long]
            raise PageStuck(
                f"after {self.timeout_ms / 1000:.0f} s the page had not reached "
                f"`{condition}`; it shows {json.dumps(state)}"
            ) from None

    def _holds(self, condition: str) -> bool:
        return bool(
            self.page.evaluate(
                f"() => {{ var s = ({self.STATE_JS})(); return !!({condition}); }}"
            )
        )

    def comes_to(self, condition: str, *, patience_ms: int = 1000) -> bool:
        """Whether the page shows ``condition`` (as in ``wait_state``) now or within
        ``patience_ms``. For what a page may need a moment to show after its requests
        have come to rest; a known defect is then not mistaken for that moment."""
        try:
            self.page.wait_for_function(
                f"() => {{ var s = ({self.STATE_JS})(); return {condition}; }}",
                timeout=patience_ms,
            )
        except Exception as err:
            if type(err).__name__ != "TimeoutError":
                raise
            return False
        return True

    # -- what the user sees -----------------------------------------------------------

    def state(self, *keys: str) -> dict:
        """What the page shows; with ``keys``, only those entries."""
        state = self.page.evaluate(self.STATE_JS)
        return {key: state[key] for key in keys} if keys else state

    def path_xy(self) -> np.ndarray:
        """The points of the path drawn on the plot, in order."""
        x, y = self.page.evaluate(_PATH_JS)
        return np.column_stack([x, y]).astype(np.float64).reshape(-1, 2)

    def wait_for_path(self, points, *, within: float = 1e-3) -> None:
        """Wait until the path drawn on the plot goes through ``points``, in order: for
        a path the page draws once a reply it waits for has come.
        """
        points = np.asarray(points, dtype=np.float64).tolist()
        try:
            self.wait_until(_PATH_THROUGH_JS, [points, within])
        except Exception as err:
            if type(err).__name__ != "TimeoutError":
                raise

            raise PageStuck(
                f"after {self.timeout_ms / 1000:.0f} s the path drawn went through "
                f"{self.path_xy().tolist()}, not through {points}"
            ) from None

    def plot_view(self) -> list:
        """The part of the plot in view: ``[[x from, x to], [y from, y to]]``."""
        return self.page.evaluate(_PLOT_VIEW_JS)

    def shown_volumes(self, read=None) -> list:
        """Step through the slider with the arrow keys and read the image at each
        position: ``{"row", "z"}`` or ``{"catalog"}`` (see ``read_identity``), or
        ``{"missing": True}`` where the page shows no image of that position. ``read``
        reads the images another way: ``stand_ins.read_render`` reads ChimeraX's (the
        fake ChimeraX's).
        """
        read = read or (lambda src: read_identity(src, self.zdim))
        state = self.state("ticks", "enabled")
        if not state["enabled"]["slider"]:
            raise PageStuck("the volume slider cannot be used now")
        n = state["ticks"]
        self.page.focus("#traj-vol-volume-slider")
        self.page.keyboard.press("Home")
        shown = []
        for j in range(n):
            if j:
                self.page.keyboard.press("ArrowRight")
            src = self.page.evaluate(_SHOWN_IMAGE_JS, j)
            shown.append(read(src) if src else {"missing": True})

        # Each step moves the highlight in the plot, which is painted a moment later.
        self._rest()
        return shown

    def shown_volume(self) -> dict:
        """The image in the viewer, as ``shown_volumes`` names it."""
        src = self.page.evaluate(
            "() => (document.getElementById('vslice-chimerax-preview') || {}).src || ''"
        )
        return read_identity(src, self.zdim) if src.startswith("data:image") else {}

    def clicked_volumes(self) -> list:
        """Click each position of the slider in turn and read the image shown there, as
        ``shown_volumes`` names it; ``{"not_ready": True}`` where the position cannot be
        clicked. The arrow keys cannot step onto a position that is not ready (moving
        right they stay before it), so after one of those ``shown_volumes`` reads no
        image where the page shows one: this reads them all.
        """
        ticks = self.page.locator(".cryo-vslice-volume-slider-tick")
        shown = []
        for j in range(ticks.count()):
            if ticks.nth(j).is_disabled():
                shown.append({"not_ready": True})
                continue

            ticks.nth(j).click(timeout=self.timeout_ms)
            src = self.page.evaluate(_SHOWN_IMAGE_JS, j)
            shown.append(read_identity(src, self.zdim) if src else {"missing": True})

        return shown

    def gallery(self) -> list:
        """The cells of the pop-out gallery: their labels and the volumes they show."""
        return [
            {
                "label": cell["label"],
                **(
                    read_identity(cell["src"], self.zdim)
                    if cell["src"].startswith("data:image")
                    else {"missing": True}
                ),
            }
            for cell in self.page.evaluate(_GALLERY_JS)
        ]

    def slice_cards(self) -> list:
        """The slice viewer's cards in reading order: a fingerprint of the slice drawn in
        each, ``None`` for a card that is still empty."""
        return [card["slice"] for card in self.page.evaluate(_SLICE_CARDS_JS)]

    def viewer_picture(self, *, after=None) -> np.ndarray:
        """The 3-D viewer as the user sees it: a screenshot of it, as grey levels, taken
        when it has stopped changing. With ``after``, an earlier picture, the viewer must
        first show something else (a volume takes a moment to be drawn)."""
        import io

        from PIL import Image

        last = None
        for _ in range(100):
            png = self.page.locator("#vslice-vtk-container").screenshot()
            now = np.asarray(Image.open(io.BytesIO(png)).convert("L"), dtype=np.float32)
            is_new = after is None or not np.array_equal(now, after)
            if is_new and last is not None and np.array_equal(now, last):
                return now
            last = now
            self.page.evaluate(
                "() => new Promise(function (done) { requestAnimationFrame(done); })"
            )
        raise PageStuck("the 3-D viewer did not come to show a new, steady picture")

    def slice_brightness(self) -> list:
        """The mean grey level of the slice in each card (``None`` for an empty card).
        Unlike the fingerprint, it does not depend on where in the montage a card is."""
        return [card["brightness"] for card in self.page.evaluate(_SLICE_CARDS_JS)]

    def viewer_controls(self) -> list:
        """The visible text of the controls around the viewer (not the volume slider)."""
        return self.control_text(
            "#vslice-display-row button, #vslice-display-row label,"
            " #vslice-controls-dock button, #vslice-controls-dock label"
        )

    def options(self, select_id: str) -> list:
        return self.page.eval_on_selector(
            f"#{select_id}", "el => Array.from(el.options).map(o => o.value)"
        )

    def control_text(self, selector: str) -> list:
        """The visible text of every control matching ``selector``, in page order."""
        return self.page.eval_on_selector_all(
            selector,
            """els => els.filter(function (el) {
              return !el.hidden && el.getClientRects().length;
            }).map(function (el) {
              return (el.innerText || el.textContent || '').replace(/\\s+/g, ' ').trim();
            })""",
        )

    # -- what the user does: the path -------------------------------------------------

    def press(self, selector: str) -> None:
        """Click a control with the pointer (covered or disabled controls fail the test),
        then wait for the page to come to rest."""
        self.page.click(selector, timeout=self.timeout_ms)
        self._rest()

    def choose_tab(self, tab: str) -> None:
        """``"waypoint"`` or ``"direct"``. The tabs are radio buttons drawn by their labels."""
        self.press(f'label[for="traj-mode-{TABS[tab]}"]')

    def choose_colour(self, column: str) -> None:
        """The plot is drawn again; the ChimeraX viewer then renders its images again,
        after a moment of its own (hence the longer rest)."""
        self.choose("sc", column)
        self._rest(400)

    def choose_axes(self, x: str, y: str) -> None:
        self.choose("sx", x)
        self._rest(400)
        self.choose("sy", y)
        self._rest(400)

    def rename_legend(self, title: str) -> None:
        """Double-click the title of the legend on the plot and type another."""
        self.page.dblclick(f"{_LEGEND} .cryo-traj-scatter-color-legend__title")
        self.page.keyboard.type(title)
        self.page.keyboard.press("Enter")

    def resize_legend(self, steps: int) -> None:
        """Press the legend's "+" (``steps`` > 0) or "−" button that many times."""
        name = "Increase" if steps > 0 else "Decrease"
        for _ in range(abs(steps)):
            self.page.click(f'{_LEGEND} [aria-label="{name} legend size"]')

    def drag_legend(self, dx: int, dy: int) -> None:
        box = self.legend_box()
        self.page.mouse.move(box["x"] + 5, box["y"] + 5)
        self.page.mouse.down()
        self.page.mouse.move(box["x"] + 5 + dx, box["y"] + 5 + dy, steps=6)
        self.page.mouse.up()

    def legend_box(self) -> dict:
        """Where the legend is on the page, and how large (after the next paint)."""
        return self.page.evaluate(
            """(selector) => new Promise(function (resolve) {
              requestAnimationFrame(function () { requestAnimationFrame(function () {
                var r = document.querySelector(selector).getBoundingClientRect();
                resolve({ x: r.x, y: r.y, width: r.width, height: r.height });
              }); });
            })""",
            _LEGEND,
        )

    def type_anchors(self, rows) -> None:
        """ "Enter anchors manually": the particle indices ``rows``, in this order."""
        self.page.click("#btn-anchor-manual-open")
        self.page.fill("#anchor-indices-manual", ", ".join(str(r) for r in rows))
        self.press("#btn-anchor-manual-load")

    def add_random_indices(self) -> None:
        self.press("#btn-anchor-random")

    def choose_visit_order(self, order: str) -> None:
        """``"preserve"`` (Original order), ``"heuristic"`` (Inexact) or ``"exact"``."""
        self.press(f'label[for="traj-anchor-path-{order}"]')

    def choose_points(self, count) -> None:
        """The "Points" menu, shown while the direct tab's path is its line. The line
        takes the count at once, and this returns once it has.
        """
        self.choose("n-points", str(count))

        if not self._waits:
            return

        self.wait_state(f"s.points_menu === '{count}' && s.path_points === {count}")
        self.settle()

    def choose_interpolation(self, kind: str) -> None:
        """Direct tab: ``"nearest"`` (snap to particles) or ``"direct"``."""
        self.press(f'label[for="traj-scatter-interp-{kind}"]')

    def add_points(self, how: str, count: int = 1) -> None:
        """Waypoint tab: "Add points along direct line" (``"line"``) or "Add points using
        graph traversal" (``"graph"``), ``count`` between each two waypoints."""
        menu, button = {
            "line": ("manual-snap-n-points", "#btn-traj-manual-volume"),
            "graph": ("manual-graph-n-points", "#btn-traj-manual-graph"),
        }[how]
        self.choose(menu, str(count))
        self.press(button)

    def drag_path_point(self, index: int, dx: int = 0, dy: int = 0, *, to=None) -> None:
        """Direct tab, a path without typed anchors: drag point ``index`` of the path on
        the plot by ``dx``, ``dy`` pixels, or to the place ``to`` of the plot (x, y, as
        its axes count). The page asks for the moved path's latent vectors a moment
        after the drag; this returns once they have come.

        Without WebGL (the tests' software renderer loses it) Plotly covers the plot
        with a "WebGL is not supported" box that opens a web page when clicked, and a
        press and release of the pointer there is a click: the drag is handed to the
        page as the mouse events it listens to.
        """
        drag = [index, dx, dy, None if to is None else [float(v) for v in to]]

        if not self._waits:
            self.page.evaluate(_DRAG_PATH_POINT_JS, drag)
            return

        with self.page.expect_response(
            "**/api/trajectory_coords", timeout=self.timeout_ms
        ):
            self.page.evaluate(_DRAG_PATH_POINT_JS, drag)
        self.settle()

    def double_click_free_particle(self, row=None):
        """Double-click a particle of the plot that is not on the path (the particle
        ``row``, if one is named): neither listed as a particle of the path nor shown
        with a button of its own; returns its row.

        The plot is drawn with WebGL, where a pointer cannot be aimed at one chosen point:
        the two clicks are handed to the plot as the events Plotly makes of them.
        """
        listed = [
            int(name[1:])
            for name in self.state("list_ids")["list_ids"]
            if name.startswith("#") and name[1:].isdigit()
        ]

        return self.page.evaluate(_DOUBLE_CLICK_JS, [row, False, listed])

    def double_click_particle(self, row: int) -> None:
        """Double-click the particle ``row`` of the plot, on the path or off it (see
        ``double_click_free_particle``).
        """
        if self.page.evaluate(_DOUBLE_CLICK_JS, [row, True, []]) is None:
            raise PageStuck(f"the plot has no particle {row} to double-click")

    def zoom_in(self) -> None:
        """Zoom the plot in on the middle half of its view, as a box drawn with the
        pointer does.
        """
        self.page.evaluate(_ZOOM_IN_JS)
        self._rest()

    def double_click_with_the_pointer(self) -> int:
        """Double-click with the pointer on a particle of the plot that is in view and
        not on the path; returns its row. Plotly finds the particle under the pointer,
        as it does for a user (see ``_POINTER_TARGET_JS``).
        """
        target = self.page.evaluate(_POINTER_TARGET_JS)

        if target is None:
            raise PageStuck("no particle off the path lies in view, alone, to click")

        self.page.mouse.dblclick(target["x"], target["y"])
        self._rest()

        return target["row"]

    def show_individual_volumes(self) -> None:
        """Unfold the "Particle sets" row into one button per volume."""
        self.page.click("#btn-traj-vol-picker-expand")
        self.wait_state("s.picker.length")

    def choose_neighbours(self, most: int, average: int) -> None:
        """The "Max" and "Avg." neighbour counts of the graph traversal."""
        self.choose("max-neighbors", str(most))
        self.choose("avg-neighbors", str(average))
        self._rest()

    def toggle_volume(self, label: str) -> None:
        """A button of the unfolded "Particle sets" rows, by its text."""
        self.press(f"#vslice-volume-picker-rows button:text-is({_quoted(label)})")

    def toggle_particle_set(self, name: str) -> None:
        """A button of the "Particle sets" row: ``"kmeans"``, ``"pc1"``, ``"pc2"``, ``"custom"``."""
        self.press(f'#traj-vol-picker-compact-btns [data-vol-group="{name}"]')

    def reverse(self) -> None:
        self.press("#btn-reverse-traj")

    def reset(self) -> None:
        self.press("#btn-reset")

    def remove_indices(self) -> None:
        """Direct tab, typed or imported anchors: "Remove indices"."""
        self.press("#btn-anchor-remove")

    # -- what the user does: the volumes ----------------------------------------------

    def choose_viewer(self, viewer: str) -> None:
        """``"chimerax"``, ``"vtk"`` or ``"slice"``. The 3-D viewer (``"vtk"``) skips the
        test where it would draw with software WebGL (see
        ``skip_where_the_3d_viewer_draws_in_software``).
        """
        if viewer == "vtk":
            skip_where_the_3d_viewer_draws_in_software(self.page)
        self.press(f'label[for="traj-vol-backend-{viewer}"]')

    def decode(self) -> None:
        """One press of the Decode/Render button."""
        self.press("#btn-generate-volumes")

    def decode_all(self) -> int:
        """Press Decode/Render until the button owes no volume; returns the presses."""
        presses = 0
        while presses < 3 and any(
            ch.isdigit() for ch in self.state("decode")["decode"]
        ):
            self.decode()
            presses += 1
        return presses

    def rotate_view(self, axis: str = "x") -> None:
        """A "Rotate X/Y/Z" button of the ChimeraX viewer: renders every image again."""
        self.press(f'button[data-traj-chimerax-view-axis="{axis}"]')

    def change_level(self, steps: int = 5) -> None:
        """The level slider of the 3-D viewers moved ``steps`` steps, up if it has room
        for them, else down: the ChimeraX viewer renders every image again, after a
        moment of its own."""
        room = self.page.evaluate(
            "() => { var el = document.getElementById('vslice-iso-level');"
            " return Number(el.max) - Number(el.value); }"
        )
        self.move_slider("#vslice-iso-level", steps if room >= steps else -steps)
        self._rest()

    def apply_view_matrix(self, text: str) -> None:
        """Type a view matrix (``camera ...``) into the ChimeraX viewer's field and press
        "Apply view matrix": renders every image again.
        """
        self.page.fill("#traj-chimerax-view-matrix-input", text)
        self.press("#traj-chimerax-view-matrix-apply")

    def slider_key(self, key: str) -> None:
        """A key press on the volume slider (``ArrowRight``, ``Home``, ...)."""
        self.page.focus("#traj-vol-volume-slider")
        self.page.keyboard.press(key)

    def view_position(self, index: int) -> None:
        """Click the slider's position ``index``: the viewer shows its volume."""
        ticks = self.page.locator(".cryo-vslice-volume-slider-tick")
        ticks.nth(index).click(timeout=self.timeout_ms)
        self._rest()

    def drag_slice(self, card: int, dx: int, dy: int) -> None:
        """Drag with the pointer on the slice of one card (turns its cutting plane)."""
        at = self.page.evaluate(_SLICE_CARDS_JS)[card]
        self.page.mouse.move(at["x"], at["y"])
        self.page.mouse.down()
        self.page.mouse.move(at["x"] + dx, at["y"] + dy, steps=4)
        self.page.mouse.up()

    def move_slider(self, selector: str, steps: int) -> None:
        """Arrow keys on a range control: ``steps`` to the right, or to the left if < 0."""
        self.page.focus(selector)
        for _ in range(abs(steps)):
            self.page.keyboard.press("ArrowRight" if steps > 0 else "ArrowLeft")

    def orbit(self, dx: int = 100, dy: int = -60) -> None:
        """Drag across the 3-D volume."""
        box = self.page.locator("#vslice-vtk-container").bounding_box()
        x, y = box["x"] + box["width"] * 0.45, box["y"] + box["height"] * 0.55
        self.page.mouse.move(x, y)
        self.page.mouse.down()
        self.page.mouse.move(x + dx, y + dy, steps=12)
        self.page.mouse.up()

    def open_gallery(self) -> None:
        self.press("#btn-traj-vol-dock-below")
        self.wait_state("s.dialogs.indexOf('gallery') >= 0")

    def close_gallery(self) -> None:
        self.press('#traj-vol-popout-modal button[data-traj-vol-popout-close="1"]')

    # -- what the user does: files ----------------------------------------------------

    def browse_to(self, folder: str, *, prefix: str = "fb") -> str:
        """Walk the server file browser to ``folder`` and return it as the browser names
        it. A relative ``folder`` is meant from the folder the dialog opens in, and is
        reached by walking down; for an absolute one the walk goes Up first when it is not
        below. A folder the server does not list, or one that is not there, ends the walk
        at once (``PageStuck`` says which)."""
        folder = folder.rstrip("/")
        # The listing once it is complete: the folder shown, and what the browser says
        # instead of entries when the server refused the folder asked for.
        listing = f"""() => {{
          var list = document.getElementById('{prefix}-list');
          var only = list.children.length === 1 ? list.firstElementChild : null;
          var said = only && only.classList.contains('cryo-file-browser-empty')
            ? only.textContent.trim() : '';
          if (!list.children.length || said === 'Loading…') return false;
          var path = document.getElementById('{prefix}-path').textContent;
          return {{ folder: path.replace(/\\/+$/, ''),
                   refused: said === 'No entries here' ? '' : said }};
        }}"""
        asked, came_from = "the folder the dialog opens in", None
        for _ in range(64):
            self.requests.wait_until_quiet(0, timeout_ms=self.timeout_ms)
            try:
                shown = self.page.wait_for_function(
                    listing, timeout=self.timeout_ms
                ).json_value()
            except Exception as err:
                if type(err).__name__ != "TimeoutError":
                    raise
                raise PageStuck(
                    f"on the way to {folder} the file browser never finished listing "
                    f"{asked}"
                ) from None
            if shown["refused"]:
                raise PageStuck(
                    f"on the way to {folder} the file browser could not list {asked}: "
                    f"it says {shown['refused']!r}"
                )
            current = shown["folder"]
            if not folder.startswith("/"):
                folder = f"{current}/{folder}"
            if current == folder:
                return folder
            if folder.startswith(current + "/"):
                step = folder[len(current) + 1 :].split("/")[0]
                asked = f"{current}/{step}"
                entry = self.page.locator(
                    f"#{prefix}-list li:has(span.fb-name:text-is({_quoted(step)}))"
                )
                if not entry.count():
                    raise PageStuck(
                        f"on the way to {folder} the file browser shows no {step!r} "
                        f"in {current}"
                    )
                entry.first.click()
            elif current == came_from:
                raise PageStuck(
                    f"on the way to {folder} the file browser's Up does not leave {current}"
                )
            else:
                asked, came_from = f"the folder above {current}", current
                self.page.click(f"#{prefix}-up")
        raise PageStuck(f"the file browser did not reach {folder}")

    def unfold_list(self) -> None:
        """Open "Latent z for each trajectory point" (the list and its Save buttons)."""
        if not self.is_shown("#traj-z-pre"):
            self.page.click("#traj-z-panel summary")

    def save_list_to_run(self) -> None:
        """ "Save z-path.txt to output folder" under the list: into the run's own folder."""
        self.unfold_list()
        self.press("#btn-save-zpath-workdir")

    def save_list_as(self, folder: str, name: str) -> None:
        """ "Save as…" under the list of latent vectors: walk to ``folder`` (see
        ``browse_to``), type ``name``, save."""
        self.unfold_list()
        self.page.click("#btn-save-zpath-as")
        self.browse_to(folder)
        self.page.fill("#fb-save-name", name)
        self.press("#fb-save-btn")

    def import_anchors(self, path: str) -> None:
        """ "Import anchor .txt": walk to the file (see ``browse_to``) and click it."""
        folder, name = path.rsplit("/", 1)
        self.page.click("#btn-anchor-import-pkl")
        self.browse_to(folder)
        self.press(f"#fb-list li:has(span.fb-name:text-is({_quoted(name)}))")

    def save_volumes(self, folder: str) -> None:
        """ "Save N volumes": the page asks for the folder in a browser prompt."""
        self.page.once("dialog", lambda dialog: dialog.accept(folder))
        self.press("#btn-save-volumes")

    def open_gif_dialog(self) -> None:
        """ "Record trajectory GIF movie"; returns once the preview is there or failed."""
        self.page.click("#btn-record-traj-gif")
        self.wait_state("s.dialogs.indexOf('gif') >= 0")
        self.wait_gif_preview()

    def wait_gif_preview(self, instead_of: str = "") -> None:
        """Until the dialog shows a preview (another one than ``instead_of``) or says why
        it cannot."""
        self.wait_until(
            """(old) => {
              var img = document.getElementById('traj-gif-preview-img');
              var status = document.getElementById('traj-gif-preview-status');
              return (!img.hidden && img.src !== old) || status.classList.contains('is-error');
            }""",
            instead_of,
        )
        self.settle()

    def set_gif(self, *, fps=None, with_plot=None) -> None:
        """Change the dialog's frames per second or its "Include ... scatter plot" box;
        returns when the preview has been made again."""
        shown = self.page.evaluate(
            "() => document.getElementById('traj-gif-preview-img').src"
        )
        if fps is not None:
            self.page.fill("#traj-gif-fps", str(fps))
        if with_plot is not None:
            self.page.set_checked("#traj-gif-include-scatter", with_plot)
        self.wait_gif_preview(instead_of=shown)

    def gif_dialog(self) -> dict:
        """What the GIF dialog shows."""
        return self.page.evaluate(
            """() => {
              var $ = function (id) { return document.getElementById(id); };
              var img = $('traj-gif-preview-img');
              return {
                preview: !!(img && !img.hidden && /^data:image\\/gif/.test(img.src || '')),
                message: $('traj-gif-preview-status').textContent.trim(),
                fps: $('traj-gif-fps').value,
                with_plot: $('traj-gif-include-scatter').checked,
                folder: $('traj-gif-fb-path').textContent,
                name: $('traj-gif-save-name').value,
                save_enabled: !$('traj-gif-save-btn').disabled
              };
            }"""
        )

    def gif_preview(self) -> bytes:
        """The animated preview in the GIF dialog, as the bytes of the GIF file."""
        import base64

        src = self.page.evaluate(
            "() => document.getElementById('traj-gif-preview-img').src"
        )
        return base64.b64decode(src.split(",", 1)[1])

    def save_gif(self, folder: str, name: str) -> None:
        self.browse_to(folder, prefix="traj-gif-fb")
        self.page.fill("#traj-gif-save-name", name)
        self.page.click("#traj-gif-save-btn")
        self.wait_state("s.dialogs.indexOf('gif') < 0")
        self.settle()

    def close_gif_dialog(self) -> None:
        self.press('#traj-gif-record-modal button[data-traj-gif-close="1"]')
