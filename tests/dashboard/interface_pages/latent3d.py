"""The 3-D latent page and the 3-D landscape page: one template and one script, two tables.

``Latent3dPage`` drives ``/latent-3d``; ``Landscape3dPage`` drives ``/landscape-full-3d``,
which adds the selection of sketched volumes and the panel of their animations
(``VolumePanel``). Both plots are WebGL scenes. ``state()["scene"]`` tells what is on
screen (the camera, the limits of each axis); ``points()`` tells what the page gave the
plot, which holds whether or not the browser can draw it. A test of the view on screen
opens the page with ``open_with_webgl()``. The actions on the colour legend and in the
covariate dialog are ``ColourLegend`` and ``FileDialog`` (``controls.py``).
"""

from __future__ import annotations

import base64
import re
from pathlib import Path

import pytest

from tests.dashboard.conftest import decode_plotly_figure
from tests.dashboard.interface_pages import DashboardPage
from tests.dashboard.interface_pages.controls import (
    COVARIATE_DIALOG_STATE_JS,
    ColourLegend,
    FileDialog,
    LegendIds,
    NeedsWebGL,
    PlotWatch,
)
from tests.dashboard.interface_pages.landscape import VolumePanel, panel_state_js

_STATE_JS = r"""() => {
  var $ = function (id) { return document.getElementById(id); };
  var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
  var shown = function (el) { return !!(el && !el.hidden && el.getClientRects().length); };
  var values = function (sel) {
    return Array.from(sel.options).map(function (o) { return o.value; });
  };
  var checked = function (name) {
    var el = document.querySelector('input[name="' + name + '"]:checked');
    return el ? el.value : null;
  };
  var extent = function (a) {
    var lo = Infinity, hi = -Infinity;
    for (var i = 0; i < a.length; i++) { if (a[i] < lo) lo = a[i]; if (a[i] > hi) hi = a[i]; }
    return [lo, hi];
  };
  var vec = function (v) { return [v.x, v.y, v.z]; };
  var P = window.CryoPlotlyArrays;
  var gd = $('latent3d');
  var trace = (gd && gd.data && gd.data[0]) || null;
  var drawn = (gd && gd._fullData && gd._fullData[0]) || null;
  var full = (gd && gd._fullLayout && gd._fullLayout.scene) || null;
  var page = (gd && gd.layout && gd.layout.scene) || {};
  var scene = full && full._scene;
  var glplot = scene && scene.glplot;
  var bounds = glplot && glplot.bounds, scale = scene && scene.dataScale;
  var camera = scene && scene.getCamera ? scene.getCamera() : null;
  var sizes = trace && P.isArray(trace.marker.size) ? P.slice(trace.marker.size) : null;
  var legend = $('latent3d-color-legend-panel'), hist = $('latent3d-color-hist');
  var invert = document.querySelector('#latent3d-color-legend-panel [data-invert-cell="true"]');
  var orbit = $('l3d-gif-orbit-360'), byColour = $('l3d-gif-discrete-levels');
  var text = function (el, selector) { return clean(el.querySelector(selector).textContent); };
  return {
    x: $('sx').value, y: $('sy').value, z: $('sz').value,
    axes_offered: values($('sx')),
    colour: $('sc').value,
    colours_offered: values($('sc')),
    palette: checked('latent3d_palette'),
    status: clean($('z3-axis-status').textContent),
    drawing: $('latent3d-rendering-overlay').classList
      .contains('cryo-plot-rendering-overlay--show'),
    plot: !trace ? null : {
      kind: trace.type,
      points: P.length(trace.x),
      shown: sizes ? sizes.filter(function (s) { return s > 0; }).length : P.length(trace.x),
      titles: ['xaxis', 'yaxis', 'zaxis'].map(function (name) {
        var axis = full && full[name];
        return axis && axis.title ? clean(axis.title.text) : '';
      })
    },
    legend: !shown(legend) ? null
      : shown($('latent3d-color-discrete-wrap')) ? 'discrete'
      : shown($('latent3d-color-continuous-wrap')) ? 'continuous' : 'heading only',
    categories: Array.from(document.querySelectorAll(
      '#latent3d-color-discrete-switches .cryo-cc-discrete-cell[data-cat-key]'
    )).map(function (cell) {
      return {
        key: cell.getAttribute('data-cat-key'),
        label: text(cell, '.cryo-cc-discrete-switch-label'),
        count: text(cell, '.cryo-cc-discrete-switch-count'),
        on: cell.querySelector('input[type="checkbox"]').checked
      };
    }),
    invert_offered: !!(invert && shown(invert)
      && invert.classList.contains('cryo-cc-discrete-cell--invert-action')),
    histogram: !!(shown(hist) && hist.data && hist.data.length),
    threshold: clean($('latent3d-color-threshold-status').textContent),
    palette_offered: shown($('latent3d-palette-toggle')),
    file_dialog: FILE_DIALOG,
    scene: !scene ? null : {
      alive: !!(glplot && !glplot.contextLost),
      camera: camera && { eye: vec(camera.eye), center: vec(camera.center), up: vec(camera.up) },
      limits: ['x', 'y', 'z'].map(function (k, i) {
        var held = page[k + 'axis'] || {};
        return {
          data: drawn ? extent(drawn[k]) : null,
          shown: bounds && scale ? [bounds[0][i] / scale[i], bounds[1][i] / scale[i]] : null,
          fixed: held.autorange === false ? held.range.slice() : null
        };
      }),
      rebuilds: window.__plotWatch.scene_rebuilds
    },
    animations: !orbit ? null : {
      orbit_offered: !orbit.disabled,
      by_colour_offered: !byColour.disabled,
      by_colour_label: clean(byColour.textContent),
      building: shown($('l3d-discrete-gif-progress')),
      preview_open: shown($('l3d-plot-gif-modal'))
    },
    volumes: PANEL
  };
}""".replace(
    "FILE_DIALOG", COVARIATE_DIALOG_STATE_JS
)

_POINTS_JS = """() => {
  var P = window.CryoPlotlyArrays;
  var gd = document.getElementById('latent3d');
  var trace = gd.data[0];
  var n = P.length(trace.x);
  var rows = [];
  for (var i = 0; i < n; i++) rows.push(Array.prototype.slice.call(P.rowAt(trace.customdata, i)));
  var colour = trace.marker.color, size = trace.marker.size;
  var letters = {};
  ((gd.layout.scene && gd.layout.scene.annotations) || []).forEach(function (a) {
    letters[[a.x, a.y, a.z].join(',')] = { text: a.text, colour: a.font && a.font.color };
  });
  var x = P.slice(trace.x), y = P.slice(trace.y), z = P.slice(trace.z);
  return {
    x: x, y: y, z: z,
    customdata: rows,
    color: P.isArray(colour) ? P.slice(colour) : colour,
    size: P.isArray(size) ? P.slice(size) : size,
    letters: x.map(function (_, i) { return letters[[x[i], y[i], z[i]].join(',')] || null; })
  };
}"""

# The full rebuilds of the scene: each re-triangulates and re-uploads every marker.
# Counted inside Plotly, on the scene itself: one request of Plotly may rebuild the
# scene or leave it, so the requests that ``PlotWatch`` notes (to wait for a plot at
# rest) and the explorer's list of the calls on its scatter do not tell this number. It
# is kept in ``PlotWatch``'s record, which is on the page from before the scene exists.
_COUNT_REBUILDS_JS = """() => {
  var scene = document.getElementById('latent3d')._fullLayout.scene._scene;
  if (scene.__watched) return;
  scene.__watched = true;
  var plot = scene.plot;
  scene.plot = function () {
    window.__plotWatch.scene_rebuilds++;
    return plot.apply(this, arguments);
  };
}"""

_OVERLAY_GONE_JS = """() => !document.getElementById('latent3d-rendering-overlay')
  .classList.contains('cryo-plot-rendering-overlay--show')"""

# Where a point of the scene is on the screen: the scene's own projection of it.
_PLACE_JS = """(i) => {
  var P = window.CryoPlotlyArrays;
  var gd = document.getElementById('latent3d');
  var scene = gd._fullLayout.scene._scene;
  var cam = scene.glplot.cameraParams, s = scene.dataScale;
  var times = function (m, v) {
    var out = [0, 0, 0, 0];
    for (var c = 0; c < 4; c++) for (var r = 0; r < 4; r++) out[r] += m[4 * c + r] * v[c];
    return out;
  };
  var p = times(cam.projection, times(cam.view, times(cam.model, [
    P.traceValueAt(gd, 0, 'x', i) * s[0], P.traceValueAt(gd, 0, 'y', i) * s[1],
    P.traceValueAt(gd, 0, 'z', i) * s[2], 1])));
  var box = scene.glplot.canvas.getBoundingClientRect();
  return [box.left + 0.5 * (1 + p[0] / p[3]) * box.width,
          box.top + 0.5 * (1 - p[1] / p[3]) * box.height];
}"""


def same_view(a: dict | None, b: dict | None, *, tol: float = 1e-4) -> bool:
    """Do two cameras look at the scene from the same place, the same way up?"""
    if not a or not b:
        return False
    return all(
        abs(p - q) <= tol
        for part in ("eye", "center", "up")
        for p, q in zip(a[part], b[part])
    )


def autorange_of(extent: list) -> list:
    """Plotly's limits for a 3-D axis: the extent of the data widened by 1/32 of it."""
    lo, hi = extent
    pad = (hi - lo) / 32
    return [lo - pad, hi + pad]


class Latent3dPage(ColourLegend, FileDialog, NeedsWebGL, PlotWatch, DashboardPage):
    """``/latent-3d``: every action waits until the plot and its view are at rest."""

    path = "/latent-3d"
    plot_id = "latent3d"
    scatter_api = "/api/scatter3d_z"
    STATE_JS = _STATE_JS.replace("PANEL", "null")
    legend = LegendIds.with_prefix("latent3d")
    # The tests' software renderer loses a scene's WebGL context after its first draw;
    # Plotly then skips every redraw, and the view says nothing.
    without_webgl = (
        "the 3-D scene has no live WebGL context in this browser, so Plotly cannot "
        "redraw it and the view on screen was not checked"
    )
    #: Where a point's table row and its covariate sit in the point's ``customdata``.
    _ROW, _VALUE = 1, 2

    # -- getting there and waiting ------------------------------------------------------

    def wait_ready(self) -> None:
        self.wait_for_plot()
        self.page.evaluate(_COUNT_REBUILDS_JS)
        self.settle()

    def settle(self, quiet_ms: int = 100) -> None:
        """The plot is drawn, nothing is in flight, nothing the page has scheduled is
        still to do (it re-applies the view over several frames after each redraw, and
        what a user ends up with is what is there after that), and nothing has been
        asked of the plot for ``quiet_ms`` from now."""
        with self._plot_at_rest(quiet_ms):
            self.wait_until(_OVERLAY_GONE_JS)
            super().settle()

    def _webgl_alive(self) -> bool:
        scene = self.state()["scene"]
        return bool(scene and scene["alive"])

    def open_and_orbit_at_once(self, dx: int = 140, dy: int = 90) -> dict:
        """Go to the page and drag the scene as soon as the plot appears, while the
        page is still settling its view. Returns the camera from before the drag."""
        self._skip_if_known_without_webgl()
        self.page.goto(self.base_url + self.path, wait_until="domcontentloaded")
        self.wait_for_plot()
        self.wait_until(_OVERLAY_GONE_JS)
        self.page.evaluate(_COUNT_REBUILDS_JS)
        before = self.state()["scene"]["camera"]
        self._drag(dx, dy)
        self.require_webgl()
        return before

    # -- what the user sees -----------------------------------------------------------

    def points(self) -> dict:
        """What the page gave the plot, per point: ``row`` of the table, ``x``, ``y``,
        ``z``, ``colour``, whether it is ``shown``, and its covariate ``value``."""
        return self._points(self.page.evaluate(_POINTS_JS))

    def server_points(self, *, filter=None, recoloured=None, **asked) -> dict:
        """What the scatter route returns for the choices the page shows.

        ``filter`` is the legend's filter and ``recoloured`` its changed colours, as the
        page sends them; ``asked`` overrides a choice (``color="labels"``).
        """
        s = self.state()
        body = {
            "x": s["x"],
            "y": s["y"],
            "z": s["z"],
            "color": s["colour"],
            "palette": s["palette"],
            "color_filter": filter,
            "discrete_label_colors": recoloured,
            **asked,
        }
        reply = self.page.request.post(self.base_url + self.scatter_api, data=body)
        assert reply.ok, reply.text()
        return self._points(decode_plotly_figure(reply.json())["data"][0])

    def _points(self, trace: dict) -> dict:
        marker = trace.get("marker") or {"color": trace["color"], "size": trace["size"]}
        rows = trace["customdata"]
        n = len(trace["x"])
        colour, size = marker["color"], marker["size"]
        coloured = isinstance(colour, list)
        out = {
            "row": [int(row[self._ROW]) for row in rows],
            "x": list(trace["x"]),
            "y": list(trace["y"]),
            "z": list(trace["z"]),
            "colour": colour if coloured else [colour] * n,
            "shown": [s > 0 for s in size] if isinstance(size, list) else [True] * n,
            "value": [row[self._VALUE] for row in rows] if coloured else [None] * n,
        }
        if trace.get("letters") is not None:
            out["letter"] = [a and a["text"] for a in trace["letters"]]
            out["letter_colour"] = [a and a["colour"] for a in trace["letters"]]
        return out

    # -- what the user does -----------------------------------------------------------

    def _count_rebuilds_from_here(self) -> None:
        """``state()["scene"]["rebuilds"]`` counts from the user's latest action."""
        self.page.evaluate("() => { window.__plotWatch.scene_rebuilds = 0; }")

    def choose_axis(self, axis: str, column: str) -> None:
        """Put ``column`` on the ``x``, ``y`` or ``z`` axis."""
        self._count_rebuilds_from_here()
        self.choose(f"s{axis}", column)
        self.settle()

    def choose_colour(self, column: str, *, wait: bool = True) -> None:
        self._count_rebuilds_from_here()
        self.choose("sc", column)
        if wait:
            self.settle()

    def double_click_marker(self, index: int, *, hold_ms: int = 80) -> None:
        """Point at a marker of the scene and double-click it, each press held for
        ``hold_ms``; then wait out the second in which the page ignores clicks.

        The scene notices a pressed button only when it next draws a frame, so a hand
        holds each press for a few frames (the default); 0 is a press shorter than a
        frame, which the scene can miss on a slow renderer.
        """
        x, y = self.page.evaluate(_PLACE_JS, index)
        self.page.mouse.move(x - 3, y - 3)
        self.page.mouse.move(x, y, steps=3)
        self.page.mouse.dblclick(x, y, delay=hold_ms)
        self.page.mouse.move(5, 5)
        self.settle(quiet_ms=1000)

    def orbit(self, dx: int = 140, dy: int = 90) -> dict:
        """Turn the scene by dragging it. Returns the camera it is left with."""
        self._drag(dx, dy)
        self.settle()
        return self.state()["scene"]["camera"]

    def _drag(self, dx: int, dy: int) -> None:
        box = self.page.locator("#latent3d").bounding_box()
        x, y = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
        self.page.mouse.move(x, y)
        self.page.mouse.down()
        self.page.mouse.move(x + dx, y + dy, steps=18)
        self.page.mouse.up()
        self.page.mouse.move(5, 5)

    # -- the colour legend, and a covariate from a file -------------------------------
    # (the actions are ``ColourLegend`` and ``FileDialog``; either redraws the plot)

    def _legend_changed_by(self, act) -> None:
        self._count_rebuilds_from_here()
        act()
        self.settle()

    _file_picked_by = _legend_changed_by

    # -- the plot as an animation -----------------------------------------------------------

    def save_by_download(self) -> None:
        """Be a browser that saves a file by downloading it (call before ``open``).

        The page asks where to save with a system dialog where the browser has one;
        the tests' browser has it, and nobody to answer it.
        """
        self.page.add_init_script("window.showSaveFilePicker = undefined;")

    def create_orbit_animation(self, timeout_ms: int = 240_000) -> dict:
        """Press Create orbit animation and wait for its preview.

        Returns the ``frames`` the page captured and sent, their ``durations_ms``, and
        the ``gif`` the server made of them.
        """
        return self._animation("#l3d-gif-orbit-360", "from_png_frames", timeout_ms)

    def create_colour_animation(self) -> dict:
        """Press the animation of a discrete colour covariate and wait for its preview.

        Returns what the page ``asked`` the server for and the ``gif`` it got.
        """
        return self._animation("#l3d-gif-discrete-levels", "discrete_gif", 60_000)

    def _animation(self, button: str, route: str, timeout_ms: int) -> dict:
        with self.page.expect_response(
            lambda reply: route in reply.url, timeout=timeout_ms
        ) as answered:
            self.click(button)
        reply = answered.value
        self.wait_until("() => !document.getElementById('l3d-plot-gif-modal').hidden")
        self.settle()
        asked = reply.request.post_data_json
        return {
            "asked": asked,
            "frames": asked.get("frames"),
            "durations_ms": asked.get("durations_ms"),
            "gif": base64.b64decode(reply.json()["gif_b64"]),
        }

    def refused_orbit_animation(self) -> str:
        """Press Create orbit animation where the page will not make one. Returns
        what the line under the controls then says."""
        self.click("#l3d-gif-orbit-360")
        return self.text("#z3-axis-status")

    def preview_gif(self) -> bytes:
        """The animation the preview shows."""
        src = self.page.get_attribute("#l3d-plot-gif-modal-preview", "src")
        return base64.b64decode(src.split(",", 1)[1])

    def save_preview(self) -> tuple[str, bytes]:
        """Press Save to file. Returns the name the page proposes and the file."""
        with self.page.expect_download(timeout=self.timeout_ms) as started:
            self.click("#l3d-plot-gif-modal-save")
        download = started.value
        return download.suggested_filename, Path(download.path()).read_bytes()

    def close_preview(self, *, with_escape: bool = False) -> None:
        if with_escape:
            self.page.keyboard.press("Escape")
        else:
            self.click("#l3d-plot-gif-modal .btn[data-l3d-plot-gif-close]")


class Landscape3dPage(VolumePanel, Latent3dPage):
    """``/landscape-full-3d``: sampled particles in the space of the volume PCA."""

    path = "/landscape-full-3d"
    scatter_api = "/api/scatter3d_z_landscape_full"
    panel = "l3dva"
    STATE_JS = _STATE_JS.replace("PANEL", panel_state_js("l3dva"))
    _ROW, _VALUE = 0, 1

    def _points(self, trace: dict) -> dict:
        """As for the latent page, with each point's nearest sketched ``volume`` and
        whether it is that volume's ``centroid``."""
        out = super()._points(trace)
        out["centroid"] = [int(row[-2]) == 1 for row in trace["customdata"]]
        out["volume"] = [int(row[-1]) for row in trace["customdata"]]
        return out

    def point_under_pointer(self, index: int) -> dict:
        """Point at a marker of the scene and read the label that appears on it."""
        x, y = self.page.evaluate(_PLACE_JS, index)
        self.page.mouse.move(5, 5)
        self.wait_until("() => !document.querySelector('#latent3d .hovertext')")
        self.page.mouse.move(x - 3, y - 3)
        self.page.mouse.move(x, y, steps=3)
        self.wait_until("() => !!document.querySelector('#latent3d .hovertext')")
        label = self.text("#latent3d .hovertext")
        found = re.search(r"particle: (\d+).*k_means_vol=(\d+)", label)
        if not found:
            pytest.fail(f"the label on the point reads {label!r}")
        return {"row": int(found.group(1)), "volume": int(found.group(2))}

    def double_click_point(self, index: int, *, hold_ms: int = 80) -> dict:
        """Double-click a marker of the scene (see ``double_click_marker``). Returns
        what its label named."""
        named = self.point_under_pointer(index)
        self.double_click_marker(index, hold_ms=hold_ms)
        return named
