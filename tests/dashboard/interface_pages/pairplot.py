"""The pair plot as a user has it: three sets of choices, a grid image and a colour legend.

The grid is one PNG that the server renders. ``state()["image"]`` is a digest of the PNG on
screen and ``server_image(state)`` the digest of what the server renders for the controls a
state shows: a journey compares the two after every action. The actions on the legend
and in the covariate dialog are ``ColourLegend`` and ``FileDialog`` (``controls.py``).
"""

from __future__ import annotations

import base64
import hashlib
import json
import urllib.request

from tests.dashboard.interface_pages import DashboardPage
from tests.dashboard.interface_pages.controls import (
    COVARIATE_DIALOG_STATE_JS,
    ColourLegend,
    FileDialog,
    LegendIds,
)

# The grid on screen is complete: nothing is being rendered, and its image has loaded.
_DRAWN_JS = """() => {
  var img = document.getElementById('pairplot');
  var busy = document.getElementById('pairplot-viewport').getAttribute('aria-busy');
  return busy === 'false' && (!img.getAttribute('src') || (img.complete && img.naturalWidth > 0));
}"""

_IMAGE_JS = """async () => {
  var img = document.getElementById('pairplot');
  if (!img.getAttribute('src')) return null;
  var bytes = new Uint8Array(await (await fetch(img.src)).arrayBuffer());
  var text = '';
  for (var i = 0; i < bytes.length; i += 0x8000) {
    text += String.fromCharCode.apply(null, bytes.subarray(i, i + 0x8000));
  }
  return btoa(text);
}"""

# Where the legend and its parts are on the screen.
_LEGEND_BOX_JS = """() => {
  var $ = function (id) { return document.getElementById(id); };
  var box = function (el) { return el.getBoundingClientRect(); };
  var panel = box($('pair-color-legend-panel'));
  var switches = $('pair-color-discrete-switches');
  var hist = box($('pair-color-hist'));
  var cells = Array.from(switches.querySelectorAll('.cryo-cc-discrete-cell'));
  return {
    page_scrolled: window.scrollY || 0,
    menu_top: box($('pair-controls-card')).top,
    row_top: box(document.querySelector('.cryo-dash-page--pairplot .cryo-dash-row')).top,
    top: panel.top,
    gap_below: window.innerHeight - panel.bottom,
    cells: cells.length,
    cells_outside: cells.filter(function (cell) {
      var r = box(cell);
      return !(r.height > 2 && r.top >= panel.top - 1 && r.bottom <= panel.bottom + 1
        && r.left >= panel.left - 1 && r.right <= panel.right + 1);
    }).length,
    cells_scroll: switches.scrollHeight > switches.clientHeight + 1,
    histogram_height: hist.height,
    histogram_to_controls:
      box(document.querySelector('.cryo-cc-legend__footer--continuous')).top - hist.bottom
  };
}"""


def png_digest(png: bytes | None) -> str | None:
    """A short name for an image: equal digests mean the same picture, byte for byte."""
    return hashlib.sha256(png).hexdigest()[:16] if png else None


class PairPlotPage(ColourLegend, FileDialog, DashboardPage):
    """``/pairplot``. An action that changes the grid returns once the new grid is drawn."""

    path = "/pairplot"
    legend = LegendIds.with_prefix("pair")
    colour_menu = None  # the colours are radio buttons, with a button for the dialog

    STATE_JS = r"""() => {
      var $ = function (id) { return document.getElementById(id); };
      var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
      var shown = function (el) { return !!(el && !el.hidden && el.getClientRects().length); };
      var checked = function (name) {
        var el = document.querySelector('input[name="' + name + '"]:checked');
        return el ? el.value : null;
      };
      var text = function (el, selector) { return clean(el.querySelector(selector).textContent); };
      var img = $('pairplot'), hist = $('pair-color-hist');
      var menu = $('pair-palette-options').getBoundingClientRect();
      return {
        colour: checked('color_cov'),
        colours: Array.from(document.querySelectorAll('input[name="color_cov"]'))
          .map(function (input) { return input.value; }),
        diagonal: checked('diag_emb'),
        upper: checked('upper_style'),
        palette: checked('pairplot_palette'),
        busy: $('pairplot-viewport').getAttribute('aria-busy') === 'true',
        status: clean($('pair-status').textContent),
        legend: !shown($('pair-color-legend-panel')) ? null
          : shown($('pair-color-discrete-wrap')) ? 'discrete'
          : shown($('pair-color-continuous-wrap')) ? 'continuous' : 'heading only',
        categories: Array.from(document.querySelectorAll(
          '#pair-color-discrete-switches .cryo-cc-discrete-cell[data-cat-key]'
        )).map(function (cell) {
          return {
            key: cell.getAttribute('data-cat-key'),
            label: text(cell, '.cryo-cc-discrete-switch-label'),
            count: text(cell, '.cryo-cc-discrete-switch-count'),
            on: cell.querySelector('input[type="checkbox"]').checked
          };
        }),
        histogram: !!(shown(hist) && hist.data && hist.data.length),
        kept: clean($('pair-color-threshold-status').textContent),
        // entries of the open palette menu that lie under something else
        covered_palettes: Array.from(document.querySelectorAll('#pair-palette-options label'))
          .filter(function (label) {
            var r = label.getBoundingClientRect(), y = r.top + r.height / 2;
            if (!r.height || y < menu.top || y > Math.min(menu.bottom, window.innerHeight)) {
              return false;
            }
            return !label.contains(document.elementFromPoint(r.left + r.width / 2, y));
          }).map(function (label) { return clean(label.textContent); }),
        file_dialog: FILE_DIALOG
      };
    }""".replace(
        "FILE_DIALOG", COVARIATE_DIALOG_STATE_JS
    )

    def __init__(self, page, base_url: str, **kwargs) -> None:
        super().__init__(page, base_url, **kwargs)
        #: What the page asked the server to draw, oldest first.
        self.asked: list[dict] = []
        self._legend_reads = 0
        page.on(
            "request",
            lambda request: self.asked.append(json.loads(request.post_data))
            if request.url.endswith("/api/pairplot")
            else None,
        )

    def wait_ready(self) -> None:
        """The first grid is on screen, beside the legend of its colour."""
        self.wait_until(
            f"() => ({_DRAWN_JS})() && document.getElementById('pairplot').getAttribute('src')"
            " && !document.getElementById('pair-color-legend-panel').hidden"
        )

    def wait_for_grid(self) -> None:
        """The grid that was being rendered is on screen (other requests may be held)."""
        self.wait_until(_DRAWN_JS)

    def wait_at_rest(self) -> None:
        """Whatever the last action set off has run its course.

        For actions that may or may not ask the server for something. Two animation frames
        first: ``settle`` judges by the requests it has heard of, and straight after a
        click it may not have heard of the one the click caused.
        """
        self.wait_drawn()
        self.settle()
        self.wait_for_grid()

    def _redrawn_by(self, act, wait: bool = True) -> None:
        """Do something that changes the grid and wait for the new grid, unless told not
        to: a test that holds replies back does its own waiting."""
        if not wait:
            act()
            return
        with self.page.expect_response(
            lambda reply: reply.url.endswith("/api/pairplot"), timeout=self.timeout_ms
        ):
            act()
        self.wait_for_grid()

    # A change to the legend has the server draw another grid (see ``ColourLegend``).
    _legend_changed_by = _redrawn_by

    # -- what the user sees -----------------------------------------------------------

    def state(self) -> dict:
        """The page's state, with ``image``: the digest of the grid on screen."""
        return {**super().state(), "image": png_digest(self.image_png())}

    def after(self, act, *args) -> dict:
        """Do one of the actions below, and return the state the page is then in."""
        act(*args)
        return self.state()

    def image_png(self) -> bytes | None:
        """The PNG the page is showing, as the browser holds it."""
        encoded = self.page.evaluate(_IMAGE_JS)
        return base64.b64decode(encoded) if encoded else None

    def legend_box(self) -> dict:
        """Where the legend is, once the page has laid it out for good: the web fonts
        are in (``wait_for_fonts``), and the legend is where it was, and the menu as
        tall as it was, in the animation frames before.

        The page places the legend in frames of its own after the legend is filled,
        and again whenever the menu changes size, as it does frame after frame while
        the labels of its buttons are fitted.
        """
        self.wait_for_fonts()
        self._legend_reads += 1
        box = self.page.wait_for_function(
            f"""([read, looks]) => {{
              var box = ({_LEGEND_BOX_JS})();
              var menu = document.getElementById('pair-controls-card');
              var seen = JSON.stringify([box, menu.getBoundingClientRect().height]);
              var last = window.__pairLegendRead;
              if (!last || last.read !== read || last.seen !== seen) {{
                window.__pairLegendRead = {{ read: read, seen: seen, looks: 1 }};
                return null;
              }}
              return ++last.looks < looks ? null : box;
            }}""",
            arg=[self._legend_reads, 5],
            timeout=self.timeout_ms,
        )
        return box.json_value()

    def server_image(self, state: dict, **more) -> str:
        """Digest of the grid the server renders for the controls ``state`` shows.

        Switched-off categories are a filter; ``more`` adds what no control shows (the
        value clicked on the histogram, a category's new colour).
        """
        request = {
            "color_col": state["colour"],
            "diagonal_emb": state["diagonal"],
            "upper_style": state["upper"],
            "palette": state["palette"],
            **more,
        }
        on = [category["key"] for category in state["categories"] if category["on"]]
        if len(on) < len(state["categories"]):
            request["color_filter"] = {"kind": "discrete", "keys": on}
        reply = self.server_reply("/api/pairplot", request)
        return png_digest(base64.b64decode(reply["png_b64"]))

    def server_reply(self, path: str, body: dict) -> dict:
        """What the page's server answers to a request of the test's own."""
        request = urllib.request.Request(
            self.base_url + path,
            data=json.dumps(body).encode(),
            headers={"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=self.timeout_ms / 1000) as reply:
            return json.load(reply)

    # -- what the user does -----------------------------------------------------------

    def _pick(self, name: str, value: str, **kwargs) -> None:
        radio = self.page.locator(f'input[name="{name}"][value="{value}"]')
        self._redrawn_by(radio.check, **kwargs)

    def choose_colour(self, column: str, **kwargs) -> None:
        """Colour the grid by a column; ``"none"`` takes the grid away."""
        if column != "none":
            return self._pick("color_cov", column, **kwargs)
        self.page.locator('input[name="color_cov"][value="none"]').check()
        self.wait_until(
            "() => !document.getElementById('pairplot').getAttribute('src')"
        )

    def choose_diagonal(self, embedding: str, **kwargs) -> None:
        self._pick("diag_emb", embedding, **kwargs)

    def choose_upper(self, style: str, **kwargs) -> None:
        self._pick("upper_style", style, **kwargs)

    def save_png(self, filename: str | None) -> str:
        """Press Save and answer the question for a name (``None``: cancel it).

        Returns the question the page asked, ``""`` if it asked nothing (as when no
        colour is chosen).
        """
        with self.answering(filename) as asked:
            self.click("#save-pairplot-png")
            self.wait_at_rest()
        return asked[0] if asked else ""

    # -- the covariate dialog (``FileDialog``): after each step, what it set off ------

    def _wait_listed(self, kind: str) -> None:
        super()._wait_listed(kind)
        self.wait_at_rest()

    def _file_picked_by(self, pick) -> None:
        pick()
        self.wait_at_rest()
