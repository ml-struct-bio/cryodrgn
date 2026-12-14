"""What several dashboard pages have in common, driven the same way on each of them.

The particle explorer, the pair plot and the 3-D pages have one colour legend
(``static/js/color_covariate_legend.js``) and one dialog that browses the server's files
(``cryo_file_browser.js``, ``covariate_pkl_loader.js``). Each page gives their elements
ids of its own and does something of its own with what a user chooses there.
``ColourLegend`` and ``FileDialog`` are the user's actions on them, as mixins for a page
driver. The driver names the elements of its page and says, in a hook, what its page
then has to be given time for::

    class PairPlotPage(ColourLegend, FileDialog, DashboardPage):
        legend = LegendIds.with_prefix("pair")
        _legend_changed_by = _redrawn_by      # the server draws another grid

``PlotWatch`` (wait until a plot is at rest) and ``NeedsWebGL`` (skip where a browser
cannot keep a plot's WebGL) are what the pages with a WebGL plot share.
"""

from __future__ import annotations

import json
from contextlib import contextmanager
from typing import NamedTuple

from tests.dashboard.conftest import skip_where_software_webgl_lets_go

# ---------------------------------------------------------------------------
# The colour legend
# ---------------------------------------------------------------------------

_HISTOGRAM_AREA_JS = """(id) => {
  var histogram = document.getElementById(id);
  var rect = histogram.getBoundingClientRect();
  var size = histogram._fullLayout._size;
  return { left: rect.left + size.l, top: rect.top + size.t,
           width: size.w, height: size.h };
}"""


class LegendIds(NamedTuple):
    """The ids of a legend's elements on one page."""

    panel: str
    switches: str  # holds one cell per category
    histogram: str
    box: str  # the tick box under the histogram
    palette: str  # the palette menu is "<palette>-palette-toggle" and "...-options"

    @classmethod
    def with_prefix(cls, prefix: str) -> "LegendIds":
        """The ids of a page that starts them all with ``prefix``."""
        return cls(
            panel=f"{prefix}-color-legend-panel",
            switches=f"{prefix}-color-discrete-switches",
            histogram=f"{prefix}-color-hist",
            box=f"{prefix}-color-threshold-use-max",
            palette=prefix,
        )


class ColourLegend:
    """The colour legend beside a plot: a switch per category of a discrete colour, the
    histogram of a continuous one with its palette.

    A driver sets ``legend`` and defines ``_legend_changed_by``. Every action here is
    one gesture for all pages; what a page does about it is the page's own (the
    explorer selects particles, the pair plot has the server draw another grid, a 3-D
    page rebuilds its scene), and so is what its driver waits for.
    """

    legend: LegendIds
    #: The histogram stands upright, its values running from the top down (it lies
    #: flat on the explorer, where they run from the left).
    histogram_upright = True

    # -- what a page does about a change: its driver says -----------------------------

    def _legend_changed_by(self, act) -> None:
        """Do ``act``, a change the user makes on the legend, and wait until the page
        has caught up with it."""
        raise NotImplementedError

    def _threshold_changed_by(self, act) -> None:
        """The same for a click, a drag or the tick box on the histogram."""
        self._legend_changed_by(act)

    def _palette_changed_by(self, act) -> None:
        self._legend_changed_by(act)

    def _category_recoloured_by(self, act, key: str, colour: str) -> None:
        self._legend_changed_by(act)

    # -- a discrete colour: one switch per category -----------------------------------

    def press_category(self, key: str) -> None:
        """Switch one category on or off, and do not wait."""
        self._category(key, "label").click()

    def toggle_category(self, key: str) -> None:
        """Switch one category on or off."""
        self._legend_changed_by(lambda: self.press_category(key))

    def keep_only_category(self, key: str) -> None:
        """Press the ``1`` of a category: every other category is switched off."""
        only = self._category(key, ".cryo-cc-discrete-solo-btn")
        self._legend_changed_by(only.click)

    def invert_categories(self) -> None:
        invert = self.page.locator(f'#{self.legend.panel} [data-invert-cell="true"]')
        self._legend_changed_by(invert.click)

    def recolour_category(self, key: str, colour: str) -> None:
        """Open a category's colour wheel, give it a colour (``#rrggbb``), apply, and
        close the wheel."""
        self._category(key, ".cryo-cc-discrete-colorwheel-btn").click()
        wheel = self.page.locator(".cryo-cc-discrete-color-popover")
        wheel.wait_for(state="visible", timeout=self.timeout_ms)
        self._enter_colour(wheel, colour)
        apply = wheel.locator(".cryo-cc-discrete-color-popover-apply")
        self._category_recoloured_by(apply.click, key, colour)
        self.page.keyboard.press("Escape")
        wheel.wait_for(state="hidden", timeout=self.timeout_ms)

    def _enter_colour(self, wheel, colour: str) -> None:
        """Give the open wheel a colour: type it. (It has three sliders too; the
        explorer's driver uses those, so that both ways in stay covered.)"""
        wheel.locator(".cryo-cc-discrete-color-popover-hex").fill(colour)

    def _category(self, key: str, part: str):
        cell = f'#{self.legend.switches} .cryo-cc-discrete-cell[data-cat-key="{key}"]'
        return self.page.locator(f"{cell} {part}")

    # -- a continuous colour: the histogram of its values, and the palette ------------

    def press_histogram(self, at: float) -> None:
        """Click the histogram ``at`` a fraction of its span of values (from the top
        of an upright histogram, from the left of a flat one), and do not wait."""
        self.page.mouse.click(*self._on_histogram(at))

    def click_histogram(self, at: float) -> None:
        """Set a threshold: click the histogram ``at`` a fraction of its span."""
        self._threshold_changed_by(lambda: self.press_histogram(at))

    def drag_histogram(self, start: float, end: float) -> None:
        """Set a range: drag over the histogram from one fraction of its span to
        another."""
        (x0, y0), (x1, y1) = self._on_histogram(start), self._on_histogram(end)

        def drag() -> None:
            self.page.mouse.move(x0, y0)
            self.page.mouse.down()
            self.page.mouse.move((x0 + x1) / 2, (y0 + y1) / 2, steps=5)
            self.page.mouse.move(x1, y1, steps=5)
            self.page.mouse.up()

        self._threshold_changed_by(drag)

    def tick_histogram_box(self, on: bool = True) -> None:
        """Tick the box under the histogram, or untick it: "use as maximum" for a
        threshold, "invert" for a range."""
        box = f'label[for="{self.legend.box}"]'
        self._threshold_changed_by(lambda: self.page.set_checked(box, on))

    def _on_histogram(self, at: float) -> tuple[float, float]:
        area = self.page.evaluate(_HISTOGRAM_AREA_JS, self.legend.histogram)
        if self.histogram_upright:
            return area["left"] + area["width"] / 2, area["top"] + at * area["height"]
        return area["left"] + at * area["width"], area["top"] + area["height"] / 2

    def open_palette_menu(self) -> None:
        if not self.is_shown(f"#{self.legend.palette}-palette-options"):
            self.click(f"#{self.legend.palette}-palette-toggle")

    def choose_palette(self, name: str) -> None:
        """Open the palette menu of a continuous colour and pick one of its entries."""
        menu = self.page.locator(f"#{self.legend.palette}-palette-options")

        def choose() -> None:
            self.open_palette_menu()
            menu.locator(f'label:has(input[value="{name}"])').check()

        self._palette_changed_by(choose)


# ---------------------------------------------------------------------------
# The dialog that browses the server's files
# ---------------------------------------------------------------------------

#: The last entry of a colour menu: it opens the dialog that loads a covariate.
LOAD_FROM_FILE = "__load_covariate_pkl__"

# The dialog that is open, of the two the dashboard has: the one that loads a covariate
# (on every page with a colour legend) and the explorer's, which saves a selection.
# ``ids`` is what the ids of its folder line, its list and its buttons start with.
_DIALOG_JS = r"""() => {
  var $ = function (id) { return document.getElementById(id); };
  var clean = function (el) {
    return el ? (el.textContent || '').replace(/\s+/g, ' ').trim() : '';
  };
  var shown = function (el) {
    return !!(el && !el.hidden && el.getClientRects().length);
  };
  var open = null;
  [['covariate', 'covariate-pkl-browser-panel', 'covariate-pkl'],
   ['save', 'sel-file-browser-panel', 'sel-fb']].forEach(function (d) {
    if (!shown($(d[1]))) return;
    var list = $(d[2] + '-list');
    var rows = Array.from(list.querySelectorAll('li')).map(clean);
    open = {
      kind: d[0],
      ids: d[2],
      folder: clean($(d[2] + '-path')),
      entries: Array.from(list.querySelectorAll('.fb-name'))
        .map(function (name) { return name.textContent; }),
      listed: rows.length > 0
        && !rows.some(function (row) { return /^Loading/.test(row); }),
      says: d[0] === 'covariate' ? clean($('covariate-pkl-status')) : '',
      name: d[0] === 'save' ? $('sel-fb-save-name').value : null
    };
  });
  return open;
}"""

#: For a page's ``STATE_JS``: the covariate dialog as its user reads it, ``null`` while
#: it is closed.
COVARIATE_DIALOG_STATE_JS = f"""(function () {{
  var d = ({_DIALOG_JS})();
  return d && d.kind === 'covariate'
    ? {{ folder: d.folder, entries: d.entries, says: d.says }} : null;
}})()"""


class FileDialog:
    """The dialog that lists a folder of the server: folders to walk, files to pick.

    A page with a colour legend has one that loads a covariate from a ``.pkl`` file;
    the explorer has a second, which saves a selection. The actions are for whichever
    is open.
    """

    #: The id of the colour menu whose last entry opens the covariate dialog; ``None``
    #: on a page that has a button for it instead.
    colour_menu: str | None = "sc"

    def open_covariate_dialog(self) -> None:
        """Ask to load a covariate from a ``.pkl`` file: the dialog opens on a folder
        of the server."""
        if self.colour_menu:
            self.choose(self.colour_menu, LOAD_FROM_FILE)
        else:
            self.click(".cryo-covariate-pkl-pair-btn")
        self._wait_listed("covariate")

    def open_folder(self, name: str) -> None:
        kind = self._dialog()["kind"]
        self._entry(name).click()
        self._wait_dialog(f"d && d.folder.endsWith({json.dumps('/' + name)})")
        self._wait_listed(kind)

    def go_up(self) -> None:
        dialog = self._dialog()
        self.click(f"#{dialog['ids']}-up")
        self._wait_dialog(f"d && d.folder !== {json.dumps(dialog['folder'])}")
        self._wait_listed(dialog["kind"])

    def pick_file(self, name: str) -> str:
        """Click a file listed in the dialog.

        The save dialog takes the file's name for the one to write. The covariate
        dialog loads the file: this returns what the dialog says when it refuses it,
        and ``""`` when it was loaded and the dialog has closed.
        """
        if self._dialog()["kind"] == "save":
            self._entry(name).click()
            self._wait_dialog(f"d && d.name === {json.dumps(name)}")
            return ""

        def pick() -> None:
            self._entry(name).click()
            self._wait_dialog(
                "d === null || (d.says !== '' && !/^Loading/.test(d.says))"
            )

        self._file_picked_by(pick)
        dialog = self._dialog()
        return dialog["says"] if dialog else ""

    def _file_picked_by(self, pick) -> None:
        """Do ``pick``, after which the covariate file is loaded or refused, and wait
        for what the page does with a covariate it has loaded: its driver says."""
        pick()

    def close_dialog(self, *, with_escape: bool = False) -> None:
        if with_escape:
            self.page.keyboard.press("Escape")
        else:
            self.click(f"#{self._dialog()['ids']}-cancel")
        self._wait_dialog("d === null")

    def _dialog(self) -> dict | None:
        return self.page.evaluate(_DIALOG_JS)

    def _entry(self, name: str):
        rows = self.page.locator(f"#{self._dialog()['ids']}-list li")
        return rows.filter(has=self.page.get_by_text(name, exact=True))

    def _wait_dialog(self, condition: str) -> None:
        """Wait until ``condition`` holds, a JavaScript expression over the open
        dialog ``d`` (``null`` when none is)."""
        self.wait_until(f"() => {{ var d = ({_DIALOG_JS})(); return {condition}; }}")

    def _wait_listed(self, kind: str) -> None:
        """The dialog of this kind is open and shows the entries of its folder."""
        self._wait_dialog(f"d && d.kind === '{kind}' && d.listed && d.folder !== ''")


# ---------------------------------------------------------------------------
# A plot that goes on drawing after the server has answered
# ---------------------------------------------------------------------------

# Every request the page makes of Plotly is noted from before the page's own script
# runs (the library is wrapped at the moment the page defines it), and so is every round
# of re-applying a pinned 3-D view. ``scene_rebuilds`` is kept here for the 3-D pages,
# whose driver counts the full rebuilds of their scene in it.
_WATCH_PLOT_JS = """(() => {
  var plotly, pinning;
  var watch = window.__plotWatch = { last: 0, pending: 0, scene_rebuilds: 0 };
  var began = function () { watch.pending++; watch.last = performance.now(); };
  var ended = function () { watch.pending--; watch.last = performance.now(); };
  var wrap = function (owner, name) {
    var fn = owner && owner[name];
    if (typeof fn !== 'function' || fn.__watched) return;
    owner[name] = function () {
      var out;
      began();
      try { out = fn.apply(this, arguments); } catch (err) { ended(); throw err; }
      if (out && typeof out.then === 'function') out.then(ended, ended); else ended();
      return out;
    };
    owner[name].__watched = true;
  };
  Object.defineProperty(window, 'Plotly', {
    configurable: true,
    get: function () { return plotly; },
    set: function (lib) {
      plotly = lib;
      ['newPlot', 'react', 'restyle', 'relayout', 'update', 'addTraces', 'deleteTraces']
        .forEach(function (name) { wrap(lib, name); });
      wrap(lib && lib.Plots, 'resize');
    }
  });
  Object.defineProperty(window, 'CryoPlotlyScatter3dScene', {
    configurable: true,
    get: function () { return pinning; },
    set: function (module) {
      pinning = module;
      var enforce = module.scheduleEnforceCamera;
      module.scheduleEnforceCamera = function (gd, snap, onDone) {
        began();
        return enforce.call(this, gd, snap, function () {
          ended();
          if (typeof onDone === 'function') onDone();
        });
      };
    }
  });
})()"""

_PLOT_AT_REST_JS = """(quiet) => {
  var watch = window.__plotWatch;
  var owed = window.CryoPagePending;
  if (owed && owed.count()) watch.last = performance.now();
  return watch.pending === 0 && performance.now() - watch.last >= quiet;
}"""


class PlotWatch:
    """A page whose plot tells when it is at rest, for a driver's ``settle``.

    This is a wait: is anything being asked of the plot, or was it a moment ago? The
    explorer's count of the draws of its scatter and the 3-D pages' count of the
    rebuilds of their scene are numbers that journeys compare, taken in other places
    (see ``ExplorerPage.count_draws`` and ``Latent3dPage``); neither can stand in for
    the other, or for this.
    """

    def __init__(self, page, base_url: str, *, timeout_ms: int = 30_000) -> None:
        super().__init__(page, base_url, timeout_ms=timeout_ms)
        page.add_init_script(_WATCH_PLOT_JS)

    @contextmanager
    def _plot_at_rest(self, quiet_ms: int):
        """After the block, wait until nothing is being asked of the plot and nothing
        has been for ``quiet_ms``, counted from before the block at the earliest."""
        self.page.evaluate("() => { window.__plotWatch.last = performance.now(); }")
        yield
        self.wait_until(_PLOT_AT_REST_JS, quiet_ms)


# ---------------------------------------------------------------------------
# A plot that a test needs to stay drawn by WebGL
# ---------------------------------------------------------------------------

#: Browsers found to lose the WebGL of a plot, by the plot's id. They do not get it
#: back, so a later page of such a browser need not be opened to find out.
_WITHOUT_WEBGL: dict[str, list] = {}


class NeedsWebGL:
    """A plot drawn by WebGL, for the tests that need it to stay drawn.

    The tests' software renderer loses a plot's WebGL context after the first draws
    and does not get it back; the plot then neither redraws nor answers the pointer. A
    test of what needs either opens the page with ``open_with_webgl()``. A driver says
    how to tell (``_webgl_alive``) and what goes unchecked without (``without_webgl``).
    """

    #: The reason given for the skip.
    without_webgl = ""

    def _webgl_alive(self) -> bool:
        raise NotImplementedError

    def open_with_webgl(self):
        """Open the page for a test that needs the plot's WebGL to last: it is
        skipped, or fails where WebGL is required, in a browser that loses it."""
        self._skip_if_known_without_webgl()
        self.open()
        self.require_webgl()
        return self

    def require_webgl(self) -> None:
        if not self._webgl_alive():
            browsers = _WITHOUT_WEBGL.setdefault(self.plot_id, [])
            browsers.append(self.page.context.browser)
            self._skip_if_known_without_webgl()

    def _skip_if_known_without_webgl(self) -> None:
        if self.page.context.browser in _WITHOUT_WEBGL.get(self.plot_id, ()):
            skip_where_software_webgl_lets_go(self.without_webgl)
