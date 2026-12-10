"""Dashboard pages as a user has them in front of them.

A driver wraps one Playwright page. Its methods are a user's actions (choose a colour, drag
a region, press a button), and ``state()`` returns what the user then sees, as plain data read
from the document and from the plot. A journey test acts and then compares that state; it does
not reach into the page's variables or call its functions.

``DashboardPage`` holds what every page shares. Each page has its own module beside this one.
See ``tests/dashboard/README.md``.
"""

from __future__ import annotations

from contextlib import contextmanager

from tests.dashboard.browser_support import PageStuck, RequestActivity

#: A page the size of a laptop screen; the layouts are checked at this size.
VIEWPORT = {"width": 1400, "height": 900}

_PLOT_DRAWN_JS = """([plotId, minTraces]) => {
  var gd = document.getElementById(plotId);
  var P = window.CryoPlotlyArrays;
  if (!gd || !P || !gd.data || gd.data.length < minTraces) return false;
  return P.length(gd.data[0].x) > 0;
}"""

# Resolves two animation frames from now.
#: Nothing the page has scheduled is still to be done (``cryo_page_pending.js``).
PAGE_AT_REST_JS = (
    "() => !window.CryoPagePending || window.CryoPagePending.count() === 0"
)

_TWO_FRAMES_JS = """() => new Promise(function (done) {
  requestAnimationFrame(function () { requestAnimationFrame(done); });
})"""

# Resolves with whether the page's web fonts are in: no stylesheet is still on its way and
# no font file is loading. Looks again until then, for ``patience`` ms at most, by a timer:
# a browser that has stopped drawing frames still runs those.
_FONTS_IN_JS = """(patience) => new Promise(function (done) {
  var giveUpAt = performance.now() + patience;
  // The font stylesheets do not hold the page up (media="print" until they have
  // loaded). One is on its way until it is in use on the screen, or until the page
  // has loaded: the load event waits for every stylesheet, answered or refused.
  function sheetOnItsWay() {
    if (document.readyState === 'complete') return false;
    var links = document.querySelectorAll('link[rel~="stylesheet"]');
    return Array.prototype.some.call(links, function (link) {
      return !link.sheet || !matchMedia(link.media).matches;
    });
  }
  (function look() {
    // Asking for ``ready`` has the browser lay the page out, and with that ask for
    // the font files the text on the page needs.
    void document.fonts.ready;
    var fontsIn = !sheetOnItsWay() && document.fonts.status !== 'loading';
    if (fontsIn || performance.now() >= giveUpAt) return done(fontsIn);
    setTimeout(look, 20);
  })();
})"""

# Resolves with each visible button whose label the page has fitted to it
# (``cryo_button_autofit.js`` leaves its mark on those): its width, height and font size,
# once none of them has changed for ``frames`` frames in a row and for 300 ms (after a
# window resize the page waits 120 ms before it fits the labels again). Resolves with
# null when ``patience`` ms pass first, by a timer: a browser that has stopped drawing
# frames still runs those.
_BUTTONS_AT_REST_JS = """([frames, patience]) => new Promise(function (done) {
  function look() {
    var seen = {};
    Array.prototype.forEach.call(document.querySelectorAll('button'), function (b) {
      var label = (b.textContent || '').replace(/\\s+/g, ' ').trim();
      if (!label || !b.dataset.cryoFitButtonsLastFont) return;
      if (!b.checkVisibility({ checkVisibilityCSS: true })) return;
      var box = b.getBoundingClientRect();
      var name = b.id ? '#' + b.id : label;
      while (name in seen) name += ' (another)';
      seen[name] = [box.width, box.height, parseFloat(getComputedStyle(b).fontSize)]
        .map(function (px) { return Math.round(px * 10) / 10; });
    });
    return JSON.stringify(seen);
  }
  var last = look(), unchanged = 0, since = performance.now();
  setTimeout(function () { done(null); }, patience);
  (function nextFrame() {
    var now = look();
    if (now !== last) { last = now; unchanged = 0; since = performance.now(); }
    else unchanged += 1;
    if (unchanged >= frames && performance.now() - since >= 300) return done(JSON.parse(now));
    requestAnimationFrame(nextFrame);
  })();
})"""

_TRACE_JS = """([plotId, index, keys]) => {
  var gd = document.getElementById(plotId);
  var trace = gd && gd.data ? gd.data[index] : null;
  if (!trace) return null;
  var P = window.CryoPlotlyArrays;
  var list = function (key, v) {
    if (v == null) return null;
    if (key !== 'customdata') return Array.prototype.slice.call(P.slice(v));
    var n = P.length(v), rows = new Array(n);
    for (var i = 0; i < n; i++) rows[i] = Array.prototype.slice.call(P.rowAt(v, i));
    return rows;
  };
  var out = { type: trace.type || '', name: trace.name || '', mode: trace.mode || '' };
  keys.forEach(function (k) { out[k] = list(k, trace[k]); });
  return out;
}"""


class DashboardPage:
    """One dashboard page in a browser. Subclasses set ``path``, ``plot_id`` and ``STATE_JS``."""

    #: URL path of the page.
    path = "/"
    #: id of the page's Plotly graph, when it has one; ``open`` waits until it is drawn.
    plot_id: str | None = None
    #: JavaScript, ``() => ({...})``, returning what the user sees as JSON-able data.
    STATE_JS = "() => ({})"
    #: How long ``wait_for_fonts`` waits at most, in ms.
    FONT_PATIENCE_MS = 3_000

    def __init__(self, page, base_url: str, *, timeout_ms: int = 30_000) -> None:
        self.page = page
        self.base_url = base_url.rstrip("/")
        self.timeout_ms = timeout_ms
        # Created before the page loads, so every request of the page is seen.
        self.requests = RequestActivity(page)

    # -- getting there ---------------------------------------------------------------

    def open(self, path: str | None = None):
        """Go to the page and wait until a user could start using it."""
        self.page.goto(
            self.base_url + (path or self.path),
            wait_until="domcontentloaded",
            timeout=self.timeout_ms,
        )
        self.wait_ready()
        return self

    def wait_ready(self) -> None:
        """The plot is drawn and the page's requests have come to rest."""
        if self.plot_id:
            self.wait_for_plot()
        self.settle()

    def wait_for_plot(self, plot_id: str | None = None, *, min_traces: int = 1) -> None:
        self.page.wait_for_function(
            _PLOT_DRAWN_JS,
            arg=[plot_id or self.plot_id, min_traces],
            timeout=self.timeout_ms,
        )

    def settle(self, quiet_ms: int = 100) -> None:
        """Wait until the page has received whatever it asked the server for, and has
        done the work it scheduled (which may ask for more: then wait again).

        The page says what it has scheduled (``cryo_page_pending.js``), so ``quiet_ms``
        is only a margin, not a time long enough for that work."""
        for _ in range(50):
            self.requests.wait_until_quiet(quiet_ms, timeout_ms=self.timeout_ms)
            quiet_since = self.requests.last_change
            self.wait_until(PAGE_AT_REST_JS)
            if self.requests.last_change == quiet_since:
                return

        raise PageStuck("the page went on starting work and did not come to rest")

    def wait_until(self, condition_js: str, arg=None) -> None:
        """Wait for something the user would see; never sleep for a fixed time instead."""
        self.page.wait_for_function(condition_js, arg=arg, timeout=self.timeout_ms)

    def wait_state(self, condition: str) -> None:
        """Wait until ``condition`` holds, a JavaScript expression over the state ``s``
        (what ``STATE_JS`` returns): ``wait_state("s.legend === 'continuous'")``."""
        self.wait_until(f"() => {{ var s = ({self.STATE_JS})(); return {condition}; }}")

    def wait_drawn(self) -> None:
        """Wait two animation frames: what the page had queued for drawing is drawn."""
        self.page.evaluate(_TWO_FRAMES_JS)

    def wait_for_fonts(self) -> bool:
        """Wait until the page's web fonts are in, ``FONT_PATIENCE_MS`` at most; returns
        whether they are. For a driver method that reads where something is.

        A page is laid out in other fonts first and again when its own arrive, so a
        place read before that and one read after differ. They come from another host,
        late or never. They are in when no stylesheet of the page is still on its way
        and no font file its text needs is loading: at once, too, where the host
        refuses the browser. Fonts later than that are not waited for.
        """
        return self.page.evaluate(_FONTS_IN_JS, self.FONT_PATIENCE_MS)

    # -- what the user sees -----------------------------------------------------------

    def state(self) -> dict:
        return self.page.evaluate(self.STATE_JS)

    def buttons(self) -> dict:
        """Each visible button whose label the page fits to it, by its id or its
        label: its width, its height and the size of its label, in px, once the page
        has stopped changing any of them."""
        self.wait_for_fonts()
        found = self.page.evaluate(_BUTTONS_AT_REST_JS, [20, self.timeout_ms])
        if found is None:
            raise PageStuck("the page went on changing the sizes of its buttons")
        return {name: tuple(sizes) for name, sizes in found.items()}

    def text(self, selector: str) -> str:
        return (self.page.locator(selector).first.text_content() or "").strip()

    def is_shown(self, selector: str) -> bool:
        return self.page.locator(selector).first.is_visible()

    def trace(self, index: int = 0, *, keys=("x", "y"), plot_id: str | None = None):
        """One trace of the plot, its arrays decoded to lists (``None`` when absent)."""
        return self.page.evaluate(
            _TRACE_JS, [plot_id or self.plot_id, index, list(keys)]
        )

    # -- what the user does -----------------------------------------------------------

    def choose(self, select_id: str, value: str) -> None:
        """Pick an entry of a drop-down, as a user does (the page gets its change event)."""
        self.page.select_option(f"#{select_id}", value)

    def click(self, selector: str) -> None:
        self.page.locator(selector).first.click()

    def resize_window(self, width: int, height: int) -> None:
        """Give the window another size, as a user who drags its edge does."""
        self.page.set_viewport_size({"width": width, "height": height})

    @contextmanager
    def answering(self, text: str | None):
        """While the block runs, answer what the page asks in a browser prompt with
        ``text`` (``None``: cancel the prompt). Yields the questions it asked.

        The answer goes when the block ends: left waiting where the page asked nothing,
        it would be given to the next question, whatever that was.
        """
        asked: list[str] = []

        def answer(dialog) -> None:
            asked.append(dialog.message)
            if text is None:
                dialog.dismiss()
            else:
                dialog.accept(text)

        self.page.on("dialog", answer)
        try:
            yield asked
        finally:
            self.page.remove_listener("dialog", answer)
