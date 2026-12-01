"""Can a real pointer reach every control the dashboard shows?

A button under another element, of no size, or outside an area that does not scroll
passes every test that calls its handler directly (``element.click()`` in the page, a
dispatched event), and still cannot be used. These tests look at each page as the
browser lays it out.
"""

import os
from urllib.parse import urlsplit

import pytest

from tests.dashboard.conftest import (
    BROWSER_ON_A_GPU_ENV,
    playwright_route_volume_viewer_render_stub,
)
from tests.dashboard.interface_pages import DashboardPage

# Every visible, enabled control with the point a click would land on, after scrolling
# it into view, and whether that point belongs to it. Radio buttons and checkboxes are
# judged by their label when they have one (several are drawn by their label and hidden
# themselves).
_CENSUS_JS = """() => {
  var out = [];
  var seen = new Set();
  var nodes = document.querySelectorAll(
    'button, input:not([type=hidden]), select, textarea, a[href], [role=button]');
  for (var i = 0; i < nodes.length; i++) {
    var el = nodes[i];
    var target = el;
    if (el.tagName === 'INPUT' && (el.type === 'radio' || el.type === 'checkbox')) {
      var lab = (el.id && document.querySelector('label[for="' + el.id + '"]'))
        || el.closest('label');
      if (lab) target = lab;
    }
    if (seen.has(target)) continue;
    seen.add(target);
    if (el.matches(':disabled') || target.closest('[aria-disabled="true"]')) continue;
    if (!target.checkVisibility({ checkVisibilityCSS: true, checkOpacity: false })) continue;
    var r0 = target.getBoundingClientRect();
    if (r0.width < 1 || r0.height < 1) continue;
    target.scrollIntoView({ block: 'center', inline: 'center' });
    var r = target.getBoundingClientRect();
    var x = r.left + r.width / 2, y = r.top + r.height / 2;
    var top = document.elementFromPoint(x, y);
    var ok = !!top && (target.contains(top) || top.contains(target)
      || (el !== target && el.contains(top)));
    var name = el.tagName.toLowerCase() + (el.id ? '#' + el.id : '')
      + (el.name ? '[name=' + el.name + ']' : '');
    var key = 'census-' + out.length;
    target.setAttribute('data-census', key);
    out.push({
      key: key, name: name, ok: ok,
      text: (target.textContent || el.value || '').replace(/\\s+/g, ' ').trim().slice(0, 40),
      under: top ? top.tagName.toLowerCase() + (top.id ? '#' + top.id : '')
        + (top.className && top.className.baseVal === undefined
            ? '.' + String(top.className).split(' ')[0] : '') : 'nothing (outside the window)'
    });
  }
  return out;
}"""

# No "rendering" overlay is left over a plot, and the browser has drawn two frames since.
_NOT_BUSY_JS = """() => !document.querySelector(
  '.cryo-plot-rendering-overlay--show:not(.cryo-plot-rendering-overlay--nonblocking)')"""
_LAID_OUT_JS = """() => new Promise(function (done) {
  requestAnimationFrame(function () { requestAnimationFrame(done); });
})"""

# Each page with the plot that tells it has loaded, where it has one.
PAGES = {
    "/": None,
    "/explorer": "scatter",
    "/pairplot": None,
    "/latent-3d": "latent3d",
    "/trajectory": "scatter",
    "/command-builder": None,
}
WINDOW_SIZES = ((1400, 900), (1280, 720))


@pytest.fixture(scope="class", params=PAGES)
def census(request, playwright_browser, dashboard_volumes_eligible_live_url):
    """One page of the dashboard, opened at each window size on a machine with a GPU (so
    that every page is the full one): the controls that no pointer reaches, how many
    were looked at, and the hosts the page asked for anything."""
    from playwright.sync_api import Error as PlaywrightError

    found = {"page": request.param, "unreachable": [], "counted": 0, "hosts": set()}
    on_a_gpu = os.environ.get(BROWSER_ON_A_GPU_ENV) == "1"
    for width, height in WINDOW_SIZES:
        context = playwright_browser.new_context(
            viewport={"width": width, "height": height}
        )
        page = context.new_page()
        page.on("request", lambda r: found["hosts"].add(urlsplit(r.url).netloc))
        # The tests have neither ChimeraX nor a GPU to render volumes with.
        playwright_route_volume_viewer_render_stub(page)
        driver = DashboardPage(page, dashboard_volumes_eligible_live_url)
        driver.plot_id = PAGES[request.param]
        try:
            driver.open(request.param)
            page.wait_for_load_state("load")
            driver.wait_until(_NOT_BUSY_JS)
            page.evaluate(_LAID_OUT_JS)
            controls = page.evaluate(_CENSUS_JS)
            found["counted"] += len(controls)
            for control in controls:
                # Without WebGL (the tests' software renderer loses it), Plotly lays a
                # "WebGL is not supported" box over a 3-D plot and its own toolbar. In
                # Chromium on a GPU every plot draws: nothing is excused there.
                if control["ok"] or (
                    control["under"].startswith("div.no-webgl") and not on_a_gpu
                ):
                    continue
                # The page judged from one scroll position. A trial click makes the
                # checks of a real one (visible, enabled, at rest, hit by the pointer)
                # and does not click.
                try:
                    page.locator(f'[data-census="{control["key"]}"]').click(
                        trial=True, timeout=2000
                    )
                except PlaywrightError:
                    found["unreachable"].append(
                        f'{width}x{height}: {control["name"]} "{control["text"]}" '
                        f'is under {control["under"]}'
                    )
            driver.settle()
        finally:
            context.close()
    found["dashboard"] = urlsplit(dashboard_volumes_eligible_live_url).netloc
    return found


@pytest.mark.browser
class TestEveryPageAsTheBrowserShowsIt:
    """Each page of the dashboard, at the size of a laptop screen and at a smaller."""

    def test_a_pointer_reaches_each_control(self, census) -> None:
        """Each visible, enabled control receives a click at its centre."""
        assert census["counted"] > 0, "the page showed no control at all"
        assert census["unreachable"] == []

    def test_everything_but_the_fonts_comes_from_the_dashboard(self, census) -> None:
        """Plotly and the scripts are served from the installed package: a node without
        internet access lacks the two web fonts and nothing else."""
        elsewhere = census["hosts"] - {census["dashboard"], ""}
        assert elsewhere <= {"fonts.googleapis.com", "fonts.gstatic.com"}
