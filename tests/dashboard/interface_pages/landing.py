"""The landing page, and the navigation bar that every dashboard page has.

``NavigationBar`` goes with any page driver: it reads the bar (run folder, training
command, epoch, the run's stamps) and switches run or epoch the way a user does, from
its menus. ``LandingPage`` adds the cards that lead to the other pages, and the reason
it gives when the run in use fails to load.
"""

from __future__ import annotations

from tests.dashboard.interface_pages import DashboardPage

_NAV_STATE_JS = """() => {
  var one = function (sel) { return document.querySelector(sel); };
  var all = function (sel) { return Array.from(document.querySelectorAll(sel)); };
  var text = function (el) {
    return el ? (el.textContent || '').replace(/\\s+/g, ' ').trim() : null;
  };
  var menu = one('#dash-workdir');
  var listed = all('.cryo-dash-set-workdir');
  var chosen = listed.filter(function (b) {
    return b.getAttribute('aria-selected') === 'true';
  })[0];
  var epochs = one('#dash-epoch');
  var command = one('.nav-cmd-multiline');
  var trained = one('.nav-epoch-runlog-version');
  var chimerax = one('#cryo-chimerax-setup-open');
  var dialog = one('#cryo-chimerax-modal');
  return {
    page: text(one('.nav-page-title')),
    version: text(one('.nav-brand-version')),
    runs: menu
      ? Array.from(menu.options).filter(function (o) { return o.value; }).map(text)
      : listed.map(text),
    run: menu
      ? (menu.value ? text(menu.selectedOptions[0]) : null)
      : text(chosen || null),
    command: all('.nav-cmd-line').map(text),
    command_tooltip: command ? command.getAttribute('title') : null,
    epochs: epochs
      ? Array.from(epochs.options).map(function (o) { return Number(o.value); })
      : [],
    epoch: epochs ? Number(epochs.value) : null,
    analysed: text(one('.nav-epoch-stamp')),
    trained_with: text(trained),
    trained_with_tooltip: trained ? trained.getAttribute('title') : null,
    kmeans: text(one('.nav-kmeans-row')),
    chimerax: chimerax ? chimerax.getAttribute('title') : null,
    chimerax_dialog: dialog && !dialog.hidden
      ? {
          path: one('#cryo-chimerax-path-input').value,
          message: text(one('#cryo-chimerax-modal-err'))
        }
      : null
  };
}"""

# ``innerText``: the notes break their lines with <br>, which a reader sees as a space.
_CARDS_JS = """() => {
  var text = function (el) {
    return el ? (el.innerText || '').replace(/\\s+/g, ' ').trim() : null;
  };
  var cards = {};
  document.querySelectorAll('.landing-card').forEach(function (card) {
    cards[text(card.querySelector('.landing-card-title'))] = {
      opens: card.matches('a[href]') ? card.getAttribute('href') : null,
      note: text(card.querySelector('.muted'))
    };
  });
  return cards;
}"""


class NavigationBar:
    """The bar at the top of a dashboard page, read and used as a user does."""

    #: The bar's contents; a page driver may make it part of its own ``STATE_JS``.
    STATE_JS = _NAV_STATE_JS

    def __init__(self, driver: DashboardPage) -> None:
        self.driver = driver
        self.page = driver.page

    @classmethod
    def of_open_page(cls, page, base_url: str, *, plot_id: str | None = None):
        """The bar of whichever page is open in ``page``, once that page has loaded.

        ``plot_id`` names the page's plot, if it has one: a switch then waits for it.
        """
        driver = DashboardPage(page, base_url)
        driver.plot_id = plot_id
        driver.wait_ready()
        return cls(driver)

    # -- what the user sees -----------------------------------------------------------

    def state(self) -> dict:
        """The bar's contents: ``runs`` offered and the ``run`` shown, ``command``
        lines, ``epochs`` offered and the ``epoch`` shown, the ``analysed`` and
        ``trained_with`` stamps, the ``page`` title, the ChimeraX button's tooltip
        (``chimerax``) and its dialog when open (``chimerax_dialog``)."""
        return self.page.evaluate(self.STATE_JS)

    # -- what the user does -----------------------------------------------------------

    def _pick_run(self, label: str) -> None:
        if self.page.locator("#dash-workdir").count():
            self.page.select_option("#dash-workdir", label=label)
        else:  # the landing page of a dashboard started on a parent folder lists them
            self.page.get_by_role("option", name=label, exact=True).click()

    def _reloads(self, act) -> None:
        """A switch that the server accepts: the page loads again, on the new data."""
        with self.page.expect_navigation(
            wait_until="domcontentloaded", timeout=self.driver.timeout_ms
        ):
            act()
        self.driver.wait_ready()

    def _refused(self, act) -> str:
        """A switch that fails: the message the page shows, once it has been closed.

        The alert is closed as soon as it opens, which can be before ``act`` returns: a
        click ends by asking the page whether it started a navigation, and a page does
        not answer while its alert is open.
        """
        with self.driver.answering("") as said:
            with self.page.expect_event("dialog", timeout=self.driver.timeout_ms):
                act()

        return said[0]

    def choose_run(self, label: str) -> None:
        """Pick a run folder by the name the bar shows for it."""
        self._reloads(lambda: self._pick_run(label))

    def choose_run_refused(self, label: str) -> str:
        return self._refused(lambda: self._pick_run(label))

    def choose_run_that_fails_to_load(self, label: str) -> LandingPage:
        """Pick a run folder whose run the server takes but cannot load: the page loads
        again as the landing page, which says why."""
        with self.page.expect_navigation(
            wait_until="domcontentloaded", timeout=self.driver.timeout_ms
        ):
            self._pick_run(label)
        landing = LandingPage(
            self.page, self.driver.base_url, timeout_ms=self.driver.timeout_ms
        )
        landing.wait_ready()

        return landing

    def choose_no_run(self) -> None:
        """Pick the menu's first entry, "No output folder"."""
        self._reloads(lambda: self.page.select_option("#dash-workdir", ""))

    def choose_epoch(self, epoch: int) -> None:
        self._reloads(lambda: self.page.select_option("#dash-epoch", str(epoch)))

    def choose_epoch_refused(self, epoch: int) -> str:
        return self._refused(lambda: self.page.select_option("#dash-epoch", str(epoch)))

    def go_home(self) -> None:
        """Click the cryoDRGN logo."""
        with self.page.expect_navigation(
            wait_until="domcontentloaded", timeout=self.driver.timeout_ms
        ):
            self.page.click(".nav-brand-link")

    # -- the ChimeraX installation dialog ---------------------------------------------

    def open_chimerax_dialog(self) -> None:
        self.page.click("#cryo-chimerax-setup-open")

    def type_chimerax_path(self, path: str) -> None:
        self.page.fill("#cryo-chimerax-path-input", path)

    def save_chimerax_path(self, *, accepted: bool) -> None:
        """Press Save. An accepted path reloads the page; a refused one shows why."""
        if accepted:
            self._reloads(lambda: self.page.click("#cryo-chimerax-save"))
        else:
            self.page.click("#cryo-chimerax-save")
            self.driver.wait_until(
                "() => document.getElementById('cryo-chimerax-modal-err')"
                ".textContent.trim() !== ''"
            )

    def clear_chimerax_path(self) -> None:
        self._reloads(lambda: self.page.click("#cryo-chimerax-clear"))

    def close_chimerax_dialog(self, how: str = "cancel") -> None:
        """Close with the Cancel button, the Escape key, or a click beside it."""
        if how == "escape":
            self.page.keyboard.press("Escape")
        elif how == "outside":
            self.page.mouse.click(5, 5)
        else:
            self.page.click("#cryo-chimerax-cancel")


class LandingPage(DashboardPage):
    """The page the dashboard opens on: one card per page, active or not."""

    path = "/"
    #: ``nav`` (see ``NavigationBar.state``) and ``cards``: per title, the address the
    #: card ``opens`` (``None`` when inactive) and the ``note`` an inactive card shows.
    STATE_JS = f"() => ({{ nav: ({_NAV_STATE_JS})(), cards: ({_CARDS_JS})() }})"
    # How many of the web-font stylesheets the page applies.
    _WEB_FONTS_IN_USE_JS = """Array.from(document.styleSheets).filter(function (sheet) {
      return /fonts\\.googleapis\\.com/.test(sheet.href || '')
        && sheet.media.mediaText !== 'print';
    }).length"""
    # Whether every picture of the page (the cards' thumbnails, the logo) has arrived,
    # or failed to.
    _PICTURES_IN_JS = """() => Array.from(document.images).every(function (img) {
      return img.complete;
    })"""

    def __init__(self, page, base_url: str, **kwargs) -> None:
        super().__init__(page, base_url, **kwargs)
        self.nav = NavigationBar(self)

    def wait_ready(self) -> None:
        """The page's requests have come to rest and its pictures are in: ``settle``
        sees only the ``/api/`` requests, and the pictures are the last thing the page
        asks for. A picture still on its way when the server stops is a failed request.
        """
        super().wait_ready()
        self.wait_until(self._PICTURES_IN_JS)

    def web_fonts_in_use(self) -> int:
        """How many of the font stylesheets the page asks the internet for apply."""
        return self.page.evaluate(self._WEB_FONTS_IN_USE_JS)

    def wait_for_web_fonts(self, count: int) -> None:
        self.wait_until(f"() => {self._WEB_FONTS_IN_USE_JS} === {count}")

    def active_cards(self) -> dict:
        """Title and address of the cards a user can open."""
        cards = self.state()["cards"]
        return {title: c["opens"] for title, c in cards.items() if c["opens"]}

    def run_error(self) -> str | None:
        """The reason the page gives for the run in use failing to load, or None when
        it gives none."""
        return self.page.evaluate(
            "() => { var reason = document.querySelector('.landing-run-error-reason');"
            " return reason ? reason.textContent : null; }"
        )

    def open_card(self, title: str) -> None:
        """Click a card's title; the page it leads to starts loading."""
        with self.page.expect_navigation(
            wait_until="domcontentloaded", timeout=self.timeout_ms
        ):
            self.page.locator("a.landing-card-link").filter(
                has=self.page.get_by_role("heading", name=title, exact=True)
            ).locator(".landing-card-title").click()
