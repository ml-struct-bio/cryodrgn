"""The command builder as a user has it: a form per cryoDRGN command and the command line.

The same driver serves the page of a running dashboard (``/command-builder``) and the
published static site, which lays the form out differently: its primary fields are always
on screen, and the other groups are cards a user opens one at a time.
"""

from __future__ import annotations

import json
import re
import shlex

from tests.dashboard.interface_pages import DashboardPage
from tests.dashboard.interface_pages.landing import NavigationBar

# One record per control of the chosen command's form, as a user reads it: the option named
# beside it, its short name, its unit, its tooltip, and what it holds. A set of radio buttons
# is one "choice"; ``--norm`` is two text fields named by the same option.
_FIELDS_JS = r"""() => {
  var panel = document.querySelector('.cmd-panel.cmd-panel--active');
  var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
  var shown = function (el) { return !!(el && el.getClientRects().length); };
  var text = function (el) { return clean(el && (el.innerText || el.textContent)); };
  var out = [], seen = {};
  panel.querySelectorAll('input').forEach(function (el) {
    var radio = el.type === 'radio', check = el.type === 'checkbox';
    var key = radio ? el.name : el.id;
    if (seen[key]) return;
    seen[key] = true;
    var label = radio
      ? el.closest('.choice-options').previousElementSibling
      : (check ? el.closest('label') : panel.querySelector('label[for="' + el.id + '"]'));
    var pair = !label && el.closest('.cmd-arg-norm2-inputs');
    if (pair) label = panel.querySelector('label[for="' + pair.querySelector('input').id + '"]');
    var code = label && label.querySelector('code');
    var name = label && label.querySelector('.cmd-arg-display-name');
    var row = el.closest('.cmd-arg-value-row');
    var group = el.closest(
      'fieldset, .cmd-group-card, .cmd-builder-primary-region, .cmd-builder-required-bar,' +
      ' .cmd-builder-tilt-region');
    var title = group && group.querySelector(
      'legend, .cmd-group-card-title, .cmd-builder-primary-region-title,' +
      ' .cmd-builder-required-heading, .cmd-builder-tilt-region-title');
    var field = {
      id: key,
      kind: radio ? 'choice' : (check ? 'check' : el.type),
      option: code ? clean(code.textContent) : '',
      label: clean(label && label.textContent),
      name: name ? clean(name.textContent) : '',
      unit: text(row && row.querySelector('.cmd-arg-unit')),
      help: el.title || '',
      group: text(title),
      shown: shown(el),
      disabled: el.disabled
    };
    if (radio) {
      var all = Array.from(panel.querySelectorAll('input[name="' + el.name + '"]'));
      field.choices = all.map(function (r) { return r.value; });
      field.value = (all.filter(function (r) { return r.checked; })[0] || {}).value;
    } else if (check) {
      field.value = el.checked;
    } else {
      field.value = el.value;
      field.default = el.placeholder;
    }
    out.push(field);
  });
  return out;
}"""

# Installs ``window.__reach``: whether a user can bring an option on screen by scrolling what
# scrolls (a box whose overflow is auto or scroll and that has something to scroll, and the
# page unless its overflow is hidden) and nothing else. Playwright's checks and clicks do not
# answer that: they scroll boxes whose overflow is hidden, and take a field those boxes cut
# off for visible. An option is on screen when its control(s) and the option name in its label
# lie inside the window and every box that clips them (at most 1.5 px or 2% cut off) and the
# middle of each is not covered.
_REACH_JS = r"""() => {
  if (window.__reach) return;
  var root = document.documentElement;
  var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
  var panel = function () { return document.querySelector('.cmd-panel.cmd-panel--active'); };
  function seen(el) {
    var r = el.getBoundingClientRect();
    var x0 = Math.max(r.left, 0), y0 = Math.max(r.top, 0);
    var x1 = Math.min(r.right, root.clientWidth), y1 = Math.min(r.bottom, root.clientHeight);
    for (var a = el.parentElement; a && a !== document.body; a = a.parentElement) {
      var s = getComputedStyle(a);
      if (s.overflowX === 'visible' && s.overflowY === 'visible') continue;
      var b = a.getBoundingClientRect(), left = b.left + a.clientLeft, top = b.top + a.clientTop;
      if (s.overflowX !== 'visible') { x0 = Math.max(x0, left); x1 = Math.min(x1, left + a.clientWidth); }
      if (s.overflowY !== 'visible') { y0 = Math.max(y0, top); y1 = Math.min(y1, top + a.clientHeight); }
    }
    var w = Math.max(0, x1 - x0), h = Math.max(0, y1 - y0);
    return {
      x: (x0 + x1) / 2, y: (y0 + y1) / 2, w: w, h: h,
      whole: r.width > 0 && r.height > 0 && r.width - w <= Math.max(1.5, 0.02 * r.width) &&
        r.height - h <= Math.max(1.5, 0.02 * r.height)
    };
  }
  function covers(near, at) {
    var hit = document.elementFromPoint(at.x, at.y);
    return !!hit && near.some(function (n) { return n && (n === hit || n.contains(hit)); });
  }
  function pageScrolls() {
    var se = document.scrollingElement, s = getComputedStyle(root);
    if (s.overflowY === 'visible') s = getComputedStyle(document.body);
    return !/hidden|clip/.test(s.overflowY) && se.scrollHeight > se.clientHeight + 1;
  }
  function scrollers(els) {  // innermost first
    var out = [];
    function add(box, axis) {
      if (!out.some(function (o) { return o.box === box && o.axis === axis; }))
        out.push({box: box, axis: axis});
    }
    els.forEach(function (el) {
      for (var a = el.parentElement; a && a !== document.body; a = a.parentElement) {
        var s = getComputedStyle(a);
        if (/auto|scroll/.test(s.overflowY) && a.scrollHeight > a.clientHeight + 1) add(a, 'y');
        if (/auto|scroll/.test(s.overflowX) && a.scrollWidth > a.clientWidth + 1) add(a, 'x');
      }
    });
    if (pageScrolls()) add(document.scrollingElement, 'y');
    return out;
  }
  function align(o, els, mode) {
    var y = o.axis === 'y', lo = Infinity, hi = -Infinity, w0 = 0, w1;
    els.forEach(function (el) {
      var r = el.getBoundingClientRect();
      lo = Math.min(lo, y ? r.top : r.left);
      hi = Math.max(hi, y ? r.bottom : r.right);
    });
    if (o.box === document.scrollingElement) {
      w1 = y ? root.clientHeight : root.clientWidth;
    } else {
      var b = o.box.getBoundingClientRect();
      w0 = y ? b.top + o.box.clientTop : b.left + o.box.clientLeft;
      w1 = w0 + (y ? o.box.clientHeight : o.box.clientWidth);
    }
    var by = mode === 'start' ? lo - w0 : mode === 'end' ? hi - w1 : (lo + hi - w0 - w1) / 2;
    if (y) o.box.scrollTop += by; else o.box.scrollLeft += by;
  }
  function bring(els, onScreen) {
    if (onScreen()) return true;
    var list = scrollers(els), modes = ['center', 'start', 'end'];
    for (var m = 0; m < modes.length; m++) {
      for (var pass = 0; pass < 2; pass++)
        list.forEach(function (o) { align(o, els, modes[m]); });
      if (onScreen()) return true;
    }
    return false;
  }
  function options(box) {  // as _FIELDS_JS reads them: a set of radio buttons is one
    var p = panel(), out = [], byName = {};
    box.querySelectorAll('input, select, textarea').forEach(function (el) {
      if (el.type === 'hidden' || !el.getClientRects().length) return;
      var radio = el.type === 'radio', check = el.type === 'checkbox';
      if (radio && byName[el.name]) { byName[el.name].controls.push(el); return; }
      var label = radio
        ? el.closest('.choice-options').previousElementSibling
        : (check ? el.closest('label') : p.querySelector('label[for="' + el.id + '"]'));
      var pair = !label && el.closest('.cmd-arg-norm2-inputs');
      if (pair) label = p.querySelector('label[for="' + pair.querySelector('input').id + '"]');
      var code = label && label.querySelector('code');
      var option = {controls: [el], label: label, code: code,
                    name: code ? clean(code.textContent) : (el.id || el.name)};
      if (radio) byName[el.name] = option;
      out.push(option);
    });
    return out;
  }
  function onScreen(option) {
    return option.controls.concat(option.code ? [option.code] : []).every(function (el) {
      var s = seen(el);
      return s.whole && covers([el, option.label, el.closest(
        '.cmd-arg-value-row, .check-line, .choice-line, .choice-options,' +
        ' .cmd-group-card-arg-slot, label')], s);
    });
  }
  window.__reach = {
    // The options of the open card (inCard), or of the form outside the cards, that a user
    // cannot bring on screen.
    missed: function (inCard) {
      var box = inCard ? panel().querySelector('.cmd-group-card--open .cmd-group-card-body')
        : panel();
      return options(box).filter(function (option) {
        if (!inCard && option.controls[0].closest('.cmd-group-card')) return false;
        var parts = option.controls.concat(option.code ? [option.code] : []);
        return !bring(parts, function () { return onScreen(option); });
      }).map(function (option) { return option.name; });
    },
    // Where to click the card titled ``title`` once a user has scrolled to it, or null.
    title: function (title) {
      var card = Array.from(panel().querySelectorAll('.cmd-group-card')).filter(function (c) {
        return clean(c.querySelector('.cmd-group-card-title').innerText) === title;
      })[0];
      var name = card.querySelector('.cmd-group-card-title');
      var trigger = card.querySelector('.cmd-group-card-trigger'), at = null;
      bring([name], function () {
        var s = seen(name);
        at = s.w > 0 && s.h > 0 && covers([trigger], s) ? [s.x, s.y] : null;
        return !!at;
      });
      return at;
    }
  };
}"""

_PLACEHOLDER = "…"  # the command box ends in an ellipsis until the page's script ran


def split_command(text: str) -> list[str]:
    """A command as the builder writes it, split the way a shell splits it."""
    return shlex.split(text.replace("\\\n", " "))


class CommandBuilderPage(DashboardPage):
    """``/command-builder`` of a dashboard, or the static site when ``path`` says so."""

    path = "/command-builder"

    STATE_JS = r"""() => {
      var $ = function (id) { return document.getElementById(id); };
      var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
      var shown = function (el) { return !!(el && !el.hidden && el.getClientRects().length); };
      var panel = document.querySelector('.cmd-panel.cmd-panel--active');
      var all = function (selector) { return Array.from(panel.querySelectorAll(selector)); };
      var out = $('cmd-out'), runs = $('dash-workdir');
      var hues = {};
      out.querySelectorAll('.cmd-seg[style]').forEach(function (seg) {
        hues[(/hsl\((\d+)/.exec(seg.getAttribute('style')) || [])[1]] = true;
      });
      var link = $('nav-manuscript-link'), about = $('nav-cmd-doc-text');
      var titles = function (cards) {
        return cards.map(function (card) {
          return clean(card.querySelector('.cmd-group-card-title').innerText);
        });
      };
      // The static site sizes its always-visible fields to their boxes ("fitting").
      var fitted = all(
        '.cmd-builder-primary-fields-fit, .cmd-builder-primary-region--dataset' +
        ' .cmd-builder-dataset-core');
      var scale = function (box) {
        return box.style.getPropertyValue('--gp-primary-field-scale');
      };
      return {
        command: $('cmd-type').value,
        commands: Array.from($('cmd-type').options).map(function (o) { return o.value; }),
        panels: Array.from(document.querySelectorAll('.cmd-panel')).filter(shown)
          .map(function (p) { return p.getAttribute('data-cmd'); }),
        text: out.textContent,
        coloured: $('cmd-colorize').getAttribute('aria-pressed') === 'true',
        hues: Object.keys(hues).length,
        run: runs ? runs.value : null,
        // the static site only
        about: about ? clean(about.textContent) : null,
        manuscript: !link ? null : !shown(link) ? 'none' : {
          link: link.getAttribute('href'),
          label: clean($('nav-manuscript-label').textContent)
        },
        cards: titles(all('.cmd-group-card')),
        open_card: titles(all('.cmd-group-card--open'))[0] || null,
        card_fields: all('.cmd-group-card-body input').filter(shown).length,
        sized: fitted.every(scale),
        field_scale: Math.min.apply(null, [1].concat(fitted.map(scale).map(Number))),
        cut_off: all(
          '.cmd-builder-primary-arg-cell .cryo-select-line, .cmd-builder-primary-arg-cell input'
        ).filter(function (el) { return shown(el) && el.scrollWidth > el.clientWidth + 1; })
          .map(function (el) { return el.id || clean(el.textContent); })
      };
    }"""

    def __init__(self, page, base_url: str, *, path: str | None = None, **kwargs):
        super().__init__(page, base_url, **kwargs)
        if path is not None:
            self.path = path
        #: The bar above the form: in a dashboard, a user picks the run there.
        self.nav = NavigationBar(self)

    def wait_ready(self) -> None:
        """The page's script has written the command; the form asks the server nothing."""
        self.wait_until(
            "(placeholder) => document.getElementById('cmd-out')"
            ".textContent.indexOf(placeholder) < 0",
            _PLACEHOLDER,
        )

    # -- what the user sees -----------------------------------------------------------

    def fields(self) -> list[dict]:
        """The controls of the chosen command's form, in reading order."""
        return self.page.evaluate(_FIELDS_JS)

    def argv(self) -> list[str]:
        """The command line on the page as a shell would split it."""
        return split_command(self.state()["text"])

    def value(self, field_id: str) -> str:
        return self.page.input_value(f"#{field_id}")

    def out_of_reach(self) -> dict[str, list[str]]:
        """The options of the chosen command a user cannot bring on screen (``_REACH_JS``),
        under ``"outside the cards"`` or the title of their card; the static site's cards
        are opened by a click where their title shows, and a card whose title cannot be
        reached is listed as ``["its title"]``. Leaves every card closed."""
        self.page.evaluate(_REACH_JS)
        missed_js = "(inCard) => window.__reach.missed(inCard)"
        missed = {"outside the cards": self.page.evaluate(missed_js, False)}
        for title in self.state()["cards"]:
            at = self.page.evaluate("(title) => window.__reach.title(title)", title)
            if at is None:
                missed[title] = ["its title"]
                continue
            self.page.mouse.click(*at)
            self.wait_state(f"s.open_card === {json.dumps(title)}")
            missed[title] = self.page.evaluate(missed_js, True)
            self.close_card("×")
            self.wait_state("s.open_card === null")
        return {where: names for where, names in missed.items() if names}

    # -- what the user does -----------------------------------------------------------

    def choose_command(self, command: str) -> None:
        """Pick a command in the menu; its form is there once the fields are sized."""
        self.choose("cmd-type", command)
        self.wait_state("s.sized")

    def set(self, field: dict, value) -> None:
        """Type into a field, tick or untick a box, or pick one of a set of choices."""
        if field["kind"] == "choice":
            self.page.check(f'input[name="{field["id"]}"][value="{value}"]')
        elif field["kind"] == "check":
            self.page.set_checked(f'#{field["id"]}', bool(value))
        else:
            self.fill(field["id"], value)

    def fill(self, field_id: str, value) -> None:
        self.page.fill(f"#{field_id}", str(value))

    def step_output_folder(self, by: int) -> None:
        """Press the ``+`` (``by=1``) or the ``−`` (``by=-1``) beside the output folder."""
        self.click(f'.cmd-panel--active .cmd-outdir-step[data-dir="{by}"]')

    def scale_batch_sizes(self, factor: str) -> None:
        """Press ``×2`` (``"2"``) or ``½`` (``"0.5"``); the static site has these."""
        self.click(f'.cmd-panel--active .cmd-batch-size-step[data-factor="{factor}"]')

    def colourize(self) -> None:
        self.click("#cmd-colorize")

    def copy(self, *, allowed: bool = True) -> dict:
        """Press Copy: what the page says, and what is then on the clipboard.

        ``allowed=False`` is a browser that keeps pages away from the clipboard.
        """
        context = self.page.context
        context.clear_permissions()
        if allowed:
            context.grant_permissions(
                ["clipboard-read", "clipboard-write"], origin=self.base_url
            )
        before = self.text("#cmd-copy-status")
        self.click("#cmd-copy")
        said = self.page.wait_for_function(
            "(before) => { var s = document.getElementById('cmd-copy-status').textContent;"
            " return s !== before && s; }",
            arg=before,
            timeout=self.timeout_ms,
        ).json_value()
        clipboard = (
            self.page.evaluate("navigator.clipboard.readText()") if allowed else None
        )
        return {"said": said, "clipboard": clipboard}

    def open_card(self, title: str) -> None:
        """Open a group of the static site's advanced parameters by its title; an open
        card stays open."""
        card = self._card(title)
        if "cmd-group-card--open" not in (card.get_attribute("class") or "").split():
            card.locator(".cmd-group-card-trigger").click()

    def close_card(self, how: str = "×") -> None:
        """Close the open card with its ``×``, or by pressing its title again."""
        button = "split-dismiss" if how == "×" else "trigger"
        self.click(f".cmd-panel--active .cmd-group-card--open .cmd-group-card-{button}")

    def resize(self, width: int, then: str) -> None:
        """Make the window ``width`` wide; ``then`` is the state to wait for."""
        size = self.page.viewport_size
        self.page.set_viewport_size({"width": width, "height": size["height"]})
        self.wait_state(then)

    def _card(self, title: str):
        named = re.compile(rf"^\s*{re.escape(title)}\s*$")
        return self.page.locator(".cmd-panel--active .cmd-group-card").filter(
            has=self.page.locator(".cmd-group-card-title", has_text=named)
        )
