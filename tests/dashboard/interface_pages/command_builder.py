"""The command builder as a user has it: a form per cryoDRGN command and the command line.

The same driver serves the page of a running dashboard (``/command-builder``) and the
published static site, which lays the form out differently: its primary fields are always
on screen, and the other groups are cards a user opens one at a time.
"""

from __future__ import annotations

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
      shown: shown(el)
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
        """Open a group of the static site's advanced parameters by its title."""
        self._card(title).locator(".cmd-group-card-trigger").click()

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
