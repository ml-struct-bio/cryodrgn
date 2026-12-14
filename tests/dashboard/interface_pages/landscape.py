"""The volume landscape page, and the volume panel it shares with the 3-D landscape page.

``VolumeLandscapePage`` drives ``/landscape-volpca``: a 2-D plot with one point per sketched
volume, a selection made on it, and a panel that shows the selected volumes as animations.
The 3-D landscape page has the same selection and the same panel beside its plot, so the
actions and the state of that part are in ``VolumePanel``, which both drivers use.

The animations are ChimeraX renders. ``stand_in_volume_renders`` (in
``tests/dashboard/stand_ins.py``) replaces ChimeraX by renders that only name their
volume, so a test can tell which volumes a panel was given.
"""

from __future__ import annotations

import base64

from tests.dashboard.conftest import decode_plotly_figure
from tests.dashboard.interface_pages import DashboardPage
from tests.dashboard.interface_pages.controls import NeedsWebGL, PlotWatch

_PANEL_STATE_JS = r"""(function () {
  var $ = function (id) { return document.getElementById('PREFIX-' + id); };
  var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
  var shown = function (el) { return !!(el && !el.hidden && el.getClientRects().length); };
  var mode = document.querySelector('input[name="PREFIX-gif-mode"]:checked');
  var random = $('random-sel'), frames = $('gif-frames');
  var turn = document.querySelector('[data-PREFIX-view-axis]');
  var busy = document.getElementById('l3dva-preview-anim-overlay');
  return {
    summary: clean($('sel-summary').textContent),
    selected: Array.from(document.querySelectorAll('#PREFIX-sel-indices-list li'))
      .map(function (li) {
        var parts = /^(\d+) \((.*)\)$/.exec(clean(li.textContent));
        return parts ? { volume: Number(parts[1]), letter: parts[2] } : clean(li.textContent);
      }),
    random: { label: clean(random.textContent), offered: !random.disabled },
    animation: mode ? mode.value : null,
    says: clean($('animate-status').textContent),
    rendering: shown($('animate-progress'))
      || !!(busy && busy.classList.contains('l3dva-preview-anim-overlay--show')),
    previews: document.querySelectorAll('#PREFIX-preview-grid figure').length,
    frames: shown(frames) ? Number(frames.value) : null,
    view_matrix: $('view-matrix-input').value,
    can_turn: !!(turn && !turn.disabled),
    can_save: !$('save-gif').disabled
  };
})()"""

_PREVIEWS_JS = r"""(prefix) => {
  var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
  var said = function (el) { return el && !el.hidden ? clean(el.textContent) : null; };
  return Array.from(document.querySelectorAll('#' + prefix + '-preview-grid figure'))
    .map(function (figure) {
      return {
        letter: said(figure.querySelector(
          '.volsketch-gif-overlay:not(.volsketch-gif-overlay--cov)')),
        covariate: said(figure.querySelector('.volsketch-gif-overlay--cov')),
        image: figure.querySelector('img').getAttribute('src')
      };
    });
}"""

_GENERATE_API = "/api/landscape_volpca/generate_animations"


def circled(letters: str) -> str:
    """A volume's letter as it is drawn on the volume's own particle: in a circle."""
    return "".join(
        chr(0x24B6 + ord(c) - ord("A")) if "A" <= c <= "Z" else c for c in letters
    )


def uncircled(letters: str) -> str:
    return "".join(
        chr(ord(c) - 0x24B6 + ord("A")) if 0x24B6 <= ord(c) <= 0x24CF else c
        for c in letters
    )


def panel_state_js(prefix: str) -> str:
    """JavaScript for the state of the panel whose element ids start with ``prefix``."""
    return _PANEL_STATE_JS.replace("PREFIX", prefix)


class VolumePanel:
    """The selection of sketched volumes and the animations of them, on either page.

    ``panel`` is the prefix of the panel's element ids.
    """

    panel = "volsketch"

    def _in_panel(self, name: str) -> str:
        return f"#{self.panel}-{name}"

    def choose_random_volumes(self) -> None:
        self.click(self._in_panel("random-sel"))
        self.settle()

    def clear_volumes(self) -> None:
        self.click(self._in_panel("clear-sel"))
        self.settle()

    def choose_animation(self, mode: str) -> None:
        """``cycle``, ``rotate`` or ``disabled``, by its label as a user presses it."""
        self.click(f'label[for="{self.panel}-mode-{mode}"]')

    def turn_view(self, axis: str, degrees: float | None = None) -> None:
        """Press Rotate X, Y or Z (after typing ``degrees``, when given)."""
        if degrees is not None:
            self.page.fill(self._in_panel("view-rotate-angle"), str(degrees))
        self.click(f'[data-{self.panel}-view-axis="{axis}"]')

    def apply_view_matrix(self, text: str) -> None:
        self.page.fill(self._in_panel("view-matrix-input"), text)
        self.click(self._in_panel("view-matrix-apply"))

    def animated(self, act) -> dict:
        """Do ``act`` and wait for the animations it makes the server render.

        The page asks for them a moment after the change that calls for them. Returns
        what it asked for and what the server replied.
        """
        with self.page.expect_response(
            lambda reply: reply.url.endswith(_GENERATE_API), timeout=self.timeout_ms
        ) as answered:
            act()
        reply = answered.value
        self.wait_panel(
            "!s.rendering && s.says !== '' && !/^(Rendering|Re-rendering)/.test(s.says)"
        )
        return {"asked": reply.request.post_data_json, "reply": reply.json()}

    def wait_panel(self, condition: str) -> None:
        """Wait until ``condition``, a JavaScript expression over the panel's state
        ``s``, holds."""
        self.wait_until(
            f"() => {{ var s = {panel_state_js(self.panel)}; return {condition}; }}"
        )

    def previews(self) -> list[dict]:
        """What each preview shows: its letter, its covariate badge and its GIF."""
        shown = self.page.evaluate(_PREVIEWS_JS, self.panel)
        for preview in shown:
            preview["gif"] = base64.b64decode(preview.pop("image").split(",", 1)[1])
        return shown

    def preview_letters(self, count: int) -> list[str]:
        """A cycle preview names the volume on screen by its letter. Watch it play
        until it has shown ``count`` different letters, and return them in order."""
        seen = self.page.wait_for_function(
            """([prefix, count]) => {
              var badge = document.querySelector('#' + prefix
                + '-preview-grid .volsketch-gif-overlay:not(.volsketch-gif-overlay--cov)');
              var seen = window.__previewLetters || (window.__previewLetters = []);
              var letter = badge && !badge.hidden ? badge.textContent.trim() : '';
              if (letter && seen.indexOf(letter) < 0) seen.push(letter);
              return seen.length >= count ? seen : false;
            }""",
            arg=[self.panel, count],
            timeout=self.timeout_ms,
        ).json_value()
        self.page.evaluate("() => { window.__previewLetters = []; }")
        return seen

    def save_animations(self, folder: str | None = "") -> str:
        """Press Save and answer the question for a folder (``None``: cancel it).

        Returns what the panel then says.
        """
        with self.answering(folder):
            self.click(self._in_panel("save-gif"))
            self.settle()
        return self.text(self._in_panel("animate-status"))


# -- the volume landscape page ----------------------------------------------------------

_STATE_JS = r"""() => {
  var $ = function (id) { return document.getElementById(id); };
  var clean = function (s) { return String(s || '').replace(/\s+/g, ' ').trim(); };
  var P = window.CryoPlotlyArrays;
  var gd = $('volsketch');
  var base = (gd && gd.data && gd.data[0]) || null;
  var letters = ((gd && gd.data) || []).filter(function (t) {
    return t.name === 'cdrgnVolSelectionOverlay';
  })[0];
  var layout = (gd && gd._fullLayout) || {};
  var title = function (axis) { return axis && axis.title ? clean(axis.title.text) : ''; };
  var option = function (o) { return { value: o.value, label: clean(o.textContent) }; };
  var colours = Array.from($('volsketch-color').options);
  var dim = base && base.unselected && base.unselected.marker;
  return {
    x: $('volsketch-pcx').value,
    y: $('volsketch-pcy').value,
    axes_offered: Array.from($('volsketch-pcx').options).map(option),
    colour: $('volsketch-color').value,
    colours_offered: colours.filter(function (o) { return !o.disabled; }).map(option),
    colours_unavailable: colours.filter(function (o) { return o.disabled; })
      .map(function (o) { return o.value; }),
    status: clean($('volsketch-plot-status').textContent),
    plot: !base ? null : {
      volumes: P.slice(base.ids).map(Number),
      titles: [title(layout.xaxis), title(layout.yaxis)],
      letters: letters ? P.length(letters.x) : 0,
      others_dimmed: !!(dim && dim.opacity < base.marker.opacity)
    },
    volumes: PANEL
  };
}"""

_POINTS_JS = """() => {
  var P = window.CryoPlotlyArrays;
  var gd = document.getElementById('volsketch');
  var base = gd.data[0];
  var overlay = gd.data.filter(function (t) { return t.name === 'cdrgnVolSelectionOverlay'; })[0];
  var letters = {};
  for (var k = 0; overlay && k < P.length(overlay.x); k++) {
    letters[[P.valueAt(overlay.x, k), P.valueAt(overlay.y, k)].join(',')] =
      P.valueAt(overlay.text, k);
  }
  var colour = base.marker.color;
  var picked = Array.isArray(base.selectedpoints) ? base.selectedpoints : [];
  return P.slice(base.ids).map(function (id, i) {
    var x = P.valueAt(base.x, i), y = P.valueAt(base.y, i);
    return {
      volume: Number(id),
      x: x,
      y: y,
      colour: P.isArray(colour) ? P.valueAt(colour, i) : colour,
      highlighted: picked.indexOf(i) >= 0,
      letter: letters[[x, y].join(',')] || null
    };
  });
}"""

# Where the point of each volume is on the screen.
_PLACES_JS = """() => {
  var P = window.CryoPlotlyArrays;
  var gd = document.getElementById('volsketch');
  var rect = gd.getBoundingClientRect();
  var xa = gd._fullLayout.xaxis, ya = gd._fullLayout.yaxis;
  var base = gd.data[0];
  var places = {};
  P.slice(base.ids).forEach(function (id, i) {
    places[id] = [rect.left + xa._offset + xa.l2p(P.valueAt(base.x, i)),
                  rect.top + ya._offset + ya.l2p(P.valueAt(base.y, i))];
  });
  return places;
}"""

_WEBGL_ALIVE_JS = """() => {
  var layers = [];
  document.getElementById('volsketch')._fullLayout._glcanvas.each(function (d) {
    if (d.key !== 'pickLayer') layers.push(!!(d.regl && !d.regl._gl.isContextLost()));
  });
  return layers.length > 0 && layers.every(Boolean);
}"""


class VolumeLandscapePage(VolumePanel, NeedsWebGL, PlotWatch, DashboardPage):
    """``/landscape-volpca``: every action waits until the plot has caught up."""

    path = "/landscape-volpca"
    plot_id = "volsketch"
    panel = "volsketch"
    STATE_JS = _STATE_JS.replace("PANEL", panel_state_js("volsketch"))
    # For a test that points at the plot, clicks it or drags on it: the tests' software
    # renderer lets the plot's WebGL layers go, and the plot then does not answer.
    without_webgl = (
        "the volume plot lost its WebGL context in this browser, so it does not "
        "answer the pointer"
    )

    def settle(self, quiet_ms: int = 100) -> None:
        """Nothing in flight, nothing the page has scheduled still to do (a lasso is
        acted on a moment after it is let go), and nothing asked of the plot for
        ``quiet_ms`` from now."""
        with self._plot_at_rest(quiet_ms):
            super().settle()

    def _webgl_alive(self) -> bool:
        return self.page.evaluate(_WEBGL_ALIVE_JS)

    # -- what the user sees -----------------------------------------------------------

    def points(self) -> list[dict]:
        """One entry per sketched volume: where its point is, the colour of the point,
        whether it is highlighted, and the letter drawn on it."""
        return self.page.evaluate(_POINTS_JS)

    def label_on(self, volume: int) -> str:
        """Point at a volume and read the label that appears on it."""
        x, y = self.page.evaluate(_PLACES_JS)[str(volume)]
        self.page.mouse.move(5, 5)
        self.wait_until("() => !document.querySelector('#volsketch .hovertext')")
        self.page.mouse.move(x - 4, y - 4)
        self.page.mouse.move(x, y, steps=3)
        self.require_webgl()
        self.wait_until("() => !!document.querySelector('#volsketch .hovertext')")
        return self.text("#volsketch .hovertext")

    def server_points(self, **asked) -> list[dict]:
        """What the scatter route returns for the axes and the colour the menus show
        (``asked`` overrides one: ``color="labels"``)."""
        s = self.state()
        reply = self.page.request.get(
            self.base_url + "/api/landscape_volpca/scatter",
            params={"axis_x": s["x"], "axis_y": s["y"], "color": s["colour"], **asked},
        )
        assert reply.ok, reply.text()
        trace = decode_plotly_figure(reply.json())["data"][0]
        colour = trace["marker"]["color"]
        return [
            {
                "volume": int(volume),
                "x": trace["x"][i],
                "y": trace["y"][i],
                "colour": colour[i] if isinstance(colour, list) else colour,
            }
            for i, volume in enumerate(trace["ids"])
        ]

    # -- what the user does -----------------------------------------------------------

    def choose_x(self, axis: str) -> None:
        self.choose("volsketch-pcx", axis)
        self.settle()

    def choose_y(self, axis: str) -> None:
        self.choose("volsketch-pcy", axis)
        self.settle()

    def choose_colour(self, column: str) -> None:
        self.choose("volsketch-color", column)
        self.settle()

    def double_click_volume(self, volume: int) -> None:
        """Double-click the point of a volume: it joins or leaves the selection.

        The page ignores a lasso for a second after a double click (Plotly reports the
        click as a selection of its own), so this returns only after that second.
        """
        x, y = self.page.evaluate(_PLACES_JS)[str(volume)]
        self.page.mouse.move(x, y)
        self.page.mouse.dblclick(x, y)
        self.settle(quiet_ms=1000)
        self.require_webgl()

    def lasso(self, volumes: list[int], margin: float = 25) -> None:
        """Draw a lasso around the points of ``volumes`` and of no other volume."""
        places = self.page.evaluate(_PLACES_JS)
        inside = [places[str(v)] for v in volumes]
        left = min(x for x, _ in inside) - margin
        right = max(x for x, _ in inside) + margin
        top = min(y for _, y in inside) - margin
        bottom = max(y for _, y in inside) + margin
        caught = [
            int(v)
            for v, (x, y) in places.items()
            if left <= x <= right and top <= y <= bottom
        ]
        assert sorted(caught) == sorted(volumes), f"the lasso would catch {caught}"
        self.page.mouse.move(left, top)
        self.page.mouse.down()
        for x, y in ((right, top), (right, bottom), (left, bottom), (left, top + 3)):
            self.page.mouse.move(x, y, steps=6)
        self.page.mouse.up()
        self.settle()
        self.require_webgl()
