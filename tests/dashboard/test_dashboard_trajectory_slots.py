"""The trajectory creator's bookkeeping script modules, run in a blank page.

``trajectory_volume_state.js`` and the modules around it (path mutations, session and
pipeline, direct-trace flags, the frame cache, the slider lock) keep track of which
slider slot holds which volume while a path is reordered, resampled and partly decoded,
while volumes arrive late and while the user drags its points. Most rules are tables,
inputs and expected slots side by side; the scenario scripts of ``tests/dashboard/js/`` close the
file.

The page that runs these modules is driven in ``test_dashboard_trajectory_page.py``,
``test_dashboard_trajectory_viewers.py``, ``test_dashboard_trajectory_order.py``,
``test_dashboard_trajectory_overlaps.py`` and ``test_dashboard_trajectory_no_pc1_volumes.py``;
the routes it asks are tested in ``test_dashboard_trajectory.py`` and
``test_dashboard_trajectory_decode.py``.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.dashboard.conftest import (
    dashboard_js_scenario_scripts,
    run_dashboard_js_scenario_script,
)

pytestmark = pytest.mark.dashboard


# ---------------------------------------------------------------------------
# Tables, in a blank page: which slider slot holds which volume
# ---------------------------------------------------------------------------

TRAJECTORY_JS_MODULES = (
    "trajectory_volume_state.js",
    "trajectory_volume_display.js",
    "trajectory_path.js",
    "trajectory_path_mutations.js",
    "trajectory_volume_pipeline.js",
    "trajectory_session.js",
    "trajectory_direct_trace_ui.js",
)

# ``cryoRunState(spec)`` lays a path, gives its slots what they hold, applies
# ``spec.ops`` (each the name of a method of the volume state and its arguments) and
# returns what the tables compare. The slots are the points of the path: those of
# ``spec.follow``, or a point for each of ``spec.ids`` (at the places ``spec.xy``)
# holding ``spec.vols`` and ``spec.imgs``. ``["lay", points]`` lays other points,
# ``["reverse"]`` turns them, and ``["list", ...]`` and ``["load", ...]`` lay the points
# of a list of the page's and give the list to the volume state (``listed``,
# ``loaded``); ``spec.particles`` names the particle a point of the direct tab's line
# decodes at each place ("x,y").
_VOLUME_STATE_JS = """
// The points of a path: each a point ({id, row, xy, waypoint}) or the id of one at xy.
function cryoPoints(points, xy) {
  return (points || []).map(function (p, i) {
    if (p && typeof p === "object") return p;
    var at = (xy || [])[i] || null;
    return { id: p == null ? null : p, row: null, xy: at, waypoint: false };
  });
}

// A session whose path has ``points`` (cryoPoints), the slots of its volume state, and
// lays others (``session.lay``). ``opts.store`` is the path's state (a new one unless
// given), ``opts.volumes`` the volume state, ``opts.particleAt`` the particle that a
// point of the direct tab's line decodes at a place, ``opts.hooks`` the page's hooks.
function cryoPathSession(points, xy, opts) {
  opts = opts || {};
  var store = opts.store || window.CryoTrajectoryPath.newState();
  var session = new window.CryoTrajectorySession({
    store: store,
    volumes: opts.volumes,
    hooks: Object.assign({
      drawnLineParticleRule: function () { return opts.particleAt || null; }
    }, opts.hooks || {})
  });
  session.lay = function (next, at) { store.points = cryoPoints(next, at); };
  session.points = function () { return (store.points || []).slice(); };
  if (points) session.lay(points, xy);
  return session;
}

function cryoRunState(spec) {
  var session = cryoPathSession(spec.follow || spec.ids || [], spec.xy, {
    particleAt: spec.particles
      ? function (xy) { return spec.particles[xy.join(",")]; }
      : null
  });
  var st = session.volumes();
  var ids = function () { return session.points().map(function (p) { return p.id; }); };
  if (!spec.follow) st.replaceSlots(ids(), spec.vols, spec.imgs);
  (spec.stale || []).forEach(function (i) { st.markStale(i); });
  (spec.detached || []).forEach(function (i) { st.markDetached(i); });
  (spec.ops || []).forEach(function (op) {
    if (op[0] === "applyOwnPayloadAsRender") st.applyRenderResult(st.toPayload());
    else if (op[0] === "lay") session.lay(op[1]);
    else if (op[0] === "reverse") session.lay(session.points().reverse());
    else if (op[0] === "list") {
      session.lay(op[1], op[4]);
      st.replaceSlots(ids(), op[2], op[3]);
    } else if (op[0] === "load") {
      session.lay(op[1].ids, op[2]);
      st.loadSnapshot(op[1]);
    } else if (typeof st[op[0]] === "function") st[op[0]].apply(st, op.slice(1));
    else throw new Error("no operation " + op[0]);
  });
  var slots = [];
  for (var i = 0; i < st.slotCount(); i++) slots.push(i);
  var each = function (fn) { return slots.map(fn); };
  return {
    ids: each(function (i) { return st.slotIdAt(i); }),
    labels: each(function (i) { return st.tickLabelAt(i); }),
    vols: st.volumes().map(function (v) { return (v && v.volume_b64) || null; }),
    imgs: st.images(),
    outdated: each(function (i) { return st.pictureOutdated(st.slotIdAt(i)); }),
    path_t: st.volumes().map(function (v) {
      return v && v.path_t != null ? Number(Number(v.path_t).toFixed(3)) : null;
    }),
    detached: st.detachedIndices(),
    decode_debt: st.decodeDebtIndices(),
    render_debt: st.inactiveTickIndices("chimerax"),
    inactive_vtk: st.inactiveTickIndices("vtk"),
    undecoded: st.undecodedIndices(),
    cache_id: st.cacheId(),
    generated: st.hasGeneratedTrajectory(),
    payload_slots: (st.toPayload() || {}).slot_indices || null,
    ready_for: {
      chimerax: each(function (i) { return st.isReady(i, "chimerax"); }),
      vtk: each(function (i) { return st.isReady(i, "vtk"); }),
      slice: each(function (i) { return st.isReady(i, "slice"); })
    },
    counters: {
      ticks: each(function (i) { return st.tickReadyAt(i, "chimerax"); }),
      decoded: each(function (i) { return st.isDecoded(i); }),
      rendered: each(function (i) { return st.isRendered(i); }),
      renderDebtCount: st.renderDebtCount(),
      decodeDebtCount: st.decodeDebtCount(),
      decodeRenderDebts: st.decodeRenderDebts(),
      missingDecodeIndices: st.missingDecodeIndices(),
      missingRenderIndices: st.missingRenderIndices(),
      renderedCount: st.renderedCount(),
      decodedCount: st.decodedCount(),
      session: {
        decodeDebtCount: session.decodeDebtCount(),
        renderDebtCount: session.renderDebtCount(),
        decodeRenderDebts: session.decodeRenderDebts()
      }
    }
  };
}
"""


def words(text: str) -> list:
    """One entry per slot; "-" is a slot without."""
    return [None if word == "-" else word for word in text.split()]


def path(ids: str, vols: str = "", imgs: str = "", **more) -> dict:
    """A path's slots, a word per slot: its id, the volume it holds for the viewers
    ("*": a volume decoded on the server only) and its ChimeraX frame."""
    n = len(ids.split())
    held = [
        {"decoded": True} if v == "*" else v and {"volume_b64": v} for v in words(vols)
    ]
    return {
        "ids": words(ids),
        "vols": held + [None] * (n - len(held)),
        "imgs": words(imgs) + [None] * (n - len(imgs.split())),
        **more,
    }


def mixture(kinds: str) -> dict:
    """Slots by kind, a word per slot: "." empty, "v" a volume for the viewers, "m" a
    volume decoded on the server only, "i" a ChimeraX frame, "!" gone stale."""
    kinds = kinds.split()
    return path(
        " ".join(f"s{i}" for i in range(len(kinds))),
        " ".join("V" if "v" in k else "*" if "m" in k else "-" for k in kinds),
        " ".join("F" if "i" in k else "-" for k in kinds),
        stale=[i for i, k in enumerate(kinds) if "!" in k],
    )


def then(spec: dict, *ops) -> dict:
    return {**spec, "ops": [*spec.get("ops", []), *ops]}


def listed(ids: str, vols: str = "", imgs: str = "", xy=None) -> list:
    """The path laid with a point for each of ``ids`` (at the places ``xy``), and the
    page giving the volume state its list of them, as ``path`` writes one."""
    spec = path(ids, vols, imgs)
    return ["list", spec["ids"], spec["vols"], spec["imgs"], xy]


def loaded(ids: str, vols: str = "", imgs: str = "", xy=None) -> list:
    """The same list as a snapshot, as the page's payload commits give it."""
    spec = path(ids, vols, imgs)
    return [
        "load",
        {"ids": spec["ids"], "volumes": spec["vols"], "images": spec["imgs"]},
        xy,
    ]


def noted(ids: str, vols: str = "", imgs: str = "") -> list:
    """The volumes and frames of ``ids`` noted wherever the path has their points, as
    the page notes those of the catalogue."""
    spec = path(ids, vols, imgs)
    return ["noteVolumes", spec["ids"], spec["vols"], spec["imgs"]]


def point(x: float, id=None, row=None, waypoint: bool = False) -> dict:
    """A point of a path on the x axis: its volume's id, its particle, whether it is a
    waypoint."""
    return {"id": id, "row": row, "xy": [x, 0.0], "waypoint": waypoint}


def decoded(*names) -> list:
    """Volumes decoded for the first slots, a name per slot ("-": none)."""
    return [
        ["setDecoded", i, {"volume_b64": name}]
        for i, name in enumerate(names)
        if name != "-"
    ]


def evenly(n: int, span: float = 3.0) -> list:
    """``n`` evenly spaced samples along the x axis, as the resampler emits them."""
    return [[(i * span) / (n - 1), 0.0] for i in range(n)]


def line(n: int, span: float = 3.0) -> list:
    """The direct tab's line between two catalog volumes: ``n`` points evenly spaced
    along the x axis, its ends at the volumes."""
    return [
        point(x, "pc1:0" if i == 0 else "pc1:9" if i == n - 1 else None)
        for i, (x, _) in enumerate(evenly(n, span))
    ]


def catalog_path(ids: list) -> list:
    """The catalog volumes ``ids`` as waypoints along the x axis, a point between each
    two."""
    return [
        point(i, None if i % 2 else ids[i // 2], waypoint=not i % 2)
        for i in range(2 * len(ids) - 1)
    ]


# A path between two waypoints at particles 1 and 2, laid along the latent line between
# them, and the direct tab's line between two catalog volumes, whose points decode the
# particles nearest them (``LINE_PARTICLES``).
TWO_WAYPOINTS = [
    point(0, "custom:1", 1, True),
    point(1),
    point(2),
    point(3, "custom:2", 2, True),
]
LINE = line(4)
LINE_PARTICLES = {"1,0": 5, "1.2,0": 5, "1.6,0": 6, "2,0": 7}
# The line on its way to other axes: its points have no places, and stand at the
# particles they decode.
LINE_ON_ITS_WAY = [
    {**p, "row": row, "xy": None} for p, row in zip(LINE, [None, 5, 7, None])
]
# The volume of a particle that a decode into the cache "now" brings, a file of it, and
# the one an earlier decode gave the particle.
NOW = {"volume_b64": "NOW", "file_key": "now#0"}
EARLIER = {"volume_b64": "OLD", "file_key": "earlier#2"}


def decode_reply(by_slot: dict) -> list:
    """The reply of a decode into the cache "now": the volumes it brings by slot."""
    return [
        "applyDecodeResult",
        {"cacheId": "now", "keyed": True, "volumesByIndex": by_slot},
    ]


def frames(imgs: str, slots=None) -> list:
    """A render result: frames for the whole path, or for the slots named."""
    result = {"images": words(imgs)}
    return [
        "applyRenderResult",
        result if slots is None else {**result, "slot_indices": slots},
    ]


# Four points between two catalog volumes, all decoded and shown.
FOUR = path("pc1:0 - - pc1:9", "E0 I1 I2 E1", "p0 p1 p2 p3", xy=evenly(4))
# The ten slots of the path the page opens on, only its two ends decoded and shown.
TEN = path(
    "pc1:0 - - - - - - - - pc1:9",
    "V0 - - - - - - - - V9",
    "f0 - - - - - - - - f9",
    xy=evenly(10, 9.0),
)
# The same line given four points.
TO_FOUR = ["lay", line(4, 9.0)]
# A path whose second point was dragged away from where its volume was rendered.
DRAGGED = path("pc1:0 - - pc1:3", "V - - V", "f0 f1 f2 f3", stale=[1])
# Four particles decoded and shown, "b" since moved by hand: its slot still holds the
# volume and the frame of where it was.
MOVED = path("a b c d", "A B C D", "fa fb fc fd", stale=[1])
IN_ORDER = listed("a b c d", "A B C D", "fa fb fc fd")
# The same on a line whose points between its ends have no ids.
MOVED_ON_LINE = path(
    "pc1:0 - - pc1:3", "V0 V1 V2 V3", "f0 f1 f2 f3", xy=evenly(4), stale=[1]
)
# The end of a line dragged off its catalog volume, decoded and drawn where it is now.
MOVED_END = path(
    "pc1:0 - - pc1:9", "V0 V1 V2 W9", "f0 f1 f2 g9", xy=evenly(4), detached=[3]
)
# A point between the ends of the same line dragged.
MOVED_BETWEEN = path(
    "pc1:0 - - pc1:9", "V0 W1 V2 V9", "f0 g1 f2 f9", xy=evenly(4), detached=[1]
)
# A fully shown path that still carries the slot list of an earlier partial decode.
LEFTOVER = then(
    path("pc1:0 - - pc1:9", "V0 * * V9", "f0 f1 f2 f9", xy=evenly(4)),
    ["attachDecodeCache", "earlier", [1, 2]],
)
# Ten catalog volumes and a point between each two: nineteen slots, and the frames of
# the ten noted.
TEN_IDS = [f"pc1:{i}" for i in range(10)]
NINETEEN = catalog_path(TEN_IDS)
CATALOG_FRAMES = noted(" ".join(TEN_IDS), "", "0 1 2 3 4 5 6 7 8 9")
BETWEEN = list(range(1, 19, 2))


def resampled(n: int, span: float = 3.0) -> dict:
    """The line of ``FOUR`` given ``n`` points over ``span``."""
    return then(FOUR, ["lay", line(n, span)])


# A decode asked for the four points of a path, and its reply: the volumes by the slots
# they were asked for.
ASKED = then(path("a b c d"), ["markDecodeRequest", "first", [0, 1, 2, 3]])
# The same for two waypoints, "e" and "f", and two points between them.
E_TO_F = [
    point(0, "e", waypoint=True),
    point(1),
    point(2),
    point(3, "f", waypoint=True),
]
BETWEEN_ENDS = then({"follow": E_TO_F}, ["markDecodeRequest", "first", [0, 1, 2, 3]])
REPLY = [
    "placeDecoded",
    "first",
    {str(i): {"volume_b64": name} for i, name in enumerate("ABCD")},
]


@pytest.mark.jsunit
class TestVolumeSlotBookkeeping:
    """``trajectory_volume_state.js``: per slider slot, the volume decoded for it and
    the ChimeraX frame rendered of it. The Decode/Render button counts what is missing,
    and reordering, resampling and partial results must each leave every volume with
    the path point it was made for. Most defects of the trajectory page were found here.

    In the tables a path is written a word per slot, "-" for a slot without."""

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load(
            "trajectory_volume_state.js",
            "trajectory_path.js",
            "trajectory_volume_pipeline.js",
            "trajectory_session.js",
        ).define(_VOLUME_STATE_JS)

    def check(self, spec: dict, expected: dict) -> None:
        """Compare the state after ``spec`` with ``expected``. Whatever the row, the
        state is first held to what the button and the slider rely on: render debt is
        the inactive ChimeraX ticks, decode debt is a part of it, no debt exceeds the
        path, and the session reports the same debts as the state."""
        got = self.js.evaluate("(spec) => cryoRunState(spec)", spec)
        decode, render = got["decode_debt"], got["render_debt"]
        n = len(got["ids"])
        joint = {
            "decode": len(decode),
            "render": len(render),
            "decodeIndices": decode,
            "renderIndices": render,
        }
        assert got["counters"] == {
            "ticks": [i not in render for i in range(n)],
            "decoded": [i not in got["undecoded"] for i in range(n)],
            "rendered": [i not in render for i in range(n)],
            "renderDebtCount": len(render),
            "decodeDebtCount": len(decode),
            "decodeRenderDebts": joint,
            "missingDecodeIndices": decode,
            "missingRenderIndices": render,
            "renderedCount": n - len(render),
            "decodedCount": n - len(got["undecoded"]),
            "session": {
                "decodeDebtCount": len(decode),
                "renderDebtCount": len(render),
                "decodeRenderDebts": joint,
            },
        }
        assert set(decode) <= set(render) and set(decode) <= set(got["undecoded"])
        assert all(0 <= slot < n for slot in render)
        per_slot = ("ids", "labels", "vols", "imgs")
        expected = {k: words(v) if k in per_slot else v for k, v in expected.items()}
        assert {key: got[key] for key in expected} == expected

    @pytest.mark.parametrize(
        "kinds, decode_debt, render_debt, inactive_vtk",
        [
            ("", [], [], []),
            (". . . .", [0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3]),
            ("v v v v", [], [0, 1, 2, 3], []),
            ("vi vi vi vi", [], [], []),
            ("v . v .", [1, 3], [0, 1, 2, 3], [1, 3]),
            ("vi v . vi", [2], [1, 2], [2]),
            ("m m m m", [], [0, 1, 2, 3], [0, 1, 2, 3]),
            ("vi m m vi", [], [1, 2], [1, 2]),
            ("mi vi", [], [], [0]),
            ("vi! vi v .", [0, 3], [0, 2, 3], [0, 3]),
            ("vi . . . vi", [1, 2, 3], [1, 2, 3], [1, 2, 3]),
        ],
    )
    def test_what_the_button_offers_for_each_mixture_of_slots(
        self, kinds, decode_debt, render_debt, inactive_vtk
    ):
        """The button says "Decode n, render m": m counts the slider positions without
        a frame, n the ones among them without a volume. A volume that stayed on the
        server ("m") counts as decoded, but the VTK and slice viewers have nothing to
        draw of it. The counters once ran apart from the slider, and such a volume
        once made an empty slider position look ready."""
        self.check(
            mixture(kinds),
            {
                "decode_debt": decode_debt,
                "render_debt": render_debt,
                "inactive_vtk": inactive_vtk,
            },
        )

    def test_a_vtk_session_counts_debt_from_accepted_slots(self):
        """The button for the slice and 3-D viewers follows accepted slots.

        A server-side decode marker is decoded for ChimeraX and still owes a
        volume to VTK. A frame kept only beside the slots does not clear either
        debt: the rendering heap is not a second copy of the path.
        """
        got = self.js.evaluate(
            """
            () => {
              var store = window.CryoTrajectoryPath.newState();
              var vtk = cryoPathSession(["a", "b", "c", "d"], null, {
                store: store,
                hooks: { volumeBackend: function () { return "vtk"; } }
              });
              var st = vtk.volumes();
              st.replaceSlots(
                ["a", "b", "c", "d"],
                [{volume_b64: "V"}, {decoded: true}, null, {volume_b64: "V"}],
                ["f", null, null, null]
              );
              var chimera = cryoPathSession(null, null, { store: store, volumes: st });
              return {
                vtkRender: vtk.renderDebtCount(),
                vtkDecode: vtk.decodeDebtIndices(),
                vtkTicks: st.inactiveTickIndices("vtk"),
                chimeraRender: chimera.renderDebtCount(),
                chimeraDecode: chimera.decodeDebtIndices(),
                stateRender: st.renderDebtCount(),
                stateDecode: st.decodeDebtIndices()
              };
            }
            """
        )
        assert got["vtkTicks"] == [1, 2]
        assert got["vtkRender"] == 2
        assert got["vtkDecode"] == [1, 2]
        assert got["chimeraRender"] == got["stateRender"] == 3
        assert got["chimeraDecode"] == got["stateDecode"] == [2]

    @pytest.mark.parametrize(
        "kind, chimerax, vtk",
        [
            (".", False, False),
            ("m", False, False),
            ("mi", True, False),
            ("v", False, True),
            ("vi", True, True),
        ],
    )
    def test_what_each_viewer_can_show_of_a_slot(self, kind, chimerax, vtk):
        self.check(
            mixture(kind),
            {"ready_for": {"chimerax": [chimerax], "vtk": [vtk], "slice": [vtk]}},
        )

    @pytest.mark.parametrize(
        "spec, render_debt",
        [
            pytest.param(mixture("vi vi vi"), [], id="all shown"),
            pytest.param(
                then(mixture("vi vi vi"), ["markStale", 1]), [1], id="one stale"
            ),
            pytest.param(DRAGGED, [1], id="a dragged point"),
            pytest.param(
                then(DRAGGED, ["setDecoded", 1, {"index": 1, "decoded": True}]),
                [1],
                id="decoded again on the server",
            ),
            pytest.param(
                then(
                    DRAGGED,
                    ["setDecoded", 1, {"index": 1, "decoded": True}],
                    frames("again", [1]),
                ),
                [],
                id="and rendered again",
            ),
            pytest.param(
                then(mixture("vi! vi"), ["setDecoded", 0, {"volume_b64": "FRESH"}]),
                [0],
                id="a stale slot decoded again for the viewers",
            ),
            pytest.param(
                then(
                    mixture("vi! vi"),
                    ["setDecoded", 0, {"volume_b64": "FRESH"}],
                    ["setRendered", 0, "NEWPNG"],
                ),
                [],
                id="and rendered again by itself",
            ),
        ],
    )
    def test_a_moved_point_owes_a_render_until_a_frame_lands_on_it(
        self, spec, render_debt
    ):
        """Decoding alone must not bring back the frame of the old position."""
        self.check(spec, {"render_debt": render_debt})

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(MOVED, {"ids": "a b c d", "owed": [1]}, id="as it was"),
            pytest.param(
                then(MOVED, listed("b a c d", "B A C D", "fb fa fc fd")),
                {"ids": "b a c d", "owed": [0]},
                id="the list in another order",
            ),
            pytest.param(
                then(MOVED, loaded("b a c d", "B A C D", "fb fa fc fd")),
                {"ids": "b a c d", "owed": [0]},
                id="the same as a snapshot",
            ),
            pytest.param(
                then(MOVED, listed("a c d", "A C D", "fa fc fd"), IN_ORDER),
                {"ids": "a b c d", "owed": [1]},
                id="taken off and put back",
            ),
            pytest.param(
                then(MOVED, ["reverse"]),
                {"ids": "d c b a", "owed": [2]},
                id="reversed",
            ),
            pytest.param(
                then(MOVED, ["reverse"], IN_ORDER),
                {"ids": "a b c d", "owed": [1]},
                id="reversed, then listed as before",
            ),
            pytest.param(
                then(MOVED, ["lay", ["d", "b", "a", "c"]]),
                {"ids": "d b a c", "owed": [1]},
                id="put in another order by id",
            ),
            pytest.param(
                then(
                    MOVED,
                    ["setRendered", 1, "fresh"],
                    ["reverse"],
                    listed("a b c d", "A B C D", "fa fresh fc fd"),
                ),
                {"ids": "a b c d", "owed": []},
                id="drawn where it is now, then reversed and listed as before",
            ),
            pytest.param(
                then(
                    MOVED, ["clearStale"], listed("b a c d", "B A C D", "fb fa fc fd")
                ),
                {"ids": "b a c d", "owed": []},
                id="the tab it was moved on left",
            ),
            pytest.param(
                {
                    "follow": catalog_path(["k0", "k1", "k2"]),
                    "ops": [
                        noted("k0 k1 k2", "K0 K1 K2", "f0 f1 f2"),
                        ["markStale", 0],
                        ["reverse"],
                    ],
                },
                {"ids": "k2 - k1 - k0", "owed": [1, 3, 4]},
                id="points between catalog volumes, the first moved, reversed",
            ),
            pytest.param(
                then(
                    MOVED_ON_LINE,
                    listed(
                        "pc1:0 - - pc1:3", "V0 V1 V2 V3", "f0 f1 f2 f3", xy=evenly(4)
                    ),
                ),
                {"ids": "pc1:0 - - pc1:3", "owed": [1]},
                id="a point without an id, the same points listed again",
            ),
            pytest.param(
                then(
                    MOVED_ON_LINE,
                    listed("pc1:0 - pc1:3", "V0 V2 V3", "f0 f2 f3", xy=evenly(3)),
                ),
                {"ids": "pc1:0 - pc1:3", "owed": []},
                id="a point without an id, once the list changed the points",
            ),
        ],
    )
    def test_a_moved_point_owes_its_volume_wherever_the_path_takes_it(
        self, spec, expected
    ):
        """A point moved by hand owes its volume and its frame until new ones land on
        it, whatever the path does in between: reordered, reversed, taken off and put
        back, listed again by the page. The mark goes with the point's id; a point
        without one is known by its place, as long as the list keeps the points it
        had. (A new list of slots dropped the mark, and the point read as decoded and
        shown with the volume and the frame of where it had been; catalog volumes
        reversed marked the one that came to its place as well.)
        """
        owed = expected.pop("owed")
        self.check(spec, {**expected, "decode_debt": owed, "render_debt": owed})

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(MOVED_END, {"detached": [3]}, id="as it was"),
            pytest.param(
                then(MOVED_END, ["reverse"]), {"detached": [0]}, id="reversed"
            ),
            pytest.param(
                then(MOVED_END, ["reverse"], ["reverse"]),
                {"detached": [3]},
                id="reversed twice",
            ),
            pytest.param(
                then(MOVED_END, ["lay", line(6)]),
                {"ids": "pc1:0 - - - - pc1:9", "detached": [5]},
                id="more points on the line",
            ),
            pytest.param(
                then(MOVED_END, ["lay", line(3)]),
                {"ids": "pc1:0 - pc1:9", "detached": [2]},
                id="fewer points on the line",
            ),
            pytest.param(
                then(MOVED_END, listed("pc1:0 - - - pc1:9", "V0 V1 - V2 W9")),
                {"detached": [4]},
                id="a point added before it",
            ),
            pytest.param(
                then(MOVED_END, loaded("pc1:0 - - - pc1:9", "V0 V1 - V2 W9")),
                {"detached": [4]},
                id="the same as a snapshot",
            ),
            pytest.param(
                then(MOVED_END, listed("pc1:0 - pc1:9", "V0 V2 W9")),
                {"detached": [2]},
                id="a point before it taken off",
            ),
            pytest.param(
                then(MOVED_END, ["lay", ["pc1:9", "pc1:0"]]),
                {"ids": "pc1:9 pc1:0", "detached": [0]},
                id="put in another order by id",
            ),
            pytest.param(
                then(
                    MOVED_END,
                    listed("pc1:0 - -", "V0 V1 V2"),
                    listed("pc1:0 - - pc1:9", "V0 V1 V2 W9"),
                ),
                {"detached": [3]},
                id="taken off and put back",
            ),
            pytest.param(
                then(
                    MOVED_END,
                    ["markStale", 3],
                    ["setDecoded", 3, {"volume_b64": "X9"}],
                    ["setRendered", 3, "h9"],
                ),
                {"render_debt": [], "detached": [3]},
                id="moved again, decoded and drawn there",
            ),
            pytest.param(
                then(MOVED_END, ["clearDetached"], ["reverse"]),
                {"detached": []},
                id="a new path",
            ),
            pytest.param(
                then(
                    MOVED_BETWEEN,
                    listed("pc1:0 - - pc1:9", "V0 W1 V2 V9", xy=evenly(4)),
                ),
                {"detached": [1]},
                id="a point without an id, the same points listed again",
            ),
            pytest.param(
                then(
                    MOVED_BETWEEN,
                    listed("pc1:0 - - - pc1:9", "V0 W1 - V2 V9", xy=evenly(5)),
                ),
                {"detached": []},
                id="a point without an id, once the list changed the points",
            ),
        ],
    )
    def test_a_point_moved_off_its_sample_stays_so_wherever_the_path_takes_it(
        self, spec, expected
    ):
        """A point moved off the sample its id names, as an end of the direct tab's
        line dragged off its PC1 volume, stays known as moved whatever the path does
        after: reversed, given more or fewer points, listed again with points added or
        taken off before it, decoded and drawn where it is now. Its tick then reads as
        a volume of the path, and no volume or frame of the sample stands for its own.
        The mark goes with the point's id; a point without one is known by its place,
        as long as the list keeps the points it had.
        """
        self.check(spec, expected)

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(
                then(path("a b c", "A - C", "fa - fc"), ["lay", ["c", "a", "d"]]),
                {"ids": "c a d", "vols": "C A -", "imgs": "fc fa -"},
                id="a new order of ids",
            ),
            pytest.param(
                then(
                    path("a b c", "A - C", "fa - fc"),
                    ["lay", ["c", "a", "d"]],
                    ["reverse"],
                ),
                {"ids": "d a c", "vols": "- A C", "imgs": "- fa fc"},
                id="a new order of ids, then reversed",
            ),
            pytest.param(
                path("a b c d", "A B - D", "fa - - fd"),
                {"decode_debt": [2], "render_debt": [1, 2]},
                id="four slots",
            ),
            pytest.param(
                then(path("a b c d", "A B - D", "fa - - fd"), ["reverse"]),
                {"ids": "d c b a", "decode_debt": [1], "render_debt": [1, 2]},
                id="four slots reversed: the same counts",
            ),
            pytest.param(
                then(path("a b c d", "A B - D", "fa - - fd"), ["reverse"], ["reverse"]),
                {"ids": "a b c d", "decode_debt": [2], "render_debt": [1, 2]},
                id="four slots reversed twice",
            ),
            pytest.param(
                then(
                    path("pc1:0 - - pc1:9", "V0 - - V9", "f0 - - f9"),
                    ["forgetIdsExcept", ["pc1:0", "pc1:9"]],
                    ["lay", ["pc1:0", "pc1:1", "pc1:2", "pc1:9"]],
                ),
                {"vols": "V0 - - V9", "imgs": "f0 - - f9", "decode_debt": [1, 2]},
                id="ids the path had dropped come back empty",
            ),
            pytest.param(
                {
                    "follow": catalog_path(["k0", "k1", "k2"]),
                    "ops": [noted("k0 k1 k2", "K0 K1 K2", "f0 f1 -"), ["reverse"]],
                },
                {"ids": "k2 - k1 - k0", "vols": "K2 - K1 - K0", "imgs": "- - f1 - f0"},
                id="catalog volumes with points between them, reversed",
            ),
        ],
    )
    def test_a_volume_stays_with_its_id_when_the_slots_are_reordered(
        self, spec, expected
    ):
        """Reverse and the visit orders change which slot an id sits in, never what is
        decoded or rendered for it: the button's counts are the same before and after.
        An id the path has let go of must not bring its old frame back later."""
        self.check(spec, expected)

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(
                {
                    "follow": TWO_WAYPOINTS,
                    "ops": [
                        *decoded("A", "I1", "I2", "B"),
                        ["lay", TWO_WAYPOINTS[::-1]],
                    ],
                },
                {
                    "ids": "custom:2 - - custom:1",
                    "vols": "B I2 I1 A",
                    "decode_debt": [],
                },
                id="a path between waypoints reversed",
            ),
            pytest.param(
                {
                    "follow": [TWO_WAYPOINTS[0], point(1.5), TWO_WAYPOINTS[3]],
                    "ops": [
                        *decoded("A", "M", "B"),
                        [
                            "lay",
                            [
                                TWO_WAYPOINTS[0],
                                point(0.75),
                                point(1.5),
                                point(2.25),
                                TWO_WAYPOINTS[3],
                            ],
                        ],
                    ],
                },
                {"vols": "A - M - B", "decode_debt": [1, 3]},
                id="given more points: the one halfway is the one halfway before",
            ),
            pytest.param(
                {
                    "follow": LINE,
                    "particles": LINE_PARTICLES,
                    "ops": [
                        *decoded("-", "V5", "V7"),
                        ["lay", [LINE[0], point(1.2), *LINE[2:]]],
                    ],
                },
                {"vols": "- V5 V7 -", "decode_debt": [0, 3]},
                id="a point of the line moved within the particle it decodes",
            ),
            pytest.param(
                {
                    "follow": LINE,
                    "particles": LINE_PARTICLES,
                    "ops": [
                        *decoded("-", "V5", "V7"),
                        ["lay", [LINE[0], point(1.6), *LINE[2:]]],
                    ],
                },
                {"vols": "- - V7 -", "decode_debt": [0, 1, 3]},
                id="moved onto another particle",
            ),
            pytest.param(
                {
                    "follow": LINE,
                    "particles": LINE_PARTICLES,
                    "ops": [
                        *decoded("-", "V5", "V7"),
                        ["lay", [LINE[0], point(1.6), *LINE[2:]]],
                        ["lay", LINE],
                    ],
                },
                {"vols": "- V5 V7 -", "decode_debt": [0, 3]},
                id="and back onto its own",
            ),
            pytest.param(
                {
                    "follow": [LINE[0], point(1), point(1.2), LINE[3]],
                    "particles": LINE_PARTICLES,
                    "ops": decoded("-", "V5"),
                },
                {"vols": "- V5 V5 -", "decode_debt": [0, 3]},
                id="two points of the line that decode one particle",
            ),
            pytest.param(
                {
                    "follow": LINE,
                    "particles": LINE_PARTICLES,
                    "ops": [
                        *decoded("-", "V5", "V7"),
                        ["lay", [LINE[0], LINE[2], LINE[3]]],
                        ["lay", LINE],
                    ],
                },
                {"vols": "- V5 V7 -", "decode_debt": [0, 3]},
                id="a point taken off the line and put back",
            ),
            pytest.param(
                {
                    "follow": LINE,
                    "particles": LINE_PARTICLES,
                    "ops": [
                        ["markDecodeRequest", "job", [1, 2]],
                        ["lay", LINE[::-1]],
                        [
                            "placeDecoded",
                            "job",
                            {"1": {"volume_b64": "V5"}, "2": {"volume_b64": "V7"}},
                        ],
                    ],
                },
                {"ids": "pc1:9 - - pc1:0", "vols": "- V7 V5 -", "decode_debt": [0, 3]},
                id="the line reversed while its decode was on its way",
            ),
            pytest.param(
                {
                    "follow": LINE,
                    "particles": LINE_PARTICLES,
                    "ops": [*decoded("-", "V5", "V7"), ["lay", LINE_ON_ITS_WAY]],
                },
                {"vols": "- V5 V7 -", "decode_debt": [0, 3]},
                id="the line on its way to other axes",
            ),
            pytest.param(
                {
                    "follow": [LINE[0], point(1), point(1.2), LINE[3]],
                    "particles": LINE_PARTICLES,
                    "ops": [decode_reply({"1": EARLIER, "2": NOW})],
                },
                {"vols": "- NOW NOW -", "decode_debt": [0, 3]},
                id="two points of one particle, the second given the latest volume",
            ),
            pytest.param(
                {
                    "follow": [LINE[0], point(1), point(1.2), LINE[3]],
                    "particles": LINE_PARTICLES,
                    "ops": [decode_reply({"1": NOW, "2": EARLIER})],
                },
                {"vols": "- NOW NOW -", "decode_debt": [0, 3]},
                id="the first given it",
            ),
            pytest.param(
                {
                    "follow": [point(0, "a"), point(1, "b")],
                    "ops": [
                        *decoded("A", "B"),
                        ["setRendered", 0, "fa"],
                        ["setRendered", 1, "fb"],
                        [
                            "loadSnapshot",
                            {
                                "ids": ["a", "b"],
                                "volumes": [{"volume_b64": "A"}],
                                "images": ["fa"],
                            },
                        ],
                    ],
                },
                {"vols": "A B", "imgs": "fa fb", "render_debt": []},
                id="a list of the page's with fewer volumes than points",
            ),
            pytest.param(
                {
                    "follow": [point(0, "a"), point(1, "b")],
                    "ops": [
                        *decoded("A", "B"),
                        ["setRendered", 0, "fa"],
                        ["setRendered", 1, "fb"],
                        ["lay", [point(1, "b")]],
                        [
                            "loadSnapshot",
                            {
                                "ids": ["b", "a"],
                                "volumes": [{"volume_b64": "B"}, None],
                                "images": ["fb", None],
                            },
                        ],
                        ["lay", [point(0, "a"), point(1, "b")]],
                    ],
                },
                {"vols": "A B", "imgs": "fa fb", "render_debt": []},
                id="a point taken off a moment, the page listing it empty meanwhile",
            ),
        ],
    )
    def test_each_point_of_a_path_shows_the_volume_it_decodes(self, spec, expected):
        """The slider's slots are the path's points, each known by the volume it
        decodes: a point between two waypoints by those waypoints and how far between
        them it is, a point of the direct tab's line by the particle nearest it. Each
        shows its own volume, or owes it, whatever the path did with its points. Points
        that decode one volume show the one the latest decode brought, whichever of
        them it was given to, and a list of the page's says nothing of the volumes it
        leaves out or lists empty while the path has no point of them. (The slots were
        a list of their own, matched to the points after each change of the path by id,
        particle, place and nearest point: a volume decoded at one place went to the
        new point nearest it, which decodes another.)
        """
        self.check(spec, expected)

    @pytest.mark.parametrize(
        "ops, outdated, imgs, render_debt",
        [
            pytest.param(
                [], [False, False, False], "fa fb fc", [], id="every volume on the path"
            ),
            pytest.param(
                [
                    ["lay", ["a", "c"]],
                    ["outdatePicturesOffPath"],
                    ["lay", ["a", "b", "c"]],
                ],
                [False, True, False],
                "fa - fc",
                [1],
                id="one off the path while the pictures were drawn again",
            ),
            pytest.param(
                [
                    ["lay", ["a", "c"]],
                    ["outdatePicturesOffPath"],
                    ["lay", ["a", "b", "c"]],
                    ["setRendered", 1, "fb"],
                ],
                [False, False, False],
                "fa fb fc",
                [],
                id="and then drawn again as it was",
            ),
            pytest.param(
                [
                    ["lay", ["a", "c"]],
                    ["outdatePicturesOffPath"],
                    ["lay", ["a", "b", "c"]],
                    ["setRendered", 1, "again"],
                ],
                [False, False, False],
                "fa again fc",
                [],
                id="and then drawn again itself",
            ),
            pytest.param(
                [
                    ["lay", ["a", "c"]],
                    ["lay", ["a", "b", "c"]],
                    ["outdatePicturesOffPath"],
                ],
                [False, False, False],
                "fa fb fc",
                [],
                id="back on the path before they were drawn again",
            ),
        ],
    )
    def test_a_picture_kept_off_the_path_is_owed_again_once_the_others_are_drawn_anew(
        self, ops, outdated, imgs, render_debt
    ):
        """A volume taken off the path keeps its picture for when it comes back. A turn
        of the view, or a change of level or colours, meanwhile draws the path's
        pictures only: the one kept is of the view before, so it is dropped, and back
        on the path the volume shows none and owes its render until a picture is drawn
        for it again, even one with the bytes of the old (a level that changes no
        pixel).
        """
        spec = then(path("a b c", "A B C", "fa fb fc"), *ops)
        expected = {"outdated": outdated, "imgs": imgs, "render_debt": render_debt}
        self.check(spec, {"ids": "a b c", "vols": "A B C", **expected})

    @pytest.mark.parametrize(
        "spec, imgs",
        [
            pytest.param(
                then(mixture("v v v v"), frames("P1 P3", [1, 3])),
                "- P1 - P3",
                id="a short list goes to the slots it names",
            ),
            pytest.param(
                then(mixture("vi v v vi"), frames("NEW", [1])),
                "F NEW - F",
                id="and leaves the frames of the other slots alone",
            ),
            pytest.param(
                then(
                    mixture("v v v v"),
                    ["attachDecodeCache", "earlier", [1, 3]],
                    frames("A B C D"),
                ),
                "A B C D",
                id="a full list goes slot by slot, whatever an earlier decode named",
            ),
            pytest.param(
                then(LEFTOVER, ["applyOwnPayloadAsRender"]),
                "f0 f1 f2 f9",
                id="its own frames given back change nothing",
            ),
            pytest.param(
                then(LEFTOVER, frames("n1 n2", [1, 2])),
                "f0 n1 n2 f9",
                id="a short list after a full one",
            ),
            pytest.param(
                then(mixture("v v v v"), frames("A B C D E F G H I J")),
                "A B C D",
                id="a list longer than the path is cut",
            ),
            pytest.param(
                then(TEN, TO_FOUR, frames("L0 L1 L2 L3 L4 L5 L6 L7 L8 L9")),
                "L0 L1 L2 L3",
                id="a late list for the longer path the user left is cut",
            ),
            pytest.param(
                then(
                    path("a b c", "A B C"),
                    ["lay", ["a", "x", "b", "c"]],
                    ["applyPictures", [{"id": v, "image": f"F{v}"} for v in "abc"]],
                ),
                "Fa - Fb Fc",
                id="frames named by volume, after a point was added between them",
            ),
            pytest.param(
                then(
                    path("a b c", "A B C"),
                    ["lay", ["a", "c"]],
                    ["applyPictures", [{"id": v, "image": f"F{v}"} for v in "abc"]],
                ),
                "Fa Fc",
                id="and after one was taken off",
            ),
            pytest.param(
                then(
                    {
                        "ids": ["a", None, None, "d"],
                        "vols": [
                            {"volume_b64": "A"},
                            {"volume_b64": "I1", "file_key": "k#1"},
                            {"volume_b64": "I2", "file_key": "k#2"},
                            {"volume_b64": "D"},
                        ],
                        "imgs": [None] * 4,
                        "xy": evenly(4),
                    },
                    ["reverse"],
                    [
                        "applyPictures",
                        [{"file": f"k#{k}", "image": f"P{k}"} for k in (1, 2)],
                    ],
                ),
                "- P2 P1 -",
                id="frames of volumes without an id, by their files, after a reverse",
            ),
        ],
    )
    def test_rendered_frames_land_on_the_slots_they_were_rendered_for(self, spec, imgs):
        """ChimeraX frames arrive as a full-path list or as a short list with the slots
        it is for, or, once the path has changed since they were asked for, named by
        the volume each is of. Taking one for the other lost frames already shown, or
        put one frame on two neighbouring slider positions; a late reply for a path the
        user had shortened made the slider grow back, and one put back by place after
        a point was added left every frame after the point one position off.
        """
        self.check(spec, {"imgs": imgs})

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(
                then(
                    mixture(". ."),
                    [
                        "applyDecodeResult",
                        {
                            "volume_cache_id": "tok-42",
                            "volumes": [{"volume_b64": "A"}, {"volume_b64": "B"}],
                        },
                    ],
                ),
                {"cache_id": "tok-42", "generated": True, "vols": "A B"},
                id="a decode records its cache token",
            ),
            pytest.param(
                LEFTOVER,
                {"payload_slots": [1, 2], "decode_debt": [], "inactive_vtk": [1, 2]},
                id="a partial decode leaves its slot list for the next request",
            ),
            pytest.param(
                then(
                    path("a c d", "* * *", "fa fc fd"),
                    ["attachDecodeCache", "whole", [0, -1, 1, 2]],
                ),
                {"payload_slots": [0, -1, 1, 2]},
                id="a decoded volume taken off the path keeps its entry, with no slot",
            ),
            pytest.param(
                then(
                    path("a c d", "* * *", "fa fc fd"),
                    ["attachDecodeCache", "whole", [0, -1, 1, 2]],
                    ["reverse"],
                ),
                {"ids": "d c a", "payload_slots": [2, -1, 1, 0]},
                id="and the entries after it follow their volumes through a reverse",
            ),
            pytest.param(
                {"follow": NINETEEN, "ops": [CATALOG_FRAMES]},
                {
                    "ids": " - ".join(TEN_IDS),
                    "imgs": "0 - 1 - 2 - 3 - 4 - 5 - 6 - 7 - 8 - 9",
                    "decode_debt": BETWEEN,
                },
                id="catalog frames go to their points, with points between them",
            ),
            pytest.param(
                {
                    "follow": NINETEEN,
                    "ops": [
                        CATALOG_FRAMES,
                        [
                            "applyDecodeResult",
                            {
                                "cacheId": "cache-1",
                                "slot_indices": BETWEEN,
                                "volumes": [
                                    {"index": i, "decoded": True} for i in BETWEEN
                                ],
                            },
                        ],
                        frames("a b c d e f g h i", BETWEEN),
                    ],
                },
                {
                    "imgs": "0 a 1 b 2 c 3 d 4 e 5 f 6 g 7 h 8 i 9",
                    "render_debt": [],
                    "cache_id": "cache-1",
                    "payload_slots": BETWEEN,
                },
                id="and the points between fill in as they are decoded and rendered",
            ),
            pytest.param(
                {
                    "follow": line(10, 9.0),
                    "ops": [
                        noted(
                            " ".join(TEN_IDS),
                            " ".join(f"V{i}" for i in range(10)),
                            "0 1 2 3 4 5 6 7 8 9",
                        )
                    ],
                },
                {
                    "ids": "pc1:0 - - - - - - - - pc1:9",
                    "labels": "pc1:0 - - - - - - - - pc1:9",
                    "vols": "V0 - - - - - - - - V9",
                    "imgs": "0 - - - - - - - - 9",
                },
                id="a two-ended path takes the first and last of ten catalog volumes",
            ),
        ],
    )
    def test_decoded_and_catalog_volumes_take_the_slots_of_their_points(
        self, spec, expected
    ):
        self.check(spec, expected)

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(
                FOUR,
                {"path_t": [0, 0.333, 0.667, 1], "decode_debt": [], "render_debt": []},
                id="each volume remembers where along the path it was decoded",
            ),
            pytest.param(
                resampled(10, 9.0),
                {
                    "ids": "pc1:0 - - - - - - - - pc1:9",
                    "vols": "E0 I1 I2 - - - - - - E1",
                    "imgs": "p0 p1 p2 - - - - - - p3",
                    "decode_debt": [3, 4, 5, 6, 7, 8],
                },
                id="four points to ten: the old points are the first of the new",
            ),
            pytest.param(
                resampled(10),
                {
                    "ids": "pc1:0 - - - - - - - - pc1:9",
                    "vols": "E0 - - I1 - - I2 - - E1",
                    "imgs": "p0 - - p1 - - p2 - - p3",
                    "decode_debt": [1, 2, 4, 5, 7, 8],
                },
                id="four points to ten, evenly spaced: every third is an old one",
            ),
            pytest.param(
                resampled(6),
                {
                    "ids": "pc1:0 - - - - pc1:9",
                    "vols": "E0 - - - - E1",
                    "imgs": "p0 - - - - p3",
                    "decode_debt": [1, 2, 3, 4],
                },
                id="four points to six: the points between, at new places, owe theirs",
            ),
            pytest.param(
                resampled(12),
                {
                    "ids": "pc1:0 - - - - - - - - - - pc1:9",
                    "labels": "pc1:0 - - - - - - - - - - pc1:9",
                    "imgs": "p0 - - - - - - - - - - p3",
                    "decode_debt": list(range(1, 11)),
                    "render_debt": list(range(1, 11)),
                },
                id="four points to twelve: only the ends keep their frames",
            ),
            pytest.param(
                then(
                    path("pc1:0 - - - - - - - - pc1:9", "V0 - - - - - - - - V9"),
                    TO_FOUR,
                ),
                {"ids": "pc1:0 - - pc1:9", "vols": "V0 - - V9", "decode_debt": [1, 2]},
                id="ten points to four: the ends keep their volumes",
            ),
            pytest.param(
                then(TEN, TO_FOUR),
                {"imgs": "f0 - - f9", "render_debt": [1, 2]},
                id="ten points to four: the ends keep their frames",
            ),
            pytest.param(
                then(TEN, TO_FOUR, frames("a b", [1, 2])),
                {"imgs": "f0 a b f9", "labels": "pc1:0 - - pc1:9", "render_debt": []},
                id="and frames for the two new interiors make every tick active",
            ),
            pytest.param(
                path("a b c", "- - C", "fa - fc"),
                {"undecoded": [0, 1], "decode_debt": [1], "render_debt": [1]},
                id="a slot with a frame and no volume owes no decode",
            ),
        ],
    )
    def test_a_resampled_path_keeps_the_volumes_whose_positions_it_still_has(
        self, spec, expected
    ):
        """Changing the number of points renumbers every slot between the ends. A
        volume stays with the place in latent space it was decoded at: a new point at
        an old place shows it, and a point at a new place owes its own. (Matching by
        slot number or by distance along the path put volumes on points they were not
        decoded for, the volumes left over went to the new point nearest each, which
        decodes another place, and reading the layout off a stale catalog made the
        count of volumes to decode change between two looks at it.)
        """
        self.check(spec, expected)

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(
                then(ASKED, REPLY),
                {"ids": "a b c d", "vols": "A B C D", "decode_debt": []},
                id="nothing changed",
            ),
            pytest.param(
                then(ASKED, ["reverse"], REPLY),
                {"ids": "d c b a", "vols": "D C B A", "decode_debt": []},
                id="reversed",
            ),
            pytest.param(
                then(ASKED, ["lay", ["a", "c", "d"]], REPLY),
                {"ids": "a c d", "vols": "A C D", "decode_debt": []},
                id="a point taken off",
            ),
            pytest.param(
                then(
                    ASKED,
                    ["lay", ["a", "c", "d"]],
                    ["lay", ["a", "b", "c", "d"]],
                    REPLY,
                ),
                {"ids": "a b c d", "vols": "A B C D", "decode_debt": []},
                id="taken off and put back",
            ),
            pytest.param(
                then(
                    ASKED,
                    ["lay", ["a", "c", "d"]],
                    REPLY,
                    ["lay", ["a", "b", "c", "d"]],
                ),
                {"ids": "a b c d", "vols": "A B C D", "decode_debt": []},
                id="taken off, and put back after the reply",
            ),
            pytest.param(
                then(ASKED, ["lay", ["a", "b", "x", "c", "d"]], REPLY),
                {"ids": "a b x c d", "vols": "A B - C D", "decode_debt": [2]},
                id="a point put on",
            ),
            pytest.param(
                then(ASKED, ["setDecoded", 1, None], REPLY),
                {"ids": "a b c d", "vols": "A - C D", "decode_debt": [1]},
                id="a point dragged",
            ),
            pytest.param(
                then(ASKED, ["markStale", 2], REPLY),
                {"ids": "a b c d", "vols": "A B - D", "decode_debt": [2]},
                id="a point gone stale",
            ),
            pytest.param(
                then(ASKED, ["markDecodeRequest", "later", [1]], REPLY),
                {"vols": "- - - -", "decode_debt": [0, 1, 2, 3]},
                id="another decode asked for",
            ),
            pytest.param(
                then(ASKED, ["dropDecodeMarks", "first"], REPLY),
                {"vols": "- - - -", "decode_debt": [0, 1, 2, 3]},
                id="the decode failed",
            ),
            pytest.param(
                then(BETWEEN_ENDS, ["reverse"], REPLY),
                {"ids": "f - - e", "vols": "D C B A", "decode_debt": []},
                id="points with no id, reversed",
            ),
            pytest.param(
                then(BETWEEN_ENDS, ["list", E_TO_F], REPLY),
                {"ids": "e - - f", "vols": "A B C D", "decode_debt": []},
                id="points with no id, the same slots again",
            ),
            pytest.param(
                then(
                    BETWEEN_ENDS,
                    ["lay", [*E_TO_F[:3], point(3, "g", waypoint=True)]],
                    REPLY,
                ),
                {"ids": "e - - g", "vols": "A - - -", "decode_debt": [1, 2, 3]},
                id="points with no id, between ends that changed",
            ),
            pytest.param(
                then(
                    BETWEEN_ENDS,
                    [
                        "lay",
                        [E_TO_F[0], *(point(k / 2) for k in range(1, 6)), E_TO_F[3]],
                    ],
                    REPLY,
                ),
                {
                    "ids": "e - - - - - f",
                    "vols": "A - B - C - D",
                    "decode_debt": [1, 3, 5],
                },
                id="points with no id, the path resampled",
            ),
        ],
    )
    def test_a_decode_lands_on_the_points_it_was_asked_for(self, spec, expected):
        """A decode is asked for every point, and the path changes before its reply:
        each volume goes to the point it was decoded for, wherever the change put it,
        and one taken off gets it when it comes back. A point put on meanwhile owes its
        volume, and so does one dragged or gone stale. A point with no id between two
        waypoints is known by them and by how far between them it is: it keeps its
        decode through a reverse and a resample, and loses it when an end changes. (The
        reply filled the slots by the numbers they had when it was asked for: the path
        could not change until it came.)
        """
        self.check(spec, expected)


# What a path mutation is applied to: a path of points at the particle rows
# ``spec.rows`` (with the ids ``spec.ids``), a volume state whose slots are its points,
# and the page's hooks (each records its argument and returns the value given here).
_MUTATION_JS = """
function cryoRunMutation(spec) {
  var called = [];
  var ids = spec.ids || [];
  var points = (spec.rows || [1, 2, 3]).map(function (row, i) {
    return { id: ids[i] == null ? null : ids[i], row: row, xy: null, waypoint: true };
  });
  var rows = function () { return points.map(function (p) { return p.row; }); };
  var path = {
    kind: "waypoint",
    sampleCount: function () { return points.length; },
    getAnchorRows: rows,
    reverse: function () { points = points.slice().reverse(); },
    setAnchorsFromOrderedRows: function (r) {
      var was = points;
      points = r.map(function (row) {
        return was.find(function (p) { return p.row === row; })
          || { id: null, row: row, xy: null, waypoint: true };
      });
    },
    clearGeometry: function () { points = []; }
  };
  var volumes = new window.CryoTrajectoryVolumeState();
  volumes.followPoints(function () {
    var keys = window.CryoTrajectoryVolumeStateUtils.volumeKeys(points);
    return { points: points, keys: keys };
  });
  if (spec.ids) volumes.replaceSlots(spec.ids, spec.vols || [], []);
  var hooks = {};
  Object.keys(spec.hooks || {}).forEach(function (name) {
    hooks[name] = function (arg) {
      called.push(typeof arg === "string" || Array.isArray(arg) ? [name, arg] : [name]);
      return spec.hooks[name];
    };
  });
  var session = {
    hooks: hooks,
    path: function () { return spec.noPath ? null : path; },
    volumes: function () { return spec.noPath ? null : volumes; }
  };
  var M = window.CryoTrajectoryPathMutations;
  var result = M[spec.mutation[0]].apply(M, spec.mutation.slice(1)).apply(session);
  return {
    result: result,
    rows: rows(),
    called: called,
    ids: volumes.ids(),
    vols: volumes.volumes().map(function (v) { return (v && v.volume_b64) || null; })
  };
}
"""
ABC = path("a b c", "A - -")


@pytest.mark.jsunit
class TestTrajectoryPathMutations:
    """``trajectory_path_mutations.js``: Reverse, a visit order, added points and Clear
    change the path, and with it the slots of its volumes, which are its points."""

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load(
            "trajectory_volume_state.js", "trajectory_path_mutations.js"
        ).define(_MUTATION_JS)

    @pytest.mark.parametrize(
        "spec, expected",
        [
            pytest.param(
                {**ABC, "mutation": ["reverse"]},
                {
                    "result": {"ok": True, "mutation": "reverse"},
                    "rows": [3, 2, 1],
                    "ids": ["c", "b", "a"],
                    "vols": [None, None, "A"],
                },
                id="reverse turns the rows and the slots",
            ),
            pytest.param(
                {"rows": [7], "mutation": ["reverse"]},
                {"result": {"ok": False, "reason": "too-short"}, "rows": [7]},
                id="reverse needs two points",
            ),
            pytest.param(
                {"noPath": True, "mutation": ["reverse"]},
                {"result": {"ok": False, "reason": "no-path"}},
                id="reverse needs a path",
            ),
            pytest.param(
                {**ABC, "mutation": ["visitOrder", "exact", [5]]},
                {
                    "result": {
                        "ok": True,
                        "mutation": "visit-order",
                        "order": "exact",
                        "noop": True,
                    },
                    "rows": [1, 2, 3],
                    "ids": ["a", "b", "c"],
                },
                id="a visit order of one row changes nothing",
            ),
            pytest.param(
                {
                    "mutation": ["visitOrder", "exact", [3, 1, 2]],
                    "hooks": {"setVisitOrderMode": None},
                },
                {
                    "result": {"ok": True, "mutation": "visit-order", "order": "exact"},
                    "rows": [3, 1, 2],
                    "called": [["setVisitOrderMode", "exact"]],
                },
                id="a visit order sets the rows and tells the page",
            ),
            pytest.param(
                {"mutation": ["appendPlotRows", []]},
                {"result": {"ok": False, "reason": "empty"}, "rows": [1, 2, 3]},
                id="no rows to append",
            ),
            pytest.param(
                {
                    "mutation": ["appendPlotRows", [4, 5]],
                    "hooks": {"appendPlotRows": False},
                },
                {
                    "result": {"ok": False, "reason": "append-failed"},
                    "called": [["appendPlotRows", [4, 5]]],
                },
                id="the page could not append",
            ),
            pytest.param(
                {**ABC, "mutation": ["clear"]},
                {"result": {"ok": True, "mutation": "clear"}, "rows": [], "ids": []},
                id="clear empties path and slots",
            ),
        ],
    )
    def test_a_mutation_changes_path_and_slots_together(self, spec, expected):
        got = self.js.evaluate("(spec) => cryoRunMutation(spec)", spec)
        assert {key: got[key] for key in expected} == expected


@pytest.mark.jsunit
class TestTrajectorySessionAndPipeline:
    """``trajectory_session.js`` and ``trajectory_volume_pipeline.js`` pass on what the
    volume state reports; a hook of the page that throws must not stop them."""

    def test_a_cache_reply_follows_volume_identity_without_compacting_ordinals(
        self, dashboard_js
    ):
        js = dashboard_js.load(*TRAJECTORY_JS_MODULES)
        got = js.evaluate(
            """() => {
              const session = new window.CryoTrajectorySession();
              session.path().lay({
                waypoints: [1, 0, 7, 4],
                ids: ["pc1:1", "pc1:0", null, "custom:4"]
              });
              const slots = session.cachedVolumeSlots(
                ["path:0", "pc1:0", "kmeans:4", "pc1:1", null], [1, 0, 3, 1, 2]
              );
              return slots;
            }"""
        )
        assert got == [None, 1, None, 0, 2]

    def test_a_parked_subset_attaches_only_to_its_original_volume_identities(
        self, dashboard_js
    ):
        js = dashboard_js.load(*TRAJECTORY_JS_MODULES)
        got = js.evaluate(
            """() => {
              const session = new window.CryoTrajectorySession();
              const state = session.volumes();
              session.path().lay({
                waypoints: [1, 4, 0],
                ids: ["pc1:1", "custom:4", "pc1:0"]
              });
              const wrong = session.restoreParkedDecode("wrong", ["kmeans:1"], [0]);
              const right = session.restoreParkedDecode("kept", ["pc1:0", "pc1:1"], [2, 0]);
              return {
                wrong, right, cache: state.cacheId(),
                slots: state.subsetSlotIndices(),
                decoded: [0, 1, 2].map((slot) => state.isDecoded(slot)),
                rendered: state.renderedCount()
              };
            }"""
        )
        # Each slot the cache stands behind holds a decoded volume, owed a render.
        assert got == {
            "wrong": None,
            "right": [2, 0],
            "cache": "kept",
            "slots": [2, 0],
            "decoded": [True, False, True],
            "rendered": 0,
        }

    def test_a_catalogue_load_notes_each_volume_for_its_id_in_any_order(
        self, dashboard_js
    ):
        """The catalogue's volumes are noted for their ids, in whatever order it lists
        them: each, and the frame noted for it, stays with its point. (The slots were
        laid from the catalogue's list, and a list in another order dropped every
        frame.)
        """
        js = dashboard_js.load(*TRAJECTORY_JS_MODULES)
        got = js.evaluate(
            """() => {
              const session = new window.CryoTrajectorySession();
              session.path().lay({ waypoints: [0, 1], ids: ["pc1:0", "pc1:1"] });
              session.volumes().replaceSlots(["pc1:0", "pc1:1"], [], ["left", "right"]);
              const shown = (snap) => ({
                images: snap.images,
                volumes: snap.volumes.map((v) => (v && v.volume_b64) || null)
              });
              const loaded = session.acceptCatalogSlots(
                ["pc1:1", "pc1:0"], [{ volume_b64: "V1" }, { volume_b64: "V0" }]
              );
              session.reverse();
              const turned = session.volumes().snapshot();
              return { loaded: shown(loaded), turned: shown(turned) };
            }"""
        )
        assert got == {
            "loaded": {"images": ["left", "right"], "volumes": ["V0", "V1"]},
            "turned": {"images": ["right", "left"], "volumes": ["V1", "V0"]},
        }

    def test_the_session_forwards_the_changes_of_its_volume_state(self, dashboard_js):
        js = dashboard_js.load(*TRAJECTORY_JS_MODULES)
        seen = js.evaluate(
            """() => {
              var st = new window.CryoTrajectoryVolumeState();
              var session = new window.CryoTrajectorySession({ volumes: st });
              session.path().lay({ waypoints: [0, 1], ids: ["a", "b"] });
              var seen = [];
              session.on(function (type, detail) { seen.push([type, detail.reason]); });
              st.replaceSlots(["a", "b"], [], []);
              st.setDecoded(0, { volume_b64: "A" });
              st.setRendered(0, "PNG");
              return seen;
            }"""
        )
        assert seen == [
            ["volumes", "replace"],
            ["volumes", "decode"],
            ["volumes", "render"],
        ]

    def test_a_failing_hook_is_logged_and_the_pipeline_goes_on(self, dashboard_js):
        """Failures on the trajectory page used to vanish: hooks caught their errors
        silently."""
        js = dashboard_js.load("trajectory_volume_pipeline.js")
        out = js.evaluate(
            """() => {
              var logged = [];
              var original = console.error;
              console.error = function () { logged.push(String(arguments[0])); };
              try {
                var p = new CryoTrajectoryVolumePipeline({
                  hooks: { onCancel: function () { throw new Error("boom"); } }
                });
                p.cancel();
                return { logged: logged, busy: p.isBusy() };
              } finally {
                console.error = original;
              }
            }"""
        )
        assert out == {
            "busy": False,
            "logged": ["[cryodrgn] trajectory volume pipeline: onCancel hook failed"],
        }


@pytest.mark.jsunit
class TestRenderedFramesKeptForLater:
    """``trajectory_rendering_heap.js``: ChimeraX frames that left the slider are kept
    under ``cx|<volume>|<view>|<iso>``, so that coming back to a volume needs no new
    render. The frames of a point that was dragged since must not come back."""

    def test_frames_come_back_by_view_or_by_volume_until_the_volume_is_dropped(
        self, dashboard_js
    ):
        js = dashboard_js.load("trajectory_rendering_heap.js")
        got = js.evaluate(
            """() => {
              var heap = new window.CryoTrajectoryRenderingHeap();
              heap.put("cx|a|front|1", "data:image/png;base64,AAAA");
              heap.put("cx|a|side|1", "BBBB");
              heap.put("cx|b|front|1", "CCCC");
              var out = {
                same_view: heap.get("cx|a|front|1"),
                another_view: heap.getForVolume("a", "cx|a|top|1"),
                unknown_volume: heap.getForVolume("z", "cx|z|front|1"),
                kept: heap.size()
              };
              out.dropped = heap.removeForVolume("a");
              out.after = [heap.getForVolume("a", ""), heap.getForVolume("b", "")];
              return out;
            }"""
        )
        assert got == {
            "same_view": "AAAA",
            "another_view": "AAAA",
            "unknown_volume": None,
            "kept": 3,
            "dropped": 2,
            "after": [None, "CCCC"],
        }

    def test_the_frame_used_longest_ago_makes_room_when_the_budget_is_full(
        self, dashboard_js
    ):
        js = dashboard_js.load("trajectory_rendering_heap.js")
        kept = js.evaluate(
            """() => {
              var frame = new Array(400 * 1024 + 1).join("A");
              var heap = new window.CryoTrajectoryRenderingHeap({ maxBytes: 1 << 20 });
              var key = function (v) { return "cx|" + v + "|front|1"; };
              ["a", "b", "c"].forEach(function (v) { heap.put(key(v), frame); });
              heap.get(key("a"));
              heap.put(key("d"), frame);
              return ["a", "b", "c", "d"].filter(function (v) {
                return heap.has(key(v));
              });
            }"""
        )
        assert kept == ["a", "c", "d"]


@pytest.mark.jsunit
class TestVolumeSliderLocksDuringJobs:
    """``trajectory_volume_display.js``: the volume slider and its arrow buttons stay
    disabled for a whole decode or render. A ChimeraX re-render used to leave them
    enabled."""

    def test_the_slider_is_locked_from_the_start_of_a_job_to_its_end(
        self, dashboard_js
    ):
        js = dashboard_js.load("trajectory_volume_display.js")
        steps = js.evaluate(
            """() => {
              function el(tag) { return document.createElement(tag); }
              var slider = el('input'), nav = el('div');
              var prev = el('button'), next = el('button');
              var d = new CryoTrajectoryVolumeDisplay({
                volumeSliderEl: slider,
                volumeSliderTicksEl: el('div'),
                volumeNavEl: nav,
                btnVolPrev: prev,
                btnVolNext: next,
                slotReadyAt: function () { return true; },
                getVolumeNavLabels: function () { return ['A', 'B']; }
              });
              d.backend = 'chimerax';
              d.expectedVolumeCount = 2;
              d.chimeraxImages = ['a', 'b'];
              d.volumes = [{ volume_b64: 'x' }, { volume_b64: 'y' }];
              d._syncVolumeNavChrome();
              var steps = [];
              function look(step) {
                var locked = slider.disabled && prev.disabled && next.disabled
                  && nav.getAttribute('aria-disabled') === 'true';
                var free = !slider.disabled && !prev.disabled;
                steps.push([step, locked ? 'locked' : (free ? 'free' : 'half locked'),
                            slider.title]);
              }
              look('idle');
              d.setVolumeGenerationBusy(true); look('decoding');
              d.setVolumeGenerationBusy(false); look('decoded');
              d.setChimeraxRendering(true, { rerender: true }); look('rendering again');
              d.setChimeraxRendering(false); look('rendered');
              return steps;
            }"""
        )
        told = "Unavailable while volumes are decoding or rendering."
        assert steps == [
            ["idle", "free", ""],
            ["decoding", "locked", told],
            ["decoded", "free", ""],
            ["rendering again", "locked", told],
            ["rendered", "free", ""],
        ]


@pytest.mark.jsunit
class TestTrajectoryScenarioScripts:
    """The scenario scripts of ``tests/dashboard/js/``, each as a test of its own. Their fixtures
    are script objects (display hooks, raycast views, path stores), which is why they
    stay scripts instead of rows of the tables above."""

    @pytest.mark.parametrize(
        "script", dashboard_js_scenario_scripts(), ids=lambda p: p.stem
    )
    def test_scenario_script_passes(self, dashboard_js_page, script: Path) -> None:
        result = run_dashboard_js_scenario_script(
            dashboard_js_page, script, TRAJECTORY_JS_MODULES
        )
        assert result["ok"], "\n".join(
            result.get("logs", []) + [result.get("error", "")]
        )
        assert any(
            f"{script.stem}: ok" in line for line in result["logs"]
        ), f"{script.name} did not reach its success line: {result['logs']}"
