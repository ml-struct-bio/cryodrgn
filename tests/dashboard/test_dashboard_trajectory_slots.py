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

# ``cryoRunState(spec)`` builds a path's slots, applies ``spec.ops`` (each the name of a
# method of the volume state and its arguments) and returns what the tables compare.
_VOLUME_STATE_JS = """
function cryoRunState(spec) {
  var st = new window.CryoTrajectoryVolumeState();
  if (spec.seed) st.seedCompactCatalog.apply(st, spec.seed);
  else st.replaceSlots(spec.ids, spec.vols, spec.imgs, spec.xy || []);
  (spec.stale || []).forEach(function (i) { st.markStale(i); });
  (spec.ops || []).forEach(function (op) {
    if (op[0] === "applyOwnPayloadAsRender") st.applyRenderResult(st.toPayload());
    else if (typeof st[op[0]] !== "function") throw new Error("no operation " + op[0]);
    else st[op[0]].apply(st, op.slice(1));
  });
  var slots = [];
  for (var i = 0; i < st.slotCount(); i++) slots.push(i);
  var each = function (fn) { return slots.map(fn); };
  var session = new window.CryoTrajectorySession({ volumes: st });
  return {
    ids: each(function (i) { return st.slotIdAt(i); }),
    labels: each(function (i) { return st.tickLabelAt(i); }),
    vols: st.volumes().map(function (v) { return (v && v.volume_b64) || null; }),
    imgs: st.images(),
    path_t: st.volumes().map(function (v) {
      return v && v.path_t != null ? Number(Number(v.path_t).toFixed(3)) : null;
    }),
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


def evenly(n: int, span: float = 3.0) -> list:
    """``n`` evenly spaced samples along the x axis, as the resampler emits them."""
    return [[(i * span) / (n - 1), 0.0] for i in range(n)]


def frames(imgs: str, slots=None) -> list:
    """A render result: frames for the whole path, or for the slots named."""
    result = {"images": words(imgs)}
    return [
        "applyRenderResult",
        result if slots is None else {**result, "slot_indices": slots},
    ]


ENDS = {"compactIds": ["pc1:0", "pc1:9"]}
# Four points between two catalog volumes, all decoded and shown.
FOUR = path("pc1:0 - - pc1:9", "E0 I1 I2 E1", "p0 p1 p2 p3", xy=evenly(4))
# The ten slots of the path the page opens on, only its two ends decoded and shown.
TEN = path(
    "pc1:0 - - - - - - - - pc1:9",
    "V0 - - - - - - - - V9",
    "f0 - - - - - - - - f9",
    xy=evenly(10, 9.0),
)
TO_FOUR = ["alignToPath", None, {"pathN": 4, "nAnchors": 2, "nInterp": 2, **ENDS}]
# The same change with the four points as the page draws them.
TO_FOUR_DRAWN = [
    "alignToPath",
    None,
    {
        **TO_FOUR[2],
        "pathXY": evenly(4, 9.0),
        "pathSamples": [
            {"xy": xy, "membership": {0: "pc1:0", 3: "pc1:9"}.get(i)}
            for i, xy in enumerate(evenly(4, 9.0))
        ],
    },
]
# A path whose second point was dragged away from where its volume was rendered.
DRAGGED = path("pc1:0 - - pc1:3", "V - - V", "f0 f1 f2 f3", stale=[1])
# A fully shown path that still carries the slot list of an earlier partial decode.
LEFTOVER = then(
    path("pc1:0 - - pc1:9", "V0 * * V9", "f0 f1 f2 f9", xy=evenly(4)),
    ["setSubsetSlotIndices", [1, 2]],
)
# Ten catalog frames and a point between each two: nineteen slots.
TEN_IDS = [f"pc1:{i}" for i in range(10)]
NINETEEN = {"pathN": 19, "nAnchors": 10, "nInterp": 1}
BETWEEN = list(range(1, 19, 2))


def resampled(xy: list) -> dict:
    return then(FOUR, ["realignToPathXy", xy, ENDS])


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
              var st = new window.CryoTrajectoryVolumeState();
              st.replaceSlots(
                ["a", "b", "c", "d"],
                [{volume_b64: "V"}, {decoded: true}, null, {volume_b64: "V"}],
                ["f", null, null, null]
              );
              var vtk = new window.CryoTrajectorySession({
                volumes: st,
                hooks: { volumeBackend: function () { return "vtk"; } }
              });
              var chimera = new window.CryoTrajectorySession({ volumes: st });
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
            pytest.param(
                then(
                    path("a b c", "A - C", "fa - fc"), ["alignToIds", ["c", "a", "d"]]
                ),
                {"ids": "c a d", "vols": "C A -", "imgs": "fc fa -"},
                id="a new order of ids",
            ),
            pytest.param(
                then(
                    path("a b c", "A - C", "fa - fc"),
                    ["alignToIds", ["c", "a", "d"]],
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
                    ["alignToIds", ["pc1:0", "pc1:1", "pc1:2", "pc1:9"]],
                ),
                {"vols": "V0 - - V9", "imgs": "f0 - - f9", "decode_debt": [1, 2]},
                id="ids the path had dropped come back empty",
            ),
            pytest.param(
                {
                    "seed": [
                        ["k0", "k1", "k2"],
                        [{"volume_b64": b} for b in ("K0", "K1", "K2")],
                        ["f0", "f1", None],
                        {"pathN": 5, "nAnchors": 3, "nInterp": 1},
                    ],
                    "ops": [["reverseCompactCatalog", {}]],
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
                    ["setSubsetSlotIndices", [1, 3]],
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
        ],
    )
    def test_rendered_frames_land_on_the_slots_they_were_rendered_for(self, spec, imgs):
        """ChimeraX frames arrive as a full-path list or as a short list with the slots
        it is for. Taking one for the other lost frames already shown, or put one
        frame on two neighbouring slider positions; a late reply for a path the user
        had shortened made the slider grow back."""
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
                {"seed": [TEN_IDS, [], words("0 1 2 3 4 5 6 7 8 9"), NINETEEN]},
                {
                    "ids": " - ".join(TEN_IDS),
                    "imgs": "0 - 1 - 2 - 3 - 4 - 5 - 6 - 7 - 8 - 9",
                    "decode_debt": BETWEEN,
                },
                id="catalog frames are spread over a path with points between them",
            ),
            pytest.param(
                {
                    "seed": [TEN_IDS, [], words("0 1 2 3 4 5 6 7 8 9"), NINETEEN],
                    "ops": [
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
                    "seed": [
                        TEN_IDS,
                        [{"volume_b64": f"V{i}"} for i in range(10)],
                        words("0 1 2 3 4 5 6 7 8 9"),
                        {"pathN": 10, "nAnchors": 2, "nInterp": 8},
                    ]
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
                resampled([[float(i), 0.0] for i in range(10)]),
                {
                    "ids": "pc1:0 - - - - - - - - pc1:9",
                    "vols": "E0 I1 I2 - - - - - - E1",
                    "imgs": "p0 p1 p2 - - - - - - p3",
                    "decode_debt": [3, 4, 5, 6, 7, 8],
                },
                id="four points to ten: the old points are the first of the new",
            ),
            pytest.param(
                resampled(evenly(10)),
                {
                    "ids": "pc1:0 - - - - - - - - pc1:9",
                    "vols": "E0 - - I1 - - I2 - - E1",
                    "imgs": "p0 - - p1 - - p2 - - p3",
                    "decode_debt": [1, 2, 4, 5, 7, 8],
                },
                id="four points to ten, evenly spaced: every third is an old one",
            ),
            pytest.param(
                resampled(evenly(6)),
                {
                    "ids": "pc1:0 - - - - pc1:9",
                    "vols": "E0 - I1 I2 - E1",
                    "imgs": "p0 - p1 p2 - p3",
                    "decode_debt": [1, 4],
                },
                id="four points to six: old interiors move to the nearest new point",
            ),
            pytest.param(
                resampled(evenly(12)),
                {
                    "ids": "pc1:0 - - - - - - - - - - pc1:9",
                    "labels": "pc1:0 - - - - - - - - - - pc1:9",
                    "imgs": "p0 - - - p1 - - p2 - - - p3",
                    "decode_debt": [1, 2, 3, 5, 6, 8, 9, 10],
                    "render_debt": [1, 2, 3, 5, 6, 8, 9, 10],
                },
                id="four points to twelve: all frames stay, only the ends are catalog",
            ),
            pytest.param(
                then(
                    FOUR,
                    [
                        "rematchToPath",
                        [
                            {"xy": xy, "membership": {0: "pc1:0", 11: "pc1:9"}.get(i)}
                            for i, xy in enumerate(evenly(12))
                        ],
                        {"ids": words("pc1:0 - - - - - - - - - - pc1:9"), **ENDS},
                    ],
                ),
                {
                    "ids": "pc1:0 - - - - - - - - - - pc1:9",
                    "vols": "E0 - - - I1 - - I2 - - - E1",
                    "decode_debt": [1, 2, 3, 5, 6, 8, 9, 10],
                },
                id="the same for a path that names only its ends",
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
                then(TEN, TO_FOUR_DRAWN),
                {"imgs": "f0 - - f9", "render_debt": [1, 2]},
                id="ten points to four on the plot: the ends keep their frames",
            ),
            pytest.param(
                then(TEN, TO_FOUR_DRAWN, frames("a b", [1, 2])),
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
        """Changing the number of points renumbers every slot between the ends. Volumes
        follow their position in latent space: matching by slot number or by distance
        along the path put volumes on points they were not decoded for, and reading
        the layout off a stale catalog made the count of volumes to decode change
        between two looks at it."""
        self.check(spec, expected)

    @pytest.mark.parametrize(
        "call, result",
        [
            ("anchorSlotIndices(10, 1, 19)", [0, 2, 4, 6, 8, 10, 12, 14, 16, 18]),
            ("anchorSlotIndices(2, 8, 10)", [0, 9]),
            ("anchorSlotIndices(3, 0, 3)", [0, 1, 2]),
            ("anchorSlotIndices(4, 2, 5)", [0, 3]),
            ("anchorSlotIndices(1, 4, 9)", []),
            ("permuteArray(['x', 'y'], [1, 0, 2])", ["y", "x", None]),
        ],
        ids=[
            "ten anchors, a point between each",
            "two ends of ten points",
            "anchors only",
            "anchors beyond the path are left out",
            "one anchor is no path",
            "a reorder pads what it has no entry for",
        ],
    )
    def test_where_the_anchors_of_a_path_sit_among_its_slots(self, call, result):
        utils = "window.CryoTrajectoryVolumeStateUtils."
        assert self.js.evaluate(f"() => {utils}{call}") == result


# What a path mutation is applied to: the path's particle rows, the slots of its volumes
# and the page's hooks (each records its argument and returns the value given here).
_MUTATION_JS = """
function cryoRunMutation(spec) {
  var called = [];
  var rows = (spec.rows || [1, 2, 3]).slice();
  var path = {
    kind: "waypoint",
    sampleCount: function () { return rows.length; },
    getAnchorRows: function () { return rows.slice(); },
    reverse: function () { rows.reverse(); },
    setAnchorsFromOrderedRows: function (r) { rows = r.slice(); },
    clearGeometry: function () { rows = []; }
  };
  var volumes = new window.CryoTrajectoryVolumeState();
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
    rows: rows,
    called: called,
    ids: volumes.ids(),
    vols: volumes.volumes().map(function (v) { return (v && v.volume_b64) || null; })
  };
}
"""
ABC = path("a b c", "A - -")


@pytest.mark.jsunit
class TestTrajectoryPathMutations:
    """``trajectory_path_mutations.js``: Reverse, a visit order, added points and Clear,
    each changing the path and the slots of its volumes in one step."""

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
                {
                    **ABC,
                    "mutation": ["reverse"],
                    "hooks": {
                        "shouldReverseCompactCatalog": True,
                        "reverseCompactCatalogVolumes": True,
                    },
                },
                {
                    "rows": [3, 2, 1],
                    "called": [
                        ["shouldReverseCompactCatalog"],
                        ["reverseCompactCatalogVolumes"],
                    ],
                    "ids": ["a", "b", "c"],
                },
                id="reverse leaves catalog slots to the page when it asks for them",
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
                    "hooks": {
                        "reorderSelectionFromRows": None,
                        "setVisitOrderMode": None,
                    },
                },
                {
                    "result": {"ok": True, "mutation": "visit-order", "order": "exact"},
                    "rows": [3, 1, 2],
                    "called": [
                        ["reorderSelectionFromRows", [3, 1, 2]],
                        ["setVisitOrderMode", "exact"],
                    ],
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
            pytest.param(
                {**ABC, "mutation": ["alignVolumes", ["only"]]},
                {
                    "result": {
                        "ok": True,
                        "mutation": "align-volumes",
                        "cleared": True,
                    },
                    "ids": [],
                },
                id="fewer than two ids clear the slots",
            ),
            pytest.param(
                {**ABC, "mutation": ["alignVolumes", ["c", "b", "a"]]},
                {
                    "result": {"ok": True, "mutation": "align-volumes", "count": 3},
                    "ids": ["c", "b", "a"],
                    "vols": [None, None, "A"],
                },
                id="slots follow a new order of ids",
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
              session.volumes().replaceSlots(["pc1:1", "pc1:0", null, "custom:4"]);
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
              state.replaceSlots(["pc1:1", "custom:4", "pc1:0"]);
              const wrong = session.restoreParkedDecode("wrong", ["kmeans:1"], [0]);
              const right = session.restoreParkedDecode("kept", ["pc1:0", "pc1:1"], [2, 0]);
              return {
                wrong, right, cache: state.cacheId(),
                slots: state.subsetSlotIndices(), ready: state.snapshot().ready
              };
            }"""
        )
        assert got == {
            "wrong": None,
            "right": [2, 0],
            "cache": "kept",
            "slots": [2, 0],
            "ready": False,
        }

    def test_catalogue_loads_keep_frames_only_for_the_same_ordered_set(
        self, dashboard_js
    ):
        js = dashboard_js.load(*TRAJECTORY_JS_MODULES)
        got = js.evaluate(
            """() => {
              const session = new window.CryoTrajectorySession();
              session.volumes().replaceSlots(["pc1:0", "pc1:1"], [], ["left", "right"]);
              const same = session.acceptCatalogSlots(["pc1:0", "pc1:1"], []);
              const next = session.acceptCatalogSlots(["pc1:1", "pc1:0"], []);
              return {same: same.images, next: next.images};
            }"""
        )
        assert got == {"same": ["left", "right"], "next": [None, None]}

    def test_the_session_forwards_the_changes_of_its_volume_state(self, dashboard_js):
        js = dashboard_js.load(*TRAJECTORY_JS_MODULES)
        seen = js.evaluate(
            """() => {
              var st = new window.CryoTrajectoryVolumeState();
              var session = new window.CryoTrajectorySession({ volumes: st });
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
class TestDirectTraceFlags:
    """``trajectory_direct_trace_ui.js``: which slider ticks of a direct trace are
    stale, detached or dragged. Reversing the trace has to carry each flag to the
    mirrored slot; one dropped or misplaced leaves the slider on the wrong volume."""

    @pytest.fixture(autouse=True)
    def _load(self, dashboard_js):
        self.js = dashboard_js.load("trajectory_direct_trace_ui.js")

    @pytest.mark.parametrize(
        "n, mirrored", [(0, []), (1, [0]), (2, [1, 0]), (5, [4, 3, 2, 1, 0]), (-3, [])]
    )
    def test_reversing_maps_each_slot_to_its_mirror(self, n, mirrored):
        got = self.js.evaluate(
            "(n) => window.CryoDirectTraceUiState.reversePermutation(n)", n
        )
        assert got == mirrored

    @pytest.mark.parametrize(
        "flagged, n, times, after",
        [
            ({"0": True, "3": True}, 4, 1, {"0": True, "3": True}),
            ({"1": True}, 5, 1, {"3": True}),
            ({"0": False, "2": True, "9": True, "-1": True}, 4, 1, {"1": True}),
            ({"0": True}, 0, 1, {}),
            ({"0": True}, 1, 1, {}),
            ({"2": True}, 6, 2, {"2": True}),
        ],
        ids=[
            "the two ends swap",
            "an interior flag moves to its mirror",
            "unset and out-of-range flags are dropped",
            "no slots, no flags",
            "one slot has no order to keep flags for",
            "reversed twice, a flag is back where it was",
        ],
    )
    def test_flags_move_with_their_slots_when_a_trace_is_reversed(
        self, flagged, n, times, after
    ):
        got = self.js.evaluate(
            """([flagged, n, times]) => {
              var U = window.CryoDirectTraceUiState;
              for (var i = 0; i < times; i++) {
                flagged = U.remapIndexFlags(flagged, U.reversePermutation(n));
              }
              return flagged;
            }""",
            [flagged, n, times],
        )
        assert got == after

    @pytest.mark.parametrize(
        "projected, stale",
        [(False, 1), (True, 3)],
        ids=["UI reverses", "Session reversed"],
    )
    def test_a_reversed_trace_keeps_each_kind_of_flag_apart(self, projected, stale):
        got = self.js.evaluate(
            """([projected, stale]) => {
              var ui = new window.CryoDirectTraceUiState();
              ui.markStale(stale).markDetached(0).markDragInvalidated(3);
              ui.reverseInvalidationMaps(5, {staleAlreadyReversed: projected});
              var at = function (fn) {
                return [0, 1, 2, 3, 4].filter(function (i) { return ui[fn](i); });
              };
              return {
                stale: at("isStale"),
                detached: at("isDetached"),
                dragged: at("isDragInvalidated")
              };
            }""",
            [projected, stale],
        )
        assert got == {"stale": [3], "detached": [4], "dragged": [1]}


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
