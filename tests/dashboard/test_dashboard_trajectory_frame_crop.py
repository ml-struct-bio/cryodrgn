"""``trajectory_volume_display.js``: the trajectory's ChimeraX frames are shown cut to
one box, the density of all of them, so that a map keeps its scale and place from one
frame to the next. The server draws them whole, from one camera; each new frame makes a
new box when its density reaches further.
"""

import pytest

pytestmark = pytest.mark.jsunit

# Frames drawn in the page: white, with dark squares where the density is.
_HELPERS = r"""
window.frameWith = function (w, h, squares) {
  var c = document.createElement('canvas');
  c.width = w;
  c.height = h;
  var ctx = c.getContext('2d');
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, w, h);
  ctx.fillStyle = '#203040';
  squares.forEach(function (s) { ctx.fillRect(s[0], s[1], s[2] - s[0], s[3] - s[1]); });
  return c.toDataURL('image/png').split(',')[1];
};

// Size and density box of an image (base64 or data URL), as the crop measures it.
window.looked = function (b64) {
  return new Promise(function (resolve) {
    var img = new Image();
    img.onload = function () {
      var c = document.createElement('canvas');
      c.width = img.naturalWidth;
      c.height = img.naturalHeight;
      var ctx = c.getContext('2d');
      ctx.drawImage(img, 0, 0);
      var data = ctx.getImageData(0, 0, c.width, c.height).data;
      resolve({size: [c.width, c.height],
               box: CryoTrajectoryFrameCrop.densityBox(data, c.width, c.height)});
    };
    img.src = CryoTrajectoryFrameCrop.src(b64);
  });
};
"""

A = [100, 100, 160, 160]  # 60 px
B = [220, 200, 300, 300]  # 80 by 100 px


@pytest.fixture
def crop(dashboard_js):
    return dashboard_js.load(
        "cryo_page_pending.js", "trajectory_volume_display.js"
    ).define(_HELPERS)


def box(x0, y0, x1, y1) -> dict:
    return {"x0": x0, "y0": y0, "x1": x1, "y1": y1}


class TestTheOneBox:
    """``sharedBox``: the union of the frames' density, with a margin of 3% of the
    image, made square about its middle and moved back inside the image."""

    def shared(self, crop, measures):
        return crop.evaluate("(m) => CryoTrajectoryFrameCrop.sharedBox(m)", measures)

    def test_the_union_of_the_frames_made_square(self, crop):
        frames = [
            {"w": 400, "h": 400, "box": box(*A)},
            {"w": 400, "h": 400, "box": box(*B)},
        ]
        # Union 100..300 by 100..300, 12 px of margin: 88..312.
        assert self.shared(crop, frames) == {"x": 88, "y": 88, "side": 224}
        wide = [{"w": 400, "h": 400, "box": box(100, 180, 300, 220)}]
        assert self.shared(crop, wide) == {"x": 88, "y": 88, "side": 224}

    def test_a_white_frame_counts_for_nothing(self, crop):
        frames = [
            {"w": 400, "h": 400, "box": box(*A)},
            {"w": 400, "h": 400, "box": None},
        ]
        assert self.shared(crop, frames) == {"x": 88, "y": 88, "side": 84}
        white = [{"w": 400, "h": 400, "box": None}] * 2
        assert self.shared(crop, white) is None

    def test_a_box_at_an_edge_stays_inside_the_image(self, crop):
        corner = [{"w": 400, "h": 400, "box": box(0, 0, 50, 120)}]
        assert self.shared(crop, corner) == {"x": 0, "y": 0, "side": 132}
        far = [{"w": 400, "h": 400, "box": box(380, 300, 400, 400)}]
        assert self.shared(crop, far) == {"x": 288, "y": 288, "side": 112}

    @pytest.mark.parametrize(
        "frames",
        [
            pytest.param(
                [{"w": 400, "h": 400, "box": box(2, 2, 398, 398)}], id="almost whole"
            ),
            pytest.param(
                [
                    {"w": 400, "h": 400, "box": box(*A)},
                    {"w": 500, "h": 500, "box": box(*A)},
                ],
                id="frames of two sizes",
            ),
            pytest.param(
                [{"w": 10, "h": 3, "box": box(0, 0, 10, 3)}], id="no square fits"
            ),
            pytest.param([{"w": 400, "h": 400, "box": box(*A)}, None], id="unread"),
        ],
    )
    def test_frames_left_whole(self, crop, frames):
        assert self.shared(crop, frames) is None


class TestFramesCutToTheBox:
    def test_every_frame_keeps_its_scale_and_place(self, crop):
        """Cut at its own resolution, each frame shows its density as large as it was
        drawn, and as far from the others' as it was; a white frame stays white."""
        seen = crop.evaluate(
            """([a, b]) => {
              var frames = [frameWith(400, 400, [a]), frameWith(400, 400, [b]),
                            frameWith(400, 400, [])];
              return CryoTrajectoryFrameCrop.cropAll(frames).then(function (cut) {
                return Promise.all(cut.map(looked)).then(function (looks) {
                  return {looks: looks, bare: cut.every(function (f) {
                    return f.indexOf('data:') !== 0; })};
                });
              });
            }""",
            [A, B],
        )
        assert seen["bare"]
        side = 224
        assert [look["size"] for look in seen["looks"]] == [[side, side]] * 3
        a, b, white = (look["box"] for look in seen["looks"])
        assert (a["x1"] - a["x0"], a["y1"] - a["y0"]) == (60, 60)
        assert (b["x1"] - b["x0"], b["y1"] - b["y0"]) == (80, 100)
        assert (b["x0"] - a["x0"], b["y0"] - a["y0"]) == (120, 100)
        assert (a["x0"], a["y0"]) == (100 - 88, 100 - 88)
        assert white is None

    def test_frames_with_density_almost_everywhere_are_sent_as_they_are(self, crop):
        """The stand-in renders of the tests name their volume in their first pixels."""
        same = crop.evaluate(
            """() => {
              var frames = [frameWith(10, 3, [[0, 0, 10, 3]]),
                            frameWith(10, 3, [[0, 0, 9, 3]])];
              return CryoTrajectoryFrameCrop.cropAll(frames).then(function (cut) {
                return cut[0] === frames[0] && cut[1] === frames[1];
              });
            }"""
        )
        assert same


class TestTheViewerShowsFramesCut:
    def test_a_new_frame_makes_a_new_box_for_all(self, crop):
        """The first frame alone is cut to its own density; a second that reaches
        further makes the box larger, and the first is shown again cut to it. While the
        box is worked out, the image says so (``data-crop-owed``), and the page holds
        it as work not done (``CryoPagePending``)."""
        seen = crop.evaluate(
            """([a, b]) => {
              var viewport = document.createElement('div');
              document.body.appendChild(viewport);
              var d = new CryoTrajectoryVolumeDisplay({viewportEl: viewport});
              d.backend = 'chimerax';
              d.expectedVolumeCount = 2;
              var first = frameWith(400, 400, [a]), second = frameWith(400, 400, [b]);
              function settled() {
                return new Promise(function (resolve) {
                  (function look() {
                    var img = document.getElementById('vslice-chimerax-preview');
                    if (img && !img.dataset.cropOwed && !d.frameCropOwed()) {
                      return resolve(img.src);
                    }
                    setTimeout(look, 10);
                  })();
                });
              }
              var out = {};
              d.setChimeraxImageAt(0, first);
              var img = document.getElementById('vslice-chimerax-preview');
              out.owed = img.dataset.cropOwed || null;
              out.pending = CryoPagePending.reasons();
              return settled().then(looked).then(function (one) {
                out.alone = one;
                d.setChimeraxImageAt(1, second);
                d.chimeraxFocusIndex = 0;
                d._renderChimerax();
                return settled();
              }).then(looked).then(function (both) {
                out.both = both;
                return new Promise(function (resolve) { setTimeout(resolve, 0); });
              }).then(function () {
                out.after = CryoPagePending.count();
                return out;
              });
            }""",
            [A, B],
        )
        assert seen["owed"] == "1"
        assert (seen["pending"], seen["after"]) == (["frame crop"], 0)
        alone, both = seen["alone"], seen["both"]
        assert alone["size"] == [84, 84]  # 60 px of density, 12 px of margin
        assert both["size"] == [224, 224]
        for look in (alone, both):
            b = look["box"]
            assert (b["x1"] - b["x0"], b["y1"] - b["y0"]) == (60, 60)
