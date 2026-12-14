"""The GPU suite's journeys beyond those of ``gpu_suite.py``, which always collects
this file; CI never does (it collects ``test_*.py`` files only).

- The trajectory creator's GIF dialog in a Chromium on the GPU that keeps its own limit
  of active WebGL contexts (16; the tests raise it to 32): each frame draws the plot
  again with ``Plotly.toImage``, which takes a context of its own.
- Fifty volumes of 128 px decoded on the GPUs and loaded into the 3-D viewer, whose
  cached volumes come in several replies: each slot is drawn.
"""

import io
import time

import numpy as np
import pytest

from cryodrgn.dashboard import routes_analysis
from cryodrgn.dashboard.data import load_experiment

from tests.dashboard.browser_support import WatchedBrowser
from tests.dashboard.conftest import _playwright_chromium_launch_kwargs
from tests.dashboard.gpu_suite import (
    DRGNAI,
    TIMEOUT_MS,
    _is_the_decode,
    centres,
    chimerax,
    exp,
    live_url,
    run,
)
from tests.dashboard.interface_pages import VIEWPORT
from tests.dashboard.interface_pages.trajectory import TrajectoryPage
from tests.dashboard.volumes_support import drgnai_run

# The fixtures of ``gpu_suite.py`` this file uses.
__all__ = ["centres", "chimerax", "exp", "live_url", "run"]

# The option by which the tests raise Chromium's limit of active WebGL contexts.
RAISED_LIMIT = "--max-active-webgl-contexts="

# What Chromium says when it drops the oldest of its WebGL contexts for a new one.
TOO_MANY_CONTEXTS = "Too many active WebGL contexts"


def frames_of(gif: bytes) -> list:
    """The frames of a GIF, as RGB arrays."""
    from PIL import Image

    movie = Image.open(io.BytesIO(gif))
    frames = []
    for i in range(movie.n_frames):
        movie.seek(i)
        frames.append(np.asarray(movie.convert("RGB"), dtype=np.int16))

    return frames


def particles_drawn(picture: np.ndarray) -> int:
    """How many pixels of a picture of the trajectory creator's plot are of its
    particles, which WebGL draws: the light grey of their markers, away from the path,
    its marks, the axes and the text (all darker or in colour) and their edges.
    """
    from scipy.ndimage import maximum_filter

    spread = picture.max(axis=2) - picture.min(axis=2)
    grey = picture.mean(axis=2)
    marks = maximum_filter((grey < 150) | (spread > 40), size=9)

    return int(((grey >= 150) & (grey <= 228) & (spread <= 16) & ~marks).sum())


# Of the hundred particles of the fixture run, a plot that draws them shows at least
# this many pixels of them away from the path and the axes (about a hundred).
PARTICLE_PIXELS = 30


@pytest.fixture(scope="module")
def chromium_at_its_own_limit(playwright_instance):
    """Chromium on the GPU as the suite starts it, but with its own limit of active
    WebGL contexts, not the one the tests raise it to.
    """
    kwargs = _playwright_chromium_launch_kwargs()
    raised = [a for a in kwargs["args"] if a.startswith(RAISED_LIMIT)]
    kwargs["args"] = [a for a in kwargs["args"] if a not in raised]
    browser = playwright_instance.chromium.launch(**kwargs)
    yield WatchedBrowser(browser), raised
    browser.close()


class TestTheGifDialogAtChromiumsOwnWebglLimit:
    """A user on a machine with GPUs, in a Chromium that keeps its own limit of 16
    active WebGL contexts: the GIF dialog draws each frame's plot with
    ``Plotly.toImage``, which takes a context of its own each time, beside the page's
    plot and its 3-D viewer.
    """

    @pytest.mark.gpu_tier("long")
    def test_every_frame_of_three_previews_is_drawn_and_so_is_the_page(
        self, chromium_at_its_own_limit, live_url, record_property
    ):
        """Thirty frames in all: well past the limit. Chromium on SwiftShader stopped
        drawing a WebGL plot after about ten of them, whatever its limit.
        """
        browser, raised = chromium_at_its_own_limit
        context = browser.new_context(viewport=VIEWPORT)
        page = context.new_page()
        page.set_default_timeout(TIMEOUT_MS)
        said = []
        page.on("console", lambda message: said.append(message.text))
        traj = TrajectoryPage(page, live_url, timeout_ms=TIMEOUT_MS).open()
        traj.decode()
        traj.choose_viewer("vtk")
        viewer_before = traj.viewer_picture()
        plot_before = particles_drawn(_picture(page, "#scatter"))
        traj.open_gif_dialog()
        previews = [frames_of(traj.gif_preview())]
        for fps in (6, 8):
            traj.set_gif(fps=fps)
            previews.append(frames_of(traj.gif_preview()))
        traj.close_gif_dialog()
        plot_after = particles_drawn(_picture(page, "#scatter"))
        traj.slider_key("End")
        traj.settle()
        viewer_after = traj.viewer_picture(after=viewer_before)
        state = traj.state("error_line", "dialogs")
        context.close()

        # The plot is the left half of a frame, the volume the right.
        drawn = [
            [particles_drawn(frame[:, : frame.shape[1] // 2]) for frame in frames]
            for frames in previews
        ]
        record_property(
            "the GIF dialog at 16 WebGL contexts: particle pixels of each frame", drawn
        )
        record_property(
            "the GIF dialog at 16 WebGL contexts: particle pixels of the page's plot, "
            "before and after",
            (plot_before, plot_after),
        )
        lost = [text for text in said if TOO_MANY_CONTEXTS in text]
        record_property(
            "the GIF dialog at 16 WebGL contexts: contexts dropped", len(lost)
        )
        first = drawn[0][0]
        assert {
            "the tests' raised limit left out": len(raised),
            "frames": [len(frames) for frames in previews],
            "the first frame's particles": first >= PARTICLE_PIXELS,
            "each frame's particles": [
                [count >= first // 2 for count in counts] for counts in drawn
            ],
            "each frame's volume drawn": [
                [bool(frame[:, frame.shape[1] // 2 :].std() > 5) for frame in frames]
                for frames in previews
            ],
            "the page's particles before": plot_before >= PARTICLE_PIXELS,
            "the page's particles after": plot_after >= plot_before // 2,
            "the 3-D viewer draws after": bool(viewer_after.std() > 5),
            "the page": state,
        } == {
            "the tests' raised limit left out": 1,
            "frames": [10] * 3,
            "the first frame's particles": True,
            "each frame's particles": [[True] * 10] * 3,
            "each frame's volume drawn": [[True] * 10] * 3,
            "the page's particles before": True,
            "the page's particles after": True,
            "the 3-D viewer draws after": True,
            "the page": {"error_line": "", "dialogs": []},
        }


def _picture(page, selector: str) -> np.ndarray:
    """A screenshot of an element of the page, as an RGB array."""
    from PIL import Image

    png = page.locator(selector).screenshot()

    return np.asarray(Image.open(io.BytesIO(png)).convert("RGB"), dtype=np.int16)


# ---------------------------------------------------------------------------
# Fifty volumes of 128 px in the 3-D viewer
# ---------------------------------------------------------------------------

# A path of fifty particles typed in, none of them at a k-means centre (whose volumes
# analyze made).
FIFTY = 50


@pytest.fixture(scope="module")
def drgnai_128(dashboard_workdir, exp, tmp_path_factory) -> str:
    """A DRGN-AI run of a box of 128: the 3-D viewer's own box."""
    params = dict(DRGNAI, resolution=129, z_dim=int(exp.z.shape[1]))
    folder = tmp_path_factory.mktemp("gpu_suite_128") / "run"

    return drgnai_run(
        dashboard_workdir,
        str(folder),
        params=params,
        norm=False,
        device="cuda:0",
        analyze_volumes=True,
    )


class TestFiftyVolumesInThe3dViewer:
    """A user decodes a path of fifty volumes of 128 px for the 3-D viewer: the server
    sends them in several replies (one string of the page's holds at most 2**29 - 24
    characters, which forty-eight such volumes pass), and the viewer draws each slot.
    """

    @pytest.mark.gpu_tier("long")
    def test_every_slot_of_a_path_of_fifty_is_drawn(
        self, browser_page, drgnai_128, chimerax, centres, record_property
    ):
        from tests.dashboard.conftest import dashboard_live_server

        big = load_experiment(drgnai_128)
        centred = {int(p) for p in big.all_indices[centres[0]]}
        particles = [int(p) for p in big.all_indices if int(p) not in centred]
        particles = particles[:FIFTY]
        parts = []
        payloads = routes_analysis.trajectory_volume_b64_list_from_cache

        def sending(*args, **kwargs):
            out, total = payloads(*args, **kwargs)
            parts.append((len(out), sum(len(v["volume_b64"]) for v in out)))

            return out, total

        with (
            pytest.MonkeyPatch.context() as mp,
            dashboard_live_server(drgnai_128) as url,
        ):
            # The server runs in this process: its replies are read before they go.
            mp.setattr(
                routes_analysis, "trajectory_volume_b64_list_from_cache", sending
            )
            browser_page.set_default_timeout(TIMEOUT_MS)
            traj = TrajectoryPage(browser_page, url, timeout_ms=TIMEOUT_MS).open()
            traj.choose_tab("direct")
            traj.choose_viewer("vtk")
            traj.type_anchors(particles)
            traj.settle()
            started = time.monotonic()
            with browser_page.expect_response(
                _is_the_decode, timeout=TIMEOUT_MS
            ) as decoding:
                traj.decode()
            assert decoding.value.status == 200, decoding.value.text()
            traj.settle()
            took = time.monotonic() - started
            state = traj.state("showing", "ready", "error_line")
            pictures = []
            for key in ["Home"] + ["ArrowRight"] * (len(state["ready"]) - 1):
                traj.slider_key(key)
                traj.settle()
                pictures.append(
                    traj.viewer_picture(after=pictures[-1] if pictures else None)
                )

        record_property(
            "fifty volumes of 128 px: decoded and loaded (s)", round(took, 2)
        )
        record_property(
            "fifty volumes of 128 px: the replies (volumes, base64 characters)", parts
        )
        assert {
            "state": state,
            "volumes sent": sum(count for count, _ in parts),
            "replies": len(parts) > 1,
            "each slot drawn": [bool(p.std() > 5) for p in pictures],
        } == {
            "state": {"showing": "3d", "ready": [True] * FIFTY, "error_line": ""},
            "volumes sent": FIFTY,
            "replies": True,
            "each slot drawn": [True] * FIFTY,
        }
