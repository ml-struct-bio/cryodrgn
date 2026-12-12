"""``chimerax_animation.trajectory_frame_dpi``: a trajectory's frames are framed on
their grid's box, which ChimeraX fits from further away when the box is seen askew.
They are drawn larger by as much, so that a map keeps its pixels.
"""

import numpy as np
import pytest

from cryodrgn.dashboard import chimerax_animation as cx
from cryodrgn.mrcfile import write_mrc

# How much further from the box's centre ChimeraX 1.9 puts the camera after ``view``
# with the outline box of a cubic map shown (dec08_crop/probe/dirs.py), against the
# standard view.
MEASURED = {
    "x30 y20": ([("x", 30.0), ("y", 20.0)], 1.3086),
    "y45": ([("y", 45.0)], 1.1154),
    "x45 y45": ([("x", 45.0), ("y", 45.0)], 1.4083),
    "x35.26 y45": ([("x", 35.26), ("y", 45.0)], 1.3938),
    "z45": ([("z", 45.0)], 1.3267),
    "x90": ([("x", 90.0)], 1.0),
    "x10": ([("x", 10.0)], 1.0850),
}


@pytest.fixture(scope="module")
def cube(tmp_path_factory) -> str:
    path = str(tmp_path_factory.mktemp("frame_size") / "cube.mrc")
    write_mrc(path, np.zeros((16, 16, 16), dtype=np.float32), Apix=2.5)
    return path


@pytest.mark.parametrize("turns, further", MEASURED.values(), ids=MEASURED.keys())
def test_frames_seen_askew_are_drawn_larger_by_as_much_as_chimerax_moves_away(
    cube, turns, further
):
    expected = min(
        cx.TRAJECTORY_FRAME_MAX_DPI, round(cx.TRAJECTORY_FRAME_DPI * further)
    )
    assert cx.trajectory_frame_dpi(cube, view_turns=turns) == expected


def test_a_camera_gives_the_size_of_the_turns_it_was_drawn_from(cube):
    """The camera ChimeraX reported after ``turn x 30`` and ``turn y 20``."""
    camera = (
        "0.93969,-2.4177e-09,-0.34202,-206.65,0.17101,0.86603,0.46985,677.3,"
        "0.2962,-0.5,0.8138,1051.8"
    )
    turned = cx.trajectory_frame_dpi(cube, view_turns=[("x", 30.0), ("y", 20.0)])
    assert cx.trajectory_frame_dpi(cube, view_matrix_camera=camera) == turned == 183


def test_the_standard_view_and_an_unreadable_file_keep_the_standard_size(tmp_path):
    assert cx.trajectory_frame_dpi(str(tmp_path / "none.mrc")) == 140
    flat = str(tmp_path / "flat.mrc")
    write_mrc(flat, np.zeros((4, 16, 16), dtype=np.float32), Apix=1.0)
    assert cx.trajectory_frame_dpi(flat) == 140
    # A flat box seen edge on is fitted from as far as one seen face on, or further.
    assert cx.trajectory_frame_dpi(flat, view_turns=[("x", 90.0)]) >= 140
