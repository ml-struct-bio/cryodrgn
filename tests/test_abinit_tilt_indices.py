"""``cryodrgn abinit`` index filters on a tilt series.

``--ind`` selects particles, as it does for ``train_vae`` and
``backproject_voxel``. ``--tilt-ind`` selects tilt-image rows, which is how
``--ind`` used to behave for this command.
"""

from __future__ import annotations

import numpy as np
import pytest

from cryodrgn.dataset import TiltSeriesData


def _write_star(path) -> None:
    lines = [
        "data_particles",
        "",
        "loop_",
        "_rlnGroupName #1",
        "_rlnImageName #2",
        "p0 0@stack.mrcs",
        "p0 1@stack.mrcs",
        "p0 2@stack.mrcs",
        "p1 3@stack.mrcs",
        "p1 4@stack.mrcs",
        "p2 5@stack.mrcs",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_particle_ind_expands_to_every_tilt_of_those_particles(tmp_path) -> None:
    star = tmp_path / "particles.star"
    _write_star(star)
    rows = TiltSeriesData.image_indices_for_abinit(str(star), np.array([0, 2]), None)
    np.testing.assert_array_equal(rows, [0, 1, 2, 5])


def test_an_integer_ind_keeps_the_first_particles(tmp_path) -> None:
    star = tmp_path / "particles.star"
    _write_star(star)
    rows = TiltSeriesData.image_indices_for_abinit(str(star), 2, None)
    np.testing.assert_array_equal(rows, [0, 1, 2, 3, 4])


def test_tilt_ind_keeps_the_given_tilt_images(tmp_path) -> None:
    star = tmp_path / "particles.star"
    _write_star(star)
    rows = TiltSeriesData.image_indices_for_abinit(str(star), None, np.array([1, 4]))
    np.testing.assert_array_equal(rows, [1, 4])


def test_tilt_image_indices_passed_as_ind_are_refused(tmp_path) -> None:
    star = tmp_path / "particles.star"
    _write_star(star)
    warnings: list[str] = []
    with pytest.raises(ValueError, match="--tilt-ind"):
        TiltSeriesData.image_indices_for_abinit(
            str(star),
            np.array([0, 1, 2, 3, 4, 5]),
            None,
            warn=warnings.append,
        )
    assert warnings
    assert "--tilt-ind" in warnings[0]


def test_a_single_particle_stack_rejects_tilt_ind(tmp_path) -> None:
    stack = tmp_path / "particles.mrcs"
    stack.write_bytes(b"")
    with pytest.raises(ValueError, match="tilt-series"):
        TiltSeriesData.image_indices_for_abinit(str(stack), None, np.array([0, 1]))
