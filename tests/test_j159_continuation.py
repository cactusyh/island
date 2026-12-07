import numpy as np
import pytest

from scripts.check_j159_continuation import compare_frames, first_frame


def test_periodic_boundary_and_velocity_preservation(tmp_path):
    path = tmp_path / "frame"
    path.write_text(
        "ITEM: TIMESTEP\n5000\nITEM: NUMBER OF ATOMS\n1\n"
        "ITEM: BOX BOUNDS pp pp pp\n-1 9\n-1 9\n-1 9\n"
        "ITEM: ATOMS id x y z vx vy vz\n1 8 2 3 0.1 0.2 0.3\n"
    )
    previous = first_frame(path)
    path.write_text(
        path.read_text()
        .replace("5000", "0")
        .replace("id x y z", "id xu yu zu")
        .replace("1 8 2 3", "1 -2 2 3")
    )
    resumed = first_frame(path)
    result = compare_frames(previous, resumed)
    assert result["max_periodic_position_delta_A"] == 0
    assert result["max_velocity_delta_A_fs"] == 0


@pytest.mark.parametrize("change", ["position", "velocity", "box", "step", "count"])
def test_boundary_discontinuities_fail(change):
    bounds = np.array([[0.0, 10.0]] * 3)
    xyz = np.ones((2, 3))
    vel = np.ones((2, 3))
    previous = (5000, bounds.copy(), xyz.copy(), vel.copy())
    step = 0
    if change == "position":
        xyz[0, 0] += 0.01
    elif change == "velocity":
        vel[0, 0] += 0.01
    elif change == "box":
        bounds[0, 1] += 0.01
    elif change == "step":
        step = 1
    else:
        xyz = xyz[:1]
        vel = vel[:1]
    with pytest.raises(ValueError):
        compare_frames(previous, (step, bounds, xyz, vel))
