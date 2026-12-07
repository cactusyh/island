"""Independently check a compression boundary's restart, positions and velocities."""

import argparse
import re
from pathlib import Path

import numpy as np

from scripts.archive_j157 import digest, load, verify_files, write


def first_frame(path):
    with path.open() as stream:
        if next(stream).strip() != "ITEM: TIMESTEP":
            raise ValueError("Invalid timestep header")
        step = int(next(stream))
        if next(stream).strip() != "ITEM: NUMBER OF ATOMS":
            raise ValueError("Invalid atom count header")
        count = int(next(stream))
        if next(stream).strip() != "ITEM: BOX BOUNDS pp pp pp":
            raise ValueError("Expected an orthogonal periodic box")
        bounds = np.array([next(stream).split() for _ in range(3)], dtype=float)
        header = next(stream).split()
        if header[:2] != ["ITEM:", "ATOMS"]:
            raise ValueError("Invalid atom columns")
        columns = header[2:]
        table = np.array([next(stream).split() for _ in range(count)], dtype=float)
    if (
        count < 1
        or bounds.shape != (3, 2)
        or table.shape != (count, len(columns))
        or not np.isfinite(bounds).all()
        or not np.isfinite(table).all()
        or np.any(bounds[:, 1] <= bounds[:, 0])
        or not np.array_equal(table[:, columns.index("id")], np.arange(1, count + 1))
    ):
        raise ValueError("Invalid box, sorted IDs or nonfinite atoms")
    coords = ("xu", "yu", "zu") if "xu" in columns else ("x", "y", "z")
    xyz = table[:, [columns.index(c) for c in coords]]
    velocities = table[:, [columns.index(c) for c in ("vx", "vy", "vz")]]
    return step, bounds, xyz, velocities


def compare_frames(previous, resumed):
    old_step, old_bounds, old_xyz, old_vel = previous
    step, bounds, xyz, vel = resumed
    if step != 0 or old_step <= 0 or xyz.shape != old_xyz.shape:
        raise ValueError("Unexpected boundary step or atom count")
    if not np.array_equal(bounds, old_bounds):
        raise ValueError("Restart changed the box")
    box = bounds[:, 1] - bounds[:, 0]
    delta = xyz - old_xyz
    delta -= box * np.rint(delta / box)
    position_error = float(np.max(np.abs(delta)))
    velocity_error = float(np.max(np.abs(vel - old_vel)))
    if position_error > 1e-10 or velocity_error > 1e-12:
        raise ValueError("Restart changed positions or velocities")
    return {
        "atoms": len(xyz),
        "parent_step": old_step,
        "resumed_step": step,
        "box_identical": True,
        "max_periodic_position_delta_A": position_error,
        "position_tolerance_A": 1e-10,
        "max_velocity_delta_A_fs": velocity_error,
        "velocity_tolerance_A_fs": 1e-12,
    }


def check(parent, child):
    for stage in (parent, child):
        verify_files(stage, load(stage / "checkpoint.json"))
    contract = load(child / "compression.json")
    if contract["parent_checkpoint_sha256"] != digest(parent / "checkpoint.json"):
        raise ValueError("Parent checkpoint binding differs")
    if digest(parent / "final.restart") != digest(child / "start.restart"):
        raise ValueError("Restart bytes differ")
    script = (child / "md.in").read_text()
    if not re.search(r"(?m)^read_restart start.restart$", script) or re.search(
        r"(?m)^\s*(?:velocity\s|minimize\s)", script
    ):
        raise ValueError(
            "Stage must read restart without velocity reset or minimization"
        )
    log = (child / "screen.log").read_text()
    if (
        not re.search(r"fix style: nvt(?:/omp)?, fix ID: bath", log)
        or "All restart file global fix info was re-assigned" not in log
    ):
        raise ValueError("Thermostat restart state was not reassigned")
    record = compare_frames(
        first_frame(parent / "final.dump"),
        first_frame(child / "trajectory.lammpstrj"),
    )
    previous = load(parent / "result.json")
    initial = np.loadtxt(child / "thermo.dat", ndmin=2)[0]
    if initial.shape != (6,) or initial[0] != 0 or not np.isfinite(initial).all():
        raise ValueError("Invalid initial thermo sample")
    record.update(
        status="passed",
        parent=parent.name,
        child=child.name,
        parent_checkpoint_sha256=digest(parent / "checkpoint.json"),
        child_checkpoint_sha256=digest(child / "checkpoint.json"),
        restart_sha256=digest(child / "start.restart"),
        restart_bytes_identical=True,
        thermostat_state_reassigned=True,
        temperature_jump_k=float(initial[1] - previous["temperature_k"]),
        potential_jump_kcal_mol=float(initial[2] - previous["potential_kcal_mol"]),
        pressure_jump_atm=float(initial[3] - previous["pressure_atm"]),
        scope="restart state continuity; energy/pressure jumps reported, not certified zero; no equilibrium claim",
        driver_sha256=digest(Path(__file__)),
    )
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("child", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Output must be new")
    record = check(args.parent, args.child)
    write(args.output, record)
    print(record)


if __name__ == "__main__":
    main()
