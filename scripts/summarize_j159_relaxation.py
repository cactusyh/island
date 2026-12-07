"""Report native minimization stopping reasons and finite short-MD endpoints."""

import argparse
import json
import re
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import last_frame
from island.workflows.recipe import digest, write_json
from scripts.archive_j157 import verify_files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Output must be new")
    root = args.run.resolve()
    cfg = json.loads((root / "recipe.json").read_text())
    packing = json.loads((root / "packing/periodic-geometry.json").read_text())
    text = (root / "nvt/screen.log").read_text()
    (reason,) = re.findall(r"Stopping criterion = (.+)", text)
    (force_line,) = re.findall(r"Force max component initial, final = ([^\n]+)", text)
    initial_force, final_force = map(float, force_line.split())
    record = {
        "recipe_sha256": digest(root / "recipe.json"),
        "minimization": {
            "stopping_criterion": reason.strip(),
            "force_max_initial_kcal_mol_A": initial_force,
            "force_max_final_kcal_mol_A": final_force,
            "force_reduced": final_force < initial_force,
            "force_tolerance_reached": reason.strip() == "force tolerance",
            "log_sha256": digest(root / "nvt/screen.log"),
        },
        "stages": [],
        "equilibrium": "unmeasured",
        "ring_threading": "unmeasured",
    }
    if (
        not np.isfinite([initial_force, final_force]).all()
        or not final_force < initial_force
    ):
        raise ValueError("Initial minimization did not reduce finite maximum force")
    stages = ["nvt", *sorted(p.name for p in root.glob("compression-*"))]
    if (root / "npt/checkpoint.json").exists():
        stages.append("npt")
    for name in stages:
        stage = root / name
        checkpoint = stage / "checkpoint.json"
        verify_files(stage, json.loads(checkpoint.read_text()))
        result = json.loads((stage / "result.json").read_text())
        audit = json.loads((stage / "periodic-geometry.json").read_text())
        _, xyz, _, _, forces = last_frame(stage / "final.dump")
        samples = np.loadtxt(stage / "thermo.dat", ndmin=2)
        if (
            samples.shape[1] != 6
            or not np.isfinite(samples).all()
            or not np.isfinite(forces).all()
            or len(xyz) != packing["atoms"]
            or audit["status"] != "passed"
            or not np.array_equal(
                samples[:, 0],
                np.arange(
                    0,
                    result["steps"] + 1,
                    cfg["md"]["sample_every"],
                ),
            )
        ):
            raise ValueError(
                "Incomplete/nonfinite native samples or invalid endpoint: " + name
            )
        record["stages"].append(
            {
                "stage": name,
                "checkpoint_sha256": digest(checkpoint),
                "samples": len(samples),
                "temperature_range_k": [
                    float(samples[:, 1].min()),
                    float(samples[:, 1].max()),
                ],
                "potential_range_kcal_mol": [
                    float(samples[:, 2].min()),
                    float(samples[:, 2].max()),
                ],
                "pressure_range_atm": [
                    float(samples[:, 3].min()),
                    float(samples[:, 3].max()),
                ],
                "endpoint_max_abs_force_kcal_mol_A": float(np.max(np.abs(forces))),
                "native": result,
                "geometry_status": audit["status"],
            }
        )
    record["status"] = "passed"
    record["scope"] = (
        "minimization force reduction, finite sampled MD and accepted endpoints; not equilibrium"
    )
    record["driver_sha256"] = digest(Path(__file__))
    write_json(args.output, record)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
