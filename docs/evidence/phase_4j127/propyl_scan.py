"""Compare common angle sets using the original propyl scan and its 0-degree retry."""

import argparse
import json
from pathlib import Path

import numpy as np


def read(paths):
    samples = {}
    for p in paths:
        source = json.loads(p.read_text())
        for row in source["points"]:
            if (
                row["status"] != "compared"
                or row["relaxed_mm"]["status"] != "converged"
            ):
                continue
            request = row["request"]
            if (
                request["smiles"] != "CCCN1C(=O)CCC1=O"
                or request["calculation"] != "constrained_optimization"
                or request["method"] != "b3lyp-d3bj/def2-svp"
                or request["torsion"] != [1, 2, 3, 4]
            ):
                raise ValueError("Different holdout graph or optimization coordinate")
            angle = request["angle_deg"]
            if angle in samples:
                raise ValueError("Duplicate angle")
            samples[angle] = row
    return samples


def compare(parent, fitted):
    if not parent or parent.keys() != fitted.keys():
        raise ValueError("Inconsistent comparison points")
    angles = sorted(parent)
    for a in angles:
        if parent[a]["qm_result_sha256"] != fitted[a]["qm_result_sha256"]:
            raise ValueError("Different reference geometries")
    ref = np.array([parent[a]["qm_energy_hartree"] for a in angles]) * 627.5094740631
    ref -= ref.min()
    report = {
        "angles_deg": angles,
        "reference_relative_kcal_mol": ref.tolist(),
        "qm_result_sha256": [parent[a]["qm_result_sha256"] for a in angles],
        "initial_geometry": [
            parent[a]["request"].get("initial_geometry") for a in angles
        ],
    }
    for name, rows in (("parent", parent), ("fit", fitted)):
        result = {}
        for label, values in (
            ("same_geometry", [rows[a]["mm_energy_kcal_mol"] for a in angles]),
            (
                "relaxed",
                [rows[a]["relaxed_mm"]["physical_energy_kcal_mol"] for a in angles],
            ),
        ):
            y = np.asarray(values) - min(values)
            result[label] = {
                "relative_kcal_mol": y.tolist(),
                "rmse_kcal_mol": float(np.sqrt(np.mean((y - ref) ** 2))),
            }
        report[name] = result
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent", type=Path, nargs="+", required=True)
    p.add_argument("--fitted", type=Path, nargs="+", required=True)
    a = p.parse_args()
    print(
        json.dumps(compare(read(a.parent), read(a.fitted)), indent=2, allow_nan=False)
    )
