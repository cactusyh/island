"""Fit one aromatic nitrile bend K to four declared points, keeping holdouts out."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path


def fit(result):
    if result["profile"]["profile"] != "opls-junction-research-v2":
        raise ValueError("Fit requires the unchanged v2 reference potential")
    rows = result["points"]
    if len(rows) != 14 or any(r["status"] != "compared" for r in rows):
        raise ValueError("Complete 14-point reference required")
    names = {r["request"]["id"] for r in rows}
    if names != {"benzonitrile", "methoxybenzonitrile"}:
        raise ValueError("Unexpected training/holdout set")
    samples = []
    for name in sorted(names):
        selected = [r for r in rows if r["request"]["id"] == name]
        expected = {(0, 0), (5, 0), (5, 90), (10, 0), (10, 90), (20, 0), (20, 90)}
        if (
            len(selected) != 7
            or {
                (r["request"]["bend_deg"], r["request"]["azimuth_deg"])
                for r in selected
            }
            != expected
        ):
            raise ValueError("Incomplete or duplicate grid")
        if any(
            r["request"]["method"] != "b3lyp-d3bj/def2-svp"
            or r["request"]["calculation"] != "prepared_single_point"
            for r in selected
        ):
            raise ValueError("Mixed QM protocols")
        base = next(r for r in selected if r["request"]["bend_deg"] == 0)
        for r in selected:
            degrees = r["request"]["bend_deg"]
            x = math.radians(degrees) ** 2
            q = (r["qm_energy_hartree"] - base["qm_energy_hartree"]) * 627.5094740631
            m = r["mm_energy_kcal_mol"] - base["mm_energy_kcal_mol"]
            if not all(math.isfinite(v) for v in (q, m)):
                raise ValueError("Nonfinite energies")
            samples.append(
                {
                    "name": name,
                    "bend_deg": degrees,
                    "azimuth_deg": r["request"]["azimuth_deg"],
                    "x_rad2": x,
                    "QM_increment_kcal_mol": q,
                    "reference_MM_increment_kcal_mol": m,
                    "fixed_MM_increment_kcal_mol": m - 150 * x,
                    "role": "training"
                    if name == "benzonitrile" and degrees in (5, 10)
                    else "reference_zero"
                    if name == "benzonitrile" and degrees == 0
                    else "holdout",
                    "qm_result_sha256": r["qm_result_sha256"],
                }
            )
    training = [r for r in samples if r["role"] == "training"]
    denominator = sum(r["x_rad2"] ** 2 for r in training)
    k = (
        sum(
            r["x_rad2"]
            * (r["QM_increment_kcal_mol"] - r["fixed_MM_increment_kcal_mol"])
            for r in training
        )
        / denominator
    )
    if not math.isfinite(k) or k <= 0:
        raise ValueError("Nonpositive or nonfinite fitted stiffness")
    installed = round(k, 5)
    for r in samples:
        r["predicted_MM_increment_kcal_mol"] = (
            r["fixed_MM_increment_kcal_mol"] + installed * r["x_rad2"]
        )
        r["error_kcal_mol"] = (
            r["predicted_MM_increment_kcal_mol"] - r["QM_increment_kcal_mol"]
        )
    return {
        "schema": 1,
        "method": "Unweighted one-parameter least squares; fixed full-MM remainder subtracted before fit; theta0=180 degrees; no fitted intercept",
        "reference_K_kcal_mol_rad2": 150,
        "unrounded_K_kcal_mol_rad2": k,
        "installed_K_kcal_mol_rad2": installed,
        "training_count": len(training),
        "samples": samples,
        "physical_validation": "not_established",
        "limitations": "Four small-deflection points on one molecule; 20-degree and methoxy-substituted holdouts. No QM geometry optimization, frequency, liquid or polymer property validation.",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("comparison", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    raw = args.comparison.read_bytes()
    result = fit(json.loads(raw))
    result["reference_comparison_sha256"] = sha256(raw).hexdigest()
    with args.out.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps({k: v for k, v in result.items() if k != "samples"}, indent=2))


if __name__ == "__main__":
    main()
