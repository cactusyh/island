"""Same-geometry bending increments relative to the unique unbent reference."""

import argparse
import json
import math
from pathlib import Path


def analyze(result):
    groups = []
    for name in sorted({r["request"]["id"] for r in result["points"]}):
        rows = [r for r in result["points"] if r["request"]["id"] == name]
        valid = [r for r in rows if r["status"] == "compared"]
        expected = {(0, 0), (5, 0), (5, 90), (10, 0), (10, 90), (20, 0), (20, 90)}
        observed = {
            (r["request"]["bend_deg"], r["request"]["azimuth_deg"]) for r in rows
        }
        if observed != expected or len(rows) != 7:
            raise ValueError("Incomplete or duplicate declared bending grid")
        group = {
            "name": name,
            "expected_points": 7,
            "compared_points": len(valid),
            "complete": len(valid) == 7,
            "qualification": "Same-geometry electronic-energy screen; not a relaxed free energy or property validation",
        }
        if group["complete"]:
            base = next(r for r in rows if r["request"]["bend_deg"] == 0)
            points = []
            for r in rows:
                q = (
                    r["qm_energy_hartree"] - base["qm_energy_hartree"]
                ) * 627.5094740631
                m = r["mm_energy_kcal_mol"] - base["mm_energy_kcal_mol"]
                if not all(math.isfinite(x) for x in (q, m)):
                    raise ValueError("Nonfinite energy increment")
                points.append(
                    {
                        "bend_deg": r["request"]["bend_deg"],
                        "azimuth_deg": r["request"]["azimuth_deg"],
                        "QM_increment_kcal_mol": q,
                        "MM_increment_kcal_mol": m,
                        "error_kcal_mol": m - q,
                    }
                )
            group["points"] = points
            for label, selected in [
                ("near_linear_0_to_10", [p for p in points if p["bend_deg"] <= 10]),
                ("stress_20", [p for p in points if p["bend_deg"] == 20]),
            ]:
                group[label] = {
                    "points": len(selected),
                    "RMSE_kcal_mol": math.sqrt(
                        sum(p["error_kcal_mol"] ** 2 for p in selected) / len(selected)
                    ),
                    "max_abs_error_kcal_mol": max(
                        abs(p["error_kcal_mol"]) for p in selected
                    ),
                }
        groups.append(group)
    return {"schema": 1, "physical_validation": "not_established", "groups": groups}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("comparison", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    result = analyze(json.loads(args.comparison.read_text()))
    with args.out.open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
