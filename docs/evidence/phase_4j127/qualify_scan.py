"""Report sampled minima and a fixed 3 kcal/mol QM window for each complete scan."""

import argparse
import json
from pathlib import Path

import numpy as np


def summarize(path):
    report = json.loads(path.read_text())
    output = []
    for g in report["groups"]:
        rows = [
            r
            for r in report["points"]
            if r["request"].get("name") == g["name"] and r["status"] == "compared"
        ]
        result = {
            "name": g["name"],
            "valid": len(rows),
            "expected": g["expected_points"],
            "complete": g["complete"],
        }
        if g["complete"] and len({r["request"]["angle_deg"] for r in rows}) >= 2:
            q = np.array([r["qm_relative_kcal_mol"] for r in rows])
            angles = np.array([r["request"]["angle_deg"] for r in rows])
            result.update(
                qm_minimum_angle_deg=int(angles[q.argmin()]),
                qm_window_angles_deg=angles[q <= 3].tolist(),
            )
            curves = {
                "same_geometry": np.array([r["mm_relative_kcal_mol"] for r in rows])
            }
            if g["relaxed_complete"]:
                curves["relaxed"] = np.array(
                    [r["relaxed_mm"]["relative_energy_kcal_mol"] for r in rows]
                )
            for label, m in curves.items():
                idx = q <= 3
                # Relative energies against each curve's own globally sampled minimum.
                result[label] = {
                    "minimum_angle_deg": int(angles[m.argmin()]),
                    "rmse": float(np.sqrt(np.mean((q - m) ** 2))),
                    "rmse_in_QM_window": float(np.sqrt(np.mean((q[idx] - m[idx]) ** 2)))
                    if sum(idx) >= 2
                    else None,
                }
        output.append(result)
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("comparisons", nargs="+", type=Path)
    files = p.parse_args().comparisons
    print(
        json.dumps(
            {str(f.parent.name): summarize(f) for f in files}, indent=2, allow_nan=False
        )
    )
