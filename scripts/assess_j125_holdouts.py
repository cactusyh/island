"""Assess frozen J125 prospective substitution checks without fitting any terms."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path

from island.forcefields.opls_nitrile_fit import K_KCAL_MOL_RAD2, PROFILE
from scripts.analyze_j124_bending import analyze


def assess(comparison, protocol, manifest_raw):
    manifest = json.loads(manifest_raw)
    if (
        sha256(manifest_raw).hexdigest() != protocol["manifest_sha256"]
        or protocol["frozen_K_kcal_mol_rad2"] != K_KCAL_MOL_RAD2
        or protocol["profile"]["profile"] != PROFILE
        or comparison["profile"] != protocol["profile"]
        or [r["request"] for r in comparison["points"]] != manifest
    ):
        raise ValueError("Prospective reference or frozen model changed")
    groups = analyze(comparison)["groups"]
    if {r["name"] for r in groups} != {
        "para_methylbenzonitrile",
        "ortho_chlorobenzonitrile",
    }:
        raise ValueError("Unexpected prospective molecule set")
    criteria = protocol["criteria_per_molecule_excluding_zero"]
    records = []
    for group in groups:
        record = {"name": group["name"], "complete": group["complete"], "passed": False}
        if group["complete"]:
            points = [p for p in group["points"] if p["bend_deg"] != 0]
            rmse = math.sqrt(
                sum(p["error_kcal_mol"] ** 2 for p in points) / len(points)
            )
            maximum = max(abs(p["error_kcal_mol"]) for p in points)
            record.update(
                points=len(points),
                RMSE_kcal_mol=rmse,
                max_abs_error_kcal_mol=maximum,
                passed=rmse <= criteria["RMSE_kcal_mol_max"]
                and maximum <= criteria["max_abs_error_kcal_mol_max"],
            )
        records.append(record)
    return {
        "schema": 1,
        "groups": records,
        "passed": all(r["passed"] for r in records),
        "criteria": criteria,
        "qualification": protocol["interpretation"],
        "physical_validation": "not_established",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    result = assess(
        json.loads(args.comparison.read_text()),
        json.loads(args.protocol.read_text()),
        args.manifest.read_bytes(),
    )
    result["input_sha256"] = {
        name: sha256(getattr(args, name).read_bytes()).hexdigest()
        for name in ("comparison", "protocol", "manifest")
    }
    with args.out.open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps(result, indent=2))
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
