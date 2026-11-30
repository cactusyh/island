"""Check installed MM energies against fitted predictions on every bound QM point."""

import argparse
import json
import math
from hashlib import sha256
from pathlib import Path

from island.forcefields.opls_nitrile_fit import (
    K_KCAL_MOL_RAD2,
    PROFILE,
    REFERENCE_COMPARISON_SHA256,
)


def check(fit, comparison):
    if (
        fit["installed_K_kcal_mol_rad2"] != K_KCAL_MOL_RAD2
        or fit["reference_comparison_sha256"] != REFERENCE_COMPARISON_SHA256
        or comparison["profile"]["profile"] != PROFILE
    ):
        raise ValueError("Fit/model identity mismatch")

    def key(r):
        return r["name"], r["bend_deg"], r["azimuth_deg"]

    predicted = {key(r): r for r in fit["samples"]}
    rows = comparison["points"]
    keys = [
        (r["request"]["id"], r["request"]["bend_deg"], r["request"]["azimuth_deg"])
        for r in rows
    ]
    if (
        len(rows) != 14
        or len(set(keys)) != 14
        or set(keys) != set(predicted)
        or any(r["status"] != "compared" for r in rows)
    ):
        raise ValueError("Incomplete or duplicate native replay")
    bases = {
        r["request"]["id"]: r["mm_energy_kcal_mol"]
        for r in rows
        if r["request"]["bend_deg"] == 0
    }
    records = []
    for k, r in zip(keys, rows, strict=True):
        p = predicted[k]
        if r["qm_result_sha256"] != p["qm_result_sha256"]:
            raise ValueError("Replay uses different QM reference")
        increment = r["mm_energy_kcal_mol"] - bases[k[0]]
        discrepancy = increment - p["predicted_MM_increment_kcal_mol"]
        if not math.isfinite(discrepancy) or abs(discrepancy) > 1e-7:
            raise ValueError("Native energy does not reproduce fitted bend")
        records.append(
            {
                "key": k,
                "native_increment_kcal_mol": increment,
                "prediction_error_kcal_mol": discrepancy,
            }
        )
    return {
        "complete": True,
        "points": records,
        "maximum_prediction_error_kcal_mol": max(
            abs(r["prediction_error_kcal_mol"]) for r in records
        ),
        "physical_validation": "not_established",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit", type=Path)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    result = check(
        json.loads(args.fit.read_text()), json.loads(args.comparison.read_text())
    )
    result["inputs"] = {
        name: sha256(getattr(args, name).read_bytes()).hexdigest()
        for name in ("fit", "comparison")
    }
    with args.out.open("x") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(result["maximum_prediction_error_kcal_mol"])


if __name__ == "__main__":
    main()
