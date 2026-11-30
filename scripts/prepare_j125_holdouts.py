"""Freeze two unseen substitution checks before any QM result is inspected."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from island.forcefields.emc_profiles import install
from island.forcefields.opls_nitrile_fit import K_KCAL_MOL_RAD2, PROFILE
from scripts.validate_j124 import prepare_qm


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = install(PROFILE, args.out / "field")
    prepare_qm(
        args.out / "input",
        molecules=[
            ("para_methylbenzonitrile", "N#Cc1ccc(C)cc1"),
            ("ortho_chlorobenzonitrile", "N#Cc1ccccc1Cl"),
        ],
    )
    protocol = {
        "schema": 1,
        "profile": field,
        "frozen_K_kcal_mol_rad2": K_KCAL_MOL_RAD2,
        "manifest_sha256": sha256(
            (args.out / "input/manifest.json").read_bytes()
        ).hexdigest(),
        "criteria_per_molecule_excluding_zero": {
            "RMSE_kcal_mol_max": 0.5,
            "max_abs_error_kcal_mol_max": 1.0,
        },
        "interpretation": "Prospective same-scaffold substitution screen after freezing K. No refit on these results; no claim of polymer, scaffold-disjoint or bulk validation.",
    }
    (args.out / "protocol.json").write_text(json.dumps(protocol, indent=2) + "\n")


if __name__ == "__main__":
    main()
