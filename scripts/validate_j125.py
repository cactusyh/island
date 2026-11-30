"""Native execution checks for the explicit J125 fitted nitrile model."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc_profiles import install
from island.forcefields.opls_nitrile_fit import K_KCAL_MOL_RAD2, PROFILE
from island.workflows.recipe import run_recipe
from scripts.validate_j107 import numerical_check
from scripts.validate_j124 import bend, bending_check


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install(PROFILE, field)
    lammps = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    checks = []

    def record(name, call):
        try:
            row = {"name": name, "passed": True, "result": call()}
        except Exception as e:  # noqa: BLE001 -- retain every failed validation
            row = {"name": name, "passed": False, "error": str(e)}
        checks.append(row)
        (args.out / "checks.json").write_text(json.dumps(checks, indent=2) + "\n")
        print(name, row["passed"], flush=True)

    record(
        "linear_limit_and_fitted_bending",
        lambda: bending_check(
            field, args.out / "bending", lammps, stiffness=K_KCAL_MOL_RAD2
        ),
    )
    record(
        "force_gradient_and_permutation",
        lambda: numerical_check(
            bend(monomer("N#Cc1ccccc1", 173), 5, 37)[0],
            "opls",
            field,
            args.out / "numerical",
            lammps,
            gradient_site=0,
            ewald_accuracy=1e-10,
            coulomb_table=False,
        ),
    )

    def md():
        recipe = json.loads(
            Path("examples/validation/nitrile_smoke_j125.json").read_text()
        )
        out = args.out / "md"
        a = run_recipe(recipe, out, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"])
        b = run_recipe(recipe, out, lammps=lammps, packmol=os.environ["ISLAND_PACKMOL"])
        if a != b or a["status"] != "completed":
            raise ValueError("MD/resume failed")
        return {
            "result": a,
            "resume_identical": True,
            "qualification": "150 fs execution only, not equilibrated material validation",
        }

    record("polymer_MD_resume", md)
    if not all(r["passed"] for r in checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
