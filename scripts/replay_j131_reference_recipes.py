"""Repeat the pure-field PolyJarvis controls via ISLAND material recipes."""

import argparse
import json
import os
from pathlib import Path

from island.workflows.recipe import run_recipe
from scripts.validate_j131_matrix import PROFILES


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--opls-profile", default=PROFILES["opls"])
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    table = []
    for row in json.loads(args.reference.read_text())["rows"]:
        field = "pcff" if row["field"] == "pcff" else "opls"
        work = args.out / row["id"] / field
        recipe = {
            "schema": 1,
            "architecture": "homopolymer",
            "polymer": {
                "repeat_units": {"A": row["psmiles"]},
                "dp": row["dp"],
                "end_groups": [None, None],
            },
            "chains": row["nchains"],
            "density_g_cm3": row["density"],
            "seed": row["seed"],
            "forcefield": {
                "name": field,
                "profile": args.opls_profile if field == "opls" else PROFILES[field],
            },
        }
        try:
            run_recipe(
                recipe,
                work,
                stop_after="assignment",
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
        except Exception:
            status = json.loads((work / "status.json").read_text())
            if status.get("status") != "failed":
                raise
            observed = {"assigned": False, "detail": status}
        else:
            actual = json.loads((work / "assignment/assignment.json").read_text())
            observed = {
                "assigned": True,
                "field_sha256": actual["field_sha256"],
                "particles": len(actual["site_groups"]),
            }
        table.append(
            {
                "id": row["id"],
                "recipe": recipe,
                "upstream_built": row["built"],
                "island": observed,
            }
        )
        (args.out / "comparison.json").write_text(json.dumps(table, indent=2) + "\n")


if __name__ == "__main__":
    main()
