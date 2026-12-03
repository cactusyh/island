"""Check J155 model records on supported reference epoxy reaction recipes."""

import argparse
import json
from pathlib import Path

from island.workflows.recipe import run_recipe
from island.workflows.recipe_preflight import preflight_recipe


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lammps", required=True)
    parser.add_argument("--packmol", required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    rows = []
    for family in ("gaff", "gaff2", "pcff", "opls"):
        field = {"name": family}
        if family in ("gaff", "gaff2"):
            field["charge"] = "gasteiger"
        if family == "opls":
            field["model"] = "opls-epoxy-amine-v1"
        recipe = {
            "architecture": "crosslinked",
            "forcefield": field,
            "seed": 41,
            "density_g_cm3": 0.85,
            "cure": {
                "dgeba": 4,
                "pacm": 2,
                "target": 0.25,
                "cutoff": 5.5,
                "max_idle": 2,
                "pre_steps": 20,
                "batch_steps": 20,
                "post_steps": 20,
            },
            "md": {
                "nvt_steps": 20,
                "npt_steps": 20,
                "production_steps": 20,
                "sample_every": 10,
                "segment_steps": 20,
                "timestep_fs": 0.1,
            },
        }
        pre = preflight_recipe(recipe, args.output / (family + "-preflight"))
        assert pre["all_checked_graphs_assigned"], pre
        result = run_recipe(
            recipe, args.output / family, lammps=args.lammps, packmol=args.packmol
        )
        assert result["status"] == "completed"
        assert result["assignment"]["model"] == result["model"] == pre["model"]
        assert (
            run_recipe(
                recipe, args.output / family, lammps=args.lammps, packmol=args.packmol
            )
            == result
        )
        rows.append(
            {
                "field": family,
                "model": result["model"],
                "model_parity": "passed",
                "md": "passed",
                "resume": "passed",
                "cure_statistics": result["cure"],
                "physical_validation": "unmeasured",
            }
        )
        (args.output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
        print(family, "network workflow passed", flush=True)


if __name__ == "__main__":
    main()
