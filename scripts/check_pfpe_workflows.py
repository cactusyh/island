"""Run the three PFPE example recipes through preflight, MD and checkpoint reuse."""

import argparse
import json
from pathlib import Path

from island.workflows.recipe import run_recipe
from island.workflows.recipe_preflight import preflight_recipe


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--lammps", required=True)
    cli.add_argument("--packmol", required=True)
    args = cli.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    examples = Path(__file__).resolve().parents[1] / "examples/pfpe"
    results = []
    for name in ("homopolymer", "block", "branched"):
        recipe = json.loads((examples / (name + ".json")).read_text())
        pre = preflight_recipe(recipe, args.output / (name + "-preflight"))
        assert pre["all_checked_graphs_assigned"], pre
        result = run_recipe(
            recipe, args.output / name, lammps=args.lammps, packmol=args.packmol
        )
        assert result["status"] == "completed", result
        again = run_recipe(
            recipe, args.output / name, lammps=args.lammps, packmol=args.packmol
        )
        assert again == result
        results.append(
            {
                "architecture": name,
                "preflight": "passed",
                "md": "passed",
                "checkpoint_reuse": "passed",
                "physical_validation": "not performed",
            }
        )
        (args.output / "results.json").write_text(json.dumps(results, indent=2) + "\n")
        print(name, "passed", flush=True)


if __name__ == "__main__":
    main()
