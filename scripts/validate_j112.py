"""Run and resume unified material recipes with native packing, assignment and MD."""

import argparse
import json
import os
from copy import deepcopy
from pathlib import Path

from island.epoxy.chemistry import DGEBA, PACM
from island.workflows.recipe import run_recipe
from island.workflows.recipe_config import PolymerRecipe


def cases():
    md = {
        "nvt_steps": 20,
        "npt_steps": 20,
        "production_steps": 20,
        "sample_every": 10,
        "segment_steps": 20,
    }
    epoxy = {
        "repeat_units": {"A": "*CC(OCC1CO1)*"},
        "dp": 2,
        "end_groups": ["*C", "*C"],
    }
    block = {
        "repeat_units": {"A": "*CC(OCC1CO1)*", "B": "*CC*"},
        "blocks": [["A", 2], ["B", 2]],
        "end_groups": ["*C", "*C"],
    }
    branch = {
        "repeat_units": {"A": "*CC*"},
        "dp": 4,
        "end_groups": ["*C", "*C"],
        "branches": [{"anchor_site": 4, "psmiles": "*OCC1CO1"}],
    }
    base = {"schema": 2, "density_g_cm3": 0.25, "seed": 173, "md": md}
    for family in ("gaff", "gaff2"):
        for architecture, polymer in [
            ("homopolymer", epoxy),
            ("block", block),
            ("branched", branch),
        ]:
            yield (
                f"{family}-{architecture}-reactive",
                {
                    **deepcopy(base),
                    "density_g_cm3": 0.4
                    if architecture == "branched"
                    else base["density_g_cm3"],
                    "forcefield": {"name": family, "charge": "gasteiger"},
                    "components": [
                        {
                            "name": "precursor",
                            "role": "epoxy",
                            "count": 2,
                            "architecture": architecture,
                            "polymer": deepcopy(polymer),
                        },
                        {"name": "hardener", "role": "hardener", "smiles": "NCCN"},
                    ],
                    "reaction": {
                        "template": "epoxy_amine",
                        "pre_steps": 400 if architecture == "branched" else 40,
                        "batch_steps": 200 if architecture == "branched" else 40,
                        "post_steps": 40,
                        "max_idle": 3 if architecture == "branched" else 2,
                        "cutoff": 5,
                        "target": 0.25,
                        "batch_size": 1,
                    },
                },
            )
    yield (
        "gaff2-polymer-thiol",
        {
            **deepcopy(base),
            "forcefield": {"name": "gaff2", "charge": "gasteiger"},
            "components": [
                {
                    "name": "epoxy-block",
                    "role": "epoxy",
                    "count": 2,
                    "architecture": "block",
                    "polymer": deepcopy(block),
                },
                {
                    "name": "thiol-chain",
                    "role": "hardener",
                    "polymer": {
                        "repeat_units": {"A": "*CC(S)*"},
                        "dp": 3,
                        "end_groups": ["*C", "*C"],
                    },
                },
                {"name": "solvent", "role": "inert", "smiles": "CCO"},
            ],
            "reaction": {
                "template": "epoxy_thiol",
                "pre_steps": 40,
                "batch_steps": 40,
                "post_steps": 40,
                "max_idle": 2,
                "cutoff": 5,
                "target": 0.25,
                "batch_size": 1,
            },
        },
    )
    for family, profile in [("pcff", "pcff-polymer-v2"), ("opls", "opls-polymer-v3")]:
        yield (
            family + "-reference-network",
            {
                **deepcopy(base),
                "forcefield": {"name": family, "profile": profile},
                "components": [
                    {"name": "resin", "role": "epoxy", "smiles": DGEBA, "count": 2},
                    {"name": "hardener", "role": "hardener", "smiles": PACM},
                ],
                "reaction": {
                    "template": "epoxy_amine",
                    "pre_steps": 40,
                    "batch_steps": 40,
                    "post_steps": 40,
                    "max_idle": 2,
                    "cutoff": 5,
                    "target": 0.25,
                    "batch_size": 1,
                },
            },
        )
    for family in ("gaff", "gaff2", "pcff", "opls"):
        field = (
            {"name": family, "charge": "gasteiger"}
            if family.startswith("gaff")
            else {
                "name": family,
                "profile": {"pcff": "pcff-polymer-v2", "opls": "opls-polymer-v3"}[
                    family
                ],
            }
        )
        yield (
            family + "-finite-mixture",
            {
                **deepcopy(base),
                "forcefield": field,
                "components": [
                    {
                        "name": "PE",
                        "count": 2,
                        "lengths": [2, 4],
                        "polymer": {
                            "repeat_units": {"A": "*CC*"},
                            "end_groups": [None, None],
                        },
                    },
                    {
                        "name": "block",
                        "architecture": "block",
                        "polymer": {
                            "repeat_units": {"A": "*CC*", "B": "*CCO*"},
                            "blocks": [["A", 2], ["B", 2]],
                            "end_groups": ["*C", "*C"],
                        },
                    },
                    {
                        "name": "branch",
                        "architecture": "branched",
                        "polymer": {
                            "repeat_units": {"A": "*CC*"},
                            "dp": 3,
                            "end_groups": ["*C", "*C"],
                            "branches": [{"anchor_site": 2, "psmiles": "*CC"}],
                        },
                    },
                    {"name": "ethanol", "smiles": "CCO"},
                ],
            },
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--names", nargs="+")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    records = []
    for name, recipe in cases():
        if args.names and name not in args.names:
            continue
        work = args.out / name
        row = {"name": name, "input": recipe}
        try:
            parsed = PolymerRecipe.from_dict(recipe)
            result = run_recipe(
                parsed,
                work,
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
            resumed = run_recipe(
                recipe,
                work,
                lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                packmol=os.environ["ISLAND_PACKMOL"],
            )
            row.update(
                result=result,
                resume_identical=resumed == result,
                functional_groups=parsed.material["functional_groups"],
                passed=result["status"] == "completed" and resumed == result,
            )
            if recipe.get("reaction"):
                record = json.loads(
                    max((work / "cure").glob("stage-*/record.json")).read_text()
                )
                row["network"] = record["statistics"]
                row["reaction_observed"] = record["statistics"]["epoxy_conversion"] > 0
                row["passed"] = row["passed"] and row["reaction_observed"]
        except Exception as exc:  # noqa: BLE001 - preserve every failed experiment
            row.update(passed=False, error=str(exc))
        records.append(row)
        (args.out / "checks.json").write_text(json.dumps(records, indent=2) + "\n")
        print(name, row["passed"], flush=True)
    if not all(r["passed"] for r in records):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
