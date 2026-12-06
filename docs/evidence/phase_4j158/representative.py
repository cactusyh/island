"""Assign four native models to the same accepted PE and comb boxes."""

import json
import sys
import time
from pathlib import Path

from island.forcefields.emc_profiles import install
from island.workflows.recipe import _assign, checkpoint, digest, write_json
from island.workflows.recipe_config import PolymerRecipe

campaign, output, case, family = map(str, sys.argv[1:])
packed = Path(campaign) / case / "packing"
output = Path(output) / case / family
output.mkdir(parents=True, exist_ok=False)
raw = json.loads((packed.parent / "recipe.json").read_text())
name = "opls" if family == "opls-polymer-v3" else family
raw["forcefield"] = {"name": name}
if name in ("gaff", "gaff2"):
    raw["forcefield"]["charge"] = "gasteiger"
if family == "opls-polymer-v3":
    raw["forcefield"]["model"] = family
recipe = PolymerRecipe.from_dict(raw)
write_json(output / "recipe.json", recipe.payload())
row = {
    "case": case,
    "model_selection": family,
    "packing_sha256": {file: digest(packed / file) for file in
                       ("molecule.json", "coordinates.npz", "site-map.json", "checkpoint.json")},
    "status": "failed",
}
started = time.monotonic()
try:
    with checkpoint(packed.parent, "packing") as (_, exists):
        if not exists:
            raise ValueError("Packing checkpoint is missing")
    field_dir = None
    if recipe.forcefield.profile:
        field_dir = output / "installed-field"
        install(recipe.forcefield.profile, field_dir)
    with checkpoint(output, "assignment") as (work, _):
        _assign(recipe, packed, work, field_dir)
    report = json.loads((output / "assignment/assignment.json").read_text())
    row.update(status="passed", model=report["model"],
               mapped_sites=len(json.loads((output / "assignment/site-map.json").read_text())))
except Exception as exc:
    row.update(error_type=type(exc).__name__, diagnostic=str(exc))
row["seconds"] = time.monotonic() - started
write_json(output / "result.json", row)
print(case, family, row["status"], flush=True)
