"""Exercise the public recipe checkpoint from packing through GAFF2 assignment."""
import json
from pathlib import Path

from island.workflows.recipe import digest, run_recipe, write_json

out = Path("/tmp/island-j158-public-reuse")
case = Path("/tmp/island-j158-panel/PE-dp100-d0.15-s2026/recipe.json")
raw = json.loads(case.read_text())
project = Path("/inspire/ssd/project/sais-suiren-foundation-model-prediction/public/yh")
engines = {"lammps": project / "miniforge3/envs/radonpy/bin/lmp",
           "packmol": project / "packmol/packmol"}
packed = run_recipe(raw, out, stop_after="packing", **engines)
checkpoint = out / "packing/checkpoint.json"
before = digest(checkpoint)
assigned = run_recipe(raw, out, stop_after="assignment", **engines)
after = digest(checkpoint)
assert before == after
assert (out / "packing/site-map.json").read_bytes() == (out / "assignment/site-map.json").read_bytes()
audit = json.loads((out / "packing/periodic-geometry.json").read_text())
assert audit["status"] == "passed" and audit["atoms"] == 1216 and audit["site_map_checked"]
write_json(out / "reuse.json", {"packed": packed, "assigned": assigned,
    "original_packing_checkpoint_sha256": before, "resumed_packing_checkpoint_sha256": after,
    "audit": audit})
print("public recipe packing checkpoint verified on assignment resume")
