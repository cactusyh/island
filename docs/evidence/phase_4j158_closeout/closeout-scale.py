"""Repeat J158 scale inputs with a 600 s PACKMOL budget."""
import json
import resource
import sys
import time
from pathlib import Path

from island.workflows.recipe import checkpoint, digest, write_json
from island.workflows.recipe_chains import pack_chains
from island.workflows.recipe_config import PolymerRecipe

previous, out, executable = map(Path, sys.argv[1:])
out.mkdir()
original = json.loads((previous / "recipe.json").read_text())
updated = {**original, "packing": {**original["packing"], "packmol_timeout_seconds": 600}}
cfg = PolymerRecipe.from_dict(updated)
write_json(out / "recipe.json", cfg.payload())
started = time.monotonic()
result = {"chains": cfg.chains, "input_sha256": digest(previous / "recipe.json"),
          "packmol_sha256": digest(executable), "status": "failed",
          "packmol_timeout_seconds": 600}
try:
    with checkpoint(out, "packing") as (work, _):
        pack_chains(cfg, work, executable)
except Exception as exc:
    work, = out.glob("failed-packing-*")
    result.update(error_type=type(exc).__name__, error=str(exc))
else:
    work = out / "packing"
    result.update(status="passed", audit=json.loads((work / "periodic-geometry.json").read_text()))
result["attempts"] = json.loads((work / "packing-attempts.json").read_text())
old_trial, = previous.glob("failed-packing-*/attempt-000")
new_trial = work / "attempt-000"
old_files = {p.name: digest(p) for p in old_trial.glob("monomer*.xyz")}
new_files = {p.name: digest(p) for p in new_trial.glob("monomer*.xyz")}
result.update(seconds=time.monotonic()-started,
              packmol_input_equals_previous=digest(old_trial/"pack.in")==digest(new_trial/"pack.in"),
              coordinate_inputs_equal_previous=old_files==new_files,
              peak_python_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
write_json(out/"result.json", result)
print(result)
