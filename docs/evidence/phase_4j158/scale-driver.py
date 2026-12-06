"""Measure two PE DP100 scaling samples at fixed starting density."""

import resource
import sys
import time
from pathlib import Path

from island.workflows.recipe import checkpoint, digest, write_json
from island.workflows.recipe_chains import pack_chains
from island.workflows.recipe_config import PolymerRecipe
from scripts.validate_j157 import recipe

output, count, packmol = Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
output.mkdir(exist_ok=False)
raw = recipe("PE", 100, 2026)
raw.update(chains=count, density_g_cm3=0.15, packing={"max_attempts": 1, "packmol_timeout_seconds": 300})
cfg = PolymerRecipe.from_dict(raw)
write_json(output / "recipe.json", cfg.payload())
row = {"status": "failed", "dp": 100, "chains": count, "atoms": count * 608,
       "density_g_cm3": 0.15, "packmol_sha256": digest(packmol)}
started = time.monotonic()
try:
    with checkpoint(output, "packing") as (work, exists):
        assert not exists
        pack_chains(cfg, work, packmol)
    row.update(status="passed", checkpoint_sha256=digest(output / "packing/checkpoint.json"))
except Exception as exc:
    row.update(error_type=type(exc).__name__, error=str(exc))
row.update(seconds=time.monotonic() - started,
           peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
write_json(output / "result.json", row)
print(row, flush=True)
