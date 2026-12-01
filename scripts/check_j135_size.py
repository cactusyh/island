"""Independent doubled-box controls for the central J128 liquid state point."""

import argparse
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from island.workflows.recipe import run_recipe
from scripts.validate_j128_liquid import HIGH, LOW, PROFILE, SEEDS, SMILES


def run(out, seed):
    recipe = {
        "schema": 2,
        "components": [{"name": "N-methylsuccinimide", "count": 96, "smiles": SMILES}],
        "forcefield": {"name": "opls", "profile": PROFILE},
        "density_g_cm3": 0.75,
        "seed": seed,
        "md": {
            "temperature_k": 2 / (1 / LOW + 1 / HIGH),
            "pressure_atm": (0.027 / 1.01325) ** 0.5,
            "timestep_fs": 1,
            "nvt_steps": 2000,
            "npt_steps": 5000,
            "production_steps": 34000,
            "sample_every": 20,
            "segment_steps": 34000,
        },
    }
    result = run_recipe(
        recipe,
        out / str(seed),
        lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        packmol=os.environ["ISLAND_PACKMOL"],
    )
    if result["status"] != "completed":
        raise ValueError(result["status"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda seed: run(a.out, seed), SEEDS))
