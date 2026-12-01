"""Matched isolated/liquid PCFF or OPLS sampling and independent PDMS oligomer replicas."""

import argparse
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from island.epoxy.chemistry import monomer
from island.epoxy.dynamics import invoke
from island.forcefields.assignment import assign_emc_graph
from island.workflows.recipe import run_recipe
from scripts.summarize_j135_liquid import samples, stats
from scripts.validate_j128_liquid import PV, SEEDS, R

PROFILES = {"pcff": "pcff-silyl-ether-v1", "opls": "opls-siloxane-research-v1"}
HMDS = "C[Si](C)(C)O[Si](C)(C)C"
CONDITIONS = (("hmds", 298), ("pdms", 298), ("pdms", 328))


def gas(work, family, field, temp, seed, lmp):
    work.mkdir()
    a = assign_emc_graph(monomer(HMDS, seed), family, field_dir=field)
    prm, n = re.subn(
        r"(?m)^pair_style\s+(lj/(?:class2|cut))/coul/long[^\n]*$",
        r"pair_style \1/coul/cut 100",
        a.parameters,
    )
    if n != 1:
        raise ValueError("Unexpected native nonbonded potential")
    (work / "gas.params").write_text(prm)
    (work / "gas.data").write_text(a.data)
    (work / "gas.in").write_text(f"""units real
atom_style full
boundary f f f
read_data gas.data
include gas.params
pair_modify tail no
change_box all x final -100 100 y final -100 100 z final -100 100 units box
minimize 1e-8 1e-5 2000 10000
timestep 0.5
velocity all create {temp} {seed} mom yes rot yes dist gaussian
fix int all nve
fix bath all langevin {temp} {temp} 40 {seed + 31} zero yes
thermo 500
run 6000
variable u equal pe
fix obs all ave/time 50 1 50 v_u file gas.dat format " %.16g"
run 20000
""")
    invoke(lmp, ["-in", "gas.in"], work, "screen.log")
    return samples(work / "gas.dat", 400, 50)[:, 1]


def run(root, family, name, temp, seed):
    work = root / f"{name}-{temp}-{seed}"
    work.mkdir()
    n = 24 if name == "hmds" else 6
    component = {"name": name, "count": n}
    if name == "hmds":
        component["smiles"] = HMDS
    else:
        component["architecture"] = "homopolymer"
        component["polymer"] = {
            "repeat_units": {"A": "*O[Si](C)(C)*"},
            "dp": 8,
            "end_groups": ["*[Si](C)(C)C", "*O[Si](C)(C)C"],
        }
    recipe = {
        "schema": 2,
        "components": [component],
        "density_g_cm3": 0.70,
        "seed": seed,
        "forcefield": {"name": family, "profile": PROFILES[family]},
        "md": {
            "temperature_k": temp,
            "pressure_atm": 1.0,
            "timestep_fs": 0.5,
            "nvt_steps": 2000,
            "npt_steps": 6000,
            "production_steps": 20000,
            "sample_every": 50,
            "segment_steps": 20000,
        },
    }
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    ans = run_recipe(
        recipe, work / "liquid", packmol=os.environ["ISLAND_PACKMOL"], lammps=lmp
    )
    b = samples(work / "liquid/production/thermo.dat", 400, 50)
    if ans["status"] != "completed" or b.shape != (400, 6) or not np.isfinite(b).all():
        raise ValueError("Incomplete liquid")
    result = {
        "case": name,
        "molecules": n,
        "seed": seed,
        "temperature_K": temp,
        "field_sha256": ans["assignment"]["field_sha256"],
        "density": stats(b[:, 4]),
        "temperature": stats(b[:, 1]),
    }
    if name == "hmds":
        u = gas(work / "gas", family, work / "liquid/field/installed", temp, seed, lmp)
        if u.shape != (400,) or not np.isfinite(u).all():
            raise ValueError("Incomplete gas")
        result["hvap_kJ_mol"] = stats(
            (u - b[:, 2] / n + R * temp - b[:, 5] * PV / n) * 4.184
        )
    (work / "result.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--field", choices=PROFILES, default="pcff")
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(a.workers) as pool:
        futures = [
            pool.submit(run, a.out, a.field, name, t, s)
            for name, t in CONDITIONS
            for s in SEEDS
        ]
        for f in futures:
            f.result()
