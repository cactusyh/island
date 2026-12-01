"""Independent packed, H-capped DP4 imide chains; retain density and chain diagnostics."""

import argparse
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from island.analysis.equilibration import EquilibrationPolicy, series
from island.forcefields.emc_graph import _section
from island.workflows.recipe import run_recipe
from island.workflows.recipe_equilibration import frames, observations


def torsion_histogram(directory):
    data = (directory / "system.data").read_text()
    types = {
        int(f[0]): f[-1]
        for line in _section(data, "Atoms").splitlines()
        if (f := line.split())
    }
    sites = []
    for line in _section(data, "Dihedrals").splitlines():
        ids = tuple(map(int, line.split()[2:6]))
        kinds = tuple(types[i] for i in ids)
        if ("c4", "c4", "nism", "cism") in (kinds, kinds[::-1]):
            sites.append(ids)
    if not sites:
        raise ValueError("No N-alkyl junctions")
    ids = np.array(sites) - 1
    counts = np.zeros(12, dtype=int)
    for step, xyz, box in frames(directory / "trajectory.lammpstrj"):
        if step == 0:
            continue
        bonds = np.diff(xyz[ids], axis=1)
        bonds -= box * np.rint(bonds / box)
        normals = np.cross(bonds[:, :2], bonds[:, 1:])
        cosine = np.sum(normals[:, 0] * normals[:, 1], axis=1) / np.prod(
            np.linalg.norm(normals, axis=2), axis=1
        )
        angles = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
        counts += np.histogram(angles, bins=np.arange(0, 181, 15))[0]
    return {
        "edges_deg": list(range(0, 181, 15)),
        "counts": counts.tolist(),
        "terms": len(sites),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    def run(seed):
        r = json.loads(Path("examples/validation/imide_smoke_j126.json").read_text())
        r.update(seed=seed, density_g_cm3=0.45)
        r["components"][0].update(name="succinimide_side_chain", count=4)
        r["components"][0]["polymer"].update(
            dp=4, repeat_units={"A": "*CC(N1C(=O)CCC1=O)*"}
        )
        r["forcefield"]["profile"] = "opls-imide-fit-v1"
        r["md"].update(
            timestep_fs=1.0,
            nvt_steps=2000,
            npt_steps=8000,
            production_steps=8000,
            sample_every=10,
            segment_steps=8000,
        )
        directory = args.out / str(seed)
        result = run_recipe(
            r,
            directory,
            lammps=os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            packmol=os.environ["ISLAND_PACKMOL"],
        )
        if result["status"] != "completed":
            raise ValueError(result["status"])
        obs = observations(
            directory / "production",
            SimpleNamespace(**r["md"]),
            r["md"]["production_steps"],
        )
        return {
            "seed": seed,
            "recipe": r,
            "field_sha256": result["assignment"]["field_sha256"],
            "diagnostics": {
                key: series([x[key] for x in obs], EquilibrationPolicy())
                for key in ("density", "mean_rg2", "potential", "temperature")
            },
            "N_alkyl_torsions": torsion_histogram(directory / "production"),
        }

    with ThreadPoolExecutor(3) as pool:
        results = list(pool.map(run, [173, 719, 1279]))
    (args.out / "summary.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
