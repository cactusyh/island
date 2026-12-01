"""Check energies and site forces after separately wrapping each network atom."""

import argparse
import json
import os
from pathlib import Path

import numpy as np

from island.epoxy.validation import evaluate
from island.forcefields.emc_graph import _section
from scripts.validate_j131_matrix import network


def translation_error(data, params, box, out, lammps):
    block = _section(data, "Atoms")
    rows = [line.split() for line in block.splitlines()]
    for row in rows:
        translated = (
            np.array(row[4:7], dtype=float) + box * [0.294, 0.482, 0.717]
        ) % box
        row[4:7] = [format(x, ".16g") for x in translated]
    shifted = data.replace(block, "\n".join(" ".join(r) for r in rows), 1)
    probes = []
    for label, structure in [("original", data), ("translated", shifted)]:
        _, _, force, energy = evaluate(
            out / label,
            structure,
            params,
            lammps,
            direct_ewald=True,
            ewald_accuracy=1e-9,
            coulomb_table=False,
        )
        probes.append((force, energy))
    f, e = (float(np.max(np.abs(a - b))) for a, b in zip(*probes, strict=True))
    if not (f < 1e-5 and e < 1e-6):
        raise ValueError(f"Periodic translation failed for {out}: {f}, {e}")
    return f, e


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrix", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    result = []
    for arch in ("finite", "winding"):
        _, _, _, box, stat = network(arch)
        for field in ("gaff", "gaff2", "opls", "pcff"):
            source = args.matrix / arch / field / "initial"
            data = (source / "system.data").read_text()
            params = (source / "system.params").read_text()
            f, e = translation_error(
                data,
                params,
                box,
                args.out / arch / field,
                os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            )
            result.append(
                {
                    "architecture": arch,
                    "field": field,
                    "winding_rank": stat["winding_rank"],
                    "max_abs_force_difference": f,
                    "max_energy_component_difference": e,
                }
            )
    (args.out / "report.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
