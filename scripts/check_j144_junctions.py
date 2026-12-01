"""Parent/extension fragment assignment, gradients, permutation and short MD."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from scripts.benchmark_silicon import probe
from scripts.prepare_j144_junctions import MODELS
from scripts.validate_j107 import numerical_check

PROFILES = {
    "opls": ("opls-siloxane-research-v1", "opls-aryl-formamide-research-v1"),
    "pcff": ("pcff-vinyl-siloxane-v1", "pcff-benzyl-ester-research-v1"),
}
CONTROLS = {
    "opls": {"ether": "CCOCC", "sulfonamide": "CS(=O)(=O)NCC"},
    "pcff": {"ethyl-acetate": "CC(=O)OCC"},
}


def check(out):
    out.mkdir(parents=True, exist_ok=False)
    results = []
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    for family, profiles in PROFILES.items():
        for version, profile in enumerate(profiles):
            field = out / profile
            install(profile, field)
            hashes = _field_sources(
                "pcff" if family == "pcff" else "opls/2024/opls-aa", None, field
            )[3]
            cases = {name: smiles for name, (smiles, _) in MODELS[family].items()}
            cases.update(CONTROLS[family])
            for name, smiles in cases.items():
                case = {
                    "case": name,
                    "input": smiles,
                    "set": "control" if name in CONTROLS[family] else "transfer",
                }
                dest = out / f"{family}-{version}-{name}"
                row = probe(case, family, field, dest, lmp, hashes)
                row["profile"] = profile
                if (
                    version
                    and row["assignment"] == "passed"
                    and case["set"] == "transfer"
                ):
                    row["numerical"] = numerical_check(
                        monomer(smiles, 2026),
                        family,
                        field,
                        dest / "numerical",
                        lmp,
                        ewald_accuracy=1e-10,
                        coulomb_table=False,
                    )
                results.append(row)
                (out / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    check(p.parse_args().out)
