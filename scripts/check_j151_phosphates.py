"""Whole charged identities and source-negative phosphorus controls."""

import argparse
import json
import os
import re
from pathlib import Path

from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from scripts.benchmark_silicon import molecule, probe
from scripts.validate_j107 import numerical_check

CASES = {
    "dimethyl-phosphate": "COP(=O)([O-])OC",
    "methyl-phosphate": "COP(=O)([O-])[O-]",
    "dimethyl-sodium": "COP(=O)([O-])OC.[Na+]",
    "methyl-disodium": "COP(=O)([O-])[O-].[Na+].[Na+]",
    "dimethyl-lithium": "COP(=O)([O-])OC.[Li+]",
    "dimethyl-potassium": "COP(=O)([O-])OC.[K+]",
    "methyl-magnesium": "COP(=O)([O-])[O-].[Mg+2]",
    "neutral-trimethyl": "COP(=O)(OC)OC",
    "protonated-methyl": "COP(=O)(O)O",
    "diethyl-phosphate": "CCOP(=O)([O-])OCC",
    "trimethylphosphine": "CP(C)C",
    "trimethylphosphine-oxide": "CP(=O)(C)C",
}


def source_audit():
    source = _field_sources("pcff", None, None)
    frc = (source[2] / "cff/pcff/pcff.frc").read_text()
    block = re.search(r"(?ms)^#bond_increments[^\n]*\n(.*?)(?=^#|\Z)", frc)[1]
    phosphorus = []
    for line in block.splitlines():
        r = line.split()
        if len(r) >= 6 and r[0][0].isdigit() and set(r[2:4]) & {"p", "p="}:
            phosphorus.append(
                {
                    "types": r[2:4],
                    "increments": list(map(float, r[4:6])),
                    "source_row": line,
                }
            )
    return {
        "pcff_field_sha256": source[3],
        "phosphorus_increments": phosphorus,
        "P_double_O_exact_increment": any(
            set(r["types"]) == {"p=", "o="} for r in phosphorus
        ),
        "interpretation": "Native p= is described as phosphazene P but templates also select P=O/P=S. A missing P=O increment does not license transfer of the phosphazene P-N or P-O single-bond model; complete source and bonded validation remain required.",
        "opls_identity": "Use full-atom 440–449, not united-atom dimethyl-phosphate 393–396; do not mix charge/LJ rows across these models.",
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    (a.out / "source-audit.json").write_text(
        json.dumps(source_audit(), indent=2) + "\n"
    )
    results = []
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    for family, profile in [
        ("pcff", "pcff-benzyl-ester-research-v1"),
        ("opls", "opls-source-domains-v1"),
        ("opls", "opls-phosphate-ions-v1"),
    ]:
        field = a.out / profile
        install(profile, field)
        hashes = _field_sources(
            "pcff" if family == "pcff" else "opls/2024/opls-aa", None, field
        )[3]
        for name, smi in CASES.items():
            case = {
                "case": name,
                "input": smi,
                "set": "source-phosphates-and-negatives",
            }
            dest = a.out / (profile + "-" + name)
            row = probe(case, family, field, dest, lmp, hashes)
            row["profile"] = profile
            if (
                profile == "opls-phosphate-ions-v1"
                and name
                in ("dimethyl-phosphate", "methyl-phosphate", "methyl-disodium")
                and row["assignment"] == "passed"
            ):
                row["numerical"] = numerical_check(
                    molecule(case),
                    family,
                    field,
                    dest / "numerical",
                    lmp,
                    ewald_accuracy=1e-10,
                    coulomb_table=False,
                )
            results.append(row)
            (a.out / "results.json").write_text(
                json.dumps(results, indent=2, allow_nan=False) + "\n"
            )


if __name__ == "__main__":
    main()
