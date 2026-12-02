"""Paired source-domain controls, out-of-scope negatives and numerical checks."""

import argparse
import json
import os
from pathlib import Path

from island.epoxy.chemistry import monomer
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from scripts.benchmark_silicon import probe
from scripts.validate_j107 import numerical_check

CASES = {
    "dimethyl-disulfide": ("CSSC", "source"),
    "diethyl-disulfide": ("CCSSCC", "extension"),
    "diisopropyl-disulfide": ("CC(C)SSC(C)C", "extension"),
    "dimethylamine": ("CNC", "source"),
    "trimethylamine": ("CN(C)C", "source"),
    "piperidine": ("C1CCNCC1", "extension"),
    "methyl-piperidine": ("CN1CCCCC1", "extension"),
    "ethyl-pyrrolidine": ("CCN1CCCC1", "extension"),
    "pyrrolidine": ("C1CCNC1", "extension"),
    "azepane": ("C1CCNCCC1", "extension"),
    "methyl-acetate": ("CC(=O)OC", "source"),
    "cyclohexane-ester": ("COC(=O)C1CCCCC1", "extension"),
    "cyclopentane-ester": ("COC(=O)C1CCCC1", "extension"),
    "cyclohexyl-ketone": ("CC(=O)C1CCCCC1", "extension"),
    "methyl-morpholine": ("CN1CCOCC1", "negative"),
    "lactam": ("CN1C(=O)CCC1", "negative"),
    "piperidinium": ("C1CC[NH2+]CC1", "negative"),
    "diaryl-disulfide": ("c1ccccc1SSc1ccccc1", "negative"),
    "fluorinated-ether": ("COC(F)(F)C", "negative"),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    results = []
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    for version, profile in enumerate(
        ("opls-methylphosphonate-v1", "opls-source-domains-v1")
    ):
        field = a.out / profile
        install(profile, field)
        hashes = _field_sources("opls/2024/opls-aa", None, field)[3]
        for name, (smiles, role) in CASES.items():
            dest = a.out / f"{version}-{name}"
            row = probe(
                {"case": name, "input": smiles, "set": role},
                "opls",
                field,
                dest,
                lmp,
                hashes,
            )
            row["profile"] = profile
            if (
                version
                and name
                in (
                    "diethyl-disulfide",
                    "piperidine",
                    "cyclohexane-ester",
                    "cyclohexyl-ketone",
                )
                and row["assignment"] == "passed"
            ):
                row["numerical"] = numerical_check(
                    monomer(smiles, 2026),
                    "opls",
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
