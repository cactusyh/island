"""Native confirmation of the frozen narrow Si-O-C research profile."""

import argparse
import json
import os
from pathlib import Path

from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from scripts.benchmark_silicon import molecule, probe
from scripts.validate_j107 import numerical_check

CASES = {
    "methyl": "CO[Si](C)(C)C",
    "ethyl": "CCO[Si](C)(C)C",
    "propyl": "CCCO[Si](C)(C)C",
    "isopropyl": "CC(C)O[Si](C)(C)C",
    "tertiary-negative": "CC(C)(C)O[Si](C)(C)C",
    "vinyl-negative": "C=C[Si](C)(C)O[Si](C)(C)C",
    "backbone-negative": "CO[Si](C)(C)O[Si](C)(C)C",
    "hmds-control": "C[Si](C)(C)O[Si](C)(C)C",
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    field = a.out / "field"
    install("opls-silyl-ether-research-v1", field)
    hashes = _field_sources("opls/2024/opls-aa", None, field)[3]
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    result = []
    for name, smi in CASES.items():
        case = {"case": name, "input": smi, "set": "frozen-native-confirmation"}
        dest = a.out / name
        row = probe(case, "opls", field, dest, lmp, hashes)
        if name in ("methyl", "ethyl", "isopropyl") and row["assignment"] == "passed":
            row["numerical"] = numerical_check(
                molecule(case),
                "opls",
                field,
                dest / "numerical",
                lmp,
                ewald_accuracy=1e-10,
                coulomb_table=False,
            )
        result.append(row)
        (a.out / "results.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    main()
