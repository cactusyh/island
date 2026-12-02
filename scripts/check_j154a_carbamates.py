"""Original carbamic-acid ends and separately declared ester-end experiments."""

import argparse
import json
import os
from pathlib import Path

from island.forcefields.chemical_gaps import digest, input_graph
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from island.forcefields.polymer_context import polymer_context
from scripts.benchmark_silicon import probe

PROFILE = "opls-source-domains-v1"
SMALL = {
    "ETCA": "CCOC(=O)N",
    "MECA": "CCOC(=O)NC",
    "PMCA": "COC(=O)Nc1ccccc1",
    "acid-primary": "NC(=O)O",
    "acid-methyl": "CNC(=O)O",
    "acid-phenyl": "O=C(O)Nc1ccccc1",
    "acid-tertiary": "CN(C)C(=O)O",
    "carbamate-tertiary": "COC(=O)N(C)C",
    "carbamate-alkyl": "CCOC(=O)NCCC",
    "carbamate-cycloalkyl": "COC(=O)NC1CCCCC1",
    "carbamate-Oaryl": "CNC(=O)Oc1ccccc1",
}
CANDIDATES = Path("docs/evidence/phase_4j153/opls-candidates.json")


def panel():
    cases = [
        {"case": n, "spec": {"smiles": s}, "set": "small"} for n, s in SMALL.items()
    ]
    for row in json.loads(CANDIDATES.read_text()):
        if not any(
            t["kind"] == "charge_increment" and set(t["types"]) == {"c3oe", "o2h"}
            for t in row["reported_terms"]
        ):
            continue
        for label, caps in (("H", row["end_groups"]), ("methyl", ["*C", "*C"])):
            cases.append(
                {
                    "case": row["id"] + "-" + label,
                    "spec": {
                        "psmiles": row["psmiles"],
                        "dp": row["dp"],
                        "end_groups": caps,
                    },
                    "set": "original" if label == "H" else "separate_methyl",
                }
            )
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--panel", type=Path, help="Separate explicitly specified graphs"
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install(PROFILE, field)
    hashes = _field_sources("opls/2024/opls-aa", None, field)[3]
    cases = json.loads(args.panel.read_text()) if args.panel else panel()
    names = [c["case"] for c in cases]
    import re

    if (
        not names
        or len(names) != len(set(names))
        or any(not re.fullmatch(r"[A-Za-z0-9_-]+", n) for n in names)
    ):
        raise ValueError("Panel cases must be unique path-safe names")
    (args.out / "panel.json").write_text(json.dumps(cases, indent=2) + "\n")
    rows = []
    for case in cases:
        graph = input_graph(case["spec"])
        row = probe(
            case,
            "opls",
            field,
            args.out / case["case"],
            os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            hashes,
            graph=graph,
        )
        row.update(
            input=case["spec"],
            input_sha256=digest(case["spec"]),
            context=polymer_context(graph),
            profile=PROFILE,
            original_benchmark=case["set"] == "original",
            coverage_gain_claimed=False,
            physical_validation="unmeasured",
        )
        rows.append(row)
        (args.out / "results.json").write_text(
            json.dumps(rows, indent=2, allow_nan=False) + "\n"
        )
        print(case["case"], row["assignment"], row["force"], row["md"], flush=True)


if __name__ == "__main__":
    main()
