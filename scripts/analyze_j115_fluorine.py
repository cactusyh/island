"""Describe overlapping F environments in the fixed panel, not causal diagnoses.

Labels are computed from the input repeat unit; assignment status is for the
complete DP4 graph. Imide/heteroaromatic co-occurrence is not proof that this
motif alone caused a failure or that fixing it would rescue the entire graph.
"""

import argparse
import gzip
import json
from collections import defaultdict
from pathlib import Path

from rdkit import Chem, rdBase

IMIDE = "[#7]([#6](=[#8]))[#6](=[#8])"


def analyze(path):
    with gzip.open(path, "rt") as handle:
        rows = [
            r
            for r in map(json.loads, handle)
            if r["panel"] == "fixed982" and r["field"] == "opls"
        ]
    if len(rows) != 982 or len({r["id"] for r in rows}) != 982:
        raise ValueError("Expected 982 unique fixed-panel OPLS results")
    if any(r["mode"] != "graph" for r in rows):
        raise ValueError("Expected complete-graph results")
    groups = defaultdict(lambda: {"inputs": 0, "assigned": 0, "failed": 0})
    records, parse_failures = [], []
    imide = Chem.MolFromSmarts(IMIDE)
    for row in rows:
        mol = Chem.MolFromSmiles(row["psmiles"])
        if mol is None:
            parse_failures.append(row["id"])
            continue
        atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 9]
        if not atoms:
            continue
        labels = {"contains_F"}
        for atom in atoms:
            neighbors = list(atom.GetNeighbors())
            if len(neighbors) != 1 or neighbors[0].GetAtomicNum() != 6:
                labels.add("other_F_environment")
                continue
            carbon = neighbors[0]
            if carbon.GetIsAromatic():
                labels.add("direct_aromatic_C_F")
            elif carbon.GetHybridization() == Chem.HybridizationType.SP3:
                count = sum(a.GetAtomicNum() == 9 for a in carbon.GetNeighbors())
                labels.add(f"saturated_carbon_with_{count}_F")
            else:
                labels.add("other_F_environment")
        if mol.HasSubstructMatch(imide):
            labels.add("contains_imide_motif")
        if any(a.GetIsAromatic() and a.GetAtomicNum() != 6 for a in mol.GetAtoms()):
            labels.add("contains_heteroaromatic_atom")
        for label in labels:
            groups[label]["inputs"] += 1
            groups[label]["assigned"] += int(row["assigned"])
            groups[label]["failed"] += int(not row["assigned"])
        records.append(
            {
                "id": row["id"],
                "psmiles": row["psmiles"],
                "labels": sorted(labels),
                "complete_graph_assigned": row["assigned"],
                "failure_categories": row.get("failure", {}).get("categories", []),
            }
        )
    return {
        "rdkit_version": rdBase.rdkitVersion,
        "imide_smarts": IMIDE,
        "scope": "Overlapping repeat-unit descriptors on F-containing inputs; not parameter coverage or causal attribution",
        "groups": dict(sorted(groups.items())),
        "parse_failures": parse_failures,
        "records": records,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.write_text(json.dumps(analyze(args.results), indent=2) + "\n")


if __name__ == "__main__":
    main()
