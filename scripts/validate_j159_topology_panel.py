"""Compare GAFF2 native and indexed assignment on the fixed 982+34 graph panel."""

import argparse
import contextlib
import io
import json
import time
from collections import Counter
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment_core import PolymerSpec, normalize
from island.forcefields.assignment_core.topology import molecule
from island.forcefields.radonpy import assign_radonpy
from island.workflows.recipe import digest, write_json
from scripts.benchmark_final_graphs import cases, challenges
from scripts.validate_j157 import provenance, source_inventory


def snapshot(assignment):
    mol = assignment.mol
    return {
        "smiles": Chem.MolToSmiles(mol, isomericSmiles=True),
        "site_ids": assignment.site_ids,
        "source": assignment.database_sha256,
        "scales": [assignment.lj14_scale, assignment.coulomb14_scale],
        "atoms": [
            a.GetPropsAsDict(includePrivate=True, includeComputed=False)
            for a in mol.GetAtoms()
        ],
        "bonds": [
            b.GetPropsAsDict(includePrivate=True, includeComputed=False)
            for b in mol.GetBonds()
        ],
        "terms": {
            kind: [term.to_dict() for term in getattr(mol, kind)]
            for kind in ("angles", "dihedrals", "impropers")
        },
    }


def trial(case):
    row = {**case, "equivalent": False, "results": {}}
    try:
        if "smiles" in case:
            mol = Chem.AddHs(Chem.MolFromSmiles(case["smiles"]))
        else:
            graph = normalize(
                PolymerSpec(
                    (("A", case["psmiles"]),), 4, end_groups=tuple(case["end_groups"])
                )
            )
            if graph.blockers:
                raise ValueError(str(graph.blockers))
            mol = molecule(graph)
        Chem.SanitizeMol(mol)
        row["atoms"] = mol.GetNumAtoms()
        outputs = []
        for mode in ("native", "indexed"):
            started = time.monotonic()
            log = io.StringIO()
            with contextlib.redirect_stdout(log):
                try:
                    assigned = assign_radonpy(
                        mol, "gaff2", charge="gasteiger", topology=mode
                    )
                    data = snapshot(assigned)
                    output = {
                        "status": "assigned",
                        "snapshot_sha256": sha256(
                            json.dumps(data, sort_keys=True, allow_nan=False).encode()
                        ).hexdigest(),
                    }
                except ForceFieldError as exc:
                    data = None
                    output = {"status": "rejected", "error": str(exc)}
            output["diagnostics"] = log.getvalue()
            outputs.append((output, data))
            row["results"][mode] = {**output, "seconds": time.monotonic() - started}
        row["equivalent"] = outputs[0] == outputs[1]
    except Exception as exc:  # noqa: BLE001 - preserve the denominator
        row.update(error_type=type(exc).__name__, diagnostic=str(exc))
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    binding = provenance()
    driver = Path(__file__).resolve()
    helper = Path(__file__).with_name("benchmark_final_graphs.py")
    manifest = {
        "panel_sha256": digest(args.panel),
        "provenance": binding,
        "driver_sha256": digest(driver),
        "helper_sha256": digest(helper),
        "cases": cases(args.panel) + challenges(),
        "dp": 4,
        "charge": "gasteiger",
    }
    write_json(root / "manifest.json", manifest)
    rows = []
    for case in manifest["cases"]:
        rows.append(trial(case))
        if len(rows) % 50 == 0:
            print(len(rows), "matched", sum(r["equivalent"] for r in rows), flush=True)
            write_json(root / "results.json", rows)
    write_json(root / "results.json", rows)
    summary = {
        "cases": len(rows),
        "equivalent": sum(r["equivalent"] for r in rows),
        "native_outcomes": dict(
            Counter(
                f"{r['panel']}:{r['results'].get('native', {}).get('status', 'error')}"
                for r in rows
            )
        ),
    }
    verified = (
        source_inventory(Path(binding["source_root"])) == binding["source_files"]
        and digest(driver) == manifest["driver_sha256"]
        and digest(helper) == manifest["helper_sha256"]
        and digest(args.panel) == manifest["panel_sha256"]
    )
    write_json(
        root / "receipt.json",
        {
            **summary,
            "source_verified_after_run": verified,
            "manifest_sha256": digest(root / "manifest.json"),
            "results_sha256": digest(root / "results.json"),
        },
    )
    print(summary, flush=True)
    if not verified or summary["equivalent"] != len(rows):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
