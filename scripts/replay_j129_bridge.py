"""Paired final-graph replay on the J126 release inputs, including bridge domains."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.forcefields._emc_graph_input import chemical_input
from island.forcefields.chemical_gaps import input_graph
from scripts.benchmark_final_graphs import run_case, summarize
from scripts.validate_j123_controls import INPUT_KEYS


def bridge_domains(row):
    mol = Chem.AddHs(chemical_input(input_graph(row))[0])
    pattern = Chem.MolFromSmarts("[c]-[C;X4]-[C;X4]-F")

    def env(atom):
        if atom.GetIsAromatic():
            return "aryl" if atom.GetAtomicNum() == 6 else atom.GetSymbol()
        if (
            atom.GetAtomicNum() == 6
            and sum(n.GetAtomicNum() == 9 for n in atom.GetNeighbors()) == 3
        ):
            return "CF3"
        return atom.GetSymbol()

    return sorted(
        {
            "/".join(
                ",".join(sorted(env(n) for n in mol.GetAtomWithIdx(i).GetNeighbors()))
                for i in (center, terminal)
            )
            for _, center, terminal, _ in mol.GetSubstructMatches(pattern)
        }
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    e = Path("docs/evidence/phase_4j126/full-panel")
    base = json.loads((e / "summary.json").read_text())
    rows = []
    for name, digest in base["result_files_sha256"].items():
        raw = (e / name).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError("J126 reference changed")
        rows.extend(map(json.loads, gzip.decompress(raw).splitlines()))

    def target(r):
        return r["panel"] == "fixed982" and any(
            "[c3a:c4:c4:f1]" in t or "[f1:c4:c4:c3a]" in t
            for t in r.get("failure", {}).get("parameter_tuples", [])
        )

    rows.sort(key=lambda r: (not target(r), -r.get("seconds", 0)))
    targets = {r["id"]: bridge_domains(r) for r in rows if target(r)}
    if len(rows) != 1016 or len(targets) != 54:
        raise ValueError("Incomplete J126 panel")
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "target-domains.json").write_text(json.dumps(targets, indent=2) + "\n")
    jobs = [
        {
            **{k: r[k] for k in INPUT_KEYS if k in r},
            "field_dir": str(args.field.resolve()),
            "backend_timeout": 30,
        }
        for r in rows
    ]
    with (
        ProcessPoolExecutor(args.workers) as pool,
        gzip.open(args.out / "results.jsonl.gz", "wt") as handle,
    ):
        new = []
        for result in pool.map(run_case, jobs):
            handle.write(json.dumps(result) + "\n")
            new.append(result)
            if len(new) % 50 == 0:
                print(len(new), flush=True)
    summary = summarize(new, jobs)
    summary["changes"] = [
        {"id": r["id"], "panel": r["panel"], "old": r["assigned"], "new": s["assigned"]}
        for r, s in zip(rows, new, strict=True)
        if r["assigned"] != s["assigned"]
    ]
    summary["target_assigned"] = [
        r["id"]
        for r in new
        if r["panel"] == "fixed982" and r["id"] in targets and r["assigned"]
    ]
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
