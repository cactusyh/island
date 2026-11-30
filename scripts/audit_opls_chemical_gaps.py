"""Rebuild archived final-graph diagnostics, or run an explicit chemical probe set."""

import argparse
import gzip
import json
import tarfile
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.forcefields._emc_graph_input import chemical_input
from island.forcefields.chemical_gaps import gap_matrix, input_graph
from scripts.benchmark_final_graphs import execute, write


def probe_jobs(manifest, field, timeout):
    if manifest.get("schema") != 1 or not manifest.get("cases"):
        raise ValueError("Expected a nonempty schema-1 chemical probe manifest")
    jobs, identities, seen_graphs = [], set(), {}
    for case in manifest["cases"]:
        if case["id"] in identities:
            raise ValueError("Duplicate probe ID")
        identities.add(case["id"])
        if case.get("role") not in {"control", "development", "holdout", "boundary"}:
            raise ValueError("Declare control, development, holdout or boundary role")
        mol, _, _ = chemical_input(input_graph(case))
        mol = Chem.RemoveHs(mol)
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        identity = Chem.MolToSmiles(mol, isomericSmiles=True)
        if identity in seen_graphs:
            raise ValueError(
                f"Duplicate chemical graph: {case['id']}, {seen_graphs[identity]}"
            )
        seen_graphs[identity] = case["id"]
        jobs.append(
            {
                **case,
                "panel": "chemical_environments_j121",
                "field": "opls",
                "mode": "graph",
                "field_dir": str(field.resolve()),
                "seed": 2026,
                "backend_timeout": timeout,
            }
        )
    return jobs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    replay = sub.add_parser(
        "replay", help="Analyze existing JSONL(.gz); no new assignment"
    )
    replay.add_argument("records", type=Path)
    replay.add_argument("output", type=Path)
    replay.add_argument(
        "--member", help="Read this regular JSONL member without extracting an archive"
    )
    probe = sub.add_parser(
        "probe", help="Run bounded native assignment on declared graphs"
    )
    probe.add_argument("manifest", type=Path)
    probe.add_argument("field_dir", type=Path)
    probe.add_argument("output", type=Path)
    probe.add_argument("--workers", type=int, default=4)
    probe.add_argument("--timeout", type=float, default=15)
    args = parser.parse_args()
    if args.command == "replay":
        raw = args.records.read_bytes()
        payload, name = raw, args.records.name
        if args.member:
            with tarfile.open(args.records) as archive:
                member = archive.getmember(args.member)
                if not member.isfile():
                    raise ValueError("Archive member must be a regular file")
                payload = archive.extractfile(member).read()
            name = args.member
        text = (
            gzip.decompress(payload).decode()
            if name.endswith(".gz")
            else payload.decode()
        )
        rows = [json.loads(line) for line in text.splitlines() if line.strip()]
        rows = [
            r for r in rows if r.get("field") == "opls" and r.get("mode") == "graph"
        ]
        if not rows:
            raise ValueError("No OPLS final-graph outcomes in archive")
        result = gap_matrix(rows)
        result["source"] = {
            "path": str(args.records),
            "sha256": sha256(raw).hexdigest(),
            "member": args.member,
            "payload_sha256": sha256(payload).hexdigest(),
        }
        # Exclusive creation avoids overwriting a prior audit.
        with args.output.open("x") as handle:
            json.dump(result, handle, indent=2, allow_nan=False)
            handle.write("\n")
    else:
        if args.workers < 1 or not 0 < args.timeout < 3600:
            raise ValueError("Positive workers and timeout below 3600 seconds required")
        raw = args.manifest.read_bytes()
        from island.forcefields.emc import _field_sources

        _, executable, _, hashes = _field_sources(
            "opls/2024/opls-aa", None, args.field_dir
        )
        if not executable.is_file():
            raise FileNotFoundError(executable)
        jobs = probe_jobs(json.loads(raw), args.field_dir, args.timeout)
        args.output.mkdir(parents=True, exist_ok=False)
        root = args.output / "cases"
        root.mkdir()
        with ThreadPoolExecutor(args.workers) as pool:
            rows = list(
                pool.map(lambda job: execute(job, root, args.timeout * 4 + 30), jobs)
            )
        write(args.output / "outcomes.json", rows)
        result = gap_matrix(rows)
        result["source"] = {
            "path": str(args.manifest),
            "sha256": sha256(raw).hexdigest(),
        }
        result["backend"] = {
            "path": str(executable),
            "sha256": sha256(executable.read_bytes()).hexdigest(),
            "field_sha256": hashes,
        }
        result["qualification"] = (
            "Assignment probes only; holdouts have not validated fitted parameters or properties"
        )
        write(args.output / "matrix.json", result)
    print(
        json.dumps(
            {
                k: {
                    n: g[n]
                    for n in ("attempted", "assigned", "reconstruction_failures")
                }
                for k, g in result["groups"].items()
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
