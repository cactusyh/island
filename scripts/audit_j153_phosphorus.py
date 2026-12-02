"""Reproduce source comparisons, strict native typing and P interaction queries."""

import argparse
import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from island.forcefields.chemical_gaps import input_graph
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from island.forcefields.emc_typing_audit import trace_typing
from island.forcefields.pcff.phosphorus_audit import (
    compare_sources,
    graph_queries,
    source_inventory,
)

CASES = {
    "trimethylphosphine": "CP(C)C",
    "triphenylphosphine": "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
    "trimethylphosphine-oxide": "CP(=O)(C)C",
    "triphenylphosphine-oxide": "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
    "ethyl-diphenylphosphine-oxide": "CCP(=O)(c1ccccc1)c1ccccc1",
    "trimethyl-phosphate": "COP(=O)(OC)OC",
    "triethyl-phosphate": "CCOP(=O)(OCC)OCC",
    "dimethyl-methylphosphonate": "COP(=O)(OC)C",
    "methylphosphonic-acid": "CP(=O)(O)O",
    "dimethyl-phosphate-anion": "COP(=O)([O-])OC",
    "methyl-phosphate-dianion": "COP(=O)([O-])[O-]",
    "phosphazene": "ClP1(Cl)=NP(Cl)(Cl)=NP(Cl)(Cl)=N1",
    "tetramethylphosphonium": "C[P+](C)(C)C",
    "trimethylphosphine-sulfide": "CP(=S)(C)C",
    "ethane-control": "CC",
    "ethanol-control": "CCO",
    "ether-control": "COC",
    "ester-control": "CC(=O)OC",
    "acid-control": "CC(=O)O",
    "acetate-control": "CC(=O)[O-]",
}
PROFILES = ("native", "pcff-benzyl-ester-research-v1", "pcff-phosphate-typing-v1")


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--local-frc", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    native = _field_sources("pcff", None, None)[2]
    fields = {"native": native}
    for profile in PROFILES[1:]:
        fields[profile] = args.out / profile
        install(profile, fields[profile])
    sources = {"local": source_inventory(args.local_frc)}
    for name, directory in fields.items():
        sources[name] = source_inventory(directory / "cff/pcff/pcff.frc")
    write(args.out / "sources.json", sources)
    write(
        args.out / "source-comparisons.json",
        {
            "local_vs_native": compare_sources(sources["local"], sources["native"]),
            "native_vs_parent": compare_sources(
                sources["native"], sources[PROFILES[1]]
            ),
            "parent_vs_new": compare_sources(
                sources[PROFILES[1]], sources[PROFILES[2]]
            ),
        },
    )
    cases = [(name, {"smiles": smi}) for name, smi in CASES.items()]
    panel = Path("docs/evidence/phase_4j149/combined-results.jsonl.gz")
    with gzip.open(panel, "rt") as handle:
        for line in handle:
            row = json.loads(line)
            if (
                row["field"] == "pcff"
                and row["panel"] == "fixed982"
                and row["id"] in ("PI380", "PI1011", "PI381")
            ):
                cases.append(
                    (
                        row["id"],
                        {
                            k: row[k]
                            for k in ("psmiles", "dp", "end_groups")
                            if k in row
                        },
                    )
                )
    write(args.out / "cases.json", dict(cases))
    jobs = [
        (name, spec, profile, traversal)
        for name, spec in cases
        for profile in PROFILES
        for traversal in ("input", "reverse")
    ]

    def check(job):
        name, spec, profile, traversal = job
        out = args.out / "traces" / profile / (name + "-" + traversal)
        result = {
            "case": name,
            "input": spec,
            "profile": profile,
            "traversal": traversal,
        }
        try:
            graph = input_graph(spec)
            trace = trace_typing(
                graph, "pcff", out, field_dir=fields[profile], traversal=traversal
            )
            result.update(trace)
            if trace["typed_complete"] and any(
                a["element"] == "P" for a in trace["atoms"]
            ):
                query = graph_queries(trace, fields[profile] / "cff/pcff/pcff.frc")
                with gzip.open(out / "source-queries.json.gz", "wt") as h:
                    json.dump(query, h, indent=2)
                result["source_query_counts"] = query["counts"]
        except Exception as exc:  # noqa: BLE001 -- retain every failed audit job
            result["audit_error"] = {"type": type(exc).__name__, "message": str(exc)}
        return result

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = []
        for result in pool.map(check, jobs):
            results.append(result)
            write(args.out / "results.json", results)
            print(
                result["profile"],
                result["case"],
                result["traversal"],
                result.get("typed_complete"),
                result.get("audit_error", ""),
                flush=True,
            )
    by_key = {(r["case"], r["profile"], r["traversal"]): r for r in results}
    comparisons = []
    for name, _ in cases:
        item = {"case": name}
        for profile in PROFILES:
            a, b = (by_key[name, profile, t] for t in ("input", "reverse"))
            item[profile] = {
                "trace_complete": a.get("typed_complete", False)
                and b.get("typed_complete", False),
                "atom_types_equal_under_reverse": a.get("atoms") == b.get("atoms")
                if "atoms" in a and "atoms" in b
                else None,
            }
        a, b = (by_key[name, p, "input"] for p in PROFILES[1:])
        item["changed_atoms"] = (
            [
                {
                    "index": x["index"],
                    "element": x["element"],
                    "parent": x["type"],
                    "new": y["type"],
                }
                for x, y in zip(a.get("atoms", []), b.get("atoms", []), strict=True)
                if x["type"] != y["type"]
            ]
            if "atoms" in a and "atoms" in b
            else None
        )
        comparisons.append(item)
    write(args.out / "typing-comparisons.json", comparisons)
    if any("audit_error" in r for r in results):
        raise SystemExit(
            "Audit errors retained; inspect results before claiming completion"
        )


if __name__ == "__main__":
    main()
