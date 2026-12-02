"""Separate original H-capped OPLS failures from explicit methyl-cap experiments."""

import argparse
import gzip
import json
from pathlib import Path

from island.forcefields.chemical_gaps import input_graph, reported_terms
from island.forcefields.emc_profiles import install
from island.forcefields.emc_typing_audit import trace_typing
from island.forcefields.polymer_context import polymer_context


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    install("opls-source-domains-v1", field)
    with gzip.open("docs/evidence/phase_4j149/opls-results.jsonl.gz", "rt") as handle:
        source = [json.loads(line) for line in handle]
    targets = []
    for row in source:
        if row["panel"] != "fixed982" or row["strict"]:
            continue
        terms = reported_terms(row.get("failure", {}).get("diagnostic", ""))
        if any(
            t["kind"] == "charge_increment"
            and set(t["types"]) in ({"c4", "o2e"}, {"c3oe", "o2h"})
            for t in terms
        ):
            targets.append(
                {k: row[k] for k in ("id", "psmiles", "dp", "end_groups") if k in row}
                | {"reported_terms": terms}
            )
    (args.out / "candidates.json").write_text(json.dumps(targets, indent=2) + "\n")
    results = []
    for record in targets:
        if record["id"] not in ("PI659", "PI947", "PI310", "PI1133"):
            continue
        for caps in ([None, None], ["*C", "*C"]):
            name = record["id"] + (
                "-original-H" if caps[0] is None else "-separate-methyl-experiment"
            )
            spec = {
                k: v for k, v in record.items() if k in ("psmiles", "dp", "end_groups")
            }
            spec["end_groups"] = caps
            graph = input_graph(spec)
            trace = trace_typing(
                graph, "opls", args.out / name, field_dir=field, timeout=60
            )
            context = polymer_context(graph)
            roles = {s["site_id"]: s for s in context["sites"]}
            trace["polymer_context"] = context
            for atom in trace["atoms"]:
                atom["context"] = roles.get(atom["site"])
            trace.update(
                case=name,
                input=spec,
                original_benchmark=caps[0] is None,
                coverage_change_claimed=False,
            )
            results.append(trace)
            (args.out / "results.json").write_text(json.dumps(results, indent=2) + "\n")
            print(
                name,
                trace["typed_complete"],
                trace["native_application_exit_code"],
                trace["reported_missing_terms"],
                flush=True,
            )


if __name__ == "__main__":
    main()
