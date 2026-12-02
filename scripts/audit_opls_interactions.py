"""Audit typed proper paths and attempt complete assignment/force/short MD."""

import argparse
import gzip
import json
import os
import re
from pathlib import Path

from island.forcefields.chemical_gaps import input_graph
from island.forcefields.emc import _field_sources
from island.forcefields.emc_profiles import install
from island.forcefields.emc_typing_audit import trace_typing
from island.forcefields.opls_environment_audit import audit_interactions
from scripts.benchmark_silicon import probe


def run(panel, profile, out):
    names = [c["case"] for c in panel]
    if (
        not names
        or len(names) != len(set(names))
        or any(not re.fullmatch(r"[A-Za-z0-9_-]+", n) for n in names)
    ):
        raise ValueError("Cases must be unique path-safe names")
    out.mkdir(parents=True, exist_ok=False)
    field = out / "field"
    install(profile, field)
    hashes = _field_sources("opls/2024/opls-aa", None, field)[3]
    (out / "panel.json").write_text(json.dumps(panel, indent=2) + "\n")
    records = []
    for case in panel:
        record = {**case, "profile": profile}
        try:
            graph = input_graph(case["spec"])
            trace = trace_typing(
                graph, "opls", out / (case["case"] + "-trace"), field_dir=field
            )
            inventory = audit_interactions(trace, field / "opls/2024/opls-aa.prm")
            with gzip.open(out / (case["case"] + "-queries.json.gz"), "wt") as handle:
                json.dump(inventory, handle, indent=2)
            record.update(
                typed_complete=trace["typed_complete"],
                native_application_exit_code=trace["native_application_exit_code"],
                reported_terms=trace["reported_missing_terms"],
                untyped_sites=trace["untyped_sites"],
                ether_environments=inventory["ether_environments"],
            )
        except Exception as error:  # noqa: BLE001 -- retain every diagnostic failure
            record["audit_error"] = str(error)
        try:
            graph = input_graph(case["spec"])
            record["complete_check"] = probe(
                case,
                "opls",
                field,
                out / case["case"],
                os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                hashes,
                graph=graph,
            )
        except Exception as error:  # noqa: BLE001 -- a graph error is still a failed case
            record["complete_check"] = {
                "assignment": "failed",
                "force": "unmeasured",
                "md": "unmeasured",
                "input_error": str(error),
            }
        records.append(record)
        (out / "results.json").write_text(
            json.dumps(records, indent=2, allow_nan=False) + "\n"
        )
        print(
            case["case"],
            record.get("typed_complete"),
            record["complete_check"]["assignment"],
            record["complete_check"]["md"],
            flush=True,
        )
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--profile", default="opls-source-domains-v1")
    args = p.parse_args()
    run(json.loads(args.panel.read_text()), args.profile, args.out)


if __name__ == "__main__":
    main()
