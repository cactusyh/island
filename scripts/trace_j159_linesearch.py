"""Run one immutable diagnostic while recording LAMMPS quadratic line-search probes."""

import argparse
import json
import os
import shutil
from dataclasses import asdict
from pathlib import Path

from island.workflows.recipe import digest, write_json
from island.workflows.recipe_minimization import run_minimization
from island.workflows.recipe_preparation import RecipeMinimization


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("assignment", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--lammps", required=True)
    parser.add_argument("--trace-library", type=Path, required=True)
    parser.add_argument("--coulomb-table-bits", type=int, default=12)
    args = parser.parse_args()
    assignment, output = args.assignment.resolve(), args.output.resolve()
    library = args.trace_library.resolve()
    if not library.is_file():
        raise FileNotFoundError(library)
    existing = os.environ.get("LD_PRELOAD")
    os.environ["LD_PRELOAD"] = str(library) + (f":{existing}" if existing else "")
    settings = RecipeMinimization(
        style="cg",
        dmax_A=0.08,
        energy_tolerance=0,
        force_tolerance_kcal_mol_A=0.1,
        max_iterations=5000,
        max_evaluations=20000,
        require_force_convergence=False,
    )
    result = run_minimization(
        assignment,
        output,
        settings,
        lammps=args.lammps,
        kspace_accuracy=1e-5,
        threads=2,
        coulomb_table_bits=args.coulomb_table_bits,
        line_search="quadratic",
    )
    trace = output / "minimization/linesearch-trace.json"
    if not trace.is_file():
        raise ValueError("The trace library did not capture quadratic line searches")
    record = json.loads(trace.read_text())
    if not record.get("valid") or record["line_calls"] < 1:
        raise ValueError("Trace is empty or invalid")
    write_json(
        output / "trace-binding.json",
        {
            "schema": 1,
            "assignment_checkpoint_sha256": digest(assignment / "checkpoint.json"),
            "result": result,
            "settings": asdict(settings),
            "coulomb_table_bits": args.coulomb_table_bits,
            "line_search": "quadratic",
            "engine_sha256": digest(Path(shutil.which(args.lammps))),
            "trace_library_sha256": digest(library),
            "trace_source_sha256": digest(
                Path(__file__).with_name("j159_linesearch_trace.cpp")
            ),
            "trace_sha256": digest(trace),
            "line_calls": record["line_calls"],
            "failure_code": record["failure_code"],
        },
    )
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
