"""Prepare restrained-MM geometries before QM screening; retain failed minima."""

import argparse
import json
import shutil
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from scripts.compare_j117_qm import relaxed_energy


def write_preparation(out, rows):
    (out / "preparation.json").write_text(json.dumps(rows, indent=2) + "\n")
    prepared = [r["prepared_request"] for r in rows if r["status"] == "converged"]
    if not rows or len(prepared) != len(rows):
        raise SystemExit(
            "Incomplete preparation: see preparation.json; no runnable manifest emitted"
        )
    (out / "manifest.json").write_text(json.dumps(prepared, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qm_rigid", type=Path)
    parser.add_argument("comparison", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Positive workers required")
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.comparison / "field"
    requests = json.loads((args.qm_rigid / "manifest.json").read_text())

    def prepare(item):
        i, request = item
        row = {"point": i, "request": request}
        try:
            result = json.loads(
                (args.qm_rigid / f"point-{i:03d}/result.json").read_text()
            )
            geometry = args.qm_rigid / f"point-{i:03d}/optimized.mol"
            if (
                result["request"] != request
                or sha256(geometry.read_bytes()).hexdigest()
                != result["geometry_sha256"]
            ):
                raise ValueError("QM geometry/request binding changed")
            mol = Chem.MolFromMolFile(str(geometry), removeHs=False)
            for atom, position in enumerate(result["geometry_angstrom"]):
                mol.GetConformer().SetAtomPosition(atom, position)
            assignment = assign_polymer_parameters(
                mol, "opls", field_dir=field, backend_timeout=30
            )
            target = args.out / f"point-{i:03d}"
            target.mkdir()
            # Reuse the already qualified gas-phase energy convention.
            for name in ("check.in", "system.params"):
                shutil.copy2(args.comparison / f"point-{i:03d}" / name, target / name)
            (target / "system.data").write_text(assignment.data)
            relaxed = relaxed_energy(target, mol, assignment, request)
            row["minimization"] = relaxed
            row["status"] = relaxed["status"]
            if relaxed["status"] == "converged":
                path = (target / "relaxed.mol").resolve()
                row["prepared_request"] = {
                    **request,
                    "calculation": "prepared_single_point",
                    "reference_geometry": {
                        "path": str(path),
                        "sha256": sha256(path.read_bytes()).hexdigest(),
                        "protocol": "Constrained OPLS-junction-research-v1 MM minimum; restraint excluded from physical energy; NOT a QM-optimized geometry",
                        "field_sha256": assignment.field_sha256,
                        "minimization": relaxed,
                    },
                }
        except Exception as exc:  # noqa: BLE001 -- preserve failed preparations
            row.update(status="failed", error=str(exc))
        print(i, row["status"], flush=True)
        return row

    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(prepare, enumerate(requests)))
    write_preparation(args.out, rows)


if __name__ == "__main__":
    main()
