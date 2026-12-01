"""Explicit rigid or constrained-optimized Psi4 scans; no coefficients fitted."""

import argparse
import hashlib
import json
import math
import os
import signal
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
from pathlib import Path


def load_prepared_geometry(mol, reference):
    """Read hash-bound coordinates only when atom identities/order match."""
    from rdkit import Chem

    path = Path(reference["path"])
    if hashlib.sha256(path.read_bytes()).hexdigest() != reference["sha256"]:
        raise ValueError("Prepared geometry hash mismatch")
    loaded = Chem.MolFromMolFile(str(path), removeHs=False)

    def graph_identity(molecule):
        return (
            [
                (a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope())
                for a in molecule.GetAtoms()
            ],
            sorted(
                (
                    min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    str(b.GetBondType()),
                )
                for b in molecule.GetBonds()
            ),
        )

    if loaded is None or graph_identity(mol) != graph_identity(loaded):
        raise ValueError("Prepared geometry atom order or chemistry changed")
    return loaded


def worker(request, out):
    calculation = request.get("calculation", "constrained_optimization")
    if calculation not in (
        "constrained_optimization",
        "rigid_single_point",
        "prepared_single_point",
    ):
        raise ValueError("Unknown QM scan calculation protocol")
    out.mkdir(parents=True, exist_ok=False)
    os.chdir(out)
    import numpy as np
    import psi4
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms

    (out / "request.json").write_text(json.dumps(request, indent=2) + "\n")
    psi4.set_num_threads(1)
    psi4.set_memory("1 GB")
    psi4.set_output_file(str(out / "psi4.out"), False)
    parsed = Chem.MolFromSmiles(request["smiles"])
    if (
        parsed is None
        or Chem.GetFormalCharge(parsed) != 0
        or any(a.GetNumRadicalElectrons() for a in parsed.GetAtoms())
    ):
        raise ValueError(
            "QM reference campaign requires a neutral closed-shell molecule"
        )
    mol = Chem.AddHs(parsed)
    initial_geometry = request.get("initial_geometry")
    if initial_geometry is not None and (
        calculation != "constrained_optimization"
        or "initial_seed" in request
        or "reference_geometry" in request
    ):
        raise ValueError(
            "An explicit optimization start is exclusive with rigid references and random seeds"
        )
    if initial_geometry is not None:
        mol = load_prepared_geometry(mol, initial_geometry)
    elif calculation == "prepared_single_point":
        mol = load_prepared_geometry(mol, request["reference_geometry"])
    else:
        if "reference_geometry" in request:
            raise ValueError(
                "Prepared geometry requires prepared_single_point protocol"
            )
        params = AllChem.ETKDGv3()
        seed = request.get("initial_seed", 2026)
        if type(seed) is not int or not 1 <= seed < 2**31:
            raise ValueError("Initial conformer seed must be a positive 32-bit integer")
        params.randomSeed = seed
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise ValueError("Embedding failed")
        AllChem.MMFFOptimizeMolecule(mol)
    torsion = request["torsion"]
    if len(torsion) != 4 or len(set(torsion)) != 4:
        raise ValueError("Four distinct torsion indices required")
    if any(mol.GetBondBetweenAtoms(a, b) is None for a, b in pairwise(torsion)):
        raise ValueError("Torsion is not a bonded path")
    if calculation != "prepared_single_point":
        rdMolTransforms.SetDihedralDeg(
            mol.GetConformer(), *torsion, request["angle_deg"]
        )
    initial = mol.GetConformer().GetPositions()
    geometry = (
        "0 1\n"
        + "\n".join(
            f"{a.GetSymbol()} {x:.12f} {y:.12f} {z:.12f}"
            for a, (x, y, z) in zip(mol.GetAtoms(), initial)
        )
        + "\nunits angstrom\nsymmetry c1\nno_reorient\nno_com"
    )
    qm = psi4.geometry(geometry)
    psi4.set_options(
        {
            "scf_type": "df",
            "e_convergence": 1e-9,
            "d_convergence": 1e-8,
            "geom_maxiter": 100,
            "optking__frozen_dihedral": " ".join(str(i + 1) for i in torsion),
        }
    )
    compute = (
        psi4.optimize if calculation == "constrained_optimization" else psi4.energy
    )
    energy, _wfn = compute(request["method"], molecule=qm, return_wfn=True)
    xyz = np.array(qm.geometry()) * psi4.constants.bohr2angstroms
    for i, pos in enumerate(xyz):
        mol.GetConformer().SetAtomPosition(i, pos)
    actual = rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *torsion)
    difference = abs((actual - request["angle_deg"] + 180) % 360 - 180)
    if not math.isfinite(energy) or difference > 0.2:
        raise ValueError("Nonfinite energy or torsion constraint lost")
    Chem.MolToMolFile(mol, str(out / "optimized.mol"))
    result = {
        "status": "converged",
        "calculation": calculation,
        "request": request,
        "psi4_version": psi4.__version__,
        "energy_hartree": energy,
        "actual_angle_deg": actual,
        "geometry_angstrom": xyz.tolist(),
        "request_sha256": hashlib.sha256(
            (out / "request.json").read_bytes()
        ).hexdigest(),
        "geometry_sha256": hashlib.sha256(
            (out / "optimized.mol").read_bytes()
        ).hexdigest(),
        "interpretation": (
            "Gas-phase constrained QM reference; not force-field or condensed-phase validation"
            if calculation == "constrained_optimization"
            else (
                "Hash-bound prepared geometry; SCF converged, geometry NOT QM optimized; not a QM-relaxed barrier or property validation"
                if calculation == "prepared_single_point"
                else "Rigid torsion rotation of MMFF-started geometry; SCF converged, geometry NOT QM optimized; not a relaxed barrier or property validation"
            )
        ),
    }
    (out / "result.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--request", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--timeout", type=float, default=900)
    args = p.parse_args()
    if args.request:
        worker(json.loads(args.request.read_text()), args.out.resolve())
        return
    if (
        args.manifest is None
        or args.workers < 1
        or not math.isfinite(args.timeout)
        or args.timeout <= 0
    ):
        p.error("manifest, positive workers and finite timeout required")
    jobs = json.loads(args.manifest.read_text())
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "manifest.json").write_text(json.dumps(jobs, indent=2) + "\n")

    def run(item):
        n, request = item
        request_path = args.out / f"request-{n:03d}.json"
        request_path.write_text(json.dumps(request))
        target = args.out / f"point-{n:03d}"
        try:
            with (args.out / f"point-{n:03d}.log").open("w") as log:
                process = subprocess.Popen(
                    [
                        sys.executable,
                        __file__,
                        "--request",
                        str(request_path.resolve()),
                        "--out",
                        str(target.resolve()),
                    ],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    start_new_session=True,
                    env={
                        **os.environ,
                        "OMP_NUM_THREADS": "1",
                        "OPENBLAS_NUM_THREADS": "1",
                    },
                )
                try:
                    process.wait(timeout=args.timeout)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                    raise
            if process.returncode:
                return {
                    "status": "failed",
                    "request": request,
                    "returncode": process.returncode,
                }
            return json.loads((target / "result.json").read_text())
        except subprocess.TimeoutExpired:
            return {"status": "timeout", "request": request}

    with ThreadPoolExecutor(args.workers) as pool:
        results = list(pool.map(run, enumerate(jobs)))
    (args.out / "summary.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    if any(r["status"] != "converged" for r in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
