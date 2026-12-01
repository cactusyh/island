"""Compare explicit gas-phase OPLS energies to converged QM geometries.

No fitting, parameter promotion, or interpolation of failed QM points.
"""

import argparse
import json
import os
import re
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from island.epoxy.dynamics import invoke
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install


def restraint_phase(candidates):
    # LAMMPS can round an exactly zero harmonic restraint slightly negative.
    if set(candidates) != {0, 180} or not all(
        np.isfinite(v) for v in candidates.values()
    ):
        raise ValueError("Invalid native restraint phase probes")
    offset = min(candidates, key=candidates.get)
    if not -1e-8 <= candidates[offset] < 0.1:
        raise ValueError("Unqualified native restraint phase convention")
    return offset


def relaxed_energy(out, mol, assignment, request):
    ids = [assignment.site_to_atom_id[i] for i in request["torsion"]]
    base = (out / "check.in").read_text()
    probe = base
    for offset in (0, 180):
        probe += (
            f"fix probe all restrain dihedral {' '.join(map(str, ids))} 10000 10000 {request['angle_deg'] + offset}\n"
            f'fix_modify probe energy yes\nrun 0\nprint "$(f_probe:%.16g)" file probe-{offset}.txt\nunfix probe\n'
        )
    (out / "probe.in").write_text(probe)
    invoke(
        os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        ["-in", "probe.in"],
        out,
        "probe-screen.log",
    )
    candidates = {
        offset: float((out / f"probe-{offset}.txt").read_text()) for offset in (0, 180)
    }
    offset = restraint_phase(candidates)
    script = base
    script += (
        f"fix constraint all restrain dihedral {' '.join(map(str, ids))} 10000 10000 {request['angle_deg'] + offset}\n"
        "fix_modify constraint energy yes\ntimestep 0.02\nmin_style fire\nmin_modify dmax 0.05\n"
        "minimize 0 1e-7 100000 1000000\nrun 0\n"
        'print "$(pe:%.16g) $(f_constraint:%.16g) $(ebond:%.16g) $(eangle:%.16g) $(edihed:%.16g) $(eimp:%.16g) $(evdwl:%.16g) $(ecoul:%.16g)" file relaxed-energies.txt\n'
        "write_dump all custom relaxed.dump id x y z vx vy vz fx fy fz modify sort id format float %.16g\n"
    )
    (out / "relax.in").write_text(script)
    invoke(
        os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
        ["-in", "relax.in"],
        out,
        "relax-screen.log",
    )
    lines = (out / "relaxed.dump").read_text().splitlines()
    if (
        lines[2] != "ITEM: NUMBER OF ATOMS"
        or int(lines[3]) != mol.GetNumAtoms()
        or lines[4] != "ITEM: BOX BOUNDS ff ff ff"
        or lines[8] != "ITEM: ATOMS id x y z vx vy vz fx fy fz"
    ):
        raise ValueError("Invalid finite gas-phase dump")
    table = np.array([line.split() for line in lines[9:]], dtype=float)
    if (
        table.shape != (mol.GetNumAtoms(), 10)
        or not np.isfinite(table).all()
        or not np.array_equal(table[:, 0], np.arange(1, mol.GetNumAtoms() + 1))
    ):
        raise ValueError("Invalid gas-phase atom IDs or positions")
    xyz, forces = table[:, 1:4], table[:, 7:10]
    for site in range(mol.GetNumAtoms()):
        mol.GetConformer().SetAtomPosition(
            site, xyz[assignment.site_to_atom_id[site] - 1]
        )
    actual = rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *request["torsion"])
    deviation = abs((actual - request["angle_deg"] + 180) % 360 - 180)
    energy = np.loadtxt(out / "relaxed-energies.txt")
    max_force = float(np.max(np.abs(forces)))
    criterion = re.search(
        r"Stopping criterion = ([^\n]+)", (out / "relax-screen.log").read_text()
    )
    passed = bool(
        criterion
        and criterion[1] in ("energy tolerance", "force tolerance")
        and deviation < 0.2
        and max_force < 1e-3
        and np.isfinite(energy).all()
    )
    physical = float(energy[0] - energy[1])
    if abs(physical - float(sum(energy[2:]))) > 1e-6:
        raise ValueError("Restraint energy subtraction mismatch")
    Chem.MolToMolFile(mol, str(out / "relaxed.mol"))
    return {
        "status": "converged" if passed else "not_converged",
        "physical_energy_kcal_mol": physical,
        "restraint_energy_kcal_mol": float(energy[1]),
        "angle_deg": actual,
        "angle_error_deg": deviation,
        "maximum_residual_force": max_force,
        "stopping_criterion": criterion[1] if criterion else None,
        "restraint_K": 10000,
        "native_phase_offset_deg": offset,
        "phase_probe_energies": candidates,
    }


def scan_identity(request):
    """Never pool different geometries/protocols under the same display name."""
    name = request.get("name", request.get("id"))
    if not isinstance(name, str) or not name:
        raise ValueError("QM scan requires a nonempty name or id")
    return (
        name,
        request["smiles"],
        tuple(request["torsion"]),
        request["method"],
        request.get("calculation", "constrained_optimization"),
        (
            "prepared"
            if "initial_geometry" in request or "reference_geometry" in request
            else f"seed-{request.get('initial_seed', 2026)}"
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qm", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--profile",
        default="opls-polymer-v8",
        choices=(
            "opls-polymer-v8",
            "opls-junction-research-v1",
            "opls-junction-research-v2",
            "opls-nitrile-fit-v1",
            "opls-imide-research-v1",
            "opls-polymer-research-j131",
            "opls-para-bromo-aryl-ether-v1",
            "opls-imide-fit-v1",
            "opls-cyclic-aryl-ether-v1",
            "opls-fluoro-bridge-v1",
        ),
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    field = args.out / "field"
    manifest = install(args.profile, field)
    groups = compare(args.qm, args.out, field, manifest)
    print(json.dumps(groups, indent=2))


def compare(qm_dir, outdir, field, manifest, *, family="opls"):
    """Evaluate a previously installed native field on a frozen reference campaign."""
    rows = []
    for n, request in enumerate(json.loads((qm_dir / "manifest.json").read_text())):
        source = qm_dir / f"point-{n:03d}"
        row = {"point": n, "request": request, "status": "qm_not_converged"}
        if (source / "result.json").exists():
            qm = json.loads((source / "result.json").read_text())
            if qm["request"] != request:
                raise ValueError("QM result does not match scan request")
            if qm["status"] != "converged":
                rows.append(row)
                continue
            row["qm_energy_hartree"] = qm["energy_hartree"]
            geometry = source / "optimized.mol"
            row["qm_result_sha256"] = sha256(
                (source / "result.json").read_bytes()
            ).hexdigest()
            if sha256(geometry.read_bytes()).hexdigest() != qm["geometry_sha256"]:
                raise ValueError("Changed QM optimized geometry")
            try:
                mol = Chem.MolFromMolFile(str(geometry), removeHs=False)
                xyz = np.asarray(qm["geometry_angstrom"], dtype=float)
                if (
                    mol is None
                    or xyz.shape != (mol.GetNumAtoms(), 3)
                    or not np.isfinite(xyz).all()
                ):
                    raise ValueError("Invalid QM reference geometry")
                for atom, position in enumerate(xyz):
                    mol.GetConformer().SetAtomPosition(atom, position)
                assignment = assign_polymer_parameters(
                    mol, family, field_dir=field, backend_timeout=30
                )
                out = outdir / f"point-{n:03d}"
                out.mkdir()
                (out / "assignment.json").write_text(
                    json.dumps(asdict(assignment), indent=2)
                )
                (out / "system.data").write_text(assignment.data)
                # 100 A exceeds the full molecular extent; include all gas-phase pairs.
                xyz = mol.GetConformer().GetPositions()
                if np.max(np.linalg.norm(xyz[:, None] - xyz[None, :], axis=-1)) >= 90:
                    raise ValueError(
                        "Gas molecule exceeds the pair cutoff qualification"
                    )
                params, replacements = re.subn(
                    r"(?m)^pair_style\s+(lj/(?:cut|class2))/coul/long[^\n]*$",
                    r"pair_style \1/coul/cut 100.0",
                    assignment.parameters,
                )
                if replacements != 1:
                    raise ValueError("Unexpected native pair convention")
                (out / "system.params").write_text(params)
                (out / "check.in").write_text(
                    'units real\natom_style full\nboundary f f f\nread_data system.data\ninclude system.params\npair_modify tail no\nthermo_modify norm no\nrun 0\nprint "$(pe:%.16g) $(ebond:%.16g) $(eangle:%.16g) $(edihed:%.16g) $(eimp:%.16g) $(evdwl:%.16g) $(ecoul:%.16g)" file energies.txt\n'
                )
                invoke(
                    os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
                    ["-in", "check.in"],
                    out,
                    "screen.log",
                )
                energies = np.loadtxt(out / "energies.txt")
                if not np.isfinite(energies).all():
                    raise ValueError("Nonfinite gas-phase energy")
                if (
                    qm.get("calculation", "constrained_optimization")
                    == "constrained_optimization"
                ):
                    row["relaxed_mm"] = relaxed_energy(out, mol, assignment, request)
                else:
                    row["relaxed_mm"] = {"status": "not_repeated_for_single_point_QM"}
                row.update(
                    status="compared",
                    mm_energy_kcal_mol=float(energies[0]),
                    component_energies=energies[1:].tolist(),
                )
            except Exception as exc:  # noqa: BLE001 -- preserve unsupported chemical domains
                row.update(status="mm_unavailable", diagnostic=str(exc))
        rows.append(row)
    groups = []
    for identity in sorted({scan_identity(r["request"]) for r in rows}):
        selected = [r for r in rows if scan_identity(r["request"]) == identity]
        valid = [r for r in selected if r["status"] == "compared"]
        group = {
            "name": identity[0],
            "calculation": identity[4],
            "method": identity[3],
            "initialization": identity[5],
            "smiles": identity[1],
            "torsion": list(identity[2]),
            "expected_points": len(selected),
            "compared_points": len(valid),
            "complete": len(valid) == len(selected),
        }
        if len({r["request"]["angle_deg"] for r in valid}) >= 2:
            qm = np.array([r["qm_energy_hartree"] for r in valid]) * 627.5094740631
            mm = np.array([r["mm_energy_kcal_mol"] for r in valid])
            qm -= qm.min()
            mm -= mm.min()
            for r, q, m in zip(valid, qm, mm, strict=True):
                r.update(qm_relative_kcal_mol=float(q), mm_relative_kcal_mol=float(m))
            group.update(
                relative_energy_rmse_kcal_mol=float(np.sqrt(np.mean((qm - mm) ** 2))),
                qm_sampled_range_kcal_mol=float(qm.max()),
                mm_sampled_range_kcal_mol=float(mm.max()),
            )
        relaxed = [
            r for r in valid if r.get("relaxed_mm", {}).get("status") == "converged"
        ]
        group["relaxed_points"] = len(relaxed)
        group["relaxed_complete"] = len(relaxed) == len(selected)
        if (
            group["relaxed_complete"]
            and len({r["request"]["angle_deg"] for r in relaxed}) >= 2
        ):
            q = np.array([r["qm_energy_hartree"] for r in relaxed]) * 627.5094740631
            m = np.array([r["relaxed_mm"]["physical_energy_kcal_mol"] for r in relaxed])
            q -= q.min()
            m -= m.min()
            group["relaxed_relative_energy_rmse_kcal_mol"] = float(
                np.sqrt(np.mean((q - m) ** 2))
            )
            group["relaxed_mm_sampled_range_kcal_mol"] = float(m.max())
            for r, value in zip(relaxed, m, strict=True):
                r["relaxed_mm"]["relative_energy_kcal_mol"] = float(value)
        groups.append(group)
    result = {
        "profile": manifest,
        "points": rows,
        "groups": groups,
        "physical_validation": False,
        "interpretation": "Gas-phase same-geometry comparisons; restrained MM relaxation only for QM-optimized scans, never for rigid scans; minima shifted independently, no refitting. Restraint energy excluded; finite restraint is checked to <0.2 degrees and residual force <1e-3. Sampled range is not a converged free-energy barrier. Incomplete or unassignable models remain open.",
    }
    (outdir / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return groups


if __name__ == "__main__":
    main()
