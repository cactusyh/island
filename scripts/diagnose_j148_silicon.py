"""Fixed-snapshot sensitivity, never a refit or an equilibrium prediction."""

import argparse
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import invoke
from island.epoxy.parameters import rows

VARIANTS = {"reference": (1, 1, 1)}
for _name, _axis, _step in (
    ("charge", 0, 0.05),
    ("sigma", 1, 0.02),
    ("epsilon", 2, 0.05),
):
    for _sign in (-1, 1):
        _v = [1.0, 1.0, 1.0]
        _v[_axis] += _sign * _step
        VARIANTS[f"{_name}{_sign:+d}"] = tuple(_v)


def perturb(data, params, scales):
    """Return explicit commands, preserving molecular charge and bonded terms.

    Charge sensitivity scales ALL charges of each neutral HMDS molecule.
    LJ sensitivity changes only Si/O self terms, retaining native mixing.
    """
    if len(scales) != 3 or not all(np.isfinite(x) and x > 0 for x in scales):
        raise ValueError("Three finite positive scales required")
    qscale, sigma, epsilon = scales
    data = "\n" + re.sub(r"(?m)^(Atoms|Masses)\s*#[^\n]*$", r"\1", data)
    masses = {int(r[0]): float(r[1]) for r in rows(data, "Masses")}
    if any(
        not any(abs(m - ref) < 0.02 for ref in (1.008, 12.011, 15.999, 28.085))
        for m in masses.values()
    ):
        raise ValueError("HMDS C/H/O/Si input required")
    selected = {t for t, m in masses.items() if 15.9 < m < 16.1 or 28 < m < 28.2}
    if len(selected) != 2:
        raise ValueError("Exactly one O and one Si class required")
    charges, by_molecule, counts = {}, {}, {}
    for r in rows(data, "Atoms"):
        _atom, mol, typ = map(int, r[:3])
        q = float(r[3])
        if not np.isfinite(q):
            raise ValueError("Nonfinite charge")
        if typ in charges and charges[typ] != q:
            raise ValueError("Type-dependent charge required for restart perturbation")
        charges[typ] = q
        by_molecule[mol] = by_molecule.get(mol, 0) + q
        counts.setdefault(mol, {}).setdefault(typ, 0)
        counts[mol][typ] += 1
    expected = {
        t: (18 if m < 2 else 6 if m < 13 else 1 if m < 17 else 2)
        for t, m in masses.items()
    }
    if not counts or any(c != expected for c in counts.values()):
        raise ValueError("Only pure HMDS snapshots are supported")
    if any(abs(q) > 1e-6 for q in by_molecule.values()):
        raise ValueError("Each molecule must be neutral before charge scaling")
    commands = [
        f"set type {t} charge {q * qscale:.16g}" for t, q in sorted(charges.items())
    ]
    seen = set()
    for line in params.splitlines():
        r = line.split("#", 1)[0].split()
        if r and r[0] == "pair_coeff":
            if len(r) != 5 or r[1] != r[2]:
                raise ValueError("Explicit diagonal LJ coefficients required")
            t = int(r[1])
            if t in selected:
                commands.append(
                    f"pair_coeff {t} {t} {float(r[3]) * epsilon:.16g} {float(r[4]) * sigma:.16g}"
                )
                seen.add(t)
    if seen != selected:
        raise ValueError("Missing O/Si self coefficients")
    return "\n".join(commands), len(counts)


def diagnose(source, out):
    out.mkdir(parents=True, exist_ok=False)
    data = (source / "system.data").read_text()
    params = (source / "system.params").read_text()
    restart = source / "final.restart"
    result = {
        "source": str(source),
        "sha256": {
            n: sha256((source / n).read_bytes()).hexdigest()
            for n in ("system.data", "system.params", "final.restart")
        },
        "variants": {},
    }
    # Export the restart once and verify its charge/type identity against data.
    (out / "export.in").write_text(
        f' units real\natom_style full\nread_restart "{restart.resolve()}"\nkspace_style pppm 1e-7\nwrite_data snapshot.data nocoeff\n'
    )
    invoke(
        os.environ["ISLAND_ASSIGNMENT_LAMMPS"], ["-in", "export.in"], out, "export.log"
    )
    actual = (out / "snapshot.data").read_text()
    reference_commands, molecules = perturb(data, params, (1, 1, 1))
    actual_commands, actual_n = perturb(actual, params, (1, 1, 1))
    if actual_commands != reference_commands or actual_n != molecules:
        raise ValueError("Restart charges/types disagree with declared data")
    for name, scales in VARIANTS.items():
        commands, _ = perturb(actual, params, scales)
        script = f'''units real
atom_style full
read_restart "{restart.resolve()}"
include "{(source / "system.params").resolve()}"
{commands}
kspace_style ewald 1e-10
pair_modify table 0
thermo_modify norm no
run 0
print "$(pe:%.16g) $(ebond:%.16g) $(eangle:%.16g) $(edihed:%.16g) $(eimp:%.16g) $(evdwl:%.16g) $(ecoul:%.16g) $(elong:%.16g) $(press:%.16g) $(density:%.16g)" file {name}.txt
'''
        (out / f"{name}.in").write_text(script)
        invoke(
            os.environ["ISLAND_ASSIGNMENT_LAMMPS"],
            ["-in", f"{name}.in"],
            out,
            f"{name}.log",
        )
        values = np.loadtxt(out / f"{name}.txt")
        if values.shape != (10,) or not np.isfinite(values).all():
            raise ValueError("Invalid native sensitivity output")
        result["variants"][name] = dict(
            zip(
                (
                    "pe",
                    "bond",
                    "angle",
                    "torsion",
                    "improper",
                    "vdw",
                    "coulomb",
                    "long_range",
                    "pressure_atm",
                    "density",
                ),
                values.tolist(),
                strict=True,
            )
        )
    result["molecules"] = molecules
    base = result["variants"]["reference"]
    for name, row in result["variants"].items():
        if any(
            abs(row[k] - base[k]) > 1e-6
            for k in ("bond", "angle", "torsion", "improper", "density")
        ):
            raise ValueError("Fixed snapshot changed bonded energy or density")
        row["delta_pe_per_molecule_kcal_mol"] = (row["pe"] - base["pe"]) / molecules
        if name.startswith("charge"):
            expected = (base["coulomb"] + base["long_range"]) * VARIANTS[name][0] ** 2
            if abs(row["coulomb"] + row["long_range"] - expected) > 1e-4:
                raise ValueError("Electrostatic scaling convention mismatch")
    result["interpretation"] = (
        "Fixed-coordinate partial response only: no density, Hvap or re-equilibrated ensemble prediction; no parameters promoted."
    )
    (out / "result.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--workers", type=int, default=2)
    a = p.parse_args()
    if a.workers < 1:
        p.error("workers must be positive")
    inputs = sorted(a.campaign.glob("*-*/hmds-298-*/liquid/production"))
    if len(inputs) != 12:
        raise ValueError("Complete 12-replica HMDS campaign required")
    a.out.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(a.workers) as pool:
        jobs = [
            pool.submit(
                diagnose, s, a.out / (s.parents[2].name + "-" + s.parents[1].name)
            )
            for s in inputs
        ]
        results = [j.result() for j in jobs]
    (a.out / "summary.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
