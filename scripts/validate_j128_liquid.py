"""Measure liquid/gas configurational enthalpy differences for N-methylsuccinimide.

Compare the integrated ideal-vapor Clausius-Clapeyron slope with two published
boiling-pressure points. The NIST compilation does not tabulate liquid density
or a directly measured vaporization enthalpy at these temperatures.
"""

import argparse
import json
import os
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from island.analysis.equilibration import EquilibrationPolicy, series
from island.epoxy.chemistry import monomer
from island.epoxy.dynamics import invoke
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_profiles import install
from island.workflows.recipe import run_recipe

PROFILE = "opls-imide-fit-v1"
SMILES = "CN1C(=O)CCC1=O"
R = 0.00198720425864  # kcal/(mol K)
PV = 101325e-30 * 6.02214076e23 / 4184  # atm angstrom^3 to kcal/mol
LOW, HIGH = 399.5, 507.2
SEEDS = (173, 719, 1279)
N = 48


def boiling_slope(low=LOW):
    return R * np.log(1.01325 / 0.027) / (1 / low - 1 / HIGH)


def gas(work, field, T, seed, lmp):
    a = assign_polymer_parameters(monomer(SMILES, seed), "opls", field_dir=field)
    work.mkdir()
    (work / "gas.data").write_text(a.data)
    params, n = re.subn(
        r"(?m)^pair_style\s+lj/cut/coul/long[^\n]*$",
        "pair_style lj/cut/coul/cut 100",
        a.parameters,
    )
    if n != 1:
        raise ValueError("Unexpected native pair convention")
    (work / "gas.params").write_text(params)
    (work / "gas.in").write_text(f"""units real
atom_style full
boundary f f f
read_data gas.data
include gas.params
pair_modify tail no
change_box all x final -100 100 y final -100 100 z final -100 100 units box
minimize 1e-8 1e-5 2000 10000
timestep 1
velocity all create {T} {seed} mom yes rot yes dist gaussian
fix int all nve
fix bath all langevin {T} {T} 40 {seed + 31} zero yes
thermo 500
run 5000
variable u equal pe
fix obs all ave/time 10 1 10 v_u file gas.dat format " %.16g"
run 10000
""")
    invoke(lmp, ["-in", "gas.in"], work, "screen.log")
    vals = np.loadtxt(work / "gas.dat")[-1000:, 1]
    if len(vals) != 1000 or not np.isfinite(vals).all():
        raise ValueError("Incomplete gas trajectory")
    return vals


def run(out, field, T, P, seed):
    work = out / f"{T:.3f}-{seed}"
    work.mkdir()
    md = {
        "temperature_k": float(T),
        "pressure_atm": float(P),
        "timestep_fs": 1.0,
        "nvt_steps": 2000,
        "npt_steps": 5000,
        "production_steps": 10000,
        "sample_every": 10,
        "segment_steps": 10000,
    }
    recipe = {
        "schema": 2,
        "components": [
            {
                "name": "N-methylsuccinimide",
                "count": N,
                "smiles": SMILES,
            }
        ],
        "density_g_cm3": 0.75,
        "seed": seed,
        "forcefield": {"name": "opls", "profile": PROFILE},
        "md": md,
    }
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    liquid = run_recipe(
        recipe, work / "liquid", packmol=os.environ["ISLAND_PACKMOL"], lammps=lmp
    )
    if liquid["status"] != "completed":
        raise ValueError(liquid["status"])
    bulk = np.loadtxt(work / "liquid/production/thermo.dat")[-1000:]
    if len(bulk) != 1000 or not np.isfinite(bulk).all():
        raise ValueError("Incomplete liquid trajectory")
    u = gas(work / "gas", field, T, seed, lmp)
    # Match temperature, retain identical degrees of freedom per molecule.
    # Full density and energy diagnostics are kept separately for both phases.
    dh = u - bulk[:, 2] / N + R * T - P * bulk[:, 5] * PV / N
    diagnostics = {}
    for k, v in [
        ("density", bulk[:, 4]),
        ("gas_U", u),
        ("liquid_U_per_molecule", bulk[:, 2] / N),
        ("Hvap", dh),
    ]:
        d = series(v, EquilibrationPolicy())
        diagnostics[k] = {
            a: b for a, b in d.items() if a not in ("autocorrelation", "rolling_mean")
        }
    return {
        "T_K": T,
        "P_atm": P,
        "seed": seed,
        "field_sha256": liquid["assignment"]["field_sha256"],
        "diagnostics": diagnostics,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    field = out / "field"
    install(PROFILE, field)
    jobs = [
        (1 / ((1 - frac) / LOW + frac / HIGH), (0.027 / 1.01325) ** (1 - frac), s)
        for frac in (0, 0.5, 1)
        for s in SEEDS
    ]
    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(lambda j: run(out, field, *j), jobs))
    h = np.array([r["diagnostics"]["Hvap"]["mean"] for r in rows]).reshape(3, 3)
    estimates = np.average(h, weights=[1, 4, 1], axis=0)
    result = {
        "reference": "NIST WebBook CAS 1121-07-9; Frinton (1986), Weast & Grasselli (1989)",
        "reference_T_K": [[398, 401], HIGH],
        "reference_P_bar": [0.027, 1.01325],
        "reference_effective_H_kJ_mol": 4.184 * boiling_slope(),
        "reference_T_range_effective_H_kJ_mol": [
            4.184 * boiling_slope(t) for t in (398, 401)
        ],
        "model_effective_H_kJ_mol": 4.184 * estimates.mean(),
        "replica_SE_kJ_mol": 4.184 * estimates.std(ddof=1) / np.sqrt(len(SEEDS)),
        "integrated_log_pressure_ratio": (1 / LOW - 1 / HIGH) * estimates.mean() / R,
        "observed_log_pressure_ratio": np.log(1.01325 / 0.027),
        "replicas": rows,
    }
    (out / "summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
