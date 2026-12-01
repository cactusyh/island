"""Compare matched 24 ps tails, including an independent two-size control."""

import argparse
import json
from pathlib import Path

import numpy as np

from island.analysis.equilibration import EquilibrationPolicy, series
from scripts.validate_j128_liquid import HIGH, LOW, PV, SEEDS, R, boiling_slope


def samples(path, count, stride):
    rows = np.loadtxt(path)
    if (
        len(rows) < count
        or not np.isfinite(rows).all()
        or not np.all(np.diff(rows[:, 0]) == stride)
    ):
        raise ValueError(f"Incomplete time series: {path}")
    return rows[-count:]


def stats(v):
    d = series(v, EquilibrationPolicy())
    return {k: x for k, x in d.items() if k not in ("autocorrelation", "rolling_mean")}


def summarize(extended, size):
    records = []
    small = []
    for f in (0, 0.5, 1):
        t = 1 / ((1 - f) / LOW + f / HIGH)
        p = (0.027 / 1.01325) ** (1 - f)
        hv = []
        for s in SEEDS:
            d = extended / f"{t:.3f}-{s}"
            g = samples(d / "gas.dat", 3400, 10)[-2400:, 1]
            for n in (48, 96) if f == 0.5 else (48,):
                if n == 48:
                    b = samples(d / "thermo.dat", 2400, 10)
                    if (b[0, 0], b[-1, 0]) != (10010, 34000):
                        raise ValueError("Wrong liquid continuation window")
                    u = g
                else:
                    b = samples(size / str(s) / "production/thermo.dat", 1200, 20)
                    if (b[0, 0], b[-1, 0]) != (10020, 34000):
                        raise ValueError("Wrong doubled-box window")
                    u = g[1::2]
                dh = (u - b[:, 2] / n + R * t - p * b[:, 5] * PV / n) * 4.184
                ds = {
                    k: stats(v)
                    for k, v in {
                        "Hvap_kJ_mol": dh,
                        "density_g_cm3": b[:, 4],
                        "temperature_K": b[:, 1],
                        "gas_U_kcal_mol": u,
                        "liquid_U_kcal_mol": b[:, 2] / n,
                    }.items()
                }
                records.append(
                    {
                        "N": n,
                        "seed": s,
                        "temperature_K": t,
                        "pressure_atm": p,
                        "diagnostics": ds,
                    }
                )
                if n == 48:
                    hv.append(ds["Hvap_kJ_mol"]["mean"])
        small.append(hv)
    estimates = np.average(small, axis=0, weights=[1, 4, 1])
    return {
        "reference_effective_kJ_mol": 4.184 * boiling_slope(),
        "model_effective_kJ_mol": float(estimates.mean()),
        "replica_SE_kJ_mol": float(estimates.std(ddof=1) / np.sqrt(len(estimates))),
        "replica_estimates_kJ_mol": estimates.tolist(),
        "records": records,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("extended", type=Path)
    p.add_argument("size", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    a.output.write_text(
        json.dumps(summarize(a.extended, a.size), indent=2, allow_nan=False) + "\n"
    )
