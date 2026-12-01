"""Continue the nine J142 NPT replicas from checksummed production restarts."""

import argparse
import json
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

from island.epoxy.dynamics import invoke
from scripts.measure_j142_silicon import CONDITIONS
from scripts.summarize_j135_liquid import samples, stats
from scripts.validate_j128_liquid import PV, SEEDS, R

STEPS = 60000
STRIDE = 50


def extend(parent, out, name, temp, seed):
    key = f"{name}-{temp}-{seed}"
    source = parent / key
    production = source / "liquid/production"
    restart = production / "final.restart"
    fingerprint = sha256(restart.read_bytes()).hexdigest()
    if (
        fingerprint
        != json.loads((production / "checkpoint.json").read_text())["final.restart"]
    ):
        raise ValueError(f"Restart changed for {key}")
    dest = out / key
    dest.mkdir()
    shutil.copyfile(restart, dest / "start.restart")
    prefix, separator, _ = (production / "md.in").read_text().partition("dump traj")
    if not separator or prefix.count("reset_timestep 0") != 1:
        raise ValueError("Unexpected production protocol")
    (dest / "liquid.in").write_text(
        prefix.replace("reset_timestep 0", "")
        + f"run {STEPS}\nwrite_restart end.restart\n"
    )
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    invoke(lmp, ["-in", "liquid.in"], dest, "liquid.log")
    gas = source / "gas"
    if gas.exists():
        for filename in ("gas.data", "gas.params"):
            shutil.copyfile(gas / filename, dest / filename)
        script = (gas / "gas.in").read_text()
        if script.count("run 20000\n") != 1:
            raise ValueError("Unexpected isolated-molecule production protocol")
        (dest / "gas.in").write_text(
            script.replace("run 20000\n", f"run {20000 + STEPS}\n")
        )
        invoke(lmp, ["-in", "gas.in"], dest, "gas.log")
    summarize(source, dest, fingerprint)


def summarize(source, dest, fingerprint):
    count = STEPS // STRIDE
    b = samples(dest / "thermo.dat", count, STRIDE)
    if (b[0, 0], b[-1, 0]) != (20000 + STRIDE, 20000 + STEPS):
        raise ValueError("Unexpected continuation window")
    initial = json.loads((source / "result.json").read_text())
    result = {
        k: initial[k]
        for k in ("case", "molecules", "seed", "temperature_K", "field_sha256")
    }
    result.update(
        parent_restart_sha256=fingerprint,
        density=stats(b[:, 4]),
        temperature=stats(b[:, 1]),
    )
    if initial["case"] == "hmds":
        temp = initial["temperature_K"]
        g = samples(dest / "gas.dat", count, STRIDE)
        parent_gas_end = np.loadtxt(source / "gas/gas.dat")[-1, 0]
        if not np.array_equal(g[:, 0] - parent_gas_end, b[:, 0] - 20000):
            raise ValueError("Unmatched gas/liquid sampling windows")
        n = initial["molecules"]
        result["hvap_kJ_mol"] = stats(
            (g[:, 1] - b[:, 2] / n + R * temp - b[:, 5] * PV / n) * 4.184
        )
    (dest / "result.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


def bulk_summary(directory):
    """Use independent replica means for uncertainty and predeclared experimental targets."""
    # Phys. Chem. Au 2021, doi:10.1021/acsphyschemau.1c00014, SI tables S22 and S38.
    references = {"density": (0.7584, 0.05), "hvap_kJ_mol": (37.4, 0.10)}
    groups = []
    for name, temp in CONDITIONS:
        records = [
            json.loads(
                (directory / f"{name}-{temp}-{seed}" / "result.json").read_text()
            )
            for seed in SEEDS
        ]
        group = {"case": name, "temperature_K": temp, "seeds": list(SEEDS)}
        for metric in ("density", "hvap_kJ_mol") if name == "hmds" else ("density",):
            replicas = [r[metric] for r in records]
            means = np.array([d["mean"] for d in replicas])
            estimate = float(means.mean())
            group[metric] = {
                "replica_means": means.tolist(),
                "mean": estimate,
                "replica_standard_error": float(
                    means.std(ddof=1) / np.sqrt(len(means))
                ),
                "replicas_passing_sampling": sum(d["status"] == "ok" for d in replicas),
                "max_relative_linear_drift": max(d["relative_drift"] for d in replicas),
            }
            if name == "hmds":
                ref, tol = references[metric]
                error = (estimate - ref) / ref
                group[metric].update(
                    reference=ref,
                    relative_error=error,
                    relative_error_target=tol,
                    meets_error_target=abs(error) <= tol,
                    validated=abs(error) <= tol
                    and all(d["status"] == "ok" for d in replicas),
                )
        groups.append(group)
    return groups


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(a.workers) as pool:
        jobs = [
            pool.submit(extend, a.parent, a.out, name, temp, s)
            for name, temp in CONDITIONS
            for s in SEEDS
        ]
        for j in jobs:
            j.result()
    (a.out / "summary.json").write_text(
        json.dumps(bulk_summary(a.out), indent=2, allow_nan=False) + "\n"
    )
