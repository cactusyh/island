"""Extend matched J128 liquid/gas replicas with the original field and ensembles."""

import argparse
import json
import os
import shutil
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

from island.epoxy.dynamics import invoke
from scripts.validate_j128_liquid import HIGH, LOW, SEEDS


def run(parent, out, temperature, seed):
    name = f"{temperature:.3f}-{seed}"
    src = parent / name
    liquid = src / "liquid/production"
    work = out / name
    work.mkdir()
    checkpoint = liquid / "final.restart"
    expected = json.loads((liquid / "checkpoint.json").read_text())["final.restart"]
    if sha256(checkpoint.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Changed restart: {name}")
    shutil.copyfile(checkpoint, work / "start.restart")
    md = (liquid / "md.in").read_text()
    # Keep the thermostat/barostat fix ID and timestep across the restart.
    prefix = md[: md.index("dump traj")]
    prefix = prefix.replace("reset_timestep 0", "").replace(
        "thermo 10\n", "thermo 500\n"
    )
    (work / "liquid.in").write_text(prefix + "run 24000\nwrite_restart end.restart\n")
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    invoke(lmp, ["-in", "liquid.in"], work, "liquid.log")
    gas = src / "gas"
    for file in ("gas.data", "gas.params"):
        shutil.copyfile(gas / file, work / file)
    text = (gas / "gas.in").read_text()
    if text.count("run 10000\n") != 1:
        raise ValueError("Unexpected J128 gas protocol")
    (work / "gas.in").write_text(text.replace("run 10000\n", "run 34000\n"))
    invoke(lmp, ["-in", "gas.in"], work, "gas.log")
    print(name, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    jobs = [(1 / ((1 - f) / LOW + f / HIGH), s) for f in (0, 0.5, 1) for s in SEEDS]
    with ThreadPoolExecutor(a.workers) as pool:
        list(pool.map(lambda j: run(a.parent, a.out, *j), jobs))


if __name__ == "__main__":
    main()
