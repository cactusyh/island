"""Prove axis-independent rigid-box infeasibility where a witness is found."""

import json
import sys
from pathlib import Path

import numpy as np


def inspect(xyz_path, diagonal):
    with xyz_path.open() as stream:
        expected = int(next(stream))
        next(stream)
        xyz = np.array([[float(v) for v in row.split()[1:4]] for row in stream])
    assert xyz.shape == (expected, 3)
    # Every tested pair is a lower bound on molecular diameter. An example
    # farther apart than the box diagonal cannot fit under any rigid rotation.
    starts = np.r_[xyz.argmin(axis=0), xyz.argmax(axis=0)]
    best = (0.0, 0, 0)
    for i in starts:
        values = ((xyz - xyz[i]) ** 2).sum(axis=1)
        j = int(np.argmax(values))
        best = max(best, (float(values[j] ** 0.5), int(i), j))
    if best[0] > diagonal + 1e-5:
        return {"chain": xyz_path.name, "chain_site_pair": [best[1] + 1, best[2] + 1],
                "distance_A": best[0]}
    return None


root = Path(sys.argv[1])
rows = json.loads((root / "results.json").read_text())
observations = []
for case in rows:
    work = root / case["id"]
    stages = [p for p in work.iterdir() if p.name == "packing" or p.name.startswith("failed-packing-")]
    stage, = stages
    for attempt in case["attempts"]:
        trial = stage / attempt["directory"]
        lines = (trial / "pack.in").read_text().splitlines()
        lengths = [float(v) for v in next(line for line in lines if line.startswith("pbc ")).split()[1:]]
        diagonal = float(np.linalg.norm(lengths))
        bad = [r for xyz in sorted(trial.glob("monomer*.xyz")) if (r := inspect(xyz, diagonal))]
        if bad:
            assert attempt["status"] == "failed"
        observations.append({
            "case": case["id"], "attempt": attempt["directory"], "status": attempt["status"],
            "box_diagonal_A": diagonal, "impossible_fit_witnesses": bad,
        })
print(json.dumps(observations, indent=2))
