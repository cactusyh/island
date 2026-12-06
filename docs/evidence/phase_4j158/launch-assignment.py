"""Run packed graph assignment cases in bounded, independent worker processes."""

import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

output = Path(sys.argv[1])
output.mkdir(exist_ok=False)
jobs = [(case, model) for case in ("PE-dp100-d0.15-s2026", "comb-dp100-d0.15-s2026")
        for model in ("gaff", "gaff2", "pcff", "opls")]
jobs.append(("comb-dp100-d0.15-s2026", "opls-polymer-v3"))


def run(job):
    case, model = job
    with (output / f"{case}-{model}.log").open("w") as log:
        return subprocess.run(
            ["timeout", "--kill-after=5s", "180s", sys.executable,
             "/tmp/island-j158-native-wrapper.py", "/tmp/island-j158-representative.py",
             "/tmp/island-j158-panel", str(output), case, model],
            stdout=log, stderr=subprocess.STDOUT, check=False,
        ).returncode


with ThreadPoolExecutor(max_workers=4) as pool:
    for job, code in zip(jobs, pool.map(run, jobs), strict=True):
        print(job, code, flush=True)
