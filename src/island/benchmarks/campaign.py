"""Frozen-source, bounded-process assignment benchmark campaigns."""

import argparse
import csv
import fcntl
import gzip
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from island.benchmarks.panels import digest, load_panels
from island.forcefields._assignment_cache import file_hash
from island.workflows.recipe import write_json

UPSTREAM_SHA256 = {
    "radonpy/data/PI1070.csv": "4ee41d526db3d03eb5b83010672b4e63a4d51a114871a2187ca7fd57d30556a4",
    "polyjarvis/docs/ff_coverage_sweep/arm0.jsonl": "f5d0415345b936684eb9c40d1fd9135970e74724d982ca569e8f94b2e2885195",
    "polyjarvis/docs/ff_coverage_sweep/arm1.jsonl": "e8152109b2672d8a20dd458c4f0770014276eea981c0f6f8c2a3570db2262318",
}


def runtime_versions():
    import numpy
    import psutil
    import rdkit
    import scipy

    return {
        "numpy": numpy.__version__,
        "rdkit": rdkit.__version__,
        "scipy": scipy.__version__,
        "psutil": psutil.__version__,
    }


def tree_hash(path):
    return {
        str(p.relative_to(path)): file_hash(p)
        for p in sorted(Path(path).rglob("*"))
        if p.is_file() and "__pycache__" not in p.parts and p.suffix != ".pyc"
    }


def verify_upstream(cases, upstream):
    """Check recovered inputs against original pinned author data, not counts alone."""
    root = Path(upstream)
    for relative, expected in UPSTREAM_SHA256.items():
        if file_hash(root / relative) != expected:
            raise ValueError("Pinned upstream file changed: " + relative)
    radon = root / "radonpy/data/PI1070.csv"
    with radon.open() as handle:
        rows = list(csv.DictReader(handle))
    original = {r["monomer_ID"]: r["smiles"] for r in rows}
    observed = {
        r["id"]: r["spec"]["psmiles"] for r in cases if r["panel"] == "radon1077_dp3"
    }
    if len(rows) != 1077 or observed != original:
        raise ValueError("Original RadonPy input mapping differs")
    positives = {}
    files = [root / p for p in UPSTREAM_SHA256 if p.endswith(".jsonl")]
    from island.forcefields.emc import FIELDS

    for p in files:
        for line in p.read_text().splitlines():
            r = json.loads(line)
            if r["built"] and r["field"] in FIELDS:
                key = r["monomer_id"], r["field"]
                if positives.setdefault(key, r["smiles"]) != r["smiles"]:
                    raise ValueError("Published positive input conflict")
    recovered = {
        (r["id"].split("@", 1)[0], r["published_field"]): r["spec"]["psmiles"]
        for r in cases
        if r["panel"] == "polyjarvis_published"
    }
    if len(positives) != 611 or positives != recovered:
        raise ValueError("Original PolyJarvis positive mapping differs")
    return {
        "original_inputs_match": True,
        "radonpy_cases": 1077,
        "polyjarvis_positive_combinations": 611,
        "files_sha256": {
            str(p.relative_to(root)): file_hash(p) for p in [radon, *files]
        },
        "radonpy_data_revision": "c9d52bcafc05c1083acb593895e9573868538961",
        "polyjarvis_revision": "c9fbfcccf617e59a89bda75bc4b166c6426ed4e8",
    }


def build_jobs(cases, models):
    jobs = []
    for index, entry in enumerate(cases):
        panel = entry["panel"]
        if panel == "polyjarvis_published":
            choices = [("published_" + entry["published_field"], "published_repeat")]
        elif panel == "radon1077_dp3":
            choices = [(f, "radonpy_same_graph") for f in ("gaff", "gaff2")]
        else:
            choices = [
                (
                    f,
                    "radonpy_same_graph"
                    if f in ("gaff", "gaff2")
                    else "emc_source_pair"
                    if panel in ("fixed982_dp4", "challenge34")
                    else "graph",
                )
                for f in ("gaff", "gaff2", "pcff", "opls")
            ]
            if panel == "silicon23":
                choices.append(("opls_silicon", "graph"))
            if panel == "phosphorus23":
                choices.append(("opls_phosphate", "graph"))
            if panel == "pfpe_reference9" or (
                panel == "prospective_architectures"
                and entry["id"].startswith(("pfpe", "zdol"))
            ):
                choices.append(("pfpe", "graph"))
        for model_key, contract in choices:
            if model_key not in models:
                raise ValueError("Missing frozen model " + model_key)
            body = {
                "case_index": index,
                "case_sha256": entry["case_sha256"],
                "model_key": model_key,
                "contract": contract,
            }
            jobs.append({**body, "id": digest(body)})
    if len({j["id"] for j in jobs}) != len(jobs):
        raise ValueError("Duplicate benchmark job")
    return jobs


def prepare(
    directory,
    *,
    evidence,
    upstream,
    polyjarvis_checkout,
    panels=None,
    limit=None,
    timeout=180,
    backend_timeout=30,
):
    import radonpy

    from island.forcefields.emc import FIELDS, _field_sources, _installation
    from island.forcefields.emc_profiles import install
    from island.forcefields.models import PFPE_MODEL, describe_model
    from island.forcefields.pfpe import sources as pfpe_sources
    from island.forcefields.polyjarvis_fields import install_polyjarvis_opls

    if timeout <= 0 or backend_timeout <= 0:
        raise ValueError("Positive timeouts required")
    out = Path(directory).resolve()
    out.mkdir(parents=True, exist_ok=False)
    cases = load_panels(evidence)
    verification = verify_upstream(cases, upstream)
    if panels:
        if set(panels) - {r["panel"] for r in cases}:
            raise ValueError("Unknown requested panel")
        cases = [r for r in cases if r["panel"] in panels]
    if limit is not None:
        if type(limit) is not int or limit < 1:
            raise ValueError("Positive limit required")
        cases = cases[:limit]
    # Copy executable and field sources so a live installation cannot change a run.
    root, _ = _installation(None)
    shutil.copytree(root, out / "emc", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(out / "emc", out / "emc-published")
    published = install_polyjarvis_opls(
        out / "published-field", checkout=Path(polyjarvis_checkout)
    )
    for p in (published / "opls/2024").iterdir():
        shutil.copyfile(p, out / "emc-published/field/opls/2024" / p.name)
    builder = Path(polyjarvis_checkout) / "mcp-servers/mcp-emc-server/smiles_to_emc.py"
    expected = json.loads((Path(evidence) / "phase_4j131/polyjarvis.json").read_text())[
        "builder_sha256"
    ]
    if file_hash(builder) != expected:
        raise ValueError("PolyJarvis builder differs from pinned audited revision")
    (out / "upstream").mkdir()
    shutil.copyfile(builder, out / "upstream/smiles_to_emc.py")
    source = Path(__file__).resolve().parents[1]
    shutil.copytree(
        source,
        out / "source/island",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    shutil.copytree(
        Path(radonpy.__file__).parent,
        out / "dependencies/radonpy",
        ignore=shutil.ignore_patterns("__pycache__", "*.pyc"),
    )
    models = {}
    for key, family, profile in [
        ("gaff", "gaff", None),
        ("gaff2", "gaff2", None),
        ("stock_pcff", "pcff", None),
        ("stock_opls", "opls", None),
        ("pcff", "pcff", "pcff-phosphate-typing-v1"),
        ("opls", "opls", "opls-tertiary-carbamate-research-v1"),
        ("opls_silicon", "opls", "opls-silyl-ether-research-v1"),
        ("opls_phosphate", "opls", "opls-phosphate-ions-v1"),
    ]:
        field = None
        if profile:
            field = out / "models" / key
            install(profile, field, emc_root=out / "emc")
        if family in ("gaff", "gaff2"):
            db = out / "dependencies/radonpy/ff/ff_dat" / (family + ".json")
            hashes = {db.name: file_hash(db)}
        else:
            hashes = _field_sources(FIELDS[family], out / "emc", field)[3]
        models[key] = {
            "family": family,
            "field_dir": str(field or out / "emc/field"),
            "model": describe_model(
                family,
                profile=profile,
                charge="gasteiger" if family in ("gaff", "gaff2") else None,
            ),
            "source_sha256": hashes,
        }
    models["pfpe"] = {
        "family": "opls",
        "backend": "pfpe",
        "model": describe_model("opls", model=PFPE_MODEL),
        "source_sha256": pfpe_sources(),
    }
    for f in sorted({c["published_field"] for c in cases if "published_field" in c}):
        models["published_" + f] = {
            "family": f,
            "source_sha256": _field_sources(FIELDS[f], out / "emc-published", None)[3],
        }
    manifest = {
        "schema": 1,
        "cases": cases,
        "models": models,
        "jobs": build_jobs(cases, models),
        "timeout_seconds": timeout,
        "backend_timeout_seconds": backend_timeout,
        "seed": 2026,
        "published_emc_root": str(out / "emc-published"),
        "polyjarvis_builder": str(out / "upstream/smiles_to_emc.py"),
        "input_verification": verification,
        "environment": {
            "python": sys.version,
            "python_sha256": file_hash(sys.executable),
            "radonpy": radonpy.__version__,
            **runtime_versions(),
        },
        "source_files": {
            name: tree_hash(out / name)
            for name in (
                "source",
                "dependencies",
                "emc",
                "emc-published",
                "models",
                "upstream",
            )
        },
        "assessment": {
            "md": "unmeasured",
            "physical_validation": "unmeasured",
            "radonpy_contract": "same explicit graph; coordinate-free assignment",
            "emc_reference_contract": "stock library on same graph through ISLAND adapter",
            "published_contract": "live unmodified PolyJarvis builder and ISLAND repeat compatibility; DP4, two chains, density 0.9",
            "prospective_role": "new graph panel; chemical motifs may overlap force-field training",
        },
    }
    manifest["binding_sha256"] = digest(manifest)
    write_json(out / "manifest.json", manifest)
    return manifest


def verify(directory):
    root = Path(directory).resolve()
    m = json.loads((root / "manifest.json").read_text())
    if (
        digest({k: v for k, v in m.items() if k != "binding_sha256"})
        != m["binding_sha256"]
    ):
        raise ValueError("Campaign manifest changed")
    if file_hash(sys.executable) != m["environment"]["python_sha256"]:
        raise ValueError("Campaign Python changed")
    if any(m["environment"].get(k) != v for k, v in runtime_versions().items()):
        raise ValueError("Campaign runtime dependency versions changed")
    for name, expected in m["source_files"].items():
        if tree_hash(root / name) != expected:
            raise ValueError("Frozen source changed: " + name)
    return m


def load_result(path, job, binding):
    envelope = json.loads(path.read_text())
    row = envelope["result"]
    if (
        envelope.get("sha256") != digest(row)
        or row.get("job_id") != job["id"]
        or row.get("binding_sha256") != binding
    ):
        raise ValueError("Result checksum or campaign binding changed")
    return row


def run_job(root, manifest, job):
    work = root / "jobs" / job["id"]
    work.mkdir(parents=True, exist_ok=True)
    response = work / "result.json"
    if response.exists():
        return load_result(response, job, manifest["binding_sha256"])
    # An interrupted worker may leave a partial comparison arm. Keep that attempt
    # separately, so a later timeout cannot reuse its success as a current result.
    if any(work.iterdir()):
        attempts = root / "interrupted" / job["id"]
        attempts.mkdir(parents=True, exist_ok=True)
        work.rename(attempts / str(time.time_ns()))
        work.mkdir()
    env = {
        **os.environ,
        "PYTHONPATH": os.pathsep.join(
            [str(root / "source"), str(root / "dependencies")]
        ),
        "EMC_ROOT": str(root / "emc"),
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    }
    started = time.monotonic()
    with (work / "worker.log").open("w") as stream:
        process = subprocess.Popen(
            [sys.executable, "-m", "island.benchmarks", "worker", str(root), job["id"]],
            cwd=root,
            stdout=stream,
            stderr=subprocess.STDOUT,
            env=env,
            start_new_session=True,
        )
        try:
            code = process.wait(timeout=manifest["timeout_seconds"])
        except subprocess.TimeoutExpired:
            import psutil

            for child in psutil.Process(process.pid).children(recursive=True):
                try:
                    child.kill()
                except psutil.NoSuchProcess:
                    pass
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            code = "timeout"
    if response.exists() and code == 0:
        result = load_result(response, job, manifest["binding_sha256"])
        result["controller_seconds"] = time.monotonic() - started
        write_json(response, {"result": result, "sha256": digest(result)})
        return result
    entry = manifest["cases"][job["case_index"]]
    row = {
        "job_id": job["id"],
        "binding_sha256": manifest["binding_sha256"],
        "case_sha256": entry["case_sha256"],
        "input_sha256": entry["input_sha256"],
        "panel": entry["panel"],
        "id": entry["id"],
        "role": entry["role"],
        "chemical_graph_sha256": entry.get("chemical_graph_sha256"),
        "model_key": job["model_key"],
        "family": manifest["models"][job["model_key"]]["family"],
        "contract": job["contract"],
        "seconds": time.monotonic() - started,
        "md": "unmeasured",
        "physical_validation": "unmeasured",
        "arms": {
            "island": {
                "assigned": False,
                "failure": {
                    "categories": ["timeout" if code == "timeout" else "worker_error"],
                    "diagnostic": (work / "worker.log").read_text()[-6000:],
                    "exit_code": code,
                },
            }
        },
        "comparison": {"kind": job["contract"], "parameter_match": None},
    }
    partial = work / "partial-arms.json"
    if partial.exists():
        row["arms"].update(json.loads(partial.read_text()))
    row["job_failure"] = {"exit_code": code}
    write_json(response, {"result": row, "sha256": digest(row)})
    return row


def run(directory, workers=8):
    if type(workers) is not int or workers < 1:
        raise ValueError("Positive workers required")
    root = Path(directory).resolve()
    with (root / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = verify(root)
        rows = []
        start = time.monotonic()
        with ThreadPoolExecutor(workers) as pool:
            futures = [
                pool.submit(run_job, root, manifest, j) for j in manifest["jobs"]
            ]
            for future in as_completed(futures):
                rows.append(future.result())
                if len(rows) % 100 == 0:
                    write_json(
                        root / "progress.json",
                        {
                            "completed": len(rows),
                            "expected": len(manifest["jobs"]),
                            "seconds": time.monotonic() - start,
                        },
                    )
                    print(len(rows), len(manifest["jobs"]), flush=True)
        verify(root)
        rows.sort(key=lambda r: r["job_id"])
        with gzip.open(root / "results.jsonl.gz", "wt") as handle:
            for row in rows:
                handle.write(json.dumps(row, allow_nan=False) + "\n")
        from island.benchmarks.report import summarize

        summary = summarize(manifest, rows)
        write_json(root / "summary.json", summary)
        return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("directory", type=Path)
    prep.add_argument("--evidence", type=Path, default=Path("docs/evidence"))
    prep.add_argument("--upstream", type=Path, required=True)
    prep.add_argument("--polyjarvis-checkout", type=Path, required=True)
    prep.add_argument("--panels", nargs="+")
    prep.add_argument("--limit", type=int)
    prep.add_argument("--timeout", type=float, default=180)
    prep.add_argument("--backend-timeout", type=float, default=30)
    for command in ("run", "report", "worker"):
        q = sub.add_parser(command)
        q.add_argument("directory", type=Path)
        if command == "run":
            q.add_argument("--workers", type=int, default=8)
        if command == "worker":
            q.add_argument("job_id")
    args = p.parse_args()
    values = vars(args)
    command = values.pop("command")
    directory = values.pop("directory")
    if command == "prepare":
        m = prepare(directory, **values)
        print(
            json.dumps(
                {
                    "cases": len(m["cases"]),
                    "jobs": len(m["jobs"]),
                    "binding": m["binding_sha256"],
                }
            )
        )
    elif command == "run":
        print(json.dumps(run(directory, **values)["groups"], indent=2))
    elif command == "worker":
        from island.benchmarks.worker import execute

        m = json.loads((directory / "manifest.json").read_text())
        if (
            digest({k: v for k, v in m.items() if k != "binding_sha256"})
            != m["binding_sha256"]
        ):
            raise ValueError("Worker campaign manifest changed")
        job = next(j for j in m["jobs"] if j["id"] == args.job_id)
        execute(m, job, directory / "jobs" / job["id"])
    else:
        from island.benchmarks.report import summarize

        m = verify(directory)
        rows = [
            load_result(
                directory / "jobs" / j["id"] / "result.json", j, m["binding_sha256"]
            )
            for j in m["jobs"]
        ]
        result = summarize(m, rows)
        write_json(directory / "summary.json", result)
        print(json.dumps(result["groups"], indent=2))


if __name__ == "__main__":
    main()
