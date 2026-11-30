"""Conservative density screening from independent, checkpointed NPT recipes.

A completed simulation is never promoted to broad force-field validation.
"""

import json
import math
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from island.analysis.equilibration import EquilibrationPolicy, series


def digest(path):
    from hashlib import file_digest

    with Path(path).open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def reference_check(reference, temperature, pressure):
    """References must carry explicit units, original source and state conditions."""
    required = {
        "property",
        "value",
        "unit",
        "temperature_K",
        "pressure_kind",
        "source_url",
        "source_sha256",
        "locator",
        "uncertainty",
    }
    if not required <= reference.keys():
        raise ValueError("Incomplete reference provenance or thermodynamic state")
    if reference["property"] != "density" or reference["unit"] != "g/cm^3":
        raise ValueError("This analyzer requires density in g/cm^3")
    for key in ("value", "temperature_K"):
        if (
            type(reference[key]) not in (int, float)
            or not math.isfinite(reference[key])
            or reference[key] <= 0
        ):
            raise ValueError("Invalid reference " + key)
    if not math.isclose(
        reference["temperature_K"], temperature, abs_tol=0.01, rel_tol=0
    ):
        raise ValueError("Reference temperature does not match the simulation")
    if reference["uncertainty"] is not None and (
        type(reference["uncertainty"]) not in (int, float)
        or not math.isfinite(reference["uncertainty"])
        or reference["uncertainty"] <= 0
    ):
        raise ValueError("Invalid reference uncertainty")
    if (
        not reference["source_url"].startswith("https://")
        or not reference["locator"]
        or len(reference["source_sha256"]) != 64
        or any(c not in "0123456789abcdef" for c in reference["source_sha256"])
    ):
        raise ValueError("Invalid original source binding")
    kind = reference["pressure_kind"]
    if kind not in ("specified", "saturation", "unspecified"):
        raise ValueError("Invalid reference pressure kind")
    if kind == "specified" and (
        type(reference.get("pressure_atm")) not in (int, float)
        or not math.isfinite(reference["pressure_atm"])
        or reference["pressure_atm"] <= 0
    ):
        raise ValueError("A specified reference pressure must be finite and positive")
    matched = (
        kind == "specified"
        and type(reference.get("pressure_atm")) in (int, float)
        and math.isclose(reference["pressure_atm"], pressure, abs_tol=1e-6, rel_tol=0)
    )
    return {
        "temperature_matched": True,
        "pressure_matched": matched,
        "uncertainty_available": reference["uncertainty"] is not None,
        "scope": "matched_state_comparison"
        if matched and reference["uncertainty"] is not None
        else "approximate_density_screening_only",
    }


def _verify_stage(directory):
    manifest = load(directory / "checkpoint.json")
    required = {
        "system.data",
        "system.params",
        "md.in",
        "result.json",
        "thermo.dat",
        "trajectory.lammpstrj",
    }
    if not required <= manifest.keys():
        raise ValueError("Incomplete production checkpoint manifest")
    for name, expected in manifest.items():
        path = (directory / name).resolve()
        if (
            not path.is_relative_to(directory.resolve())
            or not path.is_file()
            or digest(path) != expected
        ):
            raise ValueError("Changed or missing checkpoint artifact: " + name)
    return digest(directory / "checkpoint.json")


def _signature(recipe):
    """Only molecule count and random seed may vary within a density campaign."""
    value = json.loads(json.dumps(recipe))
    if (
        value.get("schema") != 2
        or len(value.get("components", [])) != 1
        or value.get("reaction")
    ):
        raise ValueError("Density campaigns require one finite component and schema 2")
    component = value["components"][0]
    size = component.pop("count")
    seed = value.pop("seed")
    if type(size) is not int or size < 1 or type(seed) is not int or seed < 1:
        raise ValueError("Invalid campaign size or seed")
    md = value.get("md", {})
    if (
        md.get("production_ensemble", "npt") != "npt"
        or md.get("production_steps", 0) < 1
    ):
        raise ValueError("Density screening requires an NPT production stage")
    if not value.get("equilibration") or value["equilibration"].get(
        "production_on_exhaustion", False
    ):
        raise ValueError("Density screening requires an explicit equilibration gate")
    return size, seed, json.dumps(value, sort_keys=True)


def _equilibration_snapshot(directory):
    path = directory / "equilibration.json"
    if not path.exists():
        return {}
    current = load(path)
    return {
        "equilibration_segments": current["segments"],
        "equilibration_failures": current["assessment"].get("failures", []),
        "exploratory_last_equilibration": {
            key: {
                k: v
                for k, v in metric.items()
                if k
                in (
                    "mean",
                    "standard_error",
                    "effective_sample_size",
                    "relative_drift",
                    "status",
                )
            }
            for key, metric in current["assessment"].get("metrics", {}).items()
        },
        "equilibration_snapshot_sha256": digest(path),
    }


def analyze_case(directory, recipe, policy=None):
    directory = Path(directory)
    policy = policy or EquilibrationPolicy()
    size, seed, _ = _signature(recipe)
    row = {
        "name": directory.name,
        "size": size,
        "seed": seed,
        "status": "missing",
        "physical_validation": False,
    }
    if not directory.exists():
        return row
    if not (directory / "result.json").exists():
        row["status"] = (
            load(directory / "status.json").get("status", "incomplete")
            if (directory / "status.json").exists()
            else "incomplete"
        )
        row.update(_equilibration_snapshot(directory))
        return row
    result = load(directory / "result.json")
    row["status"] = result["status"]
    row["artifacts_sha256"] = {
        name: digest(directory / name)
        for name in ("recipe.json", "runtime.json", "result.json")
    }
    if result["recipe_sha256"] != row["artifacts_sha256"]["recipe.json"]:
        raise ValueError("Result recipe digest mismatch")
    # Normalize explicit input and saved realization through the same checked API.
    from island.workflows.recipe_config import PolymerRecipe

    if (
        PolymerRecipe.from_dict(recipe).payload()
        != PolymerRecipe.from_dict(load(directory / "recipe.json")).payload()
    ):
        raise ValueError("Case recipe differs from the declared campaign")
    row["runtime"] = load(directory / "runtime.json")
    row["field_sha256"] = result["assignment"]["field_sha256"]
    row["equilibrated"] = result.get("equilibrated")
    row.update(_equilibration_snapshot(directory))
    if row["status"] != "completed" or row["equilibrated"] != "diagnostics_passed":
        row["status"] = (
            "budget_exhausted"
            if row["status"] == "budget_exhausted"
            else "equilibration_not_established"
        )
        return row
    equilibrium = load(directory / "equilibration.json")
    if not equilibrium["converged"] or equilibrium != result.get("equilibration"):
        raise ValueError("Inconsistent equilibration evidence")
    production = directory / "production"
    row["production_checkpoint_sha256"] = _verify_stage(production)
    from island.workflows.recipe_config import RecipeMD
    from island.workflows.recipe_equilibration import (
        RecipeEquilibration,
        assess,
        observations,
    )

    md = RecipeMD(**recipe["md"])
    samples = observations(production, md, md.production_steps)
    cfg = RecipeEquilibration(**recipe["equilibration"])
    assessment = assess(samples, cfg, md.temperature_k, md.pressure_atm)
    metrics = {
        key: series([r[key] for r in samples], policy)
        for key in ("density", "temperature", "potential", "mean_rg2")
    }
    row["metrics"] = metrics
    row["production_assessment"] = assessment
    row["status"] = (
        "sampled"
        if assessment["passed"] and all(m["status"] == "ok" for m in metrics.values())
        else "insufficient_sampling"
    )
    return row


def aggregate(rows, reference, *, size_relative_tolerance=0.02):
    """Conservative 95% intervals use t(2)=4.303 for >=3 independent replicas.

    Size differences use the sum of standard errors: seeds shared across sizes
    do not justify assuming zero cross-size covariance. Lack of a significant
    difference is not evidence of finite-size equivalence.
    """
    if (
        not math.isfinite(size_relative_tolerance)
        or not 0 < size_relative_tolerance < 1
    ):
        raise ValueError("Invalid prespecified finite-size tolerance")
    groups = {}
    for row in rows:
        groups.setdefault(row["size"], []).append(row)
    output = []
    for size, replicas in sorted(groups.items()):
        group = {
            "size": size,
            "replicas": len(replicas),
            "status": "insufficient_replicas",
        }
        if len({r["seed"] for r in replicas}) != len(replicas):
            raise ValueError("Repeated seeds are not independent replicas")
        if len(replicas) >= 3 and all(r["status"] == "sampled" for r in replicas):
            means = np.array([r["metrics"]["density"]["mean"] for r in replicas])
            errors = np.array(
                [r["metrics"]["density"]["standard_error"] for r in replicas]
            )
            if (
                not np.isfinite(means).all()
                or not np.isfinite(errors).all()
                or np.any(means <= 0)
                or np.any(errors <= 0)
            ):
                raise ValueError("Invalid replica density or uncertainty")
            se = max(
                float(np.std(means, ddof=1) / math.sqrt(len(means))),
                float(np.linalg.norm(errors) / len(means)),
            )
            consistent = all(
                abs(means[i] - means[j]) <= 4.303 * math.hypot(errors[i], errors[j])
                for i, j in combinations(range(len(means)), 2)
            )
            group.update(
                status="sampled" if consistent else "replica_disagreement",
                mean=float(np.mean(means)),
                standard_error=se,
                conservative_95_half_width=4.303 * se,
                reference_relative_error=float(np.mean(means) / reference["value"] - 1)
                if reference
                else None,
                replica_consistent=consistent,
            )
        elif any(r["status"] != "sampled" for r in replicas):
            group["status"] = "incomplete_sampling"
        output.append(group)
    differences = []
    for a, b in combinations(output, 2):
        if "mean" in a and "mean" in b:
            delta = b["mean"] - a["mean"]
            bound = abs(delta) + 4.303 * (a["standard_error"] + b["standard_error"])
            differences.append(
                {
                    "sizes": [a["size"], b["size"]],
                    "difference_g_cm3": delta,
                    "conservative_absolute_95_bound": bound,
                    "relative_tolerance": size_relative_tolerance,
                    "equivalence_supported": bound
                    <= size_relative_tolerance
                    * (
                        reference["value"] if reference else (a["mean"] + b["mean"]) / 2
                    ),
                }
            )
    eligible = (
        len(output) >= 2
        and all(r["status"] == "sampled" for r in output)
        and len(differences) == len(output) * (len(output) - 1) // 2
        and all(r["equivalence_supported"] for r in differences)
    )
    return {
        "groups": output,
        "size_comparisons": differences,
        "sampling_gate_passed": eligible,
        "physical_validation": False,
    }


def analyze(root, manifest, reference_file=None):
    root = Path(root)
    cases = manifest["cases"]
    if not cases or len({c["name"] for c in cases}) != len(cases):
        raise ValueError("Unique campaign cases required")
    signatures = [_signature(c["recipe"]) for c in cases]
    if len({s[2] for s in signatures}) != 1:
        raise ValueError("Campaign recipes differ beyond size and seeds")
    md = cases[0]["recipe"]["md"]
    reference = manifest.get("reference")
    qualification = {"scope": "missing_reference"}
    if reference is not None:
        if (
            reference_file is None
            or digest(reference_file) != reference["source_sha256"]
        ):
            raise ValueError("Original reference source hash mismatch")
        component = dict(cases[0]["recipe"]["components"][0])
        component.pop("count")
        component.pop("name", None)
        if reference.get("component") != component:
            raise ValueError(
                "Reference chemical identity differs from the simulated component"
            )
        qualification = reference_check(
            reference, md.get("temperature_k", 300), md.get("pressure_atm", 1)
        )
    rows = []
    for case in cases:
        name = case["name"]
        if (
            not isinstance(name, str)
            or not name
            or name in (".", "..")
            or Path(name).name != name
        ):
            raise ValueError("Invalid case name")
        rows.append(analyze_case(root / name, case["recipe"]))
    # Different native binaries or force-field coefficients invalidate pooling.
    for key in ("runtime", "field_sha256"):
        values = [json.dumps(r[key], sort_keys=True) for r in rows if key in r]
        if len(set(values)) > 1:
            raise ValueError("Campaign " + key + " mismatch")
    result = aggregate(
        rows,
        reference,
        size_relative_tolerance=manifest.get("size_relative_tolerance", 0.02),
    )
    result.update(
        schema="island.density-campaign.v1",
        cases=rows,
        reference=reference,
        reference_qualification=qualification,
        manifest_sha256=sha256(
            json.dumps(manifest, sort_keys=True).encode()
        ).hexdigest(),
    )
    result["status"] = (
        "reference_unavailable"
        if reference is None
        else "density_screening_available"
        if result["sampling_gate_passed"]
        else "incomplete_or_inconclusive"
    )
    return result
