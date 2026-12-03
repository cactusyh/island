"""Complete-denominator accounting, paired source comparisons and missing-term ranks."""

from collections import defaultdict

from island.benchmarks.panels import digest
from island.forcefields.chemical_gaps import reported_terms


def summarize(manifest, rows):
    expected = {j["id"]: j for j in manifest["jobs"]}
    observed = {}
    for row in rows:
        key = row["job_id"]
        if key in observed:
            raise ValueError("Duplicate benchmark result")
        if key not in expected:
            raise ValueError("Unexpected benchmark result")
        job = expected[key]
        entry = manifest["cases"][job["case_index"]]
        if row.get("binding_sha256") != manifest["binding_sha256"] or any(
            row.get(k) != entry[k]
            for k in ("case_sha256", "input_sha256", "panel", "id")
        ):
            raise ValueError("Result input or source binding differs from campaign")
        if (
            row.get("model_key") != job["model_key"]
            or row.get("contract") != job["contract"]
        ):
            raise ValueError("Result model/contract differs from expected job")
        config = manifest["models"][job["model_key"]]
        if row.get("family") != config["family"]:
            raise ValueError("Result family differs from expected model")
        reference_name = {
            "radonpy_same_graph": "native_radonpy",
            "emc_source_pair": "native_source_graph",
            "published_repeat": "native_polyjarvis",
        }.get(job["contract"])
        if set(row.get("arms", {})) - {"island", reference_name}:
            raise ValueError("Unexpected reference arm for comparison contract")
        reference = row.get("arms", {}).get(reference_name, {})
        if reference.get("assigned") is True:
            reference_config = (
                manifest["models"]["stock_" + config["family"]]
                if job["contract"] == "emc_source_pair"
                else config
            )
            sources = reference.get("model", {}).get(
                "source_sha256", reference.get("source_sha256")
            )
            if sources != reference_config["source_sha256"]:
                raise ValueError("Reference sources differ from frozen campaign")
        primary = row.get("arms", {}).get("island", {})
        if (
            primary.get("assigned") is True
            and primary.get("model", {}).get("source_sha256") != config["source_sha256"]
        ):
            raise ValueError("Assigned model sources differ from frozen campaign")
        observed[key] = row
    if set(observed) != set(expected):
        raise ValueError("Complete expected job denominator required")
    groups = {}
    missing = defaultdict(set)
    locations = defaultdict(list)
    for row in rows:
        name = row["panel"] + ":" + row["model_key"]
        group = groups.setdefault(
            name,
            {
                "attempted": 0,
                "assigned": 0,
                "strict_assigned": 0,
                "island_seconds": 0.0,
                "reference_seconds": 0.0,
                "controller_seconds": 0.0,
                "reference_attempted": 0,
                "reference_assigned": 0,
                "both_assigned": 0,
                "island_only": [],
                "reference_only": [],
                "parameter_matches": 0,
                "parameter_mismatches": [],
                "reference_unmeasured": 0,
                "failure_categories": {},
                "seconds": 0.0,
                "md": "unmeasured",
                "physical_validation": "unmeasured",
            },
        )
        primary = row["arms"].get("island", {})
        passed = primary.get("assigned") is True
        group["attempted"] += 1
        group["assigned"] += passed
        group["strict_assigned"] += passed and not primary.get("stereo_omitted", False)
        group["island_seconds"] += primary.get("seconds", 0.0)
        group["controller_seconds"] += row.get("controller_seconds", row["seconds"])
        group["seconds"] += row["seconds"]
        reference = next((v for k, v in row["arms"].items() if k != "island"), None)
        expects_reference = row["contract"] in (
            "radonpy_same_graph",
            "emc_source_pair",
            "published_repeat",
        )
        if reference is not None:
            group["reference_attempted"] += 1
            group["reference_seconds"] += reference.get("seconds", 0.0)
            good = reference.get("assigned") is True
            group["reference_assigned"] += good
            group["both_assigned"] += passed and good
            if passed and not good:
                group["island_only"].append(row["id"])
            if good and not passed:
                group["reference_only"].append(row["id"])
        elif expects_reference:
            group["reference_unmeasured"] += 1
        match = row.get("comparison", {}).get("parameter_match")
        group["parameter_matches"] += match is True
        if match is False:
            group["parameter_mismatches"].append(row["id"])
        if passed:
            continue
        failure = primary.get("failure", {})
        for category in set(failure.get("categories", [])):
            group["failure_categories"][category] = (
                group["failure_categories"].get(category, 0) + 1
            )
        for term in reported_terms(failure.get("diagnostic", "")):
            types = tuple(term["types"])
            if term["kind"] in ("bond", "angle", "torsion"):
                types = min(types, types[::-1])
            key = row["family"], row["model_key"], term["kind"], types
            missing[key].add(
                (
                    row["panel"],
                    row["id"],
                    row.get("chemical_graph_sha256") or row["input_sha256"],
                )
            )
        if failure.get("source_sites"):
            locations[name].append(
                {
                    "id": row["id"],
                    "source_sites": failure["source_sites"],
                    "localization": failure.get("localization"),
                }
            )
    for g in groups.values():
        g["island_only"].sort()
        g["reference_only"].sort()
        g["parameter_mismatches"].sort()
        g["reference_success_set_preserved"] = (
            (not g["reference_only"] and g["reference_unmeasured"] == 0)
            if g["reference_attempted"] or g["reference_unmeasured"]
            else None
        )
    ranks = [
        {
            "family": f,
            "model_key": m,
            "kind": k,
            "types": list(t),
            "affected_cases": len(c),
            "affected_unique_graphs": len({r[2] for r in c}),
            "cases": [{"panel": p, "id": i} for p, i, _ in sorted(c)],
        }
        for (f, m, k, t), c in missing.items()
    ]
    ranks.sort(
        key=lambda r: (
            -r["affected_unique_graphs"],
            -r["affected_cases"],
            r["family"],
            r["model_key"],
            r["kind"],
            r["types"],
        )
    )
    holdouts = [
        c for c in manifest["cases"] if c["role"] == "prospective_graph_holdout"
    ]
    return {
        "schema": 1,
        "binding_sha256": manifest["binding_sha256"],
        "expected_jobs": len(expected),
        "recorded_jobs": len(rows),
        "complete": True,
        "groups": groups,
        "missing_terms": ranks,
        "reported_source_locations": dict(locations),
        "holdout_audit": {
            "attempted": len(holdouts),
            "overlap_cases": [
                c["id"] for c in holdouts if c.get("matches_an_existing_panel_graph")
            ],
            "scope": "New graph panel; no parameter updates in this stage; motif novelty is unestablished",
        },
        "md": "unmeasured",
        "physical_validation": "unmeasured",
        "reported_missing_inventory_complete": False,
        "assessment": manifest["assessment"],
    }


def transitions(previous, current):
    """Compare matching panel/input/model cells, rejecting cap/DP/spec changes."""

    def indexed(rows):
        result = {}
        for row in rows:
            key = row["panel"], row["id"], row["family"]
            if key in result:
                raise ValueError("Ambiguous model cells in transition comparison")
            result[key] = row
        return result

    old, new = indexed(previous), indexed(current)
    if set(old) != set(new):
        raise ValueError("Transition comparison requires identical denominators")
    result = []
    for key, a in old.items():
        b = new[key]
        if a["input_sha256"] != b["input_sha256"]:
            raise ValueError("Input DP/caps/chemistry changed")
        first = a["arms"]["island"]["assigned"]
        second = b["arms"]["island"]["assigned"]
        if first != second:
            result.append(
                {
                    "panel": key[0],
                    "id": key[1],
                    "family": key[2],
                    "before": first,
                    "after": second,
                }
            )
    return result


def compare_history(manifest, rows, evidence):
    """Version transitions against archived complete-graph runs, with exact input checks."""
    import gzip
    import json
    from pathlib import Path

    root = Path(evidence)
    old = []
    for filename, family_key, success_key in (
        ("phase_4j149/combined-results.jsonl.gz", "field", "strict"),
        ("phase_4j143/gaff-results.jsonl.gz", "family", "island_assigned"),
    ):
        with gzip.open(root / filename, "rt") as handle:
            for line in handle:
                r = json.loads(line)
                spec = {
                    k: r[k]
                    for k in ("psmiles", "smiles", "polymer", "dp", "end_groups")
                    if k in r
                }
                if "psmiles" in spec:
                    spec.update(
                        dp=r.get("dp", 4), end_groups=r.get("end_groups", [None, None])
                    )
                elif "smiles" in spec:
                    # J143's runner supplied dp=4 even for molecular challenges,
                    # but serialized only the job rather than the effective spec.
                    # J149 and the frozen panel retain that unused metadata.
                    spec.setdefault("dp", 4)
                old.append(
                    {
                        "panel": {
                            "fixed982": "fixed982_dp4",
                            "challenge": "challenge34",
                        }[r["panel"]],
                        "id": r["id"],
                        "family": r[family_key],
                        "input_sha256": digest(spec),
                        "arms": {"island": {"assigned": bool(r[success_key])}},
                    }
                )
    selected = [r for r in rows if r["panel"] in ("fixed982_dp4", "challenge34")]
    changes = transitions(old, selected)
    groups = {}
    for row in selected:
        key = row["panel"] + ":" + row["family"]
        g = groups.setdefault(
            key, {"attempted": 0, "before": 0, "after": 0, "gained": [], "lost": []}
        )
        g["attempted"] += 1
        g["after"] += row["arms"]["island"]["assigned"] is True
    for row in old:
        groups[row["panel"] + ":" + row["family"]]["before"] += row["arms"]["island"][
            "assigned"
        ]
    for row in changes:
        groups[row["panel"] + ":" + row["family"]][
            "gained" if row["after"] else "lost"
        ].append(row["id"])
    return {
        "comparison_kind": "version_transition_same_declared_input",
        "groups": groups,
        "changes": changes,
        "binding_sha256": manifest["binding_sha256"],
        "source_comparisons": "historical models versus explicitly frozen current models; environments recorded separately",
    }
