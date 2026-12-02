"""Source and graph diagnostics for phosphorus; never an executable model.

Native typing is supplied by an actual EMC trace. Independent source queries
use the existing guarded island resolver, whose behavior is not asserted to
match EMC's fallback/zero conventions. Missing source couplings are not zeros.
"""

from collections import Counter
from hashlib import sha256
from pathlib import Path

from .catalog import catalog_from_inventory
from .charges import bond_selection
from .class2 import interaction_requests
from .fallbacks import MSI_POLICY, resolve
from .source import parse_frc, records, select


def read_inventory(path):
    raw = Path(path).read_bytes()
    lines = raw.decode().splitlines(keepends=True)
    ends = [i for i, line in enumerate(lines) if line.strip() == "#end"]
    if not ends:
        raise ValueError("Missing source terminator")
    # EMC sources repeat #end between reference appendices. Preserve line IDs,
    # and never relax the native parser for parameter records after an end.
    for line in lines[ends[0] + 1 :]:
        if line.lstrip().startswith("#") and line.split()[0] not in (
            "#reference",
            "#end",
        ):
            raise ValueError("Unexpected parameter section after source terminator")
    for i in ends[:-1]:
        lines[i] = "! audit: intermediate reference terminator\n"
    inv = parse_frc("".join(lines).encode())
    identity = {
        "path": str(Path(path).resolve()),
        "sha256": sha256(raw).hexdigest(),
        "reference_terminators": [i + 1 for i in ends],
    }
    return inv, catalog_from_inventory(inv, identity)


def source_inventory(path):
    inv, catalog = read_inventory(path)
    atoms = [r for r in records(inv, "atom_types") if r["data"]["element"] == "P"]
    labels = {r["data"]["type"] for r in atoms}
    semantic = []
    for name in ("equivalence", "auto_equivalence"):
        for row in records(inv, name):
            if row["data"]["type"] in labels:
                semantic.append(row)
    aliases = labels | {v for r in semantic for v in r["data"]["families"].values()}
    increments = [
        r for r in records(inv, "bond_increments") if set(r["data"]["types"]) & labels
    ]
    numeric = [r for r in catalog["records"] if set(r["types"]) & aliases]
    return {
        "source": catalog["source"],
        "atom_types": atoms,
        "equivalences": semantic,
        "increments": increments,
        "numerical_rows": numeric,
        "numerical_counts": dict(
            Counter(r["section"] + ":" + r["namespace"] for r in numeric)
        ),
        "references": [
            {
                "number": s["namespace"],
                "line": s["line"],
                "text": "\n".join(r["raw"] for r in s["lines"]),
            }
            for s in inv["sections"]
            if s["name"] == "reference"
        ],
        "simulation_readiness": "not_assessed",
    }


def compare_sources(left, right):
    def signatures(source):
        result = Counter()
        for row in source["numerical_rows"]:
            result[
                (
                    row["section"],
                    row["namespace"],
                    tuple(row["types"]),
                    tuple(row["original_values"]),
                )
            ] += 1
        for row in source["increments"]:
            result[
                (
                    "bond_increments",
                    row["namespace"],
                    tuple(row["data"]["types"]),
                    tuple(row["data"]["increments"]),
                )
            ] += 1
        return result

    a, b = signatures(left), signatures(right)

    def changes(items):
        return [
            {
                "family": k[0],
                "namespace": k[1],
                "types": list(k[2]),
                "values": list(k[3]),
                "multiplicity": v,
            }
            for k, v in sorted(items.items())
        ]

    return {
        "left": left["source"],
        "right": right["source"],
        "numeric_and_increment_rows_equal_ignoring_reference_numbers": a == b,
        "left_only": changes(a - b),
        "right_only": changes(b - a),
        "scope": "P-labelled/automatic-alias numerical rows and increments only; no whole-library or typing equivalence implied",
    }


def charge_query(labels, inv):
    searches = [("direct", labels)]
    for table, role in (
        ("equivalence", "bond"),
        ("auto_equivalence", "bond_increment"),
    ):
        mapped = [
            select([r for r in records(inv, table) if r["data"]["type"] == t])
            for t in labels
        ]
        if all(mapped):
            searches.append(
                (
                    table + "." + role,
                    [r["record"]["data"]["families"][role] for r in mapped],
                )
            )
    trace = []
    for name, query in searches:
        selected = bond_selection(query, records(inv, "bond_increments"))
        trace.append({"path": name, "types": query, "selection": selected})
        if selected:
            return {"status": "assigned", "searches": trace}
    return {"status": "missing", "searches": trace}


def graph_queries(trace, path):
    if not trace["typed_complete"] or any(a["type"] is None for a in trace["atoms"]):
        raise ValueError("Complete observed native types required")
    inv, catalog = read_inventory(path)
    fingerprint = trace["field_sha256"].get("cff/pcff/pcff.frc")
    if fingerprint != catalog["source"]["sha256"]:
        raise ValueError("Trace and queried PCFF source hashes differ")
    indexed = {r["id"]: r for r in catalog["records"]}
    types = {a["index"]: a["type"] for a in trace["atoms"]}
    phosphorus = {a["index"] for a in trace["atoms"] if a["element"] == "P"}
    graph = {"sites": [{"id": i} for i in types], "bonds": trace["bonds"]}
    requests, _ = interaction_requests(graph, expanded=True)
    cache, entries = {}, []
    for family, sites, dependencies, reason in requests:
        if not phosphorus.intersection(sites):
            continue
        labels = tuple(types[i] for i in sites)
        key = family, labels
        if reason:
            resolution = {"status": "not_applicable", "reason": reason}
        else:
            if key not in cache:
                cache[key] = resolve(
                    family, list(labels), indexed, inv, policy=MSI_POLICY
                )
            resolution = cache[key]
        deps = []
        for depfamily, depsites in dependencies:
            depkey = depfamily, tuple(types[i] for i in depsites)
            if depkey not in cache:
                cache[depkey] = resolve(
                    depfamily, list(depkey[1]), indexed, inv, policy=MSI_POLICY
                )
            deps.append(
                {
                    "family": depfamily,
                    "sites": list(depsites),
                    "status": cache[depkey]["status"],
                }
            )
        entries.append(
            {
                "family": family,
                "sites": list(sites),
                "types": list(labels),
                "resolution": resolution,
                "dependencies": deps,
            }
        )
    charges = []
    for bond in trace["bonds"]:
        sites = bond["sites"]
        if phosphorus.intersection(sites):
            labels = [types[i] for i in sites]
            charges.append(
                {
                    "sites": sites,
                    "types": labels,
                    "resolution": charge_query(labels, inv),
                }
            )
    return {
        "diagnostic_only": True,
        "scope": "P-containing interactions and their equilibrium dependencies; not a full molecular model",
        "selection_policy": MSI_POLICY,
        "native_emc_resolution_parity": "unverified",
        "source": catalog["source"],
        "charge_queries": charges,
        "interactions": entries,
        "counts": dict(
            Counter(r["family"] + ":" + r["resolution"]["status"] for r in entries)
        ),
        "simulation_readiness": "not_assessed",
    }
