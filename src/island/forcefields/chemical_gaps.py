"""Audit observed OPLS failures on final graphs, without inferring missing values.

Backend diagnostics are incomplete inventories: after one error is fixed,
another may be revealed. Structural co-occurrences never establish causality.
"""

import json
import re
from collections import Counter
from hashlib import sha256

from rdkit import Chem, rdBase

from island.exceptions import ForceFieldError
from island.forcefields._emc_graph_input import chemical_input
from island.forcefields.assignment_core import PolymerSpec, normalize
from island.forcefields.assignment_core.schema import Branch, Crosslink
from island.forcefields.polymer_context import polymer_context


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def input_graph(record):
    """Rebuild the declared complete input, never a repeat-unit fallback."""
    kinds = [key for key in ("smiles", "psmiles", "polymer") if key in record]
    if len(kinds) != 1:
        raise ValueError("Declare exactly one of smiles, psmiles or polymer")
    if kinds[0] == "smiles":
        mol = Chem.MolFromSmiles(record["smiles"])
        if mol is None:
            raise ValueError("Invalid input SMILES")
        return mol
    if kinds[0] == "psmiles":
        # Do not silently default DP/caps when replaying an archived benchmark.
        return normalize(
            PolymerSpec(
                (("A", record["psmiles"]),),
                record["dp"],
                end_groups=tuple(record["end_groups"]),
            )
        )
    p = dict(record["polymer"])
    p["repeat_units"] = tuple(map(tuple, p["repeat_units"]))
    p["branches"] = tuple(Branch(**r) for r in p.get("branches", ()))
    p["crosslinks"] = tuple(Crosslink(**r) for r in p.get("crosslinks", ()))
    if p.get("stereoregularity") is not None:
        from island.chemistry.stereoregularity import StereoRegularity

        p["stereoregularity"] = StereoRegularity(**p["stereoregularity"])
    return normalize(PolymerSpec(**p))


def reported_terms(message):
    """Extract typed tuples only when the backend explicitly reports them.

    Preserve orientation (especially for improper terms), and deduplicate
    retries. These are type labels, not source site IDs or source parameters.
    """
    terms = set()
    for match in re.finditer(
        r"increment pair\s*\{([^{}]+)\}\s*not found", message, re.IGNORECASE
    ):
        types = tuple(s.strip() for s in match[1].split(","))
        if len(types) == 2 and all(types):
            terms.add(("charge_increment", types))
    for match in re.finditer(
        r"no\s+(bond|angle|torsion|dihedral|improper)\s+coefficients found for"
        r"\s*\[([^\[\]]+)\]",
        message,
        re.IGNORECASE,
    ):
        kind = match[1].lower().replace("dihedral", "torsion")
        types = tuple(s.strip() for s in match[2].split(":"))
        if len(types) == {"bond": 2, "angle": 3, "torsion": 4, "improper": 4}[
            kind
        ] and all(types):
            terms.add((kind, types))
    return [
        {"kind": k, "types": list(t), "localization": "not_reported"}
        for k, t in sorted(terms)
    ]


def gap_record(record):
    """Combine an observed assignment outcome with independently rebuilt context."""
    if record.get("field") != "opls" or record.get("mode") != "graph":
        raise ValueError("Chemical gap matrix requires OPLS final-graph records")
    if type(record.get("assigned")) is not bool:
        raise ValueError("An observed boolean assignment outcome is required")
    spec = {
        k: record[k]
        for k in (
            "smiles",
            "psmiles",
            "polymer",
            "dp",
            "end_groups",
            "seed",
            "field",
            "mode",
        )
        if k in record
    }
    failure = record.get("failure") or record.get("preflight_failure") or {}
    if record["assigned"] and failure:
        raise ValueError("Successful record contains a failure diagnostic")
    out = {
        "id": record["id"],
        "panel": record["panel"],
        "assigned": record["assigned"],
        "input": spec,
        "input_sha256": digest(spec),
        "field_sha256": record.get("field_sha256")
        or record.get("preflight", {}).get("field_sha256"),
        "role": record.get("role", "historical_benchmark"),
        "categories": sorted(set(failure.get("categories", []))),
        "reported_terms": reported_terms(failure.get("diagnostic", "")),
        "diagnostic_sha256": digest(failure),
        "source_sites": sorted(set(failure.get("source_sites", []))),
        "missing_inventory_complete": None if record["assigned"] else False,
        "md": "not_assessed_by_this_audit",
        "physical_validation": "not_assessed",
    }
    try:
        graph = input_graph(record)
        mol, sites, _ = chemical_input(graph)
        # Explicit and implicit H representations identify the same chemistry.
        identity_mol = Chem.RemoveHs(mol)
        for atom in identity_mol.GetAtoms():
            atom.SetAtomMapNum(0)
        canonical = Chem.MolToSmiles(identity_mol, isomericSmiles=True)
        context = polymer_context(graph)
        labels = {m["motif"] for m in context["motifs"]}
        for m in context["motifs"]:
            if m["motif"] == "imide":
                labels.add("imide:" + m["imide_substitution"])
                for size in m["imide_ring_sizes"]:
                    labels.add(f"imide:ring{size}")
                if not m["imide_ring_sizes"]:
                    labels.add("imide:acyclic")
                if m["imide_fused"]:
                    labels.add("imide:fused")
        if any(a.GetIsAromatic() and a.GetAtomicNum() != 6 for a in mol.GetAtoms()):
            labels.add("heteroaromatic")
            if "imide" not in labels:
                labels.add("heteroaromatic_without_imide")
        # Generated H site IDs follow the same allocation as EMC's graph input.
        full = Chem.AddHs(mol)
        all_sites = set(sites) | set(
            range(max(sites) + 1, max(sites) + 1 + full.GetNumAtoms() - len(sites))
        )
        if not set(out["source_sites"]) <= all_sites:
            raise ValueError("Reported source sites do not belong to rebuilt graph")
        localized = [
            m for m in context["motifs"] if set(m["sites"]) & set(out["source_sites"])
        ]
        out.update(
            graph_rebuilt=True,
            canonical_smiles=canonical,
            chemical_graph_sha256=digest(canonical),
            labels=sorted(labels),
            motifs=context["motifs"],
            provenance=context["provenance"],
            junctions=context["junctions"],
            role_counts=dict(
                sorted(Counter(r for s in context["sites"] for r in s["roles"]).items())
            ),
            elements=sorted({a.GetSymbol() for a in mol.GetAtoms()}),
            motifs_overlapping_reported_sites=localized,
            localization_interpretation="site overlap only; not proof that this motif caused a failure",
        )
    except (ValueError, RuntimeError, ForceFieldError) as exc:
        # Retain the denominator and the observed outcome even if reconstruction
        # fails. No attempt to label the uncapped input in its place.
        out.update(
            graph_rebuilt=False, reconstruction_error=str(exc), labels=[], motifs=[]
        )
    return out


def gap_matrix(records):
    rows, identities = [], set()
    for record in records:
        key = (record["panel"], record["id"])
        if key in identities:
            raise ValueError(f"Duplicate panel/id: {key}")
        identities.add(key)
        rows.append(gap_record(record))
    rows.sort(key=lambda r: (r["panel"], r["id"]))
    field_identities = {digest(r["field_sha256"]) for r in rows if r["field_sha256"]}
    if len(field_identities) > 1:
        raise ValueError("Do not aggregate different parameter sources in one matrix")
    groups, terms = {}, {}
    for panel in sorted({r["panel"] for r in rows}):
        selected = [r for r in rows if r["panel"] == panel]
        groups[panel] = {
            "attempted": len(selected),
            "assigned": sum(r["assigned"] for r in selected),
            "reconstruction_failures": sum(not r["graph_rebuilt"] for r in selected),
            "motifs": {},
        }
        for label in sorted({l for r in selected for l in r["labels"]}):
            members = [r for r in selected if label in r["labels"]]
            groups[panel]["motifs"][label] = {
                "inputs": len(members),
                "assigned": sum(r["assigned"] for r in members),
                "failed_ids": [r["id"] for r in members if not r["assigned"]],
                "cooccurring_failure_categories": dict(
                    sorted(
                        Counter(
                            c
                            for r in members
                            if not r["assigned"]
                            for c in r["categories"]
                        ).items()
                    )
                ),
            }
        for r in selected:
            for term in r["reported_terms"]:
                key = (panel, term["kind"], tuple(term["types"]))
                terms.setdefault(key, []).append(r["id"])
    return {
        "schema": 1,
        "rdkit_version": rdBase.rdkitVersion,
        "interpretation": "Overlapping structural co-occurrences; no additive coverage gains or causal attribution",
        "diagnostic_scope": "Only backend-reported errors; later missing terms may be masked",
        "groups": groups,
        "reported_term_groups": [
            {"panel": p, "kind": k, "types": list(t), "input_ids": ids}
            for (p, k, t), ids in sorted(terms.items())
        ],
        "records": rows,
    }
