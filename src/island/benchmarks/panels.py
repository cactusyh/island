"""Import immutable benchmark inputs while retaining their original contracts."""

import csv
import gzip
import json
from hashlib import sha256
from pathlib import Path


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def case(panel, name, spec, *, role="historical", source=None):
    kinds = [key for key in ("psmiles", "smiles", "polymer") if key in spec]
    if len(kinds) != 1:
        raise ValueError("Exactly one chemical input is required")
    if kinds == ["psmiles"] and (
        type(spec.get("dp")) is not int
        or spec["dp"] < 1
        or len(spec.get("end_groups", ())) != 2
    ):
        raise ValueError("PSMILES requires explicit DP and both end groups")
    result = {"panel": panel, "id": name, "spec": spec, "role": role, "source": source}
    result["input_sha256"] = digest(spec)
    result["case_sha256"] = digest(result)
    return result


def historical(reference_csv):
    """Preserve 1077 DP3, 982 DP4 and 611 published-positive library combinations."""
    with gzip.open(reference_csv, "rt") as handle:
        rows = list(csv.DictReader(handle))
    output = []
    for panel, field, dp in [("radon1077_dp3", "gaff", 3), ("fixed982_dp4", "opls", 4)]:
        selected = [r for r in rows if r["field"] == field]
        expected = 1077 if dp == 3 else 982
        if len(selected) != expected or len({r["id"] for r in selected}) != expected:
            raise ValueError("Historical panel has changed or duplicated IDs")
        output.extend(
            case(
                panel,
                r["id"],
                {"psmiles": r["psmiles"], "dp": dp, "end_groups": [None, None]},
                source=str(reference_csv),
            )
            for r in selected
        )
    positives = [r for r in rows if r["published_positive"] == "True"]
    if len(positives) != 611 or len({(r["id"], r["field"]) for r in positives}) != 611:
        raise ValueError("Expected 611 distinct published library combinations")
    for row in positives:
        field = row["field"]
        ends = ["*C", "*C"] if field.endswith("-ua") else [None, None]
        entry = case(
            "polyjarvis_published",
            row["id"] + "@" + field,
            {"psmiles": row["psmiles"], "dp": 4, "end_groups": ends},
            role="published_positive",
            source=str(reference_csv),
        )
        entry["published_field"] = field
        output.append(entry)
    return output


def _polymer(repeats, sequence, *, caps=("*C", "*C"), branches=()):
    return {
        "polymer": {
            "repeat_units": list(repeats.items()),
            "degree_of_polymerization": len(sequence),
            "sequence": list(sequence),
            "end_groups": list(caps),
            "branches": list(branches),
        }
    }


def prospective():
    """New graph-level holdouts fixed before this stage's measurements; no fitting."""
    entries = []
    chemistries = {
        "ether": ("*CC*", "*CCO*"),
        "amide": ("*CC*", "*NCCCCCC(=O)*"),
        "ester": ("*CC*", "*OCCOC(=O)c1ccc(C(=O)*)cc1"),
        "nitrile": ("*CC*", "*CC(C#N)*"),
        "fluorinated": ("*CC*", "*CC(F)*"),
        "chlorinated": ("*CC*", "*CC(Cl)*"),
        "brominated": ("*CC*", "*CC(Br)*"),
        "thioether": ("*CC*", "*CCS*"),
    }
    for name, (a, b) in chemistries.items():
        for label, sequence in [
            ("block", ("A", "A", "B", "B", "A", "B", "B")),
            ("sequence", ("B", "A", "B", "A", "A", "B", "A")),
        ]:
            entries.append(
                case(
                    "prospective_architectures",
                    name + "-" + label,
                    _polymer({"A": a, "B": b}, sequence),
                    role="prospective_graph_holdout",
                )
            )
    for name, repeat, branch in [
        ("ether-branch", "*CC*", "*COCCOCC"),
        ("amine-branch", "*CC*", "*CCN(C)CC"),
        ("aryl-branch", "*CC*", "*Cc1ccc(OC)cc1"),
        ("nitrile-branch", "*CC*", "*CCC#N"),
    ]:
        entries.append(
            case(
                "prospective_architectures",
                name,
                _polymer(
                    {"A": repeat},
                    ("A",) * 5,
                    branches=[{"anchor_site": 4, "psmiles": branch}],
                ),
                role="prospective_graph_holdout",
            )
        )
    for name, smiles in [
        ("pfpe-new-length", "FC(F)(F)OC(F)(F)OC(F)(F)C(F)(F)OC(F)(F)OC(F)(F)F"),
        ("zdol-new-length", "OCC(F)(F)OC(F)(F)OC(F)(F)OC(F)(F)CO"),
        ("fluoroethyl-silyl-terminal", "FCCO[Si](C)(C)C"),
        ("phosphate-mixed-counterion", "COP(=O)([O-])[O-].[Li+].[Na+]"),
    ]:
        entries.append(
            case(
                "prospective_architectures",
                name,
                {"smiles": smiles},
                role="prospective_graph_holdout",
            )
        )
    return entries


def graph_identity(entry):
    from rdkit import Chem

    from island.forcefields._emc_graph_input import chemical_input
    from island.forcefields.chemical_gaps import input_graph

    graph = input_graph(entry["spec"])
    mol, _, _ = chemical_input(graph)
    mol = Chem.RemoveHs(mol)
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    return {
        "canonical_smiles": smiles,
        "chemical_graph_sha256": sha256(smiles.encode()).hexdigest(),
        "specified_stereo": sum(
            a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in mol.GetAtoms()
        ),
    }


def load_panels(evidence):
    root = Path(evidence)
    entries = historical(root / "reference_assignment.csv.gz")
    # Reuse the already versioned definitions, without importing runner code.
    for panel, name in [("challenge34", "phase_4j149/opls-results.jsonl.gz")]:
        with gzip.open(root / name, "rt") as handle:
            rows = [json.loads(line) for line in handle]
        for r in rows:
            if r["panel"] != "challenge":
                continue
            spec = {
                k: r[k]
                for k in ("psmiles", "smiles", "polymer", "dp", "end_groups")
                if k in r
            }
            entries.append(case(panel, r["id"], spec, source=str(root / name)))
    for r in json.loads((root / "phase_4j138/panel.json").read_text()):
        spec = (
            {"psmiles": r["input"], "dp": r["dp"], "end_groups": r["end_groups"]}
            if "dp" in r
            else {"smiles": r["input"]}
        )
        entries.append(
            case(
                "silicon23",
                r["case"],
                spec,
                role="previously_used_in_development",
                source="phase_4j138/panel.json",
            )
        )
    for name, spec in json.loads((root / "phase_4j153/cases.json").read_text()).items():
        entries.append(
            case(
                "phosphorus23",
                name,
                spec,
                role="previously_used_in_development",
                source="phase_4j153/cases.json",
            )
        )
    for r in json.loads(
        (root / "j154b_pfpe_transfer/molecular-results.json").read_text()
    ):
        entries.append(
            case(
                "pfpe_reference9",
                r["case"],
                {"smiles": r["smiles"]},
                role="author_reference",
                source="j154b_pfpe_transfer/molecular-results.json",
            )
        )
    for r in json.loads((root / "phase_4j154c/panel.json").read_text()):
        entries.append(
            case(
                "carbamate32",
                r["case"],
                r["spec"],
                role="previously_used_in_development",
                source="phase_4j154c/panel.json",
            )
        )
    entries.extend(prospective())
    seen = set()
    for entry in entries:
        key = entry["panel"], entry["id"]
        if key in seen:
            raise ValueError(f"Duplicate panel case {key}")
        seen.add(key)
    historical_graphs = set()
    for entry in entries:
        if entry["role"] == "prospective_graph_holdout":
            continue
        try:
            entry.update(graph_identity(entry))
            historical_graphs.add(entry["chemical_graph_sha256"])
        except Exception as exc:  # noqa: BLE001 - retain every benchmark failure
            entry["graph_preparation_error"] = f"{type(exc).__name__}: {exc}"
    for entry in entries:
        if entry["role"] != "prospective_graph_holdout":
            continue
        entry.update(graph_identity(entry))
        entry["matches_an_existing_panel_graph"] = (
            entry["chemical_graph_sha256"] in historical_graphs
        )
    return entries
