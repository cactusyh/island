"""Inspect actual typed OPLS graph interactions; never supply missing parameters.

Source candidates are not an emulation of native EMC precedence or automatic
resolution. In particular, geometric three-neighbour centres are not a native
improper inventory. Only a complete native export establishes that inventory.
"""

from fnmatch import fnmatchcase
from hashlib import sha256


def tables(path):
    result, section = {}, None
    for number, line in enumerate(path.read_text().splitlines(), 1):
        columns = line.split()
        if not columns or columns[0].startswith("#"):
            continue
        if columns[0] == "ITEM":
            section = None if columns[1] == "END" else columns[1]
        elif section:
            result.setdefault(section, []).append(
                {"line": number, "text": line, "fields": columns}
            )
    return result


def audit_interactions(trace, parameter_file):
    """Return source rows for all proper paths touching F, N or O, plus centres.

    Both direct and fully equivalent type tuples are queried, in both proper
    orientations. No candidate is selected as the authoritative coefficient.
    Stable source site IDs and zero-based input indices are kept separately.
    """
    expected = trace["field_sha256"].get("opls/2024/opls-aa.prm")
    actual = sha256(parameter_file.read_bytes()).hexdigest()
    if expected != actual:
        raise ValueError("Trace and parameter source hashes differ")
    atoms = {a["index"]: a for a in trace["atoms"]}
    if len(atoms) != len(trace["atoms"]) or set(atoms) != set(range(len(atoms))):
        raise ValueError("Trace atom indices must be unique and contiguous")
    neighbors = {i: {} for i in atoms}
    for bond in trace["bonds"]:
        a, b = bond["sites"]
        if a == b or a not in atoms or b not in atoms or b in neighbors[a]:
            raise ValueError("Invalid or duplicate trace bond")
        neighbors[a][b] = neighbors[b][a] = bond["order"]
    source = tables(parameter_file)
    known = {r["fields"][0] for r in source["MASS"]}
    unknown = [i for i, a in atoms.items() if a["type"] not in known]
    aliases = {r["fields"][0]: r["fields"][5] for r in source["EQUIVALENCE"]}
    paths = set()
    for b in atoms:
        for c in neighbors[b]:
            for a in neighbors[b].keys() - {c}:
                for d in neighbors[c].keys() - {a, b}:
                    path = (a, b, c, d)
                    if any(atoms[i]["element"] in ("F", "N", "O") for i in path):
                        paths.add(min(path, path[::-1]))
    records = []
    cache = {}
    for path in sorted(paths):
        kinds = tuple(atoms[i]["type"] for i in path)
        equivalent = tuple(aliases.get(t, t) for t in kinds)
        if kinds not in cache:
            matches = []
            if all(t in known for t in kinds):
                for section in ("TORSION", "TORSION_AUTO"):
                    for row in source.get(section, []):
                        if any(
                            all(
                                fnmatchcase(t, p)
                                for t, p in zip(order, row["fields"][:4], strict=True)
                            )
                            for order in (
                                kinds,
                                kinds[::-1],
                                equivalent,
                                equivalent[::-1],
                            )
                        ):
                            matches.append(
                                {
                                    "section": section,
                                    "line": row["line"],
                                    "text": row["text"],
                                }
                            )
            cache[kinds] = matches
        records.append(
            {
                "indices": list(path),
                "sites": [atoms[i]["site"] for i in path],
                "types": kinds,
                "equivalent_types": equivalent,
                "source_candidates": cache[kinds],
                "status": "untyped"
                if any(i in unknown for i in path)
                else "candidates_found"
                if cache[kinds]
                else "no_candidate_in_inspected_tables",
            }
        )
    ethers = []
    for i, atom in atoms.items():
        ns = list(neighbors[i])
        if (
            atom["element"] != "O"
            or len(ns) != 2
            or any(atoms[j]["element"] != "C" or neighbors[i][j] != 1 for j in ns)
        ):
            continue
        if any(
            any(
                atoms[k]["element"] == "O" and order == 2
                for k, order in neighbors[j].items()
            )
            for j in ns
        ):
            continue  # Ester/carbonate oxygen is not an ether.
        arms = [
            {
                "carbon_site": atoms[j]["site"],
                "direct_fluorines": sum(
                    atoms[k]["element"] == "F" for k in neighbors[j]
                ),
                "aromatic": any(order == 1.5 for order in neighbors[j].values()),
            }
            for j in ns
        ]
        ethers.append(
            {
                "oxygen_site": atom["site"],
                "arms": arms,
                "fluorinated": any(a["direct_fluorines"] for a in arms),
            }
        )
    return {
        "parameter_sha256": actual,
        "native_resolution_parity": "unverified_candidates_only",
        "typed_complete_against_mass_table": not unknown,
        "untyped_sites": [atoms[i]["site"] for i in unknown],
        "ether_environments": ethers,
        "proper_paths": records,
        "three_neighbor_centres": [
            {
                "centre_site": atoms[i]["site"],
                "neighbor_sites": [atoms[j]["site"] for j in sorted(neighbors[i])],
                "types": [
                    atoms[i]["type"],
                    *[atoms[j]["type"] for j in sorted(neighbors[i])],
                ],
            }
            for i in atoms
            if len(neighbors[i]) == 3
        ],
        "improper_scope": "Geometric centres only, not required or missing native impropers; native full export is required",
        "source_improper_rows": [
            {"line": r["line"], "text": r["text"]} for r in source.get("IMPROPER", [])
        ],
        "assignment_and_md": "not_assessed_by_source_query",
    }
