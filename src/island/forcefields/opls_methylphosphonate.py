"""Source-identified methyl methylphosphonate anion, not neutral DMMP."""

from hashlib import sha256

from .opls_polymer_v4 import SOURCE_SHA256

PARENT = "opls-aryl-formamide-research-v1"
PROFILE = "opls-methylphosphonate-v1"
# BOSS 450–456 describe MePO3Me-, with ONE methoxy and TWO terminal oxygens.
# The native EMC DMMP residue has two methoxy groups and a different identity.
SOURCE_ROWS = {
    450: (1.62, 3.74, 0.2),
    451: (-0.97, 3.15, 0.2),
    452: (-0.63, 2.9, 0.14),
    453: (0.28, 3.5, 0.066),
    454: (-0.02, 2.5, 0.03),
    455: (-0.51, 3.5, 0.066),
    456: (0.08, 2.5, 0.03),
}
TYPES = {
    "p4mp": (450, "P", 30.974, 4, "p4"),
    "o1mp": (451, "O", 15.9994, 1, "o1a"),
    "o2mp": (452, "O", 15.9994, 2, "o2"),
    "c4mpo": (453, "C", 12.011, 4, "c4"),
    "h1mpo": (454, "H", 1.0079, 1, "h1"),
    "c4mpp": (455, "C", 12.011, 4, "c4"),
    "h1mpp": (456, "H", 1.0079, 1, "h1"),
}


def validate_source(source):
    path = source / "opls/2024/src/oplsaa.par"
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("BOSS phosphonate source checksum changed")
    actual = {}
    for line in raw.decode().splitlines():
        r = line.split()
        if (
            len(r) >= 6
            and r[0].isdigit()
            and r[1].isdigit()
            and int(r[0]) in SOURCE_ROWS
        ):
            actual[int(r[0])] = tuple(map(float, r[3:6]))
    if actual != SOURCE_ROWS or "MePO3Me-" not in raw.decode():
        raise ValueError("BOSS methyl methylphosphonate identity or atom rows changed")


def typing(text):
    methyl = "C(H)(H)(H)"
    p_tail = "P(=O)([O-])"
    rules = [
        ("p4mp", "P", f"{p_tail}(O({methyl}))({methyl})"),
        ("o1mp", "O", f"O(=P([O-])(O({methyl}))({methyl}))"),
        ("o1mp", "O", f"[O-](P(=O)(O({methyl}))({methyl}))"),
        ("o2mp", "O", f"O({p_tail}({methyl}))({methyl})"),
        ("c4mpo", "C", f"C(O({p_tail}({methyl})))(H)(H)(H)"),
        ("c4mpp", "C", f"C({p_tail}(O({methyl})))(H)(H)(H)"),
        ("h1mpo", "H", f"H(C(O({p_tail}({methyl})))(H)(H))"),
        ("h1mpp", "H", f"H(C({p_tail}(O({methyl})))(H)(H))"),
    ]
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1 or text.count("(?") != 1:
        raise ValueError("Unexpected OPLS typing source")
    text = text.replace("(?", "(?\n" + "".join(f"  ({t})\n" for t in TYPES), 1)
    return text.replace(
        marker,
        "".join(
            f"17400{i}\t{t}\t{e}\t-\t-\t0\t{p}\n" for i, (t, e, p) in enumerate(rules)
        )
        + marker,
    )


def parameters(text):
    tables = {
        "MASS": [],
        "EQUIVALENCE": [],
        "NONBOND": [],
        "INCREMENT": [
            "c4mpo h1mpo 0.02 -0.02",
            "c4mpp h1mpp -0.08 0.08",
            "c4mpo o2mp 0.22 -0.22",
            "c4mpp p4mp -0.27 0.27",
            "o2mp p4mp -0.41 0.41",
            "o1mp p4mp -0.97 0.47",
        ],
    }
    # Each terminal O/P increment carries -0.5 e, giving -1 e per anion.
    # This reconstructs the source charges without altering neutral molecules.
    for t, (row, e, mass, valence, bonded) in TYPES.items():
        _, sigma, epsilon = SOURCE_ROWS[row]
        tables["MASS"].append(
            f"{t} {mass} {e} {valence} 0 {row} MePO3Me anion source {row}"
        )
        tables["EQUIVALENCE"].append(f"{t} {t} {t} {bonded} {bonded} {bonded} {bonded}")
        tables["NONBOND"].append(f"{t} {t} {sigma} {epsilon}")
    for section, rows in tables.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"Unexpected OPLS {section} source")
        text = text.replace(
            marker, "".join("\t".join(row.split()) + "\n" for row in rows) + marker
        )
    return text


EDITS = {"prm": parameters, "top": typing}
EVIDENCE = {
    "model_status": "source_reconstruction_assignment_and_md_only",
    "source": "BOSS 2024 oplsaa.par atom rows 450–456: MePO3Me-",
    "source_sha256": SOURCE_SHA256,
    "source_atom_charge_sigma_epsilon": {
        str(k): list(v) for k, v in SOURCE_ROWS.items()
    },
    "chemical_scope": "COP(=O)([O-])C only, including disconnected salts; no neutral DMMP, phosphine oxide or polymer phosphoester transfer",
    "bonded_basis": "native EMC c4/h1/o2/o1a/p4 classes, no missing bonded terms inferred",
    "physical_validation": "unqualified ionic condensed phase; inherited research extensions keep their own limitations",
}
