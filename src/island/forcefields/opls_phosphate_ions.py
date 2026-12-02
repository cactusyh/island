"""Whole source identities for dimethyl phosphate and methyl phosphate ions."""

from hashlib import sha256

from .opls_polymer_v4 import SOURCE_SHA256

PARENT = "opls-source-domains-v1"
PROFILE = "opls-phosphate-ions-v1"
SOURCE_ROWS = {
    440: (1.62, 3.74, 0.2),
    441: (-0.92, 3.15, 0.2),
    442: (-0.60, 2.9, 0.14),
    443: (0.30, 3.5, 0.066),
    444: (-0.03, 2.5, 0.03),
    445: (1.92, 3.74, 0.2),
    446: (-1.12, 3.15, 0.2),
    447: (-0.70, 2.9, 0.14),
    448: (0.44, 3.5, 0.066),
    449: (-0.10, 2.5, 0.03),
}
MODELS = {"dp": (440, 2, -1), "sp": (445, 1, -2)}
KINDS = (
    ("p4", "P", 30.974, 4, "p4"),
    ("o1", "O", 15.9994, 1, "o1a"),
    ("o2", "O", 15.9994, 2, "o2"),
    ("c4", "C", 12.011, 4, "c4"),
    ("h1", "H", 1.0079, 1, "h1"),
)


def validate_source(source):
    raw = (source / "opls/2024/src/oplsaa.par").read_bytes()
    if sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Phosphate AA source checksum changed")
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
    if (
        actual != SOURCE_ROWS
        or "Me2PO4-" not in raw.decode()
        or "MeOPO3--" not in raw.decode()
    ):
        raise ValueError("Phosphate AA source identities changed")


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1 or text.count("(?") != 1:
        raise ValueError("Unexpected OPLS typing source")
    methyl = "C(H)(H)(H)"
    rules = []
    for suffix, (_, bridges, _) in MODELS.items():
        terminal = 4 - bridges
        p = "P(=O)" + "([O-])" * (terminal - 1) + f"(O({methyl}))" * (bridges - 1)
        rules.extend(
            [
                (f"p4{suffix}", "P", p + f"(O({methyl}))"),
                (
                    f"o1{suffix}",
                    "O",
                    "O(=P"
                    + "([O-])" * (terminal - 1)
                    + f"(O({methyl}))" * bridges
                    + ")",
                ),
                (
                    f"o1{suffix}",
                    "O",
                    "[O-](P(=O)"
                    + "([O-])" * (terminal - 2)
                    + f"(O({methyl}))" * bridges
                    + ")",
                ),
                (f"o2{suffix}", "O", f"O({p})({methyl})"),
                (f"c4{suffix}", "C", f"C(O({p}))(H)(H)(H)"),
                (f"h1{suffix}", "H", f"H(C(O({p}))(H)(H))"),
            ]
        )
    kinds = [kind + suffix for suffix in MODELS for kind, *_ in KINDS]
    text = text.replace("(?", "(?\n" + "".join(f"  ({t})\n" for t in kinds), 1)
    return text.replace(
        marker,
        "".join(
            f"{18500 + i}\t{t}\t{e}\t-\t-\t0\t{p}\n"
            for i, (t, e, p) in enumerate(rules)
        )
        + marker,
    )


def parameters(text):
    tables = {k: [] for k in ("MASS", "EQUIVALENCE", "NONBOND", "INCREMENT")}
    for suffix, (first, bridges, net) in MODELS.items():
        q = [SOURCE_ROWS[first + i][0] for i in range(5)]
        terminals = 4 - bridges
        if (
            abs(q[0] + terminals * q[1] + bridges * (q[2] + q[3] + 3 * q[4]) - net)
            > 1e-10
        ):
            raise ValueError("Source identity charge mismatch")
        co = q[3] + 3 * q[4]
        op = q[2] + co
        po = (q[0] + bridges * op) / terminals
        tables["INCREMENT"].extend(
            [
                f"c4{suffix} h1{suffix} {-q[4]:.12g} {q[4]:.12g}",
                f"c4{suffix} o2{suffix} {co:.12g} {-co:.12g}",
                f"o2{suffix} p4{suffix} {op:.12g} {-op:.12g}",
                f"o1{suffix} p4{suffix} {q[1]:.12g} {po:.12g}",
            ]
        )
        for offset, (kind, element, mass, valence, bonded) in enumerate(KINDS):
            typ = kind + suffix
            _, sigma, epsilon = SOURCE_ROWS[first + offset]
            tables["MASS"].append(
                f"{typ} {mass} {element} {valence} 0 {first + offset} AA source phosphate {suffix}"
            )
            tables["EQUIVALENCE"].append(
                f"{typ} {typ} {typ} {bonded} {bonded} {bonded} {bonded}"
            )
            tables["NONBOND"].append(f"{typ} {typ} {sigma} {epsilon}")
    for section, rows in tables.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"Unexpected {section}")
        text = text.replace(
            marker, "".join("\t".join(r.split()) + "\n" for r in rows) + marker
        )
    return text


EDITS = {"top": typing, "prm": parameters}
EVIDENCE = {
    "model_status": "source_reconstruction_assignment_only",
    "source": "BOSS AA rows 440–444 Me2PO4-, 445–449 MeOPO3--; UA rows 393–396 explicitly excluded",
    "source_sha256": SOURCE_SHA256,
    "chemical_scope": "COP(=O)([O-])OC and COP(=O)([O-])[O-], including disconnected salts only",
    "exclusions": "No neutral phosphate ester, protonated phosphate, ethyl/aryl substitution, covalent polymer transfer, metal coordination or PCFF conversion",
    "bonded_basis": "Native p4/o1a/o2/c4/h1, no missing bonded terms inferred",
    "physical_validation": "Ionic bulk, solvation and ion pairing unqualified; inherited research limitations apply",
}
