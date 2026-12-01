"""Conditional CF3 torsion on neutral benzenoid Ar-C(Ar/H)(CF3)2 bridges."""

from itertools import combinations

PARENT = "opls-imide-research-v1"
PROFILE = "opls-fluoro-bridge-v1"
V3 = -0.31621
KIND = "f1bridge"


def typing(text):
    priority = "(?"
    rules = "ITEM\tEND\t# RULES"
    if text.count(rules) != 1 or priority not in text:
        raise ValueError("Unexpected OPLS template")
    text = text.replace(priority, priority + "\n  (" + KIND + ")", 1)
    rows = []
    for i, tail in enumerate(("^6c", "H")):
        pattern = f"F(C(F)(F)(C(^6c)({tail})(C(F)(F)(F))))"
        # Central sp3 C has a benzenoid neighbor, another CF3 and H/aryl.
        rows.append(f"{12500 + i}\t{KIND}\tF\t-\t-\t0\t{pattern}")
    return text.replace(rules, "\n".join(rows) + "\n" + rules)


def copy_proper_rows(text, parent_type, new_type):
    """Copy every subset of exact parent labels, preserving the source row order."""
    additions = {}
    for section in ("TORSION", "TORSION_AUTO"):
        table = text.split("ITEM\t" + section + "\n", 1)[1].split("ITEM\tEND", 1)[0]
        rows = []
        for line in table.splitlines():
            fields = line.split()
            positions = [i for i, t in enumerate(fields[:4]) if t == parent_type]
            for size in range(1, len(positions) + 1):
                for subset in combinations(positions, size):
                    rows.append(
                        " ".join(
                            new_type if i in subset else t for i, t in enumerate(fields)
                        )
                    )
        additions[section] = rows
    return additions


def fluorine_parameters(text, kind, label, torsion):
    additions = {
        "MASS": [f"{kind} 18.998 F 1 0 164 {label}"],
        "EQUIVALENCE": [f"{kind} f1 f1 f1 f1 {kind} f1"],
    }
    additions.update(copy_proper_rows(text, "f1", kind))
    additions["TORSION"].append(torsion)
    for section, rows in additions.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError("Unexpected OPLS parameter section")
        text = text.replace(
            marker, "".join("\t".join(r.split()) + "\n" for r in rows) + marker
        )
    return text


def parameters(text):
    return fluorine_parameters(
        text, KIND, "J129 bridge CF3 fluorine", f"c3a c4 c4 {KIND} {V3} 3 0"
    )


EDITS = {"top": typing, "prm": parameters}
EVIDENCE = {
    "target": "benzenoid-C(sp3)-C(F)3-F as specified in bridge typing",
    "V3_kcal_mol": V3,
    "physical_validation": "not_established",
}
