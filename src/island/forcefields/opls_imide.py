"""OPLS-compatible neutral succinimide, phthalimide and diacylimide models."""

from . import opls_nitrile_fit as parent
from ._imide_planarity import MARKER

PROFILE = "opls-imide-research-v1"
# In e: C(O)<-O, C(O)<-N, C(O)<-acyl carbon, N-substituent<-N.
# Equal weight per reference molecule. Four decimal places match the EMC exporter.
SCAFFOLD = {"s": -0.0515, "p": -0.0791, "d": -0.0436}
SUBSTITUENT = {"m": 0.1934, "a": 0.1045, "h": 0.3380}
INCREMENTS = {
    s + r: (0.4939, 0.0317, acyl, sub)
    for s, acyl in SCAFFOLD.items()
    for r, sub in SUBSTITUENT.items()
    if r != "h" or s == "p"
}

# Transfer the acyl C-N conjugation term from the explicit OPLS amide row.
TORSIONS = {
    "c3a c3o n3amI c3o": "2.3 1 0 6.089 2 0",
    "c3a c3o n3amI c4": "2.3 1 0 6.089 2 0",
}


def typing(template):
    template = parent.typing(template)
    fused = "^5:c(^5:c)(^5C(=O)(^5N))"
    rules = [("c3a", "C", f"^6c({fused})({fused})(H)")]
    priority = []
    for model in INCREMENTS:
        scaffold, substituent = model
        ring = "" if scaffold == "d" else "^5"
        alpha = {"s": "^5C(~*)(~*)(~*)", "p": "^5c", "d": "C(~*)(~*)(~*)"}[scaffold]
        sub = {"m": "C(~*)(~*)(~*)", "a": "^6c", "h": "H"}[substituent]
        co = f"{ring}C(=O)({alpha})"
        n = f"{ring}N({co})({sub})"
        n_full = f"{ring}N({co})({co})({sub})"
        nitrogen, carbon = "ni" + model, "ci" + model
        priority.extend((nitrogen, carbon))
        rules.extend(
            [
                (nitrogen, "N", n_full),
                (carbon, "C", f"{ring}C(=O)({alpha})({n})"),
                ("o1=", "O", f"O(={ring}C({alpha})({n}))"),
            ]
        )
        if substituent == "a":
            rules.append(("c3a", "C", f"^6c(^6:c)(^6:c)({ring}N({co})({co}))"))
        if substituent == "h":
            rules.append(("h1n", "H", f"H({ring}N({co})({co}))"))
        if substituent == "m":
            stem = f"{ring}N({co})({co})"
            for k in range(4):
                tail = "(C)" * k + "(H)" * (3 - k)
                rules.append(("c4", "C", f"C({stem}){tail}"))
                if k < 3:
                    rules.append(
                        ("h1", "H", f"H(C({stem})" + "(C)" * k + "(H)" * (2 - k) + ")")
                    )
    template = template.replace("(?", "(?" + "".join(f"\n  ({t})" for t in priority), 1)
    rows = "".join(
        f"{12000 + i}\t{k}\t{e}\t-\t-\t0\t{pattern}\n"
        for i, (k, e, pattern) in enumerate(rules)
    )
    return template.replace("ITEM\tEND\t# RULES", rows + "ITEM\tEND\t# RULES")


def parameters(text):
    text = parent.parameters(text).replace("\n", "\n" + MARKER + "\n", 1)
    rows = {s: [] for s in ("MASS", "EQUIVALENCE", "NONBOND", "INCREMENT", "TORSION")}
    for model, (oxygen, nc, acyl, sub) in INCREMENTS.items():
        n, c = "ni" + model, "ci" + model
        for kind, element, mass, alias, ref, sigma, eps in [
            (n, "N", 14.0067, "n3am0", 251, 3.25, 0.17),
            (c, "C", 12.011, "c3o", 252, 3.75, 0.105),
        ]:
            rows["MASS"].append([kind, mass, element, 3, 0, ref, "J126 imide " + model])
            rows["EQUIVALENCE"].append(
                [
                    kind,
                    kind,
                    kind,
                    alias,
                    alias,
                    "n3amI" if element == "N" else alias,
                    alias,
                ]
            )
            rows["NONBOND"].append([kind, kind, sigma, eps])
        alpha = "c3a" if model[0] == "p" else "c4"
        substituent = {"a": "c3a", "m": "c4", "h": "h1n"}[model[1]]
        for a, b, q in [
            (c, "o1=", oxygen),
            (c, n, nc),
            (c, alpha, acyl),
            (substituent, n, sub),
        ]:
            rows["INCREMENT"].append([a, b, q, -q])
    for quartet, coeff in TORSIONS.items():
        rows["TORSION"].append(quartet.split() + coeff.split())
    # Copy native N proper terms to a dedicated torsional class. Extensions
    # then affect only the newly typed imide nitrogens.
    for sec in ("TORSION", "TORSION_AUTO"):
        table = text.split(f"ITEM\t{sec}\n", 1)[1].split("ITEM\tEND", 1)[0]
        for line in table.splitlines():
            fields = line.split()
            if "n3am0" in fields[:4]:
                rows.setdefault(sec, []).append(
                    ["n3amI" if x == "n3am0" else x for x in fields]
                )

    for section, records in rows.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"Source section changed: {section}")
        text = text.replace(
            marker, "".join("\t".join(map(str, r)) + "\n" for r in records) + marker
        )
    return text


def source_evidence(source):
    result = parent.source_evidence(source)
    lines = (source / result["asset"]).read_text().splitlines()
    improper_rows = [
        line
        for line in lines
        if line.startswith(("160 ", "161 ")) and "improper torsion" in line
    ]
    if len(improper_rows) != 2 or [float(r.split()[2]) for r in improper_rows] != [
        21.0,
        2.0,
    ]:
        raise ValueError("Imide planarity source changed")
    result["inherited_j125_extension"] = result.pop("research_extension")
    result["research_extension"] = {
        "status": "experimental_qm_fit_not_standard_opls",
        "identity": PROFILE,
        "parent": parent.PROFILE,
        "bond_charge_increments_e": INCREMENTS,
        "proper_transfers": TORSIONS,
        "planarity_source_rows": improper_rows,
        "charge_protocol": "Joint equal-molecule HF/6-31G* gas phase ESP, equivalenced local bond increments, fixed OPLS C-H contributions",
        "bonded_aliases": {"imide nitrogen": "n3am0", "carbonyl carbon": "c3o"},
        "lj_rows": [251, 252, 253],
        "physical_validation": "not_established",
    }
    return result
