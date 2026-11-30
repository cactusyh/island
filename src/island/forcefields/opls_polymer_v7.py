"""Source-bound monobromobenzenes with H/saturated-carbon ring substituents."""

from itertools import product

from . import opls_polymer_v6 as v6


def typing(template):
    template = v6.typing(template).replace("(?", "(?\n  (br1a)", 1)
    patterns = [("c3a", "C", "^6c(^6:c)(^6:c)([Br])")]
    for rest in product(("H", "C(~*)(~*)(~*)"), repeat=5):
        center = f"^6c({v6._arm(rest[:2])})({v6._arm(rest[2:])})"
        patterns.append(("br1a", "Br", f"[Br]({center})"))
    rows = "".join(
        f"{6000 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rows + "ITEM\tEND\t# RULES")


ADDITIONS = {
    "MASS": "br1a\t79.904\tBr\t1\t0\t730\tBromobenzene bromine\n",
    "EQUIVALENCE": "br1a\tbr1a\tbr1a\tbr1\tbr1\tbr1\tbr1\n",
    "NONBOND": "br1a\tbr1a\t3.47\t0.47\n",
    "INCREMENT": "c3a\tbr1a\t0.2\t-0.2\n",
    # Source 165 ??-CA-CA-??; explicit instance for an ortho alkyl substituent.
    "TORSION": "br1\tc3a\tc3a\tc4\t7.25\t2\t0\n",
}


def parameters(text):
    text = v6.parameters(text)
    for section, rows in ADDITIONS.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"OPLS source section changed: {section}")
        text = text.replace(marker, rows + marker)
    return text


def source_evidence(source):
    evidence = v6.source_evidence(source)
    rows = {}
    for line in (source / evidence["asset"]).read_text().splitlines():
        columns = line.split()
        if len(columns) >= 6 and columns[:2] in (["729", "06"], ["730", "35"]):
            rows[columns[0]] = line
    if set(rows) != {"729", "730"}:
        raise ValueError("OPLS bromobenzene source rows are incomplete")
    evidence["atom_rows"].update(rows)
    evidence["derivation"].update(
        bromobenzene="C/Br: +0.2/-0.2; source 729/730; Br sigma=3.47 epsilon=0.47",
        bromobenzene_transfer="one Br per isolated benzene; other substituents H or saturated C",
        bromobenzene_junction="165: V2=7.25; explicit Br-CA-CA-CT instance",
    )
    evidence["added_bonded_terms"].append("Br-CA-CA-CT")
    return evidence
