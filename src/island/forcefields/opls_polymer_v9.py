"""Source-bound, unsubstituted neutral pyridine; no substituted-ring transfer.

The seven source classes retain the ortho/meta/para charges of BOSS 520--526.
Only an isolated pyridine molecule qualifies. Missing substituent torsions
prevent extending this model to alkylpyridines or pyridyl polymers.
"""

from . import opls_polymer_v8 as v8

# class, element, mass, valence, source row, bonded alias, sigma, epsilon
CLASSES = (
    ("n2py", "N", 14.0067, 2, 520, "n2a6", 3.25, 0.17),
    ("c3py1", "C", 12.011, 3, 521, "c3a", 3.55, 0.07),
    ("c3py2", "C", 12.011, 3, 522, "c3a", 3.55, 0.07),
    ("c3py3", "C", 12.011, 3, 523, "c3a", 3.55, 0.07),
    ("h1py1", "H", 1.0079, 1, 524, "h1a", 2.42, 0.03),
    ("h1py2", "H", 1.0079, 1, 525, "h1a", 2.42, 0.03),
    ("h1py3", "H", 1.0079, 1, 526, "h1a", 2.42, 0.03),
)


def _center(index, *, hydrogen=True):
    def arm(step, count):
        pattern = ""
        for distance in reversed(range(1, count + 1)):
            j = (index + step * distance) % 6
            symbol = "n" if j == 0 else "c"
            next_symbol = "n" if (j + step) % 6 == 0 else "c"
            tail = f"({pattern})" if pattern else f"(^6:{next_symbol})"
            pattern = f"^6:{symbol}" + ("(H)" if j else "") + tail
        return pattern

    center = f"^6{'n' if index == 0 else 'c'}({arm(-1, 2)})({arm(1, 3)})"
    return center + ("(H)" if index and hydrogen else "")


def typing(template):
    template = v8.typing(template)
    template = template.replace(
        "(?", "(?" + "".join(f"\n  ({r[0]})" for r in CLASSES), 1
    )
    kinds = ("n2py", "c3py1", "c3py2", "c3py3", "c3py2", "c3py1")
    patterns = []
    for i, kind in enumerate(kinds):
        patterns.append((kind, "N" if i == 0 else "C", _center(i)))
        if i:
            patterns.append(
                (f"h1py{kind[-1]}", "H", f"H({_center(i, hydrogen=False)})")
            )
    rows = "".join(
        f"{8000 + i}\t{k}\t{e}\t-\t-\t0\t{s}\n" for i, (k, e, s) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rows + "ITEM\tEND\t# RULES")


def parameters(text):
    text = v8.parameters(text)
    additions = {k: "" for k in ("MASS", "EQUIVALENCE", "NONBOND", "INCREMENT")}
    for kind, element, mass, valence, ref, alias, sigma, epsilon in CLASSES:
        additions["MASS"] += (
            f"{kind}\t{mass}\t{element}\t{valence}\t0\t{ref}\tNeutral pyridine, source {ref}\n"
        )
        additions["EQUIVALENCE"] += (
            f"{kind}\t{kind}\t{kind}\t{alias}\t{alias}\t{alias}\t{alias}\n"
        )
        additions["NONBOND"] += f"{kind}\t{kind}\t{sigma}\t{epsilon}\n"
    for a, b, q in (
        ("n2py", "c3py1", -0.339),
        ("c3py1", "c3py2", 0.146),
        ("c3py2", "c3py3", -0.146),
        ("c3py1", "h1py1", -0.012),
        ("c3py2", "h1py2", -0.155),
        ("c3py3", "h1py3", -0.065),
    ):
        additions["INCREMENT"] += f"{a}\t{b}\t{q}\t{-q}\n"
    for section, rows in additions.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"OPLS source section changed: {section}")
        text = text.replace(marker, rows + marker)
    return text


def source_evidence(source):
    evidence = v8.source_evidence(source)
    rows, torsions = {}, []
    for line in (source / evidence["asset"]).read_text().splitlines():
        c = line.split()
        if (
            len(c) >= 6
            and c[0].isdigit()
            and c[1].isdigit()
            and 520 <= int(c[0]) <= 526
        ):
            rows[c[0]] = line
        if line.startswith("165 ") and any(
            pattern in line for pattern in ("??-CA-CA-??", "??-NC-CA-??")
        ):
            torsions.append(line)
    if set(map(int, rows)) != set(range(520, 527)):
        raise ValueError("Pyridine source rows are incomplete")
    if len(torsions) != 2:
        raise ValueError("Pyridine source ring torsions are incomplete")
    evidence["atom_rows"].update(rows)
    evidence["pyridine_torsion_rows"] = torsions
    evidence["derivation"]["pyridine"] = {
        "charge_source": "Tabulated pyridine CHELPG/6-31G* rows 520-526; not CM1A or a new QM calculation",
        "nitrogen": "2*(-0.339)=-0.678",
        "ortho_C": "0.339+0.146-0.012=0.473",
        "meta_C": "-0.146-0.146-0.155=-0.447",
        "para_C": "2*0.146-0.065=0.227",
        "hydrogens": "ortho=0.012, meta=0.155, para=0.065",
        "bonded_aliases": "native CA/NC/HA represented by c3a/n2a6/h1a; no new bonded coefficients",
        "domain": "Unsubstituted neutral isolated pyridine only; no pyridyl polymer or ion model",
    }
    evidence["v9_changes"] = {
        "new_bonded_coefficients": False,
        "physical_validation": "not_established",
    }
    return evidence
