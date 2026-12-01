"""Explicit, opt-in terminal-atom analogies; no generic missing-term fallback."""

import re


def pcff_benzyl(text):
    """Transfer the O–alkyl ester proper and every matching class-II cross term.

    Replace only the outer aliphatic C by benzenoid cp. This is an unrefitted
    analogy, not a source PCFF benzyl parameterization. Carbonyl–O terms are
    untouched. Preserve source versions, references and all numerical values.
    """
    donor = ("c", "c", "o_2", "c_1")
    sections = {
        "torsion_3",
        "end_bond-torsion_3",
        "middle_bond-torsion_3",
        "angle-torsion_3",
        "angle-angle-torsion_1",
    }
    active = None
    result, found = [], set()
    for line in text.splitlines(keepends=True):
        if line.startswith("#"):
            active = line[1:].split()[0]
        result.append(line)
        row = line.split()
        if active in sections and tuple(row[2:6]) == donor:
            if active in found:
                raise ValueError(f"Ambiguous PCFF donor in {active}")
            found.add(active)
            row[2] = "cp"
            result.append(" " + " ".join(row) + "\n")
    # Absence is intentional in other cross-term tables. Native EMC retains
    # its usual defaults; do not manufacture zero rows for them.
    if found != {"torsion_3", "middle_bond-torsion_3"}:
        raise ValueError(f"Changed PCFF ester donor sections: {sorted(found)}")
    return "".join(result)


def opls_formamide(text):
    """A single aryl-N-formyl proper from native alkyl-N-formyl coefficients."""
    donor = ["c4", "n3am0", "c3o", "h1", "2.3", "1", "0", "6.089", "2", "0"]
    if sum(line.split() == donor for line in text.splitlines()) != 1:
        raise ValueError("Native N-alkyl formamide torsion changed")
    # Independent aryl/alkyl acetamide rows agree in this source. Retaining
    # those coefficients at formyl H is an explicit transfer hypothesis.
    pattern = r"(?m)^c3a\s+n3am0\s+c3o\s+c4\s+2\.3\s+1\s+0\s+6\.089\s+2\s+0$"
    if not re.search(pattern, text):
        raise ValueError("Native N-aryl acetamide comparison changed")
    marker = "ITEM\tEND\t# TORSION\n"
    if text.count(marker) != 1:
        raise ValueError("Unexpected torsion section")
    return text.replace(
        marker, "c3a\tn3am0\tc3o\th1\t2.3\t1\t0\t6.089\t2\t0\n" + marker
    )
