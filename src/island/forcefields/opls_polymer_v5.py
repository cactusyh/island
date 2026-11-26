"""Source-bound saturated aliphatic nitriles, layered on the OPLS v4 profile.

The native nitrile increments are not charge-conserving outside acetonitrile.
Rows 753--759 of the pinned BOSS asset specify the complete local charge/LJ
model. Bonded aliases use the existing nitrile and saturated-carbon classes;
no missing bonded coefficients are synthesized.
"""

from . import opls_polymer_v4 as v4


def typing(template):
    template = v4.typing(template)
    saturated = "C(~*)(~*)(~*)"
    patterns = []
    for carbons in range(4):
        tails = f"({saturated})" * carbons + "(H)" * (3 - carbons)
        patterns.extend(
            [
                ("c4an", "C", f"C(C(#N)){tails}"),
                ("c2nr", "C", f"C(C{tails})(#N)"),
            ]
        )
        if carbons < 3:
            hydrogen_tails = f"({saturated})" * carbons + "(H)" * (2 - carbons)
            patterns.append(("h1cn", "H", f"H(C(C(#N)){hydrogen_tails})"))
    # Require saturated carbon/H substituents on alpha C. Benzyl, conjugated,
    # heteroatom-substituted and geminal dinitrile sites need distinct models.
    template = template.replace("(?", "(?\n  (c2nr)\n  (c4an)", 1)
    rules = "".join(
        f"{4000 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rules + "ITEM\tEND\t# RULES")


ADDITIONS = {
    "MASS": "c2nr\t12.011\tC\t2\t0\t754\tAliphatic nitrile carbon, BOSS row 754\n",
    "EQUIVALENCE": "c2nr\tc2nr\tc2nr\tc2n\tc2n\tc2n\tc2n\n",
    "NONBOND": "c2nr\tc2nr\t3.3\t0.066\n",
    "INCREMENT": (
        "c2nr\tn1\t0.56\t-0.56\nc2nr\tc4an\t-0.10\t0.10\nc4an\th1cn\t-0.06\t0.06\n"
    ),
}


def parameters(text):
    text = v4.parameters(text)
    for section, rows in ADDITIONS.items():
        marker = "ITEM\tEND\t# " + section
        if text.count(marker) != 1:
            raise ValueError(f"OPLS source section changed: {section}")
        text = text.replace(marker, rows + marker)
    return text


def source_evidence(source):
    evidence = v4.source_evidence(source)
    rows = {}
    for line in (source / evidence["asset"]).read_text().splitlines():
        columns = line.split()
        if (
            len(columns) >= 6
            and columns[0].isdigit()
            and columns[1].isdigit()
            and 753 <= int(columns[0]) <= 759
        ):
            rows[columns[0]] = line
    if set(map(int, rows)) != set(range(753, 760)):
        raise ValueError("OPLS nitrile source atom rows are incomplete")
    evidence["atom_rows"].update(rows)
    evidence["derivation"].update(
        nitrile_N="-0.56 (753)",
        nitrile_C="0.56 - 0.10 = 0.46 (754)",
        nitrile_alpha_C="0.10 - 0.06 * hydrogen_count (755-758); sigma=3.3, epsilon=0.066",
        nitrile_alpha_H="q=0.06, sigma=2.5, epsilon=0.015 (759)",
    )
    return evidence
