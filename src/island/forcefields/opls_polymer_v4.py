"""Scoped OPLS typing and charge extensions from the bundled BOSS source.

This module does not infer missing bonded coefficients. Nitro and N-methyl,
N-phenylacetamide charges are reconstructed from explicit source atom rows;
all bonded terms, mixing and 1-4 conventions remain those of the pinned field.
"""

from hashlib import sha256

SOURCE_SHA256 = "dc9ac69f602f26b9454a1b05fe5bfd4dd8006dc6ff94c38f7a9fc2ec318f311d"


def typing(template):
    # The old generic tertiary-amide rules also match a second acyl carbon.
    # There is no validated tertiary-imide charge model in this profile.
    remove = {308, 309, 310, 311}
    lines = []
    for line in template.splitlines():
        number = line.split("\t")[0]
        if number.isdigit() and int(number) in remove:
            continue
        if number in {139, 250}:
            # N-aryl amine alpha C/H must not override amide alpha C/H.
            line = line.replace("N(^6c)(C)", "N(^6c)(C(~*)(~*)(~*))")
        if number == "59":
            # BSAT's ortho-carbon charge is specific to aryl sulfonate.
            line = line.replace("(^6:c(^6:c)(S))", "(^6:c(^6:c)(S(:O)(:O)(:O)))")
        lines.append(line)
    template = "\n".join(lines) + "\n"
    patterns = []
    saturated = "C(~*)(~*)(~*)"
    for acyl in (saturated, "^6c", "H"):
        patterns.append(("n3am0", "N", f"N(C(=O)({acyl}))({saturated})({saturated})"))
        nitrogen = f"N(C(=O)({acyl}))(^6c)"
        patterns.append(("n3am0", "N", f"{nitrogen}({saturated})"))
        for tails in ("(H)(H)(H)", "(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
            patterns.append(("c4", "C", f"C({nitrogen}){tails}"))
        for tails in ("(H)(H)", "(C)(H)", "(C)(C)"):
            patterns.append(("h1", "H", f"H(C({nitrogen}){tails})"))
    # Native ether classes, with explicit EMC ring labels. These patterns do
    # not turn fluorinated carbons or acetal carbons into ordinary ether C.
    for ring in (5, 6, 7, 8):
        for tails in ("(H)(H)", "(C)(H)"):
            patterns.append(("c4oe", "C", f"^{ring}C(^{ring}C)(^{ring}O){tails}"))
        patterns.append(
            (
                "o2e",
                "O",
                f"^{ring}O(^{ring}C(~*)(~*)(~*))(^{ring}C(~*)(~*)(~*))",
            )
        )
    # Native aryl-S classes should not require unsubstituted ortho positions.
    # Diaryl sulfide lacks an independently supported S angle and is omitted.
    for sulfur in (
        "S(C)",
        "S(^6c)(=O)",
        "S(^6c)(=O)(=O)",
        "S(C)(=O)",
        "S(C)(=O)(=O)",
    ):
        patterns.append(("c3a", "C", f"^6c(^6:c)(^6:c)({sulfur})"))
    patterns.append(("c3=", "C", "C(=C)(C)(C)"))
    # Nitro resonance spelling is charged but the functional group is neutral.
    # Require a C-N bond; nitrate esters, nitrites and nitronates are excluded.
    for carbon in (saturated, "^6c"):
        patterns.extend(
            [
                ("n3o2", "N", f"[N+]({carbon})(=O)([O-])"),
                ("o1n1", "O", f"O(=[N+]({carbon})([O-]))"),
                ("o1n1", "O", f"[O-]([N+]({carbon})(=O))"),
            ]
        )
    patterns.append(("c3a", "C", "^6c(^6:c)(^6:c)([N+](=O)([O-]))"))
    for tails in ("(H)(H)(H)", "(C)(H)(H)", "(C)(C)(H)", "(C)(C)(C)"):
        patterns.append(("c4", "C", f"C([N+](=O)([O-])){tails}"))
    for tails in ("(H)(H)", "(C)(H)", "(C)(C)"):
        patterns.append(("h1no", "H", f"H(C([N+](=O)([O-])){tails})"))
    template = template.replace("  (h1n3)", "  (h1no)\n  (h1n3)")
    rules = "".join(
        f"{3000 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rules + "ITEM\tEND\t# RULES")


ADDITIONS = {
    "MASS": "h1no\t1.0079\tH\t1\t0\t763\tNitro alpha hydrogen, BOSS row 763\n",
    "EQUIVALENCE": "h1no\th1no\th1no\th1\th1\th1\th1\n",
    "NONBOND": "h1no\th1no\t2.5\t0.015\n",
    "INCREMENT": (
        "c3a\tn3am0\t-0.045\t0.045\n"
        "c3a\tn3o2\t0.09\t-0.09\n"
        "c4\tn3o2\t0.2\t-0.2\n"
        "n3o2\to1n1\t0.37\t-0.37\n"
        "c4\th1no\t-0.06\t0.06\n"
    ),
}


def parameters(text):
    for section, rows in ADDITIONS.items():
        marker = "ITEM\tEND\t# " + section
        if text.count(marker) != 1:
            raise ValueError(f"OPLS source section changed: {section}")
        text = text.replace(marker, rows + marker)
    return text


def source_evidence(source):
    """Pin the additional raw asset, retaining the exact relevant atom rows."""
    path = source / "opls/2024/src/oplsaa.par"
    raw = path.read_bytes()
    expected = SOURCE_SHA256
    if sha256(raw).hexdigest() != expected:
        raise ValueError("OPLS raw source differs from the validated source")
    ids = {
        135,
        140,
        141,
        142,
        143,
        144,
        145,
        146,
        235,
        236,
        239,
        243,
        760,
        761,
        762,
        763,
        764,
        765,
        766,
        767,
        768,
        987,
        988,
    }
    rows = {}
    for line in raw.decode().splitlines():
        columns = line.split()
        if (
            len(columns) >= 6
            and columns[0].isdigit()
            and columns[1].isdigit()
            and int(columns[0]) in ids
        ):
            rows[columns[0]] = line
    if set(map(int, rows)) != ids:
        raise ValueError("OPLS source atom rows are incomplete")
    return {
        "asset": "opls/2024/src/oplsaa.par",
        "sha256": expected,
        "atom_rows": rows,
        "derivation": {
            "aryl_tertiary_amide_N": "-0.07 + 0.045 = -0.025 (987)",
            "aryl_tertiary_amide_ipso_C": "-0.045 (988)",
            "nitro_aryl_N": "2 * 0.37 - 0.09 = 0.65 (767)",
            "nitro_alkyl_N": "2 * 0.37 - 0.20 = 0.54 (760)",
            "nitro_O": "-0.37 (761), both resonance-equivalent O atoms",
            "nitro_alpha_C": "0.20 - 0.06 * hydrogen_count (762,764-766)",
            "nitro_alpha_H": "q=0.06, sigma=2.5, epsilon=0.015 (763)",
        },
        "bonded_terms_changed": False,
    }
