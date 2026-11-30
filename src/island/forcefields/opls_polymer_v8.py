"""Limited N-H succinimide typing transfer; no N-substituted imide model."""

from . import opls_polymer_v7 as v7


def typing(template):
    template = v7.typing(template)
    # The two alpha carbons are saturated; external groups are H/saturated C.
    # Explicitly inspect both sides, excluding maleimide, phthalimide and
    # heteroatom-substituted alpha carbons rather than relying on later errors.
    saturated = "C(~*)(~*)(~*)"
    alphas = [
        f"^5C(^5C){'(' + saturated + ')' if n else '(H)'}{'(' + saturated + ')' if n == 2 else '(H)'}"
        for n in range(3)
    ]
    patterns = []
    for first in alphas:
        for second in alphas:
            c1, c2 = f"^5C(=O)({first})", f"^5C(=O)({second})"
            nitrogen = f"^5N({c2})(H)"
            patterns.extend(
                [
                    ("n3im1", "N", f"^5N({c1})({c2})(H)"),
                    ("c3oim", "C", f"^5C({first})({nitrogen})(=O)"),
                    ("o1=", "O", f"O(=^5C({first})({nitrogen}))"),
                    ("h1n", "H", f"H(^5N({c1})({c2}))"),
                ]
            )
    rows = "".join(
        f"{7000 + i}\t{kind}\t{element}\t-\t-\t0\t{pattern}\n"
        for i, (kind, element, pattern) in enumerate(patterns)
    )
    return template.replace("ITEM\tEND\t# RULES", rows + "ITEM\tEND\t# RULES")


def parameters(text):
    return v7.parameters(text)


def source_evidence(source):
    evidence = v7.source_evidence(source)
    rows = {}
    for line in (source / evidence["asset"]).read_text().splitlines():
        cols = line.split()
        if (
            len(cols) >= 6
            and cols[0].isdigit()
            and cols[1].isdigit()
            and 251 <= int(cols[0]) <= 259
        ):
            rows[cols[0]] = line
    if set(map(int, rows)) != set(range(251, 260)):
        raise ValueError("Imide source atom rows are incomplete")
    evidence["atom_rows"].update(rows)
    evidence["derivation"]["NH_succinimide"] = (
        "Native IMID increments/types transferred to a saturated five-membered N-H imide. "
        "N=-0.49; H(N)=0.37; C(O)=0.42; O=-0.42; alpha C=0.06-0.06*nH. "
        "No new coefficients; N-substituted, aromatic-fused and unsaturated imides excluded."
    )
    evidence["v8_changes"] = {
        "typing_only": True,
        "scientific_validation": "not_established",
    }
    return evidence
