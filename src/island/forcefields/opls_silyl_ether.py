"""Explicit research calibration for alkyl trimethylsilyl ethers.

Si is restricted to three methyl substituents. Vinyl, aromatic O substituents
and siloxane-backbone Si-O-C junctions require separate complete models.
"""

from math import isfinite

from .opls_fluoro_bridge import copy_proper_rows

PARENT = "opls-source-domains-v1"
PROFILE = "opls-silyl-ether-research-v1"
KIND = "o2tms"
O_INCREMENT = None
COEFFICIENTS = None
TARGETS = (
    ("c4", "si4", KIND, "c4"),
    ("h1", "c4", KIND, "si4"),
    ("c4", "c4", KIND, "si4"),
)


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1 or text.count("(?") != 1:
        raise ValueError("Unexpected parent typing")
    methyl = "C(H)(H)(H)"
    silicon = f"[Si]({methyl})({methyl})({methyl})"
    alkyl = "C(~*)(~*)(~*)"
    rules = []
    for n in range(4):
        tail = f"({alkyl})" * n + "(H)" * (3 - n)
        rules.extend(
            [
                (KIND, "O", f"O({silicon})(C{tail})"),
                ("c4oe", "C", f"C(O({silicon})){tail}"),
                ("si4", "Si", f"{silicon}(O(C{tail}))"),
            ]
        )
        if n < 3:
            htail = f"({alkyl})" * n + "(H)" * (2 - n)
            rules.append(("h1", "H", f"H(C(O({silicon})){htail})"))
    text = text.replace("(?", f"(?\n  ({KIND})", 1)
    return text.replace(
        marker,
        "".join(
            f"{18000 + i}\t{t}\t{e}\t-\t-\t0\t{p}\n"
            for i, (t, e, p) in enumerate(rules)
        )
        + marker,
    )


def with_parameters(text, increment, coefficients):
    if (
        not isfinite(increment)
        or len(coefficients) != 5
        or not all(isfinite(v) for v in coefficients)
    ):
        raise ValueError("Finite O-Si increment and five Fourier coefficients required")
    additions = copy_proper_rows(text, "o2", KIND)
    additions.update(
        {
            "MASS": [
                f"{KIND} 15.9994 O 2 0 177 Alkyl trimethylsilyl ether research oxygen"
            ],
            "EQUIVALENCE": [f"{KIND} o2 {KIND} o2 o2 {KIND} o2"],
            "INCREMENT": [
                f"{KIND} si4 {increment:.6f} {-increment:.6f}",
                f"c4oe {KIND} 0.2 -0.2",
            ],
        }
    )
    # Equivalence columns: nonbond, increment, bond, angle, torsion, improper.
    # O uses the native ether LJ, bond and angle classes. Only listed proper
    # terms are fitted; the diagnostic fixture is never installed as a release.
    additions["TORSION"].extend(
        [
            f"{' '.join(TARGETS[0])} {coefficients[0]:.7f} 3 0",
            f"{' '.join(TARGETS[1])} {coefficients[1]:.7f} 3 0",
            f"{' '.join(TARGETS[2])} "
            + " ".join(f"{v:.7f} {i} 0" for i, v in enumerate(coefficients[2:], 1)),
        ]
    )
    for section, rows in additions.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"Unexpected {section}")
        text = text.replace(
            marker, "".join("\t".join(r.split()) + "\n" for r in rows) + marker
        )
    return text


def parameters(text):
    if O_INCREMENT is None or COEFFICIENTS is None:
        raise ValueError(
            "Silyl ether calibration has not passed independent validation"
        )
    return with_parameters(text, O_INCREMENT, COEFFICIENTS)


EDITS = {"top": typing, "prm": parameters}
EVIDENCE = {
    "model_status": "unqualified_calibration_not_available",
    "chemical_scope": "Alkyl-O-Si(CH3)3 only; no vinyl or siloxane reaction network",
    "physical_validation": "Not qualified; diagnostic fits must pass independent conformer tests before installation",
}
