"""Scoped graph rules for native aliphatic amines, disulfides and carbonyls.

No numerical parameters or missing-interaction fallbacks are introduced.
"""

PARENT = "opls-methylphosphonate-v1"
PROFILE = "opls-source-domains-v1"


def rules():
    alkyl = "C(~*)(~*)(~*)"
    result = []
    for n in range(4):
        tail = f"({alkyl})" * n + "(H)" * (3 - n)
        result.append(("c4s", "C", f"C(S(S({alkyl}))){tail}"))
    for ring in (5, 6, 7):
        carbon = f"^{ring}C(~*)(~*)(~*)"
        for substituent in ("H", alkyl):
            nitrogen = f"^{ring}N({carbon})({substituent})"
            result.append(
                (
                    "n3h" if substituent == "H" else "n3",
                    "N",
                    f"^{ring}N({carbon})({carbon})({substituent})",
                )
            )
            if substituent == "H":
                result.append(("h1n", "H", f"H(^{ring}N({carbon})({carbon}))"))
            for tail in ("(H)(H)", f"({alkyl})(H)", f"({alkyl})({alkyl})"):
                result.append(("c4n", "C", f"^{ring}C({nitrogen})({carbon}){tail}"))
            for tail in ("H", alkyl):
                result.append(
                    ("h1cn", "H", f"H(^{ring}C({nitrogen})({carbon})({tail}))")
                )
        nitrogen = f"^{ring}N({carbon})({carbon})"
        for n in range(4):
            tail = f"({alkyl})" * n + "(H)" * (3 - n)
            result.append(("c4n", "C", f"C({nitrogen}){tail}"))
            if n < 3:
                tail = f"({alkyl})" * n + "(H)" * (2 - n)
                result.append(("h1cn", "H", f"H(C({nitrogen}){tail})"))
        # Native carbonyl classes with saturated carbocyclic acyl substituents.
        # The carbonyl is exocyclic; lactams/lactones are not matched here.
        for other in (alkyl, carbon):
            result.append(("c3o", "C", f"C({carbon})({other})(=O)"))
        result.append(("c3oe", "C", f"C({carbon})(=O)(O({alkyl}))"))
        result.append(("o2s", "O", f"O(C({carbon})(=O))({alkyl})"))
    return result


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1:
        raise ValueError("Unexpected OPLS rule table")
    return text.replace(
        marker,
        "".join(
            f"{17500 + i}\t{t}\t{e}\t-\t-\t0\t{pattern}\n"
            for i, (t, e, pattern) in enumerate(rules())
        )
        + marker,
    )


EDITS = {"top": typing}
EVIDENCE = {
    "model_status": "native_class_typing_transfer_not_bulk_qualified",
    "source": "Pinned EMC OPLS native DMDS, MEAN/DMAN/TMAN, EACE and ketone classes; numerical tables unchanged",
    "chemical_scope": "Saturated alkyl disulfide alpha carbons; neutral 5/6/7-membered saturated cyclic amines with alkyl/H N substituent; exocyclic ketones/alkyl esters on saturated carbocycles",
    "exclusions": "No aromatic amine, lactam, ionic N, diaryl sulfide, P=O or fluorinated ether inference; uncovered bonded interactions still fail",
    "physical_validation": "Source-class transfer; assignment and short MD do not qualify cyclic conformations or condensed-phase properties",
}
