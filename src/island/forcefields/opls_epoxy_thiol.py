"""Scoped secondary alcohol in neutral alkyl thioether/alkyl or aryl ether adducts."""

from math import isfinite

from .opls_fluoro_bridge import copy_proper_rows

PARENT = "opls-para-bromo-aryl-ether-v1"
PROFILE = "opls-epoxy-thiol-v1"
KIND = "o2hbt"


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1 or "(?" not in text:
        raise ValueError("Unexpected native OPLS typing section")
    alkyl = "C(~*)(~*)(~*)"
    thio = f"C(H)(H)(S({alkyl}))"
    rows = []
    for index, tail in enumerate((alkyl, "^6c")):
        ether = f"C(H)(H)(O({tail}))"
        pattern = f"O(H)(C(H)({thio})({ether}))"
        rows.append(f"{17200 + index}\t{KIND}\tO\t-\t-\t0\t{pattern}\n")
    return text.replace("(?", "(?\n  (" + KIND + ")", 1).replace(
        marker, "".join(rows) + marker
    )


def with_coefficients(text, coefficients):
    # Preserve the parent alcohol charge, LJ, bond, angle and improper classes.
    # Only proper dihedrals use the new class.
    if len(coefficients) != 3 or not all(isfinite(v) for v in coefficients):
        raise ValueError("Three finite OPLS Fourier coefficients required")
    additions = copy_proper_rows(text, "o2h", KIND)
    additions["MASS"] = [
        f"{KIND} 15.9994 O 2 0 154 Secondary alcohol at an epoxy-thiol adduct"
    ]
    additions["EQUIVALENCE"] = [f"{KIND} o2h o2h o2h o2h {KIND} o2h"]
    coeff = " ".join(f"{v:.7f} {n} 0" for n, v in enumerate(coefficients, 1))
    additions["TORSION"].append(f"s2 c4 c4 {KIND} {coeff}")
    for section, rows in additions.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"Unexpected native {section} section")
        text = text.replace(
            marker, "".join("\t".join(row.split()) + "\n" for row in rows) + marker
        )
    return text


COEFFICIENTS = (4.2245126, -0.9270907, 1.4692732)
FIELD_HASHES = {
    "opls/2024/opls-aa.define": "ad94996fb33f437053b46c42af192987e435fdfdad14106a37c216805e48a922",
    "opls/2024/opls-aa.prm": "edd50d5963b0399a6dcd07d441aa88fc4930dd0faa0c8b6c370a3dc7ea4df9e8",
    "opls/2024/opls-aa.top": "657fe494dd5ac271e693bc7aebb8aead3845686d679406f615114bce874eedeb",
}


def parameters(text):
    return with_coefficients(text, COEFFICIENTS)


EDITS = {"top": typing, "prm": parameters}
EVIDENCE = {
    "model_status": "research_assignment_and_md_only",
    "V_kcal_mol": list(COEFFICIENTS),
    "reaction_library": "DGEBA/PETMP",
    "target": "alkyl-S-CH2-CH(OH)-CH2-O-(alkyl or benzenoid carbon)",
    "reference": "B3LYP-D3BJ/def2-SVP S-C-C-O scans; J137",
    "physical_validation": "Prepared adduct and ethoxy holdouts regress against the zero-amplitude diagnostic; quantitative torsional populations and bulk properties unqualified",
}
