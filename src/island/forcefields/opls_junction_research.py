"""Explicit experimental OPLS-compatible junction transfers, not standard OPLS.

Only two missing typed quartets are added. No automatic nearest-type search,
charge refitting, generic torsion default or cross-force-field substitution.
The outer-atom transfers need independent conformational/property validation.
"""

from . import opls_polymer_v10 as v10

PROFILE = "opls-junction-research-v1"
# EMC bonded aliases, not charge classes. c3oe -> c3o and o2s -> o2.
TRANSFERS = (
    {
        "id": "diaryl_ketone",
        "target": ["c3a", "c3a", "c3o", "c3a"],
        "donor": "206   0.0       0.2       0.0       0.0        CA-CA-C -CT     aryl ketone",
        "coefficients": [0.0, 0.2, 0.0, 0.0],
        "rationale": "Retain aryl-carbonyl V2 when the other carbonyl substituent changes CT to CA; coupled conjugation is not refitted",
    },
    {
        "id": "aryl_benzoate",
        "target": ["c3a", "c3o", "o2", "c3a"],
        "donor": "211   4.000     5.000     0.00      0.0        CA-C -OS-CT     benzoic esters",
        "coefficients": [4.0, 5.0, 0.0, 0.0],
        "rationale": "Retain benzoate C-O coefficients on replacing the O-alkyl substituent with aryl; phenyl acetate has a different V1, so this is an explicit hypothesis",
    },
)


def typing(template):
    return v10.typing(template)


def parameters(text):
    text = v10.parameters(text)
    rows = []
    for transfer in TRANSFERS:
        terms = [
            f"{v:g}\t{n}\t0" for n, v in enumerate(transfer["coefficients"], 1) if v
        ]
        rows.append("\t".join(transfer["target"]) + "\t" + "\t".join(terms))
    marker = "ITEM\tEND\t# TORSION\n"
    if text.count(marker) != 1:
        raise ValueError("OPLS source torsion section changed")
    return text.replace(marker, "\n".join(rows) + "\n" + marker)


def source_evidence(source):
    evidence = v10.source_evidence(source)
    lines = (source / evidence["asset"]).read_text().splitlines()
    for transfer in TRANSFERS:
        if transfer["donor"] not in lines:
            raise ValueError(f"Research donor source changed: {transfer['id']}")
    evidence["bonded_terms_changed"] = True
    evidence["research_extension"] = {
        "identity": PROFILE,
        "status": "experimental_analogy_not_standard_opls",
        "transfers": list(TRANSFERS),
        "charge_LJ_and_14_model": "unchanged_native_EMC_OPLS",
        "fitted": False,
        "physical_validation": "not_established",
        "limitations": "No N-substituted imide, aryl-amide, ionic, heteroaromatic or fluorinated-junction extension",
    }
    return evidence
