"""Explicit zero proper for a terminal linear aromatic nitrile, not a fallback.

BOSS tabulates zero proper torsions for aliphatic terminal nitriles. The native
aromatic nitrile already has its distinct charges/LJ and linear bending term,
but the strict EMC exporter requires an explicit CA-CA-CZ-NZ proper record.
This profile extends that terminal-axis convention to this ONE missing quartet.
At finite bends this is an approximation; it is not an aromatic source row,
not an isonitrile parameter and not independent physical validation.
"""

from hashlib import sha256

from . import opls_junction_research as v1

PROFILE = "opls-junction-research-v2"
TARGET = ("c3a", "c3a", "c2n", "n1")
DONOR = "242   0.0       0.0       0.0       0.0        ??-CT-CZ-NZ     nitriles"
SB_ASSET = "opls/2024/src/oplsaa.sb"
SB_SHA256 = "9bcb1b73c1cc28983063406c6f8be921971ebbe5e24adf00dfa365afcffa6c49"


def typing(template):
    return v1.typing(template)


def parameters(text):
    text = v1.parameters(text)
    marker = "ITEM\tEND\t# TORSION\n"
    if text.count(marker) != 1:
        raise ValueError("OPLS source torsion section changed")
    # Keep a topology record even for zero energy: bonded paths still define
    # 1-4 pair scaling. Do not drop the atoms/bonds/angles or add wildcards.
    return text.replace(marker, "\t".join(TARGET) + "\t0\t1\t0\n" + marker)


def source_evidence(source):
    evidence = v1.source_evidence(source)
    lines = (source / evidence["asset"]).read_text().splitlines()
    if DONOR not in lines:
        raise ValueError("Terminal nitrile source convention changed")
    ids = {260, 261, 262}
    rows = {}
    for line in lines:
        cols = line.split()
        if (
            len(cols) >= 6
            and cols[0].isdigit()
            and cols[1].isdigit()
            and int(cols[0]) in ids
        ):
            rows[cols[0]] = line
    if set(map(int, rows)) != ids:
        raise ValueError("Aromatic nitrile source rows incomplete")
    raw = (source / SB_ASSET).read_bytes()
    if sha256(raw).hexdigest() != SB_SHA256:
        raise ValueError("OPLS bonded source changed")
    bonded = [
        s
        for s in raw.decode().splitlines()
        if s.startswith(("CA-CZ ", "CZ-NZ ", "CA-CZ-NZ "))
    ]
    if len(bonded) != 3:
        raise ValueError("Aromatic nitrile bond/linear angle source incomplete")
    evidence["atom_rows"].update(rows)
    previous = evidence["research_extension"]
    evidence["research_extension"] = {
        **previous,
        "identity": PROFILE,
        "parent": previous["identity"],
        "terminal_nitrile": {
            "target": list(TARGET),
            "coefficients": [0.0, 0.0, 0.0, 0.0],
            "source_convention": DONOR,
            "classification": "explicit_terminal_axis_convention_transfer",
            "exact_aromatic_source_row": False,
            "bonded_source": {"asset": SB_ASSET, "sha256": SB_SHA256, "rows": bonded},
            "rationale": "A strictly linear terminal C#N group has no independent azimuthal coordinate; retain native stretching/bending and 1-4 paths. Finite-angle bending accuracy needs separate validation.",
            "charge_and_LJ": "Unchanged native benzonitrile 260-262; not the aliphatic nitrile model",
            "domain": "Existing c3a-c3a-c2na-n1 typing only; no new heteroaromatic, conjugated, charged or imide types",
        },
        "limitations": "Unfitted research extension. No N-substituted imide or generic missing-term fallback. The two v1 aryl-junction analogies remain experimental.",
    }
    return evidence
