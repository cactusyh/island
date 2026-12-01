"""Siloxane graph typing on the J137 field, with source-bound PolyJarvis terms."""

PARENT = "opls-epoxy-thiol-v1"
PROFILE = "opls-siloxane-research-v1"
# The added rows are from the pinned PolyJarvis 2024 patch, in native EMC units.
# The existing Si-O-Si angle and C-Si-O-Si proper remain parent source rows.
TABLES = {
    "INCREMENT": ["o2 si4 -0.22 0.22", "o2h si4 -0.18 0.18"],
    "ANGLE": [
        "c4 si4 o2h 60 100",
        "o2 si4 o2h 60 110",
        "o2 si4 h1n 35 110.5",
        "si4 o2h h1o 50 115",
    ],
    "TORSION": [
        "c4 si4 o2h h1o 0 1 0",
        "h1 c4 si4 o2h 0 1 0",
        "o2 si4 o2h h1o 0 1 0",
        "si4 o2 si4 o2h 0 1 0",
        "si4 o2 si4 h1n 0 1 0",
    ],
}


def parameters(text):
    for section, rows in TABLES.items():
        marker = f"ITEM\tEND\t# {section}\n"
        if text.count(marker) != 1:
            raise ValueError(f"Unexpected {section} section")
        text = text.replace(
            marker, "".join("\t".join(row.split()) + "\n" for row in rows) + marker
        )
    return text


def typing(text):
    # Include terminal trimethylsiloxy sites absent from the upstream templates.
    methyl = "C(H)(H)(H)"
    rules = [
        ("si4", "Si", "[Si](~O)(O)(C)(C)"),
        ("si4", "Si", "[Si](~O)(C)(C)(H)"),
        ("o2", "O", "O(~[Si])([Si])"),
        ("o2h", "O", "O([Si])(H)"),
        ("h1o", "H", "H(O([Si]))"),
        ("si4", "Si", f"[Si](O([Si]))({methyl})({methyl})({methyl})"),
        ("si4", "Si", f"[Si](O(H))({methyl})({methyl})({methyl})"),
    ]
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1:
        raise ValueError("Unexpected native typing table")
    return text.replace(
        marker,
        "".join(
            f"{17300 + i}\t{atom}\t{elem}\t-\t-\t0\t{pattern}\n"
            for i, (atom, elem, pattern) in enumerate(rules)
        )
        + marker,
    )


EDITS = {"prm": parameters, "top": typing}
EVIDENCE = {
    "model_status": "research_assignment_and_md_only",
    "source": "PolyJarvis c9fbfcccf617e59a89bda75bc4b166c6426ed4e8 native OPLS additions; terminal trimethylsiloxy rule extended in ISLAND",
    "validation": "J140 gas-phase two-coordinate comparison; no condensed-phase qualification",
}
