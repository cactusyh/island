"""Terminal vinyl on a dimethylsiloxy silicon in the hydrosilylation model."""

import re


def typing(text):
    rule = """
type: svy
    template: (>Si(-O)(-C(-H)(-H)(-H))(-C(-H)(-H)(-H))(-C(-H)(=C(-H)(-H))))
end_type
"""
    if text.count("\nprecedence:") != 1 or text.count("(si(sio(sz)))") != 1:
        raise ValueError("Unexpected silicon precedence")
    return text.replace("\nprecedence:", rule + "\nprecedence:").replace(
        "(si(sio(sz)))", "(si(sio(sz)(svy)))"
    )


CARBON_INCREMENT = -0.135242


def parameters(text, increment=CARBON_INCREMENT):
    # Preserve all bonded and automatic equivalences, split only the site
    # identifier used by EMC for lookup of its nonbonded rows and increments.
    for section in (
        "atom_types",
        "equivalence",
        "auto_equivalence",
        "nonbond(9-6)",
        "bond_increments",
    ):
        start = re.search(rf"(?m)^#{re.escape(section)}\s", text).end()
        end = text.index("\n#", start)
        new = []
        for line in text[start:end].splitlines():
            cells = line.split()
            if not cells or not cells[0][0].isdigit():
                continue
            if section == "bond_increments":
                if "sio" not in cells[2:4]:
                    continue
                cells[2:4] = ["svy" if v == "sio" else v for v in cells[2:4]]
            elif cells[2] == "sio":
                cells[2] = "svy"
                if section in ("equivalence", "auto_equivalence"):
                    cells[3] = "svy"
                if section == "auto_equivalence":
                    cells[4] = "svy"
            else:
                continue
            new.append(" " + " ".join(cells))
        if not new:
            raise ValueError(f"No native sio rows in {section}")
        if section == "bond_increments":
            new.append(f" 1.0 4 c=2 svy {increment:.4f} {-increment:.4f}")
            new.append(f" 1.0 4 c= svy {increment:.4f} {-increment:.4f}")
        text = text[:end] + "\n" + "\n".join(new) + "\n" + text[end:]
    return text


PROFILE = "pcff-vinyl-siloxane-v1"
PARENT = "pcff-silyl-ether-v1"
EDITS = {"pcff_templates.dat": typing, "pcff.frc": parameters}
EVIDENCE = {
    "model_status": "research",
    "method": "HF/6-31G* fragment electrostatic potential",
    "vinyl_carbon_increment_e": CARBON_INCREMENT,
    "field_precision_decimals": 4,
}

FIELD_HASHES = {
    "cff/pcff/pcff.frc": "3257db6bcd5a3c8f00ef039387dcd77a70adc2b465192a1bfadbbb1185a93d3d",
    "cff/pcff/pcff_templates.dat": "b4a0113997d2cdbc91253609005526964b60453ff3bb524c928ff08649452678",
}
