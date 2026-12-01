"""Research transfer of the J116 Br site to para-alkoxybromobenzenes."""

from .opls_polymer_v6 import _arm

PROFILE = "opls-para-bromo-aryl-ether-v1"
PARENT = "opls-polymer-research-j131"


def typing(template):
    marker = "ITEM\tEND\t# RULES"
    if template.count(marker) != 1:
        raise ValueError("Unexpected OPLS typing section")
    alkyl = "C(~*)(~*)(~*)"
    rules = []
    # Positions run clockwise from the C-Br ipso carbon. _arm reads each
    # branch outwards, so the second branch traverses positions 5, 4, 3.
    for extra in (None, 1, 2, 4, 5):
        ring = ["H"] * 5
        ring[2] = f"O({alkyl})"
        if extra is not None:
            ring[extra - 1] = alkyl
        center = f"^6c({_arm(ring[:2])})({_arm(ring[2:][::-1])})"
        rules.append(f"{17000 + len(rules)}\tbr1a\tBr\t-\t-\t0\t[Br]({center})\n")
    return template.replace(marker, "".join(rules) + marker)


def depth(parameters):
    marker = "FFDEPTH\t\t6\n"
    if parameters.count(marker) != 1:
        raise ValueError("Unexpected parent typing depth")
    # Para alkoxy carbon's remaining three neighbors are seven shells from Br.
    return parameters.replace(marker, "FFDEPTH\t\t7\n")


EDITS = {"top": typing, "prm": depth}
EVIDENCE = {
    "model_status": "experimental_typing_transfer_assignment_only",
    "transfer_source": "J116 OPLS/BOSS bromobenzene 729/730; unchanged atom-centred Br model",
    "domain": "one Br and one para O-alkyl on an isolated benzene, with at most one additional saturated-carbon substituent",
    "new_numerical_parameters": False,
    "physical_validation": "assignment-only research profile; atom-centred Br fails the independent para-bromoanisole/dimethyl ether axial interaction check (J133)",
}
