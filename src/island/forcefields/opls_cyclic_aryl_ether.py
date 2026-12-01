"""Recover the native alpha-ether carbon on a 2,3-dihydrobenzofuran ring."""

PROFILE = "opls-cyclic-aryl-ether-v1"
PARENT = "opls-fluoro-bridge-v1"


def typing(text):
    marker = "ITEM\tEND\t# RULES"
    if text.count(marker) != 1:
        raise ValueError("OPLS source rules changed")
    rows = []
    for i, tail in enumerate(("(H)(H)", "(C)(H)", "(^5C)(H)")):
        pattern = f"^5C(^5O(^5c))(^5C){tail}"
        rows.append(f"{12800 + i}\tc4oe\tC\t-\t-\t0\t{pattern}")
    for i, (center, ring_a, ring_b, oxygen, alpha) in enumerate(
        (
            ("^5c", "^5:c", "^6:c", "^5O", "^5C"),
            ("^5c", "^5:c", "^5:c", "^5O", "^5C"),
            ("^6c", "^6:c", "^6:c", "^5O", "^5C"),
        )
    ):
        rows.append(
            f"{12810 + i}\tc3a\tC\t-\t-\t0\t{center}({ring_a})({ring_b})({oxygen}({alpha}))"
        )
    return text.replace(marker, "\n".join(rows) + "\n" + marker)


EDITS = {"top": typing}
EVIDENCE = {
    "transfer": "Native ANIS aromatic-ether and BNME saturated-ether chemistry; explicit five-ring C/O/C environment, H or carbon substituent",
    "numerical_parameters_changed_relative_to_parent": False,
    "physical_validation": "not_established",
}
