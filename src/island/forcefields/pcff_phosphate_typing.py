"""Separate neutral P=O/P-O from terminal anionic phosphate oxygen rules.

Only the two localized charged-phosphate templates change; carbon templates,
resonance templates, numerical parameters and phosphorus types are unchanged.
"""

import re

PARENT = "pcff-benzyl-ester-research-v1"
PROFILE = "pcff-phosphate-typing-v1"


def templates(text):
    for pattern, charged_site in (("[>O(=*(-O))]", 3), ("[>O[-*[=O]]]", 1)):
        expression = (
            r"type: o-\n(?:(?!end_type).)*?template: "
            + re.escape(pattern)
            + r"(?:(?!end_type).)*?end_type\n"
        )
        matches = re.findall(expression, text, re.DOTALL)
        if len(matches) != 1 or matches[0].count("allowed_elements: C,P") != 1:
            raise ValueError("Unexpected charged oxygen source template")
        old = matches[0]
        carbon = old.replace("allowed_elements: C,P", "allowed_elements: C")
        phosphorus = old.replace("allowed_elements: C,P", "allowed_elements: P")
        phosphorus = phosphorus.replace(
            "end_type",
            f"  atom_test:{charged_site}\n    formal_charge:-1\n  end_test\nend_type",
        )
        text = text.replace(old, carbon + "\n" + phosphorus)
    return text


EDITS = {"pcff_templates.dat": templates}
EVIDENCE = {
    "model_status": "native_typing_correction_no_new_parameters",
    "source": "Native o- templates explicitly describe charged carboxylate/phosphate; P templates now require terminal O formal charge -1",
    "scope": "Localized P=O/P-O graphs only; carbon and aromatic resonance rules unchanged",
    "effect": "Neutral phosphate and phosphonate oxygen no longer acquire anionic o- type solely from O-P-O connectivity",
    "limitations": "No new phosphorus coverage claimed; p=/o= and other genuine source gaps remain strict failures",
    "physical_validation": "No new physical model; inherited research-profile limitations remain",
}
