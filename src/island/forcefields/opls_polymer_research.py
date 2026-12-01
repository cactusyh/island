"""Apply the scoped imide calibration over the fluoro-bridge and aryl-ether field."""

from . import opls_imide_fit

PROFILE = "opls-polymer-research-j131"
PARENT = "opls-cyclic-aryl-ether-v1"


def parameters(text):
    # The N-alkyl succinimide candidate failed both independent relaxed seed scans.
    return opls_imide_fit.parameters(text, models=("dm", "pa"))


EDITS = {"prm": parameters}
EVIDENCE = {
    "additional_calibration": opls_imide_fit.PROFILE,
    "adopted_imide_models": ["dm", "pa"],
    "retained_parent_imide_models": {
        "sm": "J127 ethyl-succinimide relaxed scan RMSE regressed from 0.68 to 3.12 kcal/mol for both tested seeds"
    },
    "physical_validation": "not_established",
}
