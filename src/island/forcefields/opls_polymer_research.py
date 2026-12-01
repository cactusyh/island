"""Apply the scoped imide calibration over the fluoro-bridge and aryl-ether field."""

from . import opls_imide_fit

PROFILE = "opls-polymer-research-j131"
PARENT = "opls-cyclic-aryl-ether-v1"
EDITS = opls_imide_fit.EDITS
EVIDENCE = {
    "additional_calibration": opls_imide_fit.PROFILE,
    "physical_validation": "not_established",
}
