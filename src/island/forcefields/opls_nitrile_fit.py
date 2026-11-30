"""J125 opt-in QM-calibrated aromatic nitrile bend; not standard OPLS.

This one coefficient is conditional on the unchanged native charge/LJ model
and the inherited experimental terminal proper convention. It is not a new
chemical typing model or evidence of bulk-property accuracy.
"""

from . import opls_nitrile_junction as v2

PROFILE = "opls-nitrile-fit-v1"
K_KCAL_MOL_RAD2 = 27.54867
REFERENCE_COMPARISON_SHA256 = (
    "ac2163fd063456595c6a01411bc33b96207a21413e9f89bb134431d25e748cc7"
)
TARGET = ("c3a", "c2n", "n1")


def typing(template):
    return v2.typing(template)


def parameters(text):
    text = v2.parameters(text)
    old = "\t".join(TARGET) + "\t150\t180\n"
    if text.count(old) != 1:
        raise ValueError("Reference aromatic nitrile angle changed")
    return text.replace(old, "\t".join(TARGET) + f"\t{K_KCAL_MOL_RAD2:.5f}\t180\n")


def source_evidence(source):
    evidence = v2.source_evidence(source)
    previous = evidence["research_extension"]
    evidence["research_extension"] = {
        **previous,
        "identity": PROFILE,
        "parent": previous["identity"],
        "status": "experimental_qm_fit_not_standard_opls",
        "fitted": True,
        "bend_fit": {
            "target": list(TARGET),
            "K_kcal_mol_rad2": K_KCAL_MOL_RAD2,
            "theta0_deg": 180.0,
            "energy_convention": "E=K*(theta-pi)^2, theta in radians, no factor 1/2",
            "method": "B3LYP-D3BJ/def2-SVP same-geometry single points; residual one-parameter least squares on actual QM angles",
            "training": "benzonitrile 5/10 degrees, two azimuths each, four points",
            "holdout": "benzonitrile 20 degrees and all six nonzero methoxybenzonitrile points; inspected during diagnosis, NOT blind",
            "reference_comparison_sha256": REFERENCE_COMPARISON_SHA256,
            "reproduction": "scripts/fit_j125_nitrile.py; docs/evidence/phase_4j125/fit.json",
            "unchanged": "typing, charge, LJ, bonds, other angles, proper/improper, 1-4 scaling and mixing",
        },
        "limitations": "Conditional small-molecule bend calibration only; no new types. Native aromatic nitrile types receive this angle, but untested substitutions/polymers are extrapolations. Inherited aryl-junction analogies remain experimental; no N-substituted imide extension or bulk validation.",
    }
    # Keep v2's exact metadata unchanged when that historical profile is installed.
    evidence["research_extension"]["terminal_nitrile"] = {
        **previous["terminal_nitrile"],
        "rationale": "Retain explicit terminal-axis proper topology and 1-4 paths; the aromatic bend is separately calibrated by J125, not a recovered source angle",
    }
    return evidence
