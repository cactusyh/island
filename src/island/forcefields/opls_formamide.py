"""Research-only N-aryl formamide terminal-atom analogy."""

from .junction_transfers import opls_formamide

PARENT = "opls-siloxane-research-v1"
PROFILE = "opls-aryl-formamide-research-v1"
EDITS = {"prm": opls_formamide}
EVIDENCE = {
    "model_status": "experimental_analogy_not_standard_opls",
    "source": "Native EMC OPLS c4-n3am0-c3o-h1 and c3a-n3am0-c3o-c4 proper rows",
    "target": "c3a-n3am0-c3o-h1",
    "transfer": "Outer N-alkyl C to aryl C; source aryl/alkyl acetamide uses same coefficients",
    "physical_validation": "unqualified; conjugation and torsional population require validation",
    "charge_LJ_and_14_model": "unchanged from parent",
}
