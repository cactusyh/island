"""Research-only benzyl ester terminal-atom analogy."""

from .junction_transfers import pcff_benzyl

PARENT = "pcff-vinyl-siloxane-v1"
PROFILE = "pcff-benzyl-ester-research-v1"
EDITS = {"pcff.frc": pcff_benzyl}
EVIDENCE = {
    "model_status": "experimental_analogy_not_standard_pcff",
    "source": "Native PCFF c-c-o_2-c_1 proper and middle-bond/torsion cross term, version 2.1 reference 6",
    "target": "cp-c-o_2-c_1",
    "transfer": "Outer aliphatic C to benzenoid cp; central ester O-alkyl bond unchanged",
    "physical_validation": "unqualified; conformational and liquid validation required",
    "charge_LJ_and_14_model": "unchanged from parent",
}
