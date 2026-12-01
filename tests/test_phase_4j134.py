import pytest

from scripts.fit_j134_esters import check_design
from scripts.prepare_j134_esters import SYSTEMS


def test_fit_requires_complete_design_and_separate_holdout():
    jobs = [
        {
            "name": f"{model}-{seed}",
            "smiles": smiles,
            "torsion": path,
            "angle_deg": angle,
            "method": "b3lyp-d3bj/def2-svp",
            "calculation": "prepared_single_point",
        }
        for model, (smiles, path) in SYSTEMS.items()
        if model != "alkoxy-propionate-holdout"
        for seed in (173, 719)
        for angle in (0, 30, 60)
    ]
    check_design(jobs, True)
    with pytest.raises(ValueError, match="complete frozen"):
        check_design(jobs[:-1], True)
    with pytest.raises(ValueError, match="duplicate"):
        check_design(jobs + jobs[:1], True)
    jobs[0]["calculation"] = "constrained_optimization"
    with pytest.raises(ValueError, match="prepared"):
        check_design(jobs, True)
