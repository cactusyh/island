"""Keep diagnostic perturbations neutral, scoped and fail-closed."""

import pytest

from scripts.diagnose_j148_silicon import perturb


def hmds():
    data = "Masses\n\n1 12.011\n2 1.0079\n3 15.9994\n4 28.085\n\nAtoms\n\n"
    types = [1] * 6 + [2] * 18 + [3] + [4] * 2
    charges = {1: -0.43, 2: 0.06, 3: -0.44, 4: 0.97}
    data += "\n".join(f"{i} 1 {t} {charges[t]} 0 0 0" for i, t in enumerate(types, 1))
    params = "pair_coeff 1 1 .066 3.5\npair_coeff 2 2 .03 2.5\npair_coeff 3 3 .14 2.9\npair_coeff 4 4 .1 4\n"
    return data, params


def test_diagnostic_scales_keep_charge_neutral_and_only_change_si_o_lj():
    data, params = hmds()
    commands, n = perturb(data, params, (1.05, 1.02, 0.95))
    assert n == 1
    q = {
        int(r[2]): float(r[4])
        for r in map(str.split, commands.splitlines())
        if r[0] == "set"
    }
    assert 6 * q[1] + 18 * q[2] + q[3] + 2 * q[4] == pytest.approx(0, abs=1e-12)
    pairs = [r.split() for r in commands.splitlines() if r.startswith("pair_coeff")]
    assert {r[1] for r in pairs} == {"3", "4"}
    assert list(map(float, pairs[0][3:])) == pytest.approx([0.14 * 0.95, 2.9 * 1.02])


def test_diagnostic_rejects_charge_identity_and_molecule_changes():
    data, params = hmds()
    with pytest.raises(ValueError, match="neutral"):
        perturb(data.replace("-0.44", "-0.4"), params, (1, 1, 1))
    with pytest.raises(ValueError, match="HMDS"):
        perturb(data.replace("25 1 3", "25 2 3"), params, (1, 1, 1))
    with pytest.raises(ValueError, match="diagonal"):
        perturb(data, params + "pair_coeff 1 3 .1 3\n", (1, 1, 1))
    with pytest.raises(ValueError, match="positive"):
        perturb(data, params, (float("nan"), 1, 1))
