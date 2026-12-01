"""Native imide export, chemical boundaries and compatibility of historical models."""

from collections import Counter
from itertools import combinations

import numpy as np
import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_graph import _section
from island.forcefields.emc_profiles import install
from island.forcefields.opls_imide import INCREMENTS, PROFILE
from island.forcefields.opls_nitrile_fit import PROFILE as PARENT
from scripts.check_opls_polymer_profile import typed_atoms
from scripts.fit_j126_charges import MODELS, design


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j126-fields")
    for name in (PROFILE, PARENT):
        install(name, root / name)
    return root


def assign(fields, molecule, profile=PROFILE, **options):
    return assign_polymer_parameters(
        molecule, "opls", field_dir=fields / profile, backend_timeout=30, **options
    )


def paths(assignment, section):
    return {
        tuple(
            assignment.site_groups[int(i)][0]
            for i in line.partition("#")[0].split()[2:]
        )
        for line in _section(assignment.data, section).splitlines()
    }


def reversible(path):
    return min(path, path[::-1])


@pytest.mark.parametrize("model", MODELS)
def test_export_complete_reference_model(model, fields):
    mol = Chem.AddHs(Chem.MolFromSmiles(MODELS[model]))
    result = assign(fields, mol)
    atoms = typed_atoms(result)
    fixed, basis = design(mol)
    charges = [atoms[i][1] for i in range(mol.GetNumAtoms())]
    np.testing.assert_allclose(charges, fixed + basis @ INCREMENTS[model], atol=1e-7)
    assert abs(sum(charges)) < 1e-7
    counts = Counter(kind for kind, q in atoms.values())
    assert counts["ni" + model] == 1 and counts["ci" + model] == 2

    # Compare all native bond, angle and proper endpoints to independent
    # enumeration on the RDKit graph (including ring-closing edges).
    neighbors = {
        a.GetIdx(): {n.GetIdx() for n in a.GetNeighbors()} for a in mol.GetAtoms()
    }
    bonds = {(i, j) for i, adj in neighbors.items() for j in adj if i < j}
    angles = {
        (i, j, k)
        for j, adj in neighbors.items()
        for i, k in combinations(sorted(adj), 2)
    }
    propers = {
        reversible((i, j, k, l))
        for j, k in bonds
        for i in neighbors[j] - {k}
        for l in neighbors[k] - {i, j}
    }
    for section, expected in [
        ("Bonds", bonds),
        ("Angles", angles),
        ("Dihedrals", propers),
    ]:
        assert {reversible(path) for path in paths(result, section)} == expected
    for command in (
        "bond_coeff",
        "angle_coeff",
        "dihedral_coeff",
        "pair_coeff",
        "improper_coeff",
    ):
        assert command in result.parameters
    impropers = paths(result, "Impropers")
    assert len(impropers) == 3
    centers = {path[1] for path in impropers}
    assert centers == {
        i for i, (kind, q) in atoms.items() if kind in {"ci" + model, "ni" + model}
    }
    assert all({i, k, l} == neighbors[j] for i, j, k, l in impropers)


@pytest.mark.parametrize(
    "smiles",
    [
        "CN(C=O)C(C)=O",  # formyl acyl group
        "O=C1[NH+](C)C(=O)CC1",  # charged nitrogen
        "CN1C(=O)C=CC1=O",  # maleimide, unsaturated ring
        "CN1C(=O)CCCC1=O",  # six-membered imide
        "O=C1N(c2ccccn2)C(=O)c2ccccc21",  # heteroaryl N substituent
        "FCN1C(=O)CCC1=O",  # non-hydrocarbon N-alkyl neighbor
    ],
)
def test_out_of_domain_imides_fail(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, Chem.MolFromSmiles(smiles))


def test_fused_dp2_with_NH_cap_and_equivalent_ring_representation(fields):
    repeat = "*c1ccc(N2C(=O)c3cc4C(=O)N(*)C(=O)c4cc3C2=O)cc1"
    aromatic = Chem.MolToSmiles(Chem.MolFromSmiles(repeat), canonical=False)
    assert "n" in aromatic
    for spelling in (aromatic, repeat):
        result = assign(fields, spelling, dp=2)
        types = Counter(k for k, q in typed_atoms(result).values())
        assert (types["nipa"], types["niph"]) == (3, 1)
        assert len(paths(result, "Impropers")) == 12
        assert abs(sum(q for k, q in typed_atoms(result).values())) < 1e-7


def test_unchanged_parent_chemistry_and_opt_in(fields):
    mol = Chem.MolFromSmiles("CCOCC")
    parent, extension = (assign(fields, mol, name) for name in (PARENT, PROFILE))
    assert typed_atoms(parent) == typed_atoms(extension)
    assert parent.parameters.replace(
        str(fields / PARENT), "<field>"
    ) == extension.parameters.replace(str(fields / PROFILE), "<field>")
    assert all(
        paths(parent, s) == paths(extension, s)
        for s in ("Bonds", "Angles", "Dihedrals", "Impropers")
    )
    with pytest.raises(ForceFieldError):
        assign(fields, Chem.MolFromSmiles(MODELS["pa"]), PARENT)
    with pytest.raises(ForceFieldError, match="complete final-graph"):
        assign_polymer_parameters(
            "*CC*", "opls", dp=2, emc_mode="repeat", field_dir=fields / PROFILE
        )


def test_archived_joint_esp_fit_reproduces_installed_increments(tmp_path):
    import json
    import tarfile
    from pathlib import Path

    from scripts.fit_j126_charges import joint_fit

    evidence = Path("docs/evidence/phase_4j126")
    with tarfile.open(evidence / "esp.tar.gz") as archive:
        for model in MODELS:
            directory = tmp_path / model
            directory.mkdir()
            for name in ("fit.json", "esp.npz"):
                (directory / name).write_bytes(
                    archive.extractfile(f"{model}/{name}").read()
                )
    fit = joint_fit(tmp_path)
    reference = json.loads((evidence / "charge-fit.json").read_text())
    assert fit["increments"] == reference["increments"]
    assert fit["per_molecule_esp_rmse_au"] == pytest.approx(
        reference["per_molecule_esp_rmse_au"]
    )
    for model, values in INCREMENTS.items():
        keys = ("oxygen", "nitrogen", *model)
        assert tuple(fit["increments"][k] for k in keys) == values
    metadata = tmp_path / "ph/fit.json"
    metadata.write_text((tmp_path / "pa/fit.json").read_text())
    with pytest.raises(ValueError, match="Unexpected ESP reference"):
        joint_fit(tmp_path)
