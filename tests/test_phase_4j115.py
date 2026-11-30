"""Source models, positional isomers and boundaries for aromatic fluorides."""

import json
import math
from collections import Counter

import pytest
from rdkit import Chem

from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.emc_graph import _section
from island.forcefields.emc_profiles import install
from island.forcefields.opls_polymer_v6 import source_evidence
from island.workflows.recipe_config import RecipeForceField
from scripts.check_opls_polymer_profile import typed_atoms


def fluorobenzenes():
    """Every distinct F/H substitution pattern, generated independently of EMC."""
    cases = {}
    for mask in range(1, 64):
        mol = Chem.RWMol(Chem.MolFromSmiles("c1ccccc1"))
        for i in range(6):
            if mask & (1 << i):
                mol.AddBond(i, mol.AddAtom(Chem.Atom("F")), Chem.BondType.SINGLE)
        Chem.SanitizeMol(mol)
        cases[Chem.MolToSmiles(mol)] = mask.bit_count()
    return sorted(cases.items())


@pytest.fixture(scope="module")
def fields(tmp_path_factory):
    root = tmp_path_factory.mktemp("j115-fields")
    for version in ("v5", "v6"):
        install("opls-polymer-" + version, root / version)
    return root


def assign(fields, mol, version="v6"):
    if isinstance(mol, str):
        mol = Chem.MolFromSmiles(mol)
    return assign_polymer_parameters(
        mol, "opls", field_dir=fields / version, backend_timeout=15
    )


def raw_rows(fields):
    manifest = json.loads((fields / "v6/profile.json").read_text())
    return manifest["additional_source"]


def assert_source_fluorides(fields, mol, result):
    # Count F on each RDKit ring, independently of the native typing patterns.
    atoms = typed_atoms(result)
    rows = raw_rows(fields)["atom_rows"]
    matched = 0
    for ring in mol.GetRingInfo().AtomRings():
        pairs = [
            (i, a.GetIdx())
            for i in ring
            for a in mol.GetAtomWithIdx(i).GetNeighbors()
            if a.GetAtomicNum() == 9
        ]
        if not pairs:
            continue
        carbon_row, fluorine_row = {1: (718, 719), 2: (727, 728), 6: (720, 721)}[
            len(pairs)
        ]
        for c, f in pairs:
            for index, reference in ((c, carbon_row), (f, fluorine_row)):
                q, sigma, epsilon = map(float, rows[str(reference)].split()[3:6])
                kind, charge = atoms[index]
                assert charge == pytest.approx(q, abs=1e-7)
                pair = next(
                    line.split()
                    for line in result.parameters.splitlines()
                    if line.startswith("pair_coeff") and f"# {kind},{kind}" in line
                )
                assert list(map(float, pair[3:5])) == pytest.approx([epsilon, sigma])
            assert atoms[f][0] == f"f1a{len(pairs)}"
            matched += 1
    assert matched
    assert sum(q for _, q in atoms.values()) == pytest.approx(0, abs=1e-6)


@pytest.mark.parametrize("smiles,count", fluorobenzenes())
def test_all_distinct_fluorobenzene_substitution_patterns(fields, smiles, count):
    if count not in (1, 2, 6):
        with pytest.raises(ForceFieldError):
            assign(fields, smiles)
        return
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    result = assign(fields, mol)
    assert_source_fluorides(fields, mol, result)


@pytest.mark.parametrize(
    "smiles",
    [
        "CCc1ccc(F)cc1",
        "CCc1cccc(F)c1",
        "CCc1c(F)cccc1",
        "CCc1cc(F)ccc1F",
        "CCc1c(F)cc(C)cc1",
        "CCc1cc(F)cc(C)c1",
        "Fc1ccc(CCCc2cc(F)ccc2F)cc1",  # 1+2 per ring, not a 3-F model
        "FC(F)(F)c1ccc(F)cc1",  # CF3 fluorines do not count toward aryl F
    ],
)
def test_alkyl_transfer_local_counts_and_atom_order(fields, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    result = assign(fields, mol)
    assert_source_fluorides(fields, mol, result)
    order = list(reversed(range(mol.GetNumAtoms())))
    reordered = assign(fields, Chem.RenumberAtoms(mol, order))
    assert typed_atoms(result) == {
        order[i]: value for i, value in typed_atoms(reordered).items()
    }
    with pytest.raises(ForceFieldError):
        assign(fields, mol, "v5")


@pytest.mark.parametrize(
    "smiles",
    [
        "Fc1ccccn1",
        "Fc1cccc2ccccc12",
        "Fc1ccccc1Cl",
        "Fc1ccccc1Br",
        "Fc1ccc(O)cc1",
        "Fc1ccc(N)cc1",
        "Fc1ccc(C=C)cc1",
        "Fc1ccc(CCCc2cc(F)c(F)c(F)c2)cc1",
    ],
)
def test_unsupported_ring_contexts_remain_errors(fields, smiles):
    with pytest.raises(ForceFieldError):
        assign(fields, smiles)


@pytest.mark.parametrize("smiles", ["Fc1ccccc1F", "CCc1c(F)cccc1"])
def test_new_ring_torsions_reproduce_boss_function(fields, smiles):
    result = assign(fields, smiles)
    reference = raw_rows(fields)["torsion_rows"][0].split()
    v1, v2, v3, v4 = map(float, reference[1:5])
    selected = []
    for line in result.parameters.splitlines():
        if not line.startswith("dihedral_coeff"):
            continue
        command, comment = line.split("#")
        kinds = comment.strip().split(",")
        ends = (kinds[0], kinds[-1])
        if (
            kinds[1:3] == ["c3a", "c3a"]
            and any(t.startswith("f1a") for t in ends)
            and all(t.startswith("f1a") or t == "c4" for t in ends)
        ):
            selected.append(list(map(float, command.split()[2:])))
    assert selected, "The newly supplied F-CA-CA-F/CT term must actually be exercised"
    assert "dihedral_style\tmulti/harmonic" in result.parameters
    for coefficients in selected:
        for angle in (0, 17, 45, 90, 137, 180):
            phi = math.radians(angle)
            actual = sum(k * math.cos(phi) ** n for n, k in enumerate(coefficients))
            expected = 0.5 * (
                v1 * (1 + math.cos(phi))
                + v2 * (1 - math.cos(2 * phi))
                + v3 * (1 + math.cos(3 * phi))
                + v4 * (1 - math.cos(4 * phi))
            )
            assert actual == pytest.approx(expected, abs=1e-10)


@pytest.mark.parametrize(
    "smiles",
    [
        "CC(=O)N(C)c1ccccc1",
        "CC(=O)NCC",
        "CCOC(=O)C",
        "CC1CCOCC1",
        "O=[N+]([O-])c1ccccc1",
        "CC(C)[N+](=O)[O-]",
        "Cc1ccccc1S(=O)(=O)c1ccccc1C",
        "CC=C(C)CC",
        "CCCl",
        "CCC(C#N)CC(C#N)CCC#N",
        "FC(F)(F)c1ccccc1",
    ],
)
def test_prior_models_keep_charges_and_exported_parameters(fields, smiles):
    old, new = (assign(fields, smiles, version) for version in ("v5", "v6"))
    assert typed_atoms(old) == typed_atoms(new)
    assert old.parameters.replace(
        str(fields / "v5"), "<FIELD>"
    ) == new.parameters.replace(str(fields / "v6"), "<FIELD>")


def test_source_binding_sections_and_entry_validation(fields, tmp_path):
    with pytest.raises(FileNotFoundError):
        source_evidence(tmp_path)
    raw = tmp_path / "opls/2024/src/oplsaa.par"
    raw.parent.mkdir(parents=True)
    raw.write_text("unvalidated parameter source\n")
    with pytest.raises(ValueError, match="raw source differs"):
        source_evidence(tmp_path)
    evidence = raw_rows(fields)
    assert evidence["bonded_terms_changed"] is True
    assert evidence["rule_depth"] == {"old": 5, "new": 6}
    old, new = [
        (fields / v / "opls/2024/opls-aa.prm").read_text() for v in ("v5", "v6")
    ]
    for name in ("BOND", "ANGLE", "ANGLE_AUTO", "TORSION_AUTO", "IMPROPER"):
        assert (
            old.split(f"ITEM\t{name}\n")[1].split("ITEM\tEND")[0]
            == new.split(f"ITEM\t{name}\n")[1].split("ITEM\tEND")[0]
        )
    RecipeForceField("opls", profile="opls-polymer-v6")
    with pytest.raises(ValueError, match="Profile must match"):
        RecipeForceField("pcff", profile="opls-polymer-v6")


@pytest.mark.parametrize("cap", [None, "*C"])
def test_psmiles_and_prebuilt_graph_share_fluorine_model(fields, cap):
    from island.builders import build_linear_polymer

    repeat = "*CC(c1ccc(F)cc1)*"
    options = {"dp": 3, "head_end_group": cap, "tail_end_group": cap}
    direct = assign_polymer_parameters(
        repeat, "opls", field_dir=fields / "v6", **options
    )
    graph = build_linear_polymer(repeat, generate_3d=False, **options)
    built = assign_polymer_parameters(graph, "opls", field_dir=fields / "v6")
    assert Counter(typed_atoms(direct).values()) == Counter(typed_atoms(built).values())
    assert (
        sum(
            t == "f1a1" and q == pytest.approx(-0.22)
            for t, q in typed_atoms(direct).values()
        )
        == 3
    )


def test_native_repeat_entry_uses_same_aromatic_fluorine_model(fields):
    # Legacy EMC polymerization has its own cap semantics; compare the ring
    # model, not molecule size or the charge multiset of different end groups.
    result = assign_polymer_parameters(
        "*CC(c1ccc(F)cc1)*",
        "opls",
        dp=3,
        emc_mode="repeat",
        nchains=1,
        density=0.03,
        field_dir=fields / "v6",
    )
    atoms = [line.split() for line in _section(result.data, "Atoms").splitlines()]
    fluorines = [(r[-1], float(r[3])) for r in atoms if r[-1].startswith("f1")]
    assert fluorines == [("f1a1", -0.22)] * 3
    assert sum(float(r[3]) for r in atoms) == pytest.approx(0, abs=1e-6)
