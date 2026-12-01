"""Compare the three reaction stencils to native EMC and replay the J136 periodic endpoint."""

import argparse
import json
import os
from pathlib import Path

from rdkit import Chem

from island.epoxy import parameters
from island.epoxy.chemistry import monomer
from island.epoxy.validation import validate_library
from island.forcefields import opls_epoxy_thiol as model
from island.forcefields.emc_profiles import install
from island.workflows.recipe_config import RecipeMD
from scripts.check_j131_periodicity import translation_error
from scripts.validate_j107 import numerical_check
from scripts.validate_j131_matrix import dynamics
from scripts.validate_j136_thiol import endpoint


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    root = p.parse_args().out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    m = install(model.PROFILE, root / "field")
    cfg, mol, xyz, box, stat, fingerprint = endpoint()
    lib = parameters.compile_library(
        root / "lib",
        field="opls/2024/opls-aa",
        field_dir=root / "field",
        chemistry=cfg.template.name,
    )
    parity = validate_library(root / "lib", root / "parity", lmp)
    gradient = numerical_check(
        monomer("CCSC[C@H](O)COc1ccccc1", 719),
        "opls",
        root / "field",
        root / "gradient",
        lmp,
        gradient_site=5,
        ewald_accuracy=1e-10,
        coulomb_table=False,
    )
    atoms, terms = parameters.assign_network(mol, lib)
    data = parameters.data_text(
        atoms,
        terms,
        lib["counts"],
        xyz,
        box,
        [a.GetIntProp("monomer") + 1 for a in mol.GetAtoms()],
    )
    calibrated_types = {
        int(r[1])
        for line in lib["parameters"].splitlines()
        if (r := line.split())
        and r[0] == "dihedral_coeff"
        and tuple(r[-1].split(","))
        in (("s2", "c4s", "c4", model.KIND), (model.KIND, "c4", "c4s", "s2"))
    }
    paths = []
    for index, sites in terms["Dihedrals"]:
        if index in calibrated_types:
            paths.append(
                tuple(
                    sites
                    if mol.GetAtomWithIdx(sites[0]).GetSymbol() == "S"
                    else sites[::-1]
                )
            )
    target = Chem.MolFromSmarts("[S;X2]-[C;H2]-[C;H1]-[O;H1]")
    expected = sorted(mol.GetSubstructMatches(target))
    if (
        sorted(paths) != expected
        or len(expected) != stat["formed_thioethers"]
        or len(expected) != 8
    ):
        raise ValueError(
            "Each of the eight reaction sites must have its own calibrated S-C-C-O proper"
        )
    row = dynamics(
        root / "network",
        data,
        lib["parameters"],
        RecipeMD(timestep_fs=0.5, sample_every=5, segment_steps=100),
        lmp,
    )
    df, de = translation_error(data, lib["parameters"], box, root / "periodic", lmp)
    result = {
        "translation_max_force_difference": df,
        "translation_max_energy_component_difference": de,
        "field_sha256": m["installed"],
        "atoms": mol.GetNumAtoms(),
        "calibrated_dihedrals": len(paths),
        "calibrated_sites_zero_based": expected,
        "term_counts": {sec: len(v) for sec, v in terms.items()},
        "network_statistics": stat,
        "state_sha256": fingerprint,
        "gradient": gradient,
        "reference_parity": parity,
        "dynamics": row,
    }
    (root / "result.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
