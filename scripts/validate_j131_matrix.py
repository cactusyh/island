"""Replay shared packed polymers and frozen reaction graphs across four native fields."""

import argparse
import json
import os
from hashlib import sha256
from pathlib import Path

import numpy as np
from rdkit import Chem

from island.analysis.equilibration import EquilibrationPolicy, series
from island.epoxy import gaff, parameters
from island.epoxy.chemistry import react
from island.epoxy.cure import CureConfig, mixture
from island.epoxy.network import statistics
from island.epoxy.validation import evaluate
from island.forcefields.emc_profiles import install
from island.workflows.recipe import _assign, _pack_chains, digest, write_json
from island.workflows.recipe_config import PolymerRecipe, RecipeMD
from island.workflows.recipe_md import run_segment

ARCHITECTURES = {
    "homopolymer": "pe-gaff2",
    "block": "block-pcff",
    "branched": "branched-opls",
}
PROFILES = {"opls": "opls-polymer-research-j131", "pcff": "pcff-polymer-v2"}
FIXTURES = Path(__file__).resolve().parents[1] / "docs/evidence/phase_4j131/network"


def network(name):
    fixture = json.loads((FIXTURES / (name + ".json")).read_text())
    coords = FIXTURES / (name + ".npz")
    if digest(coords) != fixture["coordinates_sha256"]:
        raise ValueError("Reaction snapshot checksum mismatch")
    with np.load(coords, allow_pickle=False) as state:
        xyz, box = state["xyz"], state["box"]
    cfg = CureConfig(**fixture["config"])
    _, mol = mixture(cfg)
    for event in fixture["events"]:
        mol = react(mol, [cfg.template.event(event)], cfg.template)
    stat = statistics(mol, xyz, box, cfg.dgeba, cfg.hardener_count, cfg.template)
    for k in (
        "crosslinks",
        "epoxy_conversion",
        "winding_rank",
        "largest_component_atom_fraction",
        "monomer_cycle_rank",
    ):
        if stat[k] != fixture["statistics"][k]:
            raise ValueError(f"Reaction snapshot mismatch in {k}")
    return cfg, mol, xyz, box, stat


def direct_radonpy(mol, family, report):
    from radonpy.core import calc
    from radonpy.ff import gaff, gaff2

    native = Chem.Mol(mol)
    Chem.SanitizeMol(native)
    cls = {"gaff": gaff.GAFF, "gaff2": gaff2.GAFF2}[family]
    if not cls().ff_assign(native) or not calc.assign_charges(
        native, charge="gasteiger"
    ):
        raise ValueError("Direct RadonPy assignment failed")
    types = [a.GetProp("ff_type") for a in native.GetAtoms()]
    charges = [a.GetDoubleProp("AtomicCharge") for a in native.GetAtoms()]
    error = float(np.max(np.abs(np.array(charges) - report["charges"])))
    if types != report["atom_types"] or error > 1e-8:
        raise ValueError("Direct RadonPy type/charge mismatch")
    return {"matching_atom_types": len(types), "maximum_charge_difference_e": error}


def dynamics(work, data, params, md, lmp):
    _, _, force, energy = evaluate(work / "initial", data, params, lmp)
    if not np.isfinite(force).all() or not np.isfinite(energy).all():
        raise ValueError("Nonfinite energy or force")
    stages = {}
    source = work / "initial"
    for ensemble in ("nvt", "npt"):
        dest = work / ensemble
        dest.mkdir()
        stages[ensemble] = run_segment(
            source, dest, md, 100, ensemble, 173, lmp, restart=ensemble == "npt"
        )
        source = dest
    sample = np.loadtxt(source / "thermo.dat")
    return {
        "energy_components_kcal_mol": energy.tolist(),
        "max_abs_force_kcal_mol_A": float(np.abs(force).max()),
        "segments": stages,
        "density_diagnostic": series(sample[:, 4], EquilibrationPolicy()),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    lmp = os.environ["ISLAND_ASSIGNMENT_LAMMPS"]
    md = RecipeMD(timestep_fs=0.5, sample_every=5, segment_steps=100)
    fields = {}
    for family, profile in PROFILES.items():
        fields[family] = out / profile
        install(profile, fields[family])
    libs = {}
    results = []
    for arch in (*ARCHITECTURES, "finite", "winding"):
        if arch in ARCHITECTURES:
            recipe = json.loads(
                (Path("examples/recipes") / (ARCHITECTURES[arch] + ".json")).read_text()
            )
            packed = out / arch / "packing"
            packed.mkdir(parents=True)
            _pack_chains(
                PolymerRecipe.from_dict(recipe), packed, os.environ["ISLAND_PACKMOL"]
            )
            (mol,) = Chem.JSONToMols((packed / "molecule.json").read_text())
            graph_sha = digest(packed / "molecule.json")
            coords_sha = digest(packed / "coordinates.npz")
            stat = None
        else:
            cfg, mol, xyz, box, stat = network(arch)
            graph_sha = sha256(Chem.MolToSmiles(mol).encode()).hexdigest()
            coords_sha = digest(FIXTURES / (arch + ".npz"))
        for family in ("gaff", "gaff2", "opls", "pcff"):
            work = out / arch / family
            work.mkdir(parents=True)
            row = {
                "architecture": arch,
                "family": family,
                "graph_sha256": graph_sha,
                "coordinates_sha256": coords_sha,
                "atoms": mol.GetNumAtoms(),
                "network_statistics": stat,
            }
            if arch in ARCHITECTURES:
                recipe["forcefield"] = {
                    "name": family,
                    **(
                        {"profile": PROFILES[family]}
                        if family in fields
                        else {"charge": "gasteiger"}
                    ),
                }
                _assign(
                    PolymerRecipe.from_dict(recipe), packed, work, fields.get(family)
                )
                report = json.loads((work / "assignment.json").read_text())
                data, params = (
                    (work / f).read_text() for f in ("system.data", "system.params")
                )
            else:
                if family not in libs:
                    libdir = out / ("library-" + family)
                    libs[family] = (
                        parameters.compile_library(
                            libdir,
                            field="opls/2024/opls-aa" if family == "opls" else family,
                            field_dir=fields[family],
                        )
                        if family in fields
                        else gaff.compile_library(libdir, family, cfg)
                    )
                lib = libs[family]
                if family in fields:
                    atoms, terms = parameters.assign_network(mol, lib)
                    data = parameters.data_text(
                        atoms,
                        terms,
                        lib["counts"],
                        xyz,
                        box,
                        [a.GetIntProp("monomer") + 1 for a in mol.GetAtoms()],
                    )
                    params = lib["parameters"]
                    report = {"field_sha256": lib["field_sha256"]}
                else:
                    data, params, report = gaff.parameterize(mol, lib, xyz, box)
            row["field_sha256"] = report["field_sha256"]
            if family not in fields:
                row["radonpy_reference"] = direct_radonpy(mol, family, report)
            row.update(dynamics(work, data, params, md, lmp))
            results.append(row)
            write_json(out / "matrix.json", results)
            print(arch, family, flush=True)


if __name__ == "__main__":
    main()
