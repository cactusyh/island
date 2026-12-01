"""Replay the J102 DGEBA/PETMP endpoint on the same topology and periodic cell."""

import argparse
import io
import json
import os
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from island.epoxy import gaff, parameters
from island.epoxy.chemistry import react
from island.epoxy.cure import CureConfig, mixture
from island.epoxy.network import statistics
from island.exceptions import ForceFieldError
from island.forcefields.assignment import assign_emc_graph
from island.forcefields.assignment_diagnostics import assignment_failure
from island.forcefields.emc_profiles import install
from island.workflows.recipe_config import RecipeMD
from scripts.validate_j131_matrix import direct_radonpy, dynamics

ARCHIVE = (
    Path(__file__).resolve().parents[1] / "docs/evidence/phase_4j102/thiol-example.zip"
)


def endpoint():
    with ZipFile(ARCHIVE) as archive:
        cfg = CureConfig(**json.loads(archive.read("angle-173/config.json"))["config"])
        _, mol = mixture(cfg)
        for i in range(20):
            prefix = f"angle-173/stage-{i:04d}/"
            record = json.loads(archive.read(prefix + "record.json"))
            if record["index"] != i:
                raise ValueError("Stage index mismatch")
            for event in record["events"]:
                mol = react(mol, [cfg.template.event(event)], cfg.template)
        raw = archive.read(prefix + "state.npz")
    with np.load(io.BytesIO(raw)) as state:
        xyz, box = state["xyz"], state["box"]
    measured = statistics(mol, xyz, box, cfg.dgeba, cfg.hardener_count, cfg.template)
    for key in (
        "formed_thioethers",
        "thiol_h_conversion",
        "epoxy_conversion",
        "crosslinks",
        "winding_rank",
    ):
        if measured[key] != record["statistics"][key]:
            raise ValueError(f"Endpoint mismatch: {key}")
    return cfg, mol, xyz, box, measured, sha256(raw).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    cfg, mol, xyz, box, measured, fingerprint = endpoint()
    table = []
    for family in ("gaff", "gaff2", "pcff", "opls"):
        work = a.out / family
        work.mkdir()
        row = {
            "family": family,
            "chemistry": "DGEBA/PETMP",
            "atoms": mol.GetNumAtoms(),
            "network_statistics": measured,
            "state_sha256": fingerprint,
        }
        table.append(row)
        if family in ("gaff", "gaff2"):
            lib = gaff.compile_library(work / "lib", family, cfg)
            data, params, report = gaff.parameterize(mol, lib, xyz, box)
            row["radonpy"] = direct_radonpy(mol, family, report)
        else:
            field = "pcff" if family == "pcff" else "opls/2024/opls-aa"
            install(
                "pcff-polymer-v2"
                if family == "pcff"
                else "opls-para-bromo-aryl-ether-v1",
                work / "field",
            )
            try:
                lib = parameters.compile_library(
                    work / "lib",
                    field=field,
                    field_dir=work / "field",
                    chemistry=cfg.template.name,
                )
            except ValueError as exc:
                if (
                    family != "opls"
                    or str(exc) != "OPLS PETMP requires the opls-epoxy-thiol-v1 parameter files"
                ):
                    raise
                row.update(assigned=False, md=False, diagnostic=str(exc))
                row["reference_models"] = []
                for name, probe in parameters.reference_models(2026, cfg.template):
                    try:
                        native = assign_emc_graph(
                            probe, "opls", field_dir=work / "field"
                        )
                    except ForceFieldError as error:
                        failure = assignment_failure(error, probe)
                        row["reference_models"].append(
                            {
                                "name": name,
                                "assigned": False,
                                "categories": failure["categories"],
                                "parameter_tuples": failure["parameter_tuples"],
                            }
                        )
                    else:
                        row["reference_models"].append(
                            {
                                "name": name,
                                "assigned": True,
                                "field_sha256": native.field_sha256,
                            }
                        )
                continue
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
        md = RecipeMD(timestep_fs=0.5, sample_every=5, segment_steps=100)
        row.update(
            dynamics(work, data, params, md, os.environ["ISLAND_ASSIGNMENT_LAMMPS"])
        )
        row.update(assigned=True, md=True, field_sha256=lib["field_sha256"])
        (a.out / "matrix.json").write_text(json.dumps(table, indent=2) + "\n")
    (a.out / "matrix.json").write_text(json.dumps(table, indent=2) + "\n")


if __name__ == "__main__":
    main()
