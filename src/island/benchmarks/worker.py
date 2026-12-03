"""One bounded benchmark job, with native reference calls and raw diagnostics."""

import importlib.util
import json
import time
from collections import Counter
from hashlib import sha256
from pathlib import Path

from island.benchmarks.panels import digest
from island.workflows.recipe import write_json


def _graph(entry):
    from rdkit import Chem

    from island.forcefields._emc_graph_input import chemical_input
    from island.forcefields.chemical_gaps import input_graph

    graph = input_graph(entry["spec"])
    mol, _, _ = chemical_input(graph)
    mol = Chem.AddHs(mol)
    identity = Chem.RemoveHs(mol)
    for atom in identity.GetAtoms():
        atom.SetAtomMapNum(0)
    canonical = Chem.MolToSmiles(identity, isomericSmiles=True)
    if sha256(canonical.encode()).hexdigest() != entry["chemical_graph_sha256"]:
        raise ValueError("Worker chemical graph differs from frozen panel")
    return graph, mol


def _lammps(assigned, mol, out):
    """Keep native inputs and check exported all-atom charge/count bookkeeping."""
    from rdkit import Chem

    from island.forcefields.emc_graph import _section

    data, params = assigned.data, assigned.parameters
    (out / "system.data").write_text(data)
    (out / "system.params").write_text(params)
    atoms = [line.split() for line in _section(data, "Atoms").splitlines()]
    if len(atoms) != mol.GetNumAtoms():
        raise ValueError("Exported atom count differs from complete graph")
    if (
        abs(sum(float(a[3]) for a in atoms) - Chem.GetFormalCharge(mol))
        > len(atoms) * 5e-5 + 1e-8
    ):
        raise ValueError("Exported charge differs from complete graph")
    return {
        "atoms": len(atoms),
        "type_counts": dict(Counter(a[2] for a in atoms)),
        "data_sha256": sha256(data.encode()).hexdigest(),
        "parameters_sha256": sha256(params.encode()).hexdigest(),
    }


def _failure(error, graph=None):
    from island.forcefields.assignment_diagnostics import assignment_failure

    try:
        return assignment_failure(error, graph)
    except Exception:  # noqa: BLE001 - preserve the primary diagnostic
        return assignment_failure(error)


def _radon_pair(job, entry, config, out):
    from radonpy.core import calc, utils
    from radonpy.ff.gaff import GAFF
    from radonpy.ff.gaff2 import GAFF2
    from rdkit import Chem

    from island.forcefields.models import assignment_model, describe_model
    from island.forcefields.radonpy import assign_radonpy

    graph, mol = _graph(entry)
    outputs = {}
    records = {}
    for arm in ("island", "native_radonpy"):
        started = time.monotonic()
        record = {"assigned": False}
        try:
            if arm == "island":
                assigned = assign_radonpy(mol, config["family"], charge="gasteiger")
                product = assigned.mol
                record["model"] = assignment_model(
                    describe_model(config["family"], charge="gasteiger"), assigned
                )
                if record["model"]["source_sha256"] != config["source_sha256"]:
                    raise ValueError(
                        "Actual RadonPy database differs from frozen source"
                    )
            else:
                product = Chem.Mol(mol)
                engine = {"gaff": GAFF, "gaff2": GAFF2}[config["family"]]()
                if not engine.ff_assign(product, useMDL=True, retryMDL=True):
                    raise ValueError("Native RadonPy parameter assignment failed")
                if not calc.assign_charges(product, charge="gasteiger"):
                    raise ValueError("Native Gasteiger assignment failed")
                record["source_sha256"] = config["source_sha256"]
            outputs[arm] = utils.MolToJSON_dict(product)
            payload = json.dumps(outputs[arm], sort_keys=True, allow_nan=False)
            (out / (arm + "-parameters.json")).write_text(payload + "\n")
            record.update(
                assigned=True,
                parameter_sha256=sha256(payload.encode()).hexdigest(),
                atoms=product.GetNumAtoms(),
            )
        except Exception as exc:  # noqa: BLE001 - retain every benchmark failure
            record["failure"] = _failure(exc, graph)
        record["seconds"] = time.monotonic() - started
        records[arm] = record
        write_json(out / "partial-arms.json", records)
    return {
        "arms": records,
        "comparison": {
            "kind": "same_explicit_graph_native_parameters",
            "parameter_match": outputs["island"] == outputs["native_radonpy"]
            if len(outputs) == 2
            else None,
        },
    }


def _graph_assignment(entry, config, out, timeout, *, field_dir=None):
    from island.forcefields.assignment import assign_polymer_parameters

    graph, mol = _graph(entry)
    options = {}
    if config["family"] in ("gaff", "gaff2"):
        options["charge"] = "gasteiger"
    elif config.get("backend") == "pfpe":
        options["backend"] = "pfpe"
    else:
        options.update(
            field_dir=field_dir or config["field_dir"], backend_timeout=timeout
        )
    assigned = assign_polymer_parameters(graph, config["family"], seed=2026, **options)
    if assigned.model["source_sha256"] != config["source_sha256"]:
        raise ValueError("Actual assigned library differs from frozen model")
    return {"assigned": True, "model": assigned.model, **_lammps(assigned, mol, out)}


def _emc_pair(job, entry, config, out, manifest):
    records = {}
    for arm, chosen in [
        ("island", config),
        ("native_source_graph", manifest["models"]["stock_" + config["family"]]),
    ]:
        work = out / arm
        work.mkdir(exist_ok=True)
        started = time.monotonic()
        try:
            record = _graph_assignment(
                entry, chosen, work, manifest["backend_timeout_seconds"]
            )
        except Exception as exc:  # noqa: BLE001 - retain every benchmark failure
            record = {"assigned": False, "failure": _failure(exc)}
        record["seconds"] = time.monotonic() - started
        records[arm] = record
        write_json(out / "partial-arms.json", records)
    return {
        "arms": records,
        "comparison": {
            "kind": "source_library_on_same_graph_via_island_adapter",
            "parameter_match": None,
        },
    }


def _published_pair(entry, config, out, manifest):
    from rdkit import Chem

    from island.forcefields.assignment import assign_polymer_parameters
    from island.forcefields.emc_graph import _section

    _, expected_mol = _graph(entry)
    expected_charge = 2 * Chem.GetFormalCharge(expected_mol)
    field = entry["published_field"]
    root = Path(manifest["published_emc_root"])
    source = Path(manifest["polyjarvis_builder"])
    spec = importlib.util.spec_from_file_location("pinned_polyjarvis", source)
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    builder.EMC_ROOT = root
    builder.EMC_BIN = root / "bin/emc_linux_x86_64"
    builder.EMC_SETUP = root / "scripts/emc_setup.pl"
    records = {}
    for arm in ("island", "native_polyjarvis"):
        work = out / arm
        work.mkdir(exist_ok=True)
        started = time.monotonic()
        record = {"assigned": False, "raw_success": False}
        try:
            if arm == "island":
                assigned = assign_polymer_parameters(
                    entry["spec"]["psmiles"],
                    field,
                    dp=4,
                    emc_mode="repeat",
                    nchains=2,
                    density=0.9,
                    seed=2026,
                    stereo_policy="polyjarvis",
                    emc_root=root,
                )
                data = assigned.data
                record["model"] = assigned.model
                (work / "system.data").write_text(data)
                (work / "system.params").write_text(assigned.parameters)
            else:
                path = builder.build_cell(
                    entry["spec"]["psmiles"],
                    work,
                    field=field,
                    dp=4,
                    nchains=2,
                    density=0.9,
                    seed=2026,
                )
                data = path.read_text()
            record["raw_success"] = True
            rows = [r.split() for r in _section(data, "Atoms").splitlines()]
            if not rows:
                raise ValueError("Provider emitted no atoms")
            charge = sum(float(r[3]) for r in rows)
            if abs(charge - expected_charge) > len(rows) * 5e-5 + 1e-8:
                raise ValueError("Published output charge differs from declared chains")
            if len({r[1] for r in rows}) != 2:
                raise ValueError(
                    "Published output molecule count differs from two chains"
                )
            if (
                not field.endswith("-ua")
                and len(rows) != 2 * expected_mol.GetNumAtoms()
            ):
                raise ValueError("Published all-atom size differs from declared chains")
            omitted = any(c in entry["spec"]["psmiles"] for c in ("/", "\\"))
            record.update(
                assigned=True,
                atoms=len(rows),
                net_charge=charge,
                stereo_omitted=omitted,
                source_sha256=config["source_sha256"],
                data_sha256=sha256(data.encode()).hexdigest(),
            )
        except Exception as exc:  # noqa: BLE001 - retain every benchmark failure
            record["failure"] = _failure(exc)
        record["seconds"] = time.monotonic() - started
        records[arm] = record
        write_json(out / "partial-arms.json", records)
    return {
        "arms": records,
        "comparison": {
            "kind": "published_repeat_builder_DP4_two_chains_density_0.9",
            "strict_stereo": not any(
                c in entry["spec"]["psmiles"] for c in ("/", "\\")
            ),
            "parameter_match": None,
        },
    }


def execute(manifest, job, out):
    entry = manifest["cases"][job["case_index"]]
    config = manifest["models"][job["model_key"]]
    started = time.monotonic()
    result = {
        "job_id": job["id"],
        "binding_sha256": manifest["binding_sha256"],
        "case_sha256": entry["case_sha256"],
        "panel": entry["panel"],
        "id": entry["id"],
        "input_sha256": entry["input_sha256"],
        "chemical_graph_sha256": entry.get("chemical_graph_sha256"),
        "model_key": job["model_key"],
        "family": config["family"],
        "contract": job["contract"],
        "role": entry["role"],
        "md": "unmeasured",
        "physical_validation": "unmeasured",
    }
    try:
        if entry.get("graph_preparation_error"):
            raise ValueError(entry["graph_preparation_error"])
        if job["contract"] == "radonpy_same_graph":
            record = _radon_pair(job, entry, config, out)
        elif job["contract"] == "emc_source_pair":
            record = _emc_pair(job, entry, config, out, manifest)
        elif job["contract"] == "published_repeat":
            record = _published_pair(entry, config, out, manifest)
        else:
            t = time.monotonic()
            try:
                arm = _graph_assignment(
                    entry, config, out, manifest["backend_timeout_seconds"]
                )
            except Exception as exc:  # noqa: BLE001 - retain every benchmark failure
                arm = {"assigned": False, "failure": _failure(exc)}
            arm["seconds"] = time.monotonic() - t
            record = {
                "arms": {"island": arm},
                "comparison": {
                    "kind": "explicit_model_graph_assignment",
                    "parameter_match": None,
                },
            }
        result.update(record)
    except Exception as exc:  # noqa: BLE001 - retain every benchmark failure
        result["arms"] = {"island": {"assigned": False, "failure": _failure(exc)}}
        result["comparison"] = {"kind": job["contract"], "parameter_match": None}
    result["seconds"] = time.monotonic() - started
    write_json(out / "result.json", {"result": result, "sha256": digest(result)})
    return result
