"""Build periodic polymer systems and run native MD from one JSON recipe."""

import argparse
import fcntl
import json
import os
import shutil
from contextlib import contextmanager
from dataclasses import asdict, replace
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4

import numpy as np

from .recipe_config import PolymerRecipe


def write_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    os.replace(temporary, path)


def digest(path):
    with path.open("rb") as handle:
        from hashlib import file_digest

        return file_digest(handle, "sha256").hexdigest()


@contextmanager
def checkpoint(root, name):
    """Commit complete stages atomically and verify every retained artifact on reuse."""
    dest = root / name
    if dest.exists():
        files = json.loads((dest / "checkpoint.json").read_text())
        for relative, expected in files.items():
            if digest(dest / relative) != expected:
                raise ValueError(f"Checkpoint content changed: {name}/{relative}")
        yield dest, True
        return
    with TemporaryDirectory(dir=root, prefix="." + name + "-") as scratch:
        work = Path(scratch) / name
        work.mkdir()
        try:
            yield work, False
            files = {
                p.relative_to(work).as_posix(): digest(p)
                for p in sorted(work.rglob("*"))
                if p.is_file()
            }
            write_json(work / "checkpoint.json", files)
            work.rename(dest)
        except (Exception, KeyboardInterrupt):
            if not work.exists():
                raise
            work.rename(root / f"failed-{name}-{uuid4().hex[:8]}")
            raise


def _build_chain(recipe, out, *, random_coordinates=False, conformer_seed=None):
    from rdkit import Chem

    from island.exceptions import ForceFieldError
    from island.forcefields._emc_graph_input import graph_input
    from island.forcefields.assignment_core.topology import normalize

    if recipe.architecture == "molecule":
        from .material_input import capped_molecule

        graph = capped_molecule(recipe.polymer["smiles"])
    else:
        graph = normalize(recipe.polymer_spec())
    if getattr(graph, "blockers", ()):
        raise ForceFieldError(f"Unresolved input graph: {graph.blockers}")
    seed = recipe.seed if conformer_seed is None else conformer_seed
    if recipe.conformation is not None:
        from island.forcefields.assignment_core.topology import molecule

        from .recipe_conformation import generate

        mol = Chem.Mol(graph) if isinstance(graph, Chem.Mol) else molecule(graph)
        try:
            result, record = generate(
                mol, recipe.conformation, seed, random_coordinates=random_coordinates
            )
        except Exception as exc:
            write_json(
                out / "conformation.json",
                {
                    "status": "failed",
                    "seed": seed,
                    "settings": asdict(recipe.conformation),
                    "error": str(exc),
                    "error_type": type(exc).__name__,
                    "growth_counters": {
                        name: getattr(exc, name, None)
                        for name in ("attempts", "rejected_trials", "rollback_count")
                    },
                },
            )
            raise
        write_json(out / "conformation.json", record)
        write_json(
            out / "chain.json",
            {"smiles": recipe.polymer["smiles"]}
            if isinstance(graph, Chem.Mol)
            else asdict(graph),
        )
        return result
    if random_coordinates:
        from rdkit.Chem import AllChem

        from island.forcefields.assignment_core.topology import molecule

        candidate = Chem.Mol(graph) if isinstance(graph, Chem.Mol) else molecule(graph)
        options = AllChem.ETKDGv3()
        options.randomSeed = seed
        options.useRandomCoords = True
        if AllChem.EmbedMolecule(candidate, options) != 0:
            raise ValueError("Random-coordinate ETKDG failed during packing retry")
        # Reuse the graph adapter's finite-coordinate and stereochemistry checks.
        source = graph_input(candidate, seed)
    else:
        source = graph_input(graph, seed)
    conf = Chem.Conformer(source.mol.GetNumAtoms())
    for i, position in enumerate(source.xyz):
        conf.SetAtomPosition(i, position)
    source.mol.RemoveAllConformers()
    source.mol.AddConformer(conf)
    write_json(
        out / "chain.json",
        {"smiles": recipe.polymer["smiles"]}
        if isinstance(graph, Chem.Mol)
        else asdict(graph),
    )
    return source.mol


def _pack_chains(recipe, out, packmol):
    from .recipe_chains import pack_chains

    return pack_chains(recipe, out, packmol)


def _assign(recipe, packed, out, field_dir):
    from rdkit import Chem

    from island.chemistry import from_rdkit
    from island.core import SimulationBox
    from island.forcefields.assignment import assign_polymer_parameters
    from island.forcefields.radonpy import FAMILIES

    from .recipe_md import radonpy_input
    from .recipe_model import assignment_options

    (mol,) = Chem.JSONToMols((packed / "molecule.json").read_text())
    with np.load(packed / "coordinates.npz") as state:
        xyz, box = state["xyz"], state["box"]
    conf = Chem.Conformer(len(xyz))
    for i, position in enumerate(xyz):
        conf.SetAtomPosition(i, position)
    mol.AddConformer(conf)
    system = from_rdkit(mol).system
    system.box = SimulationBox(*box)
    ff = recipe.forcefield
    options = assignment_options(ff, field_dir, directory=out / "fragments")
    assignment = assign_polymer_parameters(system, ff.name, seed=recipe.seed, **options)
    if ff.name in FAMILIES:
        data, params = radonpy_input(assignment, box)
        charges = [a.GetDoubleProp("AtomicCharge") for a in assignment.mol.GetAtoms()]
        for ids in Chem.GetMolFrags(assignment.mol):
            if (
                abs(
                    sum(charges[i] for i in ids)
                    - sum(
                        assignment.mol.GetAtomWithIdx(i).GetFormalCharge() for i in ids
                    )
                )
                > 1e-4
            ):
                raise ValueError("Assigned charges disagree with a chain formal charge")
        report = {
            "field": assignment.family,
            "engine": assignment.version,
            "field_sha256": {ff.name + ".json": assignment.database_sha256},
            "charge_method": assignment.charge_method,
            "topology_implementation": assignment.topology_implementation,
            "site_groups": {i + 1: [s] for i, s in enumerate(assignment.site_ids)},
            "lj14_scale": assignment.lj14_scale,
            "coulomb14_scale": assignment.coulomb14_scale,
            "atom_types": [a.GetProp("ff_type") for a in assignment.mol.GetAtoms()],
            "charges": charges,
        }
    else:
        data, params = assignment.data, assignment.parameters
        report = asdict(assignment)
        report.pop("data")
        report.pop("parameters")
        report["charge_method"] = getattr(
            assignment, "charge_method", "native field increments"
        )
    report["model"] = assignment.model
    (out / "system.data").write_text(data)
    (out / "system.params").write_text(params)
    write_json(out / "assignment.json", report)
    shutil.copyfile(packed / "site-map.json", out / "site-map.json")


def _cure_input(root, recipe, field_dir, lammps, packmol):
    from island.epoxy.cure import run_cure
    from island.epoxy.parameters import compile_library
    from island.epoxy.properties import _snapshot
    from island.forcefields.emc import FIELDS
    from island.forcefields.models import bind_model

    from .recipe_model import description

    cfg = recipe.cure_config()
    with checkpoint(root, "reaction-library") as (work, exists):
        if not exists:
            if recipe.forcefield.name in ("gaff", "gaff2"):
                from island.epoxy.gaff import compile_library as compile_gaff

                compile_gaff(
                    work / "compiled",
                    recipe.forcefield.name,
                    cfg,
                    recipe.forcefield.charge,
                )
            else:
                compile_library(
                    work / "compiled",
                    field=FIELDS[recipe.forcefield.name],
                    field_dir=field_dir,
                    chemistry=cfg.template.name,
                    components=cfg.components,
                )
    library = root / "reaction-library/compiled/library.json"
    library_manifest = json.loads(library.read_text())
    if library_manifest["field_sha256"] != json.loads(
        (root / "field/hashes.json").read_text()
    ):
        raise ValueError("Reaction library differs from the selected field")
    records = run_cure(root / "cure", library, cfg, lammps=lammps, packmol=packmol)
    final = root / "cure" / f"stage-{records[-1]['index']:04d}"
    with checkpoint(root, "assignment") as (work, exists):
        if not exists:
            with np.load(final / "state.npz") as state:
                data = _snapshot(final, state["xyz"], state["box"], state["vel"])
            (work / "system.data").write_text(data)
            shutil.copyfile(final / "system.params", work / "system.params")
            if cfg.components is not None:
                shutil.copyfile(root / "cure/site-map.json", work / "site-map.json")
            elif recipe.material is not None:
                from island.epoxy.precursors import reference_site_map

                write_json(
                    work / "site-map.json",
                    reference_site_map(cfg, recipe.material["realized"]),
                )
            lib = json.loads(library.read_text())
            write_json(
                work / "assignment.json",
                {
                    "field": lib["field"],
                    "field_sha256": lib["field_sha256"],
                    "model": bind_model(
                        description(recipe.forcefield), lib["field_sha256"]
                    ),
                    "engine": lib.get("engine_version", lib.get("emc_version")),
                    "library_sha256": digest(library),
                    "charge_method": lib.get(
                        "charge_method", "native field increments"
                    ),
                    "cure_endpoint": records[-1],
                },
            )
    return records[-1]


def run_recipe(recipe, directory, *, lammps="lmp", packmol="packmol", stop_after=None):
    """Continue a matching recipe from its last completed, checksummed stage."""
    recipe = PolymerRecipe.from_dict(
        recipe.payload() if isinstance(recipe, PolymerRecipe) else recipe
    )
    if stop_after not in (
        None,
        "packing",
        "assignment",
        "nvt",
        "thermalization",
        "compression",
        "npt",
        "equilibration",
    ):
        raise ValueError(
            "stop_after must be packing, assignment, nvt, thermalization, compression, npt or equilibration"
        )
    if stop_after == "thermalization" and not (
        recipe.md.preparation and recipe.md.preparation.initial_hold_steps
    ):
        raise ValueError("Thermalization stop requires an initial preparation hold")
    if stop_after == "compression" and recipe.compression is None:
        raise ValueError("Compression stop requires compression settings")
    if stop_after == "equilibration" and recipe.equilibration is None:
        raise ValueError("Equilibration stop requires an equilibration policy")
    if recipe.architecture == "crosslinked" and stop_after == "packing":
        raise ValueError("Crosslinked recipes checkpoint packing within cure")
    out = Path(directory).resolve()
    out.mkdir(parents=True, exist_ok=True)
    with (out / ".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _run(recipe, out, lammps, packmol, stop_after)


def _run(recipe, out, lammps, packmol, stop_after):
    from island.forcefields.emc import FIELDS, _field_sources
    from island.forcefields.emc_profiles import install
    from island.forcefields.radonpy import FAMILIES

    from .recipe_md import run_segment
    from .recipe_model import execution_binding
    from .recipe_preparation import PreparationNotReady, hold

    ff = recipe.forcefield
    field_dir = Path(ff.field_dir).resolve() if ff.field_dir else None
    payload = recipe.payload()
    if field_dir:
        payload["forcefield"]["field_dir"] = str(field_dir)
    manifest = out / "recipe.json"
    if manifest.exists():
        if (
            PolymerRecipe.from_dict(json.loads(manifest.read_text())).payload()
            != payload
        ):
            raise ValueError("Recipe differs from the saved run")
    else:
        if any(p.name != ".lock" for p in out.iterdir()):
            raise FileExistsError("A new recipe requires an empty output directory")
        write_json(manifest, payload)
    phase = "runtime"
    try:
        executables = {}
        for label, command in (("lammps", lammps), ("packmol", packmol)):
            path = shutil.which(os.fspath(command))
            if path is None:
                raise FileNotFoundError(f"{label} executable not found: {command}")
            executable = Path(path).resolve()
            executables[label] = {"path": str(executable), "sha256": digest(executable)}
        runtime = out / "runtime.json"
        if runtime.exists():
            saved = json.loads(runtime.read_text())
            if any(saved[k]["sha256"] != v["sha256"] for k, v in executables.items()):
                raise ValueError("Simulation executable differs from the saved run")
        else:
            write_json(runtime, {**executables, "model_binding_schema": 1})
        requires_binding = (
            json.loads(runtime.read_text()).get("model_binding_schema") == 1
        )
        lammps, packmol = (executables[k]["path"] for k in ("lammps", "packmol"))
        if recipe.material is not None:
            with checkpoint(out, "material") as (work, exists):
                if not exists:
                    write_json(work / "composition.json", recipe.material)
                elif (
                    json.loads((work / "composition.json").read_text())
                    != recipe.material
                ):
                    raise ValueError("Material composition differs from the recipe")
        phase = "field"
        write_json(out / "status.json", {"status": "running", "stage": phase})
        with checkpoint(out, "field") as (work, exists):
            if ff.name in FAMILIES:
                from radonpy.ff import gaff

                db = Path(gaff.__file__).parent / "ff_dat" / (ff.name + ".json")
                hashes = {db.name: digest(db)}
            elif ff.backend == "pfpe":
                from island.forcefields.pfpe import sources

                hashes = sources()
            elif ff.profile:
                if not exists:
                    install(ff.profile, work / "installed")
                hashes = json.loads((work / "installed/profile.json").read_text())[
                    "installed"
                ]
            else:
                hashes = _field_sources(FIELDS[ff.name], None, field_dir)[3]
            if exists:
                if json.loads((work / "hashes.json").read_text()) != hashes:
                    raise ValueError("Force-field source changed since this run began")
            else:
                write_json(work / "hashes.json", hashes)
            binding_path = work / "execution.json"
            legacy = exists and not binding_path.exists()
            if legacy and requires_binding:
                raise ValueError("Missing model/numerical binding in a J155 run")
            binding = execution_binding(
                ff, hashes, recipe.md, legacy=legacy, compression=recipe.compression
            )
            if binding_path.exists():
                if json.loads(binding_path.read_text()) != binding:
                    raise ValueError(
                        "Force-field model or numerical settings changed since this run began"
                    )
            elif not legacy:
                write_json(binding_path, binding)
        if ff.profile:
            field_dir = out / "field/installed"
        endpoint = None
        if recipe.architecture == "crosslinked":
            phase = "cure"
            write_json(out / "status.json", {"status": "running", "stage": phase})
            endpoint = _cure_input(out, recipe, field_dir, lammps, packmol)
        else:
            phase = "packing"
            write_json(out / "status.json", {"status": "running", "stage": phase})
            staged = recipe.packing and recipe.packing.strategy == "staged"
            if staged and not (out / phase).exists():
                from .recipe_staged_packing import prepare

                prepare(recipe, out / "packing-state", packmol)
            with checkpoint(out, phase) as (work, exists):
                if not exists:
                    if staged:
                        from .recipe_staged_packing import export

                        export(out / "packing-state", work)
                    else:
                        _pack_chains(recipe, work, packmol)
            if stop_after == phase:
                return _paused(out, phase)
            phase = "assignment"
            write_json(out / "status.json", {"status": "running", "stage": phase})
            with checkpoint(out, phase) as (work, exists):
                if not exists:
                    _assign(recipe, out / "packing", work, field_dir)
        assignment_report = json.loads((out / "assignment/assignment.json").read_text())
        if endpoint is not None:
            library = out / "reaction-library/compiled/library.json"
            if assignment_report["library_sha256"] != digest(library):
                raise ValueError("Cured assignment differs from its reaction library")
            assignment_report["field_sha256"] = json.loads(library.read_text())[
                "field_sha256"
            ]
        if assignment_report["field_sha256"] != hashes:
            raise ValueError(
                "Assignment parameter source differs from the recipe checkpoint"
            )
        if (
            assignment_report.get("model") is not None
            and assignment_report["model"] != binding["model"]
        ):
            raise ValueError("Assigned model differs from the recipe checkpoint")
        if stop_after == "assignment":
            return _paused(out, "assignment")
        source = out / "assignment"
        outputs = []
        audit = None
        if recipe.compression is not None or recipe.md.preparation is not None:
            from .recipe_compression import endpoint_auditor
            from .recipe_compression import run as compress

            audit = endpoint_auditor(out, assignment_report, recipe.packing)
        equilibrium = None
        exhausted = False
        stages = [
            ("nvt", recipe.md.nvt_steps, "nvt"),
            ("npt", recipe.md.npt_steps, "npt"),
            ("production", recipe.md.production_steps, recipe.md.production_ensemble),
        ]
        for phase, steps, ensemble in stages:
            if (
                phase == "npt"
                and recipe.md.preparation is not None
                and recipe.md.preparation.initial_hold_steps
            ):
                source, extra = hold(
                    out,
                    recipe,
                    source,
                    lammps,
                    audit,
                    "thermalization",
                    recipe.md.preparation.initial_hold_steps,
                )
                outputs.append(extra)
                if stop_after == "thermalization":
                    return _paused(out, source.name)
            if phase == "npt" and recipe.compression is not None:
                phase = "compression"
                write_json(out / "status.json", {"status": "running", "stage": phase})
                source, extra = compress(
                    out, recipe, source, lammps, audit, pause=stop_after == phase
                )
                outputs.extend(extra)
                if stop_after == phase:
                    return _paused(out, source.name)
                phase = "npt"
            if phase == "production" and recipe.equilibration is not None:
                from .recipe_equilibration import run as equilibrate

                phase = "equilibration"
                write_json(out / "status.json", {"status": "running", "stage": phase})
                equilibrium, source, extra, paused = equilibrate(
                    out, recipe, source, lammps, stop_after=stop_after
                )
                outputs.extend(extra)
                if paused:
                    return _paused(out, source.name)
                exhausted = not equilibrium["converged"]
                if exhausted and not recipe.equilibration.production_on_exhaustion:
                    break
                phase = "production"
            write_json(out / "status.json", {"status": "running", "stage": phase})
            with checkpoint(out, phase) as (work, exists):
                if not exists:
                    run_segment(
                        source,
                        work,
                        recipe.md,
                        steps,
                        ensemble,
                        recipe.seed,
                        lammps,
                        restart=phase != "nvt",
                        velocities=endpoint is not None,
                    )
                    if audit is not None:
                        audit(work)
            source = out / phase
            outputs.append(json.loads((source / "result.json").read_text()))
            if stop_after == phase:
                return _paused(out, phase)
        result = {
            "status": "budget_exhausted"
            if exhausted and not recipe.equilibration.production_on_exhaustion
            else "completed",
            "architecture": recipe.architecture,
            "recipe_sha256": digest(manifest),
            "assignment": assignment_report,
            "model": binding["model"],
            "execution": binding,
            "legacy_execution_binding": legacy,
            "stages": outputs,
            "total_md_time_fs": sum(r["time_fs"] for r in outputs),
            "equilibrated": "unmeasured"
            if equilibrium is None
            else "diagnostics_passed"
            if equilibrium["converged"]
            else False,
            "checkpoint": str(source.relative_to(out) / "final.restart"),
        }
        if equilibrium is not None:
            result["equilibration"] = equilibrium
        if endpoint is not None:
            result["cure"] = endpoint["statistics"]
            result["cure_termination"] = endpoint["reason"]
            result["target_reached"] = (
                endpoint["statistics"][recipe.cure_config().template.conversion_key]
                >= recipe.cure_config().target
            )
        write_json(out / "result.json", result)
        write_json(
            out / "status.json", {"status": result["status"], "stage": source.name}
        )
        return result
    except PreparationNotReady as exc:
        result = {
            "status": "preparation_not_ready",
            "stage": exc.stage,
            "assessment": exc.assessment,
            "checkpoint": str(Path(exc.stage) / "final.restart"),
            "equilibrated": "unmeasured",
        }
        write_json(out / "result.json", result)
        write_json(
            out / "status.json", {"status": result["status"], "stage": exc.stage}
        )
        return result
    except (Exception, KeyboardInterrupt) as exc:
        (out / "result.json").unlink(missing_ok=True)
        write_json(
            out / "status.json",
            {
                "status": "interrupted"
                if isinstance(exc, KeyboardInterrupt)
                else "failed",
                "stage": phase,
                "error_type": type(exc).__name__,
                "diagnostic": str(exc),
            },
        )
        raise


def _paused(out, phase):
    result = {"status": "paused", "stage": phase}
    write_json(out / "status.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recipe", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--lammps", default="lmp")
    parser.add_argument("--packmol", default="packmol")
    parser.add_argument(
        "--preflight",
        action="store_true",
        help="Assign actual finite graphs/reaction witnesses without packing or MD",
    )
    parser.add_argument(
        "--backend-timeout", type=float, default=30, help="EMC timeout for --preflight"
    )
    parser.add_argument(
        "--stop-after",
        choices=(
            "packing",
            "assignment",
            "nvt",
            "thermalization",
            "compression",
            "npt",
            "equilibration",
        ),
    )
    args = parser.parse_args()
    if args.preflight and args.stop_after:
        parser.error("--preflight and --stop-after cannot be combined")
    payload = json.loads(args.recipe.read_text())
    recipe = PolymerRecipe.from_dict(payload)
    if recipe.forcefield.field_dir:
        recipe = replace(
            recipe,
            forcefield=replace(
                recipe.forcefield,
                field_dir=str(
                    (
                        args.recipe.resolve().parent / recipe.forcefield.field_dir
                    ).resolve()
                ),
            ),
        )
    if args.preflight:
        from .recipe_preflight import preflight_recipe

        result = preflight_recipe(
            recipe, args.directory, backend_timeout=args.backend_timeout
        )
        print(
            json.dumps(
                {
                    "status": result["status"],
                    "report": str(args.directory.resolve() / "report.json"),
                },
                indent=2,
            )
        )
        if not result["all_checked_graphs_assigned"]:
            raise SystemExit(2)
        return
    result = run_recipe(
        recipe,
        args.directory,
        lammps=args.lammps,
        packmol=args.packmol,
        stop_after=args.stop_after,
    )
    print(
        json.dumps(
            {"status": result["status"], "directory": str(args.directory.resolve())},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
