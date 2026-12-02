"""Actual finite-graph and reaction-witness assignment before packing or MD."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from rdkit import Chem

from island.forcefields.assignment import assign_polymer_parameters
from island.forcefields.assignment_diagnostics import assignment_failure
from island.forcefields.chemical_gaps import reported_terms
from island.forcefields.emc import FIELDS, _field_sources

from .recipe_config import PolymerRecipe


def reaction_witnesses(cfg, seed, limit=64):
    """Inputs and finite single additions, explicitly not all reachable networks."""
    from island.epoxy.chemistry import SILANE, monomer, react, reference_models
    from island.epoxy.precursors import graphs

    if (
        cfg.components is None
        and cfg.epoxy_smiles == cfg.template.substrate
        and cfg.hardener_smiles == cfg.template.hardener
    ):
        models = reference_models(seed, cfg.template)
        if len(models) > limit:
            raise ValueError(
                "Reaction witness limit exceeded; split the preflight campaign"
            )
        return models
    if cfg.components is not None and cfg.template == SILANE:
        from island.epoxy.siloxane_library import witnesses

        return witnesses(cfg.components, limit=limit)
    unique = {}

    def add(mol, label):
        key = Chem.MolToSmiles(mol, isomericSmiles=True)
        unique.setdefault(key, (f"{label}-{len(unique):03d}", mol))
        if len(unique) > limit:
            raise ValueError(
                "Reaction witness limit exceeded; split the preflight campaign"
            )

    precursors = (
        graphs(cfg.components, cfg.template)
        if cfg.components is not None
        else [monomer(cfg.epoxy_smiles, seed), monomer(cfg.hardener_smiles, seed)]
    )
    for m in precursors:
        add(m, "precursor")
    parts = [m for _, m in unique.values()]
    for substrate in parts:
        for donor in parts:
            for c, other in cfg.template.substrates(substrate).items():
                for d, hydrogens in cfg.template.donors(donor).items():
                    offset = substrate.GetNumAtoms()
                    event = cfg.template.event_type(
                        c, other, d + offset, hydrogens[0] + offset
                    )
                    add(
                        react(
                            Chem.CombineMols(substrate, donor), [event], cfg.template
                        ),
                        "single-addition",
                    )
    return list(unique.values())


def finite_graphs(recipe):
    from island.forcefields.assignment_core import normalize

    from .material_input import capped_molecule
    from .recipe_chains import expand

    for index, (name, cfg) in enumerate(expand(recipe)):
        yield (
            {
                "id": index,
                "component": name,
                "architecture": cfg.architecture,
                "polymer": cfg.polymer,
                "seed": cfg.seed,
            },
            lambda cfg=cfg: (
                capped_molecule(cfg.polymer["smiles"])
                if cfg.architecture == "molecule"
                else normalize(cfg.polymer_spec())
            ),
        )


def preflight_recipe(recipe, directory, *, backend_timeout=30, witness_limit=64):
    """Use the same input normalization and parameter backend as recipe execution.

    No packing or MD executable is required. Does not mutate the input recipe.
    Every realized finite chain is attempted. A crosslink recipe checks finite
    witnesses only and still needs assignment on every actual periodic graph.
    """
    from island.forcefields._emc_graph_input import chemical_input
    from island.forcefields.emc_profiles import install
    from island.forcefields.polymer_context import polymer_context
    from island.forcefields.radonpy import FAMILIES

    from .recipe import write_json

    if type(backend_timeout) not in (int, float) or not 0 < backend_timeout < float(
        "inf"
    ):
        raise ValueError("backend_timeout must be finite and positive")
    if type(witness_limit) is not int or witness_limit < 1:
        raise ValueError("witness_limit must be a positive integer")
    cfg = PolymerRecipe.from_dict(
        recipe.payload() if isinstance(recipe, PolymerRecipe) else recipe
    )
    out = Path(directory).resolve()
    out.mkdir(parents=True, exist_ok=False)
    payload = cfg.payload()
    write_json(out / "recipe.json", payload)
    report = {
        "schema": 1,
        "recipe_sha256": sha256(
            json.dumps(payload, sort_keys=True, allow_nan=False).encode()
        ).hexdigest(),
        "architecture": cfg.architecture,
        "forcefield": payload["forcefield"],
        "scope": "reaction_witnesses"
        if cfg.architecture == "crosslinked"
        else "realized_finite_graphs",
        "status": "running",
        "all_checked_graphs_assigned": False,
        "packing": "unmeasured",
        "md": "unmeasured",
        "physical_validation": "unmeasured",
        "actual_periodic_network": "unmeasured"
        if cfg.architecture == "crosslinked"
        else "not_applicable",
        "records": [],
    }
    ff = cfg.forcefield
    phase = "source"
    try:
        field_dir = Path(ff.field_dir).resolve() if ff.field_dir else None
        if ff.profile:
            field_dir = out / "field"
            report["profile_manifest"] = install(ff.profile, field_dir)
        if ff.name in FAMILIES:
            from island.epoxy.gaff import sources

            report["field_sha256"] = sources(ff.name)[1]
        elif ff.backend == "pfpe":
            from island.forcefields.pfpe import sources

            report["field_sha256"] = sources()
        else:
            report["field_sha256"] = _field_sources(FIELDS[ff.name], None, field_dir)[3]
        phase = "graphs"
        if cfg.architecture == "crosslinked":
            witnesses = reaction_witnesses(cfg.cure_config(), cfg.seed, witness_limit)
            jobs = [
                (
                    {
                        "id": i,
                        "component": name,
                        "architecture": "reaction_witness",
                        "seed": cfg.seed,
                    },
                    lambda m=mol: m,
                )
                for i, (name, mol) in enumerate(witnesses)
            ]
            report["reaction_scope"] = (
                "Reference-library witnesses or unique precursors and intermolecular single additions only; not a guarantee for multiple neighboring reactions or intramolecular closure."
            )
        else:
            jobs = finite_graphs(cfg)
        for metadata, build in jobs:
            record = {
                **metadata,
                "assignment": "failed",
                "md": "unmeasured",
                "physical_validation": "unmeasured",
            }
            graph = None
            try:
                graph = build()
                mol, _, _ = chemical_input(graph)
                mol = Chem.AddHs(mol)
                canonical = Chem.MolToSmiles(mol, isomericSmiles=True)
                record.update(
                    canonical_smiles=canonical,
                    graph_sha256=sha256(canonical.encode()).hexdigest(),
                    atoms=mol.GetNumAtoms(),
                    elements=dict(Counter(a.GetSymbol() for a in mol.GetAtoms())),
                    formal_charge=Chem.GetFormalCharge(mol),
                    component_charges=[
                        sum(mol.GetAtomWithIdx(i).GetFormalCharge() for i in part)
                        for part in Chem.GetMolFrags(mol)
                    ],
                    context=polymer_context(graph),
                )
                options = (
                    {"charge": ff.charge}
                    if ff.name in FAMILIES
                    else {"field_dir": field_dir, "backend_timeout": backend_timeout}
                )
                if ff.backend == "pfpe":
                    options = {"backend": "pfpe"}
                if ff.backend == "fragments":
                    # Same explicit fragment backend and radius as execution.
                    options.pop("backend_timeout")
                    options.update(
                        backend="opls-fragments",
                        directory=out / f"fragments-{metadata['id']}",
                        radius=ff.fragment_radius or 11,
                    )
                assigned = assign_polymer_parameters(
                    graph, ff.name, seed=metadata["seed"], **options
                )
                hashes = (
                    {ff.name + ".json": assigned.database_sha256}
                    if ff.name in FAMILIES
                    else assigned.field_sha256
                )
                if hashes != report["field_sha256"]:
                    raise ValueError("Assigned source differs from preflight source")
                record.update(assignment="passed", field_sha256=hashes)
            except Exception as exc:  # noqa: BLE001 -- retain external failures in the report
                # Keep the full denominator and every observed backend failure.
                failure = assignment_failure(exc)
                if graph is not None:
                    try:
                        failure = assignment_failure(exc, graph)
                    except (ValueError, RuntimeError):
                        pass
                record.update(failure=failure, missing_terms=reported_terms(str(exc)))
            report["records"].append(record)
            write_json(out / "report.json", report)
        passed = sum(r["assignment"] == "passed" for r in report["records"])
        report.update(
            attempted=len(report["records"]),
            assigned=passed,
            all_checked_graphs_assigned=bool(report["records"])
            and passed == len(report["records"]),
        )
        report["status"] = (
            "checked" if report["all_checked_graphs_assigned"] else "failed"
        )
    except Exception as exc:  # noqa: BLE001 -- retain external failures in the report
        report.update(
            status="failed", failure_stage=phase, failure=assignment_failure(exc)
        )
    write_json(out / "report.json", report)
    return report
