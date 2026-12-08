# ISLAND

**ISLAND** (Integrated Simulation Library for Atomistic and Network Dynamics) is
intended to become a multiscale polymer molecular simulation framework.

The current model entrypoint uses one explicit `model` selector in assignment,
preflight and recipe runs. Model records retain source hashes, chemical scope,
evidence and effective numerical settings for checkpoint continuation.
[Current usage](docs/current_model_workflow.md) · [Evidence storage and recovery](docs/evidence_storage.md) · [Minimization and preparation holds](docs/j159_preparation_protocol.md) · [J155 validation](docs/phase_4j155.md) · [Development status and J155–J164 plan](docs/development_status_and_plan_2026-12-03.md)

Standalone minimization diagnostics reuse an assigned box and distinguish engine
completion from force convergence. Fixed-input CG/SD sensitivity and endpoint
energy–force probes preserve unsuccessful outcomes and immutable checkpoints.
[Minimization diagnostics and next steps](docs/j159_minimization_diagnostics.md) · [Coulomb consistency controls and results](docs/j159_coulomb_consistency.md) · [Line-search diagnostics](docs/j159_linesearch_diagnostics.md)

The unified benchmark freezes inputs, model libraries and executable sources,
runs native RadonPy and PolyJarvis comparisons, and retains complete denominators,
timeouts and source-bound results for continuation. The complete J156 run records
7,330 jobs, including 982/982 GAFF and GAFF2, 940/982 PCFF and 708/982 OPLS
assignments on the fixed H-capped DP4 panel with explicitly selected models.
[Benchmark workflow](docs/benchmark_workflow.md) · [J156 results and limits](docs/phase_4j156.md)

Finite recipes can opt into local graph templates with bounded self-avoiding growth, star/comb anchors and declarative mixed-repeat, multi-center CIP patterns. J157 completion passes all 36 fixed geometry cases through DP1000, including the two formerly timed-out PEEK cases, on a frozen source snapshot. Native short MD remains 14/16 with two explicit OPLS-extension successes reported separately. [J157 completion and evidence](docs/phase_4j157_completion.md) · [Stereoregularity](docs/j157_stereoregularity.md) · [J158 execution plan](docs/j158_execution_plan.md)

```sh
python -m island.forcefields.models list
python -m island.forcefields.models doctor gaff2 --charge gasteiger --lammps lmp --packmol packmol
```

ISLAND builds sequence-defined homopolymers and copolymers, assigns GAFF/GAFF2 through RadonPy and PCFF/OPLS through EMC, and runs LAMMPS on supported finite polymer graphs. The batch curing workflow builds winding periodic networks for DGEBA/PACM with PCFF or the OPLS-AA epoxy profile, and for DGEBA/PETMP with PCFF or the opt-in OPLS epoxy–thiol research profile. Quantitative material-property validation depends on chemistry, conversion and sampling. [Assignment benchmarks](docs/reference_assignment_zh.md) · [Block and branch MD](docs/phase_4j94.md) · [Periodic epoxy curing](docs/phase_4j95_j97.md)

Query a live assignment or summarize the archived benchmark from the repository root. [Repeat and molecular graph inputs](docs/phase_4j98.md)

```sh
python -m island.forcefields.capabilities probe pcff --repeat '*CCO*' --dp 4
python -m island.forcefields.capabilities baseline docs/evidence
```

The PCFF carboxamide profile and the OPLS-AA epoxy profile install into separate field directories. The matched-conversion study records the effects of box size and sampling on epoxy network properties. [PCFF assignment](docs/phase_4j99.md) · [OPLS-AA curing](docs/phase_4j100.md) · [Matched-conversion study](docs/phase_4j101.md) · [Epoxy–thiol curing](docs/phase_4j102.md)

Run a periodic homopolymer, block, branched or supported epoxy recipe from JSON. Each run retains native force-field inputs, trajectories and stage checkpoints. [Recipe format and examples](docs/phase_4j103.md)

```sh
python -m island.workflows.recipe examples/recipes/pe-gaff2.json work/pe --lammps lmp --packmol packmol
```

The opt-in `opls-polymer-research-j131` profile adds scoped imide, fluorinated bridge and fused ether models. The fixed H-capped DP4 panel gave 688/982 strict assignments on the first pass, with one additional success on an identical-input timeout retry. A three-block example exercises all three extensions in one periodic simulation. [Runnable recipe](examples/validation/opls_three_block_j131.json) · [Coverage, four-field MD matrix and physical limits](docs/phase_4j131.md)

The opt-in `opls-para-bromo-aryl-ether-v1` profile covers seven additional para-alkoxy bromostyrenes and completes 696/982 strict H-capped DP4 assignments. Fixed dimer calculations found the wrong sign for all four tested Br···O contact energies. The PI200 recipe exercises the assignment and MD workflow. [Runnable PI200 recipe](examples/validation/pi200_bromo_ether_j133.json) · [Coverage and interaction energies](docs/phase_4j133.md) · [Crosslinked thiol and pure-field comparisons](docs/phase_4j136.md)

The opt-in `opls-epoxy-thiol-v1` profile parameterizes the β-hydroxy thioether formed by DGEBA/PETMP curing. Its schema-2 example builds the precursors, updates parameters after each reaction batch and runs periodic MD. Independent conformer scans limit its use for quantitative torsional populations. [Runnable DGEBA/PETMP recipe](examples/validation/dgeba_petmp_opls_j137.json) · [Conformer tests and network validation](docs/phase_4j137.md)

J148–J152 add scoped cyclic-amine/carbonyl typing (706/982 fixed graphs), an opt-in trimethylsilyl-ether research model, source-identified phosphate ions, and `recipe --preflight` for actual finite graphs and reaction witnesses. Silicon bulk qualification, OPLS silicone reaction junctions and PCFF P=O remain unfinished. [Stage delivery and limits](docs/phase_4j148_j152.md) · [Recipe preflight and runnable examples](docs/phase_4j152.md)

J153 adds native typing traces and a scoped PCFF correction separating neutral P=O oxygen from anionic phosphate oxygen. Numerical parameters are unchanged; missing P=O models remain explicit failures. [Source audit, controls and literature review](docs/phase_4j153.md)

Siloxane profiles cover specific silicon environments. The schema-2 hydrosilylation example builds a vinyl-terminated trisiloxane from PSMILES, transfers explicit Si–H hydrogens and assigns PCFF after each reaction batch. The separate OPLS profile supports finite siloxanes. [Runnable silicone recipe](examples/validation/silicone_hydrosilylation_pcff.json) · [PCFF network and coverage](docs/phase_4j141.md) · [OPLS conformer benchmarks](docs/phase_4j140.md) · [Mixed-element coverage and liquid properties](docs/phase_4j142.md)

The explicit `opls-polymer-v1` profile extends ether, ester and N-alkyl amide typing using the pinned native parameter library. In the historical EMC repeat-unit benchmark it assigns 406/982 entries (398 with strict double-bond stereochemistry), compared with 270/982 for the stock library. [OPLS polymer profile and validation](docs/phase_4j104.md)

The J105 finite-chain workflow retried failed geometric packing with up to four deterministic conformers, retaining every attempt. Its six-chemistry, three-architecture, three-force-field panel completed 54/54 short periodic MD recipes at the same requested initial density, up from 42/54 with one conformer. These 6.5 ps runs do not establish bulk equilibration. [Coverage matrix, packing retries and runnable recipes](docs/phase_4j105.md)

Complete-graph assignment preserves end groups and specified tetrahedral/E/Z stereochemistry. PCFF/OPLS use this path by default; `emc_mode="repeat"` retains historical EMC polymerization. Coordinate-free preflight reports domain constraints and local chemical environments, and an optional source-bound cache reuses successful EMC graph assignments. [Graph semantics](docs/phase_4j106.md) · [Paired coverage, diagnostics and caching](docs/phase_4j107.md)

The J107B fixed DP=4 paired benchmark assigns 904/982 complete graphs with PCFF and 448/982 with the explicit `opls-polymer-v2` profile. All 3,996 paired/challenge jobs are recorded, with no previously successful J107 case regressing. GAFF and GAFF2 each match native RadonPy parameters and Gasteiger charges on 982/982 coordinate-free graphs. These are assignment results, not bulk-equilibrium or property-accuracy claims. [Graph compatibility recovery](docs/phase_4j107a.md) · [Sources, full denominators and validation](docs/phase_4j107b.md)

GAFF/GAFF2 periodic curing now reassigns the complete reacted graph with explicit Gasteiger charges. Configurable capped epoxy and amine/thiol monomers retain source-bound, checksummed reaction stages; finite-network and winding-graph tests cover parameter export and real short MD. [Custom reaction graphs and limitations](docs/phase_4j108.md)

Recipes support independent per-chain conformers, mixtures, explicit chain lengths, discrete length distributions and reproducible random copolymer sequences. Six PE DP10/50/100 cases complete short MD, and all 18 distinct geometries from the prior packing panel remain packable. [Mixtures, chain mappings and scale evidence](docs/phase_4j109.md)

Optional recipe equilibration runs bounded NPT segments with thermodynamic and structural diagnostics, persistent effective thresholds and restart checks. Insufficient sampling returns `budget_exhausted` and skips production by default. Twelve ordinary/polar/reacting test recipes correctly remain unconverged; passing statistical diagnostics alone is not physical validation. [Adaptive workflow and evidence](docs/phase_4j110.md)

J116–J120 add explicit OPLS bromobenzene/N–H imide trials, an optional LigParGen adapter, guarded native-charge fragment transfer, and reproducible density campaigns. That stage’s fixed OPLS panel was 473/982; N-substituted imides, new heteroaromatic/fluoroether families, live licensed BOSS validation and broad polymer property validation remain open. Fragment transfer is qualified for finite graphs and does not create missing chemistry. [Stage status and evidence](docs/j116_j120_execution.md) · [Fragment API](docs/phase_4j119.md) · [Statistical campaign workflow](docs/phase_4j120.md)

J123 adds source-preserving cyclic-acetal typing (`opls-polymer-v10`, 474/982 complete graphs) and an explicit experimental junction model (494/982). The latter uses two torsion analogies, remains physically unqualified, and does not solve N-substituted imides. All 21 changed inputs were checked against v9 again; no prior assignment successes regressed. [Coverage, QM screening and limitations](docs/phase_4j123.md) · [Reproduction evidence](docs/evidence/phase_4j123/README.md)

Schema 2 uses the same named components for finite polymers, molecular additives and reacting precursors, with explicit end groups and realized mass/functional-group statistics. Functionalized block and branched graphs can enter GAFF/GAFF2 epoxy curing; PCFF/OPLS reaction chemistry remains limited to validated reference libraries. [Unified material input and runnable examples](docs/unified_material_input.md)

The optional AmberTools, OpenMM and isolated-chain workflows described below have separate environment and chemistry requirements.

```python
from island import AtomSite, Coordinates, MolecularSystem, Topology

topology = Topology()
topology.add_site(AtomSite(id=10, name="C1", mass=12.011, element="C", atomic_number=6))
topology.add_site(AtomSite(id=20, name="C2", mass=12.011, element="C", atomic_number=6))
topology.add_bond(10, 20, order=1)

coordinates = Coordinates({10: [0.0, 0.0, 0.0], 20: [1.54, 0.0, 0.0]})
system = MolecularSystem(topology=topology, coordinates=coordinates)
system.validate()
```

## Optional chemistry adapter

Install the `chemistry` extra to convert RDKit molecules or build a small atomistic
system from SMILES:

```python
from island.chemistry import from_smiles

system = from_smiles("CCO", add_hydrogens=True, generate_3d=True)
print(system.number_of_sites, system.number_of_bonds)
```

RDKit adapts chemical input to ISLAND's stable site and topology representation.

## Sequence-driven linear polymer building

ISLAND supports finite linear homopolymers and sequence-defined copolymers from
bifunctional PSMILES repeat units. Explicit labels `[*:1]` (head) and `[*:2]` (tail) are recommended for
asymmetric repeat units; two unlabeled dummy atoms use their original parse order.

```python
from island.builders import build_linear_polymer

system = build_linear_polymer("[*:1]CC[*:2]", dp=5, random_seed=2026)
print(system.number_of_sites)
print(system.metadata["polymer"])
```

All polymer chemistry uses an explicit ordered sequence. For example:

```python
from island.builders import build_polymer_from_sequence

system = build_polymer_from_sequence(
    repeat_units={"A": "[*:1]CC[*:2]", "B": "[*:1]CO[*:2]"},
    sequence=["A", "A", "B", "A", "B"],
)
```

Dummy atoms are removed during graph assembly and finite ends receive hydrogens
through normal RDKit valence handling. ETKDGv3 coordinates are deterministic
initial molecular conformations only; they are not production-equilibrated chains.
Convenience APIs generate alternating, multiblock, and reproducible random
copolymer sequences. In every API, DP is the total number of repeat units, not
the number of pairs or blocks. Random integer compositions use largest-remainder
allocation and a local seeded RNG. See the linked graph and epoxy workflows above for end groups, branch sites, packing and crosslinking.

## Stereochemistry and tacticity

Phase 3.6A supports homopolymer repeat units containing exactly one explicitly
assigned, backbone-relevant tetrahedral stereocenter. The input PSMILES CIP state
is the reference state. Isotactic chains repeat that state; syndiotactic chains
alternate it with the opposite state; atactic chains use a locally seeded shuffle
of a requested opposite-state fraction. The default `atactic_fraction=0.5` uses
nearest-integer allocation via `floor(dp * fraction + 0.5)`.

```python
from island.builders import build_linear_polymer

system = build_linear_polymer(
    "[*:1]N[C@H](F)C[*:2]",
    dp=6,
    tacticity="syndiotactic",
    stereo_seed=2026,
)
```

ISLAND assigns and verifies R/S states on the complete polymer graph, after dummy
replacement, so final substituent priorities are respected. Graph chiral tags are
inverted chemically; coordinates are not mirrored. Achiral, unassigned,
multicenter, and mixed-repeat tacticity requests are rejected in this phase.
Stereochemical sequence generation is independent of monomer sequence generation
and ETKDG coordinate generation.

The per-atom provenance field `repeat_unit_stereochemical_state` records the
assignment of the containing repeat unit. Only an atom marked
`controllable_stereocenter=True` carries that center's intrinsic `cip_label` and
`chiral_tag`.

## Self-avoiding random-walk coordinates

Phase 3.6B adds non-destructive, coordinate-only generation for one finite linear
atomistic chain:

```python
from island.conformations import generate_polymer_conformation

result = generate_polymer_conformation(system, method="random_walk", seed=2026)
conformed_system = result.apply_to(system)  # returns a copy by default
```

The generator requires valid **three-dimensional source geometry**. Build with
`generate_3d=True` (the builder default). Phase 3.6B1 rejects RDKit 2D depictions,
degenerate tetrahedral neighborhoods, and periodic systems. Rotating a planar
repeat unit cannot create valid tetrahedral geometry.

Each repeat unit is moved rigidly in repeat-index order. The full source frame
sets the outgoing connection direction, and the next unit rotates about that
existing inter-repeat bond. This preserves bond lengths, all local bond angles,
and the source's geometric handedness, including attachment-centered chirality.
The sampler returns a rotation **increment** relative to the source frame, not a
measured absolute four-atom dihedral. Bond-angle resampling options are rejected.
Retries and rollback retain the same local seeded RNG and bounded failure behavior.

The default fixed-distance criterion excludes bonded 1-2 and 1-3 pairs, derived
directly from chemical bonds; 1-4 pairs are checked. Incremental steric checks
compare newly placed units against accepted units; internal rigid-unit distances
are retained, not repaired. An optional elemental van-der-Waals-radius policy
is independent of force-field parameters. The reported radius of gyration uses
uniform site weights, not mass weights; distances are in angstroms.

Random-walk output is an initial conformation, not an equilibrated structure.
Input geometry and its absolute chemical stereochemistry must already be valid;
the geometric guards do not constitute complete chemical or energetic validation.
The tests independently remove stored chiral tags and reassign CIP from coordinates.
Chemical topology, stable IDs, provenance, and tacticity metadata are unchanged.

Whole-chain ETKDG may fail for longer chains. The DP=50 walker smoke test supplies
an explicit 3D ETKDG conformer using random-coordinate initialization; it is **not**
a guarantee of end-to-end long-chain building. Local 3D templates and restricted Amber local minimization are available below.
Thermal equilibration, multiple-chain packing, and explicit bond-through-ring intersection
checking remain future work.

See [Phase 3.6B1 review and next-stage contract](docs/phase_3_6b1.md).

## Local-template 3D polymer construction

For long chains, explicitly select short-fragment ETKDG templates followed by
incremental self-avoiding assembly:

```python
system = build_linear_polymer(
    "[*:1]CC[*:2]",
    dp=50,
    coordinate_method="local_templates",
    template_seed=2026,
    assembly_seed=2026,
)
```

This method never embeds the full polymer. Stable IDs and the completed chemical
graph remain authoritative; explicit methyl-like context caps provide verifiable
head/tail frames for short local templates and are discarded after coordinate
transfer. Inter-repeat bond lengths use elemental covalent radii, and tacticity is
checked from the assembled 3D coordinates after stored chiral tags are removed.
The result is an initial conformation only. Restricted Amber local minimization
is available in Phase 4E2 and bounded isolated NVE in Phase 4E3; thermal
equilibration remains future work. See
`docs/phase_3_6c.md` for the algorithm, diagnostics, supported scope, and the
boundary with the planned Phase 4 `AtomTypingEngine`. Phase 3.6C1 additionally
validates every explicitly assigned final-graph stereocenter by stable site ID,
keeps coordinate provenance synchronized through `ConformationResult.apply_to()`,
and enforces chemically required explicit hydrogens in both builder and direct
generator entry points; see `docs/phase_3_6c1.md`.

## Graph-based atom typing

Phase 4A provides deterministic, coordinate-free SMARTS typing with external
stable-site assignments:

```python
from island.forcefields import (
    RDKitSmartsAtomTypingEngine,
    island_demo_v1_ruleset,
)

result = RDKitSmartsAtomTypingEngine().type_system(
    system, island_demo_v1_ruleset()
)
print(result.complete)
```

Rules use exactly one SMARTS target marked `:1` and explicit transitive override
relationships; declaration order is never precedence. Results include complete
per-site match and resolution diagnostics plus deterministic chemistry/ruleset
signatures for reuse checks. Coordinates do not participate in typing. The
`island_demo_v1` `demo_*` labels are illustrative only: they are not a production
force field and provide no charges or numerical parameters. See
[Phase 4A](docs/phase_4a.md) and `examples/type_polymer.py`.

## Typed numerical parameter assignment

Phase 4B adds deterministic exact-type parameter assignment after compatible,
complete atom typing:

```python
from island.forcefields import (
    ParameterAssignmentEngine,
    island_demo_parameters_v1,
    island_demo_v1_ruleset,
)

parameters = ParameterAssignmentEngine().assign(
    system,
    typing_result,
    island_demo_v1_ruleset(),
    island_demo_parameters_v1(),
)
print(parameters.coverage)
print(parameters.charges_status)          # "unassigned"
print(parameters.simulation_readiness)    # "not_established"
```

Supported forms are per-type LJ 12-6, harmonic bonds, harmonic angles, and
multi-term proper periodic torsions. Matching uses exact type tuples with complete
reversal symmetry; missing and conflicting records produce stable-site diagnostics.
Inventories are regenerated from bonds rather than trusted topology caches, and
coordinates do not affect assignment compatibility.

`island_demo_parameters_v1` contains **SYNTHETIC SOFTWARE-TEST PARAMETERS — NOT
FOR SCIENTIFIC SIMULATION** and covers only the demonstrated explicit-hydrogen PE
subset. Complete coverage does not assign charges, establish production validity,
or make a system MD-ready. See [Phase 4B](docs/phase_4b.md) and
`examples/assign_demo_parameters.py`.

Phase 4B1 additionally separates input compatibility from parameter-result
integrity, validates complete selected record content before snapshot creation,
supports safe reconstruction/deep copying, and permits explicit zero LJ epsilon and
torsion amplitudes without treating missing records as zero. Coordinates remain in
angstroms while parameter lengths use nm; future evaluators must convert units
explicitly. See [Phase 4B1](docs/phase_4b1.md).

## Charges and nonbonded policy

Phase 4C adds independent graph-based partial-charge results and explicit LJ/scaling
policies. Callers may provide exact stable-site charges or use a versioned exact
atom-type table. Each connected component is checked against authoritative formal
charge, so disconnected errors cannot cancel.

`NonbondedPolicy` explicitly selects Lorentz–Berthelot or geometric LJ 12-6 mixing
and independent LJ/Coulomb weights for shortest-path 1–2, 1–3, and 1–4 pairs.
Composition through `ParameterizedSystem.from_components()` validates the unchanged
Phase 4B result, charge result, and policy before making an owned snapshot.

All included charges and settings remain **SYNTHETIC SOFTWARE-TEST DATA — NOT FOR
SCIENTIFIC SIMULATION**. Production validation is absent and simulation readiness
is not established. Coordinates remain angstrom while parameter lengths remain nm.
See [Phase 4C](docs/phase_4c.md) and `examples/compose_synthetic_forcefield.py`.

Phase 4C1 validates charge-result structure before arithmetic or snapshot creation
and applies one shared structural check to precomputed typing results used by both
parameter and charge assignment. See [Phase 4C1](docs/phase_4c1.md).

## Resolved Amber topology import

Phase 4D1 adds `import_amber_prmtop(system, path, source_atom_to_site,
source=...)` for a restricted, already-parameterized fixed-charge Amber prmtop.
Install the optional parser with `pip install '.[amber]'`. Source atom indices are
zero-based and must map bijectively to existing stable site IDs. The importer
checks source elements, bonds, resolved terms, exclusions, 1–4 scaling, and LJ
coefficients before returning a signed `ImportedAmberResult`.
`ParameterizedSystem.from_amber_import(system, result)` creates an owned snapshot.
No SMARTS rules or automatic GAFF/GAFF2 parameterization are implied.

See [Phase 4D1](docs/phase_4d1.md) and `examples/import_amber_topology.py`.
The example topology is **synthetic**, and a successful import is neither
scientific validation nor simulation readiness.
Phase 4D1.1 rejects active Amber 12-6-4 terms, represents audited zero-LJ sites,
and normalizes snapshot family keys. A pinned external phenol topology tests
conversion, but its exact GAFF/GAFF2 provenance is not established. See
[Phase 4D1.1](docs/phase_4d1_1.md).

Phase 4D2 adds an optional `AmberToolsParameterizationEngine` for explicit GAFF
or GAFF2 and provided-charge or AM1-BCC workflows. It validates atom-name
lineage and intermediate chemistry before importing a generated prmtop through
the existing boundary. See [Phase 4D2](docs/phase_4d2.md) and
`examples/parameterize_short_polymer.py`. Real AmberTools runs require a
separate installation; successful preparation still does not establish
scientific validation or simulation readiness. [Phase 4D2.1](docs/phase_4d2_1.md)
corrects Amber-compatible atom naming, binds preparation records to signed
imported provenance, validates every final restart coordinate, and reports
five unmocked AmberTools 24.8 GAFF/GAFF2 reference runs.

Phase 4E1 adds `island.evaluation.OpenMMSinglePointEvaluator` for validated
nonperiodic energies and forces from resolved Amber parameters. Install
`pip install '.[evaluation,amber]'`; run `examples/evaluate_singlepoint.py`.
Input coordinates are angstroms, energy is kJ/mol, and forces are
kJ/(mol*angstrom). New coordinate frames reuse owned validated parameters without
rerunning preparation. See [Phase 4E1](docs/phase_4e1.md) for independent OpenMM
reference acceptance and scope limits. The single-point evaluator itself performs no optimization or MD steps.

## Chemical and parameter identity

`AtomSite.formal_charge` stores integer chemical formal charge. Force-field atom
types and numerical assignments belong to `ParameterizedSystem`, not to `Site` or
`AtomSite`; future partial charges must remain in that parameter layer as well.
`BeadSite.bead_type` is retained because it identifies a coarse-grained
representation site rather than an atomistic force-field assignment.

## Development

Install development dependencies, then run `pytest` and optionally `ruff check .`.

## Bounded local geometry minimization

Phase 4E2 adds `island.minimization.minimize_geometry`, `MinimizationOptions`,
and an owned `MinimizationResult`. Install `pip install '.[minimization,evaluation,amber]'`
and run `examples/minimize_geometry.py`. SciPy L-BFGS-B uses the validated
evaluator's analytical forces; no parameters are reassigned. Public convergence
requires the maximum atomic force norm to meet the declared tolerance, with a
separate final evaluation and an energy nonincrease check. Failed runs retain
explicitly identified diagnostic coordinates and require opt-in to apply them.
Assigned tetrahedral centers additionally require RDKit validation.

This is nonperiodic, unconstrained local minimization only. It establishes neither
thermal equilibration nor production readiness. See [Phase 4E2](docs/phase_4e2.md)
for budgets, units, stereo checks, real reference results, and limitations.

[Phase 4E2.1](docs/phase_4e2_1.md) adds public minimization-result integrity
validation and application-time coordinate stereo checks. Minimization and
conformation application synchronize current coordinate provenance and retain
superseded generation/minimization records as explicitly historical data.

## Bounded isolated NVE dynamics

`island.dynamics.run_nve` advances synchronized positions and velocities with
fixed-step velocity Verlet using an existing validated evaluator. Supply explicit
velocities in angstrom/ps, `timestep_fs`, and evaluator/storage budgets through
`DynamicsOptions`. Results retain the last accepted complete state on failure,
validate reconstructed records, and distinguish propagation completion from
scientific readiness. No thermostat, periodic cell, automatic minimization, or
parameterization is involved.

Run `examples/run_nve.py` with the optional OpenMM/ParmEd dependencies. See
[Phase 4E3](docs/phase_4e3.md) for units, integrity/provenance contracts, independent
CustomIntegrator comparisons, and five archived real-case results. Applied
`MolecularSystem` coordinates alone are not a restart; keep the explicit velocities.

## Explicit reusable evaluation sessions

Phase 4E4 adds `with evaluator.open_session() as session:` for repeated single
points, minimization, and NVE. Each session owns one private OpenMM Context,
rejects overlapping or cross-thread use, and closes deterministically. Run-final
verification still uses a separate fresh Context inside the existing call budget.
Ordinary `evaluator.evaluate()` remains the fresh-context path. See
[Phase 4E4](docs/phase_4e4.md) and `examples/evaluation_session.py` for lifecycle,
compatibility, numerical acceptance and measured performance.

### Explicit thermal initialization and isolated Langevin dynamics

`island.dynamics.initialize_velocities()` samples Maxwell-Boltzmann velocities
with an explicit seed and all 3N Cartesian degrees of freedom, without COM removal
or temperature rescaling. `LangevinOptions` and `run_langevin()` implement bounded
BAOAB propagation with synchronized full-step velocities, a separate thermostat
seed, and fresh-context final verification when using an OpenMM session.
See [Phase 4E5](docs/phase_4e5.md),
[initialization example](examples/initialize_velocities.py), and
[Langevin example](examples/run_langevin.py).
This is thermostatted isolated-molecule dynamics; completion does not establish
bulk NVT behavior, equilibration or production readiness. Existing `run_nve()`
behavior is unchanged.

### Versioned dynamics continuation

`run_dynamics_segment()` and `resume_dynamics()` support planned NVE/BAOAB
boundaries using strict JSON checkpoints, actual PCG64 state, independent fresh
startup/final checks, and the original NVE energy reference. A compatible external
system and evaluator are required. See [Phase 4E6](docs/phase_4e6.md) and the
[cross-process example](examples/checkpoint_continuation.py). Ordinary dynamics
results lacking captured RNG state cannot be converted into resumable checkpoints.

### Reproducible short-chain workflow

`island.workflows` composes local-template homopolymer construction, explicit
GAFF/GAFF2 preparation, verified minimization, thermal initialization and bounded
BAOAB segments. A checked, movable run bundle supplies the chemical/parameter
inputs required for continuation in another process. Start and resume are explicit
operations; completion is not equilibration or production validation.
See [Phase 4E7](docs/phase_4e7.md) and the
[runnable configuration](examples/short_chain_workflow.json).

```sh
python -m island.workflows inspect examples/short_chain_workflow.json
python -m island.workflows start examples/short_chain_workflow.json
python -m island.workflows resume island-pe-run
```

### Read-only trajectory analysis

`island.analysis` measures Rg, gyration tensor/shape and provenance-based or
explicit end-to-end distance over validated retained frames. Mass weighting is
the default; uniform weighting and all/heavy/explicit stable-ID selections are
available. NumPy-only geometry kernels are separate from deep saved-workflow
validation. JSON/CSV exports pin a coherent publication and preserve partial-run
status; they are neither restart files nor equilibrium estimates.

```sh
python -m island.analysis island-pe-run --output island-pe-analysis --selection heavy
```

See [Phase 4E8](docs/phase_4e8.md) and the
[analysis example](examples/analyze_trajectory.py).
