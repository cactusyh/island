# J157 evidence

`results.json` contains exactly 36 distinct geometry cases (34 passed, two PEEK
DP1000 timeouts), 16 native MD cases (14 passed), and two separate, explicit
`opls-polymer-v3` MD cases (both passed). Each successful MD case runs 60 steps
at 0.1 fs and checks staged continuation and completed-result reuse.

The final geometry denominator uses PE/PEG/PEEK from `linear-release`, block
cases from `block-acceptance`, and comb/star from `architecture-bfs`. The block
rerun replaces the earlier block entries; it does not add six more cases.
The raw archive retains both for auditability. Coordinates, recipes, template
and growth records are included for successful cases. Timeout recipes and logs
remain present; timeout cases have no claimed final geometry or RSS measurement.

`archive-manifest.json` binds each compressed archive and every contained file
by SHA-256. The native archives retain packing, parameter assignment, LAMMPS
inputs/outputs, trajectories, restarts, model identities, stage checksums and
failed native OPLS diagnostics. No source papers, engine executables or complete
upstream force-field distributions are included.

`acceptance-tests.log`: 212 tests passed in the dependency-complete environment.
`final-unit.log`: 37 J157 tests passed in the geometry environment. The two
environment JSON files record the actual package versions: geometry uses RDKit
2026.03.6, native MD and the integration suite use RDKit 2024.09.6. Cross-version
coordinate identity is not claimed.

`development-*.json` and the two profiling logs are diagnostic history, excluded
from final counts. Some development campaigns overlapped implementation edits;
they are not a frozen-source benchmark. A transient persistent adjacency-cache
experiment did not improve PEEK normalization and was removed: the final source
retains public mutable-topology semantics and the local adjacency optimization
in interaction rebuilding. `source-manifest.json` inventories final source,
matching implementation commit `1b763bc`; it is explicitly not proof of an
execution-time immutable source snapshot. Scripts and source used the shared
checkout. The repeatability checks concern two complete geometry generations
within each successful child process.

All evidence is software/initial-geometry qualification. Force-field coverage,
production equilibration, thermodynamic properties and topological absence of
ring threading are not established by these runs.
