# J113 evidence

Parameter implementation: `353d8fe`. Final numerical/MD validation and negative-junction tests: `92fdf69`.

- `profile.json`: pinned base files, installed profile hashes, original BOSS atom rows and explicit charge derivations. This profile changes numerical charges and adds nitro alpha-H LJ parameters.
- `results.jsonl.gz`, `summary.json`, `inputs.json`: final 982 fixed + 34 challenge complete-graph OPLS assignment panel. Assignment success does not imply MD validation.
- `controls.json`, `profile-controls.tar.gz`: current-code v3 comparisons for every coverage or type-count change relative to J111.
- `imide-negative-control.json`: the old profile accepts an unvalidated tertiary imide as an ordinary amide; v4 rejects it. This is a diagnostic correction, not new imide coverage.
- `sulfur-source-controls.json`: independent `.define` atom/charge comparisons for diphenyl sulfone and thioanisole. Old successful assignments can still disagree with the source residue.
- `native-checks.json`, `native-validation.tar.gz`: six numerical models and five 150-fs periodic recipes; MD outputs, generated coefficients, maps, trajectories and resume checks retained.
- `exploratory-validation.tar.gz`: earlier probes, candidate rules and initial native failures. Longer nitroalkanes, an alkene/alcohol junction, and a methyl-substituted biphenyl-sulfone backbone remain unsupported. Final successful replacements do not validate those failed structures.
- `exploratory-results.jsonl.gz`, `exploratory-summary.json`, `exploratory-inputs.json`: the complete earlier rule-only candidate panel. This candidate was not shipped as the final v4 profile.
- `regression.log`: 109 passing cross-stage tests; `tests-initial.log` is an overlapping earlier 49-test subset, not additional independent tests.
- `environment.json`: coverage/native runs use RDKit 2024.09.6; pytest uses 2026.03.6. `resume-transition.json` records restarting only the owned panel process tree to increase workers while retaining completed results under the same input manifest.

Archives omit complete third-party installed parameter assets. Retrieve the pinned EMC distribution to reproduce them; checksums and relevant source quotations are retained. The manifest binds sources to the stated implementation/validation commits, not to the later documentation commit. Numerical consistency and short MD are not evidence of bulk-property accuracy or equilibration.
