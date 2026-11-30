# J115 evidence

Implementation: `b44cd1f` on `codex/j115-opls-fluorinated-groups`.
J114 was pushed separately at `513f03860893141f00ed5defefc59dcbb507d288`.

- `results.jsonl.gz`, `summary.json`, `inputs.json`, `coverage.tar.gz`: all 982 fixed DP4 H-capped complete graphs and 34 challenges. Failures remain in the denominator. This is assignment coverage, not MD or property validation.
- `controls.json`, `profile-controls.tar.gz`: same-code v5 controls for every assignment-status or successful type-count change relative to J114.
- `profile.json`: pinned native assets, exact BOSS aromatic-fluoride atom rows and aromatic torsion 165, plus inherited v4/v5 evidence. Rule depth changes from 5 to 6; two explicit torsion terms are added. No global wildcard fallback is added.
- `native-checks.json`, `native-validation.tar.gz`: five force-gradient/permutation models, three independent source-formula ring-torsion energy checks, and four 150-fs periodic polymer recipes with identical resume results. Coordinates, generated parameters, trajectories and logs are retained. Equilibration remains `unmeasured`.
- `regression.log`: 179 passing tests across J107B/J111/J112/J113/J114/J115, including the final 45 J115 tests. Smaller exploratory runs are not added to this total.
- `fluorine-contexts.json`: overlapping repeat-unit descriptors for the F-containing fixed inputs; assignment status refers to the complete DP4 graph. Co-occurrence of an imide/heteroaromatic motif is not a causal failure diagnosis or a forecast of rescued inputs.
- `exploratory.tar.gz`: earlier standalone typing candidates and logs, including the depth-5 para-alkyl miss, rejected long-arm rules, and an initial installer section-marker check failure. Candidate snapshots are not the shipped profile. A prefix-only TORSION marker in exploratory scripts could also match TORSION_AUTO; the final implementation uses exact full lines, and tests verify the automatic section remains unchanged.
- `environment.json`: native/test RDKit versions and executable/script hashes.

Archives omit complete third-party force-field assets. Reproduction requires the pinned EMC distribution. All artifact and archive-member hashes are bound to committed implementation files in `manifest.json`.

Verify with `python docs/evidence/phase_4j115/verify.py`.
