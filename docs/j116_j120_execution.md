# J116–J120 execution record

Base: J115 `633284e`. The research and reproduction evidence were committed separately as `228ce29` on the J116 branch. Unrelated pre-existing untracked files are excluded from every stage.

Each stage gets a separate descendant branch and implementation/evidence commits. No unsupported chemical environment is silently assigned an analogous parameter, no changed end group counts as a gain on the fixed H-capped panel, and numerical or short MD checks are not physical validation.

| Stage | Branch | Required deliverables | Status |
|---|---|---|---|
| J116 | `codex/j116-opls-context-and-bromides` | Final-graph motif/provenance diagnostics; source-bound monobromobenzene profile; paired coverage, source/numerical/MD checks | Implemented and validated; fixed panel 473/982, challenge 25/34 |
| J117 | `codex/j117-opls-imide-validation` | Scoped imide model trial, source audit and reproducible QM references; explicit N-substitution limits | N-H trial implemented; 21/21 QM points converged; fixed panel remains 473/982; N-H relaxed MM/QM RMSE 1.756 kcal/mol; N-substituted model unresolved |
| J118 | `codex/j118-opls-ligpargen-backend` | Explicit optional local backend, provenance and output checks; no mixed charge models; native parity validation | Interface and original-output validation implemented; live BOSS validation still blocked by missing licensed installation |
| J119 | `codex/j119-opls-fragment-transfer` | Graph-mapped fragments, interior-only transfer and conflict/completeness checks; termini/junction/branch/network tests | Native increment transfer implemented; 58 tests and finite graph/MD parity passed; new chemistry and QM charge transfer unresolved |
| J120 | `codex/j120-opls-physical-validation` | Reproducible reference/MD campaigns, independent replicas and size controls, honest stationarity and property validation reports | Software and native exhaustion/resume checks passed; six-case liquid campaign running (three 64-molecule replicas exhausted at 265 ps; three 128-molecule replicas running); no accepted property result yet |

The BOSS download page was inspected on 2026-11-30. The Linux distribution is now a native 64-bit November 2026 build, unlike the historical LigParGen README's 32-bit requirement. Download requires an email and acceptance explicitly described as having signature effect. No license acceptance or email submission was performed. A user-provided authorized installation path has been requested asynchronously. Psi4 1.9.1 and LAMMPS are available locally.

Pending source/dependency/physical-validation gates must remain pending if the evidence does not support promotion; finishing software infrastructure alone does not close them.

J117 final scientific evidence was committed back to its own branch and merged into J120. A J119 follow-up exports Masses for structural sampling; its implementation and real short-run evidence remain on J119 and are merged into J120. Stage branches are retained; no branch has been pushed during this execution.

J119 does not add the roadmap's heteroaromatic/fluoroether parameter families, and its transfer is limited to native increment models. J120's polyethylene sampling example is unexecuted. Neither pending parameter research nor unavailable licensed-backend execution is treated as a completed gate.
