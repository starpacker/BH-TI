# Phase3 v8 artifact manifest

Scientific verdict: NOT_MET. RouteR CONDITIONAL_CANDIDATE_NOT_PROVED; RouteO BLOCKED. Publication is independent of scientific success.

| Gate | Verdict / evidence |
|---|---|
| P3.1 | BLOCKED: theory/IDENTIFIABILITY.tex, CAUSAL_ADMISSIBILITY.tex, ANALYTIC_STRUCTURE.md — explicit strict obligations; full Bondi class/nontriviality unproved |
| P3.2 | BLOCKED: IDENTIFIABILITY.tex, PROOF_DEPENDENCIES.md, CAUSAL_ADMISSIBILITY.tex — conditional R, rejected Gaussian and no physical O replacement |
| P3.3 | PASS: accepted theory/BLINDNESS.tex unchanged; BLINDNESS_DOMAIN_V8.md; actual-R independent validation source, data and logs |
| P3.4 | PASS: theory/COUNTEREXAMPLES.md; reports/phase_03/REFEREE_SELF_REVIEW.md; literature/phase3_novelty_audit.md; symbolic causality falsifiers |
| P3.5 | BLOCKED: configs/frozen_predictions.yaml explicitly WITHDRAWN_NO_PHYSICAL_REPLACEMENT; historical prediction preserved in history/v7 |
| P3.GH | PASS after remote clone/replay and final branch/tag/pinned-file verification at handoff; scientific block is not compensated |

## Mathematical proofs and physical limitations

- theory/CAUSAL_ADMISSIBILITY.tex: conditional finite-boundary support/tube bounds; exact Gaussian rejection; common symmetric filter support lemma; restricted regular causal-kernel injectivity; strict membership limitations.
- theory/IDENTIFIABILITY.tex: inverse data and restricted-test equivalence, explicit three cyclic denominators, conditional residue implication, paired-Jost identity and unresolved physical premises.
- theory/BLINDNESS.tex preserved exactly; companion BLINDNESS_DOMAIN_V8.md supplies domain clarifications only.

## Executable validation and actual data

- src/jl/p3_linear_data.jl and p3_linear_fine.jl reuse the immutable Phase2 linear Schwarzschild solver. Raw complex reflection/amplitudes: data/raw/p3/v8/linear*.csv, signed checks and logs. No toy reflection in physical-linear examples.
- src/p3_v8_validation.py: independent physical STF-sphere/time derivative vs analytic-Gaunt/noncircular-frequency/cyclic paths. Raw fields: data/processed/p3/v8/fields_*.npz; summary blindness_validation.json. All examples RESPONSE_LEVEL_NOT_GR.
- tests/test_p3_v8_validation.py, verify_phase3_causality.py, verify_phase3_v8_evidence.py: meaningful angular/convolution regressions, exact/symbolic causality falsifiers and gate/evidence integrity. Raw logs in data/raw/p3/v8/.
- src/jl/p3_replay.jl: minimal actual-linear-data replay, no nonlinear production solver.
- configs/p3_v8_validation.json records initial mathematical validation. configs/p3_v8_refinements.json distinguishes later refinements and verification cutoffs from any preregistered physical prediction.

## Preservation, dependency and reproducibility

Reviewed v7 proof/report/prediction/code/log snapshots are under reports/phase_03/history/v7 and the immutable v7 tag. Original failed source remains historical; no earlier tag is moved/deleted. Newly generated failed Gaussian regression and coarse derivative residuals remain under data/raw/p3/v8. Historical v8 numerical snapshots are separate from v7.

The complete129-file upstream solver, licence and exact immutable Phase2 hashes remain unchanged in external/BlackHoleNonlinearities.jl and literature/external_sha256.json. Julia1.12.4 and the depot are external runtime dependencies; Python uses numpy/scipy/sympy. This checkpoint adds only limited Phase3 falsification/identity validation, not Phase4/5 production.

Final source/data/report checksums are recorded in evidence_sha256.json; this manifest and the checksum file do not recursively hash themselves. REPRODUCE.md provides exact commands, required dependencies and clean-checkout replay. Pinned links and full final SHA are given at handoff, since a commit cannot embed its own hash.

Clean remote replay: data/raw/p3/v8/clean_checkout_replay.log and clean_checkout_resources.json, computational commitf721b0c97bde8a24b1ff887bb7cdf875f5f20ed5. Final calculation/proof sources are identical; the reporting commit adds this verification record.
