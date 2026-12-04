# Phase 4 production validation implementation plan

> **For agentic workers:** Use superpowers:executing-plans. Steps use checkbox syntax for tracking.

**Goal:** Build and independently validate the production gravitational scattering and thermodynamic residue framework; report unresolved mandatory gates honestly.

**Architecture:** Reuse the immutable published Julia Einstein source and Phase 2 signed solver, exposing physical STF coefficients in a separate interface. Separate complete cyclic contour/data reconstruction from a direct overlap/determinant residue calculation. Independent time evolution must evolve the GR PDE, with separate extraction and energy contraction.

**Tech Stack:** Existing Julia 1.12.4 pinned upstream environment; Python, SciPy, SymPy, mpmath and python-flint/Arb.

**Spec:** reports/phase_04/PI_AUTHORIZATION.md and PROJECT.md Section 6 (all original gates).

## Global constraints

- Start at 42f5940d966c18c761675c114a25a98363b44634 on research/phase-04.
- Do not change PROJECT.md or configs/frozen_predictions.yaml.
- Preserve all approved Phase 2/3 evidence, previous failures and tags; add new files rather than edit approved numerical code.
- Only a=.21,.25 are eligible nonlinear residue development labels. Never evaluate a=.23,.27,.29 nonlinear targets. No Phase 5 execution.
- Frozen contour radius5e-25 and exact binary center unchanged. Rigorous enclosures and empirical errors explicitly distinguished.
- No approximate primary nonlinear source, synthetic cubic-scaling validation, hard-coded forbidden numerical control or inverse FFT masquerading as independent time evolution.
- No paid compute, substantial downloads or full numerical relativity without PI authorization.

## Review focus

- Axial spin-strain phases must be converted to one fixed real STF orientation, including incoming/outgoing sign.
- Negative signed output must retain its physical sign in source and Green normalization.
- Tiny frozen contour requires sufficient arithmetic and explicit endpoint errors, not Float64 near-pole sampling.
- Real-data continuation requires analytic prior independent of target and data-conditioning assessment.
- Published monochromatic TD points cannot satisfy two finite-packet PDE/cubic contraction comparisons.

### Task 1: Freeze validation contract and preserve baseline

Files: reports/phase_04/PI_AUTHORIZATION.md, approved_baseline_sha256.json; configs/validation.yaml; STATUS.md; DECISIONS.md.

- [x] Record PI approval, immutable source baseline and previous remote tags.
- [x] Preregister frequency grid, hierarchy, boundaries, nonzero scales and exact P4 thresholds before numerical runs.
- [x] Verify baseline files against approved commit and run existing v9 evidence audit.

### Task 2: Physical normalization and production interface

Files: theory/phase4/PHYSICAL_NORMALIZATION.md; src/p4_physical.py; src/jl/p4_production.jl; tests/test_p4_physical.py.

Consumes published Q strain and master incoming/outgoing amplitudes; produces physical news map, R, bilinear B and all cyclic terms.

- [x] Derive axial tensor contraction directly and crosscheck Eq19/25 corrected extraction.
- [x] Write tests for axial directions/reality, complex reflection phase, mixed news conversion, cyclic label validation and held-out guard; run RED.
- [x] Add the interface without changing upstream or approved wrapper; run GREEN.
- [x] Execute angular STF projection checks; keep forbidden zero analytic unless actual projection is computed.

### Task 3: Linear and nonlinear real-frequency validation

Files: src/jl/p4_linear_validation.jl; src/p4_linear_analyze.py; data/raw/p4/linear_*; results/benchmarks/linear_*; configs/validation.yaml.

Consumes exact potentials/news map; produces phase/flux/absorption and uncertainty tables.

- [x] Test analysis rejects missing frequencies/parities, wrong phase and unverified rows.
- [x] Run at least12 fixed frequencies, l2/l4, E/B, three tolerances and separate boundary/horizon variations, direct negative-frequency solves.
- [x] Compare complex physical R against Chandrasekhar transformation and absorption against P4.2 thresholds.
- [x] Reproduce >=3 published second-order cases in >=2 allowed parity combinations at fixed benchmark labels; retain all cyclic signed controls and failures.
- [ ] Refine nonlinear coefficients in three resolutions and separate tails/regulators; report per-amplitude errors.

### Task 4: Complex solver and independent residue paths

Files: new src/p4_* continuation/path modules; reports/phase_04/INDEPENDENT_PATHS.md, COMPLEX_CERTIFICATION.md; data/raw/p4/complex_*.

- [x] Reexecute selected-pole certificate without modifying it or frozen domain.
- [x] Bound actual R4(-q), D4'(q), parents, W and endpoint errors; retain same sheet.
- [x] Implement Path A complete cyclic contour, including actual C1/C2; explicitly reject reuse of final target identity to compute K. Real T2 and16-node frozen contour executed; hierarchy validation pending.
- [x] Implement Path B from independently assembled source-overlap, derivative and physical normalization; compare substantive algorithm differences.
- [ ] Test rescalings, regulator dependence, precision, reflection nonvanishing and feedback holomorphy on development cases only.

### Task 5: Real-data reconstruction and conditioning

Files: reports/phase_04/CONDITIONING.md, src/p4_* real continuation/error tooling; data/raw/p4/conditioning_*.

- [ ] Evaluate actual contour kernel error amplification and necessary working precision.
- [x] Implement pole-cleared real-frequency reconstruction with stated analytic norm prior, data count/band and independent errors. Actual17-node datasets execute; practical recovery UNRESOLVED. Finite-packet error assessment remains separate.
- [ ] Quantify continuation, finite bandwidth, time cutoff and DC correction leakage; sensitivity to norm prior.
- [ ] Report feasibility for Phase5 without evaluating held-out targets or silently substituting complex data.

### Task 6: Independent physical time-domain packets

Files: new PDE implementation/reuse adapter and physical extraction; reports/phase_04/TIME_DOMAIN.md; data/raw/p4/time_domain_*.

- [x] Audit available independent TD source/code and published method; reconstruct exact physical source in time if needed. Complete local compiler passes27 comparisons; no PDE result claimed.
- [ ] Independently evolve two matched physical finite-packet cases, with convergence/boundary study and complex waveform/energy contraction.
- [ ] Verify perturbative outputs only to justified order; do not claim independent full nonlinear scaling from a truncated polynomial.
- [ ] If method or required independent validation unavailable, document precise missing evidence and mark P4.5 BLOCKED, never PASS from FFT synthesis or literature points.

### Task 7: Review, reproducibility and immutable handoff

Files: reports/phase_04/{REPORT.md,EXECUTIVE_SUMMARY_ZH.md,gates.json,ARTIFACTS.md,ERROR_BUDGET.md,PHASE5_READINESS.md}; REPRODUCE.md.

- [ ] Full error ledger per numerical observable with all specified sources; resource/software/input hash logs.
- [ ] Complete regression, physical benchmarks and adversarial convention/path review. Unit tests alone never satisfy physical gates.
- [ ] Reproduction command generates tables from raw inputs in clean checkout.
- [ ] Audit every original gate and each of10 PI tasks against actual evidence.
- [ ] Publish code/data/reports on research/phase-04 and unique phase-04-review-v1; independently verify branch/tag exact SHA, pinned files, clean replay and preservation of previous tags.
- [ ] Deliver Chinese summary and technical report with pinned immutable links. Stop without Phase5.

## Current execution evidence

Direct PathB at a=.25 is now independently integrated and interval-compared; no held-out source evaluated. Full-source residual tail and physical normalization reviewed separately. Actual regulator and complex homogeneous-scale controls executed. Real-data bounded-analytic continuation is implemented with actual17-node complete kernels, explicit priors and noise propagation; it remains unresolved rather than being relabeled practical recovery. Frozen endpoint rounding repaired by reexecution, with original data retained. Complete complex contour and independent packet PDE remain next required work.
