# PI Decision — Phase 3 Approved; Phase 4 Authorized

**Project:** BH-TI

**Repository:** https://github.com/starpacker/BH-TI

**Approved Phase 3 checkpoint:** `phase-03-review-v9`

**Approved commit:** `42f5940d966c18c761675c114a25a98363b44634`

**Decision: APPROVE PHASE 3; EXECUTE PHASE 4 ONLY.**

The selected Schwarzschild nonlinear QNM residue theorem is accepted as the Phase 3 research result under the original perturbative assumptions and subject to final independent certification in Phase 6.

Route O remains BLOCKED. Do not reopen it or claim physical nonresonant information loss.

All original PROJECT.md Phase 4 acceptance gates remain binding.

# PHASE 4 TARGET

## Build and independently validate the production-level gravitational scattering and thermodynamic residue reconstruction framework required to test the Phase 3 theorem.

The purpose of Phase 4 is to establish numerical readiness for decisive publication-level experiments, not to accumulate additional unvalidated results.

## Task 1 — Preserve the approved theoretical target

Preserve:

- The approved Phase 2 physical GR datasets.
- All Phase 3 exact source identities and interval certificates.
- The selected QNM pole and certified domain.
- The physical response-class definition.
- The frozen prediction and all held-out parameter labels.
- All previous failed experiments and review tags.

Do not alter `configs/frozen_predictions.yaml`.

Do not evaluate the designated Phase 5 held-out nonlinear residue targets during Phase 4.

Do not change PROJECT.md.

## Task 2 — Audit and consolidate the production GR solver

Reuse the complete published second-order Einstein source and the validated Phase 2–3 numerical infrastructure.

Create a documented production interface supporting:

- Physical incoming Bondi news.
- Complex Schwarzschild reflection coefficients.
- Complete second-order EEE scattering.
- Both signed-frequency difference channels.
- Full complex cyclic absorption kernels.
- Physical STF news extraction.
- QNM source-overlap integrals.
- Validated complex-frequency continuation.
- Reproducible uncertainty propagation.

Avoid unnecessary solver rewrites.

Any modified upstream code must have explicit provenance, tests and a scientifically justified reason for modification.

No approximate nonlinear source is permitted as primary physical evidence.

## Task 3 — Complete parity and physical-news validation

Close the remaining axial physical-news normalization issues inherited from Phase 1–2.

Explicitly derive and verify the physical incoming and outgoing axial master-to-news maps.

Validate:

- Complex reflection phase.
- Linear polar/axial absorption equality.
- Signed-frequency reality.
- Angular and parity projection.
- Allowed mixed-parity quadratic couplings.

The forbidden BBB absorption result must remain distinguishable from executed numerical controls.

If numerical forbidden-channel verification is required, implement the actual angular projection or an independently justified physical check.

Do not represent a hard-coded zero or an out-of-domain source call as a numerical GR experiment.

## Task 4 — Construct independent residue calculation paths

### Path A: Thermodynamic reconstruction

Implement recovery from the complete cubic absorption kernel, including all three cyclic contributions.

Support both:

1. Direct complex-contour evaluation of the complete cyclic kernel.
2. Real-frequency or finite-packet data reconstruction through the pole-cleared analytic function and explicitly controlled continuation.

The second method must report its analytic priors, conditioning and actual data requirements.

Do not claim practical reconstruction merely because exact analytic uniqueness was proved.

### Path B: Direct gravitational residue

Independently calculate the target physical nonlinear residue using:

- Complete Einstein-source overlap.
- Selected output Jost determinant derivative.
- Independent physical strain/news normalization.
- Parent amplitude normalization.
- Validated horizon and infinity contributions.

Do not obtain the direct reference by subtracting feedback terms from the complete cubic kernel or rearranging the theorem being tested.

### Validation requirement

The two paths must differ substantively in numerical implementation and evaluation strategy.

Shared physical inputs and published Einstein equations are allowed. Shared use of the final target identity as a computational shortcut is not allowed.

Use only approved nonheldout development cases.

## Task 5 — Validate the complex-frequency solver

Reproduce the Phase 3 selected-pole certificate.

Independently test:

- Fixed continuation sheet.
- Parent and output Jost solutions.
- Wronskian consistency.
- Homogeneous-solution rescaling.
- Full source overlap.
- All endpoint contributions.
- Regulator independence within the approved class.
- Reflection-factor nonvanishing.
- Feedback holomorphy.
- Precision stability.

Do not replace certified error bounds with differences between two arbitrary floating-point resolutions.

Where independent interval certification is not available, clearly distinguish estimated numerical uncertainty from a rigorous enclosure.

The frozen contour must remain unchanged. Any exploration of larger certified domains must be documented separately and must not redefine the frozen prediction without PI approval.

## Task 6 — Quantify practical reconstruction conditioning

Investigate the actual numerical conditioning of the selected-residue recovery problem.

The current certified inverse-reflection amplification bound of 1e19 establishes mathematical invertibility but is not a practical numerical accuracy estimate.

Compute or tightly enclose the actual relevant reflection factor and determinant derivative for the authorized development case.

Investigate:

- Required arithmetic precision.
- Sensitivity to complex kernel errors.
- Analytic-continuation instability.
- Finite-bandwidth error.
- Physical time-cutoff and DC-correction leakage.
- Sensitivity to analytic norm priors.

Produce a quantitative feasibility assessment for Phase 5.

If real-data reconstruction is numerically unstable, report its limitations rather than replacing it silently with direct access to complex-frequency data.

## Task 7 — Independent finite-wave-packet and time-domain validation

Complete the original PROJECT.md independent time-domain validation requirements.

Reuse or reproduce a validated physical time-domain second-order GR method.

An inverse Fourier transform of frequency-domain output is not an independent time-domain GR evolution.

Compare relevant physical complex waveform coefficients, finite-packet responses and cubic absorption contractions under matched boundary and extraction conventions.

Validate the perturbative scaling using genuinely independent physical outputs where required.

Do not treat a polynomial explicitly truncated at cubic order as independent evidence of cubic physical scaling.

If independent time-domain evolution cannot be obtained, report the relevant gate BLOCKED.

## Task 8 — Production readiness and error budget

For each major numerical observable, produce a complete error ledger covering:

- Radial integration.
- Temporal or spectral discretization.
- Inner and outer boundaries.
- Asymptotic tails.
- ODE/PDE tolerances.
- Arithmetic precision.
- Source extraction and regularization.
- Angular projection.
- Complex-frequency continuation.
- Cancellation.
- Physical normalization.

Execute the original Phase 4 regression and benchmark requirements.

Every mandatory gate must be supported by actual verifiable evidence.

A software-test PASS cannot replace a physical benchmark or mathematical certificate.

## Task 9 — Required handoff

Provide:

- Validated production solver.
- Complete test suite and actual execution logs.
- Independent solver/benchmark comparisons.
- Physical normalization ledger.
- Complex-frequency certification report.
- Reconstruction conditioning report.
- Finite-packet and independent time-domain validation report.
- Production-readiness assessment.
- Reproduction commands.
- Resource usage.
- Complete Phase 4 gate ledger.
- Detailed technical report and Chinese executive summary.

Suggested additional deliverables:

`reports/phase_04/CONDITIONING.md`

`reports/phase_04/INDEPENDENT_PATHS.md`

`reports/phase_04/PHASE5_READINESS.md`

`reports/phase_04/ERROR_BUDGET.md`

## Task 10 — GitHub checkpoint and stop condition

Create `research/phase-04` from:

`42f5940d966c18c761675c114a25a98363b44634`

Publish all necessary code, mathematical evidence, tests, benchmark data and reports to:

https://github.com/starpacker/BH-TI

Create `phase-04-review-v1`.

Verify the remote branch and tag against the final immutable commit.

Preserve all previous tags and failed experiments.

Do not execute Phase 5.

Do not evaluate the Phase 5 held-out nonlinear residue cases.

Do not weaken any original acceptance gate.

If a required numerical or physical validation is unavailable, report FAIL or BLOCKED.

The final Phase 4 objective is a genuinely validated and independently testable production framework capable of examining the Phase 3 theorem, not merely another successful execution of the existing proof code.

**AUTHORIZED: PHASE 4 ONLY.**