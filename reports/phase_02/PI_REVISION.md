# PI Decision — Phase 2 Rejected: Mandatory Pure-GR Revision

**Repository:** https://github.com/starpacker/BH-TI

**Reviewed commit:** `a54b86750c2a617dc5e8aaba1680a90870aae9b0`

**Decision: PHASE 2 NOT APPROVED. REVISE PHASE 2 ONLY. DO NOT EXECUTE PHASE 3.**

The independent source-code review identified fundamental discrepancies between the required pure-GR feasibility experiment and the actual numerical implementation.

The reported nonzero cubic absorption results are not accepted as evidence of nonzero cubic absorption in vacuum general relativity.

Preserve all existing artifacts and failed attempts. Reclassify the current numerical results as `UNVALIDATED_APPROXIMATE_SOURCE_PROBE`.

Do not delete or overwrite the historical checkpoint.

## Task 1 — Replace the unvalidated quadratic source

The current implementation in `src/p2_rwz_probe.py` uses:

`src = w3j * (f_arr / r_arr**2) * (dpsi1 * dpsi2 - om1 * om2 * psi1 * psi2)`

No complete derivation or controlled error estimate establishes that this expression represents the required second-order Einstein source.

This is insufficient for P2.1 and P2.2.

Prioritize reuse of the complete published second-order Schwarzschild scattering framework, particularly the Bucciotti et al. implementation and the Brizuela–Martín-García–Tiglio formalism.

For the selected EEE channel, document:

- Exact upstream repository and immutable version.
- Relevant source equations and equation numbers.
- Complete quadratic Einstein source.
- Angular coupling and radial coefficient conventions.
- Source regularization.
- Second-order metric reconstruction.
- Physical incoming and outgoing boundary conditions.

Do not defer the physical validity of the quadratic source to Phase 4.

Phase 2 requires a minimal but physically valid GR calculation. Phase 4 concerns the broader validated production solver.

**PASS condition:** Every nonlinear coefficient used for the primary feasibility result originates from a complete, physically justified second-order Einstein calculation, or from a controlled approximation with a rigorous error bound sufficient for the nonzero-response claim.

An unsupported leading-order source, toy model, or phenomenological interaction is an automatic FAIL.

## Task 2 — Correct the Green-function normalization

The current solver returns the unit-incoming-amplitude solution:

`psi_normalized = psi_horizon / A_in = T * psi_horizon`

However, the Green-function integral uses the Wronskian corresponding to the horizon-normalized solution:

`W = 2j * omega / T`

These conventions are inconsistent.

Derive the Green function from explicitly normalized homogeneous solutions.

If using the unit-incoming-amplitude horizon solution and a unit-outgoing-amplitude infinity solution, the asymptotic Wronskian is `2j * omega`.

Alternatively, use the horizon-normalized solution consistently with `W = 2j * omega / T`.

Include an independent normalization-invariance test.

Rescale either homogeneous solution by arbitrary nonzero complex constants and verify that the physical outgoing response remains unchanged.

**PASS condition:** The physical Green-function result is invariant under homogeneous-solution rescaling within the declared numerical tolerance. The Wronskian is independently verified.

## Task 3 — Complete physical Bondi-news extraction

Do not identify a second-order master-variable amplitude with the physical Bondi-news response.

Derive the conversion from incoming physical news to first-order master variables, and from the second-order master solution to outgoing physical news.

Include all necessary second-order reconstruction and regularization corrections.

Explicitly account for:

- Frequency factors.
- Angular normalization.
- Perturbative factorial conventions.
- Input exchange factors.
- Signed-frequency reality.
- Complex phase conventions.
- Nonlinear gauge and asymptotic extraction terms.

The physical second-order kernel must be defined consistently for all three cyclic channels.

**PASS condition:** A complete equation-level normalization crosswalk exists, and every coefficient entering the cubic absorption kernel is expressed in the same physical Bondi-news convention.

## Task 4 — Reproduce a published physical benchmark

Before interpreting any new cubic absorption result, reproduce at least one published complex second-order Schwarzschild scattering coefficient for the relevant EEE sector.

Match both amplitude and phase, after explicitly reconciling conventions.

If the published benchmark does not provide a complex coefficient, obtain an independent validated complex-response reference or an equivalent independent calculation.

Do not use linear flux conservation as a substitute for validating nonlinear scattering.

**PASS condition:** The physical benchmark agrees within the original PROJECT.md requirements or a stricter justified tolerance. Any unresolved normalization or phase discrepancy is BLOCKED.

## Task 5 — Recompute the preregistered triads

Preserve the original T1–T4 frequency choices.

Recompute all three physical cyclic terms for at least three preregistered EEE triads, as required by PROJECT.md.

Save:

- Complete complex linear reflection coefficients.
- Complete complex physical quadratic scattering coefficients.
- C1, C2, C3.
- Full K.
- Individual uncertainty estimates.
- Propagated uncertainty of K.
- Cancellation ratio.

Do not select only favorable frequency points.

Additional exploratory triads must be separately labeled.

For BBB, distinguish an analytically established selection-rule zero from an actually executed numerical control. Do not report printed constants as numerical experiments.

**PASS condition:** At least one complete physical GR cyclic response is nonzero by more than ten times its justified total numerical uncertainty, with all original Phase 2 gates satisfied.

## Task 6 — Establish a credible numerical error budget

The difference between N=4000 and N=8000 is not a complete uncertainty estimate.

Independently investigate:

- Radial grid resolution.
- ODE solver tolerances.
- Horizon truncation.
- Outer-boundary truncation.
- Asymptotic matching.
- Source integration tails.
- Green-function normalization.
- Complex phase accuracy.
- Benchmark discrepancies.

Propagate relevant uncertainties into the complete cyclic sum.

Use at least three resolution levels for the decisive numerical convergence study.

Do not describe model-form uncertainty as negligible without evidence.

**PASS condition:** The claimed nonzero K survives all relevant numerical and physical uncertainty checks.

## Task 7 — Strengthen the Phase 3 feasibility assessment

Revisit Route R and Route O only after obtaining physically valid GR response data.

The current QNM-enhancement conjecture is insufficient by itself.

Provide a concrete candidate analytical mechanism based on Schwarzschild scattering structure.

Investigate whether poles are shared across the cyclic contributions and whether the proposed channel isolation survives this sharing.

Do not claim that a numerical dominance observation constitutes a continuous-frequency theorem.

Do not execute the full Phase 3 research program.

**PASS condition:** A concrete black-hole-specific theorem candidate, its mathematical assumptions, and an explicit falsification route are documented.

## Task 8 — Evidence integrity and GitHub checkpoint

Update the gate ledger immediately to reflect the failed scientific gates.

Preserve the original approximate-source results and their provenance.

Record all corrections, failed attempts, and benchmark comparisons.

Synchronize REPORT.md, STATUS.md, gates.json, and ARTIFACTS.md.

Publish the revised Phase 2 evidence on `research/phase-02`.

Create a new review tag, preferably `phase-02-review-v2`, without moving or deleting earlier tags.

Verify the remote checkpoint and provide immutable evidence links.

## Non-negotiable restrictions

- Do not execute Phase 3.
- Do not modify PROJECT.md.
- Do not weaken any acceptance criterion.
- Do not relabel approximate-source calculations as pure GR.
- Do not use grid convergence to conceal physical-model errors.
- Do not use hard-coded symmetry zeros as executed numerical controls.
- Do not claim success solely because all software tests pass.
- Do not hide negative results.

If the complete physical GR calculation is unavailable, report BLOCKED.

If the corrected complete cyclic response is consistent with zero, report the result honestly and investigate the cancellation mechanism within the authorized scope.

A scientifically valid negative result is preferable to an invalid positive result.

## Required handoff

Provide a point-by-point response to this referee report, complete corrected code, source provenance, benchmark results, raw numerical data, error analysis, reproduction commands, revised gate ledger, technical report, Chinese executive summary, and the full immutable GitHub commit SHA.

**STOPPED — AWAITING PI RE-REVIEW.**