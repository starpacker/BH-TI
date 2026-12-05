# PI Decision — Phase 4 Approved; Phase 5 Authorized

**Project:** BH-TI

**Repository:** https://github.com/starpacker/BH-TI

**Approved checkpoint:** `phase-04-review-v1`

**Approved commit:** `e467c7a84957d9efb86e5d2843821b356d01c34f`

**Decision: APPROVE PHASE 4; EXECUTE PHASE 5 ONLY.**

All original Phase 5 acceptance gates in PROJECT.md remain binding.

# PHASE 5 TARGET

## Deliver decisive, publication-level physical evidence for nonlinear Schwarzschild absorption degeneracy breaking, selected QNM residue identifiability, and the limitations of thermodynamic observability.

Phase 5 is the final principal scientific experiment stage.

Its objective is to generate the actual physical results, uncertainty-controlled datasets, and publication-quality figures needed for a competitive PRL manuscript.

Do not replace the original scientific targets with successful solver demonstrations.

## Task 0 — Preserve the approved research baseline

Create `research/phase-05` from the approved Phase 4 commit.

Preserve without modification:

- PROJECT.md.
- The Phase 3 theorem and physical response-class assumptions.
- `configs/frozen_predictions.yaml`.
- The certified selected QNM pole and continuation sheet.
- All five frozen parameters and three held-out labels.
- Approved Phase 2–4 physical evidence.
- All historical failed experiments, negative findings and review tags.

Route O remains BLOCKED.

The scalar-Gaunt derivative-blindness result remains RESPONSE_LEVEL_NOT_GR.

Do not claim that physical nonresonant response information has been proved fundamentally inaccessible.

## Task 1 — Preregister the complete Phase 5 campaign

Before any production computation, commit `configs/p5_preregister.yaml`.

Specify:

- All input frequencies and angular channels.
- At least nine valid primary frequency pairs.
- At least three independently specified held-out frequency pairs.
- At least sixteen closure-phase points.
- At least two finite-packet bandwidths.
- Exact physical incoming-news normalization.
- Compact-time input construction and zero-DC correction.
- Frequency leakage and soft-region treatment.
- Numerical resolution hierarchy.
- Boundary, truncation and precision variations.
- Independent evaluation methods.
- Frozen nonzero thresholds and absolute error scales.
- Resource requirements and execution sequence.

The existing Phase 3 frozen predictions are immutable.

Record the preregistration commit before executing held-out nonlinear computations.

Do not tune the experimental target retrospectively.

## Task 2 — Experiment A: Nonlinear Chandrasekhar absorption degeneracy breaking

Construct physically flux-matched EEE and BBB incident histories in the selected even-l sector.

Use the validated axial and polar Bondi-news conventions, not equal master-variable amplitudes.

For every preregistered frequency pair:

1. Compute the complete quadratic absorption.
2. Evaluate all three complex cyclic cubic contributions.
3. Perform the closure-phase scan.
4. Independently evaluate the cubic mixed contraction.
5. Propagate all relevant absolute uncertainties.
6. Report the actual duality defect.

Include the allowed mixed-parity channels and the appropriate forbidden odd-axial channels required by PROJECT.md.

Keep analytic selection-rule zeros distinct from numerical zero measurements.

Produce at least two distinct finite-energy GR witnesses, including a held-out frequency pair and a second bandwidth, with:

- Analytically matched quadratic absorption.
- Numerical agreement at the original tolerance.
- Resolved cubic absorption difference greater than ten times its propagated uncertainty.
- No unequal incoming-energy explanation.
- No missing cyclic contribution.
- No explanation by background isometries or residual frame redundancy.

Do not assume a nonzero sinusoidal phase response. Derive and verify it from actual complete Einstein scattering.

**Required gates: P5.1, P5.2, P5.3.**

## Task 3 — Experiment B: Frozen QNM residue theorem validation

This is the highest-priority Phase 5 theoretical prediction test.

Evaluate all five frozen values:

- a = 0.21.
- a = 0.23 — held out.
- a = 0.25 — approved development anchor.
- a = 0.27 — held out.
- a = 0.29 — held out.

Use the selected QNM pole, exact binary center, prescribed contour and analytic domain in the immutable frozen prediction.

### B1. Complete cyclic complex-contour path

Independently calculate the full physical kernel:

K = C1 + C2 + C3.

Retain every complex contribution separately.

Extract the target residue from the complete cyclic contour, including both difference-frequency feedbacks.

Do not obtain the complete kernel from the target residue or impose the identity being tested.

### B2. Direct gravitational path

Compute the physical target residue independently using the complete Einstein-source overlap, Jost determinant derivative, parent normalization and physical Bondi-news extraction.

Use the validated independent Path B.

Do not use the Path A answer as an input or fitting target.

### B3. Quantitative comparison

For every frozen parameter, report:

- The complex Path A residue.
- The complex Path B residue.
- Their absolute and relative complex discrepancy.
- Phase discrepancy where resolved.
- Absolute uncertainties for both paths.
- Actual reflection-factor division conditioning.
- Individual feedback contour contributions.
- The complete discriminant and uncertainty.
- Resolution, precision, regulator and boundary sensitivity.

Retain unresolved and negative cases.

Do not change the frozen contour, parameter values or physical prediction.

### B4. Physical real-frequency and finite-packet data

The Phase 4 result established that all fifteen tested practical noisy continuation cases were unresolved.

Do not hide this finding.

Investigate whether physical real-frequency absorption data and finite-energy wave-packet measurements can meaningfully constrain the selected residue under the proved analytic priors.

Use independently justified norm bounds or clearly identified conditional assumptions.

Quantify:

- Input bandwidth.
- Time-support and DC-correction leakage.
- Actual data uncertainty.
- Analytic continuation amplification.
- The achievable target-residue uncertainty.
- Measurement precision required for a resolved reconstruction.

Prioritize a scientifically meaningful result over exhaustive parameter tuning.

Do not substitute direct complex-frequency access for physical real-frequency absorption measurements.

If practical reconstruction remains unresolved, document the quantitative limitation and distinguish it from exact mathematical non-identifiability.

**P5.4 acceptance:** Satisfy the original frozen-theorem validation requirements, including independent held-out comparisons and the finite-bandwidth component. If an indispensable required component remains unresolved, explicitly report BLOCKED or FAIL and request PI decision. Do not unilaterally waive it.

## Task 4 — Experiment C: Exact response-level blindness

Use the approved scalar-Gaunt invariant and physical STF tensor construction.

Use actual Schwarzschild linear reflection, not a toy reflection model.

Test at least six diverse deterministic admissible packets, including one held-out packet.

Independently evaluate:

A. The nonzero physical-mode response modification.

B. Its time-domain cubic absorption contraction.

C. The signed-frequency cyclic-kernel difference.

Verify waveform-change significance greater than ten times its numerical uncertainty.

Verify the cubic change is consistent with zero and no greater than 1e-3 of the preregistered nonzero cubic scale.

Preserve the continuum analytical proof.

All outputs must carry the label RESPONSE_LEVEL_NOT_GR.

Do not imply that the constructed response solves modified gravitational field equations or belongs to the stricter causal Schwarzschild inverse class.

**Required gate: P5.5.**

## Task 5 — Experiment D1: Restricted-control information blindness in pure GR

Construct incident radiation using only the selected m=±2 parent modes.

Prove the relevant rotation maps J to −J, so all odd-order total absorption coefficients vanish.

Using the complete Einstein source, compute a resolved nonzero second-order (4,4) physical outgoing news mode.

Require its waveform signal to exceed ten times the estimated uncertainty.

Then introduce an independent (4,4) reference wave and demonstrate a resolved nonzero complete aggregate cubic absorption response.

Include all cyclic feedbacks.

Do not identify the entire aggregate response with only one nonlinear scattering channel.

**Required gate: P5.6.**

## Task 6 — Experiment D2: Non-symmetry observational degeneracy in pure GR

Construct a physical incident family J(Phi1,Phi2) with two genuinely independent closure phases.

Control cross-triad interactions and finite-band frequency leakage.

Ensure all histories have identical physical incident spectra and analytically identical quadratic absorption.

Establish the existence of a regular equal-cubic-absorption curve through an implicit-function argument or another rigorous method.

Identify two distinct histories on that curve.

Use explicit rotational and time-translation invariant signatures to exclude equivalence under background symmetries and residual frame freedom.

Freeze the two selected histories before the higher-resolution confirmation run.

Demonstrate:

- Analytically matched A2.
- A3 difference within combined uncertainty.
- A3 difference no greater than 1e-3 of the frozen nonzero cubic scale.
- Resolved difference in physical second-order outgoing Bondi news greater than ten times combined waveform uncertainty.

Different linear incident waveforms alone are not sufficient.

Do not claim nonuniqueness of the fixed Einstein scattering operator.

Do not claim equality of exact finite-amplitude entropy or all higher-order observables.

**Required gate: P5.7.**

## Task 7 — Complete publication-level error control

Apply the validated Phase 4 numerical infrastructure to every central experiment.

Use at least three independent resolution levels and appropriate boundary/tail controls.

Propagate uncertainty before cancellation, retaining absolute complex errors for each cyclic contribution.

Do not interpret nominal cross-solver agreement as a rigorous total-error certificate.

Distinguish:

- Rigorous mathematical enclosures.
- Certified conditional error components.
- Empirical numerical uncertainty.
- Unresolved physical or reconstruction errors.

Preserve the T1 unresolved result and all negative controls.

Do not discard unsuccessful production cases.

**Required gate: P5.8.**

## Task 8 — Generate manuscript-ready scientific evidence

Produce four principal figures with reproducible plotting scripts and machine-readable underlying data.

### Figure 1 — Nonlinear absorption degeneracy breaking

Matched linear absorption and resolved nonlinear polar/axial differences.

Include phase dependence, independent finite packets and uncertainty.

### Figure 2 — Selected Schwarzschild pole structure

Show the actual complete cyclic contributions, their distinct analytic structures, and the exact target-pole isolation mechanism.

Clearly distinguish mathematical certificates from numerical visualization.

### Figure 3 — Independent nonlinear residue reconstruction

Compare complete complex-contour thermodynamic residues with direct gravitational residues at all five frozen parameters.

Identify held-out points explicitly.

Include an independent panel or table showing the actual limitations of real-frequency and finite-bandwidth reconstruction.

Do not present complex-contour verification as successful experimental real-data inversion.

### Figure 4 — Information blindness and pure-GR observational degeneracy

Show the restricted-control reference-wave experiment and the non-symmetry equal-absorption histories, with physically distinct second-order outgoing radiation.

Keep the general response-level blindness example separately labeled.

All manuscript figures must contain actual validated results.

No illustrative synthetic curves may be passed off as physical data.

## Task 9 — Prepare the publication evidence package

Provide at minimum:

- `configs/p5_preregister.yaml`
- `results/phase05/`
- `data/raw/p5/`
- `figures/phase05/`
- `reports/phase_05/REPORT.md`
- `reports/phase_05/EXECUTIVE_SUMMARY_ZH.md`
- `reports/phase_05/ERROR_BUDGET.md`
- `reports/phase_05/FROZEN_PREDICTION_VALIDATION.md`
- `reports/phase_05/PHYSICAL_WITNESSES.md`
- `reports/phase_05/CLAIM_EVIDENCE_MATRIX.md`
- `reports/phase_05/REFEREE_SELF_REVIEW.md`
- `reports/phase_05/ARTIFACTS.md`
- `reports/phase_05/gates.json`

Update REPRODUCE.md with exact commands, dependencies, run IDs and resource usage.

Every claim in the proposed manuscript must be mapped to its precise theorem, physical data, uncertainty budget and reproducibility evidence.

Do not write the final PRL manuscript yet. That is Phase 7.

## Task 10 — Mandatory scientific integrity and stop conditions

P5.1 through P5.8 remain binding.

No gate may be satisfied by an unrelated achievement.

Do not:

- Modify PROJECT.md.
- Modify frozen Phase 3 predictions.
- Suppress held-out failures.
- Claim practical inversion from exact uniqueness alone.
- Use complex-frequency access as undisclosed real-frequency evidence.
- Claim a physically admissible Route O obstruction.
- Use synthetic dark responses as pure-GR witnesses.
- Treat software-test counts as independent scientific discoveries.
- Hide numerical uncertainty or unisolated errors.
- Alter scientific thresholds after seeing the results.

If a required gate fails, preserve the evidence and report the correct scientific status.

The desired outcome is a complete, scientifically defensible evidence package suitable for the final Phase 6 adversarial audit.

## Task 11 — GitHub checkpoint

Publish all Phase 5 research evidence to:

https://github.com/starpacker/BH-TI

Create:

- Branch: `research/phase-05`.
- Immutable checkpoint: `phase-05-review-v1`.

Verify the remote branch and tag against the final full SHA.

Preserve all previous review tags and protected files.

Provide immutable links to all principal datasets, figures, gate ledgers and technical reports.

Stop after Phase 5.

Do not execute Phase 6 without explicit PI approval.

**AUTHORIZED: PHASE 5 ONLY.**