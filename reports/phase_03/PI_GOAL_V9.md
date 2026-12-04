# PI Decision — Phase 2 Approved; Phase 3 Authorized

**Project:** BH-TI — Breaking Black Hole Absorption Degeneracies through Nonlinear Gravitational Scattering

**Repository:** https://github.com/starpacker/BH-TI

**Approved Phase 2 commit:** `8a4ad39c2ca985cfb4329653ddbd06d65890d90b`

**Approved checkpoint:** `phase-02-review-v3`

**Decision: APPROVE PHASE 2; EXECUTE PHASE 3 ONLY.**

All original Phase 3 requirements in PROJECT.md remain binding. This instruction clarifies the scientific target in light of the successful physical GR calculations.

Do not modify PROJECT.md or weaken any acceptance criterion.

# PHASE 3 TARGET

## Establish a Schwarzschild-specific theorem of nonlinear thermodynamic identifiability and its fundamental limitations.

The project must now advance from numerical evidence of nonlinear absorption degeneracy breaking to a genuinely new theoretical result.

Phase 3 is the principal theoretical publication gate. Its purpose is not to produce additional frequency scans, a larger numerical dataset, or another generic projection theorem.

The central question is:

**Can specific nonlinear gravitational scattering information be recovered from the complete cubic absorption response using Schwarzschild-specific analytic and asymptotic structure, and which information remains fundamentally inaccessible?**

A rigorous positive reconstruction theorem or a rigorous black-hole-specific obstruction is required.

## 0. Starting evidence

Preserve the approved Phase 2 results and all historical evidence.

The complete physical EEE cyclic kernel is numerically resolved at T2–T4, while T1 remains below the preregistered nonzero threshold.

An independently assembled finite-packet contraction agrees with the complete K convolution and is resolved at approximately 18.3 times the estimated numerical uncertainty.

These are physical feasibility results, not continuous-frequency theorems.

The strong cyclic cancellation observed at T1 is a research clue. It is not evidence of an exact cancellation identity or an established low-frequency scaling law.

The previous approximate-source probe must never be used as physical GR evidence.

## 1. Formalize the continuous inverse problem — P3.1

Define explicitly:

- The physical incoming radiation space.
- The known complex Schwarzschild linear reflection operator R.
- The physical second-order Bondi-news response B.
- The complete cubic absorption kernel K.
- The admissible continuum response class.
- Angular, parity, exchange, reality, regularity and analytic constraints.
- Which Schwarzschild scattering structures are fixed as prior information.
- Which nonlinear response quantities remain unknown.
- The precise equivalence relation induced by complete cubic absorption measurements.
- The distinction between exact identifiability and stable numerical reconstruction.

The response class must contain more than one genuinely distinct admissible response.

Do not hold the complete Einstein source fixed and then claim that its unique solution constitutes an inverse-problem reconstruction.

Do not confuse different incoming histories within GR with different response operators or different theories of gravity.

**PASS condition:** An explicit, non-vacuous continuum inverse problem with well-defined observables, priors, unknowns, admissible responses and equivalence relations.

## 2. Primary route — Oriented retarded-pole isolation

Investigate the candidate developed in `theory/FEASIBILITY.md`.

Fix omega1 = a, set omega2 = s − a and omega3 = −s.

Use the complete physical cyclic response:

K(a,s−a,−s) = C1(a,s) + C2(a,s) + C3(a,s).

The explicit Jost denominator structure suggests that the retarded l=4 output pole at s=q4 may be unique to C3, whereas mirrored poles can be shared among all cyclic contributions.

This is a conjecture, not an established result.

### Task 2.1 — Analytic structure

Derive the complete meromorphic or otherwise appropriate local continuation of all three physical cyclic terms from the actual Schwarzschild scattering equations and the complete second-order Einstein source.

Identify:

- Parent-normalization denominators.
- Output Green-function denominators.
- Contracted reflection factors.
- Retarded and mirrored QNM poles.
- Branch points and cuts.
- Potential singularities of continued radial source integrals.
- Singularities or cancellations introduced by regularization and metric reconstruction.

Specify the analytic sheet and continuation path.

Do not obtain complex-frequency responses by applying real-frequency conjugation identities outside their domain of validity.

### Task 2.2 — Prove or refute pole isolation

Investigate whether a disk D around a specific simple l=4 QNM pole q4 exists such that:

C3(a,s) = g(a,s)/(s−q4) + h(a,s),

with nonzero g(a,q4), while C1 and C2 are holomorphic throughout D.

Prove the necessary statements:

1. Existence of the continued physical source response.
2. Isolation and simplicity of the selected QNM pole.
3. Nonvanishing of the target residue.
4. Holomorphy of both feedback contributions on the same domain.
5. Absence or explicit treatment of coincident source-integral singularities.
6. Independence of the physical residue from admissible regularization changes.

The explicit Jost denominators alone do not establish these results.

Use analytically justified regularization, contour deformation or another controlled continuation procedure when radial integrals cease to converge on the real radial contour.

### Task 2.3 — Reconstruction theorem

If pole isolation is established, derive:

Res K = Res C3.

Determine whether the physical target residue can be obtained by dividing by R4(−q4).

Establish analyticity, finiteness, nonvanishing and conditioning of this reflection factor.

Provide an explicit controlled neighborhood and a quantitative contamination bound, or a rigorously controlled asymptotic remainder.

State precisely whether the reconstructed object is:

- A QNM residue.
- A resonant contribution.
- A full nonlinear scattering channel.
- A restricted equivalence class.

Do not overclaim reconstruction of the regular background from recovery of a pole residue.

### Task 2.4 — Connection to thermodynamic measurements

Explain how the relevant complex-domain information is determined by physical real-frequency absorption data.

Distinguish:

- Exact noiseless identifiability.
- Conditional stability under analytic priors.
- Finite-precision practical reconstruction.

If reconstruction requires analytic continuation, specify sufficient uniqueness hypotheses and analyze the associated instability.

Do not assume that exact analytic uniqueness implies a stable inverse algorithm.

Address finite-bandwidth wave packets and specify the domain in which the theoretical reconstruction or residue-identification result is applicable.

### Task 2.5 — Falsification

Actively attempt to invalidate the proposed pole isolation through:

- Shared QNM poles.
- Coincident source singularities.
- Vanishing target residues.
- Reflection zeros.
- Soft-frequency and memory effects.
- Regulator dependence.
- Failure of uniform tail estimates.
- Failure of analytic continuation or an insufficient observable class.

A failed candidate must be recorded, not hidden or reformulated as a proved theorem.

## 3. Alternative route — Schwarzschild-specific obstruction

If the primary Route R cannot satisfy P3.2, pursue Route O.

Construct a nontrivial continuum response class that preserves a precisely specified collection of Schwarzschild-specific scattering constraints.

Seek two distinct admissible responses B1 and B2 satisfying:

P_R(B1) = P_R(B2)

for all allowed cubic absorption experiments.

The proof must explicitly establish which Schwarzschild analytic, asymptotic, angular and symmetry constraints both responses preserve.

A generic null-space construction, arbitrary redistribution among three complex terms, or finite-dimensional rank calculation is insufficient.

The obstruction must depend essentially on black hole scattering structure.

Do not claim that alternative response-class members are different vacuum Einstein solutions for identical initial data.

A particularly valuable outcome would be a rigorous separation between identifiable resonant information and non-identifiable nonresonant response information. This is an optional stronger result, not an assumption.

**P3.2 PASS condition:** Complete proof of Route R or Route O, satisfying the original PROJECT.md requirements. Every indispensable lemma must be proved. Numerical evidence alone is insufficient.

## 4. Exact continuum blindness theorem — P3.3

Complete the existing derivative-blindness construction at the physical tensor-mode level:

delta B(J,J) = lambda M d/du Q(RJ,RJ).

Construct an explicit nonzero angular trilinear invariant and its associated bilinear map Q using physical STF tensor harmonics.

Prove the total-derivative cancellation for the specified continuum input space.

Explicitly verify:

- Nonzero response modification for at least one admissible input.
- Reality and signed-frequency consistency.
- Input exchange symmetry.
- Rotational covariance.
- Parity.
- Time-translation invariance.
- Regularity, boundary decay and integrability.
- Zero-frequency and memory behavior.
- The precise causal limitations of the scattering-time description.

Determine whether the deformation belongs to the more restrictive response class used in P3.1 and P3.2.

If it does not preserve all required Schwarzschild constraints, state that limitation.

The construction must remain labeled RESPONSE_LEVEL_NOT_GR unless a physically consistent field-equation realization is independently established.

A general derivative-blindness identity cannot substitute for the Schwarzschild-specific theorem required by P3.2.

## 5. Secondary theoretical investigation — cyclic cancellation

Investigate whether the strong cancellation observed at T1 has a controlled low-frequency explanation.

This is subordinate to the mandatory Route R/O theorem, not a new project.

If useful, derive the simultaneous or asymmetric low-frequency expansion of the complete physical cyclic products.

Use the full Einstein source and physical news normalization.

Investigate whether leading terms cancel because of a structural identity, symmetry, asymptotic matching relation or energy-conservation constraint.

Any proposed scaling law must be derived, not inferred from the four Phase 2 data points.

Do not claim that small K proves an exact zero or that one nonzero scattering channel establishes nonzero total absorption.

## 6. Adversarial mathematical review — P3.4

Perform a dedicated counterexample search.

For every proposed theorem, provide:

- Exact assumptions.
- Proof dependencies.
- Candidate counterexamples.
- The strongest remaining objection.
- Whether each objection is resolved.
- The narrowest valid theorem statement.

Test whether the theorem is merely a generic property of meromorphic functions or tensor symmetrization.

Identify the specific Schwarzschild equation, analytic structure or physical constraint that makes the result nontrivial.

Record all failed proof attempts and invalidated conjectures.

Unresolved assumptions must not be promoted to established lemmas.

## 7. Freeze a new physical prediction — P3.5

Derive at least one quantitative, independently testable prediction or exact discriminant before Phase 5 production experiments.

Possible outcomes include:

- A rigorously controlled channel-isolation asymptotic law.
- An exact residue-identification relation with conditioning bounds.
- A physically derived low-frequency cancellation scaling.
- A constructive continuum obstruction preserving specified Schwarzschild constraints.

The selected prediction must arise from the completed Phase 3 theorem.

Freeze in `configs/frozen_predictions.yaml`:

- The theorem reference.
- Exact formula or discriminant.
- Parameter domain.
- Constants and error bounds, where applicable.
- Finite-bandwidth conditions.
- At least five specified validation parameter values, including at least three designated held-out values, consistent with the original Phase 5 protocol.
- Numerical and physical failure conditions.
- Required independent comparison path.

Preserve the frozen prediction unchanged for Phase 5 unless explicit PI authorization approves a recorded scientific amendment.

Do not use later numerical results to tune the theoretical target retrospectively.

## 8. Required deliverables

At minimum, provide all original PROJECT.md deliverables:

- `theory/IDENTIFIABILITY.tex`
- `theory/BLINDNESS.tex`
- `theory/COUNTEREXAMPLES.md`
- `configs/frozen_predictions.yaml`
- Phase 3 technical report and gate ledger.

Additionally provide:

- `theory/ANALYTIC_STRUCTURE.md`
- `theory/PROOF_DEPENDENCIES.md`
- `literature/phase3_novelty_audit.md`
- `reports/phase_03/REPORT.md`
- `reports/phase_03/EXECUTIVE_SUMMARY_ZH.md`
- `reports/phase_03/REFEREE_SELF_REVIEW.md`
- `reports/phase_03/ARTIFACTS.md`
- `reports/phase_03/gates.json`

The literature audit must specifically address the actual theorem obtained, including inverse scattering, nonlinear resonance identifiability, analytic continuation and energy-preserving response transformations.

A complete proof must be readable independently of agent reasoning logs.

Any supporting numerical or symbolic check must include executable code, raw results, actual logs, assumptions and reproducibility instructions.

## 9. Scientific acceptance criteria

P3.1: Explicit non-vacuous continuum inverse problem.

P3.2: Complete black-hole-specific Route R or Route O proof.

P3.3: Exact continuum blindness with an explicit nonzero tensor response and rigorously stated limitations.

P3.4: Documented adversarial counterexample search addressing all major analytical risks.

P3.5: Frozen theorem-derived quantitative prediction or exact discriminant.

P3.GH: Complete immutable GitHub checkpoint.

P3.2 is non-compensatory.

No amount of additional numerical data, successful algebra tests, elegant exposition or generic mathematical identities can compensate for failure to establish a genuinely black-hole-specific theorem.

If P3.2 fails, report FAIL or BLOCKED and request PI review. Do not advance to production computation.

## 10. GitHub and stop condition

Create `research/phase-03` from the approved commit:

`8a4ad39c2ca985cfb4329653ddbd06d65890d90b`

Preserve all previous branches, checkpoints and failure records.

Publish complete Phase 3 evidence to:

https://github.com/starpacker/BH-TI

Create an immutable `phase-03-review-v1` checkpoint and verify both remote branch and tag against the final full SHA.

Provide pinned links to the full proofs, gate ledger, prediction file, adversarial review and reproducibility evidence.

Limited numerical calculations are authorized only to investigate or falsify the analytical candidates. Do not execute the full Phase 4 or Phase 5 numerical program.

Do not execute Phase 4 without explicit PI approval.

**The desired outcome is not simply a nonzero nonlinear absorption response. It is a theorem establishing what gravitational information nonlinear black hole thermodynamic measurements can and cannot recover, with Schwarzschild scattering physics essential to the conclusion.**

**AUTHORIZED: PHASE 3 ONLY.**