# PI Decision — Phase 3 Rejected Again: Causal Physical Admissibility Revision

**Repository:** https://github.com/starpacker/BH-TI

**Reviewed commit:** `c6442b78dbf3400ad05a548061a1769d797e2ee5`

**Reviewed checkpoint:** `phase-03-review-v7`

**Decision: PHASE 3 NOT APPROVED. REVISE PHASE 3 ONLY. DO NOT EXECUTE PHASE 4.**

The revised scalar-Gaunt blindness construction is accepted as a response-level mathematical result.

However, the proposed Route O obstruction does not satisfy the required physical admissibility conditions because its Gaussian frequency multiplier violates causal response requirements and its Schwarzschild-specific source/asymptotic realization has not been established.

The numerical Route O validation uses a toy reflection coefficient and does not establish physical Schwarzschild admissibility.

## Task 1 — Preserve the valid blindness theorem

Keep the scalar-Gaunt STF construction.

Preserve the negative Cayley-Hamilton result.

Preserve the exact total-derivative cancellation and the explicit `RESPONSE_LEVEL_NOT_GR` qualification.

Do not repeat or unnecessarily redesign this proof.

Clearly distinguish the validity of P3.3 from the unproved Route O membership claim.

## Task 2 — Establish a causal continuum response class

Define the physical response class with explicit:

- Retarded Volterra support.
- Fourier–Laplace analyticity.
- Appropriate upper-half-plane growth bounds for tempered causal responses.
- Schwarzschild parent Jost singularities.
- Output Green-function singularities.
- Zero-frequency branch structures.
- High-frequency asymptotics.
- Source-overlap and radial regularization requirements.
- Reality, parity, exchange and rotational constraints.

Prove that the physical Phase 2 GR response belongs to the specified class under the declared assumptions.

Do not define the admissible class solely to include a desired counterexample.

## Task 3 — Repair or abandon the Gaussian Route O deformation

The current multiplier

Phi = exp[-M²(w1²+w2²+w3²)]

must not be described as causal.

Its inverse Fourier transform has noncompact support in both time directions, and it grows superexponentially in imaginary-frequency directions.

Investigate whether a nonzero symmetric causal response deformation can satisfy the exact cubic cancellation identity while preserving the required Schwarzschild analytic and asymptotic constraints.

The original local derivative construction is a candidate, but its membership in the strict physical response class must be independently established.

A polynomial, rational or other replacement multiplier is not automatically admissible.

For every proposed replacement, explicitly prove:

1. Causal support.
2. Upper-half-plane analyticity and growth.
3. Signed-frequency reality.
4. All angular and parity constraints.
5. Absence of prohibited singularities.
6. Required high-frequency asymptotics.
7. Compatibility with the declared Schwarzschild source-overlap structure.
8. Nonzero waveform modification.
9. Exact cancellation of the complete cyclic absorption response.

If no admissible deformation can be established, report Route O BLOCKED.

## Task 4 — Establish genuine Schwarzschild specificity

Multiplying an arbitrary nonlinear response by Schwarzschild reflection factors does not automatically establish a black-hole-specific physical theorem.

Show precisely which property of Schwarzschild scattering is essential to the obstruction.

If the result is actually valid for arbitrary linear scattering operators R, state that honestly and assess whether it meets the PRL objective.

Do not claim that a generic nonlinear scalar-projection null direction is a new black-hole discovery.

## Task 5 — Rebuild independent validation

The current toy reflection function is acceptable only for algebraic unit tests.

Use actual physical Schwarzschild reflection data for all claimed Schwarzschild examples.

Implement independent:

A. Time-domain response evaluation.

B. Signed-frequency cyclic-kernel evaluation.

C. Physical STF angular-mode evaluation.

Demonstrate that the response modification is nonzero while the complete cyclic absorption difference vanishes.

Include finite-energy packets, boundary decay and causality checks.

Do not use the same algebraic expression as both supposedly independent validation paths.

## Task 6 — Reassess Route R honestly

Keep the split-Jost QNM argument as CONDITIONAL_CANDIDATE_NOT_PROVED unless every source-integral continuation lemma is actually established.

Remove all unsupported PROVED labels from L2–L5.

Do not infer nonzero QNM residues from a nonzero Wigner coefficient or a nonzero real-frequency response.

Do not infer reflection-factor nonvanishing from absence of bound states.

## Task 7 — Correct Phase 3 predictions and evidence

The current exact cancellation identity may be retained as a mathematical prediction, but it cannot be presented as an independently validated Schwarzschild physical prediction.

Replace the Gaussian-based frozen prediction only after a causal admissible theorem has been established.

Any new prediction must be derived before its independent numerical validation.

Preserve all historical predictions and failed constructions.

Update COUNTEREXAMPLES.md to include the Gaussian causality failure, high-frequency growth, source-overlap mismatch, and toy-reflection limitation.

Synchronize REPORT.md, STATUS.md, ARTIFACTS.md, gates.json and PROOF_DEPENDENCIES.md.

Route R and Route O must have consistent statuses in every file.

## Task 8 — Final decision and checkpoint

Publish the revised evidence on `research/phase-03`.

Create `phase-03-review-v8` without moving or deleting earlier tags.

Verify the remote branch and tag against the full final commit SHA.

Provide a complete referee response, mathematical proofs, executable independent tests, raw logs, updated gate ledger and Chinese executive summary.

Do not execute Phase 4.

Do not weaken PROJECT.md.

P3.2 remains non-compensatory.

If neither Route R nor a causally admissible Schwarzschild-specific Route O can be proved, report FAIL or BLOCKED and request a PI decision on the research direction.

**STOPPED — AWAITING PI RE-REVIEW.**