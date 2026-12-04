# PI Decision — Phase 1 Conditional Approval and Phase 2 Authorization

**Repository:** https://github.com/starpacker/BH-TI

**Reviewed commit:** `0a90fc412bbf09eb93d4ad327bda9e32d4a8a756`

**Decision: PHASE 1 CONDITIONALLY APPROVED. EXECUTE PHASE 2 ONLY, SUBJECT TO THE MANDATORY PREFLIGHT BELOW.**

The independent review accepts the principal Phase 1 analytical framework, including:

- Global Bondi energy balance.
- Cubic absorption and entropy response.
- Quartic Kerr endpoint corrections.
- Corrected horizon area derivation.
- Full signed-frequency cyclic response.
- Chandrasekhar master-variable scattering relations.
- All-odd-order vanishing for even-l axial inputs.
- Continuous response-level derivative blindness.
- Even-m and odd-m algebraic consistency fixtures.

Do not restart Phase 1. Preserve its accepted results and all previous checkpoints.

## 0. Mandatory Preflight

Before interpreting any physical scattering coefficient, close the following normalization and reporting issues.

### 0.1 Physical Bondi news conventions

Correct the Fourier derivative inconsistency in `theory/DUALITY.tex`.

Under the adopted exp(-i omega t) convention, both advanced-time and retarded-time derivatives correspond to -i omega. Distinguish these from the opposite radial derivative signs of incoming and outgoing waves.

Derive the master-to-news conversion directly from the selected physical metric reconstruction and tensor-harmonic conventions.

Do not mix spin-weighted complex strain coefficients with real STF tensor news coefficients.

Explicitly verify the signed-frequency reality condition for every conversion coefficient.

A simultaneous sign change of both incoming and outgoing master variables does not change their reflection-amplitude ratio.

The initial EEE feasibility calculation may proceed once its own polar normalization is fully established. Do not interpret axial or mixed-parity results until the corresponding conventions are closed.

### 0.2 Reporting synchronization

Synchronize REPORT.md, STATUS.md, gates.json, and ARTIFACTS.md.

The current files still contain stale v1 checkpoint references and obsolete GitHub authentication blockers.

Preserve historical failures but remove resolved issues from the active blocker list.

Record the normalization corrections and their evidence in the Phase 2 report.

## 1. Execute Phase 2 According to PROJECT.md

All original Phase 2 requirements and acceptance gates remain binding.

The central scientific objective is to determine whether the complete cubic absorption kernel is nonzero in actual vacuum GR.

Do not substitute a phenomenological quadratic kernel, algebraic fixture, toy model, or isolated sum-frequency coupling for the full GR result.

## 2. Obtain the Complete GR Frequency Triplet

Use the physical channel

(2,2) + (2,2) ↔ (4,4).

Compute or obtain from a validated second-order Einstein scattering framework:

- The complex linear reflection amplitudes.
- The sum-frequency quadratic scattering response.
- Both difference-frequency feedback responses.
- All angular coupling coefficients.
- The physical master-to-Bondi-news conversion factors.

Preserve all complex phases and signed-frequency conventions.

Document the conversion from published strain-normalized scattering coefficients to the physical news kernel.

Do not infer a difference-frequency response by complex conjugating an unrelated sum-frequency coefficient.

## 3. Evaluate the Full Cubic Absorption Kernel

Compute

K = C1 + C2 + C3.

Save every complex cyclic contribution separately.

For every tested frequency triplet, report:

- Re(C1), Im(C1).
- Re(C2), Im(C2).
- Re(C3), Im(C3).
- Re(K), Im(K), |K|.
- Individual numerical uncertainty estimates.
- Propagated uncertainty of the complete sum.
- Cancellation ratio |K| / (|C1| + |C2| + |C3|), when defined.

A nonzero individual coupling is not sufficient evidence of nonzero cubic absorption.

## 4. Falsification and Numerical Reliability

Preregister the initial frequency triplets and preserve all results, including unsuccessful evaluations.

Investigate numerical cancellation, boundary-condition errors, phase inconsistencies, and source normalization errors.

Distinguish:

- A resolved nonzero complete response.
- A response consistent with zero within numerical uncertainty.
- A solver or normalization failure.
- An analytically established exact cancellation.

Do not interpret a finite unsuccessful frequency search as proof of an identically vanishing continuum kernel.

Use independent convergence checks and propagate errors to the complete cyclic sum.

Where applicable, validate the physical kernel against published second-order scattering benchmarks.

The existing algebraic fixtures are useful software checks but cannot satisfy a pure-GR feasibility gate.

## 5. Prepare Phase 3 Theoretical Feasibility

Complete the original Phase 2 exploratory requirements concerning continuous-frequency identifiability.

Identify concrete Schwarzschild-specific asymptotic or analytic structures that could support Route R or Route O.

Do not claim that the Phase 3 theorem has been proved merely because one cyclic contribution numerically dominates at a selected frequency.

Preserve the distinction between response-level blindness and physically realizable gravitational dynamics.

## 6. Mandatory Phase 2 Deliverables

In addition to all files required by PROJECT.md, provide:

- Complete complex GR cyclic-response data.
- Source provenance and physical normalization derivations.
- Frequency preregistration records.
- Numerical error and cancellation analysis.
- Actual execution logs.
- Reproduction commands.
- A complete Phase 2 gate ledger.
- A detailed technical report.
- A Chinese executive summary.

Clearly state whether the principal GR nonzero-response conjecture has received reliable support.

## 7. GitHub Checkpoint and Stop Condition

Create `research/phase-02` from the reviewed Phase 1 commit, retaining its history.

Publish the complete Phase 2 evidence to:

https://github.com/starpacker/BH-TI

Create a new immutable Phase 2 review tag and verify the remote branch and tag against the reported commit.

Do not move or delete any Phase 1 review tags.

Do not execute Phase 3 without explicit PI authorization.

Do not change PROJECT.md or weaken any original acceptance gate.

If a mandatory Phase 2 gate fails, report FAIL or BLOCKED with complete evidence. Do not conceal the failure or substitute a different research achievement.

**The scientific priority is to determine whether nonlinear black hole absorption contains genuinely new information, not to manufacture a positive result.**

**AUTHORIZED: PHASE 2 ONLY.**