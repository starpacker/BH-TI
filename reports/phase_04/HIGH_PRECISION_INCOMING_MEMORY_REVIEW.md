# Independent review: high-precision source-derived incoming memory

Date: 2026-12-04. Base HEAD `42647f70be8db32504f1b3c21504dbf295ad063d`; reviewed the new compact-input flux, authenticated primitive inventory, constrained finite initial hierarchy, worker, orchestration and admission/analysis modules. This is a new feature review. The previous canonical-field observation was not re-reviewed. No author code, original data, proof or running job was changed or restarted. Fresh review evidence is under `data/raw/p4/high_precision_incoming_memory_review/`.

## Prioritized findings

**Critical / Important scoped implementation defects:** none identified. This assessment concerns the finite INITIAL arithmetic/source component, not nonlinear physical production or full retarded corner data.

**Minor 1 — saved nonfinite arithmetic is not rejected.** In `p4_incoming_memory_analysis.py`, the comparisons for `absolute_native_error`, `absolute_ideal_error` and `native_error_goal` accept a saved NaN because `abs(NaN-value)>tolerance` is false. An in-memory fixture changing each field individually to NaN was accepted by `analyze(3,'medium')`; the originals were untouched. Evidence: `nonfinite_saved_arithmetic.json`. Explicitly require each parsed saved value to be finite before its arithmetic consistency comparison. The present returned scientific outcome is not corrupted by this loophole: the analyzer independently recomputes the actual binary64 error and goal, and all 54 genuine records passed that recomputation.

**Minor 2 — nominal RK prefix nodes sometimes use interpolation.** The configuration says half-step flux spacing makes every RK stage an actual high-precision node. In native arithmetic, normalized-clock cancellation near the beginning of support causes some mathematically coincident stages to miss the 16eps node-recognition threshold. Fresh Julia checks found 193, 424 and 771 fallback calls for particular steps .1, .05 and .025, among 30720, 61440 and 122880 stage calls respectively. The latest fallback was around v=-371.2. For the actual T2 reference3 pair, the largest difference between the returned prefix and its nominal MPFR-node value was 2.73e-34 in raw flux. Thus no significant arithmetic failure was observed, but the literal every-stage-node assertion needs qualification. Document the native near-node Hermite fallback and its tested error, or use a later explicit integer stage-node interface. Preserve archived worker versions and results. Evidence: `stage_clock_check.jl`, CSV and log. This is a representative actual-pair check, not a uniform interpolation bound over all physical inputs.

**Minor 3 — coarse field comparison includes large linear resampling error.** The analysis interpolates the coarser q array onto the medium grid. For input pair3 the reported coarse Phi difference is 4.04043e-7, whereas comparing the existing common nodes gives 2.60949e-13; for regular Z the values are .0806285 and 2.35238e-9 respectively. These are valid resampled-array discrepancies, but they must not be interpreted as isolated particular/parent integration-step convergence. Compare nested common nodes or report the resampling contribution separately. The medium/fine comparison uses shared nodes and is unaffected. Evidence: `coarse_comparison_interpolation.json`. The author began a common-node comparison correction after the reviewed snapshot, with a RED test preserved; this review records the pre-fix finding and hashes, and makes no post-fix verification claim.

The component remains honest about its scientific boundary: resolving an input moment does not certify the full nonlinear initial field, corner remainder, physical packet or P4.5.

## Exact source identity, causality and normalization

The complete incoming leading primitive source obeys the separately derived identity

`C1(v)=c chi1'' chi2'' + d_v L(chi1,chi2)`.

Independent exact polynomial reconstruction from the complete incoming-source compiler verifies all 224,242,422 identities. The local inventories contain 10,17,17 terms. The flux coefficients are 2/9,15,15, and every rational CSV coefficient and inventory digest matches its identity artifact. This checks the actual complete leading C1, not an isolated selected source term. Input and reference metadata hashes were independently checked.

Integrating from the true compact-input past gives

`P1(v)=c integral_{-infinity}^v chi1'' chi2'' ds + L(v)`.

The local term vanishes before and after the compact inputs; no endpoint matching constant is needed. The implemented angular factor multiplies this complete expression exactly once. Native scalar c and angular-factor rounding are consistently part of the native-reference definition. There is no extra complex conjugation in the signed bilinear input overlap.

The flux table accumulates prefix integrals panel by panel from the compact support's left endpoint, using the full cutoff and its derivatives. It does not impose a desired terminal moment, force a zero DC remainder or select a frequency-band approximation. The high-precision reference is read by the worker only after the actual hierarchy and initial field have been computed; it is used for comparison, not for constructing P1. No held-out nonlinear residue, thermodynamic identity or target-channel shortcut enters this calculation.

Precomputing prescribed-input prefixes is appropriate here: it supplies a known causal input functional, not a synthesized scattered GR output. Between stored nodes the prefix is approximated by local cubic Hermite interpolation; the prefix derivative in the exact identity and the derivative of that interpolant coincide only up to interpolation error. This approximation is tested, not a new exact identity. At the registered RK stages the intended half-step grid normally uses stored nodes, with the early native-clock exceptions recorded above.

## MPFR calculation and state constraints

The BigInput constructor converts the native binary64 omega,A,g,width constants exactly before MPFR arithmetic. It uses A/g in that native-constant mathematical definition; it does not substitute ideal decimal parameters or an exact symbolic g into the native comparison. Ideal decimal/exact-g reference differences remain separate. The compact C-infinity cutoff derivatives have the correct signs on both sides of the pulse. Bilinear flux uses chi1'' chi2'' throughout.

Gauss nodes/weights are constructed in the requested MPFR precision. The fresh order8 polynomial tests cover degrees 0 through15. Panel accumulation occurs in 192/256-bit arithmetic, retaining cancellation in the small final flux. Only then are prefix values converted to ComplexF64 for use by the finite hierarchy. The full Q/P hierarchy is still binary64; the module does not claim that its entire initial field is a 256-bit calculation.

The constrained integration replaces P1 by its independently derived source expression at each accepted state and each RHS stage. Thus Q receives the corrected primitive during evolution, rather than a terminal correction after Q has already accumulated the wrong history. The sampled in-support state also restores the same P1. True zero-past and constant-future-leading-tail checks are explicit. The original complete c0 and c1 callbacks, all Q coefficients and the remaining P primitives are retained. The c1 contribution to P1 is mathematically the derivative of the independently reconstructed expression; replacing its unstable separately integrated copy is a source identity, not omission of that source.

The meaningful manufactured constraint test demonstrates a measurable drift in the unconstrained primitive, exact corrected terminal memory, and fourth-order Q convergence. The actual source test compares the derived primitive derivative against the complete C1 at several times, checks its numerical derivative away from nodes, retains nonzero other P states, and rejects mismatched primitive/source angular orderings.

The late and corner representations still belong to the finite initial hierarchy reviewed earlier. Improved P1 arithmetic does not supply an unproved uniform corner remainder or eliminate physical precursor errors. The recorded leading-coefficient roundoff diagnostic is explicitly not a propagated field bound.

## Admission, immutable evidence and actual terminal snapshot

The launcher compares the contract and physical pair file to the preregistered commit, validates registered profile/index labels, and refuses pre-existing attempts including partial outputs. It records an exclusive claim before execution and archives a complete source/input map. Prepared rational inventories are checked against manifest digests. The analyzer rejects missing provenance maps, incorrect worker commands, failed/nonterminal attempts, archive escapes or altered archive bytes, contract/profile mismatches, wrong input/reference rows, nonfinite physical field diagnostics and inconsistent actual binary64 arithmetic. The saved-arithmetic NaN issue above is the remaining narrow guard gap found in this pass.

All 54 actual resource files appeared naturally during review and were then read-only analyzed. Every run was terminal with returncode 0, with its complete provenance and registered profile admitted by the current checks. The independent snapshot contains all six input pairs and nine profiles: hierarchy, MPFR precision, parent primitive, initial slice, source orders4/5/6 and radial integration controls.

Every native moment meets the frozen goal `1e-27+8 eps(binary64) abs(native_reference)`. The largest native absolute error is 2.43812e-29. The largest error against the distinct ideal-input reference is 4.05944e-26; it is retained separately rather than hidden in the native accuracy result. The smallest previously unresolved moments are now accurately represented within the stated native goal. The goal and MPFR/native reference precision comparisons are numerical criteria, not interval certificates.

Initial Phi reconstruction constraints remain separate diagnostics; the largest across all profiles is 1.60573e-9. A more accurate moment does not turn that finite radial/initial consistency residual into an exact full-GR error bound. Different-slice controls are correctly excluded from pointwise same-slice comparisons. Source-order and radial studies remain empirical, with the coarse resampling qualification above.

## Fresh verification evidence

All Julia tests used `/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no` and wrote only review-owned logs.

| Scoped command | Fresh result |
|---|---|
| `tests/p4_highprecision_input_flux.jl` | 48/48 PASS; 4.3 s |
| `tests/p4_incoming_leading_primitive.jl` | 14/14 PASS; 4.2 s |
| `tests/p4_incoming_memory.jl` | 23/23 PASS; 10.9 s |
| Python discovery `test_p4_incoming_memory_*.py` | 6/6 PASS; 1.232 s |

Total: 91 fresh tests pass. Python tests emitted ResourceWarning messages for an unclosed read-only pair-file handle; this did not affect their outcome.

With `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`, the independent `review_checks.py` verifies all three exact leading-source identities, rational inventory contents/hashes, reference/fixture provenance and all 54 terminal records. Results are in `checks.json` and `review_checks.log`; reviewed file hashes are in `reviewed_inputs.json`. The separate native-Julia `stage_clock_check.jl` evaluates all nominal RK stage clocks at each of the three distinct step sizes and quantifies the fallback for an actual cancellation-sensitive pair. No launcher, production diagnostic worker or analysis main was restarted, and no existing output was overwritten.

## Narrow allowed conclusion and next physics

The new source-derived causal primitive resolves the recorded native incoming-memory arithmetic problem without endpoint fitting, source deletion or target-identity substitution. The authenticated finite source identity, MPFR prefix calculation and constrained binary64 hierarchy pass the stated component checks and all 54 native moment goals.

The next required work remains physical: control the full retarded initial/corner/precursor data and propagated source/field errors; qualify complete parent jets and all soft constants; retain full bulk nonlinear and mixed exterior source sectors; implement the correct physical second-order Bondi-news extraction; and complete independent matched nonlinear packet and cubic-energy comparisons with the original refinements and error ledger. No physical nonlinear GR packet, exact corner, rigorous interval or P4.5 acceptance is established by this feature.
