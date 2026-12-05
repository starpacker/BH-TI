# Independent review: packet error aggregation

2026-12-05. **FINAL SCOPED COMPONENT REVIEW: static mathematics, FD integration and both actually completed refined64 TD integrations reviewed.** This is the completion of the same continuing review. The original packet numerical refinement/comparison criteria are supported with the scales and limitations below. Clean reproduction and overall Phase 4 acceptance remain separate.

Scope: `src/p4_packet_error_ledger.py`, its nine tests, actual FD-only attempt2 records, and implementation of the committed `PACKET_ERROR_AGGREGATION_PROTOCOL.md`. The protocol bytes match the pre-admission `f9029ba` version. Earlier component fixes and source/spectral proofs are not re-reviewed. Author implementation and physical jobs were not modified. Refined64 resources were absent during preliminary review. Each actual-data continuation began only after natural terminal-zero completion; no partial refined64 waveform was read.

## Findings

**Critical: none identified. Important: none identified.** Both deferred Minor limitations below remain documented; no implementation change was requested or made.

**Minor, deferred — explicit case/profile assertions at the aggregate join.** `fd_reference` at lines 162–171 places admitted results into slots by generated filenames but does not assert their returned physical `case` and `profile` equal the requested case and loop label. `build` similarly relies on named TD prefixes rather than explicitly checking the resource command case/profile at its aggregate boundary. The underlying analyzers authenticate each record internally, but internal validity is different from belonging to this requested slot. A reviewer admission-boundary probe substitutes genuinely authenticated foreign-case and wrong-profile FD records; aggregation accepts them, including a duplicated medium/fine slot. This is not evidence of wrong current data: the review independently checked all 42 actual FD resource commands, and their cases and profiles are correct; the current global inventory also pins their bytes. Future aggregate admission should assert these joins explicitly. The actual-data continuation independently confirmed all 24 TD case/profile identities, so this limitation does not invalidate the current join. No current error estimate is reduced because of this deferred limitation.

**Minor, deferred — cancellation amplification is derivable but not explicitly emitted by the aggregate.** The protocol requests cancellation amplification from constituent magnitudes/errors. The aggregate retains complex channel integrals and positive errors, but does not emit a derived amplification field; it also omits the pre-existing analyzer's `cancellation_ratio` from `TD_history`. The underlying analyzer records `abs(sum(I))/sum(abs(I))`; the inverse ratio describes amplitude cancellation, and `sum(u_I)/(8*pi)` is the conservatively propagated cubic error. These values can be reported from the preserved data. Their absence from the aggregate is a reporting limitation, not an undercount of the current positive budgets. The implementation is left unchanged, as requested.

## Positive sums, physical units and masks

The source convention is the physical mixed child news `n_ij=2B`. TD channel integrals are `I_k=integral n1_k*n2_ij du`, and cubic Gamma is `-Re sum(I)/(8*pi)`. FD weighted C obeys `I_k=-2*C_k` after integration, giving `Re sum(C)/(4*pi)`. The implemented error propagation uses `sum(abs(delta I))/(8*pi)` or `sum(abs(delta C))/(4*pi)`, preserving imaginary and opposing changes instead of cancelling them before estimating error. The tests include a purely imaginary opposing-channel fixture.

The FD cubic central value is the actual bounded fine core. Its budget retains Hermite 9/13 and 13/17 changes, the bounded 32/48 diagonal change, the cross-method core difference, and independent n9 boundary, tolerance/QuadGK and endpoint contrasts. These are positive empirical sensitivities; the diagonal change is not relabelled an isolated quadrature or uniform radial-grid error. The complete-source 8-sigma complement is added once to Gamma. Each separately tested channel receives the whole shared tail bound, a conservative over-allocation; it is not triple-counted in Gamma. The compact-input weighted-channel vector is present in attempt2 and the corresponding scalar input-only contribution is not double-counted. Attempt1 is explicitly superseded and is not the admitted result.

Each child budget retains the individual complex coefficient changes and its own certified complement. Target keys include slot, offset and exact output frequency; the nine-key sets must match across all child controls and certificate records. The physical 422 slot-2 complement uses parent 3 first: it uses `omega2` from the original child grid with the parent-3 carrier. The implementation and actual coordinates agree. All actual n17 nodes lie within that specified 8-sigma core; the maximum coordinate is about 5.37135. This supports interpreting the saved numerical Hermite rule as applied to the zero-extended core. It does not certify the rule's integral error.

The new Arb child weight calculation uses the signed compact-input Taylor coefficient balls, the real-frequency phase convention and native binary input constants. The physical incoming transform is `A*64*omega^2*F(64*(omega-carrier))`; g cancels in `J=g*chi''`. The two-input weight has the correct `1/(2*pi*64)` measure. A triangle inequality bounds the true complex weight minus the saved weight and multiplies by `2*abs(B_saved)`. Bounds accumulate separately for all nine target keys. This is conditional on saved numerical B and the fixed numerical Hermite nodes/weights. It bounds neither ODE/source errors, root/weight rounding nor frequency quadrature error. The code's limitations correctly preserve that distinction. Strict outward conversion of positive Arb bounds is appropriate; the total remains an empirical aggregate, not an interval total.

TD aggregation statically implements fine/refined64 changes and all eight fine-baseline controls using absolute complex differences. Late-window contraction magnitudes add an empirical Gamma diagnostic. Time-extension differences and late windows are not future-tail certificates. Derivative diagnostics are retained; source/matching residuals are separately preserved in original metadata and are not turned into physical error bounds. No exact-corner, full-PDE high-precision or rigorous global PDE-error condition is invented here.

## Admission, inventory and original thresholds

`Snapshot` freshly verified the 2550-file preliminary inventory and all 508 protected baseline bindings. Before final report modification, the completed-data continuations and fresh T2 build verified the then-current 2625-file inventory and the same 508 protected bindings. The latter prevents a freshly rebuilt current inventory from silently authorizing changed frozen predictions. Scientific record analyzers retain their existing complete clock/node/provenance checks. `build` checks refined64 completed resources with return code zero before snapshot creation or waveform extraction. During preliminary review, reviewer mocks that would raise upon entering those later operations confirmed both then-live cases failed at the completion guard. Every other TD extraction also checks completion first.

`assess_observable` retains frozen finest-two 1% and comparison 2% thresholds. It requires agreement within the positive combined error as well as the frozen threshold, and resolved generic/child/channel quantities cannot pass merely by inflating uncertainties. T1 Gamma can instead remain explicitly unresolved and use the frozen absolute scale 1; this grants no nonzero or exact-zero claim. Each saved assessment exposes `resolved=false`, scale kind and its large relative diagnostic. No threshold is fitted to an unexpected value.

PROJECT P4.5 says the resolved cubic response must agree within 2% **and** combined estimated errors. It does not separately require the combined uncertainty to be below 2%. Therefore nominal comparison within 2% and consistency with a larger honest budget can satisfy that literal numerical check. It must not be described as proving a 2% true-error bound. P4.4 independently requires finest-two stability for each resolved key coefficient. These software flags neither establish full-waveform accuracy nor award all original gates.

## Fresh FD results and verification

The two fresh FD-only replays match their author attempt2 artifacts, using the same initial Arb context as separate CLI launches. Independent `math.fsum` accumulation from actual node weights/channels and mixed-child values agrees within accumulation roundoff. Independently reconstructed positive component changes and final sums agree. All 21 FD records per case have terminal-zero resources and the correct actual case/profile identities.

| Case | Bounded fine Gamma | FD absolute uncertainty | Budget / nominal magnitude |
|---|---:|---:|---:|
| T2 | 1.3995303812547463e-4 | 4.729020105509633e-6 | 3.3790% |
| T1 | 3.6821166466944458e-6 | 2.473440929649413e-5 | 671.74% |

The T2 total is dominated by the reviewed conditional complement `4.693237257773119e-6`; finite-core changes supply the remainder. It is an honest broad budget, not a promise of less than 2% physical uncertainty. T1 remains unresolved; neither nonzero nor zero is established by this ledger.

Artifacts are under `data/raw/p4/packet_error_ledger_independent_review/`. Fresh commands used `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `login:false`, and no native physical source jobs:

```sh
python -m unittest discover -s tests -p test_p4_packet_error_ledger.py
python data/raw/p4/packet_error_ledger_independent_review/review_checks.py
python data/raw/p4/packet_error_ledger_independent_review/admission_contract_probe.py
```

Nine component tests passed. `preliminary_checks.json` records the two FD replays, independent raw sums/component budgets, 2550/508 inventory checks and both live-prefix guards. `admission_contract_probe.json` records the deferred join limitation without changing actual records. Review-harness initial failures are preserved: a relative-only tolerance was inappropriate for cancellation-sensitive accumulation; the final check uses a constituent roundoff allowance, with a 1e-18 absolute allowance for the final scalar contraction. Also, replaying both cases in one Python process initially carried Arb precision 192 from the first child calculation; setting the initial context to 53 per separately launched CLI reproduces the saved conservative upper floats exactly. The observed difference was one upper-float ULP and did not invalidate either bound.

## Actual completed T1/T2 continuation

Both refined64 evolutions naturally completed with terminal-zero resources before admission. Each has 97792 output rows (97791 accepted steps), the registered complete null clock ending at 400 and six recorded native threads. This review independently checked all 12 TD profiles per case: case/profile command identity, claim/resource agreement, exact frozen profile bytes, complete input/archive maps, archived hashes, matching physical parameter hashes and native metadata. Scope flags retain the complete second-order source, no frequency-scattered output input and no exact-corner or gate claim.

Every actual completed waveform CSV was independently loaded. Signed `exp(+i*s*u)` extraction of the nine fixed child coefficients, three complex contraction integrals, Gamma, independent output-derivative diagnostics and late-window terms reproduce the ledger histories. All fine/refined64 changes and eight fine-baseline control differences were independently recomputed before positive child/channel/Gamma aggregation. Every resolved child and channel satisfies the unchanged 1% refinement and 2%/combined-error comparison conditions. The existing complete scientific admission also admits each refined64 record. The full actual T2 `build()` was freshly replayed before changing this report and matches the author result exactly.

| Quantity | T2 generic | T1 cancellation control |
|---|---:|---:|
| Refined64 TD Gamma | 1.399551778781282e-4 | 3.683703847232633e-6 |
| Bounded FD Gamma | 1.3995303812547463e-4 | 3.6821166466944458e-6 |
| Combined absolute uncertainty | 5.051003641207987e-6 | 2.48374739731489e-5 |
| Fine/refined relative Gamma diagnostic | 0.04715605% | **1.00091923%** |
| Gamma interpretation | resolved, original relative tests pass | **UNRESOLVED**, frozen absolute scale 1 |
| Maximum child relative fine/refined change | 9.4086721e-5 | 1.0908159e-4 |
| Maximum child relative FD discrepancy | 9.5959317e-6 | 1.3067408e-5 |

The last two rows are dimensionless fractions, not percentages. T2's relative cubic discrepancy is about `1.52891e-5`, within 2% and combined estimated errors. Its combined budget is about 3.61% of the nominal value; that broad honest budget is not a 2% true-error certificate. T1's absolute cubic change is `3.687090015235785e-8`, passing only under the original frozen absolute-scale rule. Its greater-than-1% relative diagnostic is retained and is **not** described as relative 1% convergence. The uncertainty does not resolve its cubic value; no nonzero or exact-zero claim follows.

Refined64 cancellation ratios `abs(sum(I))/sum(abs(I))` are approximately 0.08772 (T2) and 0.004404 (T1). Constituent positive errors remain charged. Maximum refined64 parent/child derivative diagnostics are approximately 1.10e-7/4.28e-9 (T2) and 1.48e-8/1.77e-9 (T1). These are separate numerical consistency diagnostics, not proofs of physical error bounds.

Continuation artifacts are `T1_completed_checks.py/json/log`, `T1_completed_findings.md`, `T2_completed_checks.py/json/log`, `T2_full_build_replay.json/log` and `T2_final_scope_flags.json` under the same review artifact directory. Both actual-data checks ran with one BLAS/OpenMP thread, took about 18 and 10 seconds, and only read naturally completed physical inputs. The fresh full T2 build took about 50 seconds. Its snapshot verification and all actual checks completed before the tracked preliminary report was edited. An initial T2 review-harness copy retained the T1 case suffix and immediately failed its first case assertion; that reviewer-only source/log is preserved, corrected to the registered generic case, and passed. No author code or physical data was changed.

## Final allowed conclusion

The completed scoped review supports the packet ledger's original numerical refinement and independent comparison flags for both registered physical cases, with T1 explicitly unresolved on its frozen absolute scale. The two Minor join/reporting limitations are deferred and do not reduce any error estimate. Empirical finite-core/PDE/control estimates and identified conditional interval components remain clearly distinguished; a sampled coefficient check is not a full-waveform norm bound.

No complete initial-corner or future-tail interval bound, isolated full-PDE arithmetic/source sweep, 2% true-error certificate, held-out result or overall Phase 4 approval is inferred. The original P4.4/P4.5 wording and thresholds are retained. The separate full clean production replay and final integration/handoff audit remain required. This component review does not authorize Phase 5.
