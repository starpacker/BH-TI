# Independent review: packet FD endpoint operations

Reviewed 2026-12-05, one pass. Scope: the new `endpoint` and `endpoint_children` operations, endpoint profile table/registration, worker keyword propagation, launcher/admission changes and batch reproducer. No earlier bounded, child-reference, launcher or input-envelope correction is re-reviewed. Phase 4 authorization and all original physical gates remain binding.

## Findings

**Critical: none identified. Important: none identified. Minor: none identified in these distinct additions.** The operations are suitable for collecting the specified endpoint comparisons. This is software/component readiness, not acceptance of an endpoint error budget or a physical production gate.

The frozen table and corresponding grid/parameter bytes match registration `25647898f95130e30e9ae9b7b3a005dec5526f38`. The implementation uses the existing n9 grids, without changing compact-input spectra, frequency coordinates, signed weights, angular channels or physical normalization.

## Native scientific dispatch

The vendor interpretation is verified directly in `external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl:59`: `rmin` is an exponent, and the initial radius is `2+10^(-rmin)`. The unchanged signed production wrapper defaults to `rmin=5`; its EEE source cutoff defaults through `QUAD_RMIN_DEFAULT["eee"]=3` and forms `r0=2+10^(-quad_rmin)`. These are separate approximations.

The new options helper returns an empty keyword tuple for legacy operations, preserving those defaults. For endpoint operations it returns `(rmin=h, quad_rmin=s)` and rejects `s<=0` or `s>h`. Thus the lower overlap radius never lies below the linear initial radius for these profiles. The new `quad_order` helper reads the endpoint `quad_order` column and preserves the old `asymptotic_order` column behavior for old profiles. This is QuadGK order, not the separate asymptotic amplitude-extraction truncation.

Both actual worker call sites expand these options. The unchanged production chain passes the same `rmin` to both parent solutions and the output homogeneous solution in each cyclic channel. The reflection factor uses that same output solution's amplitude ratio. Source4 and source5 retain horizon exponent 5 while changing only source exponent 3 to 4 or 5. Linear6 retains source exponent 3 while changing all relevant linear starts to exponent 6. Equal exponents in source5 are admissible: the source begins at the linear initial point, without extrapolation.

All three cyclic channels remain summed with the same signed contraction and `real(sum(weighted_C))/(4pi)`. The child loop retains its nine fixed outputs and `2*weight*B` contribution. Neither a target identity nor a fitted phase is introduced. Parent/output incoming-amplitude normalization and the complete published EEE source are unchanged.

For a substantive independent native check, `native_dispatch.jl` evaluates the actual production `endpoint_options`, `p4_cyclic`, `p4_scatter` and `_qfactor_signed` function bodies while replacing only radial-solver/source/quadrature primitives with instrumented lightweight functions. Forty assertions check legacy/source4/source5/linear6 dispatch: nine linear solves and three source overlaps per cyclic call, start radii, tolerances, QuadGK order, reflection ratio, child dispatch and news normalization. The mock rejects evaluation below its initial radius. This verifies native keyword flow and arithmetic; it is explicitly not a physical scattering accuracy test or a new production evaluation. Static inspection separately confirms the worker passes the same options into each operation.

## Provenance, admission and compatibility

The launcher selects a separate endpoint profile file and preregistration, includes it in the existing full scientific input archive, and selects `endpoint_children` only when both endpoint and child modes are requested. Incompatible bounded/endpoint combinations are rejected, along with unregistered cases/profiles and existing partial prefixes. The batch reproducer enumerates exactly three profiles, two cases and two operations with at most four one-thread native jobs; its exclusive driver/output policy preserves attempts.

The analyzer recognizes the endpoint command variants, requires their exact registration/profile/grid, verifies the complete scientific archive map and runtime vendor/source attestation, and checks the endpoint metadata against the frozen profile. It inherits complete ordered node-history, finite-number, cyclic-sum or mixed-child coefficient consistency checks. It requires terminal return code zero. Operation scopes continue to state that these records are not tail certificates.

The review compared the additions against the archived code actually used by the earlier bounded production run, rather than confusing HEAD's missing bounded additions with this endpoint feature. Saved diffs are in the review artifact directory. The endpoint changes leave old operation arithmetic and defaults intact. Fresh admission of the old cyclic, old child and old bounded records succeeded.

At the review sampling time, these three new physical records had naturally reached terminal zero and were independently admitted:

| Prefix | Operation | Nodes | Maximum W diagnostic |
|---|---|---:|---:|
| `packet_fd_endpoint_T1_source4_attempt1` | cyclic | 81 | 8.125e-11 |
| `packet_fd_endpoint_children_T1_source4_attempt1` | children | 81 | 5.702e-11 |
| `packet_fd_endpoint_children_T2_source4_attempt1` | children | 81 | 1.143e-10 |

The T1 source4 cyclic value recomputed from the full node history is `3.6813336510723913e-6`. This is an admitted numerical observation, not an enclosure or endpoint-convergence conclusion. The child records contain all nine coefficients. Their archived worker/launcher hashes match the reviewed snapshot.

For each of these records, copied-prefix admission succeeded using the content-addressed archive. Reviewer-owned mutations of those copies were rejected for incorrect endpoint metadata, nonzero terminal status and a missing final node. Original physical records were not changed. No claim is made about jobs still running or not yet sampled.

## Fresh checks

Artifacts: `data/raw/p4/packet_endpoint_independent_review/`. All commands used repository root, `login:false`, and one numerical thread. Python used `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`; Julia used `/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no` and the existing depot.

```sh
python -m unittest discover -s tests -p 'test_p4_packet_endpoint.py'
julia --startup-file=no tests/p4_packet_endpoint_options.jl
julia --startup-file=no data/raw/p4/packet_endpoint_independent_review/native_dispatch.jl
python data/raw/p4/packet_endpoint_independent_review/review_checks.py
```

Results: Python endpoint tests 4/4; author native option tests 9/9; independent native dispatch checks 40/40; independent preregistration, three actual terminal admissions, portable replay, nine rejection fixtures and three old-operation admissions passed. Exact reviewed-file hashes and all admitted-record summaries are in `checks.json`. This review did not rely on the concurrent full Python suite and did not launch, stop or restart physical jobs. Author code, approved physics and original records remain untouched.

The allowed conclusion is correct dispatch and authenticated recording of these registered numerical endpoint controls. Their physical interpretation still requires absolute complex channel and all-nine-child comparisons against the unchanged n9 medium reference, with cancellation at T1 handled explicitly. Varying a cutoff is an empirical diagnostic; it does not bound the omitted horizon integral, establish monotone improvement, or certify all endpoint errors. Smaller cutoff radii can increase floating-point cancellation. Remaining frequency/core/TD error controls and original acceptance gates are separate. No P4.5, interval, held-out or Phase 5 result follows from this review.
