# Independent review: field-parallel coupled evolution

Date: 2026-12-05. Stable serial reference `b2cee1ec8c1086750b3a068513a43fd0d3ab4ce1`; parallel preregistration HEAD `f1fc295a172910bf531ffb2ccca8218958e6e16c`. Reviewed the uncommitted evolution, native entry point, launcher, analyzer, new profile table and concurrency fixture. This is a distinct concurrency/provenance review. Earlier physical-source and FD findings are outside its scope. No author implementation, original output or live job was changed/restarted; no agents were spawned. Fresh evidence is under `data/raw/p4/coupled_parallel_independent_review/`.

## Findings and scope

No Critical or Important concurrency, arithmetic-order or backward-admission defect has been identified in the reviewed implementation. No new Minor correction is requested. This finding supports the scoped parallel implementation, not physical PDE accuracy, performance benefit or P4.5.

The real threaded-medium control subsequently completed naturally and passes the preregistered execution-mode agreement check, as detailed below. Its measured runtime does not demonstrate a speedup. This one-case equivalence does not award physical accuracy, refinement or P4.5 acceptance. Existing serial fine jobs and their immutable source archives remain separate evidence.

## Race and dependency audit

Each threaded parent call writes one field column of the RHS, Phi or derivative/filter arrays. Source calls write one of three disjoint local/primitive source columns while reading completed parent slots. Child calls write their own source and wave/exterior columns. Accepted reconstruction writes one Pi column and its own nine entries in the ghost record. The shared grids, coefficient tables, parent slots and zero-source vector are read-only within those phases.

Each `Threads.@threads` invocation completes before `foreach_field` returns. Thus parent recovery finishes before filling exterior parent slots; source evaluation finishes before child recovery; KS parent derivatives finish before filling KS parent slots; and all accepted columns finish before diagnostics or publishing the history record. RK stage updates and output callbacks remain serial. No threaded task mutates history, appends an output stream or performs a shared physical/source reduction.

The fixed ordering inside each radial/source column is preserved, including the operator accumulation. No parallel reduction reassociates a cancellation-sensitive source or physical contraction. `first_index` is local to the accepted-field closure; it no longer captures the outer initialization variable `first`. Other temporary names in the threaded closures have no analogous outer assignment in the reviewed function.

Manufactured forcing uses shared forceK/forceE scratch vectors. The entry point forces `parallel=false` whenever `physical_sources=false`; physical-source mode rejects forcing callbacks. Therefore the shared manufactured scratch cannot fall through into threaded execution. A fresh explicit `parallel=true, physical_sources=false` manufacture confirms this fallback, in addition to the unchanged default manufacture.

Runtime source work is Float64/ComplexF64 arithmetic over already constructed tables. BigFloat setup, mutable input tables and coefficient preparation occur before the threaded evolution phases. No MPFR precision mutation or lazy coefficient-cache update was found inside the parallel RHS.

## Fresh exact-equivalence checks

The deliberately nonphysical fixture exercises nonzero parent data in both domains, nonzero source memories and children, all six state arrays, all four output streams, accepted reconstruction and diagnostics. It is an operator concurrency test; its arbitrary auxiliary/initial data are not claimed to be retarded GR inputs.

A reviewer-owned extension checks literal UInt64 floating-point bit patterns, including signed zero, for all six state arrays, Phi and all four streams. It also compares every diagnostic property, timestamps and geometry. These checks strengthen the author's zero-tolerance numerical comparisons without editing the test or implementation.

| Fresh check | Result |
|---|---|
| Extended operator fixture,4 default-pool threads | 42/42 PASS,11.6s |
| Extended operator fixture,6 default-pool threads | 42/42 PASS,10.6s |
| Original24-field forced manufacture at6 threads | 12/12 PASS,10.9s |
| Forced manufacture requesting parallel=true | 12/12 PASS,10.4s; serial fallback |
| Coupled launcher/analyzer Python tests | 10/10 PASS,.192s |

Total118 fresh assertions/tests pass. These tests establish equality for their finite operator cases, not a proof of race freedom for arbitrary external callbacks or a long physical evolution. The code dependency audit supplies the complementary reason shared mutable buffers remain protected.

A separate native invocation with four threads and the six-thread registered physical profile is rejected before initial-data construction/output, with `native thread count differs from registered profile`. This is a reviewer-owned rejection fixture, not another physical packet run.

## Profiles, archives and backward compatibility

The original42 INPUTS names remain unchanged. Old six-argument commands and42-entry archives remain admissible; the four completed serial coarse/medium records were read-only replayed successfully with the new analyzer. The parallel form requires exactly the seventh whitelisted profile filename and43 entries, adding only the new profile CSV. Arbitrary extra filenames/maps are not accepted.

The analyzer authenticates the selected profile bytes against the run's preregistration, the recorded thread environment against the profile, and native `Threads=6 parallel_fields=true` metadata. The full registered clock/window checks remain applied. Reviewer-owned rejection fixtures cover missing extra profile provenance, a wrong seventh argument, wrong recorded thread count and wrong native thread metadata. All four are rejected.

The launcher overrides ambient Julia thread count to1 for the serial contract and the registered6 for parallel profiles, caps supported values at6, and records the runtime environment. The native parallel guard checks the actual default compute-pool count; it does not infer it merely from an environment string. Atomic content-address publication uses complete unique temporary files and no-clobber linking, avoiding partial-file exposure when these controls start concurrently. Partial attempt refusal remains in place.

The actual parallel claim has the full43-file map and every archived byte digest verifies. Original profile bytes match the serial checkpoint; new profile bytes match the parallel preregistration. Threaded_medium has exactly the original medium scientific geometry and initialization parameters. The eight corresponding controls preserve the old control geometries. Refined64 halves dr and dt and doubles exterior intervals relative to old fine; it is a new numerical refinement, not cached input reuse.

Independent geometry checks pass for all ten registered parallel profiles: exact radial endpoints, dt<=.2dr, exterior CFL<=.5, ghost delay>3dt and true-past support guard. These checks do not establish that any future control has actually run or passed physical error criteria.

## Physical control evidence

The real T2 threaded-medium control completed naturally with returncode0,24448steps and24449 output rows. The new analyzer authenticates its43-source map, extra preregistered profile, recorded six-thread environment, native thread metadata and full clock. It independently re-admits the legacy serial-medium record.

The initial and complete waveform CSVs are byte-for-byte identical to the preserved serial medium files. Literal UInt64 comparisons also match all six terminal state arrays, Phi, all four complete output streams, times/r/q and every diagnostic property:23 property groups, each with maximum absolute difference0. The physical Gamma3 is exactly the same serialized binary64 value in both analyses,1.378382568434155e-4. These checks include the nonzero interaction and final tail, not just the earlier prefix. Results are in `physical_terminal_comparison.json` and `terminal_array_comparison.csv`.

The preliminary prefix and initial-byte checks remain preserved with their original limited labels. They were not substituted for the terminal comparison.

Measured whole-worker wall time is1268.92s parallel versus985.42s for the archived serial run, a ratio1.288. Aggregate child user CPU time is2931.19s versus789.43s. Log timing after the first sample is1059.81s versus787.88s. These runs had different concurrent workloads, so this is not a controlled intrinsic speed benchmark; it does establish that this control demonstrated no wall-time reduction. Do not assume a six-thread speed benefit when budgeting the next refinement. This is a performance observation, not a change to a scientific threshold or a concurrency defect.

The completed physical control supports the registered parallel execution mode at this medium case. Future refined64 and boundary/initial/time controls still need their actual physical results and error analysis; this review does not launch them or infer their accuracy.

## Evidence and allowed conclusion

Review scripts, test logs, archive/profile/admission checks, geometry checks and reviewed source hashes are under `data/raw/p4/coupled_parallel_independent_review/`. Julia used the specified1.12.4 binary, depot and OPENBLAS_NUM_THREADS=1, with JULIA_NUM_THREADS=4 or6 as indicated. Python used the specified phase4 PYTHONPATH. No physical job or original archive was modified by the review.

The implementation preserves column/channel arithmetic and has no identified data race under the registered callback-free physical path. Serial compatibility and malformed parallel admission were independently checked. Full physical threaded-medium equality is verified. A runtime benefit is not demonstrated, and the original source/initial/soft/corner/refinement/error obligations remain. No physical accuracy gate, refined64 convergence claim, P4.5 PASS or overall Phase4 readiness follows from execution-mode equivalence.
