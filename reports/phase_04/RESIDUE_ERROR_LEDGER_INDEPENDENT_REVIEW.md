# Independent review: complex residue absolute error ledger

2026-12-05. One scoped review of `src/p4_residue_error_ledger.py`, its three tests and the actual residue-only postprocessing output. This is distinct from the packet ledger's pending actual refined64 TD integration. No solver/analyzer implementation, physical source, approved contour or protected prediction was changed or re-reviewed here.

## Findings

**Critical: none identified. Important: none identified. Minor: none identified in this distinct component.** The module correctly integrates the stated empirical estimates and separately certified physical factors for the authorized development anchor. It supplies neither a uniform Path A interval enclosure nor overall Phase 4 readiness.

## Mathematics and physical conventions

For a circle of radius rho, the contour-residue error is bounded by `rho*sup|delta K|`. With three cyclic channels, the positive triangle estimate is `rho*sum(epsilon_C)/Rlower` after division. The code charges opposing channel errors before the contour and reflection division, without cancelling their signs or imaginary parts. An independent angle-compensated perturbation fixture saturates the circle estimate at several node counts. No factor of `2*pi` is missing.

The physical reconstruction is `A=-Res(K)/R4(-q)` at the selected pole, not a replacement pointwise conjugation of an off-axis reflection. The reflection enclosure is the existing validated physical `R4_minus_q`. Its nonzero lower modulus supplies stable division; its real-plus-imaginary rectangular radius safely exceeds the complex modulus radius. The implemented reflection variation

`abs(ResK)*deltaR/(abs(Rmid)*Rlower)`

is the correct division-error estimate. The other terms are positive empirical estimates. The constant reflection factor is evaluated at the pole because this is a residue identity; the code is not dividing the sampled integrand by a varying reflection and then silently treating that as constant.

All three physical cyclic channels, including both feedbacks, remain in K. The review independently recovered each cached channel C from the corresponding raw D, incoming amplitudes, reflection, complete source integral and the unchanged physical master/news conversion. Finite and all eight exterior sign-sector integrals sum to the saved complete integral. Their cyclic sums match each cached K. No target residue or direct gravitational input is used to form K. The physical normalization is inherited unchanged from the independently reviewed full-source adapter; the new ledger applies no fit or normalization adjustment.

The per-channel estimator adds maxima of coarse/medium and medium/fine changes, a separate fine/boundary contrast, and all three point-control differences. It does not cancel successive changes or extrapolate an apparent order to reduce error. These sampled maxima and the node-zero regulator/rescaling/exchange sensitivities are transferred estimates, not uniform contour bounds. The boundary calculation uses the same frozen 64-node contour. The 256/384/512-bit hierarchy also changes field/source/tail parameters; it is correctly described as coupled, not an isolated precision sweep.

Fine64 versus the even-node fine32 subsample separately estimates the discrete contour-rule sensitivity. The observed difference is extraordinarily small (about `1.40e-72` after reflection division). It is only an empirical cancellation/sampling result for this contour and these values. It does not establish a certified quadrature remainder or fix the uncertainty between sampled nodes. The dominant empirical source/field/profile differences remain charged despite this tiny number.

The direct numerical B and its uB are taken from the independent direct-overlap validation, while the direct interval reference is separately retained. Matching q boxes and the direct certificate's no-target/no-cyclic-input flags are checked. Shared approved Einstein equations, physical normalization and linear conditioning factors do not make the two numerical source-evaluation strategies identical. The combined consistency booleans compare the complex discrepancy against positive sums of A and B errors, and against A error plus the direct interval radius. They are compatibility checks, not evidence that the empirical A estimate became an interval enclosure.

The two feedback contour integrals are reported only as numerical diagnostics. Their small residues do not prove feedback holomorphy; the separate approved full-source proof remains necessary. Source cancellation amplification is correctly formed as `(abs(finite)+sum(abs(eight sectors)))/abs(complete)` before contour cancellation. Independent recomputation agrees. Final field terms, Wronskians, structural-roundoff and horizon diagnostics are kept as diagnostics rather than promoted to physical error bounds.

## Provenance and actual data

The reused snapshot verifier checks the 2550-file current scientific inventory and 508 protected baseline bindings. The new module reads all seven actual evaluated profiles, checks their independent-K flags/status/labels, validates native source/adapter and profile metadata, and compares the evaluated records' raw-input hashes against the actual channel/tail/metadata files. The fixed anchor remains `a=.25` and the approved radius remains `5e-25`.

This review additionally checked exact profile point counts, unique node grids, frozen binary-center geometry, all three channels per node and all eight sign sectors. Each evaluated record binds exactly its three expected raw files. The point-control locations match fine node zero. All four hierarchy K and channel residues were independently recomputed from their saved point values. A second contour reconstruction using the actual complex displacements `s-center`, rather than the helper's angle weights, agrees within the precision of stored coordinates. The complete new output replays exactly as the saved author `attempt1.json`.

## Numerical result and scope

The actual reconstruction is approximately

`A = -0.029633676389345924 - 0.032543715669498131 i`.

Its estimated absolute uncertainty is `8.317165324437488e-8`, comprising approximately `8.303833853187142e-8` of empirical coupled source/field/precision/tail/boundary sensitivity, `1.40248e-72` of fine32/64 discrete sensitivity, and `1.333147125034547e-10` of certified reflection-division variation. The A–B complex discrepancy is `2.642736550610902e-10`, about `6.00428e-9` relatively. Both independent-numerical and direct-interval combined consistency checks pass. The direct B empirical uncertainty remains separately `3.415047705282628e-8`; the direct rectangle's conservative modulus radius is `6.985961149841291e-10`.

The medium/fine residue change is about `5.22103e-12` relatively, and the sampled per-channel finest-two tests pass the unchanged 1% criterion. Maximum finite/eight-sector source cancellation amplification is approximately 2672, 95326 and 3299 for channels 1, 2 and 3. Those values explain why a tiny final contribution must not be treated as a direct estimate of all underlying arithmetic error.

These results support the stated residue-only numerical consistency at the single authorized development anchor. They do not establish uniform contour error, independent isolation of every numerical direction, practical real-data continuation, packet/time-domain acceptance, or a full Phase 4 gate. The module explicitly reports `PathA_interval_certified=false` and `overall_Phase4_gate_awarded=false`; those limitations are appropriate. Exact physical angular identities and normalization remain the existing approved inputs, not newly inferred numerical error certificates.

## Fresh verification

Review-owned artifacts are in `data/raw/p4/residue_error_ledger_independent_review/`. Commands used repository root, `login:false`, `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`, `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1`:

```sh
python -m unittest discover -s tests -p test_p4_residue_error_ledger.py
python data/raw/p4/residue_error_ledger_independent_review/review_checks.py
```

All three component tests passed in about 23 seconds. The fresh full output replay matched, and independent raw normalization, seven-profile geometry/hash, finite-plus-eight-sector, positive error/division, physical-displacement contour, cancellation and Cauchy-estimator checks passed. `contour_history_check.log` records a separate check of all four hierarchy K/channel residue summaries. `checks.json` binds the reviewed implementation, tests, actual result and inventory files. Final file hashes were checked unchanged.

No native GR source production, physical rerun, held-out residue, live-prefix mutation or Phase 5 action occurred. The earlier packet review remains preliminary until its actual refined64 records terminate and are independently integrated; this residue-only review does not change that status.
