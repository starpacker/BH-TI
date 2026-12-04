# Independent review of physical linear KS packet qualification

Date: 2026-12-04. Base HEAD: `6ddd738f363f1ef98b06bbd364e59a4c7bcc5700`; reviewed uncommitted linear modules, launcher and analysis. This is a separate feature review from the completed KS complete-source review; the earlier report is unchanged. Review scope is linear parent qualification only. No worker was restarted, no large PDE rerun was made, and no original implementation, proof, raw dataset or running job was edited.

## Prioritized findings

**Important: the analysis provenance guard is not fail closed.** In `src/p4_linear_packet_analysis.py`, `analyze()` loops over whatever entries exist in `r['input_sha256']`. It never requires the complete registered seven-file input set or validates that `command` is the registered Julia worker with the requested case/profile/slot. A review-owned fixture with `input_sha256={}`, `archived_inputs={}` and `command=['not-the-PDE-worker']` is accepted and produces a physical carrier record. The fixture retains otherwise unchanged genuine metadata and waveform; no original data were modified. Reproduction: `data/raw/p4/linear_packet_independent_review/review_checks.py`, copied fixture resources under `provenance_fixture/`, and `checks.json` field `provenance_missing_hash_map_and_wrong_command_accepted=true`.

Require the exact source-input key set, corresponding archive-map entries, valid digests, and the registered execution command before admitting a physical record. The analyzer should also reject wrong case/profile/slot resource commands rather than relying on separately supplied metadata. This is a production-admission defect, not evidence that present PDE outputs are false: the review independently verified all 45 actual terminal records have the full seven input hashes, correct commands, matching archived source bytes, and matching metadata. Their current numerical conclusions survive this extra independent check.

**Minor: physical metadata validation is partial.** The checked metadata substring ends at A, omitting width and g; `Packet(ell,omega)` assumes the default width rather than consuming the registered width. All current registered widths are 64 and g/A agree with the definitions, so no present result changes. Validate width/g explicitly, or explicitly reject non-64 input rows before future reuse. Numeric input selection should remain tied to the archived registered input table.

No critical mathematical defect was found in the reviewed linear boundary/evolution/extraction path. The important provenance weakness should be repaired before the analyzer is represented as a fail-closed production admission path. This review does not approve nonlinear physical production or any full Phase 4 gate.

## Independent mathematical and code checks

The evolved variable is the compact incoming primitive chi, with the physical first-order master phi=chi_T and E-news n=g_l chi_TT. The worker uses the actual rational Schwarzschild Zerilli U=V/f for l=2,4 through the shared characteristic equations, not a flat-wave substitute. Setting the source to zero is appropriate for these homogeneous linear parents; it supplies no validation of a complete quadratic source evolution.

The characteristic definitions are X=chi_T+c chi_r and Y=chi_T-chi_r, c=(r-2)/(r+2). The worker evolves the actual KS characteristic PDE with the potential. X travels toward smaller r; Y travels outward for r>2 and toward the excision boundary for r<2. The implemented stencil selection therefore has the correct characteristic direction, including inside the horizon. Independently checked stencil moments are exact for polynomials through degree five. The polynomial inner ghosts are outflow extrapolation; no arbitrary horizon boundary wave is imposed. Such extrapolation still needs the observed interior-boundary variation, rather than being exact continuum boundary data.

The exact rational potential expansion independently reproduces the implemented U_j through the needed orders. For both l values and boundary orders 2,3,4, independently integrated incoming recurrences cancel every required power in the original finite-series residual. Outgoing recurrence signs reverse because u=T+r-2x and du/dr=-1/c. These are finite asymptotic approximations; the residual of the rational-potential equation is not identically zero at finite order. That limitation is stated by the implementation and preregistration.

Formula (3) in KS_ASYMPTOTIC_BOUNDARY.md is exact for the finite incoming/outgoing ansatz: term-by-term direct differentiation verifies X=pi+cD and Y=pi-D through n=4 for arbitrary independent coefficients. There is no sign reversal to u=T-r or substitution of the Schwarzschild characteristic normalization at finite R.

At the outer boundary the code recovers G0 from the evolved chi after subtracting all prescribed incoming coefficients and evolved higher outgoing coefficients. It recovers G0prime from the evolved pi after subtracting their derivatives. Higher outgoing coefficients obey the causal outgoing recurrence driven by this actual G0. This is a closed finite-order boundary approximation; no frequency-domain reflection coefficient appears in the PDE modules.

For an outer ghost at r_g, the outgoing history sample is taken at boundary time `T+(r_g-2x(r_g))-(R-2x(R))`. It has exactly the same retarded u as the ghost. For every registered profile and all three ghosts, the delay exceeds a full time step; the closest minimum delay is about 0.1263 with dt=0.025 for the R=400 control. Consequently all RK stages sample already accepted history. Cubic Hermite interpolation uses stored values and their physical time derivatives, not a future-stage waveform. Before the first history entry the fields are zero, consistently with the zero initial state before incoming compact support. The initial T=-R-6width-20 precedes the earliest incoming signal throughout the domain.

Input-series RK primitives start at v=-6width with zero constants, preserve analytic F0 and its derivative when sampling, and retain higher primitive tails beyond compact support. The outgoing recurrence likewise retains its causal history instead of resetting future primitive tails. Ghost incoming samples remain inside the registered primitive table. The sign and normalization of the compact chi profile agree between Julia and Python: chi=-A/g times the compact carrier, so n=g chi_TT; A is fixed from unit incoming physical news energy, independently of reflected output.

The independent Python extraction differentiates the actual time-domain G0prime history and forms n_out=g*dT(G0prime). The retarded clock is checked explicitly. Fourier carrier phase uses exp(+i omega u) and compares against the actual signed even-parity reference R, including the negative l=4 frequencies. There is no fitted amplitude or phase. Integration-by-parts comparison retains the finite-window endpoint term. Input Fourier transforms use prescribed incoming data only. The carrier ratio is a test of one Fourier coefficient of each finite packet; it is not by itself a full phase-sensitive waveform comparison across the whole bandwidth.

## Fresh execution and terminal-data snapshot

Fresh review artifacts are under `data/raw/p4/linear_packet_independent_review/`.

- `/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_time_boundary.jl`: 37/37 PASS; `time_boundary_tests.log`.
- Same Julia invocation for `tests/p4_linear_packet_smoke.jl`: 12/12 PASS; `linear_smoke_tests.log`.
- `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_linear_packet_analysis.py`: 2/2 PASS, 0.403 s; `analysis_tests.log`.
- `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 data/raw/p4/linear_packet_independent_review/review_checks.py`: independent rational asymptotic/stencil/characteristic/causal-history checks and read-only terminal-data provenance review; `review_checks.log`, `checks.json`. The adversarial fixture intentionally demonstrates the important admission weakness above.

At the snapshot, all 45 distinct runs were terminal with returncode 0: five distinct linear parents, each with coarse/medium/fine and six independent controls. T1 slot2 is explicitly the same prescribed parent as T2 slot1, not counted as a sixth independent calculation. The five fine carrier relative complex discrepancies against actual signed R range from 3.36e-7 to 1.097273e-5. The largest fine phase discrepancy is 1.40e-6 rad. The largest medium-to-fine relative carrier change is 3.39609e-4.

Across the five parents, the largest control changes relative to fine are:

| Control | Largest relative carrier change |
|---|---:|
| outer boundary R=400 | 9.90e-6 |
| inner excision r=1.25 | 4.09e-10 |
| asymptotic order 2 | 4.10e-4 |
| asymptotic order 4 | 1.41e-6 |
| incoming primitive step halved | 1.40e-13 |
| retarded stop extended to 640 | 4.08e-8 |

The fine differentiation/integration-by-parts relative disagreement is at most 1.69e-9. Per-parent values, phase discrepancies and raw control differences are saved in `numerical_summary.json`, with the complete independently analyzed records in `checks.json`. These are empirical convergence/control diagnostics, not interval enclosures or an additive certified error budget. The controls do not bound all untested extraction or full-waveform errors. The expected larger boundary-order effect for the l=4 parents is retained rather than discarded.

The existing 15-record hierarchy log includes coarse discrepancy about 1.10e-2; a maximum over coarse runs must not be confused with the fine result or silently reported as a fine failure. The fresh snapshot includes all 45 terminal records. Existing launcher/docstring and test failure history was not removed.

## Narrow valid result and outstanding obligations

The present actual PDE data provide independent linear finite-packet carrier evidence with the correct Schwarzschild KS equation, causal finite-order outgoing treatment, signed complex phase and physical leading-news extraction. The numerical linear comparisons are strong within their stated five-parent and empirical-control scope. The analyzer's missing-map/command admission loophole remains an important code-review finding as of the reviewed snapshot.

No quadratic news or cubic absorption was evolved or validated here. A nonlinear implementation still requires the complete source, causal auxiliary constraints, nonlinear physical-news correction, incoming particular coefficients, exterior mixed sectors, independent energy contraction and appropriate refinement/error propagation. The pure-sector linear boundary cannot be reused as a justified full nonlinear boundary merely by setting F0,quadratic=0. At least two genuinely independent full physical second-order packet comparisons and the rest of the Phase 4 obligations remain incomplete. P4.5 is not passed by this linear qualification.
