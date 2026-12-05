# Phase4 error ledger — in progress

Current empirical packet controls: coarse/medium/fine and eight initial controls completed; observed values and retained failures are in COUPLED_PACKET_REFINEMENT_PROGRESS.md and coupled_packet_initial_controls_summary.json. Medium/fine1% criterion fails. Initial margin shifts0.0261%/0.6322% are separate observed sensitivities, not rigorous error bars. Complex child coefficients agree at sampled frequencies, but initial/corner/soft/spectral/late-time and combined uncertainty remain open. Exact radial coefficient integrability alone does not bound the full packet remainder.

All real-frequency uncertainty estimates below are conservative empirical absolute complex envelopes. They are not rigorous enclosures. The selected-pole and actual linear-factor records separately use Arb interval bounds.

| Observable | Executed error directions | Evidence and limits |
|---|---|---|
| Linear R,T, l2/l4, E/B | 3 tolerance levels, R2000/4000, horizon start1e-5/1e-6, actual ±omega solves, physical phase crosswalk |480 raw rows in data/raw/p4/linear_*.csv; results/benchmarks/linear_error_envelope.csv sums absolute variation, includes initial-current defect. All P4.2 thresholds met. |
| Published EEE,E→BB,BB→E Q | R1000/2000/4000/8000; tolerances1e-9/1e-10/1e-11; quadrature6/8/12; combined deeper horizon/source cutoff and free-regulator variation |data/raw/p4/benchmarks_*.csv, results/benchmarks/nonlinear_validation.json. Finest-medium complex differences below1%. Combined horizon/regulator variation cannot individually isolate those errors; separate controls still needed. |
| EEE independent published TD comparison | Exact stored frequencies .121377,.3195435306, single-tone convention, complex phase |data/raw/p4/td_reference.csv; stored references are one-grid window/radius/tail estimates, not fully convergence-certified and not finite-packet PDE evidence. |
| Full T2 cyclic response | Actual three signed-channel solves through new physical adapter |data/raw/p4/production_integration.csv (run status must be checked). Compare each C against approved Phase2 absolute uncertainties. No inference of uncomputed K components. |
| q4 root | Fresh approved512-bit horizon/outgoing propagation and Rouché |data/raw/p4/jost_certificate_replay.json; fixed center/contour unchanged. |
| R4(-q),D4'(q) | Validated Frobenius/Volterra/Taylor plus parameter ball; independent W basis at r3 |data/raw/p4/actual_conditioning.json; no grid-difference certification. New chamber proof theory/phase4/COMPLEX_LINEAR_EXTENSION.md requires independent review. |
| Nonlinear direct residue | Reviewed residual-transport infinity tail; direct interval physical conversion; independent DOP853 at3 refinements plus boundary/regulator/scales | overlap_tail_refined.json; direct_residue_certificate.json; direct_residue_validation.json. Sharp interval and empirical path errors distinguished below. |
| Complete complex contour K | NOT_RUN |Requires actual C1,C2,C3 with high precision and uniform endpoint errors; cannot derive K by the final identity. |
| Real-data continuation | Actual17-node complete real K at2 variants, conditional bounded-analytic priors and explicit noise diagnostics | real_continuation_assessment.json; practical recovery unresolved; independent GR norm prior missing. |
| Finite packet | NOT_RUN |Bandwidth, compact-time truncation, DC correction and temporal discretization remain outstanding. |
| Independent time evolution | NOT_RUN |Temporal/spatial discretization, inside-horizon/outer characteristic conditions, physical source/extraction and cubic packet contraction all require execution. |

Arithmetic: real sweeps use53-bit complex arithmetic; initial-current cancellation near horizon is retained in raw diagnostics. Tighter tolerance does not necessarily improve roundoff, and deeper horizon starts sometimes worsen flux; the full envelope retains this.

Physical normalization: fixed orthonormal STF orientation and incoming/outgoing axial maps are derived explicitly, with independent tensor contraction tests. A convention derivation is not an error estimate for an unavailable metric extraction comparison. No fitted factors.

Angular projection: actual permitted generated source expressions contain their Wigner factors. Even-l BBB is analytically forbidden and guarded. No hard-coded-zero numerical experiment is claimed. Numerical full forbidden projection has not been executed.

Source/regulator: immutable complete published source, not approximate model. The regulated-master physical TT map is inherited with pinned provenance. Regulator independence for all needed production channels still requires controls; the EEE proof is preserved but does not validate every axial sector automatically.

Cancellation: each C error propagates by an absolute sum to K; never estimate K uncertainty from cancellation of individual errors or from K-relative tolerance alone. Full contour and continuation cancellation are not yet measured.

## New direct-residue and real-data evidence (supersedes pending rows above)

The full source overlap is now sharply interval-enclosed by the reviewed finite-polynomial residual transport tail. Raw: overlap_tail_refined.json. Relative rectangle radius<1.71e-10 includes finite integration, horizon tail, infinity residual/jet remainder and serialization widening. Physical residue interval: direct_residue_certificate.json, relative rectangle radius<1.588e-8, including actual parent and output connection factors, derivative and STF normalization. These are direct gravitational inputs and consume no K.

The independently assembled DOP853 direct residue has three tolerance/quadrature levels, separate T80/120 endpoints, an actual c1m2=1 regulator solve and three arbitrary complex homogeneous scales. All raw individual quantities are retained. Conservative estimated relative error≈7.76e-7 is dominated by determinant derivative step variation. Regulator/rescaling relative changes≈1.11e-14/1.26e-11. The coarse result misses the sharp interval and is preserved; derivative finite-difference estimates are not individually certified. Final medium/fine/boundary residues agree with the separate interval.

Actual complete real K data now exist at17 nodes and two numerical variants; canonical endpoint reruns preserve the exact frozen I. Empirical H error adds radial/quadrature/tolerance variation, the inherited source-reference floor times P sum|C| and observed frequency-rounding/source-arithmetic sensitivity2.59255e-4. Largest estimated |delta H|≈.06094. It is not an interval source-error certificate. The original upper node slightly outside I is preserved as an input-grid error and excluded rather than broadening I.

Real continuation has explicit norm priors, conformal/Schur arithmetic and analytic noise formulas; numerical evaluation and source error remain estimated/conditional. All practical cases are unresolved. No arbitrary resolution difference is promoted to a rigorous continuation bound. All finite-packet temporal/window/DC/bandwidth errors and independent PDE errors remain unexecuted.

## Complete complex PathA: current numerical status

The frozen16-node coarse contour now has actual complete source, horizon,
finite-r and all8 infinity-sector outputs. Its reconstruction differs from
independent DOP853 by1.87962e-6 relative. That discrepancy is a comparison,
not a rigorous PathA error bound, and the coarse value is outside the sharp
direct-reference interval. The32/64-node hierarchy is running.

The Python analyzer rejects inconsistent source/adapter provenance, changed
contour/profile, missing/duplicate channels/tail orders, nonfinite inputs
and Wronskian residuals exceeding1e-12. This last diagnostic screen neither
certifies the fields nor replaces the fixed original physical thresholds.
Taylor last terms and small structural residuals are retained as diagnostics.
Estimated finite Taylor/quad, leading horizon omission and finite exterior
jet truncation errors still need their full hierarchy and independent
boundary/regulator/rescaling assessment. Real-axis source growth can cause
large cancellation against exterior tails; both pieces are saved separately.
No discrepancy is removed by changing the frozen radius or dropping a phase.

The exact local time-source compiler has no radial/frequency truncation;
27 symbol checks agree at90 digits. It has not produced a PDE waveform,
boundary error or packet error estimate. All required temporal and extraction
errors remain to be established by an actual independent evolution.

The32-node medium reconstruction is now executed: relative discrepancy7.24374e-9 against independent DOP853; its numerical point lies in the sharp direct interval. Coarse/medium relative change1.88662e-6 is not a bound on the remaining fine error.64-node fine and independent boundary controls remain required.

## Completed complex hierarchy and separate boundary controls

This section supersedes the earlier running/pending complex-execution notes.
All16/32/64 frozen contour nodes and a separate64-node R100/T200 boundary
run are complete, with actual C1,C2,C3 and every exterior sign sector.
`complex_controls_comparison.json` is regenerated by
`PYTHONPATH=src python3 src/p4_complex_controls.py`.

| Comparison | max relative C1 change | C2 | C3 / complete contour residue |
|---|---:|---:|---:|
| coarse -> medium | 5.099e-9 | 6.845e-7 | 1.887e-6 |
| medium -> fine | 6.950e-12 | 4.067e-10 | 5.221e-12 |
| fine -> separate boundary | 2.318e-15 | 4.506e-13 | 9.352e-15 |

The maximum is over all matched nodes, including both feedbacks. These
coupled resolution changes are empirical estimates, not independent
certificates for every individual quadrature, field and arithmetic term.
The R80/T160 -> R100/T200 boundary change is separately executed at the
same512-bit/order/tail-degree/64-node profile. It jointly tests finite
radial partition and Jost starting ray; it does not isolate each error.

At the theta=0 frozen node only, an actual c1m2 regulator change alters
finite source integrals by about3820,84093,696 in the three channels.
Infinity changes cancel them, leaving normalized C changes<=2.046e-14.
Parent exchange changes C<=1.040e-13. Arbitrary complex homogeneous
rescalings change the raw integrals and connection amplitudes by the
predicted products. Normalized C agrees at the70-digit output precision;
this is not a rigorous zero or70-digit accuracy claim. These single-node
checks are not a separately executed full-contour regulator/exchange sweep.

Combined absolute empirical per-channel envelopes and physical packet
errors remain to be completed before P4.4/P4.6 are awarded. PathA remains
numerical, distinct from the separate interval direct reference. No full
P4 gate is promoted by these comparisons alone.

## Exact KS source transformation: no PDE error estimate yet

`ks_source_operators.json` contains115 operators for each of224/242/422,
with parent derivative orders -1..5 and at most one output primitive.
Every r-2 denominator cancels exactly after the actual homogeneous-parent
PDE is applied. All auxiliary causal filters have fixed zero past data.
No source term is dropped and no extra physical unknown is introduced.
See theory/phase4/KS_SOURCE_REGULARIZATION.md. This is an exact source
compiler certificate, not a time-discretization or finite-packet result.
The local KS characteristic equations also pass38 manufactured algebra
checks, including the horizon and source sign. Full GR evolution, outer
source particular solution, asymptotic news and physical errors remain
outstanding. P4.5 is still NOT_RUN.

## Executed linear physical packet carriers

45 actual PDE evolutions now provide three levels and separate outer/inner,
series-order, primitive-step and time-window controls for five distinct
parents. The largest fine complex carrier discrepancy is1.0973e-5 and the
largest medium/fine change3.3961e-4. Each coefficient's absolute empirical
contributions are retained and summed in
results/benchmarks/linear_packet_carriers.json; max relative sum4.7032e-4.
No original threshold changes, no cancellation of error terms, and no
certified enclosure claim. Arithmetic precision is binary64 and not yet
separately varied for this PDE; roundoff is not assigned a proved zero.
This ledger does not bound whole-band waveform or nonlinear source errors.
Physical quadratic waveforms, mixed exterior, extraction/causal primitive
constraints and cubic energy errors remain mandatory and unexecuted.


Matched-exterior / incoming-initial progress (2026-12-04):16 registered physical LINEAR matched evolutions completed. High-carrier fine R discrepancy9.103e-5; initial-slice sensitivity5.228e-5 absolute. Finite second-order INITIAL hierarchy is implemented and tested, but12 probes expose tiny source memories unresolved at Float64 (maxerror1.371e-17). Complete quadratic GR packet/P4.5 remains NOT_RUN. See MATCHED_LINEAR_PACKET_VALIDATION.md and INCOMING_PARTICULAR_INITIAL_DATA.md; no original gate, physical class or frozen target changed.


High-precision finite-initial update: all54 registered native input-moment arithmetic goals now pass (maxerror2.43812e-29); the previous12 Float64 failures remain preserved. Native/ideal input rounding is separated (max4.05944e-26). Source primitive is computed causally as exact flux plus local terms at all stages; no endpoint fit. Initial-order/slice/radial/precision controls and original shared-node arrays are documented in HIGH_PRECISION_INCOMING_MEMORY.md. Full GR corner/precursor propagation and complete quadratic packet/cubic comparisons remain incomplete; P4.5 is NOT_RUN.
