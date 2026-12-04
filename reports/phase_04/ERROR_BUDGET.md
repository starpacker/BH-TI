# Phase4 error ledger — in progress

All real-frequency uncertainty estimates below are conservative empirical absolute complex envelopes. They are not rigorous enclosures. The selected-pole and actual linear-factor records separately use Arb interval bounds.

| Observable | Executed error directions | Evidence and limits |
|---|---|---|
| Linear R,T, l2/l4, E/B | 3 tolerance levels, R2000/4000, horizon start1e-5/1e-6, actual ±omega solves, physical phase crosswalk |480 raw rows in data/raw/p4/linear_*.csv; results/benchmarks/linear_error_envelope.csv sums absolute variation, includes initial-current defect. All P4.2 thresholds met. |
| Published EEE,E→BB,BB→E Q | R1000/2000/4000/8000; tolerances1e-9/1e-10/1e-11; quadrature6/8/12; combined deeper horizon/source cutoff and free-regulator variation |data/raw/p4/benchmarks_*.csv, results/benchmarks/nonlinear_validation.json. Finest-medium complex differences below1%. Combined horizon/regulator variation cannot individually isolate those errors; separate controls still needed. |
| EEE independent published TD comparison | Exact stored frequencies .121377,.3195435306, single-tone convention, complex phase |data/raw/p4/td_reference.csv; stored references are one-grid window/radius/tail estimates, not fully convergence-certified and not finite-packet PDE evidence. |
| Full T2 cyclic response | Actual three signed-channel solves through new physical adapter |data/raw/p4/production_integration.csv (run status must be checked). Compare each C against approved Phase2 absolute uncertainties. No inference of uncomputed K components. |
| q4 root | Fresh approved512-bit horizon/outgoing propagation and Rouché |data/raw/p4/jost_certificate_replay.json; fixed center/contour unchanged. |
| R4(-q),D4'(q) | Validated Frobenius/Volterra/Taylor plus parameter ball; independent W basis at r3 |data/raw/p4/actual_conditioning.json; no grid-difference certification. New chamber proof theory/phase4/COMPLEX_LINEAR_EXTENSION.md requires independent review. |
| Nonlinear direct residue | Approved source interval and tails preserved |Current Phase3 overlap enclosures establish nonzero, not1% production accuracy. Independent PathB and improved endpoint precision still required. |
| Complete complex contour K | NOT_RUN |Requires actual C1,C2,C3 with high precision and uniform endpoint errors; cannot derive K by the final identity. |
| Real-data continuation and finite packet | NOT_RUN |Analytic norm prior, sampled-data conditioning, bandwidth, temporal truncation, DC correction, spectral resolution and all cancellations remain unresolved. |
| Independent time evolution | NOT_RUN |Temporal/spatial discretization, inside-horizon/outer characteristic conditions, physical source/extraction and cubic packet contraction all require execution. |

Arithmetic: real sweeps use53-bit complex arithmetic; initial-current cancellation near horizon is retained in raw diagnostics. Tighter tolerance does not necessarily improve roundoff, and deeper horizon starts sometimes worsen flux; the full envelope retains this.

Physical normalization: fixed orthonormal STF orientation and incoming/outgoing axial maps are derived explicitly, with independent tensor contraction tests. A convention derivation is not an error estimate for an unavailable metric extraction comparison. No fitted factors.

Angular projection: actual permitted generated source expressions contain their Wigner factors. Even-l BBB is analytically forbidden and guarded. No hard-coded-zero numerical experiment is claimed. Numerical full forbidden projection has not been executed.

Source/regulator: immutable complete published source, not approximate model. The regulated-master physical TT map is inherited with pinned provenance. Regulator independence for all needed production channels still requires controls; the EEE proof is preserved but does not validate every axial sector automatically.

Cancellation: each C error propagates by an absolute sum to K; never estimate K uncertainty from cancellation of individual errors or from K-relative tolerance alone. Full contour and continuation cancellation are not yet measured.
