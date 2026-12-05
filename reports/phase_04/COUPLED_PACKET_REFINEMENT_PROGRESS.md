# Coupled packet refinement and independent complex-reference progress

Phase4 IN_PROGRESS; target NOT_MET. This report supersedes earlier progress statements describing fine packets and initial controls as uncompleted. The original1% finest-two refinement criterion is unchanged.

## Actual completed physical results

| Case | Profile | Gamma3 | Absolute change / absolute original fine Gamma3 |
|---|---|---:|---:|
| T2 | coarse | 8.372594338304e-05 | 0.4014838 |
| T2 | medium | 0.0001378382568434 | 0.01466106 |
| T2 | fine | 0.0001398891805442 | 0 |
| T2 | initial_order4 | 0.0001398891889347 | 5.99799e-08 |
| T2 | initial_order5 | 0.0001398891805913 | 3.369878e-10 |
| T2 | initial_margin60 | 0.0001398526607055 | 0.0002610626 |
| T2 | primitive_half | 0.0001398891805441 | 3.745398e-13 |
| T1 | coarse | -3.390150638885e-05 | 10.29615 |
| T1 | medium | 2.471636731424e-06 | 0.3222512 |
| T1 | fine | 3.64683294708e-06 | 0 |
| T1 | initial_order4 | 3.647239530783e-06 | 0.0001114895 |
| T1 | initial_order5 | 3.646833796887e-06 | 2.330259e-07 |
| T1 | initial_margin60 | 3.623777862334e-06 | 0.006321947 |
| T1 | primitive_half | 3.646832946518e-06 | 1.542525e-10 |

These are the independently evolved complete-source quadratic fields, with the physical Gamma3 normalization fixed before comparisons. Both fine runs completed at48896 steps. Relative medium/fine changes are1.4661% for T2 and32.2251% for T1: both fail the original1% refinement criterion. Agreement with another code does not erase that failure. The new preregistered refined64 runs halve dr and dt and double the compact exterior resolution; they remain live and are not admitted as completed results.

Initial order4/5, margin60 and primitive-half controls have completed for both cases. The margin change is0.0261063% in T2 and0.632195% in T1; the larger cancellation sensitivity in T1 belongs in the error ledger. The initial-series and primitive controls are empirical comparisons, not uniform corner/remainder certificates. No free incoming quadratic data, source deletion or fitted normalization is introduced.

## Independent physical complex references

The direct frequency calculation retains the full compact input spectra and complete Einstein source. All six5/9/13 child-reference jobs completed, supplying54 complex coefficients and486 actual source evaluations. The nine fine child coefficients of each case agree with absolute-clock, signed Fourier transforms of independently evolved TD news:

| Case | Maximum relative complex child discrepancy | Maximum absolute phase discrepancy(rad) | Relative cubic discrepancy |
|---|---:|---:|---:|
| T2 | 1.0021493e-4 | 9.4658488e-5 | 4.5395833e-4 |
| T1 | 1.1328461e-4 | 1.1267718e-4 | 9.4051231e-3 |

These are sampled complex coefficients, not a full waveform error bound. There is no amplitude/phase alignment or use of FD scattered data in the TD initial state. The source-overlap/amplitude/physical-news chain was independently checked at all486 genuine child nodes. PACKET_CHILD_REFERENCE_REVIEW.md records the scoped review and all actual comparisons.

## Parallel execution and outstanding physical controls

The new optional field-parallel kernel preserves each radial/channel arithmetic order. The completed real T2 threaded-medium initial/wave CSVs and23 terminal property groups match the serial reference bit for bit. This control demonstrated no speedup; its wall time was1.288 times the differently loaded serial run. COUPLED_PARALLEL_REVIEW.md distinguishes execution-mode equivalence from physical convergence.

Inner125 and extended-time controls for both cases are now launched at original preregistered settings. Outer400/time-half controls and refined64 remain live. The boundary/precision/spectral FD controls are separately running. Original24/32/48 bounded-band references and all soft/spectral remainder obligations remain unawarded.

The exact radial coefficient integrability bound in theory/phase4/RADIAL_COEFFICIENT_INTEGRABILITY.md is only one component of a future packet-tail estimate. A last64-time diagnostic is not an upper bound. Joint error propagation, full initial/corner/precursor control, independent boundaries, cancellation and all-time/frequency remainder accounting are still required before P4.5 or production readiness.

## Review dispositions

Neither the parallel nor child-reference component review found a new Critical/Important implementation defect. The child-reference review identified one deferred Minor: the admission routine does not join redundant raw overlap/Ain diagnostics to Qin. Genuine raw records pass this stronger relation independently; synthetic corrupt diagnostics can evade that particular join while leaving the checked B/Qin/coefficient chain unchanged. This limitation is explicit and no physical error is inferred from it.

No held-out nonlinear residue, Phase5 work or final Phase4 tag is included. All scientific thresholds and frozen predictions remain unchanged.
