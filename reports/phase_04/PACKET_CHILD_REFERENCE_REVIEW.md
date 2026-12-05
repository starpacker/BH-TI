# Independent review: physical complex child Fourier references

Date: 2026-12-05. Reviewed the stable uncommitted feature at preregistration HEAD `0754b7db5eec85b2959b920600cbdbf63848bb7c`, with the earlier comparison formula frozen at `de98fb7e379e32d4083805509981221a07c25654`. Scope: direct physical child reference generation and authenticated FD/TD comparison. Earlier launcher fixes and parallel implementation were not re-reviewed. No author implementation, original evidence, live job or protected input was changed/restarted, and no agent was spawned. Fresh artifacts are under `data/raw/p4/packet_child_reference_independent_review/`.

## Findings by severity

**Critical / Important implementation defect:** none identified in this scope. The direct source calculation, physical normalization, signed Fourier convention and matched actual-data comparison are consistent.

**Minor admission hardening gap — raw overlap/normalization diagnostics are not joined.** `analyze_fd` checks B against Qin, node contribution against2weightB, and each saved coefficient against its node sum. It does not reconstruct Qin from the saved corrected source overlap and three incoming amplitudes, or reject zero Ain values. Review-owned copies with one `overlap_re` increased by100 or Ain1 set to zero remain admissible while B/Qin/contributions/coefficients are unchanged. Evidence: `review_checks.py`, `checks.json` and clearly synthetic `fixture/` directories.

The genuine486 child quadrature nodes were independently checked against this stronger source/amplitude relation and agree at roughly1e-15 relative; all Ain magnitudes are nonzero. Thus no present response or normalization error was found. Linking these redundant raw diagnostics would strengthen admission against accidental unit-master/source-record corruption. This issue does not mean the current computed B values are wrong.

**Scientific readiness remains incomplete.** The new nine-coefficient comparisons are useful actual phase-sensitive physical evidence. They are not a full waveform reconstruction, a uniform frequency-response bound or a substitute for the original refinement/error requirements. The medium-to-fine cubic changes still exceed the original1% criterion in both cases. No P4 gate is awarded here.

## Direct child response and normalization

For each pair/output frequency, the native runner calls `p4_scatter` directly with the signed parent frequencies and physical angular labels. The output is built from its complete Einstein-source B, not from R, K, a cyclic subtraction or a target identity. The additional R returned by the shared adapter is unused in child construction.

For EEE, define `a_l=sqrt[(l-1)l(l+1)(l+2)]/2`, the corrected source overlap I and incoming amplitudes A1,A2,AL. The unchanged approved source/Green prescription gives

`Qin = -i [a_L/(a_l1 a_l2)] I / (2 s AL A1 A2)`,

`B = i s Qin/(2 sqrt2 omega1 omega2)`

`  = [a_L/(a_l1 a_l2)] I/(4 sqrt2 omega1 omega2 AL A1 A2)`.

The review independently reconstructs both Qin and B from the saved corrected overlap and amplitudes at every node of all six actual child runs. The comparison uses `overlap`, not the uncorrected `overlap_raw`. It therefore checks the source/normalization chain beyond merely repeating B's Qin conversion. The largest relative discrepancies are below1e-13, with actual maxima around1e-15. Signed omega1*omega2 is retained; taking absolute frequencies in this physical factor would change the phase/sign and would be incorrect.

The mixed physical response of two independently labeled histories is2B. Consequently the runner's contribution `2*weight*B` is correct. This factor is separate from real harmonic partners in a cubic energy contraction; no extra reality factor or Gaunt coefficient belongs in a single complex child coefficient. Source angular projection is already in the shared source calculation.

The field is the approved regulated master with physical E-news `n2=g_L d_u Phi2`. TD output uses this physical news, and FD B is normalized by physical incoming news. No master-only coefficient, fitted amplitude or phase alignment is substituted for the comparison.

## Frequency measure, time sign and absolute phase

The fixed-output child formula is

`n2_hat(s)=2 integral B(w,s-w) J_i_hat(w) J_j_hat(s-w) dw/(2pi)`.

With `w=omega_i+offset/2+h/sigma`, the other parent is fixed by closure. The Jacobian is1/sigma. Gauss-Hermite compensation exp(h²) therefore yields the implemented weight denominator `2pi sigma`. Full compact C-infinity-windowed input news spectra are retained; the Gaussian coordinates are a mesh, not a replacement input.

All eight frozen child grids for both cases and n=5,9,13,17 were regenerated and checked against the pre-output commit byte snapshot/node values. Their parent/output ell and m ordering, angular closure, reference-slot mapping and unique `(slot,offset,node)` inventory agree with the physical triad. Each actual child run retains the nine outputs `s=-omega_k+{-1/64,0,+1/64}`.

The TD comparison evaluates `integral n2(u) exp(+i s u) du` on the authenticated actual u clock. There is no additional1/(2pi) on this forward transform, no complex conjugation, no retiming and no fitted phase. Negative-frequency feedback children and the positive-frequency sum child are treated with the same signed convention. The absolute-phase Gaussian test has an independent analytic center phase exp(i s center), so it would detect the opposite Fourier sign or an omitted clock origin.

At actual fine output data, an independent trapezoid integration reproduces the Simpson Fourier coefficients to better than3.4e-16 relative. This is a numerical integration consistency observation, not a bound on omitted late radiation or unsampled spectral sectors.

## Admission and genuine physical evidence

The child launcher selects the new operation and frozen child grid without changing the old cyclic operation. The native worker checks allowed cases, frequency/angular closure and nine complete quadrature sums. It saves B, Qin, incoming amplitudes, corrected/raw overlaps and all node contributions before writing the child coefficients. The former `values`/Base.values shadowing was corrected before physical calls; the reviewed code explicitly uses `Base.values(counts)`. It is not a hidden failed physical run.

FD admission authenticates the command/operation, registered profile/grid, complete archive maps, pinned source and runtime vendor attestation. It requires all expected rows, exact frozen frequency/weight/label order, finite numerical data, node2B consistency and nine unique saved coefficient keys. Reviewer-owned malformed saved coefficients, duplicate saved keys and duplicate harmonic nodes are rejected. Existing source tests also reject malformed cyclic grids, NaNs and K inconsistent with the three channels.

TD comparison first uses the completed coupled-output admission, including the full registered time clock/window. It then matches the TD case to both FD operations and requires identical physical parameter-file hashes. The actual mismatched T1-TD/T2-FD test is rejected. The independently evolved TD news is integrated directly; neither side supplies the other's scattered field or tunes a normalization.

All six child runs—both packets at5/9/13 nodes—are terminal0, with45/81/117 actual source evaluations per run and nine physical outputs each. This is486 full-source node evaluations and54 saved coefficients. They are actual physical frequency-domain calculations, not constant-kernel or source-free manufactures. Their direct overlap/amplitude/physical-news consistency was independently checked as above.

## Fine comparison replay

Both stored fine comparison JSONs reproduce exactly through fresh authenticated analysis. The maxima across their respective nine coefficients are:

| Case | Relative complex child error | Absolute phase error(rad) | Relative cubic difference |
|---|---:|---:|---:|
| T2 generic | 1.0021493e-4 | 9.4658488e-5 | 4.5395833e-4 |
| T1 cancellation | 1.1328461e-4 | 1.1267718e-4 | 9.4051231e-3 |

The cubic values are T2 TD1.3988918054418862e-4 versus FD1.399527132446728e-4, and T1 TD3.646832947080275e-6 versus FD3.6814575081513507e-6. These are meaningful observed agreements at the sampled frequencies and current finite packet discretizations. They are not certified error bars.

Independently replayed medium-to-fine TD cubic changes, normalized by fine, remain about1.466% for T2 and32.225% for T1. The original1% refinement criterion is therefore not satisfied by that pair. Near-cancellation requires propagated absolute constituent errors and the original frozen scale; a small final TD/FD difference alone cannot close the error budget. The currently running refined/initial controls are not treated as completed evidence in this review.

## Fresh checks and limitations

With `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`:

- `tests/test_p4_packet_reference_analysis.py`:4/4 PASS,1.445s, including actual reference admission and an actual mismatched-case rejection.
- `tests/test_p4_packet_fd_jobs.py`:6/6 PASS,.109s.
- Review-owned `review_checks.py`: all six child admissions,486 independent raw normalization joins, both exact fine comparison replays, independent numerical Fourier integration, and synthetic coefficient/harmonic/raw-diagnostic checks.
- Additional grid check: all eight pre-output child grids and unique physical harmonic/node labels match regenerated inputs and the preregistration.
- `refinement_readiness.json`: authenticated medium/fine cubic values and unresolved original criterion.

Logs, scripts, snapshots and reviewed input hashes are saved under `data/raw/p4/packet_child_reference_independent_review/`. No GR response was rerun and no live control was modified.

The observed coefficients do not establish a full time-waveform L2 error or a frequency-uniform bound. Soft/spectral tails remain explicitly `NOT_ESTABLISHED`; Hermite convergence alone cannot bound them. Initial order/slice/precursor, inner/outer/matching, time window, source conditioning, arithmetic and cancellation contributions still need their conservative ledger. The original24/32/48 bounded-band reference controls remain unawarded by this additional Hermite method.

## Narrow conclusion

The direct physical child reference construction, mixed normalization and absolute signed Fourier comparison are consistent, and the current genuine data pass the independent source/amplitude checks. Nine complex child coefficients for each packet agree closely with independently evolved TD outputs. The minor raw-diagnostic admission join can be hardened without changing those conclusions.

This feature supplies supplementary phase-sensitive packet evidence. It does not establish finest-level convergence, combined uncertainty, complete soft/tail control, P4.5 or overall Phase4 production readiness. No held-out nonlinear residue or Phase5 work was evaluated.
