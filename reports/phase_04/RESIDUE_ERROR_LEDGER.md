# Absolute complex residue error integration

The new ledger integrates already executed coarse/medium/fine complex
contours, the independent boundary and actual point controls. It performs
no new GR source solve or held-out evaluation. The source, frozen contour
radius5e-25 and approved a=.25 are unchanged.

Reproduce with `python src/p4_residue_error_ledger.py --out NEW_JSON`.
Actual output, logs and independent checks are in
data/raw/p4/residue_error_ledger/ and residue_error_ledger_independent_review/.

For each cyclic channel the positive estimate adds the maximum matched
coarse/medium and medium/fine changes, the separate fine/boundary change,
and the measured node0 regulator/rescaling/exchange sensitivities. This
deliberately retains both successive hierarchy changes. Sampled maxima
and transferred point sensitivities are empirical, not uniform bounds on
the continuum contour. Fine64 versus its own32-node subsampling separately
estimates the discrete contour rule. No small net cyclic difference is
used instead of the positive sum.

For a hypothetical uniform kernel error, contour integration propagates
rho times the positive channel sum; reflection division contributes the
certified inverse-factor bound. The actual kernel estimate remains
empirical. The interval R(-q) uncertainty is propagated separately; a
certified factor does not certify the numerical source/contour path.

| Contribution to the reconstructed physical residue | Absolute estimate |
|---|---:|
| Coupled field/source/precision/tail hierarchy, boundary and point controls | 8.3038339e-8 |
| Fine-profile32/64 discrete contour | 1.40248e-72 |
| Certified reflection-factor division uncertainty | 1.3331472e-10 |
| Positive total | 8.3171653e-8 |

The resulting central physical residue is approximately
-.02963367638935-.03254371566950i. This ledger divides by the exact midpoint
of the certified R rectangle and includes that rectangle's uncertainty.
The older numerical comparison used its separately stored numerical
reflection value; both are preserved, and their small difference is not
a change of theorem, contour or physical normalization.

The new central value differs from the independent DOP853 reference by
2.64274e-10 absolute, or6.00428e-9 relative. It agrees within the positive
PathA estimate plus the independent direct error, and with the separate
direct interval after propagating its radius. Finest-two residue and
matched-channel changes pass1%. PathA remains explicitly **not interval
certified**. No overall Phase4 gate is awarded by the ledger.

The source finite/infinity-sector cancellation amplification reaches about
2672,95326 and3299 in the three channels. Full finite terms and all eight
sectors are retained. Tiny Wronskians, final Taylor terms and source
consistency residuals are numerical diagnostics rather than replacement
physical error bars. Numerically integrated feedback residues are about
2.84e-97 and2.24e-98; their smallness does not prove holomorphy. That proof
is separately established by the approved actual-source theorem.

The distinct independent review found no Critical, Important or Minor
issue in this component. It reconstructed cached physical C from raw
source/Jost factors, checked all four contour residues and all seven
profile geometries, independently verified cancellation and division
propagation, and replayed the output exactly. This validates the stated
empirical ledger and its narrower certified factors, not a new interval
integrator or a blanket production approval.
