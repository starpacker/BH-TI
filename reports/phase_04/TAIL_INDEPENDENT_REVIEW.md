# Independent review of controlled overlap tail

Reviewed 2026-12-04, changes `91b2c18..2847bcc`, under the dispatched requesting-code-review workflow. Scope: `src/p4_overlap_tail.py`, its proof/tests and refined overlap evidence, with inspection of the approved residual, source-jet and finite/horizon certificate dependencies. No implementation, configuration or approved source was modified by the reviewer. Only the authorized a=1/4 development endpoint computation was replayed; no held-out calculation was performed.

## Assessment and findings

**No critical or important mathematical defect identified.** The residual transport and finite-polynomial subtraction provide a justified improvement of the actual full-source endpoint bound, conditional on the approved finite-field/source identities and interval certificates. The independently replayed field-substitution error is 1.75625478006e-11, with jet error 7.15151300e-19. The internally computed full-overlap relative rectangle radius is 1.70906604e-10.

**Minor: serialized precision does not preserve the sharp internal radius.** At the reviewed commit, `tail_integral` and `full_overlap` use default `str(acb)`. Its short displayed midpoint widens the serialized rectangle. Parsing the actual stored `full_overlap` produces relative rectangle radius 5.29192955e-10, larger than the separately reported internal 1.70906604e-10. The printed interval still contains the internal interval, so enclosure validity is preserved, but downstream consumers cannot recover the sharper accuracy from the serialized ball. Preserve enough digits in the machine-readable complex balls (e.g. explicit high-precision `.str(...)`); retain the separately bounded error components. This requires no rerun of the finite integration. Reviewer check and exact numbers are in `math_checks.json`.

This is an endpoint certificate **reusing the approved finite overlap integrator and approved rational source jets**. It is not an independently implemented nonlinear integration, a fully normalized physical residue, a Path A/Path B comparison or Phase 4 completion.

## Adversarial mathematical checks

1. **Equation signs and f factors.** For h=e^(-izx)n, n_x=p and p_x=2izp+Vn. With k=fP'/P, differentiation gives k_x+k^2-2izk-V=f H_-P/P. Consequently e=p-kn obeys e_x=(2iz-k)e-f(H_-P/P)n. Since dx/dt=i/f, the forcing in e_t is exactly -i(H_-P/P)n; no missing factor f, i or minus sign was found. The reference ratio obeys gamma_t=i a_r e/P.

2. **Residual and its denominator.** Independently reconstructed the finite recurrence in exact SymPy rational arithmetic by substituting an undetermined polynomial directly into the differential operator and solving coefficient equations, separately from the implementation's recurrence. Incoming l=2 and outgoing l=4 residual numerators both have exact valuation 12 for degree 10. The denominator is (L+3/r)^2; the omitted rational-potential numerator is 2L^2(2L+3)/3 times r^-2 P. Its sign and coefficients agree. The implementation zeroes low interval coefficients only after the exact recurrence identity has justified their vanishing; `contains(0)` is a consistency check, not the mathematical proof. Direct ODE-substitution unit tests also pass.

3. **Weighted actual-field and residual-variable estimates.** On the upper ray, |a_r-1|<=2/t and |a_r|,|f|<=1+2/T. The incoming forward system has weighted l1 logarithmic norm bounded by max(3|U|, |a_r|/3-2 Re(z a_r)). The explicit damping prerequisite removes the second branch, so N=norm(state(T)) exp(3 J_V) is valid for both parents. The potential majorant 20/t^2+2/t^3 covers l=2 and l=4 here. The bound on k uses |f| rather than assuming f is real. Bounding Re(-2z a_r-i a_r k) by -2(Re z-2|z|/T)+A k_max gives exactly the stated positive kappa. The causal scalar convolution gives both sup and L1 bounds including the nonzero initial transient e(T). Dividing by the zero-free P then bounds the entire gamma tail, not merely a fitted asymptotic amplitude.

4. **Full-source subtraction.** The approved source expression is bilinear in the factored fields and derivatives. Substituting p=kn+e yields the claimed EBCD decomposition, with no extra exponential because output frequency equals the sum of the parent frequencies. Independent comparison confirms the new incoming polynomials overlap the approved order-10 coefficients. The product difference n_a n_b-n_a0 n_b0 is bounded as Delta_na N_b+N_a0 Delta_nb. The B/C/D terms use actual-field bounds; no reference-field bound is substituted for an actual-field bound there. All uncertainties are added by triangle inequalities.

5. **Outgoing finite polynomial.** The degree-10 outgoing polynomial has the same exact rational residual construction and unit limiting constant. Applying the approved outgoing Volterra resolvent to that residual is independent of polynomial degree: exp(J_V/mu) J_H/mu bounds its error provided the residual integral is supplied. mu=.79 is below the modulus throughout the approved q box; the approved ray/exponential sign and potential bound apply. No convergence of an infinite Jost series is invoked. The actual integrand error decomposes as m(S-S0)+(m-Pout)S0. Its division by f contributes the outer A factor used in code. Both terms, including the outgoing residual error, are retained.

6. **Cauchy multiplication and exact orientation.** Approved jets enclose E/w^2 on |w|=1/30. The polynomial disk-zero exclusions are strict (approved deltas about .4574 and .1879), and the source's other rational poles lie outside the disk. Multiplying the circle bound by all three finite-polynomial norms and 1/(1-2R) bounds the full reference integrand divided by w^2. The formal Series precision correctly remains 61. Cauchy yields coefficient bounds M R^(2-k); integrating and bounding the geometric tail gives precisely M R^(2-K) T^(1-K)/((K-1)(1-1/(TR))). Coefficient ball widths remain included in the finite jet sum.

   For the oriented integral from r0=3+iT to +i infinity, an antiderivative of r^-k is r^(1-k)/(1-k), so the definite integral is r0^(1-k)/(k-1). There is no additional i. An independent 70-digit mpmath quadrature of the midpoint Laurent reference, parametrized by t=T/u and including dr=i dt, agrees with the analytic primitive to better than 1e-60. This checks orientation and algebra only; that numerical quadrature is not a rigorous independent GR integration.

7. **Provenance.** Verified that approved source/finite-field/finite-overlap/horizon/tail-preparation files and approved overlap/tail code have no diff from the Phase 3 baseline in this review. The preparation's pole-certificate hash agrees with the pinned pole file; its center agrees, a is exactly 1/4, and all four source sign identities are present. Source hashes and matching serialized q boxes are checked by the implementation. The replay uses approved finite and horizon enclosures unchanged; it does not independently re-prove those prerequisites.

## Executed evidence

Artifacts are in `data/raw/p4/tail_independent_review/`:

- `overlap_tail_replay.json` and `replay.log`: fresh 384-bit replay reproduces the reported refined tail/full overlap and internal error estimates.
- `unit_tests.log`: both endpoint tests PASS.
- `math_checks.py`, `math_checks.json`, `math_checks.log`: independently solved exact residual equations, comparison with approved polynomial coefficients, independent midpoint reference-jet quadrature, and serialized-radius audit. All checks PASS; the serialization discrepancy is explicitly recorded.
- `execution_provenance.json`: exact commands, exit codes, Python/Flint versions and relevant code/input/output hashes.

The approved old coarse tail enclosure remains intact. The tighter endpoint bound is useful production evidence at the one authorized anchor, while independent overlap implementation, physical residue normalization, full reconstruction error propagation and independent packet PDE validation remain separate requirements.
