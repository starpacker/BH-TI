# Independent review of complete complex Path A — progress checkpoint

Reviewed 2026-12-04: Julia complete cyclic worker, precision-source adapter, canonical fields and Laurent algebra; Python exterior moments and complex-kernel analyzer; completed real-T2, probe and coarse contour records. Medium/fine calculations were live and were not interrupted or modified. This is a scoped progress review, not Phase 4 acceptance. The reviewer edited no production or source files and ran no held-out calculation.

## Blockers and concrete findings

1. **Production convergence/error certification is incomplete.** At this checkpoint only the coarse 16-node complex contour is complete and compared. Medium/fine hierarchy, independent endpoint/tail/precision error propagation and the full ledger remain pending. The finite Taylor last term, horizon leading-term consistency and basis-Wronskian residual are numerical diagnostics, not rigorous enclosures of field or source error. No complex-contour, P4.4, P4.7 or full Phase 4 gate is awarded here.

2. **Important analyzer fail-open issue, REPAIRED / VERIFIED.** The original geometry/inventory validator accepted copied probe records containing a NaN tail coefficient, NaN tail weight, Wronskian_error=1000 or NaN Wronskian_error. The analyzer also hardcoded the source hash without consuming the execution metadata. These can turn unverified evidence into an apparently complete kernel artifact. The implementer changed only the Python analyzer: it now rejects nonfinite numeric fields, negative diagnostics and Wronskian consistency errors above the explicit 1e-12 screen; validates the metadata source hash against vendor bytes, arithmetic-adapter hash, independent-path flags, a, node count, frozen radius and registered bits/R/T/tail degree; and includes the validated provenance. Independent copied-record rechecks reject all four failures and altered independence flags, while completed real-T2/probe/coarse data and metadata pass. All eight final analyzer tests pass. The 1e-12 screen is a diagnostic acceptance threshold, not a certified near-pole field-error bound.

3. **No independent packet PDE validation is supplied.** `p4_time_source.py` correctly labels itself an exact finite-radius source-operator compiler. It does not evolve a GR PDE or establish a packet waveform/absorption comparison. Its documentation and the current time-domain report do not misrepresent it as P4.5 evidence. Radial-coordinate conversion, causal primitive/constraint initial data, packet extraction and an independent energy contraction still require implementation and validation.

No critical signed-normalization or exterior-sheet formula defect was identified in the reviewed implementation. The findings above do not turn the completed coarse result into a validated production result.

## Direct physical and Green normalization

For each cyclic term the worker independently assembles the complete exchange-summed Einstein source, integrates the unit-horizon output homogeneous solution against it, and divides by its actual determinant D=W[h_out,F_out]. With the operator convention used here the Green derivative jump is +1, so there is no extra minus in this radial quotient.

The upstream strain coefficient is the atoh ratio times the integral divided by D Ain1 Ain2. This is consistent with the published -i/(2 w Ain_out) factor because D=2iw Ain_out. The Python analyzer then computes B=i w Q/(2 sqrt(2) u v). All modes are E, so no axial phase factor is required. The factor two is input exchange; it is not an additional perturbative factorial. The signed frequencies u, v, w are retained without replacing w by |w|. Reflection is evaluated at the actual opposite-output mode ws[k], and C=-R B is correct since the magnetic labels 2,2,-4 are all even. The three different angular orderings (2,2,4), (2,4,2), (4,2,2) are explicitly evaluated; neither feedback is omitted.

The current Path A source supports this EEE development case. This scoped review supplies no extension to every parity channel or to a general production angular catalog.

## Canonical field sheet

The factored incoming field is h=e^(-izx)n, with p=n_x; the implemented radial system n_r=p/f, p_r=U n+2iz p/f has the correct signs. The outgoing factored system uses the opposite sign. The tortoise logarithm is continued from real r>2 through the right exterior half-plane.

`canonical_outgoing` uses the upper vertical ray for Re z>0 and lower vertical ray for Re z<0. In the authorized nonsoft frequency chambers these rays provide outgoing exponential damping. For the upper-half-plane physical germ, rotation between the appropriate signed vertical ray and the positive real-r ray stays in the exterior quadrant, avoids coefficient poles/cuts and retains damping. Continuation to the lower-half-plane positive-frequency germ uses the same fixed ray. Thus F(z) and F(-z) are independently constructed canonical branches rather than an invalid off-axis complex-conjugation shortcut.

Matching uses W[F(-z),F(z)]=2iz and computes Ain=D/(2iz), with the appropriate exponential factor in Aout. The separately stored numerical basis W checks that normalization. The frequency-cache key removes only signed zero; it preserves distinct nonzero contour perturbations. Finite arithmetic rounds the exact binary center at the selected working precision; the analyzer compares actual coordinates against the frozen rational center/radius rather than allowing a moved contour.

An independent Julia field-test replay passes all five checks. At 384 bits it reproduces |D(q)| about 3.3e-62 and basis-W error about 8.41e-56, and the expected determinant derivative. The real parent flux test also passes. These are numerical consistency tests against approved linear data, not a new interval proof of the complete nonlinear contour calculation. Completed coarse records have maximum basis-W error about 1.52e-21, dominated by the smallest-frequency branch; this is distinct from the tighter selected-output field fixture.

## Eight exterior sectors and analytic moments

Expanding each of the three horizon solutions in canonical incoming/outgoing Jost pieces produces all sign triples (so,s1,s2) in {-1,+1}^3. Their coefficient is the product of the corresponding Aout/Ain connection factors. Factored derivatives use P'_j+i s_j omega_j P_j/f, as required for each signed exponential.

The combined phase is

    tau = so(u+v)+s1 u+s2 v = (so+s1)u+(so+s2)v.

This sign-tag formula preserves structurally zero phases exactly. The phase decomposition is

    exp(i tau x) = exp(i tau r) (r/2)^(2i tau) (1-2/r)^(2i tau).

The last factor is included in the Laurent coefficient jet, and division by f is retained. Independent numerical checks of this factorization for all eight signs agree beyond 130 digits. The raw-source basis's discarded powers below r^-2 are supported by approved exact source identities, not by observed floating smallness; their floating defects remain recorded. The Laurent precision is tracked before terms through the specified finite tail degree are selected.

For a term r^-n the remaining moment is

    2^(-2i tau) (-i tau)^(n-1-2i tau)
        Gamma(1-n+2i tau, -i tau R).

It follows by integrating exp(i tau r) r^(-n+2i tau) from R to infinity on the continued exterior contour. Both the power of two and incomplete-gamma exponent are correct. At tau=0 its limit is treated separately as R^(1-n)/(n-1); the nonoscillatory sectors are not discarded. On the authorized signed chambers Re tau is nonzero unless the phase vanishes structurally, so -i tau does not cross its principal negative-real cut when continued from the corresponding signed-real germ. Right-quadrant contour deformations do not cross a spatial logarithm cut. Both signed damped-ray moment tests pass independently, including the zero-phase test. The finite expansion itself remains an approximation requiring tail-degree and boundary refinement; the analytic moment does not certify the omitted source/field remainder.

## Full-source preservation and evidence

The vendor source hash is independently confirmed as `f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327`. The arithmetic adapter recursively preserves the original statements and source expressions, promoting Float64 conversions, scalar divisions, square roots, pi and numeric literals to BigFloat arithmetic. It does not replace the source by an approximate model or selected resonant terms. Inspection found no source-term deletion. Existing independent exact-angular scalar fixtures and their recorded source hash support this arithmetic crosswalk; they are algebra tests, not a substitute for physical convergence.

The worker and kernel-building analyzer do not import the direct residue implementation or read a direct target to construct K. The three full Green evaluations and all exterior sectors are computed first. Subsequent comparison or thermodynamic residue conversion must remain distinguishable from how K was built. The complete feedback contour integrals being extremely small numerically is consistent with holomorphy, but their observed roundoff-scale values are not certified error bounds or an executed analytic-zero theorem.

Independent inventory audit verifies:

- Real-T2: 3 channel rows and 360 tail rows, all eight sectors and orders 2..16 per channel.
- Frozen probe: the same complete inventory, but only one contour point; it is not a contour-residue validation.
- Coarse: 48 channel rows and 5760 tail rows, exactly 16 frozen contour nodes, all three cyclic terms and all eight sectors/orders at every node. Independently summing C into K and recomputing the oriented trapezoidal residue reproduces the stored result.

Real-T2's three complex C values agree within the approved Phase 2 empirical uncertainties. The separately recorded coarse comparison differs from the independent DOP853 fine residue by about 1.87962e-6 relative. This is encouraging single-level agreement, with no hierarchy or certified-error PASS inferred. Completed medium/fine validation and any new gate decision require a later evidence review.

Review artifacts are under `data/raw/p4/complex_path_independent_review_20261204/`: initial and repaired copied-record fail-closed audits, eight final analyzer tests, two moment tests, the independent five-check Julia field replay, Laurent algebra replay, inventory/phase/contour math audit and execution/code/input provenance. No production source was changed by the reviewer and no live Julia calculation was interrupted.
