# Validated linear conditioning extension

This calculation changes no approved certificate or contour. It reuses the exact l4 Zerilli potential, convergent horizon Frobenius construction, residual Volterra initialization and validated Taylor steps in p3_v9_jost_certificate.py. The new evaluated fields are h(-q), F(q), F(conjugate(q)) at real r=3. Only linear fields are evaluated; no nonlinear held-out target is touched.

## Bounds on the additional chambers

Horizon initial data: the existing majorant uses |Im z|<.11, not a sign restriction, and remains valid for z=-q (upper-left). The real-r weighted logarithmic bound a/3+.22a bounds a/3-2 Im(z)a for either sign in that band. All Taylor analytic-disk norm bounds use |z| only. Thus the existing horizon propagation covers h(-q).

Outgoing upper-ray data: for z=conjugate(q), Re z>.79 and Im z>0. For r=3+it, a=r/(r-2) has Re a>=1 and Im a<=0. The downward propagation diagonal is Re(-2 z a)<=-2 Re z<=-1.58, stronger than the -.1.36 bound used in the approved proof. The off-diagonal bounds and residual moments depend only on |z| and Re z; unchanged bounds apply. The outgoing ray Volterra damping is no weaker than for q. The same ray can rotate to positive real r for upper-right z: the outgoing exponential decays throughout that swept sector. Hence this F(conjugate q) is the physical upper-half-plane outgoing germ.

Real potential symmetry gives F(-q,r)=conj(F(conjugate q,r)) at real r. This uses frequency reflection z->-conjugate z and complex conjugation, not the invalid off-axis substitution F(-q)=conj(F(q)). Both outgoing fields are independently propagated. h(-q) is independently horizon-propagated.

## Direct coefficient extraction

At w=-q, use h(w)=e^(-iwx)n, F(w)=e^(iwx)m, F(-w)=e^(-iwx)k with p=d_x n, p_m=d_x m, p_k=d_x k. Then

    W_in,out=k p_m-p_k m+2iw k m,
    Ain=(n p_m-p m+2iw n m)/W_in,out,
    Aout=e^(-2iwx)(k p-p_k n)/W_in,out.

Check W_in,out encloses2iw. R4(-q)=Aout/Ain is then interval division with nonzero denominator. This does not assume the selected nonlinear residue identity or use a target residue.

The input q is a rectangle with component radii1e-25 enclosing the approved root disk. Every parameter radius propagates through ball coefficients; midpoint resets are charged by the approved weighted error scheme. The derivative at the exact pole is the freshly replayed center derivative with a further2 rho M2 error, M2=2.72e16. This is conservative for the rectangle enclosing the disk.

These are rigorous linear enclosures conditional on the approved proof constants. No finite-resolution difference is promoted to a bound. Nonlinear complete-contour errors, source endpoints and practical real-data reconstruction remain separate obligations.
