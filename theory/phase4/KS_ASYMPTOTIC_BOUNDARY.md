# Asymptotic KS boundary and physical extraction identities

Implementation derivation, not an executed physical boundary benchmark.
These identities describe the boundary errors that must be controlled in
the independent evolution. They do not modify the frozen prediction or
permit omitting the exterior nonlinear source.

Use the same T=t+x-r, f=1-2/r, c=(r-2)/(r+2), U=V/f. Let

    U_l(r)=sum_{j>=2} U_j r^-j, U_2=l(l+1).

For a pure incoming sector write Phi=sum_{n=0}^N r^-n F_n(v),
v=T+r=t+x. Direct substitution into L Phi=S, L=d_x^2-d_t^2-V,
and division by f gives

    (L Phi)/f=sum_n[-2n r^(-n-1) F_n'
         +n(n+1) r^(-n-2) F_n
         -2n(n+2) r^(-n-3) F_n-U r^-n F_n].       (1)

Thus, for a corresponding pure incoming source expansion
S/f=sum_{j>=2} S_j(v) r^-j, the coefficient recursion is

    2n F_n'=(n-1)n F_{n-1}-2(n-2)n F_{n-2}
              -sum_{j=2}^{n+1} U_j F_{n+1-j}-S_{n+1}, n>=1, (2)

where negative-index fields vanish. In particular F_1'=-(l(l+1)F_0+S_2)/2.
All causal primitives have zero past constants; future polynomial tails
of a primitive are retained and estimated, not silently reset to zero.
For outgoing u=T+r-2x=t-x, the same substitution reverses the derivative
term in (1), hence the right hand side of (2) changes sign for G_n'.
In particular G_1'=(l(l+1)G_0+S_2,out)/2.

At a finite outer radius the characteristic variables satisfy EXACTLY for
these finite series

    X_in=(1+c) sum_n F_n'/r^n-c sum_n n F_n/r^(n+1),
    Y_in=sum_n n F_n/r^(n+1),
    X_out=-c sum_n n G_n/r^(n+1),
    Y_out=(2/f) sum_n G_n'/r^n+sum_n n G_n/r^(n+1). (3)

Consequently zero independent quadratic incoming radiation at infinity
means F_0,quadratic=0. It does NOT set X_quadratic(R)=0. The forced
incoming particular coefficient obeys F_1,quadratic'=-S_2,in/2.
Outgoing potential/source corrections also contribute to X at finite R.
The sign of the outgoing time coordinate in (3) is essential.

Physical leading E-news for a directly evolved master is g_l G_0'. For
a parent primitive chi with phi=chi_T, it is g_l G_0,chi''. In particular
fY/2 at finite R contains incoming r^-2 and outgoing r^-1 corrections;
it is not automatically the asymptotic physical news.

Mixed incoming/outgoing source sectors depend on BOTH u and v. They
cannot be assigned an F_n(v) or G_n(u) primitive merely by naming them
incoming/outgoing. Their exterior effect requires explicit characteristic
integration or a controlled error estimate and independent outer-boundary
variation. No such mixed term is dropped from the complete interior source.

For example, on the exterior null characteristics, X_S=Phi_t+Phi_x obeys

    partial_u X_S=-(V Phi+S)/2,
    X_S(u_R,v)=2F_0'(v)-1/2 integral_{-infinity}^{u_R}(V Phi+S)(u,v) du. (4)

Here X_S=(1+2/r)X_KS; the two characteristic normalizations must not be interchanged at finite radius.

This formula includes mixed sectors and outgoing-generated inward forcing.
It is an identity, not yet a closed boundary algorithm: the full exterior
Phi is needed, and its approximation/tail errors must be propagated. A
leading-series or iterative implementation must be validated explicitly.
Pure incoming source S_2(v)/r^2 in (4) reproduces the leading correction
-S_2/R in X, consistent with (2)-(3).

Required before physical production: choose/register a finite expansion
and/or exterior characteristic solver, retain all source sectors, validate
its residual and tail/initial errors, compare boundary/order refinements,
and extract G_0 news consistently. The existing manufactured tests impose
analytic manufactured boundary data; they do not establish this physical
boundary condition or P4.5.

Executable independent algebra replay: `python3 src/p4_ks_boundary_identity.py`.
It applies the original Schwarzschild operator directly to arbitrary symbolic
finite-series coefficient functions and verifies (1) and both directions
of (3) exactly at N=4. Actual log/results: ks_boundary_identities.log/json.
This algebraic identity check supplies no finite-order truncation bound.
