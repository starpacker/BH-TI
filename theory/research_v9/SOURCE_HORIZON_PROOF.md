# Complete EEE horizon source regularity: exact EF matrix and regulator identity

Date: 2026-12-04. This proof concerns the actual pinned generated EEE source. Its finite bare-source identities have been executed for all three angular orderings224,242,422, with successful cases recorded in `SOURCE_HORIZON_MATRIX_IDENTITIES.jsonl`. The full-source conclusion combines those identities with the explicit product rule HREG below. It does not replace the complete source with the bare source.

## H1. Exact horizon variables and the first Frobenius constraint

Set M=1, y=r-2, f=y/(2+y), x=r+2log(r/2-1). For an ingoing horizon-normalized parent put

    h_l(z,r)=exp(-izx)n_l(z,r).

The convergent Frobenius/Volterra construction makes n analytic in y and holomorphic in z away from the horizon resonance lattice. Its exact equation is

    f n''+(f'-2iz)n'-U_l n=0, U_l=V_l/f.

At r=2, f'=1/2. Thus

    n'(2)=alpha_l(z)n(2),
    alpha_l(z)=U_l(2)/(1/2-2iz),
    alpha_2(z)=27/[14(1-4iz)],
    alpha_4(z)=121/[14(1-4iz)].                                (H1)

These specific rational constants come from the pinned Schwarzschild Zerilli potential; no frequency conjugation is used. For independent analytic EF variables (n,n') the corresponding master value/derivative pair is

    phi=exp(-izx)n,
    psi=exp(-izx)[n'-iz r n/(r-2)].                            (H2)

## H2. Finite exact bare-source matrix certificate

Remove the source's regulator contribution by setting every c[j,k] and every clog coefficient to zero, keeping **all** terms of `SourceScalarEEE` and the exact angular factors. This defines S_bare, rather than an approximation to it. The full regulator is restored by HREG below.

After substitution (H2), strip the common phase exp(-i(u+v)x) and write

    S_bare,strip = D00(r)n1 n2+D01(r)n1 n2'
                       +D10(r)n1' n2+D11(r)n1' n2'.

The four D entries are exact rational functions of r,u,v. The executable certificate `src/p3_v9_tail_identity.py --horizon-matrix` evaluates the four constant EF basis pairs in the **entire** generated source with these regulator coefficients zero. Exact Laurent arithmetic includes all negative powers and tracks its remainder order. It proves:

1. Every negative y-power coefficient of every D entry vanishes exactly. Each D is therefore analytic at y=0, because it is rational and its possible singularity there is a finite pole.
2. Let dij=Dij(2). The exact rational identity

       d00+d01 alpha_l2(v)+d10 alpha_l1(u)
                         +d11 alpha_l1(u)alpha_l2(v)=0         (H3)

   holds as a function of u,v. This is checked by exact numerator equality in the algebraic rational-function field, not by sampling frequencies.

For the (2,2)->4 case d11=0; the other entries and their exact formulas are in the artifact. The method does not assume d11 vanishes in another angular ordering.

Analytic parents satisfy n_j(r)=n_j(2)+O(y), n_j'(r)=alpha_j n_j(2)+O(y). Substitution into the analytic D matrix and (H3) gives

    S_bare,strip = O(y),
    S_bare = exp(-iwx) f A_bare(r;u,v), w=u+v,                (H4)

where A_bare is analytic at r=2 and locally holomorphic in the frequency parameters. Division by f is harmless after the proved first-order zero. This uses only the first exact ingoing Frobenius constraint, avoiding a large higher-order expansion.

## HREG. The actual full regulator is analytic in EF variables

The generated prefix defines a bilinear regulator

    Q_poly=C1 phi1 phi2+f C2 phi2 psi1+f C3 phi1 psi2
                                    +f^2 C4 psi1 psi2,
    Cj=sum_{k=-2}^3 c[j,k]r^k.

All Cj are analytic near r=2. In the generated evaluator, the logarithmic derivative terms appear as clog/r and -clog/r^2, while no explicit log(r) value is retained. Their exact operator form is

    S_reg=L_w Q_poly+[L_w,log r]Q_log,                         (HREG)
    L_w=partial_x^2+w^2-V_L.

Here Q_log has the same four bilinear master structures, with their effective log coefficients read from the evaluator:

    (clog_1, clog_2, (u/v)clog_2, -clog_1/(uv)).

For example generated `_t99` is u*clog_2/(r*v), and `_t115` contains -clog_1/(r*u*v). The second-derivative terms have the corresponding negative inverse-r^2 coefficients. Formula HREG follows directly by applying the product rule to the generated `_t39`, its first derivative `_t142`, and its eliminated second derivative: the polynomial part supplies L_w Q_poly, while replacing Cj' by Cj'+clog_j/r and Cj'' by Cj''-clog_j/r^2 supplies the commutator. Higher parent derivatives are eliminated using the actual homogeneous Zerilli equations, as in the generated source; this equality is asserted on those parent solutions.

For actual analytic EF parents,

    f psi_j=exp(-i omega_j x)(f n_j'-i omega_j n_j).

It follows that Q_poly=exp(-iwx)q_poly and Q_log=exp(-iwx)q_log with analytic q_poly,q_log at r=2, regardless of their positive radial powers at infinity. Compute explicitly:

    L_w[exp(-iwx)q]
       =exp(-iwx) f [f q''+(f'-2iw)q'-U_L q],

    [L_w,log r][exp(-iwx)q]
       =exp(-iwx) f [2f q'/r-2iw q/r
                                      +(f'/r-f/r^2)q].        (H5)

Every bracket is analytic at r=2. Therefore S_reg=exp(-iwx) f A_reg with analytic A_reg. Combining (H4) and (H5), the **complete actual regularized EEE source** satisfies

    S_EEE[h_l1(u),h_l2(v)]
       = f exp(-iwx) A(r;u,v),                               (H6)

where A is analytic in r at the horizon and holomorphic in parameters on the stated Frobenius/coefficient domain.

This proof does not use an assumed arbitrary regularization prescription. It treats precisely the polynomial and effective logarithmic derivative structures present in the pinned evaluator. Section 9 of SOURCE_INFINITY_PROOF.md separately proves invariance of the actual six free regulator constants and of an explicitly decaying broader class; nondecaying master changes require their own Bondi-extraction correction.

## H3. Consequence for the actual source overlap

The output ingoing solution is h_L(w)=exp(-iwx)n_L. Equation (H6) makes the actual overlap measure

    h_L(w) S_EEE dr/f
        = exp(-2iwx)n_L(r)A(r;u,v)dr
        = C(w)y^(-4iw) times an analytic function of y dr.    (H7)

Consequently the horizon integral is absolutely and locally uniformly convergent whenever Im w>-1/4 and the parent EF solutions are analytic in the parameter domain. Parameter derivatives introduce only powers of log y, which remain integrable under this strict inequality. Thus the horizon contribution is directly holomorphic throughout that domain. No Mellin finite part or unphysical contour choice is necessary near the selected off-axis q4.

For a=.25 and the common Omega in JOST_NOTE.md, the signed outputs are s,-a,a-s, with imaginary parts in (-.11,-.08), 0, and (.08,.11), respectively. All satisfy Im w>-.25 with a uniform margin. The horizon response therefore contributes no new pole at q4 in any cyclic term. The infinity endpoint and its common sheet are established separately in SOURCE_INFINITY_PROOF.md, and compact radial segments are holomorphic by analytic ODE dependence.

## Reproduction and provenance

The `--horizon-matrix` mode supplies the bare rational coefficient identities and H3. Its JSON contains all four basis coefficient constants, their formal precisions, the exact first horizon derivative factors, and the identically zero constrained constant. The companion `SOURCE_HORIZON_IDENTITIES.jsonl` record has `precision_kind=proved_vanishing_order_from_exact_matrix_and_regulator_lemma`: it records the resulting full-source O(y) theorem, not a claim that a brute-force full-source high-order expansion finished. Its proof dependencies explicitly point to the matrix artifact and HREG.

Brute-force symbolic Frobenius expansions at orders 8 and 6 were stopped for computational cost before establishing a full-source identity. They supply no proof evidence and are superseded by the simpler matrix proof, not reclassified as successful runs. The finite matrix calculation plus the displayed operator product rules are the load-bearing argument.

All three matrix runs exited0. Default `--horizon-matrix` covers224 and242; add `--angles=424` for the reversed ordering. Logs are `SOURCE_HORIZON_MATRIX_IDENTITIES.log` and `SOURCE_HORIZON_MATRIX_424_IDENTITIES.log`. The compatibility theorem record is in `SOURCE_HORIZON_IDENTITIES.jsonl` for every ordering.
