# Certified absolute bound on the complete selected-residue infinity tail

Units M=1; q is the exact zero enclosed by `jost_certificate_final.json`,
a=1/4, b=q−a. Write h2(z)=e^(−izx)n_z and F4(q)=e^(iqx)m.
The relevant overlap is I+=∫F4(q) S[h2(a),h2(b)] dr/f. On r=3+it its
exponentials cancel because q=a+b. This note bounds its entire tail t≥80;
no numerical extrapolation enters the bound.

## Exact source reduction

The complete pinned source is a bilinear expression

    S=A(r)φ1φ2+B(r)φ1ψ2+C(r)ψ1φ2+D(r)ψ1ψ2.

The eight exact rational certificates in `SOURCE_TAIL_IDENTITIES.jsonl`
include all four sign combinations for this angular ordering, with forbidden
r^d,d≥−1 coefficients identically zero and a tracked O(r^−4) remainder.
Strip each parent exponential and arrange its two Jost columns as a matrix.
Its leading constant matrix is [[1,1],[iz,−iz]], determinant−2iz≠0.
The inverse is a formal power series with no negative powers. Applying
these inverse matrices to the four source-sign identities proves that
**each raw bilinear coefficient A,B,C,D is O(r^−2)**. This is an exact
algebraic implication, not an inference from small interval coefficients.
The exact residual estimates in `SOURCE_INFINITY_PROOF.md` justify the
corresponding statement for the actual solutions. The raw coefficients are
rational, so their own local expansions in w=1/r are convergent after
removing the proved removable singularity at w=0.

For sharper but still elementary bounds, choose finite degree10 incoming
polynomials P_a,P_b using the actual l=2 recurrence. Define

    k_z=f P_z'/P_z,   e_z=p_z−k_z n_z,   p_z=∂x n_z.

These are exact changes of variables. No claim is made that P is a
convergent infinite Jost series or that it approximates n with a specified
relative error. Substitution gives the exact identity

    S_stripped=E(r)n_a n_b+B1(r)n_a e_b
                       +C1(r)e_a n_b+D1(r)e_a e_b.

`src/p3_v9_tail_bound.py:expression` evaluates these four rational functions
from the entire published source. They too are O(w²), by the preceding
matrix lemma. On |w|≤R=1/30, the polynomial estimates
Σ_{j≥1}|P_j|R^j<.458 and <.188 prove P_a,P_b have no zeros. All source
spatial poles and f=0 are outside this disk. Thus E/w²,B1/w²,C1/w²,D1/w²
are holomorphic on a neighborhood of its closure.

## Rational Taylor and Cauchy bounds

The numeric Laurent ring propagates the formal truncation order through
every operation; the final certified coefficient order is61. Coefficient
balls enclose the exact rational Taylor coefficients, including frequency
uncertainty. The known zero coefficients below order2 are set to zero
using the exact source lemma, not because their balls contain zero.

The circle |w|=1/30 is covered by128 certified angular arcs, evaluated with
outward-rounded complex balls. The full rational expression, including
every original source term, bounds |G(w)/w²| by M on the circle. For
K=61 and |w|≤1/80, Cauchy's estimate gives

    |G(w)−Σ_(k=2)^(K−1)g_k w^k|
       ≤ M R^(2−K)|w|^K/(1−|w|/R).

Consequently, since |3+it|≥t,

    ∫_80^∞ |G(1/(3+it))|dt
       ≤ Σ |g_k|80^(1−k)/(k−1)
          +M R^(2−K)80^(1−K)/[(K−1)(1−1/(80R))].

The raw Cauchy majorants are deliberately large, around10^9; the high-order
Taylor remainder still makes them harmless. The integrated bounds are

    E < .016575363,
    B1 < .008518612,
    C1 < .050499691,
    D1 < .007934866.

The JSON files carry full ball values and provenance; rounded numbers here
are descriptive only.

## Uniform bounds for the actual parent fields

The certified finite-contour engine supplies n_z,p_z at r=3+80i.
On the upper vertical ray,

    d_t n=i a_r p,  d_t p=i U2 n−2z a_r p,
    a_r=r/(r−2),  |a_r|≤1+2/t,
    |U2|≤20/t²+2/t³.

The weighted complex norm is |n|+3|p|. The second column logarithmic norm
is≤|a_r|/3−2Re(z a_r)<0 for both parents; the first is≤3|U2|.
Thus, with JV=20/80+1/80²,

    |n_z|≤Nz=norm(state_z(80)) exp(3JV).

The actual damping has lower bound κz=2[Re z−2|z|/80]>0. Variation of
constants gives |p_z|≤|p_z(80)|+Nz(20/80²+2/80³)/κz. Moreover,

    |k_z|≤(1+2/80) Σ j|P_j|80^(−j−1)
                         /[1−Σ |P_j|80^(−j)].

It follows that |e_z|≤|p_z|+|k_z|Nz. The executed bounds are

    Na <20.74481, Nb <1.30278,
    ea <.204564, eb <.00549678.

Again these are uniform true-field bounds, not claims of asymptotic error.

## Complete tail and exact scope

The outgoing Jost Volterra estimate gives |m|≤exp(JV/.79)<1.372527 and
|1/f|≤1+2/80. Combining all four absolute integrals proves

    |I+_infinity| ≤ |m|max (1+2/80)
       [NaNb Eint+Na eb Bint+Nb ea Cint+ea eb Dint]
       < .650524984149.                            (T)

The successful executed result is `infinity_tail_certificate.json` with its
log. It is an **absolute** bound, sufficient for proving nonzero overlap
when combined with the finite contour and separately certified horizon.
It is not an estimate of the actual complex tail value. The approximately
1/T-corrected numerical probes remain labeled uncertified.

Reproduce from the repository root, with python-flint0.9.0 installed:

    PYTHONPATH=/tmp/bhti-v9-python python src/p3_v9_tail_bound.py
    PYTHONPATH=/tmp/bhti-v9-python python src/p3_v9_tail_bound.py --certificate

The preparation records source hash, exact selected-pole identity,
polynomial order, circle arcs and formal precision. The certificate rejects
missing/mismatched source-sign identities, provenance or certified fields.
This note alone establishes neither the horizon contribution nor the full
Phase3 inverse theorem.
