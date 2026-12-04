# A common-sheet linear Jost lemma and a rigorous resonance-certification protocol

This note concerns only the pinned Schwarzschild linear Zerilli equation, with M=1 and l=4. Sections 1–4 supply an analytic linear proof conditional only on a zero in the specified disk. Section 7 supplies an executed complex-ball certificate for existence and simplicity of that zero. Neither part establishes any second-order Einstein-source continuation. No physical admissibility condition is changed.

## 1. The equation and domains

Write x=r+2 log(r/2−1), f=1−2/r, and y_xx+(z²−V)y=0. Direct simplification of the actual `VZ` in `external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl` gives

    U(r):=V(r)/f(r)=126/(3r+1)²+6/r²+2/r³.

In particular 0<U(r)<20/r² on r≥2. Define

    Ω={.79<Re z<.83, −.11<Im z<−.08},
    D0={|z−(.809178−.094164 i)|<.001}.

Throughout Ω, .79<|z|<.85. Let h(z,x) be unit ingoing at the horizon, h~exp(−izx). Let F(z,x) be the outgoing infinity solution F~exp(izx). For z in Ω, construct F(z) on the vertical exterior contour r=3+it, t≥0, and then solve the regular ODE back to r=3. Construct F(−z) by its ordinary upper-half-plane real-r Volterra equation. These choices specify the continuation sheet; they are not independent choices of growing asymptotic solutions.

## 2. Construction and common-sheet justification

For h put m_h=exp(izx)h. Its Volterra kernel, up to an immaterial overall sign convention, is

    [exp(2iz(x−y))−1] V(y)/(2iz),   y≤x.

Because V(y)=O(exp(y/2)) at the horizon, the Volterra series converges locally uniformly for Im z>−1/4; h(−z) also exists when Im z<1/4. Thus both horizon solutions are holomorphic throughout the strip |Im z|<1/4. This is a convergent integral construction, not a truncated horizon asymptotic series.

For the outgoing solution m_F=exp(−izx)F the analogous Volterra integral runs from x to infinity and has kernel bounded by |V dx|/|z| whenever Im[z(x(t)−x(s))]≥0 for t≥s. On the vertical contour,

    dx/dt = 2t/(1+t²) + i[1+2/(1+t²)].

Consequently Im(z dx/dt)≥Re z−|Im z|>.68 on Ω. Moreover

    ∫₀∞ |V dx| = ∫₀∞ |U(3+it)|dt
       ≤126∫₀∞dt/(100+9t²)+6∫₀∞dt/(9+t²)
         +2∫₀∞dt/(9+t²)^(3/2)
       =3.1π+2/9<10.

The iterated Volterra integrals are bounded by Q^n/n!, Q≤10/|z|. They and their parameter derivatives converge normally on compact subsets, giving a holomorphic solution and the stated unit normalization. The construction extends to a connected frequency neighborhood reaching a positive real interval: on the same vertical ray it works for Re z>|Im z|. For Im z>0 close to that interval, its contour can be rotated to the real-r ray. The rational coefficient U has no pole in the swept right-half-plane sector; the logarithm in x uses its branch continued from r>2; integrals on the closing large arc tend to zero since U=O(r^−2) and the exponential has nonpositive real exponent. This proves equality with the usual physical upper-half-plane Jost solution on a nonempty open overlap, hence fixes its continuation to Ω.

For F(−z), the real-r construction works for Im(−z)>0. Its analytic continuation to a positive-real-z interval from below agrees with the physical incoming real-frequency solution. It can also be continued across that interval by a downward contour rotation. Thus F(z),F(−z),h(z),h(−z) are the paired continuations of the *same* real-frequency bases, on a connected neighborhood containing that real interval and Ω. In particular no real-frequency conjugation identity is being imposed at complex z, and no undetermined Stokes admixture is admitted.

At real positive z the standard Wronskians are W[F(−z),F(z)]=2iz and W[h(z),h(−z)]=2iz. Holomorphic continuation gives these equalities on Ω. Define coefficients there by

    h(z)=A_in(z)F(−z)+A_out(z)F(z),
    h(−z)=A_in(−z)F(z)+A_out(−z)F(−z).

The second line also defines precisely the sheet of its coefficient A_out(−z). Taking Wronskians yields the proved connection identity

    A_in(z)A_in(−z)−A_out(z)A_out(−z)=1.             (1)

## 3. Exclusion of the mirrored denominator zero

For any z∈Ω put w=−z. Then Im w>0 and Re w<0. If A_in(w)=0, h(w) is a multiple of F(w), decaying at both real-x ends. It is a nonzero L² eigenfunction of the self-adjoint real Schrödinger operator −d²/dx²+V with eigenvalue w². The boundary terms vanish exponentially, so

    ∫(|y′|²+V|y|²)dx = w² ∫|y|²dx.

The left side is real, but Im(w²)=2 Re w Im w≠0. This contradiction proves A_in(−z)≠0 everywhere in Ω. This argument excludes the denominator zero only; reflection-numerator nonvanishing below follows from (1), not from a no-bound-states claim.

## 4. Explicit, conservative conditioning bound

All constants here are rounded outward using elementary inequalities; the wide margins avoid reliance on floating-point quadrature. Set x0=x(3)=3−2log 2, 0<x0<1.614, b=.11, μ=.79. At the horizon,

    I=∫₋∞^x0 V dx ≤5,
    J=∫₋∞^x0 exp[2b(x0−y)]V(y)dy
      ≤5 exp(.22)/(1−.44)<11.162.

Indeed x0−x(r)=3−r−2log(r−2) for 2<r≤3 and U≤5. For x≤x0 the kernel is bounded by (1+exp[2b(x0−y)])V(y)/(2μ); Gronwall therefore gives

    |h(±z,x0)|<H=34000,
    |∂x h(±z,x0)|<(11.162+.85)H=12.012 H.          (2)

For w=−z in the upper half-plane the real-r outgoing kernel has norm ≤I∞/μ, I∞=∫₃∞Udr≤20/3. Thus

    |F(−z,x0)|<G=5600,
    |∂x F(−z,x0)|<(20/3+.85)G<7.517G.             (3)

For example the first bounds follow from exp[bx0+(I+J)/(2μ)]<34000 and exp[bx0+I∞/μ]<5600. Wronskian formulas applied to (2)–(3) imply, uniformly on Ω,

    |A_out(z)|<2.4×10^9,    |A_in(−z)|<2.4×10^9.   (4)

Now suppose q∈D0 is **any** zero of A_in. Equation (1) implies A_out(q)A_out(−q)=−1. Therefore

    R(−q)=A_out(−q)/A_in(−q)
         =−1/[A_out(q)A_in(−q)],
    |R(−q)|>1/(2.4×10^9)²>10^−19.                 (5)

Both factors are finite and neither vanishes. This proves finite nonzero division and gives an inverse conditioning bound <10^19 at that exact zero. The bound is deliberately weak, but mathematical rather than numerical evidence.

One can also give an explicit neighborhood. The vertical-contour bound above gives

    |F(z,x0)|<390000,
    |∂xF(z,x0)|<10.85×390000.

Together with (2), this gives |A_out(−z)|<2×10^11 on Ω. Every q∈D0 is more than .012 from ∂Ω. On |z−q|≤.005, Cauchy with radius .005 therefore bounds |d[A_out(−z)]/dz|<4×10^13. At q, |A_out(−q)|>1/(2.4×10^9). Hence for |z−q|<10^−24 its change is <4×10^−11, leaving |A_out(−z)|>3.7×10^−10. Combining (4) with denominator nonvanishing shows

    R(−z) holomorphic and |R(−z)|>10^−19
    throughout |z−q|<10^−24.                       (6)

This minuscule disk is an existence/conditioning certificate for the linear factor only. It is not a useful pole-isolation disk for the nonlinear source. The proof does not require q to be simple.

## 5. A concrete rigorous L1 protocol (executed in Section 7)

Let D(z)=W[h(z),F(z)] at r=3. Its zeros are outgoing/ingoing QNMs on the declared sheet. Ordinary truncated asymptotic matching in the pinned Julia code is not an interval enclosure and cannot certify them.

A finite certificate can be produced as follows.

1. Compute a high-precision approximate zero, then replace its coordinates by exact rationals zc inside D0. Choose an exact rational radius ρ. These approximations only propose the certificate; they do not enter its proof unbounded.
2. Enclose h,h_x and their z derivatives at r=3 with outward-rounded complex interval arithmetic. Start at r=2+ε using a convergent Frobenius expansion with a proved recurrence majorant and interval remainder, then use a validated Taylor ODE integrator. The nearest nonhorizon coefficient singularity is r=0; the additional Zerilli pole r=−1/3 is farther away, so ε<1 has a strict analyticity margin. Exclude the exceptional Frobenius parameter values using the chosen frequency disk. An uncertified fixed-order series is insufficient.
3. Enclose F,F_x and frequency derivatives on the vertical contour. At a finite r=3+iT initialize using a finite inverse-r expansion P_N, with its residual E_N=(∂x²+2iz∂x−V)P_N computed as an exact rational function. The difference m_F−P_N obeys a Volterra equation forced by E_N. Its endpoint error is bounded by

       exp(Q_T)/μ × ∫_T^∞ |E_N dx|,
       Q_T=μ^−1 ∫_T^∞ |V dx|,

   and its derivative by the corresponding differentiated integral. These are explicit integrals of rational majorants on the ray. Use exact interval polynomial coefficients and bound each rational tail; no assumption of convergence of the inverse-r expansion is required. Propagate the endpoint balls down to r=3 with a validated complex ODE integrator. Parameter differentiation can be performed on the augmented ODE and on the residual estimates. Increasing T and choosing a suitable finite N can reduce the tail error to the required tolerance; increasing N alone at fixed T is not a convergence guarantee for an asymptotic series. The actual residual bound must be recorded.
4. Form interval enclosures d0⊃D(zc), d1⊃D′(zc). Obtain a uniform M2≥sup|D″| on the disk from interval integration over a parameter ball, or use the rigorous global bounds in this note and Cauchy on a larger disk contained in Ω.
5. Verify the strict scalar inequality

       upper|d0| +(M2/2)ρ² < lower|d1| ρ.           (7)

   Rouché then compares D(z) with D′(zc)(z−zc). It proves exactly one zero counted with multiplicity, hence existence, isolation, and simplicity. This avoids the error of proving only an approximate Newton convergence or counting zeros without controlling poles. D is holomorphic on Ω by Section 2.
6. Publish the rational center/radius, all interval enclosures, residual bounds, precision, dependency versions, executed source, and raw log. Repeat with independent integration/matching if feasible. Inequality (7) must actually pass. The executed implementation and logs are supplied in Section 7.

If historical identification as the globally *least damped* l=4 pole is needed, a local Rouché disk alone does not establish that ordering. The theorem can use “the unique l=4 pole in the certified disk” instead. A common disk avoiding parent/output poles in other angular channels requires their own certified exclusions or another rigorous spectral argument; neither the decimal list nor this l=4 proof does that.

## 6. What this closes and what remains open

The common-sheet hypothesis behind the linear Wronskian identity is now proved for the actual pinned l=4 Zerilli ODE on an explicit domain. Conditional on a resonance in D0, L5 has a proved finite/nonzero reflection factor and explicit conservative conditioning/neighborhood bounds. This is stronger than an unsupported analytic-continuation assumption. Section 7 executes an interval certificate of (7), closing selected l=4 existence/isolation/simplicity. The full L1 common-spectrum requirement remains OPEN: “fundamental” ordering and exclusions for other channels are additional questions.

Nothing here proves continued convergence of the complete Einstein source integral, feedback holomorphy, nonzero target overlap, admissible-regulator independence, or a nontrivial source-realized response class. Even a completed L1 certificate plus this L5 lemma cannot establish Route R or Phase 3 acceptance.

Primary research context: Bachelot and Motet-Bachelot's rigorous Schwarzschild resonance construction is discussed and referenced in Gajic and Warnick, *Quasinormal Modes in Extremal Reissner–Nordström Spacetimes*, Communications in Mathematical Physics (2021), https://doi.org/10.1007/s00220-021-04137-4 . Leaver-type numerical mode calculations are not automatically rigorous finite-disk simplicity certificates. The Laplace/Jost interpretation and the distinction from growing asymptotic boundary prescriptions are treated by Nollert and Schmidt, *Quasinormal modes of Schwarzschild black holes: Defined and calculated via Laplace transformation*, Physical Review D 45, 2617 (1992), https://doi.org/10.1103/PhysRevD.45.2617 . These references give context; Sections 1–4 above carry the local proof rather than importing an unverified numerical theorem.

## 7. Executed certificate (v9)

`src/p3_v9_jost_certificate.py` now implements the finite calculation above with python-flint 0.9.0 at 512-bit precision. The authoritative final run is `data/raw/p3/v9/jost_certificate_final.json` with its adjacent `.log`; earlier proposals and replays are preserved. The exact dyadic center is encoded by signed integer mantissa and binary exponent, in addition to a readable decimal. The certificate uses radius 10^−25 around approximately

    .80917837753223914069378919549111390477277
      − .09416396098892324940579979805425359618706 i.

The initial executed run gave D(zc) enclosed by ±8.28×10^−38 in each component, D′ approximately −3.82391632+11.22431731i, and the strict Rouché comparison 1.362×10^−34 < 1.1857×10^−24. The final JSON, rather than these rounded descriptive numbers, records the actual interval result. This certifies a unique simple l=4 pole in that disk. It does not certify its global ordering as the least-damped pole, exclusions for other angular momenta, or source-integral poles.

### Auditable error-propagation details

Use factored states (n,p=n_x) for h=exp(−izx)n and (m,p=m_x) for F=exp(izx)m. Their r-equations are

    y_r = [[0,a],[U, ±2iz a]] y,   a=r/(r−2),

with plus at the horizon and minus at infinity. Every external error is measured in the weighted complex norm |δy₁|+3|δy₂|. Midpoint resets charge the full sum of real and imaginary coordinate radii to that external error.

The horizon series is initialized at the *exact dyadic* r=17/8 (u=r−2=1/8), with 200 terms. Multiplication of its equation by (u+2)^3(3u+7)^2 gives polynomial coefficients A,B,C:

    A=u(u+2)^2(3u+7)^2,
    B=[2(u+2)−2iz(u+2)^3](3u+7)^2,
    C=−126(u+2)^3−6(u+2)(3u+7)^2−2(3u+7)^2.

The recurrence denominator for coefficient c_n is 196 n(n−4iz). With R=1/4, the code explicitly verifies

    Σ_{j≥2}|A_j|R^(j−1)
       +Σ_{j≥1}|B_j|R^j/(N+1)
       +Σ_j|C_j|R^(j+1)/(N+1)^2 <194,

and |196 n(n−4iz)|≥194 n² for all n>N=200 throughout Ω. Induction proves |c_n|R^n≤Cmax=max_{k≤N}|c_k|R^k for every n, giving geometric and differentiated geometric tails. The realized weighted initial tail is less than 1.79×10^−58. This is a convergent Frobenius tail proof.

At infinity, the finite order-60 inverse-r polynomial is initialized at r=3+100i. The code forms its full rational residual, without discarding the rounding intervals in coefficients which cancel symbolically. If H=(1−2/r)P_rr+2P_r/r²+2izP_r−UP, it explicitly represents H=Σ c_k r^−k/(3+1/r)^2. Since |3+1/r|≥3 and |r|≥t along r=3+it, a rigorous residual integral is

    J_E≤(1/9)Σ_{k≥2}|c_k|100^(1−k)/(k−1).

The potential tail satisfies J_V≤20/100+1/100². With μ=.79, Q=J_V/μ, Volterra gives

    |δm|≤exp(Q)J_E/μ,
    |δp|≤J_E+J_V exp(Q)J_E/μ.

The first executed run found J_E<2.58×10^−52 and weighted endpoint error <1.45×10^−51. No convergent inverse-r expansion is assumed.

For each ODE step choose an analytic disk radius R≤1, at most half the distance to every coefficient pole. Direct rational coefficient bounds give a matrix norm bound M on this disk. The exact solution with the midpoint initial state has norm at most S=exp(MR)||y₀|| there. Cauchy therefore bounds the weighted Taylor remainder after order 60 by S(|dr|/R)^61/(1−|dr|/R). The code requires |dr|/R<.2. Every independent-variable node and step is dyadic; there is no uncharged reset of r. Intermediate acb output radii account for polynomial roundoff, and the analytic remainder is added externally.

External errors are propagated using a logarithmic norm, avoiding an invalid assumption of contraction of an arbitrary matrix norm. For downward vertical evolution parameter τ, the diagonal coefficient is −2z a and

    Re(−2z a)≤−1.36,  |a|≤3.

The weighted column logarithmic norms are at most 3|U| and |a|/3−1.36<0. Thus the error growth per segment is bounded by exp(3∫|U|dτ), using an outward upper rectangle bound for that integral. For real-r horizon propagation, an upper logarithmic norm is max(3U,a/3+.22a), again bounded at the left endpoint on each positive segment. Local Taylor error is added at the segment endpoint after propagating the previous error. These are rigorous differential-inequality bounds for complex coordinates.

Finally D=W[h,F]=n p_F−p_h m+2iz n m. Global bounds in Section 4 imply |D|<3.4×10^11 on Ω. A radius-.005 Cauchy circle gives |D″|≤2.72×10^16 near the certified center and the nearby finite-difference point. The code encloses D′ by [D(zc+δ)−D(zc)]/δ, δ=10^−25, adding the complex error bound (2.72×10^16)|δ|/2. It checks that the radius-10^−25 Rouché disk lies within D0, and verifies (7) using interval upper/lower bounds. The exact scalar radius 10^−25 is represented by an enclosing Arb ball, so comparison arithmetic includes its rounding.

Reproduction:

    PYTHONPATH=/tmp/bhti-v9-python python src/p3_v9_jost_certificate.py \
      --center data/raw/p3/v9/jost_certificate_final.json \
      --out /tmp/jost_certificate_reproduced.json
    PYTHONPATH=/tmp/bhti-v9-python python tests/test_p3_v9_jost.py

The tests include a second rigorous determinant enclosure from the distinct endpoint T=80 and verify overlap with T=100. This is a useful implementation check, although the theorem is carried by the explicit bounds, not by numerical agreement.

Development failures: two early executions were rejected by the explicit Taylor-step guard because a proposed step attained ratio .2 at the near-horizon start or exceeded .2 near the bottom of the vertical contour. These executions produced no certificate. They were corrected by exact dyadic nodes with smaller steps. No failed guard was weakened or bypassed; it remains active in the final implementation.

## 8. Upper-half-plane transmission bound (additional linear lemma)

For the actual l=2,4 Regge–Wheeler/Zerilli problems define T_l(z)=1/A_in,l(z)=2iz/W_l(z). Then

    T_l holomorphic for Im z>0,   |T_l(z)|≤1,
    hence |A_in,l(z)|≥1 there.                    (U1)

The proof uses the actual causal transmission operator, avoiding a new complex-threshold assertion. For each physical angular mode send unit-normalized canonical news from I−, with no radiation from H−, and extract the transmitted canonical news at H+. Both use the **same advanced clock v**. Advanced time is nondecreasing along future causal curves, so the output at v_h can depend only on incident v_in≤v_h. The linear operator is stationary and causal. The positive Schwarzschild master energy identity bounds the horizon news flux by the incoming news flux, hence this operator is an L² contraction. Start with compact smooth zero-DC inputs and extend by density to L²; no unphysical zero-frequency packet is required.

A stationary causal L² contraction has a holomorphic upper-half-plane transfer function of H∞ norm at most1. To see the bound directly, restrict the operator to histories supported in [0,∞) and apply the Fourier–Laplace/Hardy H² isometry. Causality preserves H² and stationarity makes the operator multiplication by its holomorphic transfer T. For the Hardy evaluation kernel k_z, M_T* k_z=conjugate(T(z))k_z, so |T(z)|≤||M_T||≤1. This is the causal L² multiplier theorem, not a maximum-principle argument based only on real-axis values.

The Laplace-transformed physical linear boundary problem identifies this transfer with 1/A_in(z): the horizon-unit ingoing solution must be divided by its incoming infinity coefficient. Positive-potential uniqueness proves that denominator has no upper-half-plane zero. Indeed such a zero would give an L² mode at both real-x ends with eigenvalue z²; this is nonreal or negative, whereas the self-adjoint operator −∂x²+V is nonnegative. Thus the Hardy transfer and the Jost ratio are the same holomorphic function, giving(U1). Canonical master-news normalization has the same positive flux coefficient at both ends; fixed physical mode constants cancel in the transmission ratio.

This proof needs neither a uniform complex small-semicircle threshold estimate nor a global nonlinear scattering theorem. An alternative maximum-principle proof would require separately proving uniform upper-half-plane threshold behavior, beyond merely quoting real-frequency DSS asymptotics; that alternative is not used here. Reflection zeros play no role in(U1).

For the cleared denominator product

    P_a(s)=A_2(a)A_2(−a)A_2(s−a)A_2(a−s)A_4(s)A_4(−s),

the certified simple q gives

    |P_a′(q)|=|A_4′(q)|·|A_2(a)A_2(−a)
                         A_2(q−a)A_2(a−q)A_4(−q)|.

All factors except A_2(q−a) and A_4′(q) have modulus≥1 by real flux or(U1). With D_4=W_4, A_4′(q)=D_4′(q)/(2iq). Thus the executed bounds |D_4′(q)|>11.85, |q|<.85 and |A_2(q−a)|>.498 imply |P_a′(q)|>3.47>3. This last numerical application is conditional on the separately executed parent-exclusion certificate for each listed a; no excluded denominator factor is guessed from a spectral table.
