# Constructive infinity-continuation proof for the rational EEE overlap

Completed source-endpoint proof, 2026-12-04. The sectorial estimates are proved directly for the pinned Zerilli equation. The finite source identities, all sign sectors, raw bilinear coefficients, and physical real-axis matching have now been executed/proved in §§8–10. Sections 5–6 describe the intermediate task before those certificates were completed; they are retained as proof development, not current open hypotheses. Horizon regularity and full physical input exchange are proved in SOURCE_HORIZON_PROOF.md and SOURCE_EXCHANGE_PROOF.md.

## 1. The apparent opposing-Jost-sign obstruction can be removed

Use M=1. Let Z be a compact frequency neighborhood with |z| bounded above, |z| bounded below, and |Re z| bounded below by mu>0, with the sign of Re z fixed on each component. All parent and output frequencies a,s-a,-s, and their sign reversals can be included when a is real, nonzero, and distinct from Re q. Let b=max_Z |z|. Let U_l=V_l/f. From the exact rational Zerilli formula, with lambda=(l-1)(l+2),

    U_l(r) = [72+36 lambda r+6 lambda^2 r^2
                    +lambda^2 l(l+1)r^3]/[r^3(6+lambda r)^2].

For l=2,4, Re r>=R>=4, the inequality |6+lambda r|>=lambda |r| gives

    |U_l(r)| <= C/|r|^2, C=22.

Choose R large enough that 2b/(R-2)<mu/2. For any r0 with Re r0>=R, use the shifted vertical path

    gamma_z(t)=r0+i sign(Re z)t, t>=0.

Its points remain in Re r>=R, avoiding every rational potential/source spatial pole. Since dx/dr=1/f,

    Im[z d x(gamma_z(t))/dt]
      = sign(Re z) Re[z/f(gamma_z(t))] > mu/2.

The outgoing Jost Volterra kernel for m_z=exp(-izx)F(z) consequently has modulus at most 1/|z| times |V dx|. Along this path |V dx|=|U_l dr|, and

    integral_0^infinity |U_l(r0+i sign(Re z)t)|dt
         <= C pi/(Re r0).                                      (V1)

The rough pi bound covers both signs and arbitrary Im r0. The ordered Volterra iterates are bounded by Q^n/n!, Q=C pi/(|z| Re r0). Therefore the series converges normally, defines a holomorphic solution, and satisfies

    |m_z(r0)| <= exp Q,
    |m_z(r0)-1| <= exp Q-1.                                    (V2)

The functions are jointly holomorphic in z,r0: each iterated integral is holomorphic locally, contour shifts between neighboring vertical starting points follow from Cauchy's theorem and vanishing far horizontal connectors (the rational tail is O(|r|^-2), and the exponential kernel is bounded). Uniform domination then gives normal convergence. Equivalently, establish the integral at one starting point and use analytic ODE uniqueness to patch the local solutions.

This construction is crucially **not** asking each Jost exponential to decay on the eventual source-integral contour. For F(z) and F(-z), the defining paths go in opposite vertical directions. Both solutions nevertheless exist, with bounds (V2), at every r0 in the same right half-plane. Thus both signs have controlled algebraic factors on every closed sector |arg r|<=theta0<pi/2. The individual F exponentials may grow on that sector; the factored m functions stay bounded there.

## 2. The sheet is fixed by the physical germ

For a positive real z, the upward-path construction agrees with the outgoing physical Jost function. Start on a frequency neighborhood where Im z>0, Re z>0. Deform the vertical path to the real exterior path: no rational spatial pole lies in the swept right half-plane, log(r-2) is fixed by continuation from r>2, all exponential kernels are bounded on the swept quadrant, and the O(1/r^2) tail makes closing connectors vanish. Equality on this open overlap and analytic continuation fix the function below the real frequency axis.

For Re z<0 the downward-path construction similarly agrees with the outgoing physical Jost function in Im z>0, by deformation through the lower spatial quadrant. Hence F(z) and F(-z) constructed above are paired continuations of the physical incoming/outgoing real-frequency bases. No conjugation at complex frequencies, nor an arbitrary Stokes admixture, enters this argument.

The horizon-normalized h_l(z), constructed as in SOURCE_CONTINUATION_NOTE.md or the horizon strip argument in JOST_NOTE.md, then has the exact decomposition

    h_l(z) = A_in,l(z) F_l(-z) + A_out,l(z) F_l(z),

with coefficients obtained by finite-r Wronskians divided by 2iz. These coefficients are holomorphic wherever the horizon solution and explicit nonzero z are holomorphic. A zero of A_in is harmless in this decomposition: no division by A_in has been performed. It only becomes a pole when imposing incoming parent normalization or the output Green denominator.

## 3. Uniform asymptotic expansions, including derivatives

For fixed finite N choose the actual formal inverse-r polynomial P_N(z,r) for m_z. Its coefficients are holomorphic for z!=0 by the homogeneous recurrence. Let

    E_N = (partial_x^2+2iz partial_x-V_l)P_N.

Direct substitution and the defining recurrence imply E_N=O(r^(-N-2)), uniformly for z in Z on a slightly enlarged right-half-sector. This is an exact rational residual estimate; convergence of the infinite formal series is unnecessary. The difference m_z-P_N obeys the same Volterra equation with forcing E_N. The same ordered-integral bounds give

    |m_z-P_N| <= exp Q/|z| * integral_gamma |E_N dx|
                = O(|r|^(-N-1)).                              (V3)

On |arg r|<=theta0<pi/2, Re r>=|r|cos theta0, and elementary rescaling in the vertical integral gives the last bound uniformly. Cauchy estimates on disks of radius c|r| contained in a slightly enlarged right-half-sector prove

    partial_r m_z = partial_r P_N+O(|r|^(-N-2)).                 (V4)

Thus every exact source sign sector has a full, parameter-uniform finite-order algebraic expansion. This conclusion controls the exact remainder; it is stronger than merely writing a formal asymptotic series.

## 4. Every nonzero total-phase sector has a holomorphic endpoint integral

Expand the exact h factors by section 2, using bilinearity of the actual full EEE source. There are eight exact terms, indexed by sigma0,sigma1,sigma2. Their integrands are

    exp(i p_sigma x(r)) A_sigma(r;s),
    p_sigma=sigma0 w+sigma1 u+sigma2 v,

where A_sigma is a finite rational combination of the m functions and their derivatives and of actual rational source coefficients. It is jointly holomorphic and has at most polynomial radial growth on closed right-half-sectors, uniformly on compact frequency sets excluding explicit coefficient poles. The rates are 0, +/-2u, +/-2v, +/-2w.

For a nonzero p with Re p separated from zero on the selected frequency neighborhood, choose theta_p with |theta_p|<pi/2 and

    inf_s Im[p(s) exp(i theta_p)] = delta_p > 0.

For example choose theta_p close enough to sign(Re p)*pi/2. On the ray r=r_start+rho exp(i theta_p), the logarithmic part of x introduces only a uniformly bounded polynomial factor; exp(i p r) decays at least exp(-delta_p rho). All source rational denominators stay away from zero once Re r_start>=R. Therefore the exact sector integral is absolutely and locally uniformly convergent and holomorphic in s by dominated convergence/Morera. This uses the full exact integrand with bounds (V2)-(V4), not a truncated source.

For each fixed sign sector its rotated ray connects to the same physical germ by contour deformation wherever the real-axis integral converges, or to the same Abel germ if that prescription is independently shown to be the physical extraction. Distinct rays for p and -p are legitimate because their exact Jost factors are already fixed on a common right-half-plane domain. They are not independent lateral Jost normalizations. Integrals between a common finite radius and the chosen r_start are holomorphic finite-segment contributions.

There is a minor geometric point: the use of x(r) rather than r alone creates no obstruction. On the right half-plane x=r+2 log(r/2-1) has a fixed holomorphic branch, and its logarithm is O(log|r|), uniformly along these rays. Exponential decay in rho dominates the resulting powers and all rational source growth.

## 5. The finite algebraic task (completed in §§8–10)

For generic nonzero u,v,w=u+v with distinct nonzero real phase rates, p_sigma is identically zero only for

    (sigma0,sigma1,sigma2)=(-,+,+), (+,-,-).

Consequently no mixed-parent-direction source contributes to a zero phase. It is enough to verify the co-propagating source asymptotes

    S_EEE[F_l1(+u),F_l2(+v)] = exp(+iwx) O(r^-2),
    S_EEE[F_l1(-u),F_l2(-v)] = exp(-iwx) O(r^-2),                (Z1)

with the generated regulator coefficients, for each angular ordering entering (2,2)->4 and (2,4)->2. The output opposite Jost factor and 1/f multiply by 1+O(1/r), preserving O(r^-2). Bounds (V3)-(V4) then turn a finite coefficient identity into a uniform exact tail estimate, and the real-ray zero-phase integral is holomorphic by dominated convergence.

The actual source has finite rational degree. Thus choose N larger than its maximal polynomial amplification degree plus two, substitute the finite Jost polynomials and their differentiated forms, and check that every coefficient r^d with d>=-1 vanishes **identically as a rational function of u,v**. The certified residual estimate then proves (Z1). Testing decimal frequencies is insufficient. Keeping large floating Wigner prefactors in a symbolic cancellation can create spurious remainders; use exact Wigner coefficients or factor out their common algebraic angular constant first.

If one of these coefficients does not vanish, that is a concrete falsifier of the ordinary absolutely convergent zero-phase integral, rather than a reason to assume it away. A physical finite-part or Bondi-extraction cancellation might still repair the overlap, but it would require a separate derivation with its boundary terms recorded. The sectorial proof above does not choose that prescription automatically.

For equality with the physical real-axis response one must additionally verify sufficient decay of every nonzero-phase sector (O(1/r) with derivative control suffices for a conditional oscillatory integral; O(r^-2) gives absolute convergence), or prove that the specific Abel/finite-part germ agrees with physical Bondi extraction. This matching requirement cannot be inferred just from the existence of the holomorphic rotated integrals.

## 6. Exact scope

Sections 1–4 prove simultaneous algebraic Jost control and exact sector continuation. Sections 8–10 complete the finite actual-source identities and physical-germ matching, including the persistent zero phase. Section 9 proves the actual free-regulator extraction invariance; SOURCE_EXCHANGE_PROOF.md proves the larger parent-swap change is also physically admissible. Parent/output Jost denominator exclusions and nonzero resonant overlap remain separate from the source-endpoint theorem.

## 7. Executed full denominator certificate

Run `python src/p3_v9_source_structure.py` from the repository root. This parses the complete generated coefficient and source expression DAG with a small explicit Pratt parser (avoiding Python's limit on deeply nested generated parentheses); every division denominator is evaluated/factored with exact SymPy arithmetic. It does not use rounded Wigner values: no Wigner value enters a denominator. The successful raw output on 2026-12-04 was:

```json
{"angles": [2, 2, 4], "assignments": 60624, "division_nodes": 4029, "frequency_factors_first_line": {"u": 2212, "u + v": 2212, "v": 2212}, "zero_denominator_lines": []}
{"angles": [2, 4, 2], "assignments": 60624, "division_nodes": 4029, "frequency_factors_first_line": {"u": 2212, "u + v": 2212, "v": 2212}, "zero_denominator_lines": []}
{"angles": [4, 2, 2], "assignments": 60624, "division_nodes": 4029, "frequency_factors_first_line": {"u": 2212, "u + v": 2212, "v": 2212}, "zero_denominator_lines": []}
```

The process exited 0. This closes the finite rational-frequency-denominator question for the actual evaluated source: the only candidates are its three soft hyperplanes. The script is a denominator certificate, not an asymptotic cancellation certificate. Its source line indices refer to the pinned generated source inspected in this investigation.

## 8. Executed exact source-tail identities close the infinity endpoint

The previously missing finite source identities have now been executed. Run

    PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py

The optional `/tmp` package path supplies the accelerated exact arithmetic used in this session; the source compiler is `src/p3_v9_source.py`. The script evaluates the **entire** pinned generated source over the exact localization of QQ(i,sqrt(2),sqrt(3),sqrt(5))[u,v] obtained by adjoining inverses of u, v, and u+v. The full denominator audit justifies precisely these inverse factors. Its angular normalization is KK=1 and JS000=1, with every other JS divided by its exact JS000 value. Thus it computes the physical source divided by its nonzero common angular factor KK*JS000. No angular channel or source term is dropped.

The Laurent variable is t=1/r. Each formal series carries an explicit O(t^P) precision. Addition uses the minimum precision; multiplication uses min(P_A+valuation(B),P_B+valuation(A)); division uses min(P_A-valuation(B),P_B+valuation(A)-2 valuation(B)), with a declared finite cap for expanded rational denominators. The finite Jost polynomial is entered with its actual O(t^7) remainder and differentiated with its O(t^8) remainder. This precision bookkeeping prevents an apparent cancellation caused by truncating an unavailable coefficient. Zero coefficients are tested by exact polynomial equality, never by a tolerance.

`SOURCE_TAIL_IDENTITIES.jsonl` contains successful records for twelve distinct cases (some repeated verifications are retained). `SOURCE_TAIL_IDENTITIES.log` and `SOURCE_TAIL_424_IDENTITIES.log` contain the execution logs. The cases are

    (l1,l2,L)=(2,2,4),(2,4,2),(4,2,2),
    (sigma1,sigma2)=(+,+),(-,-),(+,-),(-,+).

In **every** case the exact coefficient dictionary for powers t^k with k<2 is empty. The propagated precision is P=4. Each record also contains the exact rational coefficients of t^2 and t^3 and the pinned generated-source SHA256

    f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327.

Combining this finite identity with the exact residual bounds (V3)-(V4) proves, uniformly on compact frequency neighborhoods avoiding the three soft hyperplanes,

    S_EEE[F_l1(sigma1 u),F_l2(sigma2 v)]
      = exp(i(sigma1 u+sigma2 v)x)
           [c2(u,v)/r^2+c3(u,v)/r^3+O(r^-4)].                  (T1)

This proves section 5's zero-phase condition and also proves absolute convergence of **every** parent/output sign sector on the physical real-frequency ray. Therefore the rotated contour integrals agree with ordinary physical real-axis integrals; no Abel or Hadamard prescription is needed at infinity. The large-arc contribution vanishes: for real nonzero frequencies rotate each sector toward the sign of its real p. The exponential has modulus at most one throughout the swept quadrant, its factored amplitude is uniformly O(r^-2), and arc length is O(r), so the large arc vanishes directly. The resulting rotated integral is holomorphic through that real-frequency interval and fixes the physical analytic germ. The Jost branches were already fixed independently in section 2.

### An explicit common neighborhood for a=1/4

Let Omega be .79<Re s<.83, -.11<Im s<-.08 as in JOST_NOTE.md, and extend it by a narrow connected corridor to the physical real interval near .81 while retaining the same real-frequency inequalities. The relevant signed frequencies are +/-a, +/-(s-a), +/-s. They satisfy |z|>=.25, |z|<=.85 on Omega. Taking Re r>=16 makes the vertical Volterra condition quantitative:

    2 max|z|/(16-2) <=1.7/14 < .125 = min|Re z|/2.

Choose the total-phase ray angle +pi/4 for positive Re p and -pi/4 for negative Re p. For p in +/-2a,+/-2(s-a),+/-2s one has

    Im[p exp(i theta_p)] >= .5/sqrt(2) > .35

throughout Omega. The same bounds apply in a sufficiently narrow connecting corridor, with possibly a smaller positive .35 replaced by a declared margin. The identically zero sectors use the real exterior ray and (T1). Thus there is one explicit local frequency neighborhood with exact matched Jost branches, uniformly convergent rotated nonzero sectors, and uniformly integrable zero sectors. Parent and output normalization poles are subsequently treated as explicit Jost factors; they are not hidden source-integral poles.

This establishes **infinity-source holomorphy** for the actual complete source in all three audited angular orderings. The reversed (4,2)->2 ordering has also been independently executed with `--angles=424` for all four signs; no appeal to decimal exchange agreement is used.

## 9. Actual six-parameter regularization changes and Bondi extraction

The actual evaluated source contains a regulator Q of the form

    Q=C1 phi1 phi2 + f C2 phi2 psi1 + f C3 phi1 psi2
                      + f^2 C4 psi1 psi2,
    Cj=sum_{k=-2}^3 c[j,k] r^k.

Inspection of the generated prefix (the construction of `_t39`, its derivative `_t142`, and the eliminated second derivative) shows that its contribution to S is exactly

    L_w Q = (partial_x^2+w^2-V_L)Q.

The rest of the source is independent of the free regulator constants. The `clog` derivative terms are independent of those constants too. An executable dependency audit is

    PYTHONPATH=src python src/p3_v9_source_structure.py --gauge-dependencies

with raw output in `SOURCE_GAUGE_DEPENDENCIES.log`. It proves that varying the six actual free constants changes only c1[-2,-1], c2[-2,-1], c3[-2,-1], c4[-2,-1]. The dependent c3[-1] varies with c2[-1] and c4[-1] with c1[-1]; no k>=0 coefficient, or logarithmic coefficient, varies.

Consequently every such actual regulator difference has the explicit properties

    delta Cj = O(r^-1) at infinity,
    delta Cj analytic at r=2.

At infinity each exact sign component of delta Q is O(r^-1) times its parent phase, with differentiated bounds supplied by sections 1-3. At the horizon let h_i=exp(-i omega_i x)n_i(r), where n_i is analytic. Then

    f partial_r h_i=exp(-i omega_i x)(f n_i'-i omega_i n_i),

so exp(iwx)delta Q is analytic at r=2. Writing delta Q=exp(-iwx)q(r) gives the exact Green boundary quantity

    W[h_L(w),delta Q]
      = exp(-2iwx) f (n_L q'-n_L' q)
      = O((r-2)^(1-4iw)).                                    (R1)

It tends to zero uniformly on compact subsets of Im w>-1/4. At infinity the same Wronskian tends to zero on every damped nonzero-total-phase contour and on the zero-phase contour, by its O(r^-1) algebraic bound. Apply Green's identity separately to these exact sectors and match to the physical real germ. It follows that

    delta I = integral h_L L_w(delta Q) dx = 0                (R2)

on the common continuation sheet. In particular no residue can be introduced or removed by the six actual regulator choices.

These changes also have no leading outgoing master radiation: delta Q=O(r^-1) after phase stripping, while the radiative master amplitude is its order-r^0 coefficient. The fixed even-sector master-to-strain map and time differentiation to Bondi news therefore give zero change of the physical news coefficient. This is a falloff calculation for the actual transformations, not an assumption that an arbitrary finite-part prescription preserves news.

A broader sufficient admissible class can be stated explicitly: local bilinear master transformations delta Q with parameter-holomorphic coefficients, analytic EF-stripped horizon behavior, O(r^-epsilon) infinity behavior with differentiated sectorial bounds for some epsilon>0, and no independent quadratic incoming homogeneous field; the source is transformed by the induced L_w delta Q. The same proof gives (R1)-(R2) and vanishing leading Bondi radiation. It is **not** claimed that every conceivable metric/gauge/regularization prescription lies in this class. Transformations with a nonzero radiative master coefficient require their explicit compensating Bondi-extraction term and are not covered by simply changing the overlap source. Arbitrary finite parts are not declared admissible. The Bondi frame and physical incoming data remain fixed.

## 10. Stronger rational-coefficient lemma (root simplification, verified algebraically)

Write the actual source as (phi1,psi1) M(r;u,v) (phi2,psi2)^T, with M a 2 by 2 rational matrix. For each parent z form the exact phase-stripped Jost value/derivative matrix

    H_z = [[m_z,m_-z],
           [iz m_z/f+partial_r m_z,-iz m_-z/f+partial_r m_-z]].

Its determinant is exactly -2iz/f, by the common-sheet Jost Wronskian; its leading matrix is [[1,1],[iz,-iz]]. Hence H_z and H_z^-1 are uniformly bounded on closed right-half-sectors at large r and locally uniformly away from z=0. The four phase-stripped source sign evaluations form precisely

    S_sign = H_u^T M H_v.

The twelve exact identities above give S_sign=O(r^-2). Therefore

    M = (H_u^T)^-1 S_sign H_v^-1 = O(r^-2).                    (M1)

This proves that **each rational raw bilinear coefficient itself decays as r^-2**, not merely the source on a specially selected pair of linear solutions. Once (M1) is known, bounded factored Jost values/derivatives from the elementary Volterra estimate suffice for all infinity integrability/continuation statements. Higher-order residual estimates are needed only to justify the finite coefficient certificate if one uses sign evaluations; an independent raw-basis certificate avoids that step entirely.

The executable independent check is `python src/p3_v9_tail_identity.py --raw-basis` (and `--angles=424` for the reverse ordering). It substitutes the four constant basis input pairs into the complete source and tests every forbidden Laurent power directly, with propagated formal precision. Its separate logs/artifacts are `SOURCE_RAW_BASIS_IDENTITIES.log` and `SOURCE_RAW_BASIS_IDENTITIES.jsonl`. This check is independent of the Jost recurrence, and must be counted as completed only for cases actually present with a successful exact-identity record.

## 11. Uniform holomorphic numerator domain for five driving frequencies

The source proof extends uniformly beyond the a=.25 example. Set

    G={.78<Re s<.84, -.115<Im s<.02},
    a in [.21,.29] real.

This includes a=.21,.23,.25,.27,.29. The relevant signed parent/output frequencies +/-a, +/-(s-a), +/-s obey

    |Re z|>=.21, |z|<.85, |Im z|<.115.

Take Re r>=32 for the shifted vertical constructions. Then

    2 max|z|/(32-2) <1.7/30 <.057 <.21/2.

Thus the Volterra kernels are uniformly damped on their defining shifted paths, with elementary bound Q<=22pi/(.21 Re r). Choose +pi/4 for positive total-phase real part and -pi/4 for negative. For all nonzero phase families +/-2a,+/-2(s-a),+/-2s one has

    Im[p exp(i theta_p)] >= .42/sqrt(2) > .29.                 (G1)

For example the possibly smaller signed-complex contribution of 2(s-a) is bounded below by (.98-.23)/sqrt(2)>.53; the constant 2a is the limiting case. The identically zero phases use the directly proved r^-2 source bound. The horizon signed outputs s,-a,a-s satisfy Im w>-.115>-.25, giving a strict uniform integrability margin in H7. Explicit source denominators are nonsoft throughout G. Ordinary ODE transport across compact real radial segments is holomorphic as before.

Therefore every **unnormalized complete physical source overlap** is holomorphic on G, jointly locally in a, for all three angular orderings. All Jost connection coefficients A_in,A_out are also holomorphic on this same domain; their zeros are allowed. The physical-news conversion has no nonsoft singularity there.

Consequently the explicit common denominator product

    P_a(s)=A2(a)A2(-a)A2(s-a)A2(a-s)A4(s)A4(-s)

clears all Jost denominator factors of the complete cyclic K listed in IDENTIFIABILITY.tex. Thus

    H_a(s)=P_a(s)K(a,s-a,-s)

extends holomorphically throughout G, without cataloging every other Jost zero in G. This is an actual-source conclusion from the completed horizon/infinity and normalization proofs. Recovering a residue by division at q still requires the separately certified local multiplicity/nonvanishing information for P_a at that q; holomorphy of H does not prove those local spectral facts or a nonzero numerator.
