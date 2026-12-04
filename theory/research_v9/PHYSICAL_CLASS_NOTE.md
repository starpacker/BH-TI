# A covariant continuum source family with fixed Schwarzschild linear scattering

**Final disposition:** a genuinely nonsingleton, infinite-dimensional covariant source family is constructed. Its retarded increment has proved H¹∩L³ regularity, tempering, zero displacement memory, threshold suppression and bounded hard-frequency order. Sections8–14 and GRAPH_MEMBERSHIP_PROOF supply the final class/representation theorem under the original Phase1 assumptions. The separate complete-GR source dependency is now proved in SOURCE_CONTINUATION_NOTE and its horizon/infinity/exchange companions. Earlier hypothetical concerns and intermediate conditional wording are preserved as development history, superseded by these final proofs. No full nonlinear well-posedness theorem or physical blindness claim is made.

## 1. What a covariant cubic term actually proves

Let I[g] be a real local scalar with I[g0]=0 on the fixed Schwarzschild background of mass M0. Let χ be a real smooth function supported in a compact interval of positive curvature values corresponding to an exterior annulus 2M0<r−<r<r+<∞. Consider the diffeomorphism-invariant action

    Aλ[g]=AEH[g]+λ∫√−g χ(Q[g]) I[g]^3 d⁴x.          (1)

The fractional powers used below need only be defined near that positive curvature interval; χI³ extends by zero smoothly away from it. There is no external radial coordinate in the action.

Put g=g0+εh+ε²k+…. The added density begins at ε³:

    χ(Q0)(DI[h])³.

It contributes neither a background equation nor a linearized equation. In particular the complete Schwarzschild linear boundary problem, including its physical R, is identical for every λ. At quadratic order in wave amplitude, k solves the same linearized Einstein operator as in GR, with an additional local bilinear source of schematic form

    E k = SGR[h,h] −3λ DI†[χ(Q0)(DI[h])²].          (2)

Here DI† is the formal metric adjoint with the background volume form, including all radial/time/angular derivatives and tensor indices. Equation (2), rather than an imposed scalar forcing, is the definition coming from an actual covariant action. Its source is finite order and compact in radius. Noether's identity gives its background divergence constraint: the added Euler tensor starts at second order, so its first nonzero divergence is ∇0·Eadded,2=0. Equivalently DI annihilates every linear pure gauge variation because I0=0. The action is real, parity even for the choices below, stationary and rotationally invariant; polarization supplies input exchange symmetry.

At this perturbative order the unknown k still obeys a second-order hyperbolic gauge-fixed Einstein equation. All extra derivatives act on already known h. Selecting its retarded solution gives no extra quadratic incoming radiation or additional initial data, and preserves spacetime causal support. This proves causal solvability **through quadratic perturbative order**. It is not a theorem of well-posedness for the full untruncated higher-derivative theory. A claim requiring that stronger nonlinear theory would need a separate argument.

## 2. The suggested Kretschmann-gradient invariant

For K=C_abcd C^abcd, K0=48M0²/r⁶ and (∇K0)²=36K0²(r^−2−2M0r^−3). Therefore the proposed

    S=(∇K)²−36K²[(K/(48M0²))^(1/3)
                         −2M0(K/(48M0²))^(1/2)]    (3)

does satisfy S0=0 exactly. Its first variation is gauge invariant, local, and even under parity. These facts alone do not prove that DS is nonzero on radiative solutions.

A useful nonvanishing check is available from a static quadrupolar tidal solution. In its large-r weak-field expansion let the external electric tidal tensor be the nonzero STF tensor Tij, so δΦ=(1/2)Tij xixj and nTn=τY20. The leading electric Weyl tensors are E0,ij=M0(δij−3ninj)/r³ and δEij=Tij. Hence

    δK=16 E0,ij Tij=−48M0 τ r^−3 Y20
                     +O(M0² τ r^−4).

Using K0′=−6K0/r and the variation of (3), the leading gradient term is 36K0 δK/r² whereas the derivative of the subtracted function is 84K0 δK/r². The metric-inverse variation and Schwarzschild corrections are lower by M0/r. Consequently

    δS=110592 M0³ τ r^−11 Y20
                       +O(M0⁴ τ r^−12),           (4)

which cannot vanish identically. This calculation uses a static tidal mode locally, not a finite-energy scattering experiment. The exact horizon-regular static tidal metric exists and has this controlled expansion; see Binnington and Poisson, *Relativistic theory of tidal Love numbers*, Physical Review D80,084018 (2009), https://doi.org/10.1103/PhysRevD.80.084018 . To transfer (4) to the specific physical scattering-normalized polar parents one must control the zero-frequency master/metric normalization. It is not enough to declare that a static imposed tidal field is itself an allowed incoming radiation history. The alternative below avoids making that transfer an indispensable lemma.

## 3. A better invariant with an exact physical-master formula

Define

    Q=C_abcd C^abcd/48,
    X=(∇e C_abcd)(∇^e C^abcd)/720,
    T=X−M0^(−2/3)Q^(4/3)+2Q^(3/2).                (5)

On Schwarzschild, Q0=M0²/r⁶ and X0=M0²(r−2M0)/r⁹, so T0=0. Differentiating the explicit scalar function gives

    DT[h]=δX−(4r−9M0)δQ/(3r³).                    (6)

A physical linearized-vacuum curvature identity gives, for each even l≥2 mode with Zerilli master φ_lm,

    DT[h_lm]=d_l(r)(∂x+Z_l)φ_lm Y_lm,
    d_l(r)=M0/(6r⁷)·(l+2)!/(l−2)!,
    Z_l(r)=[μr(r−3M0)−6M0²]/[r²(μr+6M0)],
    μ=(l−1)(l+2).                                 (7)

This follows by substituting the curvature combination and master identity in Dotti, *Nonmodal Linear Stability of the Schwarzschild Black Hole*, Physical Review Letters112,191101 (2014), equations (28),(33), https://doi.org/10.1103/PhysRevLett.112.191101 ; author version https://arxiv.org/abs/1307.3340 . The normalization of φ in (7) must be converted by the known nonzero mode constant if using another Moncrief normalization. The following nonvanishing and high-frequency conclusions are independent of that constant.

Equation (7) proves nonzero response to physical polar radiation without a genericity slogan. A horizon-normalized separated Zerilli solution at real nonzero ω has φ~exp(−iωx) at the horizon; Z_l has a real finite horizon limit. Thus (∂x+Z_l)φ cannot vanish identically: its leading coefficient there is −iω+Z_l(2M0)≠0. On any finite annulus it is analytic in r, so its zeros are isolated unless it vanishes identically. Dividing by the nonzero real-frequency incoming normalization does not change this statement. An open real-frequency neighborhood of such a mode yields finite-energy smooth packets with nonzero DT; a monochromatic mode is only used to identify a nonzero multiplier.

The exact identity (7) is also a warning against derivative counting alone. Although T contains third derivatives of the metric before imposing the linear equations, on physical polar solutions it reduces to one derivative of a master field. One cannot infer a physical high-frequency growth violation just by counting the off-shell derivatives in (5).

## 4. Nonzero cubic scattering, not merely nonzero local invariant

Take I=T in (1). The on-shell trilinear vertex is

    V(h1,h2,h3)=6λ∫√−g0 χ(Q0)
                     DT[h1] DT[h2] DT[h3] d⁴x.    (8)

This is the polarized third variation of the action. Integration by parts against a homogeneous output test solution converts its Euler source into precisely this vertex; all added boundary terms vanish because χ is compact in radius and the packet/time testing is controlled. The usual nonzero Wronskian and Bondi extraction factors then relate the vertex to the outgoing quadratic amplitude at a real output frequency s≠0. This is reciprocity for the fixed linear Einstein operator, not an assertion that arbitrary source forcing preserves its constraints.

For a separated frequency calculation use temporal frequencies a,b,−s with s=a+b. The two parent radial fields obey their physical horizon-ingoing conditions. The output adjoint test field can use radial h4(s) at temporal frequency −s: the radial equation depends on s². This test is not being identified with the physical retarded field h4(−s). On a finite annulus both are legitimate homogeneous test solutions, and the adjoint choice is fixed by the outgoing Green formula.

For l1=l2=2, L=4, m1=m2=M=0, the scalar angular overlap ∫Y20²Y40 is nonzero. By (7), each of the three scalar radial profiles is nonzero except at isolated radii, for generic real frequencies. Select r0 outside their union of zeros. Their product, including the positive background measure, is a nonzero complex continuous function near r0. Choose an actual real nonnegative smooth bump χ(Q0(r)) with sufficiently small support there. By rotating this nonzero product by its phase at r0, its real part is strictly positive throughout that support; consequently the integral (8) is nonzero. This is an existence construction for a legitimate scalar coupling profile, rather than postulating an arbitrary response numerator.

This proves Bλ≠B0 at quadratic order for some physical smooth packet inputs, after applying the fixed nonzero normalization/extraction factors. The different λ are different covariant perturbative theories with the same Schwarzschild/linear response; they are not two vacuum GR solutions for identical incident data. No blindness or equality of their cubic absorption responses is asserted.

## 5. What compact support proves about analytic structure

The added radial source is supported in a fixed finite annulus. On that annulus, linear master/metric reconstruction solutions and any finite number of their derivatives are holomorphic functions of frequency on the declared Jost sheets away from their actual parent normalization poles and reconstruction/threshold singularities. A compact real-r integral against a fixed smooth χ therefore preserves this local holomorphy; it requires no complex continuation of χ and no oscillatory infinity-tail regulator. The output has the same fixed Green denominator. The added term creates no new source-infinity singularities by radial integration, although it can change or cancel residues.

At a finite causal boundary the retarded composition in (2) has nonnegative Volterra lags, with the usual finite-order frequency growth. Compact radial support makes the propagation-time conversion of the *added* vertex uniformly bounded. Its lag bound at null infinity can contain a finite negative shift due to the difference between incoming advanced and outgoing retarded labels; it cannot be replaced by an unqualified nonnegative u−v assertion. Exterior linear potential backscatter still has its actual Schwarzschild tails and phases. A complete estimate must include those known linear propagation maps. Smooth, compact frequency inputs bounded away from parent zero frequencies produce Schwartz time dependence on the annulus; finite-order local products remain Schwartz there. Positive-energy retarded linear propagation then produces a tempered outgoing response. Extending this to the full proposed input topology requires the corresponding weighted estimates for the chosen gauge and Bondi extraction, not merely a scalar master estimate.

Because the theory equals EH in an open neighborhood of both null boundaries, the local Bondi constraint equations and the form of their soft conservation identities are unchanged. The quadratic radiative energy flux is fixed by the unchanged linear field. This supports the unchanged leading null-memory balance **provided** the initial/final charges and no-independent-incoming conditions are controlled. It does not prove equality of all zero-frequency expansion coefficients, subleading soft terms, or memory sector data. The compact interior vertex can change threshold amplitudes while keeping branch locations. Those distinctions are part of strict membership, not reasons to delete a soft condition.

## 6. Joint high frequency: compact support helps only on the stated cones

Fix finitely many angular modes and let ω1=tα, ω2=tβ, s=t(α+β), where α,β,α+β stay uniformly away from zero. Standard real-frequency Jost Volterra estimates and smooth-potential WKB give, uniformly on the annulus, a unit-incident master field equal to an ingoing geometric-optics wave times its inverse-frequency expansion; reflected admixtures are beyond all algebraic orders for the smooth Schwarzschild potential. In the physical outgoing trilinear overlap, the dominant radial phase is

    exp[−i(ω1+ω2+s)x]=exp(−2isx).

All coefficients, χ and its derivatives are compact smooth radial functions. Repeated integration by parts therefore makes the added outgoing amplitude smaller than every inverse power of t, even after the finite polynomial derivatives and news/master normalization factors are included. Contributions involving reflected branches are also beyond all algebraic orders. Thus this mechanism can preserve all algebraic outgoing GR high-frequency coefficients **on these nonsoft joint cones**. A full proof must specify uniform WKB derivative bounds; compact support by itself does not prove them.

This argument does not apply near α+β=0. There is a concrete countercheck. Let

    ω1=Ω+a, ω2=−Ω+b, s=a+b fixed and nonzero,
    Ω→+∞.

For unit incident news, write φ_l(ω,r)=c_l exp(−iωx)/ω·[1+O(1/ω)], with known nonzero normalization constant c_l (irrelevant phases can be absorbed into it). Equation (7) gives

    DT_l(ω,r)=−i c_l d_l(r) exp(−iωx)[1+O(1/ω)].

The two fast-parent phases multiply to exp(−isx), with no large oscillation. Consequently the added outgoing response has a leading mixed-limit coefficient proportional to

    ∫ dr r² χ(Q0(r)) d_2(r)² exp(−isx)
           · d_4(r)(∂x+Z_4)h_4(s,r).              (9)

All normalization factors outside this integral depend on the fixed nonzero s, not Ω. For a bump chosen where its integrand is nonzero, (9) is nonzero by the same local phase argument as in Section 4. The correction is therefore generally of order Ω^0 in this unit-news mixed limit, rather than flat at infinity. The leading statement only needs the elementary O(1/ω) Jost estimates, not the all-orders WKB claim above.

**Decisive membership condition:** if the declared strict prior fixes the GR value of this mixed-limit coefficient, the proposed nonzero χT³ deformation fails that prior. Taking λ small does not restore exact equality. Broadening a growth exponent or excluding the mixed limit after seeing this result would change the inverse problem. Conversely, “same polynomial bound” and “same exact coefficient” are mathematically different restrictions; the source family cannot be rejected or admitted without stating which is fixed. The existing strict goal requires the actual high-frequency constraints to be derived and retained, so this note does not promote the family to admissible while that issue remains unresolved.

The original χS³ candidate also needs this exact on-shell analysis; its higher off-shell derivative order does not by itself prove failure, and compact support does not prove success.

## 7. Initial disposition (superseded by the continued proofs in Sections 8–9)

The covariant-action method resolves a real conceptual gap: it can create distinct local, constraint-compatible, retarded quadratic responses with unchanged Schwarzschild background and linear R, and the nonzero physical scattering vertex can be proved. It supplies a serious family to test, not an arbitrary phenomenological numerator or source scaling.

It does **not** yet close strict P3.1. Required additional results are: the exact fixed high-frequency priors including opposite-parent/fixed-output limits; the complete soft/memory charge bookkeeping and any required threshold coefficients; the physical null-infinity tempered/gauge/extraction estimates for both the GR base response and the deformation; and a clear decision whether perturbative quadratic causal solvability or full nonlinear-theory well-posedness is required. No all-frequency or all-soft condition has been weakened here. No Route O null direction is claimed, and no physical Route R theorem follows merely from having a nonsingleton candidate family.

## 8. Continued investigation: a precise increment theorem

This section supersedes the hypothetical coefficient objection in Section 6. Inspection of the PI goal and `phase3_revise.md` finds no requirement that every numerical coefficient of the GR mixed high-frequency expansion be held fixed. Such a requirement must not be introduced as a new obstruction. The existing requirements are causal/constraint-compatible realization, the physical Schwarzschild linear factors, the actual regularity/growth and asymptotic structure, and the soft/memory identities. A different finite higher coefficient is an unknown response parameter unless it is fixed by one of those identities. It is equally impermissible to enlarge a growth exponent merely to accommodate a deformation.

Here is a rigorous statement for the **added response**, separated from the still-needed proof for the complete GR base response.

**Increment theorem.** Fix M>0, a real smooth annular χ, and finite angular input sums with real Schwartz news histories J and zero DC. The cubic action (1) with I=T defines a unique quadratic retarded *radiative increment* Dχ(J1,J2), with no independent quadratic incoming data. It is a continuous bilinear map into H¹_u∩L³_u for every output angular mode, in fact into H^m_u for every finite m; it is tempered, integrable in u, and has zero integrated news in every radiative mode. For output L≥2,

    Dχ_hat,L(s)=O(|s|^(L+1))  as s→0.             (10)

The statement allows the actual Schwarzschild threshold symbol/log remainders and does not assert a fully analytic Taylor expansion through threshold. At an individual soft parent frequency ω_j→0, its annular physical factor DT is O(|ω_j|^lj), so no new parent soft pole occurs. The source is covariant and conserved as in Section 1. Its finite-boundary kernel has retarded support; at null infinity its incoming/outgoing labels obey a fixed finite advance bound determined by the source annulus, as detailed below. Its Fourier–Laplace transform is holomorphic in the causal tube with polynomial/inverse-height growth times that fixed advance exponential. The action changes neither linear R nor its parent/output singularity locations. Source integration over the compact annulus is holomorphic on any previously justified common local Jost sheet.

This is a theorem about the quadratic perturbative response generated by a covariant theory, not a claim of full nonlinear higher-derivative well-posedness.

### 8.1 The needed linear estimates are Schwarzschild-specific and can be imported precisely

Let h_l(ω,x) be the horizon-ingoing unit solution, W_l=W[h_l,F_l], and A_l=W_l/(2iω). On a compact exterior interval I, real-frequency estimates are

    h_l and each fixed x derivative are smooth in ω near 0;
    1/W_l(ω)=O_sym(|ω|^l),
    1/A_l(ω)=O_sym(|ω|^(l+1));                    (11)

at |ω|≥1 the factored Jost functions are symbols with leading value 1, and W_l=2iω[1+O_sym(1/ω)]. The low-energy bounds are symbol estimates rather than an unjustified assertion of holomorphy at zero. Zero-energy nonresonance supplies the nonzero leading Wronskian constant.

A primary rigorous source for these estimates in the gravitational Regge–Wheeler case is Donninger, Schlag and Soffer, *A proof of Price's law on Schwarzschild black hole manifolds for all angular momenta*, Advances in Mathematics226,484–540 (2011), https://doi.org/10.1016/j.aim.2010.06.026 , https://arxiv.org/abs/0908.4292 ; use their Sections 4–6 and 9, not an inference from a numerical transmission plot. Their compact-x low-energy construction, nonresonance, and symbol bounds give (11).

To transfer these estimates to the actual Zerilli operator, write the exact Chandrasekhar intertwiner A+=∂x+WCh,l, where WCh,l tends to E_l>0 at both ends and E_l=(l+2)!/[12M(l−2)!]. Normalize

    h_Z=A+ h_RW/(E_l−iω),
    F_Z=A+ F_RW/(E_l+iω).

The factorization H_RW=A−A+−E_l² gives

    W[A+u,A+v]=(ω²+E_l²)W[u,v].

Thus W_Z=W_RW with these unit asymptotic normalizations. The rational normalization denominators are nonzero near real ω=0; compact-x symbol bounds and their derivatives pass through the differential intertwiner. This proves (11) for Zerilli without pretending that a scalar-wave result is already a gravitational result. Positive V_Z also excludes a zero-energy solution bounded at both ends: multiply its zero-energy equation by its conjugate, integrate, and use the constant/decaying end behaviors to obtain ∫(|y′|²+V|y|²)=0. The coefficient tail is l(l+1)/x²+O(log x/x³), exactly of the required inverse-square Schwarzschild type.

If φ is normalized to unit incident news, its annular transfer is a nonzero mode constant times h_l/(ω A_l). Equations (7),(11) imply

    DT_l(ω,r)=O_sym(|ω|^l)  near ω=0,
    DT_l(ω,r)=e^(−iωx) O_sym(1)  for |ω|≥1,       (12)

with the corresponding polynomial bounds for finitely many radial derivatives. The first estimate in (12) applies to the transfer multiplier before multiplying by J_hat. This corrects any off-by-one estimate made by forgetting that the master/news conversion has a factor 1/ω.

### 8.2 Sobolev construction on the annulus

For any fixed k,m and annulus I, (11),(12), Plancherel and their first frequency derivatives give finite constants C and a Schwartz seminorm q such that the annular scalar fields A_j=DT[h[J_j]] obey

    ||A_j||_(H^m_t H^k_r(I))
       +||t A_j||_(H^m_t H^k_r(I)) ≤ C q(J_j).   (13)

For example one can take q as a finite sum of ||〈ω〉^(m+k+6) J_hat,lm||_(H¹_ω). The bounded low-frequency factors in (12), l≥2, make this valid on the full zero-DC Schwartz domain, not only on frequency packets separated from zero. The actual threshold logarithms occur with sufficient powers that the one frequency derivative required here remains square integrable. No claim that the annular field is Schwartz in time is needed.

The cubic vertex restricted to homogeneous physical polar fields is the local radial first-order form (7). For the outgoing radiation it is therefore equivalent to a reduced physical-master source

    S_L = Σ c_(l1l2L) D_L^†[w_(l1l2L)(r)
                                      A_1 A_2],   (14)

where D_L=∂x+Z_L and the smooth weight w includes χ, d_l and the background measure. It is compactly supported in I. The constants are the finite angular Gaunt couplings. This equivalence is a statement about radiative amplitudes: pairing the full covariant Euler source with every homogeneous outgoing Green test mode gives (8), as does (14). Equality of these pairings at every real frequency determines the outgoing radiation. Terms proportional to a parent linear equation or compact field redefinitions do not contribute to those pairings. One must not identify (14) with every tensor component of the full covariant Euler source off shell.

Time differentiation and one-dimensional Sobolev multiplication on I, followed by Cauchy–Schwarz in t, now give, for every finite m,

    Σ_(j≤m) [||∂t^j S_L||_(L¹_t L²_x)
             +||t∂t^j S_L||_(L¹_t L²_x)]
       ≤ C_m q_m(J1)q_m(J2).                     (15)

For example ∫||A1 A2||_(H¹_x)dt is bounded by the product of their L²_t H²_x norms. To gain a factor t put it on one factor and use (13). Formula (15) is an actual global estimate for the increment; local Sobolev continuity by itself was not used as a substitute.

Solve (∂t²+H_L)ψ_L=S_L with retarded zero-past data. Positive-energy Duhamel yields

    sup_t ||(∂tψ_L,∂xψ_L,√V_L ψ_L)(t)||₂
                        ≤ C ||S_L||_(L¹_tL²_x).

The same estimate holds after finite time differentiations. The real-line positive-potential scattering spectral representation, or its energy flux limit, gives a future-null radiation field with ||∂uψ_rad||_(H^m_u) bounded by the right side of (15). This is the physical news up to the fixed mode constant. H¹(ℝ) embeds in L∞, and interpolation with L² gives L³ and decay to zero at both time ends. Thus the increment preserves the outgoing regularity in `SCATTERING_PROTOCOL.md` without increasing its required class.

The same solution is the radiative part of the covariant, constraint-compatible retarded metric solution: conserved tensor forcing permits a retarded Lorenz-gauge solution, with the gauge constraint propagated homogeneously, and equality of the Green pairings above fixes its gauge-invariant radiation. The nonradiative l=0,1 sectors are solved by the constraints and are not discarded as extra freely chosen incoming data.

### 8.3 Actual null memory and low-frequency behavior

For compact source (14), the outgoing radiation formula has transfer multiplier, up to a fixed nonzero convention constant,

    N_hat,L(s)=s/W_L(s) ·∫_I h_L(s,x) S_hat_L(s,x)dx. (16)

The integral is continuous at zero by (15), and h_L is bounded on I there. Hence (11) gives (10). This is the origin of the power L+1, not an imposed soft cutoff. Differentiating (16) once in s is square integrable: use (15) for S_hat′, compactness of I for the Jost spatial phases, the symbol bounds (11) near zero and their high-frequency counterparts. Consequently uN_L∈L² as well as N_L∈L², so N_L∈L¹. Its physical displacement memory exists and is

    ∫N_L(u)du=N_hat,L(0)=0.                      (17)

Thus every radiative added mode has zero memory. In particular it cannot alter the leading GR displacement-memory balance. The output threshold branch is still the Schwarzschild branch; the added amplitude can modify higher threshold coefficients starting at the allowed power (10). This does not fix unknown higher coefficients by fiat or claim that all GR soft coefficients are identical across theories.

Near the null boundaries the field equations are exactly EH because χ vanishes in open radial neighborhoods. Bondi flux/constraint equations therefore retain their actual form. The linear news and the quadratic energy/angular-momentum flux built from it are unchanged. The added source is compact, conserved, and decays in time by (13)–(15), so it contributes no independent asymptotic matter flux or incoming charge data. The nonradiative final charge balance at quadratic order is consequently the same as for the GR base solution. This is consistent with the direct radiative memory proof (17); memory is not inferred from mere absence of local final curvature.

### 8.4 Causal support and tube bounds in the boundary labels

A source event at (t,x) can depend on incident data only at v≤t+x. Its radiation at future infinity has u≥t−x. Since x≤x+ on the source annulus, the added two-input kernel is supported in

    v1,v2≤u+2x+.

This is a finite advance bound in the distinct advanced/retarded Bondi labels, not an acausal propagation. At a fixed common-clock timelike boundary the composition is retarded in both lags. The support and the global distribution estimate furnished by (13)–(16) imply Fourier–Laplace holomorphy and finite-order polynomial/inverse-height bounds, multiplied by exp[2x+(Im z1+Im z2)] when this label conversion has positive advance. Replacing 2x+ by max(2x+,0) only makes an upper bound weaker, without changing the support claim. No Gaussian imaginary-frequency growth is introduced.

The GR base response can have source events at unbounded x and need not obey this same finite advance in Bondi labels. The theorem does not impose it on that base response or erase its actual tails. The added compact source has the stronger bounded-advance property; addition preserves spacetime causality.

### 8.5 What can and cannot be claimed about high frequency now

There are two statements which should not be confused.

1. **Actual compact increment bounds.** On nonsoft joint cones, the annular Jost symbol construction and integration by parts prove the flat correction described in Section 6. In the opposite-parent, fixed-output limit, (12) proves an O(Ω⁰) correction with the generally nonzero coefficient (9). No growth bound has been increased to obtain these facts. For large output s, the two parents and the output test all have the same dominant ingoing radial orientation; the total phase is −2sx. On regions with high parents the factored symbol amplitudes have uniformly bounded spatial derivatives, so repeated integration by parts bounds the vertex by C_N(1+|s|)^−N after its finite output derivative. Regions in which a parent lies in a bounded frequency interval are treated by the same outgoing/high-parent phase and compact transfer bounds. Parent threshold suppression (12) removes the apparent 1/ω singularity. Splitting the real frequency plane into these regions gives a bounded real-frequency increment, and rapid output-frequency decay when |s|→∞. This leaves a possible O(1) dependence on two arbitrarily large opposite parent frequencies, exactly as (9) requires.

2. **Actual GR order in the same mixed limit.** In a regular local radiation gauge on a fixed annulus, a unit-news short-wave parent has h=O(Ω^−1), ∂h=O(1), ∂²h=O(Ω). The Einstein quadratic source has only h∂²h and ∂h∂h terms (plus lower-derivative background terms). With two hard parents it is O(Ω⁰), including when the output frequency is fixed. There is therefore no local Einstein derivative-order constraint forcing the mixed coefficient to vanish, and the compact increment does not exceed this actual order. This is a statement about the local physical source, after removal of gauge artifacts; divergent Schwarzschild-coordinate metric components are not a different physical high-frequency prior.

A complete high-frequency theorem for the **entire** GR outgoing kernel still has to handle its noncompact radial source, reconstruction/contact terms, and uniform tail regularization. Neither the local two-derivative count nor compact support of the added term supplies that missing global GR proof. The relative result is precise: the compact deformation introduces no positive hard-frequency order, preserves every algebraic coefficient on nonsoft joint cones, and changes only allowed finite coefficients in the opposite-parent sector. Once the GR global estimate is actually proved, any obstruction to closure under this bounded, memory-free compact increment must identify an additional fixed identity. The PI goal itself does not supply such an extra equality of numerical mixed coefficients.

### 8.6 The exact relative class theorem and remaining dependency

Suppose the physical GR base response has the existence, null-boundary extraction, symmetry and H¹∩L³ properties declared in `SCATTERING_PROTOCOL.md`, with its actual local Jost continuation and global high-frequency/source-tail estimates proved on the domain used for Route R. Then

    Bλ=BGR+λDχ

is a genuinely nonsingleton family of source-realized quadratic perturbative responses with the *same* Schwarzschild background, linear R, retarded spacetime support, boundary conditions, leading memory identities, physical parent/output factors, threshold locations and admissible regularity/growth orders. Distinctness is proved in Section 4. Higher regular coefficients are unknown rather than forcibly equal. This is not an arbitrary response enlargement: the added vertex is an explicit covariant local action term, with a proved causal and global function-space response.

The dependence on the complete GR base response is real. This note proves the increment estimates and a closure theorem, not the noncompact Einstein source continuation/tail theorem that the main Route R investigation is attempting. It is therefore now incorrect to leave *nonsingleton source realization itself* blocked merely because a mixed coefficient may differ. It is equally incorrect to declare the entire P3.1/Route R family theorem unconditional before the GR base source and extraction dependencies are proved. Full nonlinear higher-derivative well-posedness is not part of this quadratic perturbative theorem and must not be silently implied.

## 9. A sharpened growth bound and a class statement using the Phase 1 assumptions

### 9.1 Frequency order is not enlarged

Here is a useful direct bound behind Section 8.5. Write t_l(z)=1/A_l(z) and D_l=∂x+Z_l. Up to fixed mode constants, the added news kernel is exactly

    dχ(z1,z2)=C_ang ∫_I w(r)
        [d_L D_L h_L(s,r)t_L(s)]
        [d_l1 D_l1 h_l1(z1,r)t_l1(z1)/z1]
        [d_l2 D_l2 h_l2(z2,r)t_l2(z2)/z2] dr,
    s=z1+z2.                                    (18)

The factors 1/z1,1/z2 are physical news-to-master factors. There is **no additional output 1/s** in (18), because the output news derivative cancels the Green Wronskian factor 2is. This cancellation is necessary for the order count; omitting it gives the wrong soft and hard powers.

For real frequencies factor the two bracketed parent fields as exp(−iz_j x)a_j(z_j,x), and the output bracket as exp(−isx)b_L(s,x). For every finite k the actual Jost estimates and (11),(12) give

    sup_(ω real,x∈I) |∂x^k a_j(ω,x)| < ∞,
    sup_(s real,x∈I) |∂x^k b_L(s,x)|/(1+|s|) < ∞.

At low frequency these follow from the threshold powers, at high frequency from the factored symbol construction, and on the intervening compact frequency sets from real-frequency flux nonvanishing of A_l. Therefore (18) has phase exp(−2isx). For |s|≥1, integrate twice by parts in x; the smooth annular weight and all derivatives vanish at its support boundary. The numerator derivatives are bounded by C(1+|s|), uniformly in both parent frequencies, so

    |dχ(ω1,ω2)|≤Cχ/(1+|s|),   |s|≥1,
    |dχ(ω1,ω2)|≤Cχ,           |s|≤1.             (19)

Arbitrarily many integrations give arbitrary output-frequency decay. Thus the full real-frequency increment is **order zero**, uniformly including arbitrarily hard opposite parents. This bound is derived from the actual Schwarzschild modes and physical news normalization, not chosen as a larger admissibility envelope.

For z_j in the upper half-plane, the same high-frequency factored Jost estimates hold uniformly on closed tubes; their Volterra kernels have decaying, rather than growing, exponentials. Integration by parts gives the additional factor

    exp[2x+ Im s]=exp[2x+(Im z1+Im z2)]           (20)

and again no positive high-frequency order. Near tube-boundary threshold points, the causal tempered theorem supplies the allowed finite inverse-height powers. An unproved global H∞ assertion at the complex threshold is not needed: on every closed tube, (18)–(20) have bounded frequency order, and the existing distribution estimate controls approach to its boundary. The kernel has the same threshold locations and the explicit vanishing powers on the real boundary established above. This distinguishes high-frequency order from inverse-height behavior, rather than changing one to conceal the other.

### 9.2 What the GR assumption is, and what it is not

`SCATTERING_PROTOCOL.md` already declares as a perturbative regularity hypothesis that the physical GR B exists and lies in H¹∩L³ for the specified zero-DC Schwartz histories, with the stated boundary/remnant interpretation. The present theorem uses precisely that base regularity hypothesis. It does not demand a global nonlinear Einstein or higher-derivative scattering theorem. The new estimates (10)–(20) for the deformation are proved here and are not included among the assumptions.

For purposes of the physical response class, the exact statement is:

**Class theorem.** Assume the physical GR perturbative solution has the Phase 1 regularity, boundary and charge properties. Define the response family by the actual local covariant actions AEH+λ∫χ(Q)T³, with a fixed χ chosen as in Section 4, and define their quadratic response by the retarded perturbative equations with the same incoming news and no independent quadratic incoming data. Then all Bλ have the Phase 1 physical input/output regularity and boundary/charge properties; the same Schwarzschild linear R and canonical parent/output radial boundary problems; real, stationary, rotationally covariant, input-exchange and parity symmetry; and the same leading displacement-memory identity. The family is nonsingleton. Its extra source is compact, conserved, retarded, tempered, order-zero in real hard frequency, and flat on nonsoft joint cones. It changes allowed regular/resonant coefficients rather than fixing the complete Einstein vertex. Whenever the physical GR overlap has a local continued sheet, the added compact overlap has that sheet with no additional radial-infinity singularity; the existence of the GR overlap continuation remains a Route R lemma to prove, not an extra assumption hidden in this family construction.

**Proof.** Equations (1),(2) prove the source realization, common background/linear operator and propagated constraints. Section 4 proves distinctness of the physical quadratic radiation. Equations (11)–(15), positive-energy retarded propagation and (16) prove H¹∩L³ and tempering for the increment. Equations (10),(17) prove its exact zero memory, so the GR leading memory identity is unchanged under addition. Covariance/reality/parity/exchange follow from the real scalar action and retarded linear propagator. Boundary equations are EH because χ vanishes in neighborhoods of the horizon and infinity; there is no added independent incoming field. Quadratic hard fluxes depend only on the unchanged linear news, and the compact decaying conserved added source supplies no independent boundary charge flux, giving the same leading charge balance. Equations (18),(19) prove the hard-frequency order without modifying a bound. Compact radial integration gives local frequency continuation wherever the parent/output solutions already continue. This proves every assertion, while deliberately leaving the genuinely separate complete-GR source-continuation obligation to Route R.

This is a positive family theorem; no equality P_R(Bλ)=P_R(B0) or response-level blindness is asserted.

### 9.3 A useful automatic-continuity lemma for the GR base kernel

There is a rigorous way to extract global tempered continuity from the Phase 1 existence hypothesis without assuming the desired Schwartz-seminorm inequality outright. Its exact additional premise is weak measurability of the retarded construction, not an analytic continuation estimate.

**Lemma.** Let E be the fixed finite-angular zero-DC Schwartz space, a closed separable Fréchet subspace, and let F=H¹(ℝ) for each of finitely many physical output modes. Suppose a bilinear response B:E×E→F exists for every pair and all test pairings 〈f,B(J1,J2)〉 are Borel measurable in the inputs. Then B is jointly continuous; in particular there are finite Schwartz seminorms p,q and C such that

    ||B(J1,J2)||_H¹ ≤ C p(J1)q(J2).              (21)

**Proof.** Embed the separable Hilbert space F continuously and injectively into a countable product of scalar test pairings. Its Borel inverse on the image exists, so the weak measurability premise makes the F-valued sections Borel. Each fixed-input section is Borel linear between Polish topological vector spaces and is continuous (the Baire/Pettis automatic-continuity theorem). For completeness, the bilinear joint-continuity step needs no extra input estimate: with increasing seminorms q_n generating E, the closed sets X_n={x: ||B(x,y)||≤n q_n(y) for every y} cover E by separate continuity. Baire gives one X_n with nonempty interior. Taking differences and using bilinearity bounds B(x,y)≤2n q_n(y) for x in a zero-neighborhood. Absorb a generating seminorm p_m and rescale x to get (21).

For the actual GR response, weak measurability follows if its retarded solution/extraction is the distributional limit of the standard finite spacetime/radial cutoffs and fixed local extraction/regularization counterterms: each cutoff map is a continuous finite-order bilinear construction, so every limiting scalar pairing is Borel. This is a weak construction premise, not a substitute for proving that the limit exists, equals physical Bondi news, or continues to complex frequencies. If that distributional-limit identification has not been established by the base perturbative construction, it remains an explicit dependency. It must not be silently replaced by an assumed version of (21).

Once this measurability premise is verified, Phase 1 pointwise H¹ membership yields the full finite-seminorm estimate and hence a tempered stationary response kernel. Causal support then gives the appropriate tube analyticity and polynomial/inverse-height bounds in a justified boundary-time representation. The compact increment already has those estimates directly by Sections 8–9 and does not depend on this automatic-continuity shortcut.

## 10. Nonvacuous resonant variation and a narrow relative pole theorem

The family can vary the selected QNM residue itself, not only a regular background. Here is the exact scope of that statement.

Let q be the certified simple l=4 zero from `JOST_NOTE.md`, and choose a real a in, for example, (.2,.5) away from zeros of A_2(q−a). Such a choice exists: the actual l=2 Jost denominator is holomorphic on the connected paired-contour domain containing that segment and is not identically zero (it is nonzero on the physical real interval). Its zeros along the segment are isolated. All real-frequency denominators at ±a are nonzero, and denominators at −q and a−q lie in the upper half-plane and are nonzero by the positive-energy identity. No decimal QNM list is used for these generic exclusions. An explicit fixed numerical a and a quantitative common disk would require an executed exclusion certificate if used in a numerical prediction.

For the compact vertex, all three *cyclic differences* between Bλ and Bμ have compact radial integrals of actual homogeneous physical metric fields. Their parent/output denominator ledger is exactly the one in `IDENTIFIABILITY.tex`; their numerators are holomorphic by compact integration, with no infinity regulator. Consequently, near q, the two feedback differences are holomorphic and the target difference has at most the selected simple A_4(s) pole. The factor R_4(−s) is finite/nonzero on the explicitly controlled neighborhood proved in the linear Jost note.

To prove a nonzero target residue, use the three profiles in (7) at a, q−a and q, with the adjoint temporal convention of Section 4. None vanishes identically in r: at the horizon its scalar first-order factor has coefficient −iz−1/(4M), which is nonzero for these frequencies with nonzero real part. On a compact annulus their zeros are isolated. Choose a radius outside their union and a real nonnegative bump χ there. The product is a nonzero complex continuous function. Rotating its phase at the chosen radius makes its real part positive on sufficiently small bump support, proving a nonzero complex overlap integral. Since the parent/news factors and W_4′(q) are nonzero, the residue cχ(a) of the target increment is nonzero.

It follows that

    Res_q[Bλ,3−Bμ,3]=(λ−μ)cχ(a),
    Res_q[Kλ−Kμ]=−R_4(−q)(λ−μ)cχ(a).             (22)

These are *unconditional compact-increment* statements on the actual local Jost sheet once the indicated generic a and bump are fixed. They do not require an assumption that a nonzero Wigner coefficient implies a nonzero integral: the latter was proved by the bump construction. They also do not establish that the absolute GR residue at λ=0 is nonzero.

Exact equality of the two complete real-frequency cubic absorption functionals implies λ=μ within this fixed-profile one-parameter covariant family. Indeed polarization determines Kλ−Kμ on real intervals; its compact-source representation has a holomorphic germ there and a fixed continuation to q. Analytic uniqueness makes its continuation zero if the real data vanish. Equation (22), the nonzero cχ, and the proved reflection factor give λ−μ=0. This uses continuum data and a physical source family, rather than a finite-frequency rank argument. The complete Einstein source has not been held fixed: the distinct actions have distinct full quadratic sources, with an unknown covariant cubic coupling.

The following limitations are essential. Equation (22) is a relative reconstruction theorem. Absolute recovery of λ from one data set requires a specified reference forward response K0 on the real domain, or another independent normalization of the common base. It is not reconstruction of an arbitrary nonresonant background. The difference continuation is controlled because the common GR source cancels. The PI primary Route R additionally requests continuation and isolation for the *absolute complete physical cyclic terms*. That stronger demand is not proved by cancellation of the common base and must not be silently replaced by (22). This note therefore records a substantive narrow theorem for review without claiming that it alone satisfies the original P3.2 gate or freezes a Phase 5 prediction.

## 11. Physical past-horizon domain and the Schwartz extension

The strict physical experiment domain is

    Ephys = finite angular STF sums with J_lm∈C_c∞(ℝ_v),
            signed-frequency reality, ∫J_lm(v)dv=0,
            and the stated initial/matched asymptotic charges.

Past compact support makes the incoming perturbation vanish in a neighborhood of the past horizon and ensures its smooth Kruskal extension there. Arbitrary Schwartz decay in v alone does not imply this: V=exp[v/(4M)] gives ∂V=4M exp[−v/(4M)]∂v, which can defeat Schwartz-but-subexponential tails. Accordingly the Sobolev/tempered constructions above are valid as an **exterior continuous Schwartz extension**; they must not be described as proving that every Schwartz input is a strictly smooth-past-horizon experiment. This is an input-domain precision, not relaxation of the horizon condition.

Let ESch be the corresponding finite-angular zero-DC Schwartz space. Ephys is dense in ESch. Explicitly choose a real smooth cutoff ρ equal to 1 near zero and compactly supported, and a real b∈C_c∞ with ∫b=1. For each angular component put

    ε_T=∫ρ(v/T)J(v)dv,
    J_T(v)=ρ(v/T)J(v)−ε_T b(v).                   (23)

Then J_T is compactly supported and has exactly zero DC. Since ∫J=0, ε_T=−∫[1−ρ(v/T)]J(v)dv decays faster than every inverse power of T; standard Schwartz tail estimates prove J_T→J in every Schwartz seminorm. Apply the construction to real STF components to preserve all angular/reality constraints. The specified initial charges remain fixed; the cutoff is not permission to add an independent quadratic incoming field.

Whenever the physical response has the proved/assumed continuous Schwartz extension, the physical continuum data on Ephys uniquely determine its extension to ESch. For the cubic functional Γ, continuity gives an explicit type of cutoff error: with a seminorm p controlling the linear and quadratic maps,

    |Γ(J1,T,J2,T,J3,T)−Γ(J1,J2,J3)|
      ≤ C Σ_(cyclic j) p(Jj,T−Jj)
                    Π_(k≠j)[p(Jk)+p(Jk,T−Jk)].   (24)

The finite sum follows by expanding the trilinear difference. For diagonal data this is the usual cubic polynomial error in p(J_T−J). Exact frequency-compact ideal packets are therefore recovered as limits of physical experiments, not asserted to be simultaneously time compact. A finite-T validation must report its cutoff/DC-bump leakage and (24), in addition to its nominal frequency-band error.

## 12. Causal representation ledger: the narrowest valid class claim

The class theorem in Section 9.2 must be read with this explicit representation ledger. In particular it is **not** a theorem that the complete GR map J(v)→N(u) is a causal tempered upper-tube transfer function with one finite advance.

| Object | Proven claim / exact remaining dependency |
|---|---|
| Covariant compact increment on Ephys | Local conserved source; quadratic retarded solution; no quadratic incoming data; smooth past horizon; physical future radiation and annular source estimates proved above. |
| Increment's common-clock finite worldtube map enclosing its source | Retarded Volterra support; polynomial/inverse-height Fourier–Laplace bounds. The linear transparent/propagation maps must be the physical causal ones. |
| Increment in Bondi v,u labels | Support v_j≤u+2x+ and the corresponding finite advance exponential; H¹∩L³∩L¹ output and exact zero memory. Compact source gives a controlled real null limit and local q-sheet overlap. |
| Complete GR response at a finite worldtube | Use the trace of the actual full exterior constrained solution, including sources outside R. Domain of dependence gives Volterra support in τ=t+x_R. GRAPH_MEMBERSHIP_PROOF §§3–7 proves measurable/tempered continuity via its actual solution graph and a weighted Hilbert trace target. No artificial zero quadratic incoming condition is imposed at R. |
| Complete GR physical real null-infinity response | Phase 1 supplies the declared perturbative existence/regularity, boundary and charge assumptions. GRAPH_MEMBERSHIP_PROOF gives explicit countable Borel PDE/boundary/extraction predicates, analytic graph plus physical uniqueness, and Souslin/Baire continuity. Thus tempering follows without assuming source-cutoff absolute convergence. It proves no new support statement. |
| Complete GR complex continuation near q | Supplied for the selected channels by the independent exact SOURCE_INFINITY_PROOF, SOURCE_HORIZON_PROOF, denominator/TT-matching and regulator identities, together with their nonsoft compact-band dominated limits. This is an actual source result, not a conclusion of the graph theorem. |
| Complete GR null-infinity ordinary upper tube with finite advance | **Not asserted.** Source events at arbitrarily large x have u−v=−2x, with no uniform lower lag bound. Finite-worldtube exponential constants need not survive R→∞. |

Thus the valid physical class consists of source-realized perturbative solutions with their **compatible finite-boundary causal representations and their actual physical null radiation**, not a hand-picked set of arbitrary upper-half-plane Bondi kernels. To complete the strict causal analytic class, the GR construction must prove the conversion from each finite-boundary response to the physical real null limit, and prove the local continued radial representation used by the residue theorem. Real temperedness is not that proof, and the finite-boundary Volterra statement is not a proof of a uniform Bondi upper-tube limit.

The compact increment closes these obligations for its own annular vertex. For the GR base, GRAPH_MEMBERSHIP_PROOF now supplies measurable/tempered dependence from the actual constrained metric solution relation under the original Phase 1 existence/decay/charge assumptions; its finite-boundary objects are traces of that same full field. The independent exact source notes and physical TT matching supply the selected nonsoft local germ and q-sheet. Combining these facts closes the corresponding family-membership obligations without claiming source-cutoff absolute convergence or a uniform Bondi upper tube. The proof remains explicitly conditional on the old perturbative existence/physical-regularity assumptions, not on new arbitrary overlap numerators or new nonlinear stability hypotheses.


## 13. GR membership closure reference

`GRAPH_MEMBERSHIP_PROOF.md` is the self-contained proof now replacing the tentative measurability premise in Section 9.3. Its key countable Borel predicates are (G3),(G4), including equicontinuity as well as dense-test convergence; rational radii encode the full asymptotic limit. It proves actual measurable dependence and then finite-Schwartz-seminorm tempering from the original Phase 1 perturbative existence/physical-boundary assumptions. Physical uniqueness comes from the homogeneous Schwarzschild linear problem with no incoming radiation and fixed charge/frame modes. Finite-boundary support is independently derived from the actual full-field domain of dependence, not from descriptive set theory. The strict C_c∞ physical domain and the exterior-only Schwartz extension remain as in Section 11.


## 14. Infinite-dimensional physical source prior

The class need not be restricted to a calibrated scalar λ. Fix the exterior annulus 3≤r/M≤6 and let the unknown be any real smooth profile χ flat at its support endpoints there, represented covariantly by χ(Q). Its function space is infinite dimensional. Every source-realization, causal, Sobolev, soft/memory and frequency-order proof above holds for each such profile; the constants depend on finitely many profile seminorms for each stated estimate. One may impose specified finite profile-seminorm bounds for uniform analytic stability estimates without changing source order or causality. The one-bump λ subfamily proves nonzero physical/resonant variation inside this class. The relative coupling-injectivity example in Section10 is not asserted to prove injectivity for the entire profile function. The Route R observable is the physical resonant functional of χ and of the GR base source, not merely calibration of one chosen λ.
