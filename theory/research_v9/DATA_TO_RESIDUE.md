# Measurement and stability part of the proposed Route R theorem

**Final status: inverse argument integrated with the proved actual-source
and physical-class lemmas.** This note proves the measurement, uniqueness
and conditional-stability steps. Their separate forward/class hypotheses
are established in ROUTE_R_FORWARD_THEOREM, NONZERO_OVERLAP,
GRAPH_MEMBERSHIP_PROOF and PHYSICAL_CLASS_NOTE. A generic analytic
uniqueness lemma is not the Phase3 result by itself; the actual
Schwarzschild proof supplies its physical hypotheses.

## 1. Exactly what complete absorption data determine

Use the fixed news normalization, real physical STF tensor fields and Bondi
frames of the approved protocol. Let A3[J] be the real homogeneous cubic
absorption functional. Its symmetric trilinear form is measured by

    T(J1,J2,J3) = (1/48) sum_{ε1,ε2,ε3=±1}
                    ε1 ε2 ε3 A3[ε1J1+ε2J2+ε3J3].

Expansion of a cubic polynomial proves this identity: the sign sum kills
every term except one containing each input once, whose coefficient is
8·3!=48. All sums are permitted real incoming histories and respect the
fixed absence of independent higher-order incoming data. They vary inputs,
not response operators.

For the physical m=2,m=2,m=−4 EEE triad take positive frequency bands near
a,b and the reference near s=a+b, together with their exact signed-frequency
reality partners. Modulating the phase of one positive band and its
conjugate by θ and −θ respectively preserves real news and its energy.
The trilinear measurement has the form 2 Re[e^{iθ} Z], with all known
normalization factors retained in Z. θ=0 and π/2 determine Re Z and Im Z.
Consequently real measurements determine the complex packet contraction of
the **complete cyclic K**, not the three separate terms. Angular projection
and trilinear polarization separate the selected triad. Bands can be chosen
small enough that no extra signed-frequency closure occurs; alternatively
the polarized contraction already isolates the three specified inputs.

Let nonnegative smooth band envelopes define a normalized weight Wδ(x,y)
of total integral1, supported where |x|,|y|≤δ and the reference packet covers
x+y. The extracted datum is

    Kδ(a,b) = integral Wδ(x,y) K(a+x,b+y,−a−b−x−y) dxdy.

These ideal frequency-localized functions are finite-energy Schwartz
packets and have zero DC. They are a computational extension: Schwartz
decay alone does not guarantee smoothness at the past horizon in Kruskal
coordinates. Actual experiments use smooth compact-time histories with
zero DC and the fixed charge data. For a cutoff ρ(v/T) and a fixed smooth
compact-time b of integral1, the physical approximation

    J_T=ρ(v/T)J−[∫ρ(v/T)J(v)dv] b

has zero DC and converges to J in every Schwartz seminorm. Each J_T is
smooth at the past horizon. Continuity of the exterior response extension
therefore determines the ideal contraction from physical data. A finite T
has an extra cutoff/DC-leakage error, not zero leakage. If the trilinear
bound is |T(X,Y,Z)|≤C p(X)p(Y)p(Z), a telescoping expansion bounds its error
by C Σ_j p(J_j−J_j,T)∏_(k≠j)max[p(J_k),p(J_k,T)]. This error is retained
in addition to the bandwidth bound below. At every continuous nonsoft
point, Kδ→K as δ→0 by uniform
continuity on a compact neighborhood. If the two independent derivatives
of the restricted kernel have bounds L1,L2, then

    |Kδ−K(a,b,−a−b)| ≤ (L1+L2)δ.                 (1)

A holomorphic polydisk prior |K|≤MK on radius r, with the packet support in
its central half, gives Li≤2MK/r by Cauchy, hence error≤4MKδ/r. This is a
bandwidth error bound, not a claim that one finite packet evaluates a point.
The value of MK must be proved or declared as a quantitative analytic
prior; numerical samples do not supply it.

At zero-frequency hyperplanes the experiment determines a distribution
only modulo the annihilator of the permitted input space. For example
δ(ω1) is invisible if the first input always vanishes there. Nothing in
this argument recovers missing soft distributions. The selected a=1/4,
s near q4 and s−a are away from those hyperplanes.

## 2. Exact uniqueness of the selected residue

Suppose the actual physical response class has been proved to possess a
common connected frequency domain D, a fixed physical continuation sheet,
a nonempty real interval I⊂D, and exactly the allowed target pole at q in
the region used below. Require (s−q)K(a,s−a,−s) holomorphic on D. Additional
isolated known poles can instead be removed by their fixed divisor, with
the corresponding nonzero factor restored at q. D must avoid the actual
branch thresholds/cuts and other unremoved poles. Its existence and the
forward source bounds are not consequences of the identity theorem.

If two responses have identical complete physical cubic absorption data,
Section1 gives identical K on I. The difference of

    F(s)=(s−q)K(a,s−a,−s)

is holomorphic on D and vanishes on I, which has an accumulation point in
D. The identity theorem gives F1=F2 on D. In particular their values at q,
the selected residues of K, agree. If the actual Schwarzschild source
lemmas prove feedback holomorphy and the isolated target pole, then

    Res_q K = Res_q C3,
    Res_q B3 = −Res_q K / R4(−q).                 (2)

The sign follows the approved C3=−R4(−s)B3 convention. The actual linear
lemma `JOST_NOTE.md` proves |R4(−q)|>10^−19 and nonvanishing on a controlled
neighborhood. Thus division in (2) is legitimate with absolute inverse
amplification<10^19. This weak bound is mathematical, not a practical error
forecast. A sharper numerical value cannot replace it without enclosure.

The object identified is one QNM residue. Neither this proof nor (2)
identifies the regular background of B3 or the full response operator.

## 3. Quantitative conditional stability

Take a bounded regular subdomain D as above with I a closed interior real
segment. Assume the explicit common analytic prior |Fj|≤M throughout D,
j=1,2. Suppose measurements and packet reduction give |K1−K2|≤ε on I.
Put cI=max_{s∈I}|s−q| and e=cI ε. Let θ(z) be harmonic measure of the slit
I in D\I, taking boundary value1 on both faces of I and0 on ∂D. This
defines a dimensionless geometric quantity by a Dirichlet problem, not a
fitted numerical exponent. For q∉I, 0<θ(q)<1 in the appropriate connected
component. The two-constants theorem gives

    |F1(q)−F2(q)| ≤ (2M)^{1−θ(q)} e^{θ(q)}.       (3)

Indeed log|F1−F2| is subharmonic, bounded above by log e on the slit and
log(2M) on the outer boundary; comparison with their harmonic interpolation
proves (3), with the zero case obtained by a positive limiting bound.
Dividing its right-hand side by the proven lower bound for |R4(−q)| gives
the absolute error bound for the target residue. If each response's packet
correction in (1) is bounded by Eδ, replace ε by εmeasurement+2Eδ. This
states the required finite-bandwidth condition explicitly.

M, D and the required holomorphic extension must be uniform for the
admissible subset under consideration. Exact uniqueness alone supplies
none of them. For the larger unconstrained space of analytic functions,
Chebyshev polynomials normalized at a nonreal q give functions equal1 at q
and exponentially small on I, so continuation has no unrestricted
finite-band continuity bound. This example explains why the prior in (3)
matters; it is not asserted to be a source-realized physical counterexample.
No stable numerical algorithm or feasible precision is implied by (3).

## 4. Exact local contamination removal

If C1,C2 are holomorphic on a closed target disk and its interior, their
contour integrals vanish **exactly**. For every admissible radius ρ,

    (1/(2πi)) integral_{|s−q|=ρ} K(s) ds = Res_q C3.   (4)

This is a controlled exact discriminant; it needs no bound on how large
the regular feedback is. If a complex-contour kernel approximation has
uniform error≤εC, its residue error in (4) is≤ρ εC, and target error after
division is<10^19 ρ εC. This local error estimate presupposes access to
continued contour data; (3), not (4), controls obtaining it from real data.

For pointwise rather than contour extraction, if |C1+C2|≤M0 and
|(s−q)C3−g(q)|≤L|s−q| with Lρ<|g(q)|, then

    |(C1+C2)/C3| ≤ M0ρ/(|g(q)|−Lρ).

The constants must come from the actual analytic bounds or an explicitly
bounded prior. Equation(4) is preferable for an exact residue theorem and
does not retrospectively infer small feedback from numerical cancellation.

## 5. Integration and scope

The actual common source continuation, physical regulator independence,
feedback holomorphy, nonzero full target overlap and non-vacuous class
including GR have now been proved in the separate companion notes.
IDENTIFIABILITY.tex integrates them with this argument under the original
Phase1 hypotheses. The theorem-derived prediction is frozen separately
in configs/frozen_predictions.yaml, with five points and three held out.
This argument identifies only the selected residue and retains the
analytic-prior, bandwidth, cutoff and soft-test-space limitations above.

## 6. An explicit pole-cleared rectangle for the actual Schwarzschild class

The actual denominator ledger gives a stronger version of Sections2–3
which does not require cataloguing every other resonance on a corridor.
For each of the five certified a values define the known linear divisor

    P_a(s)=A2(a)A2(−a)A2(s−a)A2(a−s)A4(s)A4(−s).

Every explicit denominator of C1,C2,C3 divides P_a. The complete source
numerators are holomorphic by the actual source proof, on the common
right/left signed sheet throughout

    G={.78<Re s<.84, −.115<Im s<.02}.

Here no parent/output/total phase vanishes, all horizon parameters lie
in the strict |Im z|<1/4 strip, and every nonzero phase has nonzero real
part. The source proof extends to this compact parameter geometry with,
for example, an exterior starting radius32; it does not depend on absence
of Jost zeros, since its horizon-normalized numerators divide by none.
The compact covariant source increment is holomorphic on the same sheet.
Therefore

    H_a(s)=P_a(s)K(a,s−a,−s)

is holomorphic on G **even across other linear-denominator zeros**. At
the selected pole, all factors except A4(s) are certified nonzero and
its zero is simple, so

    Res_q K=H_a(q)/P_a'(q),
    Res_q B3=−H_a(q)/[P_a'(q)R4(−q)].            (5)

For the actual positive l=2,4 potentials, the upper-half-plane transmission
lemma in JOST_NOTE proves |1/A_l(z)|≤1. Real-frequency flux supplies the
same bound on nonzero real z. The executed lower-half parent certificates
give |D2(q−a)|>.628 for all five a, and |q−a|<.63. The simple-pole
certificate gives |D4'(q)|>11.85 and |q|<.85. Consequently

    |P_a'(q)| > [11.85/(2·.85)]·[.628/(2·.63)] >3.    (6)

Take the fixed real data interval I=[.800,.818]⊂G. If |H_j|≤M on G and
|K1−K2|≤ε on I, put C_I=max_I |P_a| (a finite known-linear quantity).
The two-constants proof of Section3 now applies directly on the explicit
rectangle G with slit I and gives

    |ΔRes_q B3|
       <(10^19/3)(2M)^(1−θ_G,I(q))(C_I ε)^θ_G,I(q).  (7)

This uses actual proved denominator/source structure to select an explicit
analytic domain; it does not assume away unknown additional poles. The
number θ_G,I(q) is exactly specified by the rectangle's Dirichlet problem
and lies strictly between0 and1. M is the declared analytic-norm prior,
not estimated from sparse samples. Add finite-packet and physical
cutoff/DC-leakage errors to ε as in Sections1–3. Formula(7) is conditional
stability with explicit conditioning bounds, and still promises no
practical precision or uniform Lipschitz inverse.
