# Selected Schwarzschild EEE pole isolation for the complete cyclic kernel

This theorem concerns the actual physical GR forward response in the
approved news/phase convention. The continuum inverse-class and
measurement-closure part is separate; no Phase3 gate is declared solely
from this forward statement.

## Statement and fixed domain

Let zc be the exact binary center in `jost_certificate_final.json`, and q
the unique zero in its radius10^−25 disk. Put

    U={s:|s−zc|<8·10^−25},  a∈{.21,.23,.25,.27,.29},
    ω1=a, ω2=s−a, ω3=−s.

Take the physical EEE angular triad (2,2),(2,2),(4,−4) in the cubic
contraction, using the approved signed reality convention. The target
output is (4,4). The complete cyclic absorption kernel has the fixed form

    K(a,s−a,−s)=C1(a,s)+C2(a,s)+C3(a,s),
    C3(a,s)=−R4(−s) B3(a,s).

All symbols refer to the actual Schwarzschild linear operator and complete
published regularized Einstein source, including strain/news extraction.
They do not denote an approximate-source probe.

**Forward theorem.** On the physical sheet specified below, C1 and C2 are
holomorphic throughout U. C3 is meromorphic there with at most the single
simple output pole q. At a=1/4 its residue is strictly nonzero. Moreover
R4(−s) is holomorphic, finite and has modulus>10^−19 on U. Consequently

    Res_q K = Res_q C3,
    Res_q B3 = −Res_q K/R4(−q).                 (R)

The contour |s−zc|=5·10^−25 encloses q and no other pole; its contour
integral removes the entire regular feedback exactly. All the five stated
a values satisfy the required parent exclusions. Nonzero GR target
residue is proved at a=1/4; no uncomputed nonzero residue is asserted at
the other four points. The selected q is not claimed to be globally
least damped.

## 1. Actual radial equations and physical normalization

Use M=1, f=1−2/r, x=r+2log(r/2−1), Fourier e^(−iωt). The even master
satisfies y_xx+(z²−V_l)y=0. With λ=(l−1)(l+2)/2,

    U_l=V_l/f=2λ²(2λ+3)/[3(λr+3)²]+2λ/(3r²)+2/r³.

Thus U4=126/(3r+1)²+6/r²+2/r³, and
U2=56/[3(2r+3)²]+4/(3r²)+2/r³, both positive on r>2.
Let h_l(z)~e^(−izx) at the horizon, F_l(z)~e^(izx) at infinity, and

    h_l(z)=A_l(z)F_l(−z)+O_l(z)F_l(z),
    D_l(z)=W(h_l(z),F_l(z))=2iz A_l(z), R_l=O_l/A_l.

At nonzero real z the flux identity |A_l|²−|O_l|²=1 excludes zeros of
A_l. The physical strain conversion is the published mode factor
atoh_l=√[(l−1)l(l+1)(l+2)]/2. In the selected distinct-parent EEE channel
the exchange symmetry factor is1 and the projection sign is+1.

For u,v,w=u+v let

    I_h(u,v)=∫ h_L(w) S_EEE[h_l1(u),h_l2(v)] dr/f.

The approved code's physical news response is exactly

    B(u,v)=atoh_factor I_h(u,v)
              /[4√2 u v A_l1(u) A_l2(v) A_L(w)].             (1)

The explicit output1/w in the Green formula cancels against the news
time derivative. This does not remove all soft structure in I_h or the
source coefficients. Equation(1) is used only away from u v w=0 here.

The physical meaning of this master amplitude is fixed by the published
Einstein reconstruction: Bucciotti et al., arXiv2609.20934, Eqs18–19,
23–25 and32. In particular Eq25 relates the regulated master directly to
the leading TT strain in **both** asymptotic characteristic directions;
zero quadratic physical incoming news therefore means zero quadratic
incoming master coefficient. The result is not inferred by imposing
retarded boundary conditions on an arbitrary master redefinition.

## 2. Common signed Jost sheet and the selected simple pole

Construct h_l(z) by its horizon Volterra/Frobenius solution on
|Im z|<1/4; the nth recurrence denominator is proportional to
n(n−4iz). For F_l(z) at positive Re z continue from a positive real
interval along the upper exterior ray r=3+it. Construct F_l(−z) from its
physical incoming real-axis germ by the paired lower ray. The rational
potential has no poles in the right exterior sectors. Volterra kernels
are damped there, with ∫|U_l dr| finite; normal convergence gives joint
holomorphy and contour rotation fixes the physical germ. No real-axis
complex-conjugation identity is applied to nonreal frequencies.

The full construction and elementary uniform constants are proved in
`JOST_NOTE.md`. Its executed512-bit ball certificate supplies a strict
Rouché comparison, approximately1.362·10^−34<1.1857·10^−24, for D4 at
radius10^−25, so q exists and is simple. A fresh executed comparison in
`local_pole_domain.json` extends uniqueness to U. It uses the same
certified derivative and |D4''|≤2.72·10^16, with radius8·10^−25. The
center/pole radii are exact rational choices enclosed by ball arithmetic,
not rounded decimal root guesses.

The certificate includes a convergent horizon recurrence majorant,
outgoing finite-polynomial residual Volterra tail, validated Cauchy Taylor
propagation, all midpoint rounding charges and a derivative enclosure.
Independent T=80/T=100 determinant enclosures overlap. The full512-bit
root and complete finite-overlap calculation were also independently
replayed, with raw outputs under `data/raw/p3/v9/independent_review`.

## 3. Complete source continuation and endpoint control

`SOURCE_CONTINUATION_NOTE.md`, `SOURCE_INFINITY_PROOF.md` and
`SOURCE_HORIZON_PROOF.md` provide the full forward proof. Its key steps
are included here to make the actual dependencies explicit.

The pinned generated EEE source is a finite rational bilinear expression
in (φ1,d_rφ1),(φ2,d_rφ2), with exact angular constants. An executed audit
of all60624 assignments and4029 division nodes finds only u,v,u+v as
frequency-denominator factors for all three angular orderings224,242,422.
Names clog_j are coefficients; the actual evaluated source has no explicit
log r. No additional nonsoft rational-frequency singularity is hidden in
the source.

At the horizon put h_j=e^(−iω_jx)n_j. The complete bare-source EF matrix
is analytic in y=r−2, and its constant vanishes on the exact Frobenius
relation n_j'(2)=α_lj(ω_j)n_j(2), with

    α2(z)=27/[14(1−4iz)], α4(z)=121/[14(1−4iz)].

All three angular orderings are certified by exact rational arithmetic.
The full regulator has the actual form L_wQ_poly+[L_w,log r]Q_log.
Each Q=e^(−iwx)q has analytic q because every parent derivative occurs
as f d_rh=e^(−izx)(f n'−izn). The explicit product rule

    L_w(e^(−iwx)q)=f e^(−iwx)[f q''+(f'−2iw)q'−U_Lq]

and its displayed logarithmic commutator prove the same horizon factor
for every regulator term. Hence the complete source is
S=f e^(−iwx)A(r;u,v), with A analytic at r=2. Its overlap is
e^(−2iwx)n_L A dr, integrable and locally uniformly holomorphic for
Im w>−1/4. Each cyclic output w=s,−a,a−s obeys this inequality uniformly
near U; no horizon source anomaly coincides with q.

At infinity the four raw bilinear coefficient functions are rational and
O(r^−2). This is proved by all four exact sign identities and invertible
leading Jost matrices, and independently by direct raw-basis rational
certificates, for all three angular orderings. Shifted vertical Volterra
paths define both Jost signs on a common right half-plane; their exact
finite residual estimates give uniformly bounded factored solutions on
closed sectors. The eight product phases are

    0, ±2u, ±2v, ±2w.

The zero-phase terms are absolutely integrable because their full actual
amplitudes are O(r^−2). Each nonzero phase is integrated along its own
right-half-plane ray with Im(p e^(iθ))>0. These rays use the already
fixed physical Jost functions and agree with the real-frequency absolute
integral by contour rotation. Local uniform domination proves holomorphy.
Opposing signs are not incorrectly forced onto one damping ray. Branch
thresholds at u=0,v=0,w=0 are avoided, not declared absent.

This proves existence and source-integral holomorphy of all three complete
cyclic numerators near U on the same physical sheet. It excludes the
coincident-source-singularity objection using actual Schwarzschild
equations, rather than assuming arbitrary holomorphic overlap numerators.

## 4. Regulator/extraction invariance

For S→S+L_wQ, the exact Green identity is

    ∫h_L L_wQ dx=[h_L∂xQ−(∂xh_L)Q]_ends.

The actual six free regulator constants affect only coefficients with
r^−2,r^−1, as an executed coefficient dependency audit proves. Thus δQ is
EF analytic and O(r^−1) in every infinity sign sector. The horizon
Wronskian is O(y^(1−4iw)) and vanishes for Im w>−1/4; every damped and
zero-phase infinity Wronskian vanishes. The physical leading master/news
coefficient is unchanged. The same proof covers the explicitly stated
broader class of decaying, parameter-holomorphic local master changes.
Nondecaying changes require compensating physical extraction terms and
are not declared invariant by an arbitrary finite-part prescription.

The chosen representative need not be pointwise input symmetric. Its
physical symmetry follows from the polarized Einstein source and the
actual exchange regulator certificates: the logarithmic coefficients
transform correctly and the polynomial difference is O(r^−1) in incoming
and outgoing characteristic directions. Therefore exchange does not add
an unphysical incoming amplitude or an R(s)-pole contribution. These
checks are retained with the source proof artifacts.

## 5. Feedback denominators and reflection

The explicit complete denominator ledger is

    C3: A2(a) A2(s−a) A4(s) A4(−s),
    C1: A2(s−a) A4(−s) A2(−a) A2(a),
    C2: A2(a) A4(−s) A2(a−s) A2(s−a).

The real factors A2(±a) are nonzero by flux. For Im z>0, a zero of A_l(z)
with Re z≠0 would give an L² eigenfunction of the positive self-adjoint
Schrödinger operator with nonreal eigenvalue z², impossible by its energy
identity. Thus A4(−s) and A2(a−s) do not vanish on U. Executed ball
certificates enclose D2(s−a) away from zero on a radius10^−22 frequency
box for each of the five a values, containing U. In particular the
selected-a lower determinant modulus is>.74266. Together with Section3
this proves feedback holomorphy, not just absence of explicit shared poles.

The paired same-sheet Wronskians give

    A4(z)A4(−z)−O4(z)O4(−z)=1.

At q, O4(q)O4(−q)=−1. The elementary Volterra bounds in JOST_NOTE give
|O4(q)|,|A4(−q)|<2.4·10^9. Consequently

    R4(−q)=−1/[O4(q)A4(−q)], |R4(−q)|>10^−19.

Cauchy derivative bounds give nonvanishing and the same conservative
modulus lower bound for |z−q|<10^−24. Since U lies in that neighborhood,
division in(R) has absolute amplification<10^19. No reflection-numerator
claim is inferred solely from absence of bound states.

## 6. Nonzero actual Einstein-source residue

At q, h4(q)=O4(q)F4(q). `NONZERO_OVERLAP.md` and the executed ball
certificate prove, for the complete actual source,

    Iplus=∫F4(q) S_EEE[h2(1/4),h2(q−1/4)] dr/f,
    |Iplus|≥.55481928239917>.54.

The finite contour norm is>1.20045, the independently certified horizon
correction is near−.00184968−.00484973i, and the absolute infinity tail
is<.650524984149. Validated Taylor fields, positive-weight certified
Gauss quadrature, exact source cancellations, Cauchy remainder bounds
and midpoint/frequency uncertainty are all charged. This is not an
uncertified integration convergence or angular-selection argument.

In(1), I_h(q)=O4(q)Iplus, and A4'(q)=D4'(q)/(2iq)≠0. All other factors
are finite and nonzero. Thus Res_q B3≠0, and the proved nonzero reflection
factor makes Res_q C3≠0. Since the feedback is holomorphic, linearity of
the residue now gives(R). The generic residue algebra is the last step;
Sections1–6 supply its Schwarzschild-specific indispensable hypotheses.

## 7. Scope of the inverse conclusion

With a verified physical response class and the measurement continuity
connection, `DATA_TO_RESIDUE.md` proves that complete real cubic data
determine K on a nonsoft interval by polarization/phase-controlled packets,
then determine the continued residue by analytic uniqueness. Its
harmonic-measure bound is conditional on a uniform analytic norm prior,
and its packet bound includes time cutoff/DC leakage. Exact continuation
is not asserted to be a stable practical algorithm.

The recovered object is the selected QNM residue. No reconstruction of
the regular nonlinear background, global least-damped ordering, universal
physical null direction, or physical information-loss theorem follows
from this forward result. The accepted response-level blindness remains
valid with its separate RESPONSE_LEVEL_NOT_GR limitation.
