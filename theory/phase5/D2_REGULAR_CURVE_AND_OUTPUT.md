# D2: angular transfer, regular curves and physical waveform separation

Status: exact analytical reductions and proved sufficient conditions for the
registered family. The conditions on the exact GR coefficients have not yet
been certified. This document does not award P5.7, select histories, or replace
any frozen input, displacement, physical constraint or acceptance threshold.

Dependencies: CYCLIC_KERNEL.tex; FULL_HISTORY_CUBIC.md;
D2_CUBIC_PHASE_STRUCTURE.md; D2_INPUT_INVARIANTS.md; the approved perturbative
existence and physical Bondi-news assumptions. All waveforms below are from the
fixed Einstein response B with zero independent second-order incoming news.

## 1. Exact transfer of the second main coefficient

At each signed frequency triple, rotational covariance and the multiplicity-one
decomposition of V_l1 tensor V_l2 imply that every invariant trilinear form on
V_l1 tensor V_l2 tensor V_l3 is a scalar multiple of its Wigner 3j tensor.
The scalar can depend on the ordered frequencies, multipoles and parities,
but not on the magnetic indices. This applies separately to each physical
cyclic contraction: the linear R is scalar on each irreducible multipole,
the physical STF pairing is invariant, and the quadratic Einstein solution
and physical news extraction are equivariant. Contraction cancels the output
metric factor (-1)^m in the bilinear Wigner--Eckart formula. Thus it is the
SIGNED invariant 3j tensor, rather than an unsigned Clebsch--Gordan coefficient,
that multiplies each C. Cyclic permutations have positive permutation sign
because 2+2+4 is even.

In particular, for arbitrary signed u,v,w with u+v+w=0,

    C_k[(2,1),(2,1),(4,-2)]
      = r C_k[(2,2),(2,2),(4,-4)],  k=1,2,3,
    r = (2 2 4; 1 1 -2)/(2 2 4; 2 2 -4) = 2/sqrt(7).

The same identity holds for complete K, at soft limits wherever the physical
extension exists, and inside any convergent compact-packet contraction. It
does not assume frequency localization. No new angular factor is to be
multiplied into an already computed physical C in its original channel.
The factor r is used exactly once when transporting to the different channel.

Let G_H be the EXACT full complex phase coefficient of the AH2 width96 history
of Experiment A, defined by

    A3_AH2(theta) = Re[G_H exp(i theta)].

Here G_H includes XYZ + XXZ/2 + YYZ/2 and the full continuum convolution and
all three cyclic terms. In the D2 convention

    F(x,y) = c0 + 2 Re[f1 exp(ix) + f2 exp(iy)
                         + f12 exp(i(x-y)) + f122 exp(i(x-2y))],

the exact relation is

    f2 = r G_H/2 = G_H/sqrt(7).

Proof: the only signed triples with phase power (0,1) are the second pair of
parents, repeated or distinct, and its negative-m reference. Their weights
are 1/2,1,1/2. The exact registered signed-mode inventory verifies this, without
discarding off-center frequency contributions. The two m=1 parents each
acquire -1 in their reality partners, so their product has positive reality
sign, just as for m=2; the even-m reference also has positive sign. Both
histories use identical normalized scalar pulses and width96. Apply the
pointwise ratio to each signed triple and its conjugate and then integrate.
The extra factor 1/2 comes solely from Re[G_H exp(iy)] =
2 Re[(G_H/2) exp(iy)].

Consequently a disk |G_H-g_H|<=e_H transfers to
|f2-g_H/sqrt(7)|<=e_H/sqrt(7), preserving the type of error statement:
empirical errors remain empirical; a rigorous continuum enclosure transfers
as a rigorous enclosure. A nonzero sampled kernel or an angular factor alone
does not prove nonzero G_H. No AH2 certificate presently supplied by this
document establishes |G_H|>0.

## 2. A regular point on the registered grid cannot be hidden by cross terms

Differentiate the EXACT phase polynomial:

    Fy = 2 Re[i f2 exp(iy) - i f12 exp(i(x-y))
                                      - 2i f122 exp(i(x-2y))].

For x_j=2 pi j/16 and y_k=2 pi k/16, discrete Fourier orthogonality gives

    (1/256) sum_(j,k) Fy(x_j,y_k)^2
        = 2 (|f2|^2 + |f12|^2 + 4 |f122|^2).

Proof: the derivative has Fourier modes plus/minus (0,1),(1,-1),(1,-2).
On the 16x16 grid these six modes are distinct modulo16. No sum of two of
them is zero modulo16 except an opposite pair. Each opposite pair contributes
twice the squared modulus of its complex derivative coefficient. The
constant c0 and f1 have zero y derivative.

In particular, max_grid |Fy| >= sqrt(2)|f2|. Therefore a rigorous nonzero
AH2 coefficient proves existence of a regular grid point even if the cross
terms have not been measured: different harmonics cannot cancel Fy on the
entire registered grid. This does NOT identify the lexicographically first
certified point, determine a usable continuation rectangle, or justify
discarding either cross coefficient. Their enclosures are still needed for
point certification or an equivalent direct certified evaluation of Fy.
The prescribed lexicographic certification search remains unchanged.

## 3. A quantitative sufficient certificate for a registered finite step

Suppose at a selected grid point (x0,y0) an exact continuum enclosure certifies
|Fy(x0,y0)|>=d>0 and its sign. Let U1,U2,U12,U122 be valid upper bounds for
|f1|,|f2|,|f12|,|f122|. Set

    L = 2(U1+U12+U122),
    A = 2(U12+2 U122),
    B = 2(U2+U12+4 U122).

Then |Fx|<=L, |Fxy|<=A, |Fyy|<=B globally. For a preregistered positive step
h and r>0, if

    m = d-A h-B r > 0,       L h < m r,                 (1)

there is a unique smooth function y(x), x0<=x<=x0+h,
with y(x0)=y0, |y(x)-y0|<r and

    F(x,y(x)) = F(x0,y0),    |Fy(x,y(x))|>=m.

Proof: use a continuous lift of the torus rectangle to R^2. The mean-value
bound |Fy(x,y)-Fy(x0,y0)|<=A h+B r keeps its sign throughout the rectangle.
The change at its horizontal center satisfies
|F(x,y0)-F(x0,y0)|<=L h. The vertical changes to y0+r and y0-r each have
magnitude at least m r, with opposite directions. By (1) these two boundary
values strictly bracket F(x0,y0), for every x in the whole interval.
Intermediate value and strict vertical monotonicity give one root per x;
the implicit-function theorem makes these roots one smooth graph. At x0
uniqueness forces y(x0)=y0. Finally y'=-Fx/Fy, hence |y'|<=L/m.

If B>0, a useful purely sufficient choice is

    d-A h>0,   (d-A h)^2 > 4 B L h,
    r=(d-A h)/(2B),   m=(d-A h)/2.                    (2)

This is obtained by maximizing r(d-A h-B r). It is a convenient certificate,
not a necessary physical condition or a new allowed-step rule. If (2)
fails, tighter interval bounds or the originally allowed validated
continuation method may still succeed. The registered h list is tried in
its original order; failure of a sufficient test alone must not be called
proof that no exact root exists. A continuation rectangle that crosses
0 or2pi is treated on its lift, without changing the physical phase.

The exact second history may be frozen as the UNIQUE root of
F(x0+h,y)=F(x0,y0) in the certified isolating interval. Its numerical midpoint
is not the exact root: its phase-radius error and the implied |delta F|
must be propagated into the independent confirmation. The function F is the
fixed exact GR absorption functional, not a fitted surrogate. If its
coefficients have only empirical uncertainties, (1) is only a conditional
test and cannot be recorded as the required rigorous root certificate.

For a frozen root interval |y-y_mid|<=eta and exact x, the phase
representation also gives the deterministic input-rounding contribution

    |F(x,y_mid)-F(x,y)| <= 2(U2+U12+2 U122) eta.

This is additional to errors in the independent numerical confirmation;
there is no permission to replace the physical root by its midpoint for free.

## 3a. Difference errors can exploit exact common coefficients

Let h_j be (1,0),(0,1),(1,-1),(1,-2). If the SAME exact continuum
coefficients satisfy |f_j-fhat_j|<=epsilon_j, then for two fixed phases
p and p', define D=F(p')-F(p) and its approximation Dhat using fhat. Exactly,

    |D-Dhat| <= 2 sum_j epsilon_j |exp(i h_j.p')-exp(i h_j.p)|
              = 4 sum_j epsilon_j |sin(h_j.(p'-p)/2)|.       (6)

Proof: subtract the two expressions with the same coefficient errors,
cancel the identical c0, and apply the triangle inequality separately to
each harmonic. Every epsilon_j must first include its participating cyclic,
repeated-parent and tail errors in absolute value; (6) subsequently uses
only the known phase correlation. This bound is often sharper at a small
registered displacement than summing two independent total-A3 uncertainties.
It is rigorous only when the coefficient disks are rigorous. If two
independent computations have unrelated errors, their errors cannot be
identified with a common coefficient error to claim the improvement.
Uncertain phases require separate interval or derivative bounds, including
the root-isolation width above. This is an error propagation identity,
not a new definition of equal physical absorption or a looser tolerance.

## 4. Why qualitative arguments do not certify the frozen finite-step search

Nonzero four-mode support is not by itself a proof that Fy is nonzero: the
formal case f2=f12=f122=0 has Fy=0 identically. This is a warning about a
proposed deduction, not an assertion that GR realizes that case.

Even a rigorously regular point does not guarantee success of one of the
frozen steps. For example F(x,y)=K sin(x)+sin(y) is in the allowed phase
polynomial form. Its first grid point (0,0) has Fy=1. If
K>1/sin(pi/4096), then at every listed h in [pi/4096,pi/8],
K sin(h)>1. No y at that endpoint has F(h,y)=F(0,0).
This exact functional example is not a physical GR counterexample. It
disproves use of the implicit-function theorem alone to waive the finite
registered displacement validation. No change to that list is made.

## 5. Exact phase structure of the measured second-order outgoing modes

Let N_lm(x,y)=B(J(x,y),J(x,y))_lm be the physical second-order news coefficient
on the full real time axis, with the original convention for B (mixed inputs
enter as 2B). The nominal references have m=-4,-2 and phase factors exp(ix),
exp(iy); their positive-m reality partners have exp(-ix),exp(-iy).
Magnetic addition, including every registered input component, gives exactly

    N_44(x,y) = U0 + exp(-iy) U1 + exp(-2iy) U2,
    N_42(x,y) = V0 + exp(-ix) V1 + exp(i(y-x)) V2.       (3)

All U and V are actual phase-independent, time-dependent Einstein-news
waveforms, including their continuum tails. In N44 the allowed parent
magnetic pairs are (2,2), from fixed ell2 parents and/or the positive-m2
reference. In N42 they are (1,1) from fixed ell2 parents and (4,-2), from
the positive-m4 reference and negative-m2 parents or reference. There is no
input m=0 or m=3; thus (4,0) and (3,-1) cannot occur. These exhaust pairs
with sum4 or2. Projection to output ell4 and electric parity may eliminate
an individual coefficient but cannot add another phase power.

For example, U1 contains the full mixed term twice, with no additional
symmetry factor; U2 contains the single self term once. This argument uses
neither a central-frequency selection nor a linear outgoing waveform as
a proxy for second-order news. In particular N44 is independent of x,
despite the variable m=-4 incoming reference: that reference has no partner
with m=0. A horizontal equal-F segment therefore requires the N42 test.

For z=exp(-iy), t=exp(-ix), a second point denoted by primes satisfies

    delta N44 = (z'-z)[U1+(z'+z)U2],
    delta N42 = (t'-t)V1 + (t' conjugate(z')-t conjugate(z))V2.  (4)

These formulas retain both reference-reference and parent-reference
interactions. Distinct input invariant signatures establish non-isometry
of the inputs; they do not prove either expression in (4) is nonzero.

## 6. A physical waveform lower certificate from fixed test waveforms

Use the real-pair inner product on a positive-m output coefficient,

    <a,b>_pair = 2 Re integral conjugate(a(u)) b(u) du,
    ||a||_pair^2 = 2 integral |a(u)|^2 du.

If a fixed physical test coefficient q has ||q||_pair<=Q with Q>0 and a certified
estimate of its ACTUAL second-order waveform difference pairing satisfies
|<q,delta N_lm>_pair - v|<=e, then Cauchy--Schwarz yields

    ||delta N_lm||_pair >= max(0,|v|-e)/Q.             (5)

The total real news norm is at least this mode-pair norm by angular
orthogonality. Formula (5) may use a compact test waveform; omitted output
times outside its support then contribute exactly zero to the pairing.
Its value still requires the actual Einstein response in (4), with the
errors of every participating coefficient propagated before cancellation.
When q is a linear reflected unit-real-pair input, passivity gives Q<=1;
there is no assumption that its overlap with the desired output is nonzero.

For a compact-support approximate difference with numerical norm uncertainty
u_wave, a sufficient >10u_wave test is (|v|-e)/Q>10u_wave, provided e is a
justified pairing error and u_wave is separately justified in the stated
norm. A rigorous lower bound does not turn an empirical u_wave into a
rigorous error certificate. Equations (3)--(5) can reduce required output
calculations, but none licenses reporting a nonzero physical waveform
without its data, normalization, tail and absolute-error evidence.

## 7. Current scientific boundary and reproducibility

The magnetic transfer and discrete regular-grid identity are exact results.
They connect an existing physical campaign to a missing D2 proof ingredient
without loosening the admissible response class. Present AH2 finite-core
data and the broad single-frequency Arb enclosure do not yet certify
nonzero exact G_H. Cross coefficients in ell(2,4,4) and (4,4,4) must be
controlled with their own physical source/estimates; an ell(2,2,4) majorant
is not automatically valid for them. No selected histories or actual
outgoing difference are supplied here.

The executable symbolic audit is src/p5_d2_theory_audit.py. It checks exact
Wigner ratios, the registered signed f2 triple weights, discrete Fourier
orthogonality, derivative bounds and output magnetic inventory. Its output
is explicitly mathematical bookkeeping, never synthetic GR evidence.
