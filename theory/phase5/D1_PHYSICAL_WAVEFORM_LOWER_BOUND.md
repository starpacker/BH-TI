# D1: a physical waveform lower bound from a fixed reference

Status: exact GR response and normalization identities. A rigorous numerical
lower bound requires a corresponding rigorous overlap error bound; an empirical
overlap error produces only an empirical significance statement. P5.6 is not
awarded by this document. Both registered widths64 and96 remain required.

## 1. Physical fields and the measured channel

Use the approved fixed Bondi frame and orthonormal physical STF harmonics.
Let S=X+Y be the entire registered real parent history, containing only
ell2,m=plus/minus2. X and Y retain their amplitudes and coherent spectral
overlap. Let Z be the independent unit-real-pair ell4,m=plus/minus4 reference,
with its frozen phase and exact compact zero-DC construction. Write

    H = B(S,S),       q = R Z.

B is the symmetric quadratic physical Einstein-news response in
N_out[epsilon J]=epsilon R J+epsilon^2 B(J,J)+O(epsilon^3).
There is no additional factor1/2 in this expansion. H is the SAME quadratic
field whether or not the reference is subsequently introduced: no Z-dependent
term belongs to B(S,S).

For a positive-m coefficient h and its reality partner,

    ||h||_pair^2 = 2 integral |h(u)|^2 du,
    (a,b)_pair = 2 Re integral conjugate(a(u)) b(u) du.

These norms have no 1/(32pi) factor. The radiative energy inner product is
(a,b)_rad=(a,b)_pair/(32pi). The registered input satisfies ||Z||_pair=1,
so its incident energy is 1/(32pi), not1. Schwarzschild real-frequency
passivity |R_4|<=1 implies ||q||_pair<=1 exactly.

## 2. Exact channel-to-waveform inequality

Expand the approved balance law

    A3[J] = -2 (RJ,B(J,J))_rad.

In A3[S+Z], isolate the term in which RZ is contracted with B(S,S), denoting
it T3. Since q has only ell4,m=plus/minus4, angular orthogonality gives

    T3 = -2(q,H)_rad = -(q,H_44)_pair/(16pi).

Cauchy--Schwarz and passivity imply

    ||H_44||_pair >= 16pi |T3|.                        (1)

If the exact physical contraction satisfies |T3-t3|<=e3, then

    ||H_44||_pair >= 16pi max(0,|t3|-e3).              (2)

The full norm of H is at least its (4,plus/minus4) pair norm. The bound is
for the quadratic news coefficient, not for the linear outgoing radiation.
For a physical perturbation of amplitude epsilon, its leading waveform
contribution is epsilon^2 H; a finite-amplitude remainder requires separate
control and is not inferred here.

For a finer normalization one may divide the right side of (1) or (2) by
any strictly positive independently valid upper bound Q for ||q||_pair.
Choosing Q=1 is always legitimate here and uses no fitted output quantity.
No optimization of the reference phase is assumed. A zero overlap does not
prove a zero waveform; it only makes this particular lower test inconclusive.

Every cyclic/source/repeated-parent uncertainty entering t3 must be charged
in absolute value before taking its real part or using (2). Certification
of the overlap's type is preserved: empirical sensitivities do not become
a rigorous total-error enclosure under Cauchy--Schwarz.

## 3. Relation to the actual full-history PDE adapter

The native adapter evolves the formal trilinear slots (S,S,Z). Its physical
incoming history for the full-history observable is S+Z, not2S+Z. The formal
mixed quadratic child in output channel3 is

    child3 = 2 B(S,S)_44 = 2 H_44.

Let pn3 be its negative-m reference linear news coefficient. With the exact
real-field convention, pn3=conjugate(q_44). Define the native complex integral

    I3 = integral pn3(u) child3(u) du.

Then (q,H_44)_pair=Re I3 and

    T3 = -Re I3/(16pi),
    ||H_44||_pair >= |Re I3|.                         (3)

The full formal trilinear response is Gamma(S,S,Z); the complete history's
A3 is Gamma(S,S,Z)/2. That final1/2 is a polarization multiplicity, and must
not be inserted again into (3). The other two feedback channels remain
in the full A3. In the source-frequency path the matching channel is the
complete weighted C3 of XYZ+XXZ/2+YYZ/2, with its physical 1/(4pi) conversion.
Its common physical meaning is T3, not the total sum T1+T2+T3.

## 4. A finite observation interval can certify a global nonzero field

For any fixed time interval I, replace q by q_I=1_I q. It obeys
||q_I||_pair<=1 and has zero pairing outside I. Thus the exact finite-window
integral I3,I gives

    ||H_44||_pair >= |Re I3,I|.

An error enclosure for this finite-window overlap therefore proves a global
waveform lower bound without assuming that the unknown late-time waveform
vanishes. The indicator is a Hilbert-space test, not a modified physical
incoming history or a proposed scattering response. Conversely this argument
does not give a full-waveform approximation error outside I, nor establish
the complete full-line A3. If the required numerical norm uncertainty concerns
the full line, its independent tail control is still needed.

This distinction matters for the current PDE output: its last64-time units
are a diagnostic, not an upper bound on all later times. No such tail estimate
is silently inferred from a small final sample.

## 5. What this proves and what remains required

Rotation by pi/2 sends S to -S, so its odd absorption coefficients vanish
exactly. It does not force H=B(S,S) to vanish. A resolved nonzero overlap in
(2) or (3) demonstrates actual quadratic outgoing radiation in this
restricted-control experiment. The proof uses only the fixed physical GR
response and its normalization, with no extra admissible response or source
deformation.

After adding Z, the observable cubic absorption is the full aggregate,
including both feedbacks. Nonzero T3 alone does not imply that aggregate is
nonzero; T1 and T2 can cancel it, as the preserved T1 negative result warns.
The separate registered full-aggregate >10u test, both widths, three-level
resolution and appropriate boundary/initial/precision controls remain binding.
This argument does not claim non-isometry of arbitrary D2 histories,
nonuniqueness of the Einstein operator, or equality of exact finite-amplitude
entropy.

Dependencies: theory/BONDI_DERIVATION.tex;
theory/phase4/PHYSICAL_NORMALIZATION.md; FULL_HISTORY_PDE.md;
FLUX_MATCHING_AND_RESTRICTED_SYMMETRY.md. The supporting actual data are
reported separately in results/phase05/A_full_history_PDE_*_v1.json, with
their finite-window and uncertainty limitations explicitly retained.
