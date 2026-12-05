# B4: physical-data errors and the selected-residue uncertainty

Status: error-transfer identities and conditional sufficient bounds. This is
not a successful real-data inversion or a physical non-identifiability proof.
The five frozen parameters, analytic rectangle, real sampling interval,
continuation sheet and source class are unchanged.

## 1. The actual Schwarzschild divisor and residue map

The approved selected-pole theorem uses the holomorphic object H_a=P_a K,
where the fixed horizon-normalized incoming Jost coefficients give

    P_a(s)=A2(a) A2(-a) A2(s-a) A2(a-s) A4(s) A4(-s).

The selected zero q of A4(s) is simple; every other displayed factor is
nonzero there. The physical target is exactly

    b_a = Res_q B3 = -H_a(q)/D_a,
    D_a = P_a'(q) R4(-q).

The factor R4(-q) is evaluated on the approved sheet, not by an illicit
off-real conjugation. The original theorem proves |P_a'(q)|>3 for every
one of the five specified a. The approved executed linear certificate
`data/raw/p4/actual_conditioning.json` further proves

    |1/R4(-q)| <= 5.039772969487961,
    |1/D_a| < 1.679924323162654.                       (1)

These rounded-up constants improve a previously very loose reflection
conditioning constant without modifying the frozen formula or prediction.
They use only the already approved linear evidence. They are not a fitted
bound on the unknown nonlinear response class.

If |H_a(q)-h_a|<=E_H and the exact known linear factor is used, then the
abstract residue estimate -h_a/D_a has error at most 1.679924323162654 E_H.
This inequality alone does not provide its numerical center: that requires
an actual computed D_a, including phase and error.

If |D_a-d_a|<=e_D and |D_a|>=d_min>0, |d_a|>0, the implementable estimate
-h_a/d_a instead obeys

    |b_a+h_a/d_a| <= E_H/d_min
                       + |h_a| e_D/(|d_a| d_min).    (2)

Proof: add and subtract -h_a/D_a and use the reciprocal difference
identity. Certified linear components do not certify E_H if the latter
was estimated empirically or leaves a physical measurement error unknown.

## 2. What an actual finite packet measures

After the required polarization and reference-phase extraction, a compact
packet mixed contraction has a COMPLEX phase coefficient of the form

    g = (1/(4pi)) integral W(u,v) K(u,v,-u-v) du dv/(2pi)^2.

W is the product of the THREE actual prescribed compact-input news spectra,
with their physical normalization and signed-frequency conventions. The
formula presupposes extraction of this mixed coefficient, not substitution
of the complete history's A3; repeated components must be separated by
the physical polarization experiment or included in its measurement map.

If Z_W=integral W du dv/(2pi)^2 is nonzero, the normalized datum
m=4pi g/Z_W is an average of K, not its value at the carrier. Its exact
point-value error at a chosen closed carrier p0 is bounded by

    |m-K(p0)| <= integral |W(p)| |K(p)-K(p0)| dp / |Z_W|.    (3)

No positive-probability interpretation of the generally complex W is used.
A useful evaluation of (3) splits the frequency domain: on a certified
nonsoft core, derivative/Cauchy bounds can control K(p)-K(p0); the remaining
soft and hard regions require actual full-source complement bounds. Compact
time support does not make those regions empty. A small Z_W worsens the
conditioning. A measured error e_g gives an additional 4pi e_g/|Z_W|,
with separate normalization errors if Z_W is approximated.

This is the step still missing from the B4 physical evidence: stationary
real-frequency values cannot simply be relabeled as finite-packet data.
When frequencies are varied on the one-dimensional line u=a,v=s-a, a finite
packet generally also samples transverse u variations. They must enter (3),
not be discarded by treating the packet as exactly fixed-u data.

If a noncompact ideal envelope is replaced by compact zero-DC input, its
physical replacement and time-window errors must be bounded in the same
forward measurement map. For the registered Packet construction the input
is already exactly compact and zero-DC; this fact does not eliminate output
time truncation, frequency averaging or source/solver errors. Any missing
component remains unknown, rather than being assigned zero.

## 3. From physical data to H data before continuation

At a real sample s_j, suppose a measurement procedure has actually produced
an estimate k_j of K(a,s_j-a,-s_j), with a complete absolute error e_Kj.
This e_Kj must include the finite-packet correction (3), time/DC leakage,
measurement and numerical errors in their justified categories. If the
independent linear divisor satisfies |P_j-p_j|<=e_Pj, then for nominal
h_j=p_j k_j,

    |H(s_j)-h_j| <= (|p_j|+e_Pj)e_Kj + e_Pj |k_j|.     (4)

This follows by writing P(K-k_j)+(P-p_j)k_j. An equivalent bound using an
exact P_j is |P_j| e_Kj. No nonlinear complex-frequency value or direct
residue is an input to this transformation.

## 4. The existing continuation scheme's sufficient precision budget

Keep the approved rectangle-to-disk map and registered nodes z_j. Let
B(z) be their finite Blaschke product, and L_j the bounded analytic cardinal
functions already used in src/p4_real_continuation.py. For a nominal
interpolant H0 obeying the same declared norm bound M, a true H with node
errors e_Hj satisfies the approved sufficient bound

    |H(q)-H0(q)| <= 2 M |B(q)|
             + sum_j e_Hj [|L_j(q)|+|B(q)| ||L_j||_infinity].  (5)

This is the same analytic prior and bound, not a new prior fitted to a
target. If the nominal data are incompatible with that prior, this
particular interpolant construction is unavailable and that incompatibility
must remain recorded. A sufficiently small RHS yields a sufficient
reconstruction certificate; a large RHS is NOT a lower bound on the best
achievable inverse error, either for this scheme or for physical GR.

For a common node-error upper bound e_H, write G for the positive sum of
weights in brackets. A sufficient transfer budget for a prescribed residue
uncertainty tau, reserving tau_D for the linear-factor term in (2), is

    1.679924323162654 [2 M |B(q)|+G e_H] + tau_D <= tau.   (6)

If tau_D=0 and the numerator is positive, it suffices to require

    e_H <= [tau/1.679924323162654-2 M |B(q)|]/G.

If that numerator is negative, improving measurement precision alone
cannot make THIS sufficient bound meet tau with those same nodes and prior.
At equality, only exactly zero node errors can meet that bound when tau_D=0.
It does not prove actual mathematical impossibility. The existing actual
17-node diagnostics have G approximately1.37260e13 and the sufficient
zero-noise term2 M|B(q)| approximately167.1236 already at M=100. Therefore
the current conservative certificate has a severe prior/remainder problem
even before adding measured noise or finite-packet uncertainty. Increasing
M after seeing the answer would make this bound larger and would not be a
justification for a physical reconstruction claim.

## 5. Scientific conclusions allowed by these results

The five independent complex-contour versus direct-GR comparisons test the
frozen residue identity. They are valuable even when (5) remains unresolved,
but they are not physical real-frequency inversion measurements. Equations
(1)--(6) identify the remaining measurement and stability components without
introducing direct complex access into the real-data path.

The present failure of a sufficient continuation bound cannot be promoted
to exact non-identifiability. An ambiguity in an ambient bounded-analytic
class is not automatically realized by admissible Schwarzschild responses.
Route O remains BLOCKED. No complete B4 result or P5.4 acceptance follows
until actual finite-packet measurements and their errors have been supplied
and the registered acceptance conditions have been assessed.

Dependencies: theory/IDENTIFIABILITY.tex equations(3)--(4), the approved
research_v9/DATA_TO_RESIDUE.md proof, the approved actual linear conditioning
certificate, src/p4_real_continuation.py and the actual stationary data ledger
results/phase05/B_real_continuation_v1.json. The displayed decimals are
rounded conservatively where used as bounds; G and the diagnostic remainder
are reported only as estimated numerical diagnostics, not interval constants.
