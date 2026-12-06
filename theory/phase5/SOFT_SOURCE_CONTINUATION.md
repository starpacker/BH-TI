# Complete-source continuation through the output-soft line

This is an exact forward-source reduction and a conditional quantitative
bound. It changes neither the physical Einstein problem nor the inverse
response class. The required source norm has **not** yet been computed;
this reduction alone awards no waveform or Phase5 gate.

## Why the previous positive estimate is broad

The current full115-row soft source bounds take absolute values before
combining source rows, parent basis terms and the parent convolution.
They are rigorous but much larger than the waveform precision target.
The exact four-basis matrix retains those cancellations. Its denominator
inventory for the physical244 and444sources has exactly one factor of
each parent frequency and at most one output primitive:

    M_raw(u,v;r)=sum_ab N_ab(u,v;r)/(u v s^e_ab)
                      phi_i^(a)(u,r) phi_j^(b)(v,r),
    s=u+v, e_ab in{0,1}.

Here the basis entries mean the actual homogeneous field or its physical
radial derivative, as in the approved raw-source construction. The N_ab
include all full-source terms and their exact rational radial dependence.
Here M_raw=S_reg/f is the raw matrix output: it ALREADY includes the
radial factor1/f. No additional1/f is inserted. The common angular factor
is restored once. No basis/source row is removed.

Define the **numerator representation**

    Qred(u,v;r)=u v s M_raw(u,v;r).                      (1)

Each coefficient is N_ab s^(1-e_ab), so(1) has no output-soft pole and
can be evaluated on cells crossing s=0. It is not the physical source
with its primitive deleted: the compensating1/s is retained in the
physical news formula. The raw inverse parent factors are likewise not
discarded; the prescribed incoming news has the exact omega² factors
that compensate them below. This identity is verified against the old
complete source away from the three soft lines.

## Physical normalization and the remaining source bound

Write the compact primitive spectrum amplitude as

    chi_i_hat(w)=A_i W F(W(w-Omega_i))/g_i,
    J_i_hat(w)=w² g_i chi_i_hat(w).

Its overall primitive sign is irrelevant to the product of two parents.
Let n_i,psi_i be the existing phase-stripped unit-incident canonical
fields. Define the signed, complex parent convolution

    Qhat_s(r)=integral Qred(n_i,psi_i,n_j,psi_j;u,s-u,r)
                              chi_i_hat(u) chi_j_hat(s-u) du.   (2)

The full original source pairing and single-B physical prefactor give,
up to the fixed irrelevant unit-modulus phase,

    b_hat(s)=g_L/(8 pi s) integral u_L(s,r)
                                  exp(-i s x(r)) Qhat_s(r) dr. (3)

The factor8pi combines the existing single-B Green factor4 and the
parent Fourier measure2pi. Both parent g_i and the exact normalizations
are already in(2). There is no absorption reference/reflection division
in this single-output formula. The identity between the phase-stripped
and physical fields accounts for exp(-i s x); it has modulus1 on the
real axis, so it does not affect the following bound.

Suppose an independent **actual full-source** calculation proves

    sup_{r>=2} r² |Qhat_s(r)| <= A(s), 0<|s|<=delta<=1/64.   (4)

The reviewed physical estimate
`integral_2^infinity |u_L(s,r)|dr/r²<=32|s|` then implies

    |b_hat(s)| <=(4g_L/pi) A(s).                         (5)

The apparent primitive pole is controlled by the actual target scattering
solution, rather than by setting the numerator or memory to zero. For a
uniform computed A(s)<=A_soft, the entire physical real signed-pair norm
on the soft interval obeys

    ||b_soft||_real_pair <=(4g_L/pi) A_soft sqrt(2delta/pi).  (6)

All parent frequencies, the horizon, infinity and any unavailable
canonical cells must be included in(4), with positive remainder bounds.
The parent convolution must be completed before its modulus is used to
exploit cancellation. A pointwise matrix or radial-node sample alone is
not a certificate of the supremum in(4). Mixed/phase factors and the
remaining physical interactions are applied afterward.

## Exact leading far-source structure

For the normalized physical parent fields, the leading incoming/outgoing
radial derivatives have factors i sigma_i omega_i, withsigma_i=-1,+1.
Substitution into the coefficient ofr^-2 in(1) gives small exact branch
polynomials after combining the full source, before the common angular
factor. On v=-u they are

| Source | (-- ) | (-+) | (+-) | (++) |
|---|---:|---:|---:|---:|
| 244 |6 i u⁴|(21/5)i u⁴|-(21/5)i u⁴|-6 i u⁴|
| 444 |(110/9)i u⁴|0|0|-(110/9)i u⁴|

These are exact algebraic source cancellations, not small numerical
residuals or modeled reflection values. The outgoing branch amplitudes
still carry their actual reflection factors. The nonzero diagonal
coefficients show that no source-level zero was imposed. They do not
prove a nonzero physical memory amplitude: the actual parent convolution,
reflections and radial propagation still determine that amplitude.
Higher radial terms and field remainders remain required before(4) can
be asserted. The exact fullu,v branch polynomials are computed by
`leading_branch_polynomials`; substitutingv=-u is only the displayed
soft-limit inventory, not a uniform finite-band estimate.

Implementation: `src/p5_soft_source_matrix.py`. It authenticates the
published source, original compiler, approved basis transformations,
all four basis components and the pole/radial inventory. Tests compare
the exact old source, evaluate the continued matrix on an output-zero
crossing, and verify the stated exact leading-source polynomials.
