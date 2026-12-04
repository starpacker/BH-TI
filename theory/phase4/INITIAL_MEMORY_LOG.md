# Actual incoming source memory and logarithmic initial-data representation

This note separates an exact source identity, a finite incoming initial-series
calculation, and still-unproved control of full retarded corner data. It is
not a new response class, a claim of physical information loss, or a P4.5 result.

## Exact full-source soft identity

Let the known incoming primitive be chi, with physical master phi=chi_v and
E-news n=g_l chi_vv. In a pure incoming infinity sector, the original radial
master derivative is +phi_v at leading order. For each complete angular
ordering, take EVERY coefficient of r^-2 in the exact time-source inventory.
Let P(u,v) be the numerator of its one retarded output primitive, after
substituting these incoming leading derivatives. Exact rational calculation
of the entire source gives

    P(u,-u)=c u^4,
    c224=2/9, c242=c422=15.

Consequently P-c u^2 v^2 is exactly divisible by u+v. The primitive part of
S2 is therefore c times the causal primitive of chi1_vv chi2_vv plus local
compact terms. Restoring the original scalar angular factor once,

    S_infinity=angular_factor*c*integral chi1_vv chi2_vv dv.       (1)

This generally does NOT vanish, even though each incoming physical news
has zero DC. The result uses the actual published source, not a toy model.
For the signed complex packets the integral is bilinear without an extra
conjugation; reality partners are handled by the physical angular rules.
No integral is set to zero merely because its carriers do not sum to zero.

Executable exact audit: src/p4_initial_soft_audit.py; raw JSON/log:
data/raw/p4/initial_soft_audit.*. It verifies all three complete orderings
and records the exact numerator quotients and source inventory hash.

## What the finite incoming hierarchy requires

For an incoming particular expansion Phi_in=sum Q_n(v)/r^n with Q0=0,
the leading late-time coefficient obeys Q1'=-S_infinity/2. Higher leading
polynomial coefficients follow the original radial recursion. Setting
L=l(l+1) and z=v/r, their FINITE leading sum through n=l is

    F_l(z)=S_infinity/L * [P_l(1-z)-1].                         (2)

The audit checks the recurrence exactly for l=2 and4. These even modes obey
F_l(2)=0 and F_l'(2)=S_infinity/2. At fixed outgoing u,

    v=u+2r+4log(r/2-1), q=1/r.

Substituting into (2) produces a q log q term. Its radial derivative has

    W=partial_q Phi_in=A log q + finite terms,
    A=-4F_l'(2)=-2 S_infinity.                              (3)

A finite incoming initializer must retain this known term. In particular,
using only order3 for the l4 quadratic leading hierarchy does not even
supply the complete cancellation F_4(2)=0: at least order4 is needed.
The parent linear initializers have a different late polynomial degree;
(3) is not an extra freely adjustable linear incoming wave.

Equations (2)-(3) describe this finite asymptotic initializer exactly. They
do NOT prove that its remainder is uniform in the simultaneous corner
limit v~2r, or certify the exact full-GR retarded corner coefficient. The
full incoming initial data, possible further polyhomogeneous terms, source
primitive constants and initial outgoing precursor must still be bounded
or independently qualified. Finite series/corner/refinement checks cannot
be silently replaced by the assumption that all W are bounded at scri.
The exact source identity (1) is independent of that remaining obligation.

## Preserve a known static logarithm analytically

For any known, fixed A in the initial representation write

    W=A log(q/qR)+Z,
    Phi=Phi_R-integral_q^qR Z dz + A[qR-q+q log(q/qR)],
    qR=1/R.                                                (4)

The bracket tends to qR at scri and vanishes at the worldtube. It is not
dropped. The exact equation for the finite stored variable Z is

    Z_u=-(f q^2/2)Z_q-(q-3q^2)Z+(U_l/(2q^2))Phi+S/(2f q^2)
          +A[-f q/2-(q-3q^2)log(q/qR)].                     (5)

The extra bracket has zero limit at q=0. The regular scaled physical
radial derivative q^2W also has a zero limit there, while W itself need
not be finite. At the worldtube log(q/qR)=0, so its matching formula is
unchanged. Since A is static, Phi_u=Pi_R-integral Z_u; physical news
retains its true leading coefficient. This is exact analytic subtraction,
not deleting a source or changing a physical boundary condition.

The implementation precomputes the analytic counter profile and RHS.
A nonzero complex-A manufactured solution checks the full source equation,
scri contribution, and finite physical q^2W. Its error agrees with the
ordinary manufactured convergence; see characteristic_memory_green.log.
The matched operator must sample the physical q^2W including the logarithm.

For physical nonlinear production A must be derived from the source and
controlled initial data. It is not an independent response, fit parameter
or optional change of theory. Current source-free linear qualification
rejects a free nonzero A. No nonlinear physical production or full corner
certificate is asserted by adding the counter API.
