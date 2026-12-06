# Registered physical polarization and reference-phase extraction

This supplies the exact measurement identity presupposed by
B_FINITE_PACKET_LOCALIZATION.md. It changes no registered input, physical
response class, frozen parameter or acquisition requirement. The current
native B parent-core integrals alone are not measurements of every
polarized full history; their missing acquisition/error components remain
explicit.

Let X,Y,Z be the three actual compact real tensor histories, including
their signed-reality partners, with the registered angular labels
(2,+/-2),(2,+/-2),(4,+/-4). The symmetric polarized third derivative is
Gamma3, with A3[J]=Gamma3[J,J,J]/6. For sigma_i in{+1,-1}, put

    J_sigma=sigma1 X+sigma2 Y+sigma3 Z,
    P3=(1/8) sum_sigma sigma1 sigma2 sigma3 A3[J_sigma].       (1)

Expanding the full cubic gives exactly

    P3=Gamma3[X,Y,Z].                                    (2)

Indeed the mixed term appears with6permutations divided by6; all other
monomials have at least one odd sign exponent after multiplication by
sigma1 sigma2 sigma3 and therefore vanish in the sign sum. This identity
does not require separated frequency supports. It cancels repeated-parent
and all other unwanted cubic terms **after** their full-history response
is included. The histories themselves still contain every permitted
spectral-leakage and cyclic contribution.

The registered eight sign values should be retained. Cubic homogeneity
also predicts A3[-J]=-A3[J], providing a consistency check between opposite
sign histories. This algebraic fact does not imply oddness of the exact
finite-amplitude total absorption.

## Complex phase coefficient from real absorption data

Apply the reference phasegamma by multiplying the prescribed m=-4
coefficient byexp(i gamma) and its reality partner byexp(-i gamma).
This preserves a real physical input and its energy spectrum. Angular
selection allows only magnetic sums(2,2,-4) and its reality partner in
the mixed coefficient, so the approved convention has

    Gamma3[X,Y,Z_gamma]=Re[exp(i gamma) C],
    C=integral K Jhat1 Jhat2 Jhat3 du dv/(16 pi³),
    K=C1+C2+C3.

No cyclic term is determined from C or from a QNM residue. The kernel
formula is the independently computed complete physical source response.
Using(1) separately atgamma=0 andpi/2 gives

    C=P3(0)-i P3(pi/2).                                (3)

Both quadratures are obtained from real full-history absorption. The
reference phase does not replace the exact eight-sign polarization.
The incoming same-angular parent interference remains in each history's
quadratic absorption; sign polarization removes its degree2 contribution
only when extracting the cubic coefficient.

If each full-history cubic value has an absolute error e_sigma,gamma,
with no statistical independence assumed, define

    e_gamma=(1/8) sum_sigma e_sigma,gamma.

Then the complex coefficient error obeys

    |delta C|<=sqrt(e_0²+e_pi/2²)<=e_0+e_pi/2.             (4)

This is positive propagation before cancellation. If one indispensable
full-history error is unknown, (4) does not give a finite certified
measurement error. Small final cancellation residuals cannot replace
the individual errors. The positive interval Z from the existing compact
normalization proof then transfers C to the band average4pi C/Z using
the separate localization and normalization bounds.

## Exact finite-amplitude measurements need a distinct remainder

For an actual experiment with perturbative amplitudeepsilon, write

    A[epsilon J]=epsilon² A2[J]+epsilon³ A3[J]
                    +epsilon^4 A4[J]+higher orders.

The eight-sign functional annihilates every even total degree. Dividing
its measured finite-amplitude value byepsilon³ therefore yields

    P_epsilon=Gamma3[X,Y,Z]+O(epsilon²),                 (5)

provided the original perturbative expansion and the required higher-order
remainder estimate hold. Degree5and higher odd terms generally survive
the sign filter. They are not set to zero by the cubic identity.

The registered Phase5 coefficient-level tests remain third-order tests.
This observation adds no all-order remainder theorem to their gates;
the following bound applies when making a finite-amplitude experimental
acquisition claim in addition to those perturbative computations.

More explicitly, suppose the sign-projected higher-order remainder is
actually bounded byR5 epsilon^5, and each total-absorption measurement has
absolute error eta_sigma,gamma. At one reference quadrature,

    |P_epsilon-Gamma3| <= (sum_sigma eta_sigma,gamma)
                              /(8|epsilon|³)+R5 epsilon².  (6)

Equation(6) is conditional on that independently supplied remainder bound;
this phase supplies no new all-order GR estimate or fitted R5. Reducing
epsilon alone worsens the noise term, so a formal cubic coefficient from
the source solver is not automatically an attainable finite-amplitude
measurement with zero acquisition error. The exact compact zero-DC input
does not eliminate this distinction.

Only after polarization/acquisition errors, full-source spectral and
numerical errors, and the transverse finite-band localization are bounded
may these data enter the registered continuation budget. Failure of that
sufficient budget remains a quantitative limitation, not evidence of
fundamental GR non-identifiability or a reason to relax physical constraints.
