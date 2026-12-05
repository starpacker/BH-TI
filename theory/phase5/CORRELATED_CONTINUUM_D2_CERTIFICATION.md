# Certified continuum convolution for the four registered D2 harmonics

This is a numerical proof construction for the fixed physical forward map.
It introduces neither an admissible response class nor a frequency cutoff.
The complete exchange-summed `SourceEEE.jl`, canonical zero-past fields,
physical real partners, all three cyclic terms, and all signed exterior
sectors remain in the calculation. The coefficient normalization and exact
signed-history inventory are those of `D2_CUBIC_PHASE_STRUCTURE.md` and
`D2_REGULAR_CURVE_AND_OUTPUT.md`.

## 1. Fixed physical normalization and a complete decomposition

For the scalar spectral news of each physical real packet, the normalization
is `2 integral |n_lm|^2 du=1`. Define `K=C1+C2+C3` with the approved distinct
mixed-source convention, including its repeated-history polarization factors.
Then the complex phase amplitude is

    Gamma = integral_R2 K(w1,w2,-w1-w2)
              Jhat1(w1) Jhat2(w2) Jhat3(-w1-w2) dw1 dw2 /(16 pi^3).

For the fixed width96 histories, the four exact coefficients are

    f1 = [Gamma_A01_XYZ + Gamma_A01_XXZ/2 + Gamma_A01_YYZ/2]/2,
    f2 = [Gamma_AH2_XYZ + Gamma_AH2_XXZ/2 + Gamma_AH2_YYZ/2]/sqrt(7),
    f12 = [Gamma_(.15,-.50,.64) + Gamma_(.35,-.50,.64)]/2,
    f122 = Gamma_(-.50,.64,.64)/4.

The last two coefficients are enclosed by complex disks centered at zero.
This is an uncertainty enclosure, not a claim that a physical coefficient
vanishes. The Wigner transfer in f2 applies pointwise to every cyclic term
and survives the full convolution, including repeated parents.

The main XYZ plane is divided into a finite parent rectangle and its exact
complement. The rectangle consists of all 35 by35 parent cells with indices
-17 through17, Fourier coordinate centers j*pi/8 and half-width pi/16.
Their interiors are disjoint; their boundaries have measure zero. Selection
of a subset for expensive complex integration changes only numerical work.
Every remaining cell contributes its rigorously computed complete-source
kernel modulus times its actual packet spectral L1 mass. Their positive sum
is recorded. The separate nonparent/repeated-history certificates account
for the whole complement, including frequency zero and infinity. No missing
integral is assigned zero. Failed integrations retain their original bound.

## 2. Bivariate frequency models

On the actual real cell, write w1=c1+H*x, w2=c2+H*y, w3=-w1-w2 with
|x|,|y|<=1. A model P(x,y)+e(x,y) means |e|<=E uniformly on that square.
All retained polynomial coefficients are complex Arb balls. At degree D,
encode x^p*y^q by z^((p+q)*(2D+1)+p). Products have p<=2D and cannot carry
between the encoded indices. Native univariate truncation therefore removes
exactly the unwanted total degrees. The sum of the moduli of all removed
coefficients is added to E. Product errors use

    E(PQ) <= ||P||_1 E_Q + ||Q||_1 E_P + E_P E_Q + discarded_l1.

Affine reciprocals and exponentials have explicit geometric/exponential
Taylor remainder bounds; nonlinear inverses require an actual norm<1
certificate. Integration retains exact even monomial moments
`4/((p+1)(q+1))`; the error is at most4E. This representation preserves the
same two physical frequency parameters throughout source coefficients,
canonical fields, scattering normalization, phases, and all cyclic terms.

Normalized canonical fields use independently certified local analytic
frequency disks. The complex Ain divisor is excluded from zero on each
actual normalization disk by a computed enclosure. The real flux identity
is used only on the real physical square, never as a complex identity.
Stored one-dimensional frequency polynomials retain their coefficient balls
and their explicit analytic remainders when composed with x,y. A cache key
contains the exact binary midpoint and radius of every parameter coefficient,
the numerical degree and precision; it cannot identify unequal balls merely
because their printed decimal values look alike.

## 3. Finite and horizon radial integrals

The body [17/8,128] uses Gauss12 on154 panels with canonical frequency
models at its nodes. A complex radial disk of radius Rg about a panel center
bounds the complete normalized source integrand by M. If h is the panel
length and q=h/(2Rg)<1, exactness through degree23 and positive Gauss weights
give the sufficient error

    2 h M q^24/(1-q).

This charges both the integral and quadrature Taylor tails. It is added
positively, before the actual cyclic prefactor. A real flux modulus<=1 may
bound that prefactor's reflection factor on the real square.

Near the horizon the exact regular full-source basis is (n,zeta), with
`zeta=(n_r-a_H*n)/f`. The Frobenius identity c1=a_H*c0 is removed algebraically
before dividing by f, preserving the physical regularity. Canonical series
and their radial/frequency remainder bounds supply Gauss12 models on a
geometric partition from epsilon=1/4096 to1/8 in y=r-2. The interval
0<=y<=epsilon is bounded by the actual regular full source and normalized
field moduli and charged positively. Its phase has modulus one for real
frequencies. It is not discarded. The code enforces that this horizon
partition joins the body exactly at r=17/8.

## 4. Eight exterior sectors and correlated tortoise moments

At r>=R, each normalized real-frequency canonical field is the sum of two
signed Jost waves with the actual amplitudes (1,S). The conjugate target has
(1,conjugate(S)) and base frequency -w_target. Thus each cyclic integral
contains eight sectors. The signed phase rate tau is an exact integer linear
combination of w1,w2; the two structural tau=0 sectors are retained.

For a signed frequency nu, the finite asymptotic wave is

    exp(i nu rstar) P_N(1/r),
    physical derivative = exp(i nu rstar)
        [i nu P_N/f - z^2 P_N'(z)],  z=1/r.

The three phases multiply to exp(i tau rstar) exactly. Clearing the derivative
f denominators once leaves the complete rational source amplitude, expanded
in z. The exact full source matrix has radial degree gap at least2. All
retained terms are integrated against

    I_n^star(tau,R) = integral_R^infinity r^(-n) exp(i tau rstar(r)) dr.

The source Laurent tail is charged by a Cauchy bound on |z|=1/32. The signed
Jost wave truncation is charged by the actual outgoing Volterra residual and
a telescoping product bound using the full-source radial L1 matrices. Every
sector's physical scattering amplitude has real-frequency modulus<=1, so
these positive errors remain valid without a complex scattering assumption.

For moment computation, set psi=r+2log(r/2), fR=1-2/R, and factor
`J_n^star=exp(-i tau rstar(R))*I_n^star`. On the positive-ray contour
r=R+exp(i*pi/4)*s, an outer frequency disk with real lower bound a and
imaginary upper bound b gives

    kappa_star = a/sqrt(2) - b*(1/sqrt(2)+2/(R-2)) >0,
    |J_n^star| <= R^(-n)/kappa_star.

The analogous psi bound replaces R-2 by R. The finite-contour rotation is
valid by analytic continuation of the scalar moment; it imposes no extra
physical Jost condition. Negative real tau is recovered by real conjugation.
For tau identically zero the elementary exact integral R^(1-n)/(n-1) is used.

The seed psi moment uses the complete incomplete-gamma expression. Subsequent
moments follow the exact factored recurrence

    J_(n+1)^psi = [R^(-n)+i tau J_n^psi]/(n-2i tau).

To avoid large artificial phase-series cancellation, use the convergent
binomial identity

    J_n^star = fR^(-2i tau) sum_(k>=0) binom(2i tau,k)(-2)^k J_(n+k)^psi.

Only16 terms are computed. On |z|=1/4, the binomial function's modulus is at
most Mbc=exp(2|tau|log2). With q=4/R, the omitted contribution is bounded by

    exp(b*|psi(R)-rstar(R)|) Mbc q^16/(1-q)
        * R^(-n)/kappa_psi.

This error is added to each sampled moment before frequency coefficient
recovery. Minimum384-bit arithmetic controls recurrence wrapping; lower
precision failed trials are retained as loose enclosures, never interpreted
as different physical responses.

A64-point interval DFT samples the factored moment on parameter radius2.
An independent analytic bound M on radius4 charges the alias error for
coefficient d by `M*4^(-d)*2^(-64)/(1-2^(-64))`. If the actual real affine
parameter has modulus T<1, the degree D remainder is
`M*(T/4)^(D+1)/(1-T/4)`. The endpoint phase is restored with its own correlated
Taylor model and charged remainder. No unvalidated finite difference or
variable-order gamma derivative is used.

## 5. Actual packet spectrum and final disk arithmetic

The original time window is compactly supported in[-6,6] in its scaled
coordinate. Its Fourier table contains interval Taylor coefficients. For
a local offset d, the globally real derivative bound M0*6^N gives remainder
`M0*(6|d|)^N/N!`. Thus the actual spectrum
`Jhat=A*width*w^2*F(width*(w-carrier))` is integrated, including all its
sign changes. There is no Gaussian replacement. The correlated complex
integrand is integrated on each full real square with Jacobian H^2 and
normalization1/(16*pi^3).

The sum of integrated parent cells is a complex Arb rectangle. Its midpoint
is enclosed in a disk with the Euclidean norm of its two outward rounded
radii. All uncomputed-parent, failed-parent, nonparent and half-weighted
repeat moduli are then added. The exact factors1/2 and1/sqrt(7) are applied
with their arithmetic uncertainty charged. Cross disks are transferred with
their original radii. This yields four full-continuum coefficient disks.
Input SHA checks, exact cell inventories, saved profile lineage comparisons,
implementation snapshots and positive re-sums make that chain replayable.

These coefficient enclosures can support the registered grid/implicit-curve
proof. They do not alone establish the independently confirmed physical
second-order waveform separation required for the complete Phase5 gate.
