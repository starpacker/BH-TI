# Real packet kernel certification: exact integral reductions

Status: proved quadrature and endpoint reductions for the physical real
frequency problem. These formulas do not certify an executed kernel or
packet coefficient. The broad actual interval result retained in
data/raw/p5/D2_certified_kernel/attempt4 still contains zero.

The purpose is to replace unnecessarily large range-integral bounds in
that calculation, with no alteration of the physical source or response
class. Exact horizon and infinity source identities are required channel
by channel. The approved224/242/422 identities are not automatically
certificates for the missing244/444 D2 cross sectors.

## 1. Finite radial integral: a validated Gauss remainder

Let g be the actual overlap integrand, holomorphic on a complex disk
|r-c|<=R and satisfying |g|<=M there. Consider [c-h,c+h], 0<h<R.
An n-node Gauss--Legendre rule Q_n has positive weights summing to2h
and integrates the Taylor polynomial of degree2n-1 exactly. Cauchy's
coefficient bound gives on that real interval

    |g-T_(2n-1)| <= M (h/R)^(2n)/(1-h/R).

Consequently

    |integral g dr - Q_n(g)|
        <= 4h M (h/R)^(2n)/(1-h/R).                  (1)

Proof: separately bound the integral and weighted node sum of the
Taylor remainder. Each has total measure2h. This is not an empirical
quadrature difference. Interval nodes/weights and interval field values
contribute their own evaluated ball widths in addition to (1).

The analytic disk must exclude all actual Zerilli/source spatial poles,
the horizon and chosen logarithm cuts. A validated Taylor solution and
an ODE/Cauchy majorant must enclose its fields on the FULL disk, not just
the real panel. Physical real-frequency parameters may themselves lie
in real intervals; every bound must be uniform in those intervals.

There is an important reality issue. On the real radial line an
output factor may be conjugate(n_w(r)). Its holomorphic extension is
n_w^sharp(z)=conjugate(n_w(conjugate(z))), with conjugated Taylor
coefficients. Literal conjugation of n_w(z) at complex z is
antiholomorphic and cannot be used in the premise of (1). For real w,
real coefficients of the original equation identify this extension
with the correctly signed-frequency canonical solution. No off-real
frequency conjugation identity is being assumed.

## 2. Horizon overlap: integrate the real oscillatory phase exactly

Let y=r-2, x=r+2 log(r/2-1)=2+y+2log(y/2). For canonical ingoing
fields write h_j=e^(-i omega_j x)n_j(y), where n_j is the analytic
EF-stripped Frobenius solution. Let u+v+w=0 be exact signed real
frequency closure. In the output associated with signed target w,
the real-line output factor is h_(-w)=e^(iwx)n_w^sharp.

Suppose the pinned complete-source horizon identity proves its
EF-stripped parent source is y A(y), with A analytic on |y|<R0.
Including the radial Green measure dr/f, f=y/(2+y), the overlap is

    integral_0^eps e^(2iwx) (2+y)n_w^sharp(y) A(y) dy
      = c_w integral_0^eps y^(4iw) F(y) dy,
    c_w = exp(4iw) 2^(-4iw),
    F(y)=(2+y)n_w^sharp(y) A(y) exp(2iwy).

For real w, |c_w|=|y^(4iw)|=1 on y>0. Choose eps<R<R0 and prove
|F|<=M on |y|=R. If F(y)=sum f_k y^k, retaining k=0,...,N-1 yields

    integral_0^eps = c_w sum_(k<N)
            f_k eps^(k+1+4iw)/(k+1+4iw) + E_N,
    |E_N| <= M eps (eps/R)^N / [(N+1)(1-eps/R)].      (2)

Proof: Cauchy gives |f_k|<=M/R^k and
|k+1+4iw|>=k+1. Integrate each monomial; absolute summability
justifies interchange with the improper integral. Bound the omitted
geometric tail by replacing k+1 by N+1. The constant and complex
power are evaluated with the same real-positive y logarithm.

This retains oscillatory cancellations in the evaluated finite sum;
the remainder is absolute and positive. It improves on bounding the
entire endpoint by eps times a large source range. Coefficient balls,
normalization and source reconstruction errors remain charged. If the
source identity has not been proved or contains additional endpoint
terms, those terms must be included explicitly; (2) cannot erase them.

## 3. Infinity: all signed sectors on the real axis

For real frequencies expand each canonical wave into both Jost signs,
retaining its actual independently certified connection amplitudes.
Three wave factors generate eight sign sectors. By exact closure the
phase rates belong to0,plus/minus2u,plus/minus2v,plus/minus2w.
All eight coefficients and remainders must be retained before any
cancellation. Some rates may coincide; that is not permission to drop
or multiply their source coefficients incorrectly.

Use the phase psi(r)=r+2log(r/2) when evaluating the following moments.
If a wave was represented using x(r), convert its amplitude by the
analytic factor (1-2/r)^(2i omega) with the corresponding sign; the
factor's Taylor and remainder belong to the amplitude bounds. Merely
replacing x by psi would change the physical field.

After a VALIDATED amplitude/source Laurent expansion, its polynomial
sectors reduce to moments, for n>=2,

    I_n(tau,R)=integral_R^infinity r^(-n) exp(i tau r)
                                            (r/2)^(2i tau) dr.

For real nonzero tau these equal

    2^(-2i tau) (-i tau)^(n-1-2i tau)
                     Gamma(1-n+2i tau,-i tau R).     (3)

The branches are the limits from beta=eta-i tau, eta>0, eta->0.
Proof: insert exp(-eta r), substitute beta r in the incomplete-gamma
integral, then use dominated convergence; the original real integral
is absolutely integrable for n>=2. The principal beta limits lie on
the appropriate signed imaginary ray. There is no need for all
sectors to damp on one common upper complex-radial ray.

For exact tau=0, I_n=R^(1-n)/(n-1). For every real tau,

    |I_n|<=R^(1-n)/(n-1),
    I_(n+1)=[R^(-n) exp(i tau R)(R/2)^(2i tau)
                                            +i tau I_n]/(n-2i tau). (4)

The bound follows by absolute integration, and the recurrence by
integrating the derivative of r^(-n)exp(i tau r)(r/2)^(2i tau).
Its denominator never vanishes for real tau,n>=2. Validated evaluation
near tau=0 may use the absolute bound if gamma-function arithmetic
loses precision. Exactly vanishing rates must be identified from
their signed-frequency algebra, rather than treating a rounded sum
as a nonzero phase.

If the actual total integrand minus its Laurent-sector approximant
has a uniform absolute bound E r^(-p), p>1, its uncomputed integral
is at most E R^(1-p)/(p-1). Here E must include rational-source
Cauchy remainders, Jost residual/Volterra remainders, connection
amplitude errors and their cross products. All those quantities must
be established from the actual source/linear equations. A fitted
asymptotic polynomial without a residual bound is insufficient.

## 4. Remaining proof-to-experiment bridge

Equations(1)--(4) provide controlled replacements for the three broad
parts of the existing point-kernel enclosure. To certify a D2 packet
coefficient one must still execute them uniformly on physical frequency
boxes, perform validated frequency quadrature, and add the compact
input's hard/soft spectral complement with actual angular sectors.
Nonzero K at one real frequency would not by itself prove a nonzero
fixed-width packet integral or nonzero registered phase derivative.

These reductions use the complete physical Einstein source and
canonical real scattering. They do not invoke the pole-only identity
Fplus=C h4 away from the exact QNM pole, change past-horizon data,
or introduce an unknown-response norm prior to make an obstruction.
