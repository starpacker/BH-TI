# Canonical frequency Taylor fields and certified real frequency profiles

Status: analytical derivation and executable canonical-field certificates.
This document alone certifies neither a packet coefficient nor a Phase5 gate.
Inputs, physical constraints, source and all preregistered thresholds are
unchanged. Numerical analytic disks are local computational devices, not
new physical response-class assumptions.

## 1. Exact outgoing residual before interval evaluation

Write Y=1/(2i omega), lambda=(ell-1)(ell+2)/2, and P_N=sum a_n(Y)r^-n.
The actual Zerilli equation gives

    a_0=1,
    a_n=Y/n [n(n-1)a_(n-1)-2n(n-2)a_(n-2)
                       -sum_(k=2)^(n+1) U_k a_(n+1-k)].

Here U=V/f is the actual rational potential. Each a_n is an exact rational
polynomial in Y. For

    H=f P_N''+f' P_N'+2i omega P_N'-U P_N,

(lambda+3/r)^2 H is an exact polynomial in 1/r. All degrees below N+2
vanish by this recurrence. The implementation checks these as rational
polynomial identities. It never declares a small interval coefficient zero.
Translating the remaining polynomials around Y0 before taking moduli
preserves frequency cancellations. On |omega-w0|<=eta<|w0|,

    |Y-Y0| <= eta/[2 |w0| (|w0|-eta)].

The triangle bound for the translated polynomial is therefore rigorous.

## 2. Analytic canonical outgoing data without a lower-half-plane integral

For real w0 !=0, choose the fixed ray r=R+exp(sign(w0)i pi/4)s,
s>=0, R>3. Every spatial pole remains to its left. Write
mu=|w0|-eta, beta=eta. A sufficient condition for monotone exponential
decay of exp(2i omega[x(t)-x(r)]) for all ordered points on this ray is

    mu/sqrt(2) > beta [1/sqrt(2)+2/(R-2)].

Indeed sign(w0) Im(dx/ds)>=1/sqrt(2) and
|Re(dx/ds)|<=1/sqrt(2)+2/(R-2). The sign of the ray is selected once
from the real center, never from an uncertain complex argument.
Consequently the Volterra kernel has modulus <=1/|omega|<=1/mu.
Since |r(s)|>=R+s/sqrt(2),

    J_U <= sqrt(2)[A_ell/R+1/R^2],
    A_ell=2(2lambda+3)/3+2lambda/3,
    J_H <= sqrt(2) sum_n |b_n| R^(1-n)/[lambda^2(n-1)],

where b_n are the nonzero exact residual coefficients. Here
|lambda+3/r|>=lambda since Re(1/r)>0. Volterra iteration gives

    |m-P_N| <= exp(J_U/mu) J_H/mu = e_n,
    |f m_r-f P_N'| <= J_H+J_U e_n = e_p.

The canonical solution constructed on the ray is analytic in the disk.
For frequencies with Im omega>0 it agrees with the usual decaying outgoing
solution by contour deformation; uniqueness and analytic continuation
therefore identify its real boundary values with the physical outgoing
solution on the original sheet. No pole proportionality identity, complex
flux identity, or off-real conjugation is used. In particular these bounds
concern canonical solutions; they assert nothing about complex zeros of Ain.

## 3. Analytic horizon data

The actual horizon recurrence has denominator
4(2lambda+3)^2 n(n-4i omega). For |omega-w0|<=eta<1/4,
|n-4i omega|>=n-4eta. The same polynomial induction as for real omega
therefore works with denominator factor 1-4eta/(N+1) beyond order N.
The implemented inequality is checked explicitly. Its Cmax bounds
|c_n|R0^n for every omitted n, R0=1/4. The value and radial derivative
remainders at epsilon=1/8 follow by geometric summation.
Frequency Taylor coefficient j of either omitted radial remainder is
bounded by its analytic disk bound times (scale/eta)^j. Its numerical
ball is added before marching.

At the horizon c1=2 UH c0/(1-4i omega) exactly. With
a=2 UH/(1-4i omega) and y=r-2,

    zeta=(n_r-a n)/f
         =(2+y) sum_(j>=1) [(j+1)c_(j+1)-a c_j] y^(j-1).

Thus evaluating zeta on a segment containing y=0 never divides by y.
For a truncation at N the explicit derivative and value remainder is

    (2+Y) Cmax/R0^2 [q^(N-1)((N+1)-Nq)/(1-q)^2
                                + |a| R0 q^N/(1-q)],  q=Y/R0<1.

The last retained term -a c_N y^(N-1) is included.

## 4. Frequency jets, radial remainders and real energy

Set omega=w0+scale*t and keep degree p in t. Coefficients are computed
with native Arb complex power series; multiplication is truncated only
after computing the exact leading coefficients. Use the coefficient
Banach norm sum_j ||Y_j||_2 rho^j, rho=eta/(2 scale)>1, with

    Y=(n,(p_r-sign*i*w0*n)/|w0|),  p_r=f n_r.

On a real radial interval the center oscillator has logarithmic norm
U/(2|w0|). The frequency perturbation changes only the second equation,
by 2 sign*i*(omega-w0)*p_r/f. Since
|p_r|/|w0| <= sqrt(2)||Y||_2, its operator norm is at most
2sqrt(2)|omega-w0|/f. The coefficient error therefore grows by at most

    exp[integral U/(2|w0|) dr +2sqrt(2) scale*rho |delta x|].

The full analytic solution on the eta disk has the same bound with
scale*rho replaced by eta. This bounds its frequency Taylor remainder
on any parameter range |t|<=T<eta/scale by

    B (T scale/eta)^(p+1)/(1-T scale/eta).

Finite coefficient errors do not receive contributions from omitted higher
frequency coefficients: the frequency ODE is triangular. Rounding is
charged as sum_j [2 rad(n_j)+rad(p_j)/|w0|]rho^j at every reset.
The original complex-r Cauchy matrix bound is applied to the coefficient
Banach norm |n|+3|p_r| for each radial Taylor remainder. Converting that
remainder to energy costs 2+1/(3|w0|). Radial analytic disks stay away
from every potential pole; all truncation errors are charged explicitly.

For dense real segments the implementation uses the actual outward
rounded Arb segment, including its tiny extension, in every remainder.
It evaluates the combined radial numerator

    r^2 p_r-a r(r-2)n

before division by (r-2)^2 to enclose zeta. Both the coefficient-error
and analytic-tail factors include this division and the frequency filter.
This avoids destroying a physical horizon cancellation through interval
dependency. It is an exact rearrangement of the complete source basis.

## 5. Real normalization and limits of the certificate

At a real matching radius the canonical Wronskian gives
Ain=(n q-p_r m+2i omega n m)/(2i omega). Its real-frequency interval
enclosure supplies a modulus lower bound. Independently exact flux gives
|Ain|^2-|Aout|^2=1. Hence max(1,computed modulus lower) is valid uniformly
on the requested real interval. It does not assert an inverse or flux
identity on the analytic disk. A later complex inverse requires its own
actual zero-excluding enclosure.

Profiles contain the complete canonical n,zeta real-interval bounds and
their real normalization. They can support continuous kernel modulus
bounds. They do not identify a finite-packet coefficient, justify a zero
cross harmonic, or replace a missing continuum quadrature estimate.
