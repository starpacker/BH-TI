# Bounds for the specified compact inputs

These bounds concern the prescribed incident packets. They are not an
analytic norm prior on an unknown scattering response and cannot supply
the missing prior in Experiment B4.

Write f(x)=exp(-x²/2)W(x), where W=1 on |x|≤5 and W=0 on |x|≥6.
The cutoff bounds |W'|≤8 and |W''|≤128 follow from the explicit cutoff
calculation in D2_INPUT_INVARIANTS.md. In particular the latter majorant
256 exp(-2)+64+54 exp(-1) is strictly smaller than 128.

For phi(v)=exp(-i Omega v)f(v/w), integration by parts, real f, and the
vanishing endpoint jets give exactly

    2 int |phi''|² dv = 2/w³ [C2 + 6(Omega w)² C1 + (Omega w)^4 C0],
    Cj = int |f^(j)|² dx.

For an uncut Gaussian these three integrals are sqrt(pi), sqrt(pi)/2,
and 3 sqrt(pi)/4. Let Mk=int_5^infinity x^k exp(-x²)dx. Then
M0=sqrt(pi)erfc(5)/2, M1=exp(-25)/2, and
Mk=[5^(k-1)exp(-25)+(k-1)M_(k-2)]/2. Bounds on the absolute changes are

    err0 = 2 M0,
    err1 = 2(2 M2 + 16 M1 + 64 M0),
    err2 = 2(2 M4 + 32 M3 + 516 M2 + 4128 M1 + 16642 M0).

Indeed outside the core |f'|≤(x+8)exp(-x²/2) and
|f''|≤(x²+16x+129)exp(-x²/2). Adding the uncut Gaussian squared derivatives
and integrating both tails gives these positive majorants. C0≤sqrt(pi)
also holds. The reciprocal square root of the displayed norm encloses A,
the normalization used by Packet. With n=-A phi'', the real signed pair
has 2 int |n|²=1 and physical incoming energy 1/(32pi).

The previously approved dimensionless derivative L1 certificate supplies
Mj≥||f^(j)||1 (the code binds its bytes to the approved baseline). Repeated
integration by parts gives |F(tau)|≤Mj/|tau|^j. For the actual incident
news, Jhat(omega)=A w omega² F(w(omega-Omega)). Thus, for B>|Omega|,
k=0 or 1 and p=1 or 2, a positive upper bound on
int_|omega|≥B |omega^k Jhat(omega)|^p domega is

    min_j 2(A Mj w^(1-j))^p sum_h binom(p(k+2),h)
          |Omega|^(p(k+2)-h) (B-|Omega|)^(h-pj+1)/(pj-h-1),

where pj>p(k+2)+1. This bounds both signs without physically truncating
the input spectrum. In the soft strip |omega|≤r<|Omega|, use

    |F|≤sqrt(2pi)[exp(-w²(|Omega|-r)²/2)+erfc(5/sqrt(2))].

The resulting moment bound is 2(Aw Fmax)^p r^(p(k+2)+1)/(p(k+2)+1).
Exactly Jhat(0)=0, since the compact primitive has zero boundary jets.
No radiative scattering division at omega=0 is used. Real-axis physical
Schwarzschild passivity |R_l|≤1 transfers these input tail bounds to the
reflected modes. It does not certify interpolation or ODE errors inside
the retained frequency band.

For continuum derivative norms, vanishing at both infinities gives
sup|f^(k)|≤||f^(k+1)||1/2, hence ||f^(k)||2≤sqrt(Mk M_(k+1)/2).
Leibniz bounds one complex news derivative by
A sum_(k=0)^3 binom(3,k)|Omega|^(3-k)w^(1/2-k)sqrt(Mk M_(k+1)/2).
Orthogonal signed angular modes are combined in squared norm. Passivity
gives ||X'||2≤||J'||2, and the Sobolev inequality gives
||X||infinity²≤||J||2||J'||2. These continuum bounds enter rigorous tail
propagation. In-band quadrature retains separate empirical errors.

Implementation: src/p5_input_bounds.py, with Arb arithmetic. The native
input Fourier quadrature and cutoff underflow remain separate numerical
errors; these continuum inequalities do not certify that quadrature.
