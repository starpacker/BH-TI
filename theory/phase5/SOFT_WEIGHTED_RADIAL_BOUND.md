# A stronger physical soft-news estimate without a logarithm

Scope: the original fixed Schwarzschild even potentials l=2,4 and their
physical horizon-ingoing, unit-incident real-frequency solutions. This is
a forward estimate. No inverse-response norm, zero-memory condition,
physical frequency cutoff or new boundary condition is introduced.

Write k=|omega|, L=l(l+1), f=1-2/r, V=f U. The approved potential proof
gives U>=L/(2r^2), a single maximum, and |u|<=C_l with C_2=17,C_4=29.
The modulus/energy argument in SOFT_OUTPUT_TRANSFER_BOUND.md proves

    integral_{V>k^2} (V-k^2)|u| dx < 4k,       dx=dr/f.          (1)

We use (1) with its actual potential weight instead of first replacing it
by local pointwise windows. This avoids the logarithmic loss of that
earlier, still valid, estimate.

For 0<k<=1/64, V(3)>=L/54>2k^2. The single-barrier geometry therefore
gives exactly two radii a<3<b with V(a)=V(b)=2k^2. Divide the whole
radial half-line into [2,a], [a,b], [b,infinity). These are integration
regions, not physical boundaries or omitted data.

On the middle interval, V>=2k^2 and V>=f L/(2r^2), so

    f/r^2 <= 2V/L <= 4(V-k^2)/L.

It follows directly from (1) that

    integral_a^b |u| dr/r^2 <= 16k/L.                         (2)

The middle interval lies inside the original forbidden interval V>k^2;
the positive integrand in (1) can be restricted to it. No new endpoint
estimate for V=2k^2 is assumed.

On 2<=r<=a<3, the weaker r<=4 estimate suffices:

    V>=L(r-2)/(2r^3)>=L(r-2)/128.

At a this implies a-2<=256k^2/L. Hence the entire horizon region obeys

    integral_2^a |u| dr/r^2 <= C_l(a-2)/4 <=64 C_l k^2/L.      (3)

For r>=3, f>=1/3 gives V>=L/(6r^2). Evaluating this inequality at
b yields b>=sqrt(L/12)/k. The whole outer allowed region, including
infinity and arbitrary oscillations of the physical solution, satisfies

    integral_b^infinity |u| dr/r^2 <=C_l/b
                                      <= C_l sqrt(12/L) k.   (4)

Adding (2)-(4) proves the all-radius estimate

    integral_2^infinity |u| dr/r^2
       <= k[16/L+C_l sqrt(12/L)+64 C_l k/L] <=32k.            (5)

The bracket at k=1/64 is <29.542 for l=2 and <24.714 for l=4;
all constant comparisons are checked with outward Arb arithmetic. They
are consequences of the analytic proof, not a numerical verification of
the differential equation. The estimate holds on both signs of omega by
real-frequency conjugation. The point omega=0 has no effect on the L2
integral; the original physical H1 condition still excludes an additional
zero-supported news distribution. Ordinary memory is not removed.

For every exact complete-source row |c(r)|<=A_c/r^2, (5) gives

    integral |c(r)u(omega,r)| dr <=32 A_c |omega|.            (6)

There are at most v=0,1 retarded output primitives. Dividing (6) by
|omega|^v leaves 32 A_c |omega|^(1-v). Thus both source sectors have a
bounded, rather than logarithmic, physical soft-news envelope.

If the original complete-source convolution certificate has constants
K0_old,K1_old defined with the earlier factor576, the same parent
integrals, all source rows, angular factors and normalization prove

    K0_new=K0_old/18, K1_new=K1_old/18,
    |b_hat(s)| <= K1_new+delta K0_new,  |s|<=delta<=1/64.

The factor32 is a convenient outward simplification for both potentials;
using the l-specific coefficient in (5) is also valid. Plancherel gives
the physical real signed-pair soft norm upper bound

    (K1_new+delta K0_new) sqrt(2 delta/pi).                  (7)

This is the norm of the entire soft contribution. It is not zero, a
model error estimate for a computed soft waveform, or a lower bound on
information loss. All parent frequencies, including soft axes and the
unbounded Fourier tail, must still be included in K0_old,K1_old.
Mixed, phase and observable-aggregation factors are separate. A smaller
upper bound need not meet the original P5.7 precision requirement.
