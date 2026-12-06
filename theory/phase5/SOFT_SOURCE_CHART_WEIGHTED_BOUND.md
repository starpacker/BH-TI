# A chart-dependent physical soft-news bound

This refines the conditional source-norm transfer using only the approved
Schwarzschild l=4 forward problem. It does not evaluate the required
source norms or close the waveform error budget by itself.

Let `k=|s|`, `0<k<=delta<=1/64`, `L=20`, `C=29`, and use the same physical
unit-incident target solution as `SOFT_WEIGHTED_RADIAL_BOUND.md`. Its
modulus identity proves

    integral_{V>k²} (V-k²)|u| dx <=4k,  dx=dr/f.       (1)

The full source numerator convolution Qhat_s is the one defined in
`SOFT_SOURCE_CONTINUATION.md`, including both physical compact primitive
spectra and all signed parent frequencies. Suppose separately certified
uniform source envelopes give

    r²|Qhat_s(r)|<=A_h(s),    2<=r<=17/8,
    r²|Qhat_s(r)|<=A_b(s),    17/8<=r<=128,
    r²|Qhat_s(r)|<=A_e(s),    r>=128.                  (2)

Use the regular source representation in the first interval and either
exact representation in the others. These are evaluation charts, not
physical boundaries. None of the intervals in (2) may be omitted.

## The complete finite-body chart stays inside the stronger barrier

The approved lower potential bound is

    V>=f L/(2r²)=10(r-2)/r³.

The derivative of `(r-2)/r³` changes sign only at r=3, where it has a
maximum. Therefore its minimum on `[17/8,128]` is at an endpoint. The
two lower bounds there are exactly

    640/4913, 315/524288.

Both exceed `2delta²<=1/2048`; at the outer endpoint the exact margin
is `59/524288`. Consequently this entire fixed chart has `V>=2k²`
for every frequency in the soft band. This is a property of the original
potential and domain, without an added boundary condition.

Let a(k)<3<b(k) solve `V=2k²`. The proved single-barrier geometry now
places `a<17/8` and `b>128`. In its middle interval,

    f/r² <=4(V-k²)/L.                                (3)

In particular, from (1) and (3), the finite-body contribution alone obeys

    integral_{17/8}^{128} |u Qhat_s| dr
                        <=(16/L) k A_b(s)
                        =(4/5) k A_b(s).             (4)

The physical prefactor `g4/(8pi s)` thus gives

    |b_hat_body(s)| <=g4 A_b(s)/(10pi).               (5)

For this chart the coefficient in (4) is forty times smaller than using
the valid all-radius simplification `32k`. Equation (5) is conditional
on an actual A_b(s), not a numerical error bar obtained from source
samples or a single parent-frequency rectangle.

## Retaining the horizon and infinity with their own source weights

The existing turning-point estimates give

    integral_2^a |u|dr/r² <=64 C k²/L,
    integral_b^infinity |u|dr/r² <=C sqrt(12/L) k.     (6)

The three disjoint middle pieces `[a,17/8]`, `[17/8,128]`, `[128,b]`
share the same positive integral in (1). Set

    A_max(s)=max(A_h(s),A_b(s),A_e(s)).

Applying their respective source bounds before summing, (1), (3) and
(6) prove the full, untruncated estimate

    integral_2^infinity |u Qhat_s|dr
      <=k[(16/L)A_max(s)+(64 C k/L)A_h(s)
                              +C sqrt(12/L)A_e(s)].  (7)

The maximum in (7) is domination of positive terms, not cancellation
between error components. It retains the full horizon and infinity.
For the physical single-B response,

    |b_hat(s)|<=g4/(8pi)[(4/5)A_max(s)
                     +(464/5)k A_h(s)
                     +29 sqrt(3/5) A_e(s)].          (8)

If `A_h,A_b,A_e` are uniform upper bounds over the full signed soft band,
the complete real signed-pair L2 norm is bounded by

    g4/(8pi) sqrt(2delta/pi)
       [(4/5)max(A_h,A_b,A_e)+(464/5)delta A_h
                                    +29 sqrt(3/5)A_e].       (9)

This follows from the same Plancherel convention already used for the
physical single-B real pair. Mixed-history, phase and uncertainty factors
are still applied separately. Taking all three A equal recovers the
earlier l-specific global weighted bound, so (7)–(9) strengthen its
allocation without altering the problem.

The actual three source envelopes in (2) remain to be computed across
the entire parent-frequency line, with all field, radial and Fourier
remainders included. The auxiliary field pilot and its finite-body
numerator estimate are not a parent convolution and cannot be inserted
as A_b. No zero-frequency distribution, ordinary memory contribution or
physical Fourier region is removed. No Phase5 gate is awarded.
