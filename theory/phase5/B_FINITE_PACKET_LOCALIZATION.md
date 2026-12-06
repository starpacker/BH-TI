# B4 finite-packet normalization and localization contract

This is an input and error-transfer proof, not a successful reconstruction,
new response prior, or obstruction. The original response class, frozen pole,
parameters, real lattice[.800,.818] and widths64/96 remain unchanged.

## Exact normalization of the actually prescribed inputs

Let x=t/W, χ(x)=1 on|x|≤5 andχ=0 on|x|≥6, and

    n_j(t)=-A_j d_t²[exp(-iΩ_jt) exp(-x²/2) χ(x)].

The real signed pair obeys2∫|n_j|²dt=1, with A_j enclosed by the existing
continuum normalization certificate. For exactly closed carriersΣΩ_j=0,

    Z=∫ n_1(t)n_2(t)n_3(t)dt
     =∫ Jhat_1(u)Jhat_2(v)Jhat_3(-u-v)du dv/(2π)².

Z is real: the time integrand at−t is the conjugate at t. For the ideal
Gaussian without χ its exact value is the Gaussian polynomial integral

    Z_G=W A_1 A_2 A_3 ∫exp(-3x²/2)
          ∏_j[Ω_j²+(1-x²)/W²-2iΩ_jx/W]dx.

Odd powers integrate to zero. Even moments obey
I_0=√(π/α), I_(n)=(n-1)I_(n-2)/(2α), α=3/2.
No oscillatory Gaussian approximation is used as the physical input.

The proved cutoff derivative bounds|χ'|≤8 and|χ''|≤128 give, for x≥5,

    |n_j(compact)| ≤ A_j exp(-x²/2) T_j(x),
    T_j=(|Ω_j|+x/W)²+1/W²+16(|Ω_j|+x/W)/W+128/W².

For the uncut news the same bound holds with
P_j=(|Ω_j|+x/W)²+1/W². Therefore

    |Z-Z_G| ≤ 2W A_1 A_2 A_3 ∫_5^∞exp(-αx²)
                            [∏T_j(x)+∏P_j(x)]dx.

All coefficients in these majorants are positive. Tail moments are
M_0=√(π/α)erfc(5√α)/2, M_1=exp(-25α)/(2α),
M_n=[5^(n-1)exp(-25α)+(n-1)M_(n-2)]/(2α).
The resulting Arb enclosure proves Z>0 for all170 registered requests.
It includes continuum normalization and the entire cutoff transition.
Exact zero-DC follows from the compact primitive's endpoint jets.
This does not assert that native Fourier quadrature, floating carrier
rounding or output time truncation has zero error.

## The measured quantity and its complete cyclic content

After the registered phase and eight-sign polarization extraction, the
mixed coefficient is

    Γ=(1/(4π))∫W(u,v)K(u,v,-u-v)du dv/(2π)²,
    W=Jhat_1(u)Jhat_2(v)Jhat_3(-u-v), K=C1+C2+C3.

Define m=4πΓ/Z. This is a generally signed/complex band average, not K at
the carrier. All three actual source cyclics must be retained before
absolute uncertainties are combined. Repeated-parent terms belong to the
full-history measurement and must be included or removed by the exact
registered polarization identity; they are not assumed absent from
compact-input spectra.

If Γ has absolute error e_Γ, normalization by the positive interval Z gives
an ordinary interval/disk propagation. An unknown e_Γ remains unknown.
Input normalization alone does not certify a nonlinear measurement error.

## A finite-band datum cannot be silently substituted for a point datum

In coordinates(u,s) with v=s-u, the desired point is(a,s0). On a certified
nonsoft rectangle suppose independent bounds Lu≥|∂uK| and Ls≥|∂sK| hold.
The core point-value error is bounded by

    (Lu∫core|W||u-a| + Ls∫core|W||s-s0|)/|Z|.

One must add BOTH outside contributions

    [∫outside|W K| + |K(a,s0-a,-s0)|∫outside|W|]/|Z|,

and the source, measurement, time-window, carrier/grid and arithmetic
uncertainties. No physical hard frequency cutoff is introduced.

The Phase3 analytic prior in s at FIXED a does not itself supply the
transverse Lu bound: a finite packet varies both parents. This identifies
an uncompleted transfer estimate, not a non-identifiability theorem.
Possible valid work is a direct full-source forward derivative certificate;
adding a fitted transverse analytic norm after seeing the data is not valid.
Physical GR constraints remain binding throughout.

Only after this transfer may finite-packet data enter equations(4)–(6) of
B_PHYSICAL_DATA_ERROR_TRANSFER.md. The current conservative17-node
continuation certificate has a large zero-noise remainder already; this
is a limitation of that sufficient certificate, not proof of unavoidable
physical information loss. All old unresolved cases remain retained.

Implementation: src/p5_finite_packet_normalization.py. The full170 input
certificates and exact native carrier discrepancies are in
 data/raw/p5/B_finite_input_normalization_v1. Actual coarse native source
measurements are being generated separately in B_finite_coarse_v1.
No P5.4 gate is awarded by this proof or by parent-core data alone.
