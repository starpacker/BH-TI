# From full-source frequency models to all-time waveform L2 errors

Status: an actual norm-error component method, not a projected-error
substitution or a whole-spectrum P5.7 certificate. No physical constraint,
source, normalization, input, symmetry condition or threshold is changed.

## The physical single-output Fourier map

For unit-incident physical news parents, one B component obeys

    b_hat(s)=(1/(2π))∫ B(u,s-u) Jhat1(u)Jhat2(s-u)du.

The mixed term in the full history is2b. This is the same convention as
H=∫conj(q)b dt in the fixed-test output analysis. There is no extra1/(4π)
in this waveform map; that factor belongs to cubic absorption.

On each parent-frequency rectangle C=[u0,u1]×[v0,v1], let P_C be the
midpoint polynomial of the actual full-source Taylor model for
G(u,v)=B(u,v)Jhat1(u)Jhat2(v), and let ε_C bound its COMPLEX modulus error
uniformly. This error includes all discarded frequency terms, canonical
field/normalization errors, finite radial Gauss error, horizon omission,
all eight infinity sectors/source remainders and coefficient-ball rounding.
No external q spectrum is used in this norm calculation.

For a computed cell ε_C is the Taylor disk remainder PLUS the sum of
complex coefficient radii; |x^p y^q|≤1 on its real square justifies the
latter. For an uncomputed cell the nominal polynomial is zero, while
ε_C is a complete source bound times the two actual input spectral
moduli. A zero nominal approximation is not a zero physical response.

The old energy-based source bound is derived before the external−R
absorption factor, so it bounds B directly. Missing canonical profiles
on nonsoft core cells may instead use the original positive source
polynomial: its pointwise overlap inequality gives

    |B(u,v)| ≤16π³ P(|u|,|v|,|s|)
                  /(g1 g2 g3 |u v s|²), s=-u-v.

Here P may conservatively sum all nonnegative cyclic majorants and the
proved rational LOWER g values may be used. This follows at the R-free
source-overlap stage of STATIONARY_PACKET_MAJORANT.md§4; it is never
inferred by dividing a C bound by small R. This fallback is used only
where all frequencies have strict positive modulus lower bounds.
It supplies no unproved output-soft L2 estimate.

## Line-length error envelope

At output s, the physical integration length through C is

    L_C(s)=length([u0,u1] ∩ [s-v1,s-v0]).

Consequently the output Fourier error satisfies pointwise

    |e_hat(s)|≤E(s)/(2π), E(s)=Σ_C ε_C L_C(s).

All errors are added positively BEFORE squaring. No independence or random
phase assumption is made. For a single rectangle of side lengths a≤b,
L is a trapezoid and

    ∫L(s)²ds=a²b-a³/3.

For many cells the overlap cross terms matter. The exact hinge formula

    L_C(s)=(s-u0-v0)_+ -(s-u1-v0)_+
           -(s-u0-v1)_+ +(s-u1-v1)_+

makes E continuous and piecewise linear. Sort the exact rational knots;
on any segment of length d with endpoint values E0,E1≥0,

    ∫segment E²ds=d(E0²+E0E1+E1²)/3.

An exact Fraction sweep sums these integrals, including every cross term.
Arb upper endpoints are converted to exact dyadic ε_C. Parent intervals
are widened outward to exact dyadic endpoints for the POSITIVE length
envelope only. This dominates the original rectangle sections even
though the field bound is used solely on its original certified domain.
No physical response outside that domain is inferred from the widening.

By Plancherel the resulting complete-time complex-component error is

    ||e||_(L2(dt)) ≤[∫E²ds/(2π)³]^(1/2).

The physical real signed pair carries another√2. The frozen main-output
difference then multiplies this component error by
2|exp(-ih)-1|, with exact h=π/2048. Other physical interactions, phases
and angular channels must still be combined with their own valid errors.

## What remains outside this component

This controls the ENTIRE time waveform of the specified parent-core part;
there is no output time-window truncation. It does not control parents
outside that core. A bound on their pairing with one q cannot replace an
L2 waveform tail bound. Remaining V1b/V2/44 contributions and exact-root
phase uncertainty likewise require physical norm bounds.

The original H1 physical-news hypothesis excludes a zero-supported
Fourier distribution and establishes the relevant output class; it is not
a numerical value for any of these missing norm errors. In particular a
crude1/|s| source majorant near output zero cannot be integrated in L2
and then declared small because the input leakage is small. The necessary
soft-source cancellation/regularity or an independent physical time-domain
error estimate must actually be established. Memory is retained.

Implementation: src/p5_waveform_core_error.py. Exact fixtures check the
triangle integral16/3, overlapping errors64/3, disjoint supports32/3, and
rejection of unknown or negative errors. Actual inputs are the1681-cell
D2_N42_B_core_norms_v1 selection and355-cell full-source complex campaign.
No complete waveform or P5.7 PASS follows from this method alone.
