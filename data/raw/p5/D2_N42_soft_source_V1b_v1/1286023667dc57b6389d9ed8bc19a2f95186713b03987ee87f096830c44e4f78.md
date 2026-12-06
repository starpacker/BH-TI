# Physical low-frequency suppression and an integrable output-news bound

Status: independently reviewed with no Critical/Important flaw under the
ORIGINAL physical scattering hypotheses. Actual parent-source constants
remain to be evaluated before any quantitative waveform-tail claim. This is a fixed forward
Schwarzschild estimate, not an added inverse-response prior. Only the
approved even potentials l=2,4 are covered. Memory is not set to zero.

## 1. A modulus identity uses the actual single-barrier geometry

Write k=|ω|>0 and let u be the horizon-ingoing solution normalized to unit
incoming master amplitude. The approved physical equation and flux law are

    u_xx+(k²-V)u=0,  |R|²+|T|²=1,
    u~T exp(-iωx) at the horizon.

The real nonzero-frequency Ain is finite and nonzero, so T=1/Ain≠0 and
its conserved current j=Im(conj(u)u_x)≠0. Thus ρ=|u| is positive and C².
Differentiating its phase/modulus decomposition gives exactly

    ρ_xx=(V-k²)ρ+j²/ρ³.                              (1)

The approved REAL_FREQUENCY_RADIAL_ENVELOPE proves that the actual positive
Zerilli potential has one maximum. When k²<Vmax, let a,b be its two turning
points in tortoise coordinate. On the single forbidden interval(a,b),
ρ is convex. The original energy identity
E=|u_x|²+(k²-V)|u|², E_x=-V_x|u|² gives at those endpoints

    |u_x(a)|≤√2 k|T|≤√2 k,   |u_x(b)|≤2k.

Since |ρ_x|≤|u_x|, integration of(1) yields

    ∫_a^b (V-k²)ρ dx ≤ρ_x(b)-ρ_x(a)
                       ≤(2+√2)k<4k.                 (2)

No sign assumption on ρ_x(a) is needed. There is no use of a general
positive-potential transmission theorem: the known single forbidden
interval and its two physical endpoint energy estimates are essential.
If no forbidden interval exists, the subsequent local good-condition
cases cannot occur and the already proved uniform envelope is used.

## 2. Explicit all-radius estimates

Let L=l(l+1), C2=17,C4=29. The approved rational potential proof gives
L/(2r²)≤U≤L/r², V=(1-2/r)U, and |u|≤C_l for all r≥2.

### Exterior r≥6

On radial[r/2,2r], f≥1/3 and V≥L/(24r²). The symmetric tortoise interval
[x(r)-r/2,x(r)+r/2] lies inside this radial interval. If
k²≤L/(48r²), then V-k²≥L/(48r²) on that window. Convexity gives
∫windowρ dx≥rρ(x(r)). Equation(2) therefore implies

    ρ(r)≤192 k r/L.

If k²>L/(48r²), use the uniform C_l bound. Both l values satisfy
C_l≤64√(L/48), and192/L≤64. Hence, for every k>0 and r≥6,

    |u(ω,r)|≤min(C_l,64 k r).                        (3)

### Near horizon 2<r≤6

Put y=r-2∈(0,4]. On radial[2+y/2,2+2y], f≥y/8 and r'≤10, so
V≥L y/1600. Both tortoise distances from x(r) to this interval's endpoints
exceed2log2>1. If k²≤L y/3200, the symmetric window[x(r)-1,x(r)+1]
has V-k²≥L y/3200; convexity and(2) give

    ρ(r)≤6400 k/(L y).

If that condition fails, k/y>√(L/(3200y))≥√(L/12800). For both l values,
2048≥6400/L and2048√(L/12800)≥C_l. Therefore

    |u(ω,r)|≤min(C_l,2048 k/(r-2)), 2<r≤6.            (4)

At the single horizon endpoint the uniform C_l bound is retained. These
are positive envelopes for the physical forward solution, not modified
boundary data. The estimates use neither a physical frequency cutoff nor
an assumption of zero memory or zero soft response.

## 3. The complete source radial coefficient cancels the dangerous power

For each approved exact KS source coefficient c(r), the positive-leading
rational denominator and degree gap prove

    |c(r)|≤A_c/r², r≥2,
    A_c=Σ_h |n_h| 2^(-e-h)/d0,
    e=degden-degnum-2≥0.

This is the same exact source inventory as the original absolute radial
integrability proof. The target homogeneous factor in the physical news
Green formula is u_L(s,r), so(3)–(4) bound

    I_c(k)=∫_2^∞|c(r)| |u_L(s,r)|dr.

For0<k≤1/64, both turning points of the min-envelopes lie in their stated
radial ranges, since k<C_l/512 and k<C_l/384. Integrating the positive
envelopes, using1/r²≤1/4 on the near-horizon interval, gives

    I_c(k)≤A_c k{512[1+log(C_l/(512k))]
                       +64[1+log(C_l/(384k))]}
          ≤576 A_c k[1+log(1/k)].                   (5)

The last step uses C_l<384. It is a bound, not an asymptotic equality.
The exact piecewise min integrals or the original C_l A_c/2 bound may also
be retained when tighter. All radial endpoints and the infinity tail are
included.

The actual complete source has at most one true retarded output primitive
v∈{0,1}. Thus its ordinary nonzero-frequency overlap factor obeys

    I_c(k)/k^v ≤576 A_c k^(1-v)[1+log(1/k)].         (6)

The apparent1/k of an individual primitive is therefore replaced by an
integrable logarithm after the actual physical target scattering factor
is included. The physical H1 hypothesis still excludes any additional
zero-supported news distribution, as in the approved pairing proof;
this does not remove ordinary low-frequency news or shear memory.

## 4. Consequence for a quantitative soft waveform norm

Keep the full parent chi spectra, filters and regular-zeta basis bounds.
For the single B waveform the factor multiplying its parent convolution
is g_L/(8π): half the physical mixed2B Green formula and the parent
Fourier measure. The two actual incident primitives have spectra
(A_i W/g_i)F(W(w-Ω_i)); no parent soft division is made.

If the resulting independently evaluated positive parent/source sums are
K1 for primitive rows and K0 for nonprimitive rows, uniformly for|s|≤δ≤1/64,
then(6) proves

    |b_hat(s)|≤(K1+δK0)[1+log(1/|s|)].

All parent frequencies, time-compact leakage and source rows must be
included when evaluating K0,K1; they are not supplied by this theorem
alone. Let M=K1+δK0. Direct integration gives

    ∫_0^δ[1+log(1/s)]²ds
      =δ[(log(1/δ))²+4log(1/δ)+5].

Plancherel therefore bounds the complex soft news error by
M sqrt(δ[Lδ²+4Lδ+5]/π), and its real signed pair by
M sqrt(2δ[Lδ²+4Lδ+5]/π), Lδ=log(1/δ).
The mixed/phase factors are applied only afterward.

This supplies a finite physical soft-output bound rather than assuming
that a small leakage coefficient multiplies a nonintegrable1/s majorant.
It does not alone show the bound is small enough for P5.7. Actual source
sums, nonsoft complements, other interactions, exact phases and the
original full-waveform10-error comparison remain required.
