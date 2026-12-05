# Validated Fourier envelope for the actual compact prescribed input

This is an INPUT calculation, independent of nonlinear scattering. It does not replace the compact packet by an infinite Gaussian. It does not establish a GR packet-tail error by itself. The completed input-envelope independent review replayed the current derivative and Fourier certificates and found no Critical/Important issue in their stated scope. Its exact reviewed text is preserved in `data/raw/p4/reviewed_proof_snapshots/index.json`.

## Function and physical factors

Put f(x)=exp(−x²/2)W(x), where W is even, equals1 for|x|<=5, equals0 for|x|>=6, and for x=5+s,0<s<1,

    W(5+s)=b(1−s)/[b(s)+b(1−s)], b(s)=exp(−1/s).

This is the registered C-infinity plateau/cutoff, not a new input. Define

    F(tau)=integral f(x) exp(i tau x) dx.

It is real and even on the real line. For each incoming mode,

    chi_hat(omega)=−(A/g) sigma F(sigma(omega−omega_c)),
    J_hat(omega)=A sigma omega² F(sigma(omega−omega_c)), sigma=64.

The fixed native A/carrier constants are preserved. The exact omega² factor gives the zero DC and first moment. Numerical clipping of b below1/700 in the binary64 input evaluator is an arithmetic approximation, not the mathematical profile: its value error is bounded by an exponential below exp(−700) times fixed finite factors. No such clipping is used by the present Arb calculation. Any native/ideal physical normalization difference remains a separate arithmetic ledger entry.

## 1. L1 derivative bounds, including the flat endpoints

Let D_j=integral |f^(j)|,0<=j<=12. On the Gaussian core the standard probabilists' Hermite identity and Cauchy–Schwarz give

    integral_R |(exp(−x²/2))^(j)| <=sqrt(2pi j!).

This full-line bound overcounts the core and the Gaussian part of a tiny left transition interval, which is harmless. On the central transition [eta,1−eta], eta=1/1024, partition into2048 closed dyadic cells. For each cell, Arb jets at its exact midpoint enclose f^(j+p),0<=p<=7. The interval jet encloses f^(j+8) on the whole cell. Taylor's theorem therefore gives, for radius h,

    sup_cell |f^(j)| <= sum_(p=0)^7 |f^(j+p)(mid)| h^p/p!
                              +sup_cell|f^(j+8)| h^8/8!.

The direct interval-jet bound is also valid; the smaller of the two valid bounds may be used. Jet coefficients are normalized derivatives, so the executable charges every factorial. Precision is192 bits and the global series cap is explicitly21. Every resulting series precision is checked before reading a coefficient. All cell midpoints/radii are exact dyadics; rounding in subsequent ball operations is enclosed.

The endpoints are not inferred from finite sampling. Define integer polynomials

    P_0(y)=1, P_(j+1)(y)=y²[P_j(y)−P_j'(y)],
    b^(j)(s)=exp(−1/s)P_j(1/s).

For0<=s<=eta, y>=1024 exceeds every degree2j. Each monomial y^d exp(−y) is decreasing there, hence

    |b^(j)(s)| <=exp(−1024) sum_d |P_(j,d)|1024^d.

For the other bump b(1−s), use1<=y<=1024/1023 and drop exp(−y)<=1 in its derivative upper bound. The denominator b(s)+b(1−s) is at least exp(−1024/1023). Differentiating its reciprocal gives the proved recursive derivative bound

    q_0<=1/d_min,
    q_j<=q_0 sum_(k=1)^j binom(j,k) d_k q_(j−k).

Leibniz bounds then control the tiny quotient T=b(s)/[b(s)+b(1−s)] and the product of T with the Gaussian. At the left endpoint f=Gaussian−Gaussian*T; at the right endpoint f=Gaussian*T. Gaussian derivatives on|x|<=6 are bounded by the absolute coefficients of the corresponding Hermite polynomial evaluated at6. Thus four endpoint intervals contribute at most4eta E_j, with every E_j computed in ball arithmetic from these recurrences.

Consequently

    D_j <=sqrt(2pi j!)+2 sum_cells width*sup_cell|f^(j)|+4eta E_j.

The result is rounded strictly upward to exact integer M_j. The current attempt3 bounds for j=0..12 are

    4,4,4,8,16,32,128,512,16384,2097152,
    268435456,68719476736,17592186044416.

The earlier attempt2 direct interval bounds are valid but looser. Attempt1 is INVALID: the library's default cap10 silently discarded derivatives10..12. Its source/results and a failing cap-guard reproduction are retained under input_fourier_envelope; no physical gate used that result. The corrected higher-order cap and midpoint/Taylor refinement are mathematical error-control changes, not changes to W.

## 2. Validated sampled Fourier moments

Extend f periodically on[−8,8]; it is C-infinity and zero near both periodic endpoints. Take N=8192, dx=16/N, kappa=2pi/dx. The frequency centers are tau_j=pi*j/8. For every m=0..32, put G_m(x)=(i x)^m f(x)/m!. Its Fourier transform at tau_j is the Taylor coefficient a_m(tau_j)=F^(m)(tau_j)/m!.

The exact periodic trapezoid sum aliases frequencies tau_j+n*kappa. Twelve integrations by parts give

    |G_m_hat(z)| <=D_(12,m)/|z|^12,
    D_(12,m) <=sum_(p=0)^min(12,m) binom(12,p)
                       6^(m−p) M_(12−p)/(m−p)!.

The coefficient i^m has modulus1. Poisson summation is justified by this absolutely summable decay. For all selected centers with |tau_j|<=tau_max<kappa,

    |alias error_m| <= [24/(11(kappa−tau_max)^12)] D_(12,m).

Indeed |n*kappa±tau_j|>=n(kappa−tau_max), and zeta(12)<1+1/11. This is a certified alias charge; no presumed exponential trapezoid accuracy is used.

Every sampled f value and sine/cosine is evaluated in Arb at192 bits. Evenness gives real coefficient sums: even m uses2(−1)^(m/2)cos, odd m uses2(−1)^((m+1)/2)sin, with the x=0 trapezoid sample counted once. The script adds the alias ball to each computed coefficient ball. No floating FFT roundoff assumption enters this calculation.

## 3. Off-grid cells and unbounded frequencies

For |h|<=H=pi/16, Taylor's theorem for exp(i h x) with real h gives

    |F(tau_j+h)−sum_(m=0)^32 a_m(tau_j)h^m|
                          <=M_0(6H)^33/33!.

There is no extra exponential factor: the derivatives of exp(i t) have modulus1 for real t. Thus a valid cell envelope is the sum of |a_m|H^m plus that remainder. The executable optionally takes the smaller valid integration-by-parts bound M_k/(|tau_j|−H)^k for cells separated from zero. Each reported power-of-two envelope is strictly rounded above the resulting ball upper bound. Coefficient balls are also retained for direct pointwise input-weight audits.

For any real nonzero tau, including outside the sampled cells,

    |F(tau)| <=min_(0<=j<=12) M_j/|tau|^j.

This controls the entire Fourier line without a compact-frequency assumption. The current1305-cell table covers |tau| up to1304pi/8+pi/16; different future table extents do not modify the physical packet.

## Evidence and limitations

- derivative_bounds.py,attempt3/derivatives.json and actual log carry the current derivative certificate; attempt2 is preserved as a valid weaker bound, attempt1 is explicitly invalidated.
- fourier_envelope.py,fourier_attempt2/fourier.json and actual log carry the current sampled/Taylor/alias envelope using attempt3 derivatives. The earlier Fourier table using valid attempt2 bounds is also preserved.
- independent_input_probe.py uses a separate Gaussian-erf core integral and60/90-digit direct transition integration. Nine actual frequency centers, including tau≈512, lie in the earlier coefficient balls. These are independent numerical checks, not a second rigorous enclosure algorithm.

The nonlinear source, outgoing physical news map, retarded soft pairing and two-frequency contraction are separate obligations. The conservative stationary-integral reconnaissance is explicitly uncertified and cannot award a physical spectral-tail gate. No inverse-class norm, full GR stability or information-loss statement follows from this INPUT envelope.
