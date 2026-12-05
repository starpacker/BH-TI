# Physical flux matching and restricted-control symmetry

Status: analytical protocol properties, not evidence that nonlinear amplitudes are nonzero or numerical gates pass. Approved physical-news normalization: theory/phase4/PHYSICAL_NORMALIZATION.md. Energy/polarization normalization: theory/BONDI_DERIVATION.tex and CYCLIC_KERNEL.tex. No assumptions or original targets changed.

## Flux-matched E/B histories and complete quadratic absorption

Write the real, compact, zero-DC prescribed history as a finite tensor harmonic expansion with signed-reality partners. Its incoming physical coefficients are j_lm(v), including the coherent sum of all packets sharing the same angular label. The E and B histories use identical coefficient functions in their respective orthonormal physical STF bases. Consequently their incoming energy spectra agree exactly, including same-angular parent interference. No disjoint-frequency approximation is required.

The fixed-frame physical reflection satisfies

R_E,l(omega) = -(beta_l+i omega)/(beta_l-i omega) R_B,l(omega),
beta_l=(l-1)l(l+1)(l+2)/12.

For real omega the ratio has unit modulus. Parseval and angular orthonormality therefore give identical outgoing linear energy, hence

A2_E[J] = A2_B[J]

for these actual finite histories. This is a pointwise multiplier identity, valid also for overlapping parent bands and noncompact Fourier tails of compact-time inputs, wherever the approved physical scattering extension is defined. The zero-DC/soft behavior and charge hypotheses remain required. Numerical evaluation must still include the actual tails and satisfy the original flux/probability tolerances; this identity does not waive any error ledger.

Both equal incoming energy and equal A2 are analytical. The input map uses physical news: n_in=-i omega g_l A_in for either parity, while the outgoing B map changes sign. An equal-master-amplitude convention cannot silently replace this map in quadratic response calculations.

## Pure even-l axial histories and O(3) inequivalence

For even l, electric tensor harmonics have inversion eigenvalue +1 and axial tensor harmonics eigenvalue -1. Thus the complete EEE input is even under spatial inversion P, while the BBB input is odd. Total absorbed energy is an O(3) scalar, so A3[PJ]=A3[J]. Homogeneity gives A3[-J]=-A3[J]. Accordingly the BBB cubic coefficient vanishes exactly for the whole finite history, including all repeated-component and spectral-leakage contributions. This is an analytical parity zero, not a reported numerical zero from a forbidden source call.

Inversion commutes with every O(3) element and with global time translation. An invertible such transformation cannot map a nonzero even-parity tensor history to an odd-parity history: applying P would imply J_B=-J_B. The registered nonzero E/B inputs are therefore not isometry-related. A fixed Bondi frame and the approved allowed residual transformations are essential; no enlargement of frame freedom is made.

This argument does not prove A3_E nonzero. That statement requires the actual complete Einstein response, all cyclic terms, repeated-component terms, physical extraction, finite-packet evolution and propagated uncertainty.

## D1: selected m=±2 controls

A rotation about the registered z axis through pi/2 multiplies either m=2 or m=-2 tensor harmonic by exp(±i*pi)=-1. Hence it maps the entire real input J to -J, at every time and regardless of carrier overlap. Rotation invariance of total absorption and homogeneity imply A_(2k+1)[J]=0 at every perturbative odd order under the original existence assumptions.

This does not force the quadratic outgoing waveform to vanish. Bilinearity makes B(-J,-J)=B(J,J); its m=±4 components transform under this rotation with factor1, as required for a possible nonzero signal. A resolved nonzero physical (4,4) Bondi-news mode is a separate numerical claim still to be established.

An independent m=±4 reference is unchanged by the same rotation. The combined parent/reference history no longer maps to its own negative. A nonzero mixed cubic response is allowed, not assumed. Its observable is the complete three-cyclic aggregate, not a sole sum-frequency child amplitude.

## D2: exact phase independence of A2

The registered two reference sectors are (ell,|m|)=(4,4) and (4,2); the parents lie in ell=2. Multiplying each reference/reality pair by opposite phases leaves its power spectrum unchanged. Angular orthonormality excludes cross terms between these reference sectors and all parents. Parent phases and coherent sums stay fixed. The spherical linear R is diagonal in these labels. Thus incoming energy and A2 are independent of both reference phases, exactly.

This proves only the quadratic matching. The full cubic functional includes every allowed signed triple and finite-band convolution; no independence of the two cubic contributions or absence of cross-triad interactions is asserted. Exact equal-A3 curve existence, non-equivalence under the full symmetry quotient, and resolved second-order waveform change remain separate required proofs/calculations.
