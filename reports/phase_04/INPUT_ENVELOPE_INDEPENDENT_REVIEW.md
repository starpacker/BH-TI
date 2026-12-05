# Independent review: compact-input Fourier and complete-source spectral complements

Date: 2026-12-05. Reviewed working snapshot at HEAD `1037d0c1bcc194c3943028ad7fe0d229c07d480e`, including the explicitly supplied uncommitted certificate scripts/notes. Scope is the new compact-input Fourier envelope, physical complete-source stationary Gamma complement and fixed-output child complement. This is one independent review, not a review of earlier bounded/radial/launcher/parallel changes. Authorization remains Phase 4 only; no physical acceptance gate is awarded.

## Findings

**Critical: none identified in this scope. Important: none identified for the stated conditional fixed-input spectral-complement result.** This does not certify the physical solver or supply a total packet error bound.

**Minor — incomplete certificate dependency/admission binding.** `spectral_complement_bound.py:26–29,45–46,118` records the three source-file hashes but does not compare them with the approved complete-source manifest, and does not record the packet-parameter file or all imported-helper dependencies. `child_spectral_complement_bound.py:12,46–48,65` reads those source and parameter files and imports the spectral helper, while its result records only the Fourier/derivative files and its own script. Consequently a later replay can silently use changed scientific inputs/helpers while still carrying a certificate-shaped success label. This is a reproducibility/admission limitation, not a demonstrated numerical or mathematical defect in the present results: this review independently checked the current source hashes against `complete_time_source_index.csv`, and checked source and parameter bytes against approved commit `2e49f69485bca4075fdcbbb7839217b8269ba8cc`. They match. A future admitted certificate should enumerate/hash its full scientific dependency closure and reject source-manifest or parameter mismatches. The review-owned `reviewed_inputs.json` records these missing current bindings. The note's statement that the script “authenticates all source/derivative/Fourier inputs” should distinguish recording a source hash from checking its approved identity.

## Mathematical checks

The derivative construction is consistent. The full-line Gaussian Hermite/Cauchy–Schwarz estimate is an upper bound; adding transition corrections overcounts safely. The endpoint recurrence for `exp(-1/s)`, reciprocal-denominator derivative bounds and endpoint monotonicity at the chosen cutoff are correct. Central midpoint Taylor order 7 with interval derivatives through order 20 has the correct factorials. `ctx.cap=21` is essential: the review reproduced the cap-10 truncation and verified that cap 21 retains derivative 20. The invalid first prototype is excluded. The current integer L1 bounds for orders 0–12 are reproduced exactly.

For the Fourier table, period 16 and 8192 samples give spacing `delta=pi/8`; the compact function vanishes near the periodic endpoints. Differentiating `(ix)^m f/m!` gives the stated twelfth-derivative bound. The alias estimate `24/(11 alpha^12)` safely exceeds the two-sided zeta bound. Even/odd moment signs, origin counting, factorial recurrence and degree-32 off-grid Taylor remainder are consistent. Real frequency increments allow the remainder bound without an exponential growth factor. Arb rounding, coefficient balls and the strict upward dyadic conversion are appropriate. The whole 1305-cell table was regenerated, rather than accepting its status string. Nine existing independent high-precision center probes, including the approximately 512-frequency probe, lie in the current coefficient balls. The later six Gaussian-erf/60–90-digit off-grid probes also report containment; these are useful numerical corroboration, not a second interval integration proof.

The review independently reconstructed the complete source polynomial from all 345 pinned KS terms. The mapping is `p -> chi_(p+1)`, the source coefficient is already that of `S/f`, and no additional `1/f` is inserted. All cyclic orderings 224, 242 and 422 are retained. The angular factor is applied once, with square `5/(14 pi)`. The physical factors give `g_k^2 Cprod alpha/(64 pi^3)` for Gamma and `g_L Cprod alpha/(4 pi)` for a child, with `Cprod=17*17*29`. The latter is the mixed-news coefficient `2B`. The independent rational expansion matches all 146 nonnegative monomials of maximum degree 11. Horizon filters have modulus at most one; the zeta polynomial is retained. No empirical cancellation or target identity enters this positive bound.

The exact dyadic sums use integer polynomial convolution and integer central subtraction. The review checked asymmetric direct sums and central subtraction on several small index sets, independently of the constant-kernel fixture. Third-frequency three-cell coverage includes the native carrier closure offset. Only cells wholly inside a core are subtracted, so boundary cells are charged conservatively. The finite square and far region overlap safely. In the two-dimensional far region, at least two input arguments are large, giving the stated `r^-24` product, integrable against degree-11 growth and the shell factor `8r`. The rational far moments and admissible derivative choices are consistent.

The child extension has the correct single-frequency measure and no contracted reference `s^2`. All 18 nonzero output frequencies agree with the frozen child grids; nearest-cell shift inequalities hold. Its finite convolution shifts, 1D far product with `2^q`, and moment denominators are correct. Its core is explicitly `|64*(omega_first_parent-carrier_first_parent)|<=8`. In slot 2 the 422 exchange uses parent 3 first and parent 1 second. That ordering is legitimate under the established input-exchange identity, but the same definition of core must be used when combining this bound with an actual core calculation. The finite-band bound is not a bound on a differently centered mask.

## Physical source and soft-frequency identification

The physical conclusion is conditional on the original smooth perturbative existence, physical radiation, fixed-charge/frame and physical-news `H1` assumptions. It is not a new GR existence proof. For these actual registered inputs, `J=g chi''` with compact smooth chi is an existing input fact, not a restriction imposed on the unknown inverse response class.

The strong chi representation matters before invoking any nonsoft identity. The actual selected linear chi fields, their required jets, filtered jets and zeta jets are L2 in time, uniformly in radius by the homogeneous bounds. Products in the full source are L1 in time; absolute radial coefficient integrability gives the necessary joint source control. This derives the parent convolution from actual fields, including parent-frequency neighborhoods of zero. It does not manufacture a division of arbitrary news by omega squared or discard parent-axis distributions.

For an output primitive, a source product in L1 has a true zero-past primitive, with its nonzero late constant retained. Its transform is the retarded boundary value, not merely an arbitrarily chosen ordinary `1/s`. On a compact output band separated from zero, smoothing by that band's multiplier turns the primitive into a controlled convolution. Joint source integrability and the uniform output homogeneous bound then justify source truncation and the radial Green pairing. Uniqueness of the physical nonsoft boundary problem identifies the actual news transform there. This is the necessary bridge from the actual PDE to the ordinary nonsoft Green formula; a generic response-operator identity alone would not suffice.

Only after this identification does the original `H1` news hypothesis exclude an additional transform supported solely at output zero: such a distribution is a finite combination of delta derivatives and corresponds to polynomial-in-time news, incompatible with H1. This argument does not exclude permanent shear memory, its ordinary low-frequency news, or the source primitive's late constant. It does not resolve arbitrary soft annihilators in the Phase 3 inverse class.

In Gamma the actual reference contributes `s^2`, cancelling the sole output primitive. The regulator inequality `s^2/|epsilon-is| <= |s|`, together with the integrable complete-input majorant, justifies dominated convergence. Thus deleting exact-zero quadrature nodes is not being used to erase memory in this observable. At a fixed nonsoft child frequency the primitive remains `|s|^-1`; continuity of the convolution/Green representative, not H1 alone, supplies the coefficient representative. A finite-time TD Fourier integral still requires its own time-tail control.

Under these stated hypotheses the complement is a bound on the actual fixed-input complete-source physical response outside its specified frequency domain. It is not a bound for every possible inverse response-class member.

## Fresh verification and numerical scope

Review artifacts are in `data/raw/p4/input_envelope_independent_review/`. Commands used `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, and `login:false`, from the repository root:

```sh
python data/raw/p4/input_fourier_envelope/derivative_bounds.py --out data/raw/p4/input_envelope_independent_review/derivative_replay
python data/raw/p4/input_fourier_envelope/fourier_envelope.py --derivatives data/raw/p4/input_envelope_independent_review/derivative_replay/derivatives.json --out data/raw/p4/input_envelope_independent_review/fourier_replay
python data/raw/p4/input_fourier_envelope/spectral_complement_bound.py --out data/raw/p4/input_envelope_independent_review/gamma_replay
python data/raw/p4/input_fourier_envelope/child_spectral_complement_bound.py --out data/raw/p4/input_envelope_independent_review/child_replay
python data/raw/p4/input_envelope_independent_review/review_checks.py
```

All completed successfully. The four freshly regenerated JSON certificates equal the specified current author artifacts after excluding the child elapsed time. `checks.json` records the additional source/normalization/cap/rounding/index/target checks. The Fourier regeneration took about 41 seconds on one numerical CPU. No native physical source calls, PDE production, held-out residue calculations or job mutation occurred.

The exact Gamma complement upper bounds are approximately:

| Input | 6 sigma | 7 sigma | 8 sigma |
|---|---:|---:|---:|
| T2 | 3.012682e-3 | 6.867088e-5 | 4.693238e-6 |
| T1 | 1.500842e-2 | 3.487332e-4 | 2.471447e-5 |

These displayed numbers are rounded upward; the saved Arb/rational results are authoritative. Child 8-sigma absolute bounds range approximately `3.96e-6..2.71e-5` for T2 and `1.88e-5..1.42e-4` for T1. The broad T1 Gamma uncertainty exceeds the observed cubic value and proves neither nonzero nor zero.

The allowed conclusion is a reproducible, conservative fixed-input complete-source spectral-complement ingredient, conditional on the original physical hypotheses. Core source/ODE/radial extraction and frequency quadrature errors, TD initial/boundary/time/discretization errors, and the remaining original independent controls require separate accounting. Hermite order agreement is empirical and does not itself bound the core integral. These certificates supply neither a full waveform norm, an inverse analytic response-class norm, nor P4.5 acceptance. The protected prediction and original physical gates remain unchanged.
