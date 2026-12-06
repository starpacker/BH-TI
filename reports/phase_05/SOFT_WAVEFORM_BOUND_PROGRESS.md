# Actual complete-source soft waveform bounds: finite but insufficient

The reviewed physical single-barrier lemma has now been applied to the
actual115-row published source and full compact-input parent convolutions.
All three computed bounds are finite. Their size is insufficient for the
original waveform precision requirement; no P5.7 PASS follows.

| Conjugate42basis interaction | K0 | K1 | Single-B real-pair soft L2 upper |
|---|---:|---:|---:|
| V1a (.15,-.50),ells244 |262.457|38.7981|26.6962|
| V1b (.35,-.50),ells244 |1313.64|209.363|143.061|
| V2 (-.50,.64),ells444 |50789.6|3303.07|2549.37|

These are conservative forward upper bounds on|output frequency|≤1/64,
not observed radiation amplitudes or non-identifiability evidence. Mixed
factor2 and the frozen phase factors have not yet been applied. Every
parent soft axis and the unbounded parent-frequency tail is retained.

The positive finite sum uses1303cells,j=-651..651, certified Fourier
moduli rounded upward to128bits, physical frequency powers rounded upward
to40bits, and the maximum of every required neighboring second-spectrum
cell. The complete source radial coefficients are bounded by Ac/r² and
partitioned by their actual0/1retarded output primitives. The source
basis, angular/news factors and all115rows are retained.

The far integral starts at255 with overlap of the finite domain; the
second Fourier argument has modulus at least half the first far argument.
Exact positive moment bounds use the existing derivative certificates.
Independent high-precision quadrature agrees with the far formula.

Independent review reproduces all three complete certificates exactly
apart from timing and finds no normalization/coverage error. The broad
result is dominated by the conservative FINITE positive source sums.
For V1a these are about1.5865e-4 and2.3453e-5 before common prefactors,
whereas the corresponding far terms are about2.0e-21 and1.3e-20.
Refining the far integral alone therefore cannot resolve this gap.

A work-ordering diagnostic puts about94.05% of the main primitive finite
sum at parent-frequency magnitudes .25–.75. This diagnostic uses rounded
bin boundaries and is not a new bound or physical exclusion. Next useful
refinement must sharpen the finite radial/source/field estimate while
retaining physical soft scattering and source cancellations. No response
class, incident packet, scientific threshold or zero-memory constraint is
changed to improve certification.

Evidence: data/raw/p5/D2_N42_soft_source_main_v1,
D2_N42_soft_source_V1b_v1, D2_N42_soft_source_V2_v1;
src/p5_soft_source_convolution.py; SOFT_OUTPUT_TRANSFER_BOUND.md.
The exact producer, baseline input hashes and post-run ancestor-verified
dependency archives are retained. All earlier successes and failures remain.

## Stronger physical estimate, without a logarithm

The potential-weighted modulus identity now proves directly
`integral_2^infinity |u|dr/r²<=32|omega|` for both approved even
potentials at0<|omega|<=1/64. This is a fixed physical forward bound,
using the original scattering/current conditions. It introduces no
inverse-response prior, memory restriction or spectral cutoff.

The middle region V>=2omega² is charged directly by the modulus integral;
the complete inner and outer regions retain the original uniform field
envelope. Applying this proof to exactly the same complete parent/source
constants replaces576 by32 and removes the logarithmic factor from the
soft norm. Independent proof review and exact certificate replay find no
Critical/Important flaw.

| Interaction | Improved single-B real-pair soft L2 upper |
|---|---:|
| V1a |0.237698|
| V1b |1.273780|
| V2 |22.699005|

These are about112times smaller than the earlier bounds atdelta1/64,
but remain insufficient for the original full-waveform precision gate.
They are conservative upper bounds, not actual amplitudes or evidence of
physical information loss. All previous failed precision bounds remain.
Proof: `theory/phase5/SOFT_WEIGHTED_RADIAL_BOUND.md`. Data and producer:
`data/raw/p5/D2_N42_soft_weighted_v1`, `src/p5_soft_weighted_bound.py`.
