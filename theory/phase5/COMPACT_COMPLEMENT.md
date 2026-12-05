# Spectral complements for the two full-history witnesses

This is a fixed-input forward bound. It does not supply an unknown-response
analytic norm prior, modify the Phase3 response class, or reopen Route O.
The hypotheses and full-source Green identification are exactly those of
the approved theory/phase4/STATIONARY_PACKET_MAJORANT.md.

All six contractions use the same 224 angular labels and three complete
cyclic source orderings. The approved positive polynomial P in the three
absolute physical frequencies is independent of packet carriers or width.
It retains every source term before cancellation. It therefore applies to
XYZ, XXZ and YYZ at both prescribed widths, with the same physical-input
primitive and H1 hypotheses. The repeated-parent central mismatch is not
set to zero.

For width w and carriers Omega_i set tau_i=w(omega_i-Omega_i). Physical
frequency closure gives tau3=-tau1-tau2-delta, where
delta=w(Omega1+Omega2+Omega3). The product of three primitive spectra and
the two frequency measures contributes

    chi_prefactor = w product_i(A_i/g_i).

Each A_i is bounded by its specific Arb normalization interval; g_i uses
the already approved strict rational lower bound. No Gaussian spectrum
replaces the compact input. The approved Fourier table encloses the exact
dimensionless cutoff profile on cells with center j*pi/8 and half-width
pi/16, including its alias and Taylor remainders.

Let step=pi/8 and choose the unique nearest integer k to delta/step.
The two parent cells give uncertainty +/-step in their sum; the nearest
integer residual is less than step/2. Thus the reference spectrum is
covered by the three Fourier cells centered at q+k-1,q+k,q+k+1. The code
checks this residual in ball arithmetic, including nonzero repeated-parent
mismatches. Only fully contained cells are subtracted as the numerical
core, so partially intersecting boundary cells remain in the positive
complement bound. Integer polynomial convolution evaluates these positive
sums exactly after upward dyadic quantization.

For r=max(|tau1|,|tau2|)>T>6|delta|, at least two of |tau_i| exceed r/3,
and one of the first two equals r. Also all |omega_i| are bounded by
a+2r/w, with a=max_i|Omega_i|+|sum_i Omega_i|. For each polynomial degree
d, the shell measure is 8r dr and the derivative envelopes give the exact
positive far bound implemented in p5_compact_complement.py. It is the
approved formula with 1/32 replaced by 2/w and the nonzero delta retained.

This bounds unsampled source contraction frequencies, including soft-axis
neighborhoods, under the approved physical identification. It does not
bound the finite-core ODE, numerical quadrature, boundary or arithmetic
errors, and it does not prove a full waveform L2 error. Those components
remain separate; an insufficient total bound leaves the gate unresolved.
