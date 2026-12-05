# Independent real-frequency references for the two original packets

The complete real-frequency source/linear solver is the approved unchanged
published Julia source through p4_production.jl and bhti_qfactor.jl. This path
is independent of the coupled time PDE. It must not use TD scattered fields
to generate its output or tune a normalization to them.

Use both original cases and their exact registered compact-time native input
parameters. Every input Fourier transform retains the C-infinity window and
the exact omega² DC factor. Gaussian Hermite coordinates are a quadrature
mesh only; the integrand contains the full compact spectra, not Gaussian
surrogates. For equal width sigma and h1,h2 nodes, set

    delta1=(h1+h2/sqrt(3))/sigma,
    delta2=(-h1+h2/sqrt(3))/sigma, omega3=-omega1-omega2.

The Jacobian is 2/(sqrt(3)*sigma²). The raw weight is the product of three
actual news spectra, multiplied by this Jacobian, the two Hermite weights
and exp(h1²+h2²)/(2pi)². The physical Gamma3 reference is Re sum(weight*K)/(4pi).
All three complex cyclic terms must be retained and published separately.
The independent input-only time-product/constant-kernel check precedes these
physical evaluations; it does not validate nonlinear scattering.

configs/p4_packet_fd_profiles.csv freezes quadrature5/9/13 and separate
radial, precision/asymptotic and quadrature17 controls. Generated grids and
their hashes are fixed before the respective physical runs. Preserve every
source failure or soft/underresolved node, do not silently omit it or replace
the response. Only nonheldout development packets are evaluated; these are
real-frequency packet references, not Phase5 held-out nonlinear residues.

Also compare physical complex child Fourier coefficients at output frequencies
−omega_k plus offsets {−1/64,0,+1/64}, k=1,2,3, using the same5/9/13
hierarchy and complete source. Their reference formula is

    n2_ij_hat(s)=2 integral B_ij(w,s-w) Ji_hat(w) Jj_hat(s-w) dw/(2pi).

These are independent frequency-domain comparison outputs; they never supply
the TD solver's initial or incoming data. Time cutoffs and both reality
partners in absorption remain explicitly accounted for.

Hermite-level agreement is an empirical quadrature diagnostic, not a proof
of all-frequency tail control. The window's non-Gaussian spectral tails,
soft sectors, radial/endpoint regularization, arithmetic and time cutoff must
have an explicit error ledger before any P4.5 PASS. If an unsampled remainder
is uncontrolled, report it, even if the two central answers agree. Retain the
original2%/combined-error and near-zero absolute criteria without relaxation.
