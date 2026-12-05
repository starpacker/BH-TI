# Bounded-band independent packet reference: preregistered execution

This executes the originally specified input-Fourier256/512/1024, pair-Legendre24/32/48 and6/7/8-sigma half-width controls, retaining the actual compact input functions. It supplements the earlier Hermite mesh; it does not reinterpret that mesh as a finite spectral cutoff certificate. Both original development packets are used, no held-out nonlinear residue.

For each profile, let a be its half-width, x_i,w_i the Legendre nodes/weights on[-1,1], and omega1/omega2 the registered carriers. Evaluate

    w1=omega1+a*x_i, w2=omega2+a*x_j, w3=-w1-w2,
    weight_ij=a²*w_i*w_j*Jhat1(w1)*Jhat2(w2)*Jhat3(w3)/(2pi)²,
    Gamma3=Re sum_ij weight_ij*(C1+C2+C3)/(4pi).

All three physical cyclic terms and signed difference channels are retained. The prescribed compact-input Fourier transform uses the exact omega² factor from two boundary-free integrations by parts; it is never replaced by an infinite Gaussian. Angular and mixed-source factors remain those already derived before packet comparisons. No phase or amplitude fit is permitted.

Separate immutable profiles and all six input grids are committed before any source calls. Original source, original Hermite/child profiles and frozen Phase3 prediction remain unchanged. New launch operation `bounded` selects only the separate profile/grid, reusing the same physical cyclic calculation. Runtime source attestation, full source archives, no-overwrite claims and terminal resources remain required. Analyze all completed nodes, never interpolate missing source evaluations.

The stationary solver remains the published adaptive radial ODE/QuadGK method with the stated tolerance, source and asymptotic controls. The bounded profile uses rmax2000/4000; the previously separate rmax8000 and tolerance/order refinements remain distinct evidence. **This is not an execution of a stationary uniform radial mesh with spacings.5/.25/.125.** Those spacings occur in the independent PDE hierarchy; any claim of equivalence or sufficient numerical readiness must be supported by the full independent discretization/error review. No original physical convergence threshold is changed.

Tensor quadrature and band differences are empirical errors unless independently bounded. These rectangles contain no exact soft node, but their complement includes soft sectors and arbitrarily large frequencies. That complement, time tail, initial corner and all-source-conditioned errors must still be controlled. Nothing in this operation alone proves that omitting exact-zero source calls is harmless for the full packet. No P4.5, full-frequency agreement or final readiness is awarded here.
