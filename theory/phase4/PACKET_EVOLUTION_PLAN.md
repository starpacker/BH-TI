# Independent packet PDE implementation contract

Status: implementation plan, not physical validation. All original gates
and physical constraints remain binding. Actual packet runs require their
grid/input definitions committed in configs/validation.yaml first.

## Equations and normalization

Use the exact Schwarzschild potentials in tortoise x. The scalar convention
is (d_x^2-d_t^2-V) phi2=S_full, hence phi2_tt=phi2_xx-V phi2-S_full.
The compiled source is the entire regularized published EEE expression.
All three physical angular orderings and both signed feedbacks are retained.

For E modes the independently derived orthonormal-STF map is

    n=g_l d_t phi,  g_l=sqrt((l-1)l(l+1)(l+2)/2).

It has the SAME sign for incoming/outgoing E waves. Do not introduce the
axial direction sign here. Set phi=d_t chi for each linear parent and evolve
chi by the homogeneous master equation. Choosing incoming chi smooth and
compact makes n=g_l chi_tt exactly zero DC and gives a compact retarded
primitive of phi. No source denominator is discarded to simplify a packet.

For a compiled term, parent phi order p becomes chi order p+1. A radial
derivative basis component is (1/f)d_x chi^(p+1). The actual linear PDE gives
chi2=L chi, chi3=L pi, chi4=L^2 chi, chi5=L^2 pi, with pi=chi_t and
L=d_x^2-V. Compiled output primitives are additional retarded evolution
variables, with all past constants zero. Higher derivatives and the near
horizon cancellations must be checked numerically, not assumed stable.

The generated full distinct-parent source gives the coefficient of a mixed
input perturbation, namely n_ij=2 B(J_i,J_j). Thus its physical quadratic
news is g_L phi2_t; divide this mixed coefficient by2 when comparing to
the bilinear B convention. A self-pair source instead has the explicit
identical-parent symmetry factor1/2. This is input polarization, not a
normalization fitted to a benchmark.

For the real tensor histories represented by complex m=2,2,-4 modes plus
their reality partners, the mixed cubic coefficient is evaluated directly:

    [lambda1 lambda2 lambda3] A3
      = -4 Re integral sum_k n1_k(t) n2_ij(t) dt.

The opposite magnetic labels contract without off-axis conjugation; their
real partners account for2Re, and absorption contributes the other factor-2.
Each n2_ij is an actual evolved mixed coefficient. Compare with independently
assembled frequency convolution under exactly this polarization convention.
Do not infer physical cubic scaling by inserting a truncated polynomial.

## Discretization to validate before physical runs

Use a targeted1+1 radial/time evolution, independently discretized from
frequency-domain ODE integration. One candidate is characteristic variables
X=chi_t+chi_x, Y=chi_t-chi_x with upwind high-order transport and explicit
RK stepping. Begin with manufactured flat-space compact pulses and exact
transport/convergence checks. Then test actual l2/l4 finite-packet linear
reflection, phase, flux and boundary refinement. A manufactured flat-space
test is only numerical-method evidence.

Finite inner radius is a numerical boundary approximation, not a modified
physical horizon. Include ingoing horizon impedance/Frobenius corrections
and vary the boundary. Do not suppress the source or its near-horizon
cancellation by an unreported mask. For the leading homogeneous horizon
correction, (1/2+2 d_t) q=U_l(2) chi and Y=-f q; the inhomogeneous boundary
also needs its actual S/f forcing. Corrections and their error must be
derived/executed before claiming a physical comparison.

At a finite outer boundary, zero independent quadratic incoming news at
infinity does not mean zero quadratic incoming characteristic there. With
incoming parents F_j(v), the exact raw-source leading matrix determines
S=S2(v)/r^2+O(r^-3). The incoming particular solution Q(v)/r has
Q'=-S2/2; its incoming characteristic is2Q'/r-f Q/r^2. Retain the required
particular correction or demonstrate its omission error by an adequate
boundary study. First-order angular-potential corrections similarly require
P'=-l(l+1)F/2 for incoming F+P/r. Future news is the asymptotic physical
coefficient, not an arbitrary finite-radius master signal.

## Packet/reference route and outstanding decisions

Candidate cases reuse the approved real T2 frequencies (.25,.35,-.60) and
cancellation-sensitive T1 (.15,.25,-.40), not held-out nonlinear residues.
Use compactly windowed smooth Gaussian chi carriers, normalized in physical
news energy. The exact window, normalization, widths, phases, grid hierarchy,
boundaries and time margins must be preregistered before execution.

The independently evaluated frequency reference may reuse the same exact
source coefficients, but must solve its own stationary fields, perform
frequency quadrature and contract the physical packet separately. An FFT
of the production output is not an independent time evolution. Input Fourier
transforms are permitted; retain spectral/window/DC/tail errors explicitly.
The rational-radius compiler enables inexpensive source evaluation on each
frequency grid without repeatedly interpreting the huge generated source.

Do not label P4.5 PASS until both actual packet cases, their convergence and
boundary studies, underlying complex coefficients and independently assembled
cubic absorption agree within the original2% and absolute-scale requirements.

## Registered KS linear qualification stage

The original coordinate method/input cases and all thresholds remain
preserved. A separate v2 linear qualification uses T=t+x-r and inside-
horizon excision, with the same spacings/time steps in uniform r. It uses
the asymptotic recursion and extraction in KS_ASYMPTOTIC_BOUNDARY.md,
retarded input primitives, and interpolated outgoing boundary history.
The numerical profile, independent radius/order/time studies and unchanged
thresholds are registered in configs/validation.yaml before physical runs.
This stage tests linear parent propagation only. It does not replace the
required complete second-order source and mixed exterior correction, and
cannot satisfy P4.5 by itself.
