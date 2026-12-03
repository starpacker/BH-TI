# Scattering Protocol & Regularity Hypotheses (Phase 1 — Gate P1.2)

## 1. Physical Setup & Boundary Conditions
- **Spacetime:** 4D asymptotically flat vacuum General Relativity ($\Lambda = 0$, $T_{\mu\nu} = 0$).
- **Initial state:** Stationary Schwarzschild black hole of mass $M$ in its rest frame ($\mathbf{P}_i = 0$, $\mathbf{J}_i = 0$).
- **Past horizon $\mathcal{H}^-$:** No free radiation emerging from $\mathcal{H}^-$ (regularity of $h_{\mu\nu}$ on $\mathcal{H}^-$).
- **Past null infinity $\mathscr{I}^-$:** Incoming physical Bondi news is fixed *exactly* as $N_{\text{in}}(v,\Omega) = \epsilon J(v,\Omega)$, with **no** independent $O(\epsilon^2)$ or higher incoming radiative data.
- **Final state:** Single stationary Kerr remnant of mass $M_f = M + \Delta M$, intrinsic spin $\mathbf{j}_f$, and center-of-mass momentum $\mathbf{P}_f$ measured in the initial rest frame.

## 2. Admissible Data Space $\mathcal{J}$
We restrict $J$ to the real linear space $\mathcal{J}$ of smooth, rapidly decaying STF news tensors on $\mathscr{I}^-$:
- $J \in C^\infty(\mathbb{R} \times S^2)$ with $\partial_v^k J = O(|v|^{-\infty})$ (or compactly supported in $v$, or Schwartz class $\mathcal{S}(\mathbb{R})\otimes C^\infty(S^2)$) so that all $u,v$-derivatives, products, and energy integrals are finite.
- Finite $L^2$ norm alone is **not** sufficient because derivative-based constructions (e.g., $\partial_u Q(RJ,RJ)$) require $J$ to be differentiable.
- Zero-frequency / soft modes: $J$ is chosen with $\tilde{J}(0) = 0$ (no linear displacement memory in the incoming wave) unless explicitly stated, avoiding $O(\epsilon)$ charge shifts.

## 3. BMS Frame, Spatial Infinity $i^0$, and Memory
- **Frame fixing:** The Bondi frame at $\mathscr{I}^-$ is fixed to the initial Schwarzschild rest frame (canonical BMS frame with vanishing initial shear $\sigma^0(-\infty) = 0$).
- **Matching at $i^0$:** The outgoing Bondi frame at $\mathscr{I}^+$ is matched to $\mathscr{I}^-$ across $i^0$ via standard antipodal matching of BMS charges, fixing the residual supertranslation and Lorentz freedom across runs.
- **Nonradiative / constraint data:** Incoming Bondi news $N_{\text{in}} = \epsilon J$ uniquely determines the radiative data; the initial mass $M$ and vanishing initial angular momentum/dipole fix the $O(1)$ and $O(\epsilon)$ nonradiative Bondi aspect data.
- **Assumed (not proven) regularity:** We work within formal perturbation theory and **assume** (rather than prove a global nonlinear existence theorem) that for sufficiently small $\epsilon$, solutions exist, remain regular at $\mathcal{H}^+$ and $\mathscr{I}^+$, and decay to a stationary Kerr remnant.
