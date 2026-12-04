# Scattering Protocol & Regularity Hypotheses (Phase 1 — Gate P1.2, Revised)

## 1. Physical Setup & Boundary Conditions
- **Spacetime:** 4D asymptotically flat vacuum General Relativity ($\Lambda = 0$, $T_{\mu\nu} = 0$).
- **Initial state:** Stationary Schwarzschild black hole of mass $M$ in its rest frame ($\mathbf{P}_i = 0$, $\mathbf{J}_i = 0$).
- **Past horizon $\mathcal{H}^-$ (two distinct conditions):**
  1. *Regularity:* The metric perturbation $h_{\mu\nu}$ is smooth and regular across $\mathcal{H}^-$ (in Kruskal/regular coordinates).
  2. *No-incoming-radiation:* No free gravitational radiation emerges from $\mathcal{H}^-$ (vanishing incoming news/flux on $\mathcal{H}^-$).
- **Past null infinity $\mathscr{I}^-$:** Incoming physical Bondi news is fixed *exactly* as $N_{\text{in}}(v,\Omega) = \epsilon J(v,\Omega)$, with **no** independent $O(\epsilon^2)$ or higher incoming radiative data.
- **Final state:** Single stationary Kerr remnant of mass $M_{\text{rem}}$, intrinsic spin $\mathbf{j}$, and center-of-mass momentum $\mathbf{P}_f$ measured in the initial rest frame.

## 2. Admissible Data Space $\mathcal{J}$ & Outgoing Regularity (Assumed vs Proved)
- **Incoming space $\mathcal{J}$:** Real linear space of smooth, compactly supported (or Schwartz-class $\mathcal{S}(\mathbb{R})\otimes C^\infty(S^2)$) STF news tensors $J(v,\Omega)$ on $\mathscr{I}^-$ with $\tilde{J}(0,\Omega) = 0$ (no $O(\epsilon)$ displacement memory).
- **Outgoing regularity (explicitly ASSUMED, not proved):** We **do not** assume that Schwarzschild scattering preserves the Schwartz class (indeed, Price's-law power-law tails $u^{-p}$ at late times are not Schwartz-class). Instead, we **assume** as a perturbative regularity hypothesis that for $J \in \mathcal{J}$:
  1. The perturbative expansion $N_{\text{out}}[\epsilon J] = \epsilon RJ + \epsilon^2 B(J,J) + \epsilon^3 C_3(J,J,J) + O(\epsilon^4)$ holds in $L^2(\mathbb{R}\times S^2)$.
  2. $RJ$ and $B(J,J)$ belong to $H^1(\mathbb{R}; L^2(S^2)) \cap L^3(\mathbb{R}\times S^2)$ with $\lim_{|u|\to\infty} (RJ)(u,\Omega) = 0$ (e.g., $O(|u|^{-p})$ with $p > 1$).
- **Conditions for continuous derivative blindness:** $\int_{-\infty}^{\infty} du\, \partial_u C(X,X,X) = 0$ requires $X = RJ \in H^1(\mathbb{R}; L^4(S^2))$ (or $C^\infty$ with $X(u,\Omega) \to 0$ as $|u|\to\infty$) so that $C(X,X,X)(u)$ is absolutely continuous and vanishes at $u \to \pm\infty$.

## 3. BMS Frame Fixing, Initial Shear, and Nonradiative Charges
- **Initial shear & nonradiative charges:** At $v \to -\infty$ on $\mathscr{I}^-$, the Bondi shear vanishes ($\sigma^0(-\infty,\Omega) = 0$), and the Bondi mass/angular-momentum aspects match the stationary Schwarzschild values ($M_i = M$, $\mathbf{P}_i = 0$, $\mathbf{J}_i = 0$).
- **Matching at $i^0$ and residual BMS fixing:** Antipodal matching of BMS charges at spatial infinity $i^0$ locks the supertranslation/Lorentz frame of $\mathscr{I}^+$ to $\mathscr{I}^-$. Residual global Lorentz boosts/rotations and time translations are fixed across all runs byworking in the initial Schwarzschild rest frame with a fixed retarded-time origin $u=0$.
