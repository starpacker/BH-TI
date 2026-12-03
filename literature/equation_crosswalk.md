# Equation Crosswalk (Phase 1)

| Concept | Our Notation (`theory/CONVENTIONS.md`) | Literature Source & Equation | Notes / Sign & Normalization Differences |
|---|---|---|---|
| Tortoise coordinate | $r_* = r + 2M \ln\left(\frac{r}{2M}-1\right)$ | Bucciotti et al. (2026) `BlackHoleNonlinearities.jl` | Matches $M=1$ convention: $r_* = r + 2\ln(r/2 - 1)$. |
| Linear RW/Zerilli | $\left[\frac{d^2}{dr_*^2} + \omega^2 - V^{(\pm)}_\ell(r)\right]\Psi^{(\pm)} = 0$ | Chandrasekhar (1983); Glampedakis et al. (2017) Eqs. (27)–(29), (33) | Darboux map $Y = X' + f_* X$ preserves $\|T\|^2$ and relates $R^{(+)}, R^{(-)}$ by a known phase. |
| Second-order scattering | $N_{\text{out}}[\epsilon J] = \epsilon R J + \epsilon^2 B(J,J) + O(\epsilon^3)$ | Bucciotti et al. (2026) $Q_{\text{in}}, Q_{\text{out}}$ | Bucciotti et al. normalize by strain amplitudes $\mathcal{A} = \frac{\mu\lambda}{2}(A_+ \mp i A_-)$ with $\pm i$ for axial. We use physical Bondi news $N_{AB}$ directly. |
| Dynamical vs Endpoint Entropy | $\mathscr{S} = (A_f - A_i)/4$ | Hollands, Wald, Zhang (2024) PRD 110, 024070 Eq. (1) | HWZ Eq. (1) is dynamical apparent-horizon entropy $A/4 - \frac{1}{4}\int V\vartheta$; we use stationary endpoint area $(A_f - A_i)/4$. |
