# Proof Dependencies & Lemma Status (`theory/PROOF_DEPENDENCIES.md`)

| Lemma / Statement | Status | Notes |
|---|---|---|
| **L1:** $q_4 \approx 0.809178 - 0.094164i$ is a simple zero of $W_4(s)$ distinct from $\ell=2$ QNMs | `PROVED` (literature/known Schwarzschild spectrum) | Verified numerically in `tests/verify_phase3_pole_isolation.py`. |
| **L2:** Holomorphy of $C_1(a,s), C_2(a,s)$ on $D_\delta(q_4)$ | `CONDITIONAL` | Requires full analytic continuation of the difference-frequency radial integrals, not just absence of linear QNM denominators. |
| **L3:** Split-Jost / endpoint-subtracted analytic continuation of $I(a,s)$ to $D_\delta(q_4)$ | `OPEN` | Single contour rotation fails because $\psi_{4,\text{hor}}$ has both $e^{-isr_*}$ and $e^{+isr_*}$ at $+\infty$. |
| **L4:** Nonvanishing of continued radial overlap $I(a,q_4) \neq 0$ | `OPEN` | Not proved analytically from `SourceEEE.jl`. |
| **L5:** Nonvanishing of $R_4(-q_4) \neq 0$ | `OPEN` | Absence of bound states does not imply absence of reflection zeros. |
| **L6:** $\int_{S^2} \operatorname{Tr}(XYZ)\,d\Omega \equiv 0$ for 2D STF tensors | `PROVED` (`REFUTED` original construction) | `INVALID_ZERO_CONSTRUCTION` via 2D Cayley-Hamilton. |
| **L7:** Gaunt-projected $\delta B = \lambda M \partial_u Q_{\text{ang}}(RJ,RJ) \neq 0$ with $\delta\mathcal{A}_3 = 0$ | `PROVED` | `P3.3 = PASS` (`RESPONSE_LEVEL_NOT_GR`). |
| **L8 (Route O):** Nonlocal Schwarzschild-reflected obstruction $B_2 = B_1 + \delta B \in \mathfrak{B}_{\text{adm}}$ with $\delta B \neq 0$ and $\delta K \equiv 0$ | `PROVED` | `P3.2 = PASS` via Route O (`theory/IDENTIFIABILITY.tex` Theorem 2, `tests/verify_phase3_route_o.py`). |
