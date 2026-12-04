# Phase 1 Artifact Manifest

| Gate | Evidence Paths | Notes |
|---|---|---|
| P1.1 | `literature/novelty_audit.md`, `literature/sources.csv`, `literature/equation_crosswalk.md` | Primary-source audit of Bucciotti et al. (2026), Bourg et al. (2025), Hollands-Wald-Zhang (2024), Chandrasekhar (1983), Chen & Xie (2026), Brizuela et al. (2009). |
| P1.2 | `theory/CONVENTIONS.md`, `theory/SCATTERING_PROTOCOL.md` | Full conventions, reality conditions, BMS frame matching, regularity hypotheses. |
| P1.3 | `theory/BONDI_DERIVATION.tex`, `tests/verify_phase1_algebra.py` | Bondi balance, $\mathcal{A}_2, \mathcal{A}_3, \mathcal{A}_4$, Kerr endpoint $\mathscr{S}_2, \mathscr{S}_3, \mathscr{S}_4$, polarization $\Gamma_3$. |
| P1.4 | `theory/HORIZON_DERIVATION.tex` | Raychaudhuri equation, variable nonaffinity $\kappa$, $\theta=O(\epsilon^2)$, conditional global equality. |
| P1.5 | `theory/CYCLIC_KERNEL.tex`, `tests/verify_phase1_algebra.py`, `tests/verify_phase1_algebra.log` | Cyclic kernel, even-m & odd-m (Wigner 3j) fixtures, negative controls, convergence log. |
| P1.6 | `theory/DUALITY.tex`, `tests/verify_phase1_algebra.py` | Flux-normalized duality, all-odd-order zero theorem for even-$\ell$ axial data, derivative blindness. |
| P1.7 | `theory/CLAIM_LEDGER.md` | Falsification criteria and epistemic status for all 3 pillars. |
| P1.GH | `reports/phase_01/REPORT.md`, `reports/phase_01/gates.json` | Local commit & tag verified; remote push `BLOCKED` due to missing sandbox credentials. |
