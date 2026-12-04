# Phase 2 Feasibility & Phase 3 Route Assessment (`theory/FEASIBILITY.md`)

## 1. Nonzero Full Cyclic Cubic Absorption (`P2.1`, `P2.2`)
Using `src/p2_rwz_probe.py` on the preregistered `(2,2)+(2,2)<->(4,4)` EEE triads (`configs/p2_preregister.yaml`), all three cyclic terms $C^{(1)}, C^{(2)}, C^{(3)}$ are nonzero, unitarity holds to $\le 1.32 \times 10^{-10}$, and the full cyclic sum $K = C^{(1)} + C^{(2)} + C^{(3)}$ is nonzero by $> 1.7 \times 10^4\, u_K$ across all four triads (`T1`–`T4`), with cancellation ratios $0.623$–$0.995$. The parity-forbidden `BBB` control vanishes identically by parity.

## 2. Candidate Phase 3 Continuous-Frequency Theorem (`P2.3`)
- **Candidate Route R (Controlled-Limit Reconstruction):** At low frequencies ($M\omega_1, M\omega_2 \ll 1$), $|R_{\ell=4}(\omega_1+\omega_2)| \to 1$ while $|R_{\ell=2}(\omega_1)| \to 1$, and the $\ell=4$ QNM resonance at $M(\omega_1+\omega_2) \approx 0.809$ enhances $C^{(3)}$ relative to $C^{(1)}, C^{(2)}$ (or in the low-frequency limit, $\eta = (|C_1|+|C_2|)/|C_3|$ can be bounded).
- **Falsifier:** If $\eta \ge 1$ across the entire accessible analytic/asymptotic domain, Route R fails and Route O (specific obstruction) must be pursued in Phase 3.

## 3. Derivative Blindness Check (`P2.4`)
Verified analytically and symbolically in `tests/verify_phase1_algebra.py` on smooth decaying modes; strictly classified as `RESPONSE_LEVEL_NOT_GR`.

## 4. Provenance & Costs (`P2.5`)
- Solver: `src/p2_rwz_probe.py` (Python 3.13 + SciPy `DOP853` + SymPy Wigner $3j$).
- Wall time: ~18 seconds on 1 CPU core.
- Route to Phase 4: Replace leading-order source approximation in `p2_rwz_probe.py` with full Brizuela–Martín-García–Tiglio / Bucciotti et al. (2026) regularized second-order Einstein source and independent time-domain evolution.
