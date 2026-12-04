# Literature & Novelty Audit (Phase 1 — Gate P1.1, Revised)

**Audit Date:** 2026-12-04  
**Search Queries Executed:**
1. `"Second-order scattering response of a Schwarzschild black hole" Bucciotti 2609.20934`
2. `"Quadratic Quasinormal Mode Dependence on Linear Mode Parity" Bourg PRL 2025`
3. `"Entropy of dynamical black holes" Hollands Wald Zhang 2024 PRD 110 024070`
4. `nonlinear black hole absorption cubic energy flux second-order scattering Schwarzschild`
5. `"Volterra" identifiability nonlinear system "energy" OR "absorption" OR "phaseless"`
6. `"Chandrasekhar" "Darboux" Regge-Wheeler Zerilli reflection transmission phase`

**Inspected Primary Sources & Versions:**
- **S1:** S. Chandrasekhar, *The Mathematical Theory of Black Holes* (1983).
- **S2:** K. Glampedakis, A. D. Johnson, D. Kennefick, *Darboux transformation in black hole perturbation theory*, PRD 96, 024036 / arXiv:1702.06459 (2017), Eqs. (22)–(29), (33).
- **S3:** P. Bourg et al., *Quadratic Quasinormal Mode Dependence on Linear Mode Parity*, PRL 134, 061401 (2025-02-14).
- **S4:** B. Bucciotti, J. Redondo-Yuste, Z. Zhong, A. Kuntz, V. Cardoso, *Second-order scattering response of a Schwarzschild black hole*, arXiv:2609.20934v2 (2026-10-05) & `BlackHoleNonlinearities.jl`.
- **S5:** J. Chen, Y.-C. Xie, *Nonlinear Response of Schwarzschild Black Holes at Arbitrary Perturbative Order*, arXiv:2610.27048v2 (2026-10-21), Eq. (30) & Table II.
- **S6:** S. Hollands, R. M. Wald, V. G. Zhang, *Entropy of dynamical black holes*, PRD 110, 024070 / arXiv:2402.00818v2 (2024-07-25), Eqs. (1), (5), (17)–(18).
- **S7:** D. Brizuela, J. M. Martín-García, M. Tiglio, *Complete gauge-invariant formalism for arbitrary second-order perturbations of a Schwarzschild black hole*, PRD 80, 024021 (2009-07-17).
- **S8:** C. R. T. Jones, M. S. Ruf, *Absorptive Effects and Classical Black Hole Scattering*, arXiv:2310.00069v2 (2024-03-03), Eq. (6).

**Limitation Statement:** No literature search can exhaustively prove novelty. All assessments below are conditional on the retrieved primary sources as of 2026-12-04.

---

## Pillar-by-Pillar Equation-Level Comparison

### Pillar 1: GR-Specific Degeneracy Breaking ($\mathfrak{D}_3[J] = \mathcal{A}_3[J] - \mathcal{A}_3[\mathcal{D}J]$)
1. **Closest Existing Mathematical Result:** Bucciotti et al. (S4, arXiv:2609.20934v2) compute the second-order scattering coupling $Q_{\text{in}} = G_N M \mathcal{A}^{(2)}_{\text{out}} / (\mathcal{A}^{(1)}_{\text{in},1}\mathcal{A}^{(1)}_{\text{in},2})$ for $(2,2)+(2,2)\to(4,4)$ in EEE, BBB, and mixed parity channels.
2. **Assumptions & Equations:** S4 works in the frequency domain with $r_* = r + 2\ln(r/2-1)$, strain amplitudes $\mathcal{A} = \frac{\mu\lambda}{2}(A_+ \mp i A_-)$, and computes the sum-frequency ($\omega_1+\omega_2$) outgoing amplitude. S8 (Jones & Ruf, Eq. 6) gives only linear low-frequency absorption cross sections $\sigma_{\text{abs}}(\omega) \propto \omega^4$.
3. **Does Our Result Follow Directly?** **No.** S4 provides the forward quadratic amplitude $Q_{\text{in}}$, not the cubic energy absorption $\mathcal{A}_3 = -2\langle RJ, B(J,J)\rangle_{\text{rad}}$. Neither S4 nor S5 (Chen & Xie) evaluates the **three-term cyclic sum** $K = C^{(1)} + C^{(2)} + C^{(3)}$ (which couples sum-frequency $\omega_1+\omega_2$ and two difference-frequency $\omega_1-\omega_3$, $\omega_2-\omega_3$ channels) nor proves whether $K$ survives cyclic cancellation.
4. **Additional Physical Analysis Required:** Convert S4's strain-normalized $Q_{\text{in}}$ to physical Bondi news $B$, include both difference-frequency feedback terms $C^{(1)}, C^{(2)}$, and test whether $K_{EEE} \neq 0$ while $K_{BBB} = 0$ (all-odd-order parity theorem).
5. **Remaining Novelty Risks:** If an exact cyclic Ward/energy-conservation identity in GR forces $K_{EEE} \equiv 0$, Pillar 1 would be falsified. No such identity was found in S4, S5, S7, or S8.

### Pillar 2: Continuous-Frequency Identifiability
1. **Closest Existing Mathematical Result:** Volterra Generalized Frequency Response Function (GFRF) identification (S9) and S4/S5 forward kernels.
2. **Assumptions & Equations:** S9 considers general multi-sine probing where frequency separation isolates $n$-th order GFRFs directly from output spectra, whereas our observable is the **scalar** total absorbed energy $\mathcal{A}_3$, which sums three cyclic terms $C^{(1)}+C^{(2)}+C^{(3)}$.
3. **Does Our Result Follow Directly?** **No.** Standard Volterra identification measures the full output waveform $N_{\text{out}}(\omega)$, not the contracted scalar $\mathcal{A}_3$.
4. **Additional Physical Analysis Required:** Prove either a Schwarzschild-specific controlled-limit reconstruction (Route R) or a Schwarzschild-specific obstruction (Route O) using RW/Zerilli asymptotics and QNM/low-frequency structure.
5. **Remaining Novelty Risks:** If only generic finite-dimensional rank counting is achieved without using Schwarzschild-specific analytic structure, the result would not meet PRL novelty.

### Pillar 3: Information Loss (Continuous Derivative Blindness & Pure-GR Input Degeneracy)
1. **Closest Existing Mathematical Result:** Hollands–Wald–Zhang (S6, PRD 110, 024070, Eq. 1) on dynamical black hole entropy $S[C] = A[C]/4 - \frac{1}{4}\int_C V\vartheta$ (equal to $1/4$ of the apparent horizon area to leading order), and generic energy-preserving/orthogonal-complement deformations in nonlinear Volterra/operator theory.
2. **Assumptions & Equations:** S6 establishes a local physical-process first law (Eq. 5) and second law (Eqs. 17–18), where for vacuum perturbations the leading-order entropy change occurs at second order via the modified canonical energy flux. It does not construct continuous-time total-derivative deformations $\delta B = \lambda M \partial_u Q(RJ,RJ)$ in Bondi news or non-symmetry pure-GR input degeneracies (D2).
3. **Does Our Result Follow Directly?** **No.**
4. **Additional Physical Analysis Required:** Prove continuum blindness on $\mathcal{J}$ (Phase 3) and construct explicit non-symmetry pure-GR histories with equal $\mathcal{A}_2, \mathcal{A}_3$ and distinct $B(J,J)$ (Phase 5).
5. **Remaining Novelty Risks:** Energy-preserving nonlinear response transformations ($\langle RJ, \delta B(J,J)\rangle = 0$) and non-uniqueness in scalar inverse problems are mathematically natural; we do **not** claim this general mathematical construction is independently PRL-level. Deeper originality investigation continues in Phase 3, and $\delta B$ is strictly labeled `RESPONSE_LEVEL_NOT_GR`.

**Note on Parity Channels in S4 (Bucciotti et al. 2026):** For even-$\ell$ parents $(2,2)+(2,2)\to(4,4)$, **EEE** and **BBE** are parity-allowed ($p_1 p_2 p_3 (-1)^{\ell_1+\ell_2+\ell_3} = +1$), whereas **BBB** and **EEB** are parity-forbidden ($-1$).
