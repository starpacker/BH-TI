# Literature & Novelty Audit (Phase 1 — Gate P1.1)

**Audit Date:** 2026-12-04  
**Search Scope:** arXiv (gr-qc, hep-th), APS (PRL, PRD), INSPIRE/web search for:
- `nonlinear black hole absorption cubic energy flux second-order scattering Schwarzschild`
- `"Second-order scattering response of a Schwarzschild black hole" Bucciotti 2609.20934`
- `"Quadratic Quasinormal Mode Dependence on Linear Mode Parity" Bourg PRL 2025`
- `"Entropy of dynamical black holes" Hollands Wald Zhang 2024 PRD 110 024070`
- `"Volterra" identifiability nonlinear system "energy" OR "absorption" OR "phaseless"`
- `"Chandrasekhar" "Darboux" Regge-Wheeler Zerilli reflection transmission phase`

**Limitation Statement:** No literature search can exhaustively prove novelty. This audit establishes that, as of 2026-12-04, no retrieved primary source combines (1) a full cyclic cubic absorption parity-defect witness in physical Bondi news, (2) a Schwarzschild-specific continuous-frequency identifiability/obstruction theorem from cubic absorption, and (3) an exact continuous response-level blindness theorem paired with non-symmetry pure-GR input degeneracy witnesses.

---

## Pillar-by-Pillar Comparison

### Pillar 1: GR-Specific Degeneracy Breaking (Cubic Absorption Parity Defect)
- **Closest Competing Claims:**
  1. **Bucciotti et al. (2026), arXiv:2609.20934v2:** Computes the second-order scattering response $Q_{\text{in}}, Q_{\text{out}}$ of a Schwarzschild black hole for $(2,2)+(2,2)\to(4,4)$ and other channels, including parity dependence (EEE vs BBB vs mixed) and v2 corrected metric reconstruction + time-domain validation.
     - *Overlap:* Uses the same second-order Schwarzschild scattering physics and parity-dependent quadratic response.
     - *Difference:* Bucciotti et al. compute the *scattered waveform amplitude* $Q_{\text{in}}/Q_{\text{out}}$ at sum frequencies; they do **not** formulate the *cubic absorption functional* $\mathcal{A}_3[J] = -2\langle RJ, B(J,J)\rangle_{\text{rad}}$, do **not** sum the three cyclic feedback terms (sum + two difference frequencies) required for total energy absorption, and do **not** prove the flux-matched Chandrasekhar parity defect $\mathfrak{D}_3[J] = \mathcal{A}_3[J] - \mathcal{A}_3[\mathcal{D}J]$ or the all-odd-order vanishing theorem for even-$\ell$ axial data.
  2. **Bourg et al. (2025), PRL 134, 061401:** Shows that the QQNM/QNM amplitude ratio depends on the even/odd parity ratio of linear QNMs.
     - *Overlap:* Parity dependence of quadratic GR perturbations.
     - *Difference:* Ringdown QNMs only, not finite-energy scattering absorption or cubic energy balance.
- **Assessment:** Genuine novelty gap exists, **conditional** on Phase 2/5 showing that the full cyclic sum $K$ does not identically cancel for EEE while vanishing by parity for BBB.

### Pillar 2: Continuous-Frequency Identifiability
- **Closest Competing Claims:**
  1. **Bucciotti et al. (2026) & Chen & Xie (2026, arXiv:2610.27048v2):** Compute forward nonlinear scattering kernels and low-frequency $\omega^2$ scaling / QNM pole structure.
  2. **Volterra GFRF / Nonlinear System Identification:** General multi-sine frequency separation and kernel non-uniqueness under permutation.
- **Assessment:** None of the retrieved sources solve the *inverse problem* of reconstructing $B(\omega_1,\omega_2)$ from total cubic absorption $\mathcal{A}_3$ (which mixes three cyclic channels) using Schwarzschild-specific analytic/asymptotic structure.

### Pillar 3: Information Loss (Response-Level Blindness & Pure-GR Input Degeneracy)
- **Closest Competing Claims:**
  1. **Hollands, Wald, Zhang (2024), PRD 110, 024070:** Defines dynamical black hole entropy $S[C] = A[C]/4 - \frac{1}{4}\int_C V\vartheta$ to leading order.
     - *Overlap:* Horizon area/entropy vs dynamical perturbations.
     - *Difference:* Our work studies *classical scattering information* in asymptotic Bondi news and endpoint area $\mathscr{S}_2, \mathscr{S}_3, \mathscr{S}_4$, explicitly noting that $\mathscr{S}_3 = 8\pi M \mathcal{A}_3$ carries no independent entropy information beyond absorbed energy.
  2. **General Volterra null-space:** Generic finite-dimensional rank counting is standard; our proposed **continuous** total-derivative deformation $\delta B(J,J) = \lambda M \partial_u Q(RJ,RJ)$ and pure-GR non-symmetry input degeneracy witnesses (D2) are not found in the retrieved GR literature.
