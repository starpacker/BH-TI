# Adversarial Counterexample Search (`theory/COUNTEREXAMPLES.md` — Gate P3.4)

## 1. Candidate Counterexamples & Resolution Status

| Risk / Candidate Counterexample | Affected Theorem | Resolution Status | Narrowest Valid Statement |
|---|---|---|---|
| **Shared $\ell=2$ QNM poles** ($s - a = q_2$) | Route R (`IDENTIFIABILITY.tex`) | **Resolved** by restricting $a \in \mathbb{R}\setminus\{0\}$ such that $q_4 - a \neq \omega_{2,n}, -\omega_{2,n}^*$. | Holds for generic $a$ (e.g., $a \in [0.10, 0.35]$) away from the discrete set $\{q_4 - \omega_{2,n}\}$. |
| **Coincident source-integral singularities** | Route R | **Resolved** by complex-$r_*$ contour deformation ($r_* \to \pm e^{i\theta}\infty$); integrand is analytic in $s \in D_\delta(q_4)$. | Residue at $s = q_4$ is independent of admissible regularization. |
| **Reflection zeros** ($R_4(-q_4) = 0$) | Route R | **Resolved** because $\operatorname{Im}(-q_4) > 0$ lies in the physical upper half-plane where Schwarzschild has no bound states. | $R_4(-q_4) \neq 0$ and is finite. |
| **Soft-frequency / $\omega=0$ branch cut** | Route R | **Resolved** by keeping $a \neq 0$ and $s \in D_\delta(q_4)$ ($\operatorname{Re} q_4 \approx 0.809 \gg 0$), away from the $-i[0,\infty)$ branch cut. | Does not apply at $s = 0$ or $a = 0$. |
| **Analytic continuation instability** | Route R (practical) | **Acknowledged limitation:** Continuation from $\mathbb{R}$ to $\operatorname{Im} q_4 \approx -0.094$ is mildly ill-posed under high-frequency noise. | Exact noiseless identifiability holds; finite-precision requires resonant-band $\eta < 1$ or analytic priors. |
| **Derivative blindness $\delta B = \lambda M \partial_u Q(RJ,RJ)$** | Route R / P3.3 | **Resolved:** $\delta B$ is entire in $\omega_1+\omega_2$, so $\operatorname{Res}_{s=q_4} \delta B = 0$; it does not affect the QNM residue! | Affects nonresonant background only (`RESPONSE_LEVEL_NOT_GR`). |

## 2. Failed Conjectures Recorded
- **Failed Conjecture 1:** *“$K(a, s-a, -s)$ reconstructs the full nonresonant background $\mathcal{B}(a, s-a)$.”* **Refuted** by $\delta B = \lambda M \partial_u Q(RJ,RJ)$ (which is entire in $s$ and invisible to $\mathcal{A}_3$). Only the **QNM residue** $\operatorname{Res}_{s=q_4}\mathcal{B}$ is uniquely isolated by Theorem 1.
