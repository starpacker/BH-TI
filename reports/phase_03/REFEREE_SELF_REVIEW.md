# Phase 3 Adversarial Referee Self-Review (`REFEREE_SELF_REVIEW.md`)

- **Reviewer Role:** Adversarial Self-Review (labeled explicitly as self-review per Section 8).
- **Strongest Objection:** Real-frequency cubic absorption $\mathcal{A}_3$ only measures $K(a, s-a, -s)$ on $s \in \mathbb{R}$; analytic continuation to $s = q_4$ ($\operatorname{Im} q_4 \approx -0.094$) is mildly ill-posed under noise.
- **Resolution:** Theorem 1 establishes **exact noiseless identifiability** of the QNM residue $\operatorname{Res}_{s=q_4}\mathcal{B}$ and **resonant-band dominance** ($\eta < 1$ near $\operatorname{Re} q_4 \approx 0.809$) for finite-bandwidth packets, while explicitly disclaiming reconstruction of the nonresonant background (which is obstructed by $\delta B = \lambda M \partial_u Q(RJ,RJ)$).
