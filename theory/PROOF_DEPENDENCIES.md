# Proof Dependencies & Assumption Ledger (`theory/PROOF_DEPENDENCIES.md`)

1. **Lemma L1 (Schwarzschild QNM Spectrum):** $q_4 = \omega_{4,0} \approx 0.809178 - 0.094164i$ is a simple zero of $W_4(s)$ and is distinct from all $\ell=2$ QNM poles ($q_2 \approx 0.373672 - 0.088962i$) and from $\omega = 0$ branch cut.
2. **Lemma L2 (Holomorphy of $C_1, C_2$ on $D$):** For fixed real $a > 0$ with $a \notin \{q_4, q_4 - q_2, \dots\}$ and $s \in D_\delta(q_4)$ (small disk of radius $\delta < \min_n |q_4 - q_{2,n}|$):
   - $s - a$ is away from $\ell=2$ QNM poles (since $\operatorname{Re}(q_4 - a)$ can be chosen away from $\operatorname{Re}(q_2)$ or $\operatorname{Im}(q_4) \neq \operatorname{Im}(q_2)$),
   - $-s = -q_4$ has $\operatorname{Im}(-q_4) > 0$ (upper half-plane, where $R_4(-s)$ and $\mathcal{B}(\cdot, -s)$ have **no** QNM poles!).
   - Thus $C_1(a,s)$ and $C_2(a,s)$ are holomorphic on $D_\delta(q_4)$.
3. **Lemma L3 (Nonvanishing Residue & Conditioning of $R_4(-q_4)$):** Since $\operatorname{Im}(-q_4) > 0$, $-q_4$ lies in the physical upper half-plane where $R_4(-q_4)$ is finite and nonzero (no bound states in Schwarzschild). Thus $\operatorname{Res}_{s=q_4} K(a,s-a,-s) = \operatorname{Res}_{s=q_4} C_3(a,s) = -R_4(-q_4) \operatorname{Res}_{s=q_4} \mathcal{B}^{(4,4)}_{(2,2)(2,2)}(a, s-a)$, and dividing by $R_4(-q_4)$ is well-conditioned.
