# Analytic Structure of the Schwarzschild Cyclic Kernel (`theory/ANALYTIC_STRUCTURE.md`)

## 1. Frequency Parameterization
Fix $\omega_1 = a \in \mathbb{R} \setminus \{0\}$ and set $\omega_2 = s - a$, $\omega_3 = -s$ for $s \in \mathbb{C}$, so $\omega_1 + \omega_2 + \omega_3 = 0$. The complete physical cyclic kernel for $(2,2)+(2,2)\leftrightarrow(4,4)$ EEE is:
$$K(a, s-a, -s) = C_1(a,s) + C_2(a,s) + C_3(a,s),$$
where:
- $C_3(a,s) = -R_4(-s)\, \mathcal{B}^{(4,4)}_{(2,2)(2,2)}(a, s-a)$ (sum-frequency $\ell=4$ output),
- $C_1(a,s) = -R_2(a)\, \mathcal{B}^{(2,-2)}_{(2,2)(4,-4)}(s-a, -s)$ (difference-frequency $\ell=2$ output),
- $C_2(a,s) = -R_2(s-a)\, \mathcal{B}^{(2,-2)}_{(2,2)(4,-4)}(a, -s)$ (difference-frequency $\ell=2$ output).

## 2. Jost Denominators, QNM Poles, and Branch Cuts
For each multipole $\ell \in \{2,4\}$ on Schwarzschild ($M=1$), the Zerilli potential $V_\ell^{(+)}(r)$ has:
- Exponential decay $O(e^{r_*/(2M)})$ as $r_* \to -\infty$ ($\mathcal{H}^+$),
- Long-range Coulombic/centrifugal tail $V_\ell^{(+)}(r) = \frac{\ell(\ell+1)}{r^2} + O\left(\frac{\ln r}{r^3}\right)$ as $r_* \to +\infty$ ($\mathscr{I}^+$).

Consequently, on the physical sheet ($\operatorname{Im} \omega > 0$) continued to the lower half-plane ($\operatorname{Im} \omega < 0$) across the positive real axis:
1. **Branch point at $\omega = 0$:** Due to the $1/r^2$ and $M\ln r / r^3$ tail, the Jost solution $f_+(\omega, r_*)$ has a logarithmic branch point at $\omega = 0$, with a branch cut placed along the negative imaginary axis $-i[0,\infty)$.
2. **Retarded QNM poles:** The Wronskian $W_\ell(\omega) = 2i\omega / T_\ell(\omega)$ vanishes at the discrete Schwarzschild quasinormal mode frequencies $\omega_{\ell n}$ ($\operatorname{Re} \omega_{\ell n} > 0$, $\operatorname{Im} \omega_{\ell n} < 0$) and their mirrored partners $-\omega_{\ell n}^*$ ($\operatorname{Re}(-\omega_{\ell n}^*) < 0$, $\operatorname{Im}(-\omega_{\ell n}^*) < 0$).
   - For $\ell=4, n=0$: $M q_4 \approx 0.809178 - 0.094164i$.
   - For $\ell=2, n=0$: $M q_2 \approx 0.373672 - 0.088962i$.
3. **Contracted reflection factors:** $R_\ell(\omega) = A_{\text{out}}(\omega)/A_{\text{in}}(\omega)$ has simple poles at $\omega = \omega_{\ell n}$ and $-\omega_{\ell n}^*$, and is holomorphic away from QNM poles and the $\omega=0$ branch cut.

## 3. Radial Source Integral Continuation (Contour Deformation)
For $\operatorname{Im} s < 0$, the homogeneous modes $e^{+i s r_*}$ grow exponentially as $r_* \to +\infty$ on the real $r_*$ contour. To continue the radial Green's function integral
$$\mathcal{B}(a, s-a) \propto \frac{1}{W_4(s)} \int_{-\infty}^{+\infty} \psi_{4,\text{hor}}(s, r_*)\, S^{(2)}(a, s-a; r_*)\, dr_*$$
into a neighborhood $D$ of $s = q_4$ ($\operatorname{Im} q_4 < 0$):
- Deform the $r_* \to +\infty$ integration contour into the upper-half $r_*$-plane: $r_* = R_0 + e^{+i\theta}\rho$ ($\theta \in (0, \pi/2)$) so that $e^{+i s r_*} = e^{+i s R_0} e^{i s e^{i\theta}\rho}$ decays exponentially for $\arg(s) + \theta \in (0, \pi)$.
- Near $\mathcal{H}^+$ ($r_* \to -\infty$), deform $r_* \to -\infty$ into the lower-half $r_*$-plane ($r_* = -R_0 - e^{-i\theta}\rho$) so $e^{-i s r_*}$ decays exponentially.
- Because $V_\ell^{(+)}(r)$ and the second-order Einstein source $S^{(2)}$ are analytic in $r_*$ in a strip/sector around $\mathbb{R}$ away from $r=0$ and $r=2M$, the deformed integral is holomorphic in $s \in D$, and all singularities of $C_3(a,s)$ in $D$ arise solely from $1/W_4(s)$ and $R_4(-s)$.
- **Regularization independence:** Subtracting a $1/r$ asymptotic counterterm on the real contour or evaluating via complex-$r_*$ contour deformation yields the identical meromorphic continuation, so the residue at $s = q_4$ is independent of admissible regularization choices.
