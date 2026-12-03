# Conventions Ledger (Phase 1 — Gate P1.2)

## 1. Units and Background
- Geometric units: $G = c = \hbar = k_B = 1$. Background Schwarzschild mass $M = 1$ (kept symbolically as $M$ in derivations where scaling matters).
- Signature: $(-,+,+,+)$.
- Tortoise coordinate: $r_* = r + 2M \ln\left(\frac{r}{2M} - 1\right)$.
- Retarded time at $\mathscr{I}^+$: $u = t - r_*$. Advanced time at $\mathscr{I}^-$: $v = t + r_*$.

## 2. Fourier Transform & Reality Conventions
For any real-valued time-domain field $f(u)$ in $L^1(\mathbb{R}) \cap C^\infty$:
$$\tilde{f}(\omega) = \int_{-\infty}^{\infty} e^{+i\omega u} f(u)\,du, \qquad f(u) = \int_{-\infty}^{\infty} \frac{d\omega}{2\pi} e^{-i\omega u} \tilde{f}(\omega).$$
**Reality condition:** $\tilde{f}(-\omega) = \tilde{f}^*(\omega)$.
**Plancherel identity:**
$$\int_{-\infty}^{\infty} f(u) g(u)\,du = \int_{-\infty}^{\infty} \frac{d\omega}{2\pi} \tilde{f}^*(\omega)\tilde{g}(\omega) = \int_{-\infty}^{\infty} \frac{d\omega}{2\pi} \tilde{f}(-\omega)\tilde{g}(\omega).$$

## 3. Tensor Spherical Harmonics & Parity
On the unit 2-sphere $(S^2, \gamma_{AB})$ with covariant derivative $D_A$ and Levi-Civita tensor $\epsilon_{AB}$:
- Polar (electric, $p = +1$, $E$) and Axial (magnetic, $p = -1$, $B$) orthonormal symmetric trace-free (STF) tensor harmonics $T^{(p)}_{\ell m\, AB}(\Omega)$ satisfy:
  $$\int_{S^2} T^{(p)}_{\ell m\, AB}(\Omega)\, T^{(p')*}_{\ell' m'\, AB}(\Omega)\,d\Omega = \delta_{pp'}\delta_{\ell\ell'}\delta_{mm'}.$$
- **Conjugation / Reality:**
  $$T^{(p)*}_{\ell m\, AB}(\Omega) = (-1)^m T^{(p)}_{\ell, -m\, AB}(\Omega).$$
- **Parity under antipodal map $\Omega \mapsto -\Omega$:**
  $$T^{(p)}_{\ell m\, AB}(-\Omega) = p\,(-1)^\ell T^{(p)}_{\ell m\, AB}(\Omega), \qquad p = +1\text{ (E)},\quad p = -1\text{ (B)}.$$
- **Real-field mode expansion** of incoming/outgoing Bondi news $N_{AB}$:
  $$N_{AB}(u,\Omega) = \sum_{p\in\{E,B\}} \sum_{\ell\ge 2} \sum_{m=-\ell}^{\ell} \int_{-\infty}^{\infty}\frac{d\omega}{2\pi}\, e^{-i\omega u}\, \tilde{N}_{p\ell m}(\omega)\, T^{(p)}_{\ell m\, AB}(\Omega),$$
  with reality condition:
  $$\tilde{N}^*_{p\ell m}(\omega) = (-1)^m \tilde{N}_{p\ell,-m}(-\omega).$$

## 4. Radiative Inner Product & No-Factorial Expansion
- Radiative inner product on real STF news tensors:
  $$\langle X, Y \rangle_{\text{rad}} = \frac{1}{32\pi} \int_{-\infty}^{\infty} du \int_{S^2} d\Omega\, X_{AB}(u,\Omega)\, Y^{AB}(u,\Omega).$$
  In frequency/mode space:
  $$\langle X, Y \rangle_{\text{rad}} = \frac{1}{32\pi} \sum_{p,\ell,m} \int_{-\infty}^{\infty} \frac{d\omega}{2\pi}\, \tilde{X}^*_{p\ell m}(\omega)\, \tilde{Y}_{p\ell m}(\omega).$$
- Perturbative expansion of outgoing Bondi news for incoming news $N_{\text{in}} = \epsilon J$:
  $$N_{\text{out}}[\epsilon J] = \epsilon R J + \epsilon^2 B(J,J) + \epsilon^3 C_3(J,J,J) + O(\epsilon^4),$$
  where $R$ is the linear reflection operator and $B$ is the **symmetric bilinear** second-order news response ($B(X,Y) = B(Y,X)$).
