"""Phase 2 v3 normalization check: real orthonormal STF electric harmonic vs spin-weight -2 harmonic.

Claim tested (theory/P2_NORMALIZATION.md, Sec. 2):
    T^E_{lm,AB} mbar^A mbar^B = c * {}_{-2}Y_{lm},  c = 1/sqrt(2), independent of l and m,
with T^E_{lm,AB} = sqrt(2 (l-2)!/(l+2)!) * (D_A D_B - (1/2) q_AB D^2) Y_lm  (orthonormal on S^2),
mbar = (e_theta - i e_phi)/sqrt(2), and {}_{-2}Y_lm in the Goldberg / NR convention
(h_+ - i h_x = sum h_lm {}_{-2}Y_lm), evaluated by the explicit Wigner-d sum formula.
It also checks orthonormality of T^E numerically. Exits nonzero on failure.
"""
import sys
import numpy as np
import sympy as sp
from math import factorial
from scipy import integrate

th, ph = sp.symbols('theta phi', real=True)


def sYlm(s, l, m, theta, phi):
    """Goldberg et al. (1967) explicit formula, NR convention (s=-2 for h_+ - i h_x)."""
    pref = (-1) ** m * np.sqrt(factorial(l + m) * factorial(l - m) * (2 * l + 1) /
                               (4 * np.pi * factorial(l + s) * factorial(l - s)))
    tot = 0.0
    for r in range(0, l - s + 1):
        k = r + s - m
        if k < 0 or k > l + s:
            continue
        tot += (sp.binomial(l - s, r) * sp.binomial(l + s, r + s - m) * (-1) ** (l - r - s)
                * (1 / np.tan(theta / 2)) ** (2 * r + s - m))
    return float(pref) * float(tot) * np.sin(theta / 2) ** (2 * l) * np.exp(1j * m * phi)


def TE_mbar(l, m):
    Y = sp.Ynm(l, m, th, ph).expand(func=True)
    # covariant second derivatives on the unit sphere, q = diag(1, sin^2)
    Ytt = sp.diff(Y, th, 2)
    Ytp = sp.diff(Y, th, ph) - sp.cos(th) / sp.sin(th) * sp.diff(Y, ph)
    Ypp = sp.diff(Y, ph, 2) + sp.sin(th) * sp.cos(th) * sp.diff(Y, th)
    # orthonormal-frame components; trace-free part
    Dtt, Dtp, Dpp = Ytt, Ytp / sp.sin(th), Ypp / sp.sin(th) ** 2
    tr = (Dtt + Dpp) / 2
    Ett, Etp = Dtt - tr, Dtp
    N = sp.sqrt(sp.Rational(2 * factorial(l - 2), factorial(l + 2)))
    # mbar^A mbar^B E_AB with mbar=(e_t - i e_p)/sqrt2 and E trace-free:
    #   (1/2)(E_tt - E_pp) - i E_tp = E_tt - i E_tp
    contr = N * (Ett - sp.I * Etp)
    fE = sp.lambdify((th, ph), [N * Ett, N * Etp], 'numpy')
    return sp.lambdify((th, ph), contr, 'numpy'), fE


def main():
    ok = True
    rng = np.random.default_rng(7)
    pts = [(rng.uniform(0.3, 2.8), rng.uniform(0, 2 * np.pi)) for _ in range(4)]
    for (l, m) in [(2, 2), (2, -2), (2, 0), (2, 1), (4, 4), (4, -4), (4, 2), (3, 3)]:
        f, fE = TE_mbar(l, m)
        ratios = [complex(f(t, p)) / sYlm(-2, l, m, t, p) for (t, p) in pts]
        spread = max(abs(r - ratios[0]) for r in ratios)
        print(f"l={l} m={m:+d}  T^E.mbar.mbar / -2Ylm = {ratios[0]:.12f}  spread={spread:.1e}")
        if spread > 1e-9 or abs(ratios[0] - 1 / np.sqrt(2)) > 1e-9:
            ok = False
    # orthonormality of T^E for (2,2) and (4,4): int E_AB E*^AB dOmega = 1
    for (l, m) in [(2, 2), (4, 4)]:
        _, fE = TE_mbar(l, m)

        def integrand(t, p):
            a, b = fE(t, p)
            return (2 * abs(a) ** 2 + 2 * abs(b) ** 2) * np.sin(t)
        val, _ = integrate.dblquad(integrand, 0, 2 * np.pi, 0, np.pi, epsabs=1e-11)
        print(f"orthonormality l={l} m={m}: {val:.12f}")
        if abs(val - 1) > 1e-8:
            ok = False
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
