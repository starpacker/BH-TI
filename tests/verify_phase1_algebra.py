#!/usr/bin/env python3
"""
Independent symbolic & algebraic verification for Phase 1 derivations (Gates P1.3, P1.5, P1.6).
"""
import sympy as sp

def verify_kerr_endpoint():
    eps, M, A2, A3, A4, j2_sq, P2_sq = sp.symbols('eps M A2 A3 A4 j2_sq P2_sq', real=True, positive=True)
    A = eps**2 * A2 + eps**3 * A3 + eps**4 * A4
    Ef = M + A
    Pf_sq = eps**4 * P2_sq
    Mrem = sp.sqrt(Ef**2 - Pf_sq)
    j_sq = eps**4 * j2_sq
    chi_sq = j_sq / Mrem**4
    Sf = 2 * sp.pi * Mrem**2 * (1 + sp.sqrt(1 - chi_sq))
    Si = 4 * sp.pi * M**2
    S = sp.series(Sf - Si, eps, 0, 5).removeO()
    S2 = sp.simplify(S.coeff(eps, 2))
    S3 = sp.simplify(S.coeff(eps, 3))
    S4 = sp.simplify(S.coeff(eps, 4))
    assert sp.simplify(S2 - 8*sp.pi*M*A2) == 0, f"S2 mismatch: {S2}"
    assert sp.simplify(S3 - 8*sp.pi*M*A3) == 0, f"S3 mismatch: {S3}"
    expected_S4 = 8*sp.pi*M*A4 + 4*sp.pi*A2**2 - sp.pi*j2_sq/M**2 - 4*sp.pi*P2_sq
    assert sp.simplify(S4 - expected_S4) == 0, f"S4 mismatch: {S4}"
    print("PASS: Kerr endpoint S2, S3, S4 verified symbolically.")

def verify_polarization_estimator():
    eps = sp.Symbol('eps', real=True)
    # Generic symmetric trilinear A3 and quartic A4
    J1, J2, J3 = sp.symbols('J1 J2 J3', real=True)
    # Test on a generic cubic + quartic polynomial
    def A_func(J):
        return J**2 + sp.Rational(1, 6) * J**3 + sp.Rational(1, 24) * J**4
    total = 0
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for s3 in (-1, 1):
                total += s1 * s2 * s3 * A_func(eps * (s1*J1 + s2*J2 + s3*J3))
    est = sp.expand(total / (8 * eps**3))
    # D^3 A[0](J1, J2, J3) for J^3/6 is J1*J2*J3
    assert sp.simplify(est - J1*J2*J3) == 0, f"Polarization mismatch: {est}"
    print("PASS: 8-sign polarization estimator verified symbolically.")

def verify_derivative_blindness():
    u = sp.Symbol('u', real=True)
    X1 = sp.exp(-u**2)
    X2 = u * sp.exp(-u**2)
    # Symmetric trilinear C(X,X,X) = X1**2 * X2 -> Q(X,X) = (2/3 X1*X2, 1/3 X1**2)
    # Then (X, d/du Q(X,X)) = X1 * d/du(2/3 X1*X2) + X2 * d/du(1/3 X1**2)
    Q1 = sp.Rational(2, 3) * X1 * X2
    Q2 = sp.Rational(1, 3) * X1**2
    integrand = sp.simplify(X1 * sp.diff(Q1, u) + X2 * sp.diff(Q2, u))
    C = X1**2 * X2
    assert sp.simplify(integrand - sp.Rational(2, 3) * sp.diff(C, u)) == 0
    integral = sp.integrate(integrand, (u, -sp.oo, sp.oo))
    assert integral == 0
    print("PASS: Derivative blindness identity verified symbolically.")

if __name__ == '__main__':
    verify_kerr_endpoint()
    verify_polarization_estimator()
    verify_derivative_blindness()
