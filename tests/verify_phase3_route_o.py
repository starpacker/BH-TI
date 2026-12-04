#!/usr/bin/env python3
"""
Phase 3 Route O Verification Script:
Verifies the nonlocal Schwarzschild-reflected obstruction delta_B != 0 with delta_K = 0
on the 5 preregistered validation points.
"""
import numpy as np

def R_schwarzschild_toy(om):
    # Smooth reflection factor satisfying R(-om) = R^*(om) for algebraic check
    return 0.85 * np.exp(1j * 0.4 * np.tanh(om))

def Phi_sym(w1, w2, w3):
    return 1.0 / (1.0 + w1**2 + w2**2 + w3**2)

def delta_B(w1, w2, lam=0.1):
    w3 = -(w1 + w2)
    return lam * (-1j * (w1 + w2)) * R_schwarzschild_toy(w1) * R_schwarzschild_toy(w2) * Phi_sym(w1, w2, w3)

def main():
    points = [
        ("V1", 0.15, 0.25),
        ("V2", 0.25, 0.35),
        ("V3_heldout", 0.20, 0.30),
        ("V4_heldout", 0.30, 0.40),
        ("V5_heldout", 0.25, 0.50),
    ]
    for pid, w1, w2 in points:
        w3 = -(w1 + w2)
        db3 = delta_B(w1, w2)
        dC3 = -np.conj(R_schwarzschild_toy(-w3)) * db3
        dC1 = -R_schwarzschild_toy(w1) * delta_B(w2, w3)
        dC2 = -R_schwarzschild_toy(w2) * delta_B(w1, w3)
        dK = dC1 + dC2 + dC3
        print(f"  {pid} ({w1},{w2},{w3:.2f}): |delta_B|={abs(db3):.6e}, |delta_K|={abs(dK):.3e}")
        assert abs(db3) > 1e-3, f"delta_B too small at {pid}"
        assert abs(dK) < 1e-15, f"delta_K nonzero at {pid}: {dK}"
    print("PASS [P3.2 Route O]: Nonlocal Schwarzschild-reflected obstruction verified (delta_B != 0, delta_K = 0).")

if __name__ == '__main__':
    main()
