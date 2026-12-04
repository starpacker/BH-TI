#!/usr/bin/env python3
"""
Phase 3 Verification Script:
1. Verifies Wigner 3j = 1/3 in theory/BLINDNESS.tex.
2. Checks arithmetic against supplied q2, -q2^* at five historical points (archived v7 config).
3. Does not prove pole simplicity, complete-spectrum exclusion, source continuation or the withdrawn physical prediction.
"""
import math
import sympy as sp
from sympy.physics.wigner import wigner_3j

def verify_blindness_w3j():
    w = wigner_3j(2, 2, 4, 2, 2, -4)
    expected = sp.Rational(1, 3)
    assert sp.simplify(w - expected) == 0, f"Wigner 3j mismatch: {w} != {expected}"
    print(f"PASS: Wigner 3j(2,2,4; 2,2,-4) = {w} = 1/3.")

def verify_pole_separation():
    q4 = 0.809178 - 0.094164j
    q2 = 0.373672 - 0.088962j
    q2_mirror = -q2.conjugate()
    points = [
        ("V1", 0.15, 0.81),
        ("V2", 0.25, 0.81),
        ("V3_heldout", 0.20, 0.81),
        ("V4_heldout", 0.30, 0.81),
        ("V5_heldout", 0.25, 0.76),
    ]
    for pid, a, s_real in points:
        # Distance from q4 - a to q2 and -q2^*
        d1 = abs((q4 - a) - q2)
        d2 = abs((q4 - a) - q2_mirror)
        # Distance from real resonant point s_real to q4
        d_res = abs(s_real - q4)
        print(f"  {pid}: |q4-a-q2|={d1:.4f}, |q4-a+q2*|={d2:.4f}, |s_real-q4|={d_res:.4f}")
        assert d1 > 0.10 and d2 > 0.50, f"Pole too close at {pid}"
    print("PASS [ARITHMETIC_ONLY]: supplied fundamental q2/q4 values separated at five historical points; no pole simplicity, full-spectrum exclusion or source continuation proved. Route R CONDITIONAL_CANDIDATE_NOT_PROVED.")

if __name__ == '__main__':
    verify_blindness_w3j()
    verify_pole_separation()
