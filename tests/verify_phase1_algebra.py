#!/usr/bin/env python3
"""
Independent symbolic & algebraic verification for Phase 1 derivations (Gates P1.3, P1.5, P1.6).
Includes a multi-mode, signed-frequency, complex-phase algebraic test fixture for P1.5
(strictly an algebraic validation, NOT a pure-GR witness).
"""
import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_3j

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
    assert sp.simplify(S2 - 8*sp.pi*M*A2) == 0
    assert sp.simplify(S3 - 8*sp.pi*M*A3) == 0
    expected_S4 = 8*sp.pi*M*A4 + 4*sp.pi*A2**2 - sp.pi*j2_sq/M**2 - 4*sp.pi*P2_sq
    assert sp.simplify(S4 - expected_S4) == 0
    print("PASS [P1.3]: Kerr endpoint S2, S3, S4 verified symbolically.")

def verify_derivative_blindness():
    u = sp.Symbol('u', real=True)
    X1 = sp.exp(-u**2)
    X2 = u * sp.exp(-u**2)
    Q1 = sp.Rational(2, 3) * X1 * X2
    Q2 = sp.Rational(1, 3) * X1**2
    integrand = sp.simplify(X1 * sp.diff(Q1, u) + X2 * sp.diff(Q2, u))
    C = X1**2 * X2
    assert sp.simplify(integrand - sp.Rational(2, 3) * sp.diff(C, u)) == 0
    assert sp.integrate(integrand, (u, -sp.oo, sp.oo)) == 0
    print("PASS [P1.6]: Derivative blindness identity verified symbolically.")

def run_cyclic_fixture(N=1024, T=40.0):
    """
    Algebraic test fixture (NOT a pure-GR witness) for Gate P1.5:
    Modes: (l=2, m=+2), (l=2, m=-2), (l=4, m=+4), (l=4, m=-4), all polar (p=+1).
    """
    du = T / N
    u = np.linspace(-T/2, T/2, N, endpoint=False)
    freqs = np.fft.fftfreq(N, d=du) * 2.0 * np.pi  # signed angular frequencies

    # Three independent real-space packets (Gaussian-modulated cosines)
    def make_packet(u, amp, omega0, sigma, phi):
        return amp * np.exp(-0.5 * (u / sigma)**2) * np.cos(omega0 * u + phi)

    # Mode dictionary: (l, m) -> time-domain complex coefficient satisfying a_{l,-m} = (-1)^m a_{l,m}^*
    # Since m in {2,-2,4,-4} are all even, (-1)^m = +1, so a_{l,-m} = a_{l,m}^*
    def build_field(u, spec):
        # spec: dict of (l, m_pos) -> (amp, omega0, sigma, phi, phase_m)
        field = {}
        for (l, m), (amp, om, sig, phi, pm) in spec.items():
            sig_u = make_packet(u, amp, om, sig, phi) * np.exp(1j * pm)
            field[(l, m)] = sig_u
            field[(l, -m)] = np.conj(sig_u)  # (-1)^m = +1 for even m
        return field

    J1 = build_field(u, {(2, 2): (1.0, 0.8, 2.0, 0.1, 0.3)})
    J2 = build_field(u, {(2, 2): (0.9, 1.1, 1.8, 0.5, -0.4)})
    J3 = build_field(u, {(4, 4): (0.8, 1.9, 1.9, -0.2, 0.7)})

    # Complex linear reflection R_l(omega) satisfying R(-omega) = R^*(omega)
    def R_op(l, om):
        alpha = 0.3 if l == 2 else 0.5
        return 0.85 * np.exp(1j * alpha * np.tanh(om))

    # Symmetric quadratic kernel b_{l3, l1, l2}(om1, om2) satisfying b(-om1,-om2) = b^*(om1,om2)
    # Selection rule: m3 = m1 + m2, (-1)^(l1+l2+l3) = +1 (all even l)
    def b_kernel(l3, l1, l2, om1, om2):
        return 0.25 * (1.0 + 0.1j * (om1 + om2)) * np.exp(-0.05 * (om1**2 + om2**2))

    def ft(x_u):
        # tilde f(omega) = int exp(+i omega u) f(u) du  <=> N * du * ifft(x_u)
        return N * du * np.fft.ifft(x_u)

    def ift(x_om):
        return np.fft.fft(x_om) / (N * du)

    def apply_R(J):
        out = {}
        for (l, m), x_u in J.items():
            x_om = ft(x_u)
            R_vals = R_op(l, freqs)
            out[(l, m)] = ift(R_vals * x_om)
        return out

    def apply_B(X, Y):
        # Allowed couplings among {(2,2),(2,-2),(4,4),(4,-4)}:
        # (2,2)+(2,2)->(4,4), (2,-2)+(2,-2)->(4,-4)
        # (4,4)+(2,-2)->(2,2), (4,-4)+(2,2)->(2,-2)
        out = {(2,2): np.zeros(N, dtype=complex), (2,-2): np.zeros(N, dtype=complex),
               (4,4): np.zeros(N, dtype=complex), (4,-4): np.zeros(N, dtype=complex)}
        pairs = [
            ((2,2), (2,2), (4,4), 1.0),
            ((2,-2), (2,-2), (4,-4), 1.0),
            ((4,4), (2,-2), (2,2), 1.0),
            ((2,-2), (4,4), (2,2), 1.0),
            ((4,-4), (2,2), (2,-2), 1.0),
            ((2,2), (4,-4), (2,-2), 1.0),
        ]
        om1_grid, om2_grid = np.meshgrid(freqs, freqs, indexing='ij')
        om_sum = om1_grid + om2_grid
        # Map om_sum to nearest index in freqs (band-limited packets)
        dom = freqs[1] - freqs[0]
        idx_sum = np.rint(om_sum / dom).astype(int) % N
        for I1, I2, I3, w3j in pairs:
            if I1 not in X or I2 not in Y:
                continue
            X1_om = ft(X[I1])
            Y2_om = ft(Y[I2])
            K_mat = w3j * b_kernel(I3[0], I1[0], I2[0], om1_grid, om2_grid)
            integrand = K_mat * X1_om[:, None] * Y2_om[None, :] * (dom / (2*np.pi))**2
            # Accumulate into output frequency bins
            out_om = np.zeros(N, dtype=complex)
            np.add.at(out_om, idx_sum.ravel(), integrand.ravel())
            out[I3] += ift(out_om * (2*np.pi / dom))
        return out

    def inner_rad(X, Y):
        total = 0.0
        for I in X:
            if I in Y:
                total += np.sum(np.conj(X[I]) * Y[I]).real * du
        return total / (32.0 * np.pi)

    # Path A: Direct time-domain trilinear contraction
    RX1, RX2, RX3 = apply_R(J1), apply_R(J2), apply_R(J3)
    B23, B13, B12 = apply_B(J2, J3), apply_B(J1, J3), apply_B(J1, J2)
    gamma_A = -4.0 * (inner_rad(RX1, B23) + inner_rad(RX2, B13) + inner_rad(RX3, B12))

    # Path B: Signed-frequency cyclic kernel integration
    def cyclic_freq(J1, J2, J3, drop_C1=False, flip_conj=False):
        dom = freqs[1] - freqs[0]
        om1_g, om2_g = np.meshgrid(freqs, freqs, indexing='ij')
        om3_g = -(om1_g + om2_g)
        idx3 = np.rint(om3_g / dom).astype(int) % N
        # Sum over allowed triads (I1, I2, I3) with m1+m2+m3=0
        # For J1 in (2,+-2), J2 in (2,+-2), J3 in (4,+-4):
        triads = [((2,2), (2,2), (4,-4)), ((2,-2), (2,-2), (4,4))]
        total = 0.0 + 0.0j
        for I1, I2, I3 in triads:
            j1 = ft(J1[I1])[:, None]
            j2 = ft(J2[I2])[None, :]
            j3 = ft(J3[I3])[idx3]
            I3_bar = (I3[0], -I3[1])
            I1_bar = (I1[0], -I1[1])
            I2_bar = (I2[0], -I2[1])
            R3 = R_op(I3[0], -om3_g) if flip_conj else np.conj(R_op(I3[0], -om3_g))
            C3 = -R3 * b_kernel(I3_bar[0], I1[0], I2[0], om1_g, om2_g)
            C1 = 0.0 if drop_C1 else -R_op(I1[0], om1_g) * b_kernel(I1_bar[0], I2[0], I3[0], om2_g, om3_g)
            C2 = -R_op(I2[0], om2_g) * b_kernel(I2_bar[0], I1[0], I3[0], om1_g, om3_g)
            K = C1 + C2 + C3
            # Factor of 2 for exchange of J1, J2? No, triads are ordered; sum over permutations:
            total += np.sum(K * j1 * j2 * j3) * (dom / (2*np.pi))**2
        # Since gamma_3 = -4*(<RX1,B23>+<RX2,B13>+<RX3,B12>), and each inner_rad has 1/(32pi),
        # the prefactor is 4/(32pi) = 1/(8pi).
        return (total.real) / (8.0 * np.pi)

    gamma_B = cyclic_freq(J1, J2, J3)

    # Path C: Eight-sign polarization extraction on truncated A = A2 + A3
    def A_model(J):
        RJ = apply_R(J)
        BJJ = apply_B(J, J)
        return (inner_rad(J, J) - inner_rad(RJ, RJ)) - 2.0 * inner_rad(RJ, BJJ)

    eps = 0.05
    gamma_C = 0.0
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            for s3 in (-1, 1):
                J_comb = {I: eps * (s1*J1.get(I, 0) + s2*J2.get(I, 0) + s3*J3.get(I, 0))
                          for I in [(2,2), (2,-2), (4,4), (4,-4)]}
                gamma_C += s1 * s2 * s3 * A_model(J_comb)
    gamma_C /= (8.0 * eps**3)

    tol = 1e-10
    err_AB = abs(gamma_A - gamma_B)
    err_AC = abs(gamma_A - gamma_C)
    print(f"Fixture [P1.5]: gamma_A = {gamma_A:.12e}, gamma_B = {gamma_B:.12e}, gamma_C = {gamma_C:.12e}")
    print(f"Fixture [P1.5]: |A-B| = {err_AB:.3e}, |A-C| = {err_AC:.3e} (tol = {tol:.1e})")
    assert err_AB < tol and err_AC < tol, "Paths A, B, C failed to agree within tolerance!"

    # Negative controls
    gamma_drop_C1 = cyclic_freq(J1, J2, J3, drop_C1=True)
    gamma_flip_conj = cyclic_freq(J1, J2, J3, flip_conj=True)
    assert abs(gamma_drop_C1 - gamma_A) > 1e-4, "Negative control (drop C1) was not detected!"
    assert abs(gamma_flip_conj - gamma_A) > 1e-4, "Negative control (flip conj) was not detected!"
    print(f"PASS [P1.5, N={N}]: Negative controls detected: |drop_C1 - A| = {abs(gamma_drop_C1 - gamma_A):.3e}, |flip_conj - A| = {abs(gamma_flip_conj - gamma_A):.3e}")
    return gamma_A

def verify_cyclic_kernel_fixture():
    g512 = run_cyclic_fixture(N=512, T=40.0)
    g1024 = run_cyclic_fixture(N=1024, T=40.0)
    conv_diff = abs(g1024 - g512)
    print(f"PASS [P1.5]: Grid convergence |gamma(1024) - gamma(512)| = {conv_diff:.3e}")
    assert conv_diff < 1e-12, f"Grid convergence failed: {conv_diff}"

def verify_odd_m_cyclic_fixture(N=1024, T=40.0):
    """
    ALGEBRAIC VALIDATION ONLY — NOT PURE GR.
    Independent odd-m fixture: (2,1), (2,1), (4,-2) and conjugate partners (2,-1), (4,2),
    using actual Wigner 3j coefficients and (-1)^m reality factors.
    """
    du = T / N
    u = np.linspace(-T/2, T/2, N, endpoint=False)
    freqs = np.fft.fftfreq(N, d=du) * 2.0 * np.pi
    dom = freqs[1] - freqs[0]

    def make_packet(u, amp, omega0, sigma, phi):
        return amp * np.exp(-0.5 * (u / sigma)**2) * np.cos(omega0 * u + phi)

    def build_field(u, spec, drop_reality_sign=False):
        field = {}
        for (l, m), (amp, om, sig, phi, pm) in spec.items():
            sig_u = make_packet(u, amp, om, sig, phi) * np.exp(1j * pm)
            field[(l, m)] = sig_u
            sign = 1.0 if drop_reality_sign else ((-1)**m)
            field[(l, -m)] = sign * np.conj(sig_u)
        return field

    J1 = build_field(u, {(2, 1): (1.0, 0.75, 2.0, 0.2, 0.4)})
    J2 = build_field(u, {(2, 1): (0.85, 1.05, 1.9, -0.3, 0.6)})
    J3 = build_field(u, {(4, 2): (0.9, 1.80, 2.0, 0.1, -0.5)})

    def R_op(l, om):
        alpha = 0.35 if l == 2 else 0.55
        return 0.85 * np.exp(1j * alpha * np.tanh(om))

    def b_kernel(l3, l1, l2, om1, om2):
        return 0.30 * (1.0 + 0.12j * (om1 + om2)) * np.exp(-0.05 * (om1**2 + om2**2))

    def ft(x_u):
        return N * du * np.fft.ifft(x_u)

    def ift(x_om):
        return np.fft.fft(x_om) / (N * du)

    def apply_R(J):
        return {I: ift(R_op(I[0], freqs) * ft(x_u)) for I, x_u in J.items()}

    # Actual Wigner 3j couplings for {(2,1),(2,-1),(4,2),(4,-2)}
    def w3j(l1, m1, l2, m2, l3, m3):
        return float(wigner_3j(l1, l2, l3, m1, m2, -m3)) * ((-1)**m3)

    couplings = [
        ((2, 1), (2, 1), (4, 2)),
        ((2, -1), (2, -1), (4, -2)),
        ((4, 2), (2, -1), (2, 1)),
        ((2, -1), (4, 2), (2, 1)),
        ((4, -2), (2, 1), (2, -1)),
        ((2, 1), (4, -2), (2, -1)),
    ]

    om1_g, om2_g = np.meshgrid(freqs, freqs, indexing='ij')
    idx_sum = np.rint((om1_g + om2_g) / dom).astype(int) % N

    def apply_B(X, Y):
        out = {I: np.zeros(N, dtype=complex) for I in [(2,1),(2,-1),(4,2),(4,-2)]}
        for I1, I2, I3 in couplings:
            if I1 not in X or I2 not in Y:
                continue
            w = w3j(I1[0], I1[1], I2[0], I2[1], I3[0], I3[1])
            K_mat = w * b_kernel(I3[0], I1[0], I2[0], om1_g, om2_g)
            integrand = K_mat * ft(X[I1])[:, None] * ft(Y[I2])[None, :] * (dom / (2*np.pi))**2
            out_om = np.zeros(N, dtype=complex)
            np.add.at(out_om, idx_sum.ravel(), integrand.ravel())
            out[I3] += ift(out_om * (2*np.pi / dom))
        return out

    def inner_rad(X, Y):
        total = sum(np.sum(np.conj(X[I]) * Y[I]).real * du for I in X if I in Y)
        return total / (32.0 * np.pi)

    # Path A: Time-domain trilinear contraction
    RX1, RX2, RX3 = apply_R(J1), apply_R(J2), apply_R(J3)
    gamma_A = -4.0 * (inner_rad(RX1, apply_B(J2, J3)) + inner_rad(RX2, apply_B(J1, J3)) + inner_rad(RX3, apply_B(J1, J2)))

    # Path B: Signed-frequency cyclic-kernel integration
    def cyclic_freq(J1_in, J2_in, J3_in):
        om3_g = -(om1_g + om2_g)
        idx3 = np.rint(om3_g / dom).astype(int) % N
        triads = [((2,1), (2,1), (4,-2)), ((2,-1), (2,-1), (4,2))]
        total = 0.0 + 0.0j
        for I1, I2, I3 in triads:
            j1 = ft(J1_in[I1])[:, None]
            j2 = ft(J2_in[I2])[None, :]
            j3 = ft(J3_in[I3])[idx3]
            I1_bar, I2_bar, I3_bar = (I1[0], -I1[1]), (I2[0], -I2[1]), (I3[0], -I3[1])
            # (-1)^m3 * R^*( -om3 ) * B^{I3_bar}_{I1, I2}
            w3 = w3j(I1[0], I1[1], I2[0], I2[1], I3_bar[0], I3_bar[1])
            w1 = w3j(I2[0], I2[1], I3[0], I3[1], I1_bar[0], I1_bar[1])
            w2 = w3j(I1[0], I1[1], I3[0], I3[1], I2_bar[0], I2_bar[1])
            C3 = -((-1)**I3[1]) * np.conj(R_op(I3[0], -om3_g)) * w3 * b_kernel(I3_bar[0], I1[0], I2[0], om1_g, om2_g)
            C1 = -((-1)**I1[1]) * R_op(I1[0], om1_g) * w1 * b_kernel(I1_bar[0], I2[0], I3[0], om2_g, om3_g)
            C2 = -((-1)**I2[1]) * R_op(I2[0], om2_g) * w2 * b_kernel(I2_bar[0], I1[0], I3[0], om1_g, om3_g)
            total += np.sum((C1 + C2 + C3) * j1 * j2 * j3) * (dom / (2*np.pi))**2
        return total.real / (8.0 * np.pi)

    gamma_B = cyclic_freq(J1, J2, J3)

    # Path C: Eight-sign polarization extraction
    def A_model(J):
        RJ = apply_R(J)
        return (inner_rad(J, J) - inner_rad(RJ, RJ)) - 2.0 * inner_rad(RJ, apply_B(J, J))

    eps = 0.05
    gamma_C = sum(
        s1 * s2 * s3 * A_model({I: eps * (s1*J1.get(I, 0) + s2*J2.get(I, 0) + s3*J3.get(I, 0))
                                for I in [(2,1),(2,-1),(4,2),(4,-2)]})
        for s1 in (-1, 1) for s2 in (-1, 1) for s3 in (-1, 1)
    ) / (8.0 * eps**3)

    tol = 1e-10
    assert abs(gamma_A - gamma_B) < tol and abs(gamma_A - gamma_C) < tol
    print(f"Odd-m Fixture [P1.5]: gamma_A = {gamma_A:.12e}, |A-B| = {abs(gamma_A-gamma_B):.3e}, |A-C| = {abs(gamma_A-gamma_C):.3e}")

    # Negative control: remove (-1)^m reality factor from J1
    J1_bad = build_field(u, {(2, 1): (1.0, 0.75, 2.0, 0.2, 0.4)}, drop_reality_sign=True)
    gamma_bad_reality = cyclic_freq(J1_bad, J2, J3)
    assert abs(gamma_bad_reality - gamma_A) > 1e-4, "Negative control (drop (-1)^m reality) not detected!"
    print(f"PASS [P1.5 odd-m]: Negative control (drop (-1)^m) detected: |bad - A| = {abs(gamma_bad_reality - gamma_A):.3e}")

if __name__ == '__main__':
    verify_kerr_endpoint()
    verify_derivative_blindness()
    verify_cyclic_kernel_fixture()
    verify_odd_m_cyclic_fixture()
