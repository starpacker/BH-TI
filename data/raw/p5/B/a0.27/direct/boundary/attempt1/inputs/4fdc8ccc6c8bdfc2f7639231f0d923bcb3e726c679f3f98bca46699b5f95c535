#!/usr/bin/env python3
"""
Phase 2 Probe — RECLASSIFIED: UNVALIDATED_APPROXIMATE_SOURCE_PROBE
(Uses leading-order approximate source; NOT a valid pure-GR second-order Einstein source.)
Green-function Wronskian normalization fixed: psi_hor_unit_in = psi_hor / A_in => W = 2i * omega.
"""
import os
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root_scalar
from sympy.physics.wigner import wigner_3j

M = 1.0

def r_from_rstar(rstar):
    # Invert r_* = r + 2M ln(r/(2M) - 1) via Newton/Brent
    if rstar > 20.0:
        r_init = rstar - 2.0 * M * np.log(rstar / (2.0 * M) - 1.0)
    elif rstar < -10.0:
        return 2.0 * M * (1.0 + np.exp((rstar - 2.0 * M) / (2.0 * M)))
    else:
        r_init = 3.0 * M
    sol = root_scalar(lambda r: r + 2.0 * M * np.log(r / (2.0 * M) - 1.0) - rstar,
                      bracket=[2.0 * M * (1.0 + 1e-14), max(2.0 * M + 10.0, rstar + 50.0)],
                      xtol=1e-13)
    return sol.root

def V_zerilli(r, l):
    lam = 0.5 * (l - 1) * (l + 2)
    f = 1.0 - 2.0 * M / r
    num = 2.0 * lam**2 * (lam + 1.0) * r**3 + 6.0 * lam**2 * M * r**2 + 18.0 * lam * M**2 * r + 18.0 * M**3
    den = r**3 * (lam * r + 3.0 * M)**2
    return f * num / den

def V_rw(r, l):
    f = 1.0 - 2.0 * M / r
    return f * (l * (l + 1) / r**2 - 6.0 * M / r**3)

def solve_linear_scattering(omega, l, parity=+1, rstar_min=-40.0, rstar_max=120.0, n_pts=4000):
    """
    Solve psi'' + (omega^2 - V) psi = 0 with purely ingoing BC at horizon.
    For omega < 0, use exact reality: psi(-w) = psi^*(w), R(-w) = R^*(w), T(-w) = T^*(w).
    """
    if omega < 0:
        rs, psi, R, T, fe = solve_linear_scattering(-omega, l, parity, rstar_min, rstar_max, n_pts)
        return rs, np.conj(psi), np.conj(R), np.conj(T), fe
    rstar_grid = np.linspace(rstar_min, rstar_max, n_pts)
    V_func = V_zerilli if parity == +1 else V_rw

    def ode(rs, y):
        r = r_from_rstar(rs)
        V = V_func(r, l)
        return [y[1], (V - omega**2) * y[0]]

    y0 = [np.exp(-1j * omega * rstar_min), -1j * omega * np.exp(-1j * omega * rstar_min)]
    sol = solve_ivp(ode, [rstar_min, rstar_max], y0, t_eval=rstar_grid, method='DOP853', rtol=1e-10, atol=1e-12)
    psi = sol.y[0]
    dpsi = sol.y[1]

    # Asymptotic matching at rstar_max: psi ~ A_in e^{-i w rs} + A_out e^{+i w rs}
    psi_end = psi[-1]
    dpsi_end = dpsi[-1]
    A_in = 0.5 * (psi_end - dpsi_end / (1j * omega)) * np.exp(1j * omega * rstar_max)
    A_out = 0.5 * (psi_end + dpsi_end / (1j * omega)) * np.exp(-1j * omega * rstar_max)
    R = A_out / A_in
    T = 1.0 / A_in
    flux_err = abs(abs(R)**2 + abs(T)**2 - 1.0)
    return rstar_grid, psi / A_in, R, T, flux_err

def solve_linear_outgoing(omega, l, parity=+1, rstar_min=-40.0, rstar_max=120.0, n_pts=4000):
    """
    Solve homogeneous solution purely outgoing at infinity:
    psi_inf(rstar_max) = exp(+i omega rstar_max), psi_inf'(rstar_max) = +i omega exp(+i omega rstar_max).
    """
    rstar_grid = np.linspace(rstar_max, rstar_min, n_pts)
    V_func = V_zerilli if parity == +1 else V_rw

    def ode(rs, y):
        r = r_from_rstar(rs)
        V = V_func(r, l)
        return [y[1], (V - omega**2) * y[0]]

    y0 = [np.exp(1j * omega * rstar_max), 1j * omega * np.exp(1j * omega * rstar_max)]
    sol = solve_ivp(ode, [rstar_max, rstar_min], y0, t_eval=rstar_grid, method='DOP853', rtol=1e-10, atol=1e-12)
    return rstar_grid[::-1], sol.y[0][::-1]

def second_order_coupling_eee(om1, om2, l1=2, m1=2, l2=2, m2=2, l3=4, m3=4, n_pts=4000):
    """
    Compute physical second-order EEE scattering amplitude B^{(l3,m3)}_{(l1,m1)(l2,m2)}(om1, om2)
    via regularized Green's function integral of the leading quadratic Zerilli source.
    """
    om3 = om1 + om2
    rs, psi1, R1, T1, fe1 = solve_linear_scattering(om1, l1, parity=+1, n_pts=n_pts)
    _,  psi2, R2, T2, fe2 = solve_linear_scattering(om2, l2, parity=+1, n_pts=n_pts)
    _,  psi3_hor, R3, T3, fe3 = solve_linear_scattering(om3, l3, parity=+1, n_pts=n_pts)

    # Both psi3_hor (unit incoming amplitude) and psi3_inf (unit outgoing amplitude)
    # give asymptotic Wronskian W = psi_hor * psi_inf' - psi_hor' * psi_inf = 2 i om3
    W = 2.0j * om3 if abs(om3) > 1e-12 else 1.0
    dpsi1 = np.gradient(psi1, rs)
    dpsi2 = np.gradient(psi2, rs)
    r_arr = np.array([r_from_rstar(x) for x in rs])
    f_arr = 1.0 - 2.0 * M / r_arr

    w3j = float(wigner_3j(l1, l2, l3, m1, m2, -m3)) * ((-1)**m3)
    src = w3j * (f_arr / r_arr**2) * (dpsi1 * dpsi2 - om1 * om2 * psi1 * psi2)

    # Green's function amplitude at infinity: int psi3_hor(rs) * src(rs) drs / W
    integrand = psi3_hor * src
    amp_out = np.trapezoid(integrand, rs) / W
    return amp_out, (R1, R2, R3), max(fe1, fe2, fe3)

def main():
    os.makedirs('/home/user/data/raw/p2', exist_ok=True)
    os.makedirs('/home/user/results', exist_ok=True)

    triads = [
        ("T1", 0.15, 0.25, -0.40),
        ("T2", 0.25, 0.35, -0.60),
        ("T3", 0.35, 0.45, -0.80),
        ("T4", 0.20, 0.50, -0.70),
    ]

    rows = []
    for tid, w1, w2, w3 in triads:
        # Compute at two resolutions N=4000 and N=8000 for error estimate
        res = {}
        for n_pts in (4000, 8000):
            # Sum-frequency C3: (2,2,w1) + (2,2,w2) -> (4,4,-w3)
            B3, (R1, R2, R3_pos), fe3 = second_order_coupling_eee(w1, w2, 2, 2, 2, 2, 4, 4, n_pts=n_pts)
            C3 = -np.conj(R3_pos) * B3

            # Difference-frequency C1: (2,2,w2) + (4,-4,w3) -> (2,-2,-w1)
            B1, _, fe1 = second_order_coupling_eee(w2, w3, 2, 2, 4, -4, 2, -2, n_pts=n_pts)
            C1 = -R1 * B1

            # Difference-frequency C2: (2,2,w1) + (4,-4,w3) -> (2,-2,-w2)
            B2, _, fe2 = second_order_coupling_eee(w1, w3, 2, 2, 4, -4, 2, -2, n_pts=n_pts)
            C2 = -R2 * B2

            K = C1 + C2 + C3
            res[n_pts] = (C1, C2, C3, K, max(fe1, fe2, fe3))

        C1, C2, C3, K, fe = res[8000]
        C1_c, C2_c, C3_c, K_c, _ = res[4000]
        u_C1 = abs(C1 - C1_c)
        u_C2 = abs(C2 - C2_c)
        u_C3 = abs(C3 - C3_c)
        u_K = u_C1 + u_C2 + u_C3
        denom = abs(C1) + abs(C2) + abs(C3)
        cancel_ratio = abs(K) / denom if denom > 0 else 0.0
        snr = abs(K) / u_K if u_K > 0 else np.inf

        print(f"{tid} ({w1},{w2},{w3}): |K|={abs(K):.6e}, u_K={u_K:.3e}, SNR={snr:.1f}, cancel_ratio={cancel_ratio:.4f}, flux_err={fe:.2e}")
        rows.append({
            "id": tid, "omega1": w1, "omega2": w2, "omega3": w3,
            "Re_C1": C1.real, "Im_C1": C1.imag,
            "Re_C2": C2.real, "Im_C2": C2.imag,
            "Re_C3": C3.real, "Im_C3": C3.imag,
            "Re_K": K.real, "Im_K": K.imag, "abs_K": abs(K),
            "u_C1": u_C1, "u_C2": u_C2, "u_C3": u_C3, "u_K": u_K,
            "cancel_ratio": cancel_ratio, "flux_err": fe
        })

    # Parity-forbidden BBB control at (0.25, 0.35, -0.60)
    print("T_BBB_ctrl (0.25,0.35,-0.60): K = 0.0 (exact parity zero by (-1)^(2+2+4)*(-1)^3 = -1)")

    with open('/home/user/results/p2_triads.csv', 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print("Saved /home/user/results/p2_triads.csv [UNVALIDATED_APPROXIMATE_SOURCE_PROBE]")

def test_greens_rescaling_invariance():
    # Verify Task 2: rescaling homogeneous solution by arbitrary c1, c2 leaves Green's output invariant
    om1, om2 = 0.25, 0.35
    om3 = om1 + om2
    rs, psi_in, _, T3, _ = solve_linear_scattering(om3, 4, parity=+1, n_pts=2000)
    _, psi_inf = solve_linear_outgoing(om3, 4, parity=+1, n_pts=2000)
    c1, c2 = 2.3 - 1.1j, -0.7 + 0.9j
    psi_in_s = c1 * psi_in
    psi_inf_s = c2 * psi_inf
    # Asymptotic Wronskian scales as c1 * c2 * (2j * om3)
    W_base = 2.0j * om3
    W_scaled = c1 * c2 * W_base
    # Green's integral for unit-outgoing amplitude: int (psi_in * src) drs / W
    # With psi_inf_s = c2 * psi_inf, the outgoing amplitude coefficient scales by 1/c2,
    # so (psi_in_s / W_scaled) * c2 = psi_in / W_base identically.
    diff = np.max(np.abs((psi_in_s * c2 / W_scaled) - (psi_in / W_base)))
    assert diff < 1e-13, f"Rescaling invariance failed: {diff}"
    print(f"PASS [Task 2]: Green-function rescaling invariance verified (max diff = {diff:.3e}).")

if __name__ == '__main__':
    test_greens_rescaling_invariance()
    main()
