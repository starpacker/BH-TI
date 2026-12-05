# Stationary Phase5 A scan convention

Status: normalization/protocol derivation; no nonzero GR outcome assumed.

The thin worker p5_absorption.jl reuses p4_production.jl and the exact vendored source. For each registered triad the positive/negative physical STF news tones have complex amplitude1 plus their exact real partners. Their total energy is infinite; the recorded stationary quantities are per unit time. They are not the unit-news-norm compact witnesses and cannot satisfy P5.2 by themselves.

All three m are even, their sum vanishes, and the signed carriers close. The source produces B_ij, the symmetric bilinear physical-news coefficient; the mixed second-order outgoing news is2B_ij. The complete cyclic kernel is C_k=-(-1)^m_k R_k B_ij and K=sum C_k, with both difference-frequency feedbacks retained.

The approved radiative real inner product carries1/(32pi). The real-pair angular contraction contributes2Re, while the mixed outgoing coefficient contains2B. Equivalently using Gamma3=-4 sum <RJ_k,B(J_i,J_j)> gives

Gamma3_per_unit_time(Phi)=Re[K exp(iPhi)]/(4pi).

This phase form follows from trilinearity and angular/signed-frequency closure. Its amplitude and phase are calculated from actual full Einstein scattering, never prescribed or fitted. A zero actual K would give a zero scan; there is no forced nonzero coefficient.

An independent contraction routine explicitly constructs the linear physical reflected tones (from separately executed real E/B solves), the actual mixed quadratic physical tones, then numerically averages -Re sum_k[(-1)^m_k n1_k n2_ij]/(8pi) over a common carrier period. It compares those sixteen values to the complete cyclic assembly. It shares the validated stationary source implementation; this is independent evaluation of the energy contraction, not an independent Einstein solver or time-domain PDE evolution. The primary finite-witness independent PDE requirement remains separate.

Actual linear polar AND axial fields are solved at each of the three carrier magnitudes, retaining complex R, transmission and current balance. The BBB nonlinear coefficient is separately labeled analytical parity zero; no forbidden nonlinear source is dispatched and no hard-coded zero is called a numerical measurement.

Full finite-history A3 additionally includes GammaXXZ/2 and GammaYYZ/2 as proved in FULL_HISTORY_CUBIC.md, with compact leakage and coherent input-energy normalization. The stationary coefficient, finite mixed Gamma, and full finite A3 have distinct labels/units/error ledgers. The preexisting unit-news-norm Gamma reference scale is not silently applied as a stationary per-time energy.
