# A horizon-regular chart for the complete soft-source numerator

This supplies a precise radial-domain reduction for the source norm in
`SOFT_SOURCE_CONTINUATION.md`. It is not a computed value of that norm.
The same published source and physical solutions are used throughout.

Let `f=1-2/r`, `s=u+v` and

    a_l(w)=2 U_H,l/(1-4 i w),
    U_H,2=27/28, U_H,4=121/28.

For a phase-stripped horizon-ingoing canonical parent define

    zeta_l=(d_r n_l-a_l n_l)/f.

The approved regular KS source construction and its Frobenius chart
already use precisely this variable. In terms of the raw matrix's
phase-stripped physical radial derivative,

    psi_l=(a_l-i w/f)n_l+f zeta_l.                    (1)

Indeed `psi=(d_r n-i w n/f)`, while the definition of zeta gives
`d_r n=a_l n+f zeta`. This fixes which derivative enters the change
of basis; replacing psi by d_r n would be incorrect.

For the raw bilinear matrix `M_raw=S_reg/f`, write

    L_l(w,r) = [[1, 0], [a_l(w)-i w/f, f]].

The regular bilinear coefficient matrix is exactly

    M_KS = transpose(L_i) M_raw L_j.                 (2)

The transpose in (2) is algebraic, without conjugation: this is the
bilinear Einstein source, not a Hermitian energy pairing. The approved
compiler proves that the apparent powers of `(r-2)^(-1)` in (2) cancel
in all four entries before any absolute values are taken. No boundary
condition, source row or retarded primitive is removed.

Multiplication by `u v s` commutes with (2). Thus the same physical
numerator has the two representations

    Q_red,raw = u v s M_raw,
    Q_red,KS  = u v s M_KS.                          (3)

The archived regular-source matrices for 244 and 444 have denominator
exponents one in each parent frequency, zero or one in s, zero in r-2,
and at most one in each `1-4 i u`, `1-4 i v`. Therefore (3) has neither
an output-zero divisor nor a horizon coordinate pole in the regular
basis. The auxiliary filter denominators remain; for real parent
frequencies their moduli are at least one. This is an exact property of
the original retarded source, not a zero-memory assumption. In particular
the physical output formula still contains its compensating `1/s`.

Choose the existing chart join `R_h=17/8`. Form the full signed parent
convolution with the actual compact primitive spectra, retaining the
complex sum before taking its modulus. Define

    A_h(s) >= sup_{2<=r<=R_h} r² |Qhat_KS,s(r)|,
    A_e(s) >= sup_{r>=R_h}   r² |Qhat_raw,s(r)|.      (4)

Because (1)–(3) identify the same physical numerator at every `r>2`,
and the regular Frobenius representation supplies its horizon limit,

    A(s)=max(A_h(s), A_e(s))                         (5)

is sufficient in the previously derived bound

    |b_hat(s)| <= (4 g_L/pi) A(s), 0<|s|<=1/64.    (6)

The join in (4) is an evaluation chart boundary. There is no physical
radial truncation. The exterior bound includes infinity. The horizon
bound includes the entire interval to r=2, with analytic field and
radial remainders. Values only at saved Gauss nodes do not prove either
supremum. Missing parent-frequency cells, parent soft axes and unbounded
Fourier tails must receive positive bounds. Matrix regularity alone
does not justify evaluating a zero-frequency canonical field or omitting
a neighborhood of that frequency.

This reduction gives a practical route for retaining full-source
cancellation near the horizon, where absolute bounds on the separate raw
matrix entries diverge. The actual signed convolution and both
quantitative bounds in (4) are still required. It establishes neither
the desired full-waveform precision nor the value of a physical memory
amplitude, and awards no Phase5 gate.

Existing exact construction: `src/p4_ks_source.py`,
`src/p5_regular_source_matrix.py`,
`data/raw/p5/regular_source_matrices/{244,444}/attempt1/matrix.json`.
The horizon field definition and propagation are in
`src/p5_horizon_gauss_models.py`; the raw derivative convention is in
`src/p5_main_frequency_profiles.py`.
