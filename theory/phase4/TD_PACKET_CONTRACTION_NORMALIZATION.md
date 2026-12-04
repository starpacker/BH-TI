# Mixed quadratic news and the physical cubic packet contraction

This fixes the normalization for the pending independent EEE packet PDE comparison. It is an algebraic convention derivation using the unchanged published source/Green formula and original physical energy pairing, not an evolved GR result or an epsilon-scaling experiment.

## Master and news conventions

Use the original exp(-i omega t) Fourier sign and

    J_hat(omega)=integral exp(i omega v) J(v) dv,
    J(v)=integral J_hat(omega) exp(-i omega v) d omega/(2pi).

The prescribed primitive chi has incoming master phi=chi_v and physical E-news n=g_l chi_vv, with g_l=sqrt[(l-1)l(l+1)(l+2)/2]=sqrt(2) a_l. The output master has physical news n2=g_L d_u Phi2. All quantities use the fixed STF basis and Bondi frame. There is no axial sign ambiguity in these EEE packets.

Let I be the complete published source overlap with unit horizon-normalized parents, and A_l the corresponding incoming Jost amplitude. The unchanged vendor QFactor.jl uses the outgoing master Green amplitude -i I/[2 s A_L(s)], and its strain factor a_L/(a_l1 a_l2). For distinct labeled parent histories the published source is exchange-summed; the identical-mode half factor does not apply to their mixed coefficient.

Converting the two physical parent news amplitudes to master amplitudes and the child back to news gives the mixed PDE response

    n2_hat / (J1_hat J2_hat)
      = g_L I / [2 g_l1 g_l2 omega1 omega2 A_l1 A_l2 A_L]
      = 2 B(omega1,omega2).

Indeed g_L/(2g_l1g_l2)=[a_L/(a_l1 a_l2)]/(2sqrt(2)), whereas the approved symmetric physical B has prefactor [a_L/(a_l1 a_l2)]/(4sqrt(2)). Thus the factor2 is fixed before a packet comparison. It must not be fitted to an outgoing waveform. The source already contains its angular projection; restore the stripped scalar angular factor once and add no further Gaunt coefficient.

## Real tensor partners, energy factor and labeled cubic observable

For the registered m=(2,2,-4) triad, include the exact reality partners. The contraction without conjugating tensor harmonics obeys integral T_lm T_l,-m=(-1)^m, and each m here is even. Each of three independently evolved mixed children n2_ij=2B(Ji,Jj) has angular label -m_k and is contracted against its remaining linear reference n1_k.

The physical energy pairing in PROJECT.md is **1/(32pi)** times the real tensor/news integral. Therefore the coefficient of lambda1 lambda2 lambda3 in the cubic absorption is

    Gamma3 = -4/(32pi) Re integral sum_k n1_k(u) n2_ij(u) du
           = -1/(8pi) Re integral sum_k n1_k n2_ij du.       (1)

The incoming exactly linear news has no cubic energy term. Trilinear sign polarization isolates this coefficient. It is not the full unpolarized absorption of J1+J2+J3: same-angular self couplings such as J1^2 J3 are removed by polarization rather than silently discarded from a total waveform.

For K=C1+C2+C3 with C_k=-R_k(-omega_i-omega_j) B_ij and the same even-m reality convention, Fourier contraction of (1) gives

    Gamma3 = (1/(4pi)) Re integral K(omega1,omega2,-omega1-omega2)
                 J1_hat(omega1) J2_hat(omega2)
                 J3_hat(-omega1-omega2) d omega1 d omega2/(2pi)^2.   (2)

Here the8 from the mixed response and real partners is multiplied by the physical1/(32pi) energy normalization. Formula(2) agrees with the existing Phase2 packet contraction factor1/(4pi); no approved result or convention is changed. Unit tensor-news norm2 integral|n|^2=1 is not Bondi energy1: its physical energy is1/(32pi).

All three child evolutions, physical signed reality, both feedback channels, endpoint leakage and time tails must be retained. The source fields are obtained by solving the time-domain equations, never by inverse Fourier-transforming a frequency-domain scattered output. Frequency-domain waveforms may serve as an independent comparison reference only.

## Scope and next physical checks

The full coupled finite-grid method must preserve the causal parent jets/filters and source output primitives, use the complete finite-q and horizon-regular source, match physical ghost times, and extract the published physical quadratic news. The initialized incoming particular hierarchy is finite order and needs its order/slice/precursor error ledger; its known static logarithm cannot be erased.

For a real-frequency comparison, keep the actual compact-time input spectra and correctly handle or bound soft sectors. Finite-boundary Volterra support does not license a uniform ordinary Bondi v-to-u upper-tube transfer function or an unproved Bromwich shortcut; the original Phase3 causal/branch distinctions remain binding. No changed band or source prescription can silently replace the registered packets.

An epsilon sweep of these explicitly second-order fields would verify perturbative bookkeeping only. Under the original PROJECT.md requirements, the result must be labeled a perturbative cubic extraction; it cannot be advertised as an independently demonstrated full finite-amplitude GR expansion. P4.5 additionally requires the actual independent nonlinear packet/cubic comparisons and original error thresholds, which have not yet been executed.
