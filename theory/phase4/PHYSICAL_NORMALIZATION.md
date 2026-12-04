# Physical polar and axial news normalization

Status: DERIVED conversion from the approved published TT reconstruction; numerical GR phase/flux checks are separate. No change to approved Phase2 EEE values or Phase3 theorem.

## Fixed tensor orientation

Use the Phase1 definition T_B,AB=epsilon_A^C T_E,CB with epsilon_theta,phi=+1 in the oriented orthonormal spherical frame. Write T_E=[[a,b],[b,-a]]. Then epsilon T_E=[[b,-a],[-a,-b]]. With mbar=(1,-i)/sqrt2,

    T_E.mbar.mbar=a-i b,
    T_B.mbar.mbar=b+i a=i(T_E.mbar.mbar).

Thus the spin projection of physical shear is (C_E+i C_B)/sqrt2 in the spin harmonic normalization established in Phase2. Both T_E and T_B have unit tensor norm and obey T_lm*=(-1)^m T_l,-m. This tensor orientation is held fixed at past and future null infinity. No reversal to a propagation-adapted helicity basis is made.

## Published TT reconstruction and axial direction

Primary source: [Bucciotti et al. v2](https://arxiv.org/html/2609.20934v2), Eqs14,18,19,25. Let a_l=sqrt((l+2)!/(l-2)!)/2. The corrected scattering-specific regulated master obeys

    spin strain out = a_l(A_E,out-i A_B,out),
    spin strain in  = a_l(A_E,in +i A_B,in).

These are scalar spin-strain coefficients, not real axial STF coefficients. Equating them with (C_E+i C_B)/sqrt2 gives

    C_E,in  = sqrt2 a_l A_E,in,     C_E,out = sqrt2 a_l A_E,out,
    C_B,in  = sqrt2 a_l A_B,in,     C_B,out =-sqrt2 a_l A_B,out.

Both news time derivatives give -i omega. Therefore, with g_l=sqrt((l+2)!/[2(l-2)!]),

    n_E,in/out = -i omega g_l A_E,in/out,
    n_B,in     = -i omega g_l A_B,in,
    n_B,out    = +i omega g_l A_B,out.

The physical fixed-STF reflection is R_E=Aout/Ain and R_B=-Aout/Ain. Omitting this axial minus sign preserves absorption probabilities but corrupts complex phases and cubic contractions. Both maps satisfy F(-omega)=F(omega)* for real omega, so master harmonic reality implies physical STF harmonic reality.

An alternative definition T_B=-epsilon T_E would reverse both axial maps and leave the same physical reflection minus sign. It is not used here.

The nonfactorial quadratic regulated-master TT map is the same as the linear one by the published Eq25 prescription. This statement reuses that full metric reconstruction, not an independent proof of Einstein's equations. Mixed-parity numerical and independent convention review remain mandatory.

## Flux and Chandrasekhar relation

The real-frequency horizon-normalized master has conserved current Im(conj(h) d_x h). Its unit incoming flux reflection probability is |R|^2 and transmission probability is 1/|Ain|^2, with a separately recorded initial-current normalization check. Both physical news maps have the same modulus, so linear E/B absorption equality is unaltered.

For beta_l=(l-1)l(l+1)(l+2)/12, the approved Darboux map gives

    R_E = -(beta_l+i omega)/(beta_l-i omega) R_B.

The minus is essential in the current fixed STF basis. The numerical check must compare this complex equality, not only magnitudes. DUALITY.tex's earlier master reflection formula remains historical, with this explicit physical axial crosswalk closing its deferred normalization.

## Full quadratic conversion

Let zeta_E=1, zeta_B=i. For a single parity coefficient, n_p=-i omega sqrt2 spin_strain/zeta_p at either boundary. The published Q is exchange-summed spin strain and includes its angular factors. For the symmetric bilinear physical news response,

    B_p1,p2->po = i(w1+w2) zeta_p1 zeta_p2 Q / (2 sqrt2 w1 w2 zeta_po).

The2 is input exchange, not a perturbative factorial. A diagonal single-tone published Q uses its separate half convention. Do not multiply another Gaunt coefficient. All three cyclic terms are assembled as C_k=-(-1)^m_k R_k B_ij with their actual signed frequencies and physical parities.

Tests construct physical master tones and tensor rotations independently of this formula. These are convention/algebra checks, not GR benchmark validation. Forbidden even-l BBB remains an analytic selection zero; rejecting its source-domain call is not a numerical experiment.
