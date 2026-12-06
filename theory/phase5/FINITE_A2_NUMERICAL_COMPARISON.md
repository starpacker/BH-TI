# Finite-history quadratic absorption comparison

The registered A07,width64 and AH2,width96 inputs have a coherent ell2
parent coefficient Ja+Jb and an orthogonal ell4 reference coefficient Jc.
Each coefficient denotes a complex magnetic mode with its physical signed
reality partner. At the unchanged frozen phase0, the exact absorption is

    A2_P = 1/(32 pi^2) integral_R
               [T_P,2(w)|Ja_hat(w)+Jb_hat(w)|^2
                              +T_P,4(w)|Jc_hat(w)|^2] dw.

The factor combines the physical energy1/(32pi), two real partners and
the Fourier measure1/(2pi). The input news is the second derivative of
the original compact primitive, with its exact zero-DC condition and
physical normalization. There is no equal-master-amplitude substitution.

Analytically T_E,l=T_B,l on the real axis, as proved with the physical
Chandrasekhar map in FLUX_MATCHING_AND_RESTRICTED_SYMMETRY.md. The numerical
comparison independently solves both literal published polar and axial
equations. It does not construct one parity from the other or impose their
probability equality. For the positive-frequency integration, reality of
each potential gives T_l(-w)=T_l(w); each input weight is consequently
|J_hat(w)|^2+|J_hat(-w)|^2. Coherent parents are summed before squaring.

The three numerical levels use the original24/32/48 Gauss orders,
6/7/8 dimensionless carrier halfwidths and512/1024/2048 input-Fourier
orders. Overlapping parent intervals are integrated as their union and
split at the midpoint between carriers to preserve quadrature resolution.
The fine grid is separately run at the registered outer-boundary and
horizon variations. These are numerical domains; their complements are
positive error terms, not physical exclusions.

For one exact incident complex coefficient with carrier c and width W,

    J_hat(w)=A W w^2 F(W(w-c)).

Write tau=W(w-c). Outside its own carrier core |tau|>=sigma, a positive
L2 spectral estimate is

    integral |J_hat|^2 dw
        <=2 A_up^2 W integral_sigma^infinity
                    (|c|+tau/W)^4 |F(tau)|^2 d tau.          (1)

The finite part uses every intersecting certified Fourier-envelope cell
with an outward endpoint for the frequency polynomial. The exact
derivative majorant |F(tau)|<=M_p/tau^p bounds the unbounded remainder:

    2 A_up^2 W M_p^2 sum_{h=0}^4 binomial(4,h)
        |c|^(4-h) W^(-h) T^(h+1-2p)/(2p-h-1),  2p>5.       (2)

The finite cover extends beyond T=511; any overlap is conservative.
The tiny binary carrier/domain rounding is charged by using the smaller
radius sigma-1e-10 in this dimensionless error calculation. It changes no
physical input or acceptance threshold. The prescribed exact normalization
interval and all approved Fourier/derivative certificate hashes are checked.

Outside the union of parent carrier cores, each parent is outside its own
core. Therefore

    |Ja_hat+Jb_hat|^2<=2|Ja_hat|^2+2|Jb_hat|^2

bounds all omitted coherent interference without treating the bands as
disjoint. Physical passivity0<=T<=1 transfers (1)-(2) to the positive A2
frequency-complement bound with the same1/(32pi^2) normalization.

Only this omitted-frequency component is rigorous. The actual native
probabilities, finite quadrature, Fourier evaluation and boundary/horizon
sensitivities require a distinct empirical numerical ledger. Native
agreement is not promoted to a rigorous full solver-error certificate.
This calculation alone awards no nonlinear or full Phase5 gate.
