# Direct gravitational residue: physical normalization

The path uses the complete source overlap and linear Jost factors only. It consumes neither complete thermodynamic K nor any feedback subtraction or final nonlinear target identity. It evaluates only the approved a=1/4 anchor.

Let h_l(z) be the unit-horizon ingoing solution, F_l(z) the canonical unit-outgoing solution, and D_l(z)=W[h_l(z),F_l(z)]=2iz Ain_l(z). At the selected simple q4 zero,

    h_4(q)=Aout_4(q) F_4(q).

The approved validated finite/horizon integration and refined residual tail enclose Iplus=integral F_4(q) S[h_2(a),h_2(q-a)]dx. The complete source is exchange-summed; the parents are distinct. The retarded master Green coefficient has residue

    Res_q A2_master = Aout_4(q) Iplus / D4'(q).

This is a direct gravitational Green-function formula, not a thermodynamic residue reconstruction. The output connection factor is1/C, where C=F_4(q)/h_4(q) is the approved horizon ratio. No floating value is inferred from K.

## Parent amplitudes from residual transport

The controlled-tail calculation gives |n_z(t)/P_z(t)-gamma_z(T)|<=Delta_gamma for every t>=80, with integrable gamma derivative and P_z->1. Thus gamma_z has a finite limit in that disk. The limit equals the canonical Ain_z.

To see its physical normalization, start on a real exterior radius R, where the physical incoming factored Jost solution tends1 with derivative O(R^-2), and the outgoing part in n_z carries e^(2izx). Continue along the right quadrant arc R exp(i theta),0<=theta<=pi/2. For z=a>0 or z=q-a with Re z>0,Im z<=0, the imaginary part of z R exp(i theta) is nondecreasing since its derivative is R(Re z cos theta-Im z sin theta)>=0. Therefore the factored incoming Volterra propagation is nonamplifying to leading order; the f correction is bounded and its rational-potential integral is O(1/R). The incoming algebraic unit coefficient stays1; the outgoing exponential tends0 on the upper ray. Finite arc deformations cross no spatial pole and use the same logarithm sheet. Equivalently, rotate the canonical incoming Volterra path through this quadrant and use the exact residual normalization; any Stokes addition is a decaying outgoing solution and cannot change the incoming constant. By the fixed-sheet connection h=Ain F(-z)+Aout F(z), lim n_z=Ain_z. Hence the actual disk gamma_T+Delta_gamma encloses Ain, rather than an arbitrary fitted parent scale.

The frequencies' strict positive real parts and nonpositive imaginary parts are necessary here and explicitly hold at this anchor. No such amplitude-limit assertion is made for arbitrary complex sectors.

## Independent physical STF conversion

For the fixed E harmonics, g_l=sqrt((l+2)!/[2(l-2)!]), and physical news is -iz g_l times the regulated master amplitude. Here g2=sqrt12 and g4=sqrt180. The first-order horizon-normalized parents carry physical incoming news

    J1=-ia g2 Ain_2(a),   J2=-ib g2 Ain_2(b),   b=q-a.

The full cross-tone output is2 B(J1,J2) in the no-factorial convention. Therefore

    Res_q B3 = (-iq g4) Aout_4(q) Iplus /
               [2 D4'(q) (-ia g2 Ain_2(a)) (-ib g2 Ain_2(b))].

The2 is input exchange only. The source already contains its Wigner factors; none are multiplied again. This derivation directly uses master/news amplitudes, independently of a scalar-spin-strain Q conversion implementation. Interval divisions check every denominator excludes zero. All correlated uncertainties may be overestimated by interval arithmetic but are never canceled by hand.

The separate DOP853 calculation recomputes fields, source quadratures, parent Wronskians and numerical determinant derivatives, and uses this physical normalization. It does not consume the interval overlap's midpoint as a target input. Its convergence differences are estimated numerical errors, not interval certification. Agreement supports the independent direct gravitational implementation; it does not by itself validate the thermodynamic PathA or satisfy the independent finite-packet PDE gate.
