# Controlled full-source overlap tail at the approved development anchor

Scope: the same actual EEE source overlap Iplus(1/4,q4) as the approved Phase3 certificate. The selected exact pole, source, normalization, finite contour and horizon enclosure are unchanged. This is an additional endpoint certificate, not a different nonlinear target or a changed prediction. Code: src/p4_overlap_tail.py. Independent review is required before production acceptance.

## 1. Exact finite-polynomial residual

Set r=3+it, t>=T=80, f=1-2/r, a_r=1/f and x=r+2log(r/2-1). Let U_l=V_l/f. For a horizon solution h_z=e^(-izx)n_z, write p_z=partial_x n_z. The exact equation is

    partial_x n=p,    partial_x p=2iz p+V_l n.

The finite incoming polynomial P_z=sum_{k=0}^{10} c_k/r^k is defined by the exact ODE recurrence, not a convergent infinite asymptotic expansion. It obeys

    H_-P=f P''+(2/r^2-2iz)P'-U_l P.

With L=(l-1)(l+2)/2, multiplication by (L+3/r)^2 makes H_-P a finite polynomial in1/r. The recurrence cancels every coefficient below order12 exactly. Remaining coefficients are enclosed in Arb; direct differentiation/substitution is separately tested. On this ray Re(1/r)>0, so |L+3/r|>=L. Consequently finite sums give both sup|H_-P| and J_H=integral_T^infinity |H_-P|dt without an unproved Jost-series remainder.

Define k=f P'/P and e=p-k n. Direct differentiation gives

    partial_x e=(2iz-k)e-f(H_-P/P)n,
    partial_t e=i a_r(2iz-k)e-i(H_-P/P)n.

For delta=sum_{k>=1}|c_k|T^-k<1, m=1-delta and M_P=1+delta, we have m<=|P|<=M_P. Let A=1+2/T, so |a_r|<=A. Let k_max=A sum k|c_k|T^(-k-1)/m. The real part of the homogeneous e coefficient is at most

    -kappa,    kappa=2(Re z-2|z|/T)-A k_max >0.

Here |a_r-1|<=2/T. The approved weighted forward estimate supplies |n|<=N=||(n,p)(T)||_weighted exp(3(20/T+1/T^2)). Its damping prerequisite is explicitly rechecked.

The elementary causal convolution inequality for e_t=b(t)e+g(t), Re b<=-kappa, gives

    sup|e| <= |e(T)| + N sup|H_-P|/(kappa m),
    integral|e|dt <= (|e(T)| + N J_H/m)/kappa.

For gamma=n/P, gamma_t=i a_r e/P. Thus, using the *actual interval state at T*,

    gamma_T=n(T)/P(T),
    |gamma(t)-gamma_T| <= A/m * integral|e|dt =: Delta_gamma,
    |n(t)-gamma_T P(t)| <= M_P Delta_gamma =: Delta_n.

All estimates include the decaying homogeneous transient in e(T). No asymptotic amplitude is guessed from a finite-r ratio. The same bound also encloses the limiting incoming amplitude gamma_in in the disk gamma_T+Delta_gamma.

## 2. Exact Einstein-source variables and error

Use the approved actual-source identity

    S=E n_a n_b+B n_a e_b+C e_a n_b+D e_a e_b,

where E,B,C,D are the exact rational functions obtained by substituting p_j=k_j n_j+e_j into the full immutable generated source. Angular factors are already included. All four functions have exact valuation>=2 in1/r, established by the approved four-sign/raw-matrix identities. Their rational Laurent jets, source hash, QNM center, Cauchy circle and boundary bounds are preserved in data/raw/p3/v9/tail_bound_preparation.json. They are not approximations to a different source.

Let S0=gamma_a,T gamma_b,T P_a P_b E. With N_ja bounding actual n_j, N_j0=|gamma_j,T|M_Pj bounding reference fields, and E_j bounding actual e_j, the integrated difference obeys

    integral|S-S0| <= (Delta_na N_b+N_a0 Delta_nb) integral|E|
                     +N_a E_b integral|B|+N_b E_a integral|C|
                     +E_a E_b integral|D|.

Each coefficient integral uses its exact finite jet and approved Cauchy remainder. This is a triangle inequality on the complete source; no cancellation of uncertainty is used.

## 3. Outgoing factor and analytic integration

The target outgoing factor m_q=e^(-iqx)F_q is replaced only in the reference integrand by its finite degree10 outgoing polynomial P_q^+. The same approved outgoing Volterra residual bound, with mu=.79 and J_V=20/T+1/T^2, gives

    |m_q-P_q^+| <= exp(J_V/mu) J_H,out/mu =: epsilon_m,
    |m_q|<=exp(J_V/mu).

J_H,out is evaluated from the exact finite rational residual, including the endpoint at infinity. This bound holds uniformly for all t>=T. The reference tail is

    I0=gamma_a,T gamma_b,T integral_{3+iT}^{3+i infinity}
                  P_q^+ P_a P_b E(r)/f(r) dr.

For a finite Laurent jet sum d_k/r^k, k>=2, integrate each term exactly as d_k (3+iT)^(1-k)/(k-1). The primitive has this limit at i infinity; there is no missing factor i. The rational integrand divided by w^2 is analytic in |w|<=R=1/30. Its boundary bound is the approved E bound multiplied by the three finite-polynomial circle bounds and1/(1-2R). The Cauchy tail after precision K integrates to at most

    M_ref R^(2-K) T^(1-K) / ((K-1)(1-1/(TR))).

Multiply by |gamma_a,T gamma_b,T|. The actual field-substitution remainder is bounded by

    A[ exp(J_V/mu) integral|S-S0|
       + epsilon_m N_a0 N_b0 integral|E| ].

The sum of these errors gives a rigorous complex disk around I0 (implemented with a containing rectangular ball). Finite and horizon enclosures are then added. No nonlinear source is evaluated at held-out parameters; only the approved a=1/4 anchor is used.

## 4. Evidence, scope and numerical meaning

The old absolute tail disk radius≈.6505 remains intact as an independent coarse enclosure. The refined computation gives a complex tail≈.0698957881+.0840861442i with field-substitution error<1.76e-11. The complete actual overlap is≈-.710783757-.834278843i with relative rectangular radius<1.71e-10. Exact outward-rounded values and all transport bounds are in data/raw/p4/overlap_tail_refined.json.

This significantly improves the endpoint uncertainty without changing a finite-domain resolution or fitting an assumed tail power. It still reuses the approved finite-contour source calculation, so it is not an independently implemented physical residue path by itself. A separate physical residue normalization and independent numerical overlap implementation remain necessary.

The initial attempt rejected a serialized interval radius by testing exact interval equality against1/30. That failed log is retained. The implementation now uses the exact rational radius1/30 and verifies overlap with its serialized record; the approved proof constant is unchanged.
