# Exact phase-separating input invariants for the registered D2 family

Status: analytical plus executable interval certificate for incident-data non-equivalence in the approved fixed Bondi frame. This does NOT prove an equal-A3 curve or an outgoing GR waveform difference, and does not satisfy P5.7 by itself.

## Two actual rotation/time invariant signatures

Let j_lm(omega) denote the physical electric STF incoming-news coefficients. The equivariant identification with scalar harmonic coefficients is used only to construct an invariant; it does not change the physical news normalization. For a closed signed frequency triple u+v+w=0, define

I(u,v,w)=sum_(m1,m2,m3) (2 2 4; m1 m2 m3)_3j j_2m1(u) j_2m2(v) j_4m3(w).

The Wigner3j tensor is SO(3)-invariant. All electric ell2/ell4 factors have even inversion parity, so I is O(3)-invariant as well. A global time translation multiplies the product by exp(i(u+v+w)t0)=1. Use the two EXACT closed triples (.15,.35,-.50) and (.23,.41,-.64), not a finite-band central-frequency approximation to a scattering measurement.

In the registered input, ell2 has only m=±2 and±1; ell4 has only m=±4 and±2. Magnetic closure admits exactly the four combinations (2,2,-4),(-2,-2,4),(1,1,-2),(-1,-1,2). Parent phases are fixed. Each invariant is therefore exactly

I_j = sum_(r=1,2) [a_jr exp(i Phi_r) + b_jr exp(-i Phi_r)].

The compact window is real/even and all unphased packets are centered at time0. Their scalar Fourier envelopes are real. The 3j symbols and a,b are real. Thus

Re I = M_cos (cos Phi1,cos Phi2),
Im I = M_sin (sin Phi1,sin Phi2),

where M_cos=a+b and M_sin=a-b. The exact signed-reality factor (-1)^m is retained for negative parent m. Neither reflection nor an Einstein-response value enters these signatures.

## Rigorous compact-input bounds, including leakage

Write g(v)=exp(-v^2/(2w^2)-i Omega v), phi=g rho, n=-A phi'', with w=96. The exact unit-real-mode normalization is A=(2 integral |phi''|^2)^(-1/2).

For the cutoff q(s)=b(s)/(b(s)+b(1-s)), b(s)=exp(-1/s), set f=log(q/(1-q))=-1/s+1/(1-s). On 0<s<=1/2, t=1/s>=2 gives q(1-q)<=exp(2-t), f'<=t^2+4 and |f''|<=2t^3+16. Consequently

|q'|<=8,
|q''|<=256 exp(-2)+64+54 exp(-1)<128.

Symmetry q(1-s)=1-q(s) extends these to the whole transition. Hence |rho'|<=8/w and |rho''|<=128/w^2. The executable checks the displayed strict128 inequality using Arb.

On |v|<=w, rho=1 and the real factor of g'' is at most -Omega^2, so

2 integral |phi''|^2 >= 4w exp(-1) Omega^4 = L.

The inequality |a+b+c|^2<=3(|a|^2+|b|^2+|c|^2), plus exact Gaussian derivative norms, gives

2 integral |phi''|^2 <= 6 sqrt(pi) w [Omega^4+3Omega^2/w^2+3/(4w^4)
 +256/w^2 (Omega^2+1/(2w^2))+16384/w^4] = U.

Therefore 1/sqrt(U)<=A<=1/sqrt(L), individually for each registered carrier. These independently proved intervals also lie inside [.01,100]; the tighter per-carrier intervals are used in the certificate. No fitted incoming normalization or GR output is used.

Exactly by two integrations by parts,

n_hat(omega)=A omega^2 integral g(v)rho(v)exp(i omega v)dv.

Since 0<=rho<=1 and rho=1 for |v|<=5w, this integral differs from

sqrt(2pi) w exp[-w^2(omega-Omega)^2/2]

by a real quantity of modulus <=sqrt(2pi) w erfc(5/sqrt2), uniformly at EVERY real frequency. This rigorous absolute leakage bound is retained even where the Gaussian core is exponentially small. It is an input Fourier bound, not a finite-band response bound or a theorem about GR tails.

## Interval separation and its precise consequence

src/p5_phase_invariants.py uses Arb384-bit arithmetic and exact symbolic Wigner3j radicals to enclose both2x2 matrices. Endpoint interval products avoid wide-ball dependency overestimation; no bound is reduced using observed values. Both matrices are proved strictly diagonally dominant, hence nonsingular.

Therefore the pair of complex invariants determines all four numbers cos Phi1,sin Phi1,cos Phi2,sin Phi2. Distinct phase pairs modulo2pi cannot be related by O(3) or global time translation. This is a global statement over the registered compact-input phase torus, not a small numerical phase comparison. The approved fixed Bondi frame, initial rest/center conventions and matching assumptions are retained; this calculation does not introduce a new restriction on allowed physical data or independently certify arbitrary unfixed BMS transformations.

The witness histories have not been selected here. Their exact equal-A3 curve, regularity/continuation, freezing before confirmation, and >10u second-order outgoing GR waveform difference remain required. This result only supplies explicit symmetry signatures once those histories are constructed.

## Reproduction and retained implementation findings

PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 python3 src/p5_phase_invariants.py --out data/raw/p5/D2/input_invariant_certificate.json

Initial implementation did not certify separation: (i) overly broad universal A balls caused midpoint/radius overestimation; the same analytic normalization bounds were subsequently used separately for each carrier with endpoint interval multiplication; (ii) the installed Arb wrapper's generic power x**2 returned nan when x enclosed0, reproduced directly. Gaussian quadratic exponents now use x*x, a valid enclosure. No input, phase, physical constraint or scientific threshold was changed. All failed test logs remain in data/raw/p5/registration/. The final interval computation is replayable; independent scientific review remains required.
