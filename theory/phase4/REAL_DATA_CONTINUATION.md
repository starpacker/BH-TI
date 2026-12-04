# Real-data continuation with explicit bounded-analytic priors

Scope: the actual complete real-frequency cubic kernel at the approved nonheldout a=1/4 anchor. The frozen target, real interval I=[.800,.818], complex rectangle G and physical response class are unchanged. No held-out nonlinear target or direct residue reference is an input to this algorithm. This is a conditional continuation tool and feasibility assessment, not a new physical nonuniqueness theorem.

## 1. Actual input and physical scope

The Julia production adapter independently executes all three Einstein-source cyclic contributions at17 Chebyshev–Lobatto real s values on I, for two separately executed radial/tolerance/quadrature variants. For real s, the pole-clearing divisor is

    P(s)=|Ain_2(a) Ain_2(s-a) Ain_4(s)|^2,
    H(s)=P(s)[C1(s)+C2(s)+C3(s)].

This follows from signed real-potential reality in the common horizon normalization, so the ±frequency phase factors cancel in the product. Raw individual Q,B,R,Ain/Aout, finite/corrected integrals and Wronskians are retained in real_kernel_channels_*.csv. The analyzer reconstructs each C=-RB, K, P and H from these inputs and rejects missing or duplicate channels.

The first floating cosine expression printed the upper endpoint as.8180000000000001. It is retained as an input-grid failure and excluded. Explicit .800/.818 endpoint inputs were reexecuted at both parameter variants. Canonical processed data select those new endpoints and the original interior executions, preserving each raw file. No enlargement of the frozen I is made.

Data uncertainties are estimated absolute errors, not interval-certified physical observations: add radial/tolerance/quadrature variation, the approved empirical source-reference floor times P sum|Ck|, and the observed endpoint floating-frequency sensitivity. A one-ulp endpoint perturbation changed H by about2.6e-4 at the fine variant. This is a numerical source-arithmetic sensitivity, not physical evidence for a discontinuity. The whole observed floor is conservatively added across the development band. Compact-time packet and measurement leakage remain additional required inputs, not assumed zero for a claimed packet experiment.

## 2. Fixed-domain conformal coordinate

Let width=.06,height=.135, x0=.78,y0=-.115. Define the elliptic nome Q=exp(-2 pi height/width), modulus k=(theta2(0,Q)/theta3(0,Q))^2 and K=K(k), so K'/K=2height/width. Then

    u(s)=2K(s-x0-i y0)/width-K,
    t(s)=sn(u(s),k),    z(s)=(t(s)-i)/(t(s)+i).

The Jacobi function maps (-K,K)x(0,K') conformally to the upper half-plane; the final Cayley map gives the unit disk. Source: [NIST DLMF22.18(ii)](https://dlmf.nist.gov/22.18.ii). mpmath's sn argument uses parameter m=k^2. No conformal domain is enlarged. Interior/symmetry tests and independent analytic interpolation fixtures check conventions.

The implementation evaluates these coordinates at120 decimal digits. This is high-precision numerical evaluation, not a new interval certificate of the conformal map. The exact formulas supply the mathematical conditional bounds; their displayed numerical values remain estimated arithmetic until independently enclosed.

## 3. Exact bounded-analytic interpolation

An explicit prior |H|<=M on G turns F(z)=H(s(z))/M into a Schur function. Priors M=100,10000,1e8 are preregistered sensitivity hypotheses, not fitted to a direct target or claimed as independently established GR bounds.

At a disk node z_j with value alpha_j, remove the datum by

    F_next(z)=[F(z)-alpha_j]/[1-conj(alpha_j) F(z)] / b_j(z),
    b_j(z)=(z-z_j)/(1-conj(z_j)z).

Schwarz–Pick makes F_next another Schur function. Transform every remaining datum and iterate. If a nominal transformed datum has modulus>=1, the nominal exact interpolation is incompatible at that M/precision; uncertain physical data are not thereby refuted. The algorithm reports this failure and retains the prior disk, rather than silently enlarging M.

At target z_q, invert the transformations by matrices

    [[b_j(z_q),alpha_j],[conj(alpha_j)b_j(z_q),1]].

Their product [[A,B],[C,D]] maps the remaining unit disk to the exact admissible target disk with center

    M(B conj D-A conj C)/(|D|^2-|C|^2)

and radius M|AD-BC|/(|D|^2-|C|^2). Strict denominator and Schur-parameter checks are mandatory. Inconsistent data are not treated as a successful reconstruction.

## 4. Explicit noise bound

For B_N(z)=product b_j(z), define cardinal functions

    L_j(z)=B_N(z)/[B_N'(z_j)(z-z_j)].

They interpolate unit data and have H-infinity norm at most1/(|B_N'(z_j)|(1-|z_j|)). Let H0 be the bounded exact nominal Schur interpolant obtained by setting the final free Schur function to zero. For any actual |H|<=M with |H(z_j)-d_j|<=epsilon_j, subtract the cardinal interpolation of these errors. The difference has all node zeros and sup norm<=2M+sum epsilon_j||L_j||. Therefore

    |H(z_q)-H0(z_q)| <= sum epsilon_j|L_j(z_q)|
       +|B_N(z_q)|[2M+sum epsilon_j||L_j||].

This is a rigorous analytic inequality conditional on the supplied actual-error bounds and norm prior. Here the source error inputs are empirical, so the executed numerical enclosure is correspondingly conditional, not a rigorous measured-data certificate. If this bound is no more informative than |H|<=M, the implementation reports UNRESOLVED_AT_DECLARED_PRIOR_SCALE. It never substitutes complex-frequency source access for real-data recovery.

If no bounded exact nominal interpolant exists, the conservative prior disk is retained with an incompatibility status. This is a limitation of the nominal data/prior/precision combination, not a claim that no physically admissible noisily fitting GR response exists.

## 5. Conditioning and interpretation

The current real data give a very distant target in the pseudohyperbolic disk metric: the closest sampled node has distance about.98884 from q. The17-node Blaschke modulus is about.8356. Thus even exact zero-data constraints plus this general analytic norm prior can leave a broad target disk. Cardinal extrapolation amplifies errors by about1.27e11 at17 nodes. The illustrative optimistic count from log(1e-4)/log(best sampled distance) is about821. This is a geometric screening diagnostic for equally favorable constraints, not a proven sufficient number of independent physical measurements, and repeated measurements at one node do not add independent analytic zeros.

All executed estimates, priors, errors and nominal incompatibilities are retained in data/raw/p4/real_continuation_assessment.json. These diagnostics concern a norm-prior algorithm on a larger bounded-analytic ambient space; they do not assert that its analytic perturbations satisfy the full GR physical response class. They provide no RouteO obstruction or physical information-loss result. Exact continuous real-data uniqueness from Phase3 remains intact.

Practical reconstruction is currently UNRESOLVED for these data and norm priors. A sharper independently justified physical analytic prior, much more accurate real source data and a controlled finite-packet error map may improve this; none is silently assumed. This limitation must reach the Phase5 readiness report.
