# Actual EEE source continuation: horizon theorem and the remaining infinity problem

Date: 2026-12-04. Investigation against the pinned source used by review v8.
Scope: the complete even-even-even (2,2)+(2,2) -> (4,4) channel and its two cyclic difference-frequency feedback channels. No approximate source is used. **Current source result:** endpoint existence/common-sheet holomorphy, the actual regulator invariance, and physical input exchange are now proved on the specified nonsoft domain by the completed companion proofs listed below. This does not by itself establish Route R, QNM simplicity, nonzero overlap, or the strict inverse-family theorem. Sections 2–5 retain the earlier investigation; their former infinity gaps are superseded by the completed certificates and sectorial proof.

## 1. Facts obtained directly from the pinned implementation

The files inspected are `external/BlackHoleNonlinearities.jl/jl/Source.jl`, `jl/generated/SourceEEE.jl`, `jl/HomogeneousSolutions.jl`, `jl/QFactor.jl`, `mma/SourceEEE.wl`, and `mma/CoefficientsEEE.wl`. The source is exchange-summed, with the projection factor (-1)^(m1+m2) in `make_source`. The exact mathematical source, rather than its floating-point evaluation, is intended throughout.

The generated function `source_eee` starts at line 59325. It is bilinear in the two pairs (phi_j, psi_j), where psi_j = d phi_j/dr. All higher derivatives have been eliminated using the homogeneous Zerilli equation. Its coefficients are rational functions of r and the two frequencies, with angular constants. The generated evaluator has **no explicit log(r) call**. Coefficients named `clog_1`, ..., `clog_4` occur through derivative terms such as `clog_1/r` (line 59415). Their names must not be mistaken for an explicit logarithmic coefficient in the evaluated source. `SourceScalarEEE` in the Mathematica source displays the rational bare source; the generated evaluator additionally contains the regulator terms.

Let f=1-2M/r, x=r+2M log(r/(2M)-1). For any of these channels write u,v for the signed parents and w=u+v for the signed output. The integral being approximated is

    I(u,v) = integral h_L(w,r) S_EEE[h_l1(u),h_l2(v)](r) dr/f(r).

Here all h are horizon-normalized solutions; parent normalization is applied afterwards. Up to fixed angular and exchange conventions, `QFactor.jl` supplies

    Qin = (-i)/(2 w A_L(w) A_l1(u) A_l2(v)) * atoh_factor * I.

`src/p2_analyze.py:news_b` supplies B = i w Qin/(2 sqrt(2) u v). Thus the explicit output 1/w cancels in physical news and the prefactor becomes atoh_factor/(4 sqrt(2) u v). This local cancellation says nothing about the complete soft limit because I and the regulator coefficients themselves have soft structure.

The current quadrature routine accepts Float64 frequencies, truncates both radial endpoints, and removes a fitted leading tail using wavelength averages. Its successful real-frequency convergence is not an implementation or proof of complex continuation.

## 2. A proved actual-source horizon continuation lemma

Fix a compact frequency parameter set that avoids zero and the poles of the explicit source coefficients and horizon-normalized parents/output. Put y=r-2M, and fix log y by continuation from y>0. The Zerilli equation is regular singular at y=0. Its ingoing Frobenius solution is

    h_l(z,r) = y^(-2 i M z) H_l(y,z),

where the harmless frequency-dependent normalization constant has been absorbed in H. Away from the Frobenius resonance set z=-i n/(4M), n=1,2,..., H is analytic jointly in y,z on a sufficiently small disk, locally uniformly in z. This follows directly from the regular-singular recurrence: the coefficient of the nth unknown is proportional to n(n-4 i M z). Ordinary majorants for a convergent regular-singular series are uniform on compact sets avoiding these denominators. Differentiation in r lowers the integral y-power by at most one.

Because the **actual full generated EEE source is a finite rational bilinear differential expression**, its horizon overlap has the form

    h_L(w) S_EEE[h(u),h(v)] dr/f
       = y^(-1-4 i M w) sum_{n=-k}^infinity b_n(u,v) y^n dy,       (H1)

for some finite integer k. The series converges locally uniformly; b_n are holomorphic on the chosen parameter set. No approximate-source or asymptotic-series assumption enters (H1). Extra zero coefficients or cancellations can improve k but are not needed for this result.

Initially where it converges, integration from 0 to epsilon gives

    I_H = sum_{n=-k}^infinity
             b_n(u,v) epsilon^(n-4 i M w)/(n-4 i M w).             (H2)

This series is meromorphic in the frequency parameters. To verify this rigorously, restrict to a compact parameter set avoiding the displayed denominators, choose epsilon strictly inside the uniform Frobenius radius, and use a Cauchy bound |b_n| <= C rho^(-n). For large n the new denominator is bounded below by n/2, so the series and all local parameter derivatives converge normally. Only finitely many exceptional n remain on each compact parameter set. Equation (H2) agrees with the original integral on its convergence domain and therefore is its unique meromorphic continuation from that germ.

**Conclusion.** Apart from the already excluded rational-coefficient/Frobenius poles, the horizon source endpoint can introduce poles only on

    w = -i n/(4M), n integer, n >= -k.                           (H3)

Some or all of these candidates may cancel. A resonance of the forced equation is not automatically a nonzero physical pole.

For the three cyclic channels, w=s,-a,a-s. Consequently their variable horizon-endpoint candidates lie on Re s=0 or Re s=a. The varying parent frequencies s-a and -s have Frobenius poles on these same vertical lines. Therefore a disk centered at a point q with Re q distinct from 0 and a can be chosen to avoid **all horizon endpoint and horizon Frobenius lattice singularities**, subject separately to the finite rational-coefficient pole set. In particular the horizon does not force a new pole at an off-axis q4 when a is real and a != Re q4. This is a genuine exclusion mechanism from the Schwarzschild surface-gravity lattice; it is not a generic residue identity.

Changing epsilon within the common Frobenius disk does not change the continued answer after adding the intervening finite segment: this holds in the initial convergence domain by direct integration, then everywhere locally by the meromorphic identity theorem. On any compact real radial segment [2M+epsilon,R], the rational ODE coefficients are regular and holomorphic in frequency. Analytic dependence of the ODE initial-value problem and integration on a compact interval therefore prove holomorphy of this finite bulk contribution. Consequently only the infinity endpoint remains after the stated local frequency exclusions.

This lemma does not certify a numerical enclosure for q4, certify its simplicity, or inventory every explicit coefficient denominator. The complete denominator dependency audit is now executable as `python src/p3_v9_source_structure.py`. It parses all 60,624 coefficient/source assignments and all 4,029 division nodes, evaluates denominator dependencies with exact integer angular values and symbolic u,v, factors them, and finds exactly the frequency factors u, v, u+v for each angular ordering (2,2,4), (2,4,2), (4,2,2), with no identically zero angular denominator. Thus explicit source coefficients introduce no nonsoft frequency anomaly in the candidate domain. The script does not evaluate source overlaps or prove tail cancellations.

## 3. Exact finite system for the full overlap

There is a useful exact reformulation that avoids inverting r(x). Define U_l(z)=(h_l(z),partial_r h_l(z))^T. Then

    U' = A_l(z,r) U,
    A_l = [[0,1],[(V_l-z^2)/f^2,-f'/f]].

All entries are rational in r and polynomial in z. For T=U_L(w) tensor U_l1(u) tensor U_l2(v),

    T' = (A_L tensor 1 tensor 1 + 1 tensor A_l1 tensor 1
          + 1 tensor 1 tensor A_l2) T.

The bilinearity just verified implies I'=c(r,u,v) T for an explicit rational row c. Appending I produces a nine-dimensional triangular rational differential system. This is an exact representation of the **complete** regularized source overlap, including every sign channel. The finite singular r locations include 0, 2M, and the Zerilli factors r=-6M/((l-1)(l+2)); for l=2,4 the latter are -3M/2 and -M/3. Working in r outside a disk enclosing these points avoids any assumption that r(x) is analytic in an unbounded tortoise sector.

At infinity the tensor system's leading exponential rates are

    i (sigma0 w + sigma1 u + sigma2 v), sigma_j=+1 or -1.

Since w=u+v, these are exactly

    0 (twice), +2iu, -2iu, +2iv, -2iv, +2iw, -2iw.

Adding the primitive adds another zero rate. Rational regulator coefficients cannot introduce an additional leading exponential rate. This algebraic fact is stronger than inspecting just the output wave. It does **not** prove a parameter-uniform sectorial normal form or analyticity of a selected connection coefficient: the persistent zero block and its algebraic/logarithmic terms still require treatment.

For u=a, v=s-a the nonzero rate thresholds occur only at a=0, s=a, s=0. The zero phase is an identity, not a threshold one may remove by excluding isolated s. No exponential damping can be claimed for it.

## 4. What asymptotic subtraction proves, and what it does not

For a single formal tail term one can calculate explicitly. With log r fixed along the positive ray,

    J_{k,j}(p) = integral_R^infinity exp(i p r)
                      r^(2 i M p-k) (log r)^j dr
       = [partial_beta^j {(-i p)^(-beta-1)
                           Gamma(beta+1,-i p R)}]_{beta=2 i M p-k}. (I1)

The equality initially holds for Im p>0. The right-hand side supplies continuation on a chosen universal-cover sheet of p != 0, with the branch inherited from that germ. An equivalent expansion of exp(i p x) uses the convergent binomial expansion of (1-2M/r)^(2 i M p) for r>R>2M. Thus **every finite collection** of subtracted tail terms has a controlled continuation away from its phase thresholds. Log derivatives do not create an isolated q4 singularity when p(q4) != 0.

For p identically zero, terms r^(-k)(log r)^j are integrable only for k>1. If k<=1 occurs, a finite-part prescription and its boundary/extraction interpretation are required. No numerical 1/R extrapolation proves the absence of such coefficients in every mixed-sign source component.

The decisive limitation: a finite inverse-power asymptotic remainder O(r^(-N)) multiplied by exp(i p r) is not integrable on the real ray if Im p<0, for **every finite N**. Consequently one cannot prove continuation near q4 merely by subtracting more terms and estimating the remaining real-ray integral by inverse powers. The formal formula (I1) is not a proof for the full source.

A viable contour proof must split the complete parent/output product into exact sign sectors and, for each sector, establish joint holomorphy and uniform asymptotic bounds for every individual Jost factor on the contour chosen to damp that sector's total phase. If p and -p are both present, one contour cannot make both decay. Distinct contours may be used only after proving that the split sectorial Jost functions represent the same physical real-frequency germ with compatible Stokes choices. The persistent p=0 sectors need separate algebraic estimates. The rational nine-dimensional system offers a precise place to prove these facts; an unproved invocation of its formal normal form does not establish them.

## 5. Sheet, matching, regulator, and physical extraction

A full common-sheet construction must start from the physical nonzero real-frequency germ of each signed channel, fix log(r-2M) and log r, continue the Jost bases and their connection coefficients along the chosen frequency path, and continue every incomplete-gamma/Stokes contribution from that same germ. Independent lateral choices for the seven phase families need not define the continuation of the physical sum. Complex conjugation of signed real-frequency identities is not an allowable continuation rule.

An admissible regulator change has the schematic form S -> S+L_w Q, with L_w=partial_x^2+w^2-V_L and Q bilinear in parents. Green's identity gives exactly

    integral h_L L_w Q dx = [h_L partial_x Q-(partial_x h_L)Q]_ends.

Thus regulator invariance follows only when the boundary term is either zero on the common sheet or is canceled by the corresponding transformation of physical extraction. A real-axis vanishing boundary term continues as zero if it is already a holomorphic/meromorphic function on that sheet. Pointwise oscillatory suppression on the real axis, or different finite-part choices after continuation, does not prove that hypothesis. The generated `zq` metric-reconstruction dictionary and the parent/master-to-news factors must be included in establishing the physical boundary coefficient. The cancellation of the explicit output 1/w in section 1 is the part checked here; it is not a full extraction-invariance proof.

## 6. Current completed source result and proof dependencies

The complete actual source has now been analyzed, without replacing it by arbitrary holomorphic numerators:

- `SOURCE_INFINITY_PROOF.md`, §§1–4, proves shifted-vertical Volterra construction and common-sheet factored Jost bounds in right-half sectors; §8 gives explicit common a=.25/Omega/r>=16 contours. Sections 8 and 10 close the actual source-tail identities and all zero phases.
- `SOURCE_TAIL_IDENTITIES.jsonl` contains successful exact rational identities for twelve distinct angular/sign cases:224,242,422 and all four parent signs. Every nonintegrable infinity coefficient vanishes; the tracked source expansion is through O(r^-4). `SOURCE_RAW_BASIS_IDENTITIES.jsonl` independently certifies all twelve raw bilinear matrix entries have O(r^-2) falloff, without a Jost recurrence (formal precision9).
- `SOURCE_HORIZON_PROOF.md` proves complete-source S=f exp(-iwx)A with A analytic at r=2. `SOURCE_HORIZON_MATRIX_IDENTITIES.jsonl` certifies all three angular orderings using the exact EF bare matrix and first ingoing Frobenius constraint. HREG explicitly restores the actual polynomial and logarithmic-derivative regulator terms. The direct overlap is holomorphic for Im w>-.25; no endpoint finite part is needed nearq.
- `src/p3_v9_source_structure.py` certifies all rational source frequency denominators are soft factors u,v,u+v. Its free-parameter dependency audit and `SOURCE_INFINITY_PROOF.md` §9 prove invariance of the actual six regulator choices and their zero leading Bondi-news change.
- `SOURCE_EXCHANGE_PROOF.md` gives the literal bare-source exchange certificate, effective-log invariance, and separate absence of both incoming and outgoing nondecaying regulator-difference amplitudes. The full physical overlap is exchange-symmetric, although the full regulated source is not pointwise symmetric. No hidden incoming R(w) pole is discarded.

Thus the **unnormalized actual full-source overlap** is holomorphic on the proved common neighborhood near the chosen q4. After normalization, its only remaining local singularity candidates are the explicit parent Jost and output Green denominators. Their exclusion/isolation, QNM simplicity, nonzero resonant overlap, reflection conditioning, and the nontrivial physical inverse family remain separate proof obligations, handled or audited elsewhere. No theorem-derived prediction follows from source holomorphy alone.

## 7. Physical real-frequency cutoff limit: the precise domain

Let E be any compact subset of the real two-frequency nonsoft region

    E subset {(u,v):u v (u+v) != 0},

with finite angular support in the audited channels. Test the quadratic response against F(u,v) in C_c^infinity(E). This includes finite-band packet polarizations used to determine the local cubic kernel. Signed reality partners are retained. It does not require the **entire** quadratic output of a real packet to avoid zero: the output measurement is projected to the specified nonsoft region; memory/zero-output components remain governed by the original protocol.

On E, real nonzero linear A_in has no zero by the conserved flux identity; horizon-normalized parents/output and their derivatives are uniformly bounded at infinity after separating phases. The actual rational source matrix M=O(r^-2), uniformly on E. Hence for r>=R0>=4 there is a finite C_E such that

    |h_L(w) S[h(u),h(v)]/f| <= C_E/r^2.

At the horizon HREG and the exact bare matrix give the uniform real-frequency bound

    |h_L(w) S/f| <= C_H,E,

because S=f exp(-iwx)A and |exp(-2iwx)|=1 for real w. The prefactors converting this overlap to physical news are smooth and bounded on E. Therefore, if B_(epsilon,R) is the amplitude obtained by integrating the actual source over [2+epsilon,R],

    sup_E |B-B_(epsilon,R)| <= C'_E(epsilon+1/R).              (C1)

This proves Fubini and dominated convergence for every F above, with

    |<B-B_(epsilon,R),F>|
        <= C'_E(epsilon+1/R) ||F||_L1.                        (C2)

The known reflection factors multiplying B in the cubic products are also bounded on E, so the same conclusion holds for the measured cubic kernel and its real polarizations. Only C0/distributional real-frequency convergence is asserted here; differentiating oscillatory phases in frequency needs the separate contour argument.

For the causal interpretation, use the actual retarded master Green problem with exact transparent homogeneous boundary maps at the two finite radial endpoints (ingoing at the inner endpoint, outgoing at the outer endpoint). Their physical branch is fixed by the real retarded Jost germ, not a growing-mode boundary choice. Its truncated-source outgoing coefficient is exactly B_(epsilon,R). Equation (C1) proves its unique band-projected radial-cutoff limit.

To identify that limit with the physical Einstein response, use the unchanged protocol hypotheses: existence of the perturbative retarded Einstein solution with fixed Bondi frame/charges, no independent quadratic incoming radiation, and its specified radiative trace. The fixed published TT reconstruction (Eq25, with Eqs18–19 and32) identifies the regularized master amplitude and the physical incoming/outgoing strain coefficients; differentiating strain supplies news. The new exact regulator/exchange identities show that the implementation preserves that same boundary/extraction map. [Bucciotti et al., Secs. III–IV](https://arxiv.org/html/2609.20934).

Equivalently, apply Green's identity on a finite radial annulus to that physical solution. The ingoing horizon boundary term vanishes by the proved EF regularity; the no-quadratic-incoming TT condition, transferred by the fixed reconstruction identity, removes the free incoming outer term. The surviving outgoing boundary coefficient is the limit of the source integral. Equations (C1)–(C2) justify taking that limit against the stated nonsoft packet tests. This is a conditional identification using the **original** existence/trace/charge protocol, not a new global Einstein existence theorem.

No step assumes that compact v support implies spacetime-pastcompactness: incoming radiation can lie at arbitrarily large radius on early t slices. Nor does this proof assert uniform finite-radius upper-half-plane bounds, a whole Bondi scattering tube, or a common lower bound on u-v. Transparent boundary causality is used before nonsoft spectral projection; spectral projection itself need not preserve a sharp time-support cone.

Finally, extension from these compact frequency tests to every Schwartz input would require actual tempered high-frequency and soft/memory distribution estimates. Those global estimates are not proved by (C1), and are not silently imposed as a new weakened admissibility class. The theorem's source continuation and local real-data identification use precisely the nonsoft compact test domain stated above.

## 8. Derived tempered extension away from the soft hyperplanes

The compact-frequency restriction in (C1) can be relaxed after a **fixed soft exclusion**. Fix delta>0 and consider real frequencies with |u|,|v|,|u+v|>=delta. This is not a global assertion at the soft corners.

For real z the horizon Volterra kernel is bounded by |V dx|/|z|. Since the actual l=2,4 potential is integrable on the whole real tortoise line, the unit-horizon solution obeys

    |h_l(z,r)| <= exp(||V_l||_L1/delta),

uniformly in real r and |z|>=delta. The differentiated equation gives a polynomial |z| bound for partial_r h outside a fixed horizon neighborhood. Flux gives |A_in(z)|>=1, so the same estimates hold for unit-incoming parents. No upper-half-plane or finite-R time-support conclusion is used.

For completeness there is an explicit real-frequency uniform EF majorant at the horizon. Write f=sum_{j>=1} f_j y^j, f_j=(-1)^(j-1)/2^j, U=sum U_j y^j, n=sum a_j y^j with a0=1. On |y|<=1/10 the actual l=2,4 rational U satisfy |U|<5 (for l=4 use U=126/(3r+1)^2+6/r^2+2/r^3). Hence |U_j|<=5*10^j. The exact recurrence has denominator

    n(n/2-2iz), whose modulus is >=n^2/2 for real z,

and all known terms involve only f_j,U_j and earlier a_j, with no additional z factor. Induction at R=1/100 gives

    |a_n|R^n <= 2R*5/(1-R/(1/10))
                         +2 sum_{j>=2}|f_j|R^(j-1)
                   =1/9+1/199 <1.

Thus |a_n|<=100^n for every real z. This supplies a convergent horizon disk and bounded finite EF derivatives, uniformly in real frequency. The exact bare EF matrix and HREG then bound the source quotient S/f by a polynomial in |u|+|v|, with constants depending on delta.

Indeed all actual source coefficients are finite rational functions whose **only** frequency denominator factors are u,v,u+v. After these are bounded below by delta, their numerator degree gives a finite integer D and a polynomial frequency majorant. The raw r^-2 matrix identity supplies the radial decay uniformly with the same polynomial bound; the compact radial segment has the same property by the preceding real-frequency Volterra bounds. Consequently (C1) strengthens to

    |B-B_(epsilon,R)|
       <= C_delta (1+|u|+|v|)^D (epsilon+1/R).                 (C3)

The constants and D are derived from the actual finite rational source and fixed potentials, not postulated as a generic decay class. Their coarse bounds do not claim the sharp joint GR high-frequency asymptotic coefficients or an unequal-frequency scaling law.

For every Schwartz frequency test supported a fixed positive distance from the three soft hyperplanes, the right side of (C3) is integrable. Dominated convergence therefore extends (C2) from compact-frequency tests to those Schwartz tails, in the tempered-distribution sense. The zero-frequency and memory extensions, and fixed nonradiative charges, remain exactly the original protocol hypotheses. Removing the fixed soft exclusion would require those threshold distribution estimates and is not proved by (C3).
