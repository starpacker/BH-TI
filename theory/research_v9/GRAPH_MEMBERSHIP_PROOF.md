# GR response membership by the actual perturbative solution graph

This note proves measurable and tempered dependence of the physical quadratic GR news map from the **existing Phase 1 perturbative existence/regularity assumptions**, using its Einstein equations, boundary conditions and Bondi extraction. It does not assume the desired continuity bound, a new nonlinear stability theorem, or absolute convergence of an uncut full spacetime source integral. It also does not assert ordinary upper-tube analyticity of the complete Bondi v→u map.

## 1. Assumptions, physical domain, and conclusions

Fix finitely many incoming angular modes and their physical reality partners. Let E be their real zero-DC Schwartz space. It is a closed separable Fréchet space. The strict physical subspace Ephys consists of compactly supported smooth histories with the same zero-DC and matched-charge conditions. Past-horizon smoothness is required on Ephys. E is only the exterior computational extension: arbitrary Schwartz tails are **not** asserted smooth in past-horizon Kruskal coordinates.

Use the following original physical hypotheses, already declared in `SCATTERING_PROTOCOL.md` and the Phase 3 goal: the perturbative Schwarzschild scattering solution exists with regular physical horizon behavior, sufficient decay and controlled asymptotic charges; the incoming news is exactly εJ, with no independent quadratic incoming radiation; the initial shear, mass, angular momentum and Bondi frame are fixed; and the physical outgoing quadratic news B(J,J) lies in H¹(ℝ_u)∩L³. Polarization defines B(J1,J2). On E the corresponding exterior perturbative response exists, with these same radiation/charge data, without requiring a smooth past-Kruskal extension for every Schwartz history.

The word “solution” here means an actual perturbative metric obeying the constrained vacuum Einstein equations and the physical boundary/extraction conditions, not an arbitrary abstract H¹-valued function. Uniqueness of its radiative output is the ordinary linear homogeneous uniqueness at second order, discussed in Section 5. It is not inferred from H¹ membership alone.

**Theorem.** On this domain and under precisely these existence/physical-boundary hypotheses, the actual quadratic news map B:E×E→H¹ is Borel measurable and jointly continuous. Thus there are finite Schwartz seminorms p,q and a constant C with

    ||B(J1,J2)||_H¹ ≤ C p(J1)q(J2).                 (G1)

Its stationary Schwartz kernel is tempered. The proof does not assume (G1). It encodes the actual local field equations and radiation limits as a Borel solution relation and uses uniqueness to obtain a Borel response. Local nonsoft source estimates and the independent TT/master matching then identify its selected frequency-band kernel with the audited physical Green overlap.

## 2. Polish spaces of actual fields

Work in a fixed regular hyperbolic gauge, or include its gauge vectors as auxiliary fields and impose the gauge equations. Use a countable smooth coordinate atlas on the Schwarzschild exterior and the required regular horizon patches. The finite-component C∞_loc field space is Polish: seminorms are the suprema of each finite derivative on a countable compact exhaustion. Tensor coordinate compatibility is a countable collection of continuous equalities. Taking the closed compatibility subspace and countable products preserves Polishness.

Let Z contain the first-order metric h, second-order metric k, any reconstruction/gauge auxiliary fields, and any nonradiative charge functions needed by the chosen physical representation. All are actual smooth local fields. Finite angular input sums produce finitely many angular modes at each fixed perturbative order; alternatively one may retain smooth sphere fields in the same countable-chart construction. Let F be the finite product of real H¹ output mode spaces, a separable Hilbert space.

The source is the actual complete quadratic Einstein source S_EH[h,h]. It is a finite local polynomial in metric jets with smooth Schwarzschild coefficients. On each compact coordinate patch it depends continuously on h in C∞_loc. No frequency numerator is substituted for this source.

## 3. Explicit Borel predicates

We define a relation A⊂E×Z×F using the following countable predicates. A relation involving continuous functions with equality zero on every compact can be tested on a countable dense set of chart points or compactly supported test functions. Real and imaginary parts are used when a harmonic representation is complex.

### 3.1 Field equations and constraints

Impose the exact first- and second-order Einstein equations

    E h=0,  E k=S_EH[h,h],

the chosen regular hyperbolic gauge, its propagated constraints, and chart compatibility. Each residual is a finite-order continuous function of local jets; its vanishing on the countable exhaustion is closed, hence Borel. The same applies to reconstruction equations and to fixed local quadratic gauge/extraction corrections. These predicates use the complete metric equations, including constraint components; they are not merely a scalar Zerilli forcing model.

### 3.2 Incoming radiation, horizon conditions and charges

At a finite extraction radius R, the regular-gauge metric and its prescribed finite derivatives give a smooth trace in advanced time v or retarded time u. The angular physical STF projection and each local nonlinear correction are continuous operations at fixed R. The incoming physical limit is required to have first-order news J and quadratic news zero, with initial shear zero. Impose these equalities as distributional boundary limits using the explicit criterion in Section 3.4. Fix the initial/matched mass, angular-momentum and frame charges by their corresponding scalar or angular trace limits. A finite-order charge expression is continuous at each finite radius, so its countable limit condition is Borel.

For Ephys, include a smooth metric extension across the past horizon as an auxiliary C∞ field in a regular Kruskal chart and impose the restriction equalities. Vanishing free past-horizon radiation and the physical future-horizon condition are expressed by the analogous characteristic traces and regular coordinate compatibility. For E, omit the unjustified claim of smooth past-Kruskal extension for arbitrary Schwartz tails; retain the physical exterior retarded/no-free-radiation and controlled-charge conditions defining that extension.

Retarded support or a chosen zero-past construction may also be imposed through its actual characteristic data. It is not obtained from the descriptive-set argument. No independent higher-order incoming homogeneous solution is admitted.

### 3.3 Future Bondi extraction

Let T_R(k,h) be the finite-radius physical news extraction in the fixed Bondi frame, including its actual quadratic metric/gauge terms. At each fixed R it is continuous in the local fields. Impose

    T_R(k,h) → N  in D'(ℝ_u×S²) as R→∞,          (G2)

where N∈F is the auxiliary proposed physical output. The existence of the physical Bondi news, assumed in Phase 1, means exactly that this asymptotic extraction has this limit. We are not replacing (G2) by source-cutoff convergence or interchanging it with another limit. Equation (G2) is expressed by the Borel predicate below.

### 3.4 Countable criterion for a genuine distributional limit

This is necessary: convergence on a countable dense family alone is not a distributional convergence criterion.

For each compact time interval K_m=[−m,m], take a countable rational-linear family F_m dense in C∞ functions supported in K_m with its full C∞ Fréchet topology. Write p_k(f)=max_{j≤k}||∂^j f||∞, including finitely many angular derivatives if needed. For the smooth extracted distributions L_R and proposed limit N, impose:

    for every m, there exist integers k,C,n0 such that
    |〈L_R,f〉| ≤ C p_k(f)
    for every rational R≥n0 and every f∈F_m;       (G3)

and

    for every f∈F_m and integer j≥1, there exists n1
    such that |〈L_R−N,f〉|<1/j
    for every rational R≥n1.                    (G4)

All quantifiers range over countable sets, and every scalar pairing is continuous in the fields and in N at a fixed radius. Thus (G3),(G4) are Borel conditions. Smooth dependence of the finite-radius trace on R extends the inequalities and convergence from all rational R to all real R. The uniform finite-order bound (G3), density in the required C^k norm, and continuity of N as a distribution extend convergence from F_m to every smooth compactly supported test. Hence these predicates imply the full (G2).

Conversely, full distributional convergence yields (G3) by uniform boundedness of distributions on each compact test space, and yields (G4). Thus the predicate is equivalent to the actual distributional limit; it has not weakened the asymptotic condition to a dense-test pseudolimit. Use the same criterion for incoming/horizon radiation and any distribution-valued asymptotic constraint.

Bounds or decay clauses in the original physical solution class can likewise be imposed by countable compact suprema and countable limits. A fixed finite decay order with unspecified finite constant is a countable union over integer constants. If the physical statement permits “some finite order”, take the countable union over that order. None of these steps chooses a weaker physical bound.

## 4. Projection, unique output and measurability

The relation A is Borel in the Polish product E×Z×F. Its projection

    G={(J,N): there exists an actual field tuple z
                          with (J,z,N)∈A}

is analytic. Gauge auxiliaries need not be unique; the physical radiative output must be unique. Under the perturbative existence and physical uniqueness hypotheses, G is the graph of a total function J↦B(J,J) on E.

For any open set U⊂F, its inverse image is the projection of G∩(E×U), hence analytic. Its complement is the projection of G∩(E×(F\U)), also analytic because the graph is total and single valued. The analytic/coanalytic (Souslin) theorem implies that the inverse image is Borel. Thus J↦B(J,J) is Borel. Real polarization makes the two-input map B(J1,J2) Borel as well.

This argument uses the actual constrained metric and exact Bondi extraction. It does not assume that an arbitrary postulated response numerator is measurable, and it does not declare every cutoff solution a physical solution. It avoids a new unproved absolute-integrability or source-cutoff-exhaustion hypothesis.

## 5. Why physical uniqueness is the second-order linear uniqueness

For two admitted perturbative solutions with the same first-order incident data, first-order metric differences are pure gauge or fixed charge modes; the regular physical linear scattering problem fixes their radiation. At second order their source difference is therefore pure gauge, removed by the common gauge/frame choice. The radiative gauge-invariant difference satisfies the homogeneous Schwarzschild Regge–Wheeler/Zerilli equation with zero data on both incoming characteristic boundaries.

In the ordinary physical scattering class this homogeneous difference is zero. One proof uses the positive canonical energy and its characteristic flux identity: the entire incoming energy consists of the I− and H− radiation fluxes; both vanish. There are no negative-energy bound states, and no radiative zero-energy resonance for l≥2. The latter follows directly by integrating the zero-frequency equation: regular/decaying end conditions give ∫(|ψ′|²+V|ψ|²)=0, so ψ=0. Equivalently, the real-frequency two-ended scattering matrix is flux preserving and has no nonradiative kernel; threshold charge modes are treated separately. Finite-energy scattering completeness for the actual positive Schwarzschild master operators is a linear result, not a new nonlinear stability assumption. The Regge–Wheeler low/high-energy construction and its Zerilli intertwiner are described in `PHYSICAL_CLASS_NOTE.md` Section 8.1.

The relevant finite energy/falloff is the physical one after constraints and Bondi extraction, not a new arbitrary norm on all metric components. On a regular Cauchy slice, smooth-horizon behavior controls the horizon end, and the asymptotically flat radiative/charge expansion with the declared sufficiently decaying news controls the infinity end; charge pieces are separated before taking canonical radiative energy. For the exterior Schwartz extension, use the same retarded finite-flux scattering class, without asserting smooth past-Kruskal behavior. Nonradiative l=0,1 homogeneous changes are mass, spin and frame/gauge changes, fixed by the initial/matched charges and frame. They cannot furnish a second response operator with the same physical data.

Thus uniqueness comes from the actual homogeneous equation and its physical boundary/charge conditions. Merely postulating an H¹ outgoing function without those conditions would not justify the uniqueness step.

## 6. Automatic continuity and tempered kernel

Each fixed-input section of the Borel bilinear map is Borel linear between Fréchet/Polish topological vector spaces and is continuous by automatic continuity. For clarity, separate continuity gives joint continuity without guessing a bound. With increasing seminorms q_n on E, the closed sets

    X_n={x: ||B(x,y)||_H¹≤n q_n(y) for every y}

cover E. Baire gives one X_n with nonempty interior. Taking differences and using bilinearity bounds B on a zero-neighborhood in its first slot and a seminorm ball in its second. Rescaling yields (G1).

A stationary representation must respect the zero-DC domain. An arbitrary fixed-bump projection from full Schwartz space does not commute with time translations and cannot be used to infer stationarity of an ambient kernel. Instead use the continuous translation-equivariant isomorphism

    ∂: S(ℝ)→E_zeroDC,  F↦∂F,
    inverse J↦∫_(−∞)^t J(v)dv.

Zero DC makes this primitive Schwartz at both ends. Define the full-Schwartz bilinear map

    Btilde(F,G)=B(∂F,∂G).

It is continuous and stationary, so the Schwartz kernel theorem gives a stationary tempered kernel, reducible to two lag variables. B on its actual zero-DC domain is recovered exactly through the unique Schwartz primitives. On nonsoft frequency bands its multiplier is Btilde_hat/[(-iz1)(-iz2)]. Soft annihilator terms are not inferred from this quotient; the physical graph fixes the response on its actual domain.

For the common-clock finite-boundary causal representation, ∂ does not enlarge support, so Btilde has a lag kernel supported in the nonnegative quadrant. Convolving that kernel with the retarded Heaviside primitive in each lag is well defined: convolution on this cone is proper on every compact set. It remains a finite-order tempered distribution and causal. Its transform divides by (-iz1)(-iz2) in the upper tube, producing only the allowed inverse-height factors. This gives a stationary causal extension of the finite-boundary kernel compatible with zero-DC inputs and the fixed past integration constants. No such nonnegative-lag claim is made for the complete null-infinity map; its stationary Btilde kernel and exact zero-DC recovery suffice there.

The output H¹ bound and the known linear reflection L² bound imply continuity of the full cubic absorption functional and the physical compact-time cutoff/DC-bump limit in PHYSICAL_CLASS_NOTE Section11. No nonstationary projection is used to deduce a stationary physical kernel.

## 7. Finite-boundary causality uses the actual full exterior trace

Fix x_R=r_*(R). Define the finite-boundary response to be the trace of the **actual full retarded constrained exterior solution** at r=R, in its fixed physical gauge/regularized-master representation. This trace includes radiation generated by sources at r>R. It is not an independent truncated Einstein problem, and its incoming quadratic characteristic at R is not set to zero. Consequently no source cutoff has broken the constraints: they are inherited from the same actual metric field used for the null extraction.

A past input at I− can influence (t,x_R) only at v≤t+x_R, since advanced time v=t+x is nondecreasing along future causal curves in the exterior. The local quadratic Einstein source does not enlarge the union of the causal pasts of its parents, and the retarded propagator preserves that property. In the common clock τ=t+x_R the two-input trace kernel therefore has nonnegative Volterra lags. This is a domain-of-dependence statement about the hyperbolic, constraint-preserving physical solution; descriptive set theory supplies no support information.

For a precise tempering target, use a weighted separable Hilbert space H_R=L²((1+t²)^(-m)dt) for a sufficiently large fixed integer m. The declared initial Schwarzschild and final stationary Kerr behavior with controlled charges gives bounded or polynomial formal perturbative coefficients at fixed R; the fixed-frame expansion of a remnant boost/translation can introduce polynomial secular coordinate terms, which this weight permits. Radiative fixed-gauge traces decay; stationary charge pieces need not be L² without the weight. At quadratic perturbative order a weight admitting quadratic polynomial coordinate terms, for example m=4, suffices. This records the existing stationary/controlled-charge asymptote rather than asserting a new exponential stability estimate.

Repeat Sections 2–6 with the same actual metric solution graph and an auxiliary H_R output equal to that fixed-R trace, tested against a countable compact test family. Physical gauge/frame fixing gives uniqueness of this trace; local trace equalities are Borel. The result is a continuous bilinear Schwartz map into H_R. Since H_R embeds continuously in tempered distributions, its stationary lag kernel is tempered. Combined with the nonnegative support just proved, the Fourier–Laplace transform has the standard polynomial/inverse-height bounds in the common clock τ. One can alternatively obtain its finite-order estimates from the ordinary positive-energy fixed-radius linear propagator and local quadratic source, but no separate artificial boundary problem is needed here.

The finite trace and the null output are compatible by construction: both are extractions from the same actual full metric, and (G2) is the physical asymptotic limit. Converting the finite trace clock to u_R=t−x_R gives v_j≤u_R+2x_R, hence its radius-dependent advance exponential. There is no radius-independent upper-tube conclusion as R→∞. Source events at unbounded x have u−v=−2x. Thus the complete Bondi response is not falsely presented as an ordinary finite-advance causal transfer function. Graph measurability proves tempering, while the physical domain of dependence proves finite-boundary support; neither is substituted for the other.

## 8. Actual local frequency source matching and the remaining scope

The exact full-source infinity matrix O(r^−2), the exact horizon source f·exp(−iwx) times an EF-analytic coefficient, the physical TT/master extraction identity, and the regulator Green identity are proved independently in the source notes. On any compact nonsoft real frequency band these give ordinary dominated radial limits with controlled tails and identify the physical band response with the audited complete source overlap. They also fix its local continuation near the certified QNM. This is stronger than numerical cutoff agreement and does not use the graph theorem to manufacture holomorphic numerators.

The present argument proves global measurable/tempered dependence under the original perturbative existence/physical-decay assumptions. It does **not** prove a new all-frequency quantitative GR asymptotic expansion or derive every soft coefficient from a nonsoft compact-band estimate. The leading physical memory/charge identity remains the asymptotic Einstein constraint identity with the original fixed data; the compact covariant deformation has independently proved zero added memory and soft suppression. Any additional claimed numerical high-frequency/soft coefficient must still be derived, not assumed as a consequence of graph measurability. The deformation's order-zero hard-frequency increment does not require enlarging the general tempered-growth class and is flat on the stated nonsoft joint cones.

Nor does this proof assert absolute convergence of a full uncut spacetime source integral, or interchange time/radial/null limits. Those are unnecessary for (G1): existence of the physical metric and its exact radiation trace are the old hypotheses; measurability and finite-seminorm continuity are the new consequences. The independent exact nonsoft source estimates supply the physical local QNM germ needed by Route R.


## 9. Standard mathematical references

The graph argument uses the ordinary analytic/coanalytic Borel theorem and the analytic-graph criterion for functions; see Anush Tserunyan, *Introduction to Descriptive Set Theory*, author lecture notes, Corollaries13.7(Souslin) and13.8(analytic function graph iff Borel), October25,2026 revision (12.7/12.8 in the earlier revision), https://www.math.mcgill.ca/atserunyan/Teaching_notes/dst_lectures.pdf . The explicit proof in Section4 states precisely the form used here.

For automatic continuity of the additive linear sections, see Christian Rosendal, *Automatic Continuity of Group Homomorphisms*, Theorem2.2: Baire-measurable homomorphisms between Polish groups are continuous, https://homepages.math.uic.edu/~rosendal/PapersWebsite/AutomaticContinuity06.pdf . Borel sections are Baire measurable. The subsequent bilinear Baire argument is displayed in Section6. These standard functional-analytic tools are not claimed as project novelty.
