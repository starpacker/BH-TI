# Independent review of direct physical residue

Reviewed 2026-12-04 against implementation commit `8e9aae2` and the associated working-tree direct certificate/normalization proof. Scope: direct gravitational normalization, incoming-amplitude limit, interval assembly, and independent DOP853 source-overlap/residue implementation at the authorized a=1/4 anchor. No held-out computations were performed. The reviewer modified no implementation, configuration or approved source.

## Assessment

**No critical or important physical or mathematical normalization defect identified.** The canonical parent-amplitude limit, Green-function residue, exchange factor and physical STF conversion agree. The certified physical bilinear news residue is approximately

    Res B = -0.02963367629 - 0.03254371577 i,
    |Res B| approximately 0.04401418188,
    relative rectangular uncertainty approximately 1.588e-8.

The source-overlap certificate reuses the approved finite integration and the reviewed improved endpoint bound. A separate DOP853 implementation recomputes the fields, complete source quadratures, connection, parent amplitudes and determinant derivative. It consumes neither thermodynamic K nor a rearrangement of the final theorem. Its numerical errors remain empirical. This establishes a useful direct reference at one development anchor; it does not complete thermodynamic reconstruction, independent residue-path comparison or finite-packet PDE validation.

**Minor numerical reporting finding:** the first reviewed certificate reparses a serialized B, computes its radius, then serializes that reparsed B again for publication. The next parse rounds its Arb radius upward again. The published complex string gives a relative radius 1.5872068815604763e-8, marginally larger than the accompanying 1.5872068795898347e-8 bound. This has negligible practical effect but the sharp published bound should cover the exact published string. Freeze a final string, parse that string for metrics, and publish the same frozen string. The same pattern applies to any overlap serialization using this sequence. Historical pre-fix outputs/checks are retained in this review's artifact directory. The earlier tail review's large default-display widening was otherwise fixed by exact dyadic decimal serialization.

**REPAIRED / VERIFIED during review:** both implementations now freeze each final complex string, compute metrics from its parse, and publish the frozen original string. Published radius bounds include an explicit tiny outward margin. The new exact-artifact radius tests pass; independent post-fix certificate replay and ball-radius audit confirm that the bounds cover the actual published balls. There is no unresolved reporting finding in the reviewed current implementation. `post_fix_certificate.json`, `post_fix_unit_tests.log` and `post_fix_ball_audit.json/log` retain this verification separately from the historical replay.

## Independent normalization reasoning

For the radial operator d_x^2+z^2-V, the Green function with ingoing left solution h and outgoing right solution F is h(x_<)F(x_>)/D, D=W[h,F]. Its derivative jump is +1, fixing the overall sign. The outgoing source coefficient is integral h S dx / D. At the simple selected pole h(q)=Aout(q)F(q), so its residue is Aout(q) Iplus / D'(q). The source and parent-frequency dependence are analytic at the pole and therefore enter by their values there; they do not generate an extra derivative term in the residue. The approved C is exp(2iqx) m(q)/n(q)=F(q)/h(q), making Aout=1/C correct.

For orthonormal E STF tensors, g_l=sqrt((l+2)!/[2(l-2)!]). Independently reducing the factorials gives g2=2 sqrt(3), g4=6 sqrt(5). The parent news factors are -ia g2 Ain(a) and -ib g2 Ain(b), while output news multiplies the master coefficient by -i(a+b)g4. The full exchange-summed distinct-tone source produces 2B(J1,J2); division by two is required for the symmetric bilinear B. There is no second perturbative factorial or extra angular coefficient. The expression reduces algebraically to

    Res B = i sqrt(5) (a+b) Aout Iplus /
            [4 a b Ain(a) Ain(b) D'(q)].

This independently agrees with `news_residue` and with the direct DOP853 physical conversion. The derivation uses master/news amplitudes rather than the scalar-Q adapter or any thermodynamic identity.

## Canonical parent-amplitude lemma

The reviewed residual transport makes gamma=n/P Cauchy on the upper ray because gamma_t is integrable, with its limit in gamma(T)+Delta_gamma. As P tends one, this is also lim n. Identifying that constant with canonical Ain is justified at the present positive-Re, nonpositive-Im parent frequencies, rather than being an arbitrary finite-radius fit.

An explicit kernel argument supports the quadrant deformation in the proof. On the large right-quadrant arc r=R exp(i theta), for z=u+iv with u>0 and v<=0, Im(zr) has derivative R(u cos(theta)-v sin(theta))>=0. The exponential in the forward incoming-factored free propagator is therefore bounded by one for the leading r term. The tortoise correction 2 log(r/2-1) changes this exponential by a uniformly bounded factor: the log modulus change is O(1/R) and its argument change is bounded by pi/2. Thus the full free Volterra kernel is uniformly bounded on the arc. The rational potential contributes integral |V dx|=integral |U dr|=O(1/R). The canonical real-ray incoming solution has factored value 1+O(1/R) and derivative O(1/R^2); Volterra/Gronwall propagation preserves the unit constant at the upper endpoint. Moving the endpoint a bounded horizontal distance to the ray Re r=3 changes it by a vanishing correction. No coefficient pole or logarithm cut is crossed in the exterior deformation.

The canonical outgoing F(z), constructed on the approved upper ray, has bounded outgoing factor and gives e^(izx)F(z)=e^(2izx)(1+O(1/r)), which tends zero because Re z>0. Hence in h=Ain F(-z)+Aout F(z), the upper-ray limit of e^(izx)h is Ain. A possible subdominant outgoing Stokes addition cannot change this limiting constant. These frequency-sector restrictions matter; no arbitrary-sector assertion is approved here.

## Numerical implementation and evidence

The DOP853 path is substantively different from the validated Taylor/Arb finite integration. It uses its own factored ODE propagation with SciPy dense output, Gauss-Legendre source quadratures, numerical t=T/y infinity-tail integration, independently extracted connections/parent Wronskians, and central determinant differences. The shared exact Einstein-source expressions and selected q are legitimate common physical inputs. No interval overlap midpoint is read as a computation target. The infinity approximation and leading horizon tail are explicitly estimated; no floating-resolution difference is used as a rigorous enclosure.

Independent audit of all retained recorded variants confirms:

- Coarse overlap and physical B lie outside the sharp interval rectangles. This failed sharp comparison must remain visible; it is not evidence against the enclosure because the coarse run has estimated finite-resolution error.
- Medium, fine and boundary overlap and physical B lie inside their respective sharp interval rectangles.
- Every recorded numerical Dprime lies outside the much sharper derivative rectangle. The central-difference step sequence has visible O(delta^2) truncation; final B containment must not be described as certification that every numerical factor is enclosed or that all numerical errors are bounded by the interval-reference radius.
- Final B containment is a rectangle test, not a Euclidean-disk test. The measured distance to the interval midpoint is about 4.02e-10, which can exceed one coordinate radius while remaining in both coordinate intervals.

The final error summary correctly retains these distinctions: fine/medium relative change is about 2.87e-11, while the conservative empirical uncertainty is 3.415e-8 absolute (7.76e-7 relative), dominated by derivative-step variation. It does not identify a resolution difference with a rigorous error bound, or claim that DOP853 derivative estimates are certified.

Executed review evidence is preserved under `data/raw/p4/direct_independent_review/`:

- `certificate_replay.json`, `certificate_replay.log`: fresh direct interval assembly, without thermodynamic input.
- `unit_tests.log`: all three direct certificate/solver tests PASS.
- `math_checks.py/json/log`: independent symbolic physical normalization, actual q-box agreement, parent amplitude-disk assembly checks, all four variant containments, derivative comparison and exact published-ball radius audit.
- `dop853_fine_replay.json/log`, `dop853_replay_audit.json`: independent fine DOP853 rerun, about 62.6 seconds. Computed physical B and overlap are identical as stored decimal strings to the original fine run and both lie in the corresponding interval rectangles.
- `execution_provenance.json`: commands, exit status, Python/Flint versions and relevant hashes. The direct GR source/approved field code inspected has no diff from the approved baseline.

The direct certificate excludes zero in each divisor, retains the parent transport disks and source/connection/derivative uncertainty, and records input hashes. All actual q boxes agree. As a minor future hardening measure, its entry point should explicitly reject a conditioning record from a different q box and assert the complete prerequisite schema, even though those files are correct in the present replay.

The reviewed endpoint and direct physical calculation support production development. They supply no evidence yet for thermodynamic Path A, real-data continuation conditioning, or independent finite-packet time evolution.
