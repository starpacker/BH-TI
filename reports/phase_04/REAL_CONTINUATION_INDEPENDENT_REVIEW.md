# Independent review of bounded-analytic real-data continuation

Reviewed 2026-12-04: `src/p4_real_continuation.py`, its mathematical note/tests, actual raw real-kernel/channel files and corrected endpoints, canonical processed tables, and the continuation assessment. This scoped review executed only algebra and analysis of existing data. No implementation was edited and no nonlinear Einstein-source solve, held-out computation or direct-residue evaluation was run.

## Assessment and findings

**No critical mathematical or physical-normalization defect identified in the executed assessment.** The fixed-rectangle conformal coordinate, strict-interior Schur interpolation, conservative analytic noise inequality and real pole-clearing factor are consistent. All 15 noisy cases remain unresolved; the declared M=100,10000,1e8 are sensitivity hypotheses, not independently certified GR norm bounds. The assessment does not establish a practical residue reconstruction or physical information loss.

**Important API validation finding, REPAIRED / VERIFIED:** initially `noisy_disk` zipped errors without checking length or sign. A single node/value zero with error=-1, target .2 and M=1 could return a negative radius labeled controlled. Mismatched arrays could silently omit uncertainties. The implementer added matched/distinct array checks, finite positive M, finite nonnegative errors and finite interior coordinates/data. The new regression and all six scoped tests pass; the independent negative-error probe now rejects the input. Current actual data errors were always positive and complete, so the repair does not change the recorded unresolved conclusions.

**Minor boundary-extremal status limitation:** `schur_disk` rejects |alpha|>=1. For alpha=1 the constant function F=1 is a valid norm-one solution, but the diagnostic currently says nominal data are incompatible. This strict-interior implementation should either handle compatible extremal cases or distinguish an unsupported boundary case from genuine incompatibility. Returning an unresolved prior disk is conservative, so this does not generate a false successful reconstruction or affect the present actual-data cases. The edge fixture is retained in `precision_and_edge_checks.json`.

**Boundary finding REPAIRED / VERIFIED during review:** the implementation now handles |alpha|=1 as a forced constant in the current transformed Schur function, verifies all remaining transformed values equal that constant, and maps it back through the accumulated Möbius transform. Otherwise it rejects incompatible boundary data. Independent post-fix fixtures recover center=2/radius=0 for constant data at M=2 and reject contradictory boundary values; the new regression passes. The historical edge output remains preserved separately. Both reported API findings are closed; all seven final scoped tests pass.

Additional future hardening: explicitly reject nonfinite raw channel diagnostics before all comparison operations; NaN comparisons can otherwise bypass some raw-to-derived checks. The present raw values are finite and were independently crosschecked below. The real-data validator should eventually enforce complete per-channel frequency/parity identities and raw-Q/reflection conversion rather than checking only final C/K/P/H fields.

## Formula checks

The frozen rectangle has width .06 and height .135. Nome exp(-2 pi height/width) gives K'/K=4.5; the linear scaling maps it to (-K,K)x(0,K'). The Jacobi sn and upper-half-plane Cayley transform have the correct orientation. The mpmath parameter is m=k^2, whereas the theta quotient defines k. This agrees with the primary [NIST DLMF conformal-mapping description](https://dlmf.nist.gov/22.18.ii). Independent checks recover the elliptic aspect ratio beyond 100 digits, unit boundary modulus at representative points on all four sides, and interior target/node coordinates. The exact formula is mathematical; these numerical map checks are not interval certification.

Schwarz-Pick removal and its inverse matrix are consistent: F=(alpha+b F_next)/(1+conj(alpha)b F_next). Multiplication in the implementation order maps the free final disk to the original target disk. Solving the boundary-circle inequality gives exactly its center M(B conj(D)-A conj(C))/(|D|^2-|C|^2) and radius M|AD-BC|/(|D|^2-|C|^2). As an independent check, a Pick-matrix augmented-target Schur-complement calculation reproduces the recursive disk center/radius on complex-node, nonconstant bounded-function fixtures within about 2e-120 at 120 decimal digits. The zero-data radius test also agrees with M times the finite Blaschke product modulus.

For B_N=product b_j, B_N'(z_j)=product_{k!=j} b_k(z_j)/(1-|z_j|^2), as coded. The cardinal quotient is analytic across z_j, equals the required unit data there and vanishes at the other nodes. On the unit circle its modulus is bounded by 1/(|B_N'(z_j)|(1-|z_j|)); the maximum principle gives the stated sup norm. If H0 is a bounded exact nominal interpolant, subtracting the cardinal interpolant of actual data errors from H-H0 gives an analytic function with all node zeros and norm at most 2M+sum epsilon_j||L_j||. Dividing out its finite Blaschke product proves the reported noise inequality. Selecting the prior disk when it is contained in the computed noise disk is conservative. These statements require actual norm/error bounds; empirical errors and hypothetical priors do not become rigorous observations by using the inequality.

On the real interval A_l(-w)=conj(A_l(w)) in the fixed horizon normalization. The frozen divisor therefore reduces to

    P(s)=|Ain_2(a) Ain_2(s-a) Ain_4(s)|^2 >0.

No factor 2iw from a determinant belongs in P, and there is no minus sign. The homogeneous outputs of the three actual channels are -a, -(s-a), s; their squared incoming moduli give precisely this product. The physical cyclic angular labels 2,2,-4 are all even, so C_k=-R_k B_k is correct. Summing all three before multiplying by P is required and is performed.

## Actual-data lineage and numerical checks

Independently assembled each canonical table from original interior rows plus separately rerun node-0/node-16 endpoints and compared every field with the saved canonical CSV. The matches are exact. Each canonical variant has 17 ordered rows in [.800,.818] and 51 distinct actual cyclic channel rows. Both original upper-endpoint violations are preserved; both replacement endpoint values equal the frozen endpoints. PROJECT.md and frozen predictions have no diff against the approved baseline. The repair does not enlarge I or G.

For all 102 canonical channel rows, independently checked parent frequency pairs and reconstructed physical B directly from recorded Q and signed frequencies, and R from the conjugated raw Aout/Ain ratio. Maximum Q-to-B discrepancy is below 5.0e-17; maximum raw-to-physical R discrepancy is below 2.0e-16. The production validator additionally verifies each C, the complete K sum, the positive P product, H=PK and Wronskian diagnostics. Current individual source-integral and channel data remain retained, rather than being synthesized from the final K.

All 17 empirical data-error estimates were independently recomputed from the two radial variants, P sum|C| times the retained Phase 2 empirical reference floor .0006831431, and the observed endpoint perturbation floor. The latter is 0.0002592550421004383 in H. This observed one-ulp frequency sensitivity must be treated as a numerical-arithmetic limitation. Transferring an observed floor across the band is an empirical assumption, not a certified continuum error bound. No independent compact-time or DC-leakage experiment is represented by these monochromatic data.

Recomputed all 15 case statuses from actual canonical data and the frozen selected q: all remain unresolved. The full-node geometry gives |B_N(z_q)| approximately .8356180211 and cardinal target l1 norm approximately 1.27289086649e11. Nominal 17-node compatibility failures persist at both 120 and 200 arithmetic digits for every declared M. This is not a proof that noisy physical GR data violate an analytic prior: nominal floating data, empirical errors, physical constraints and a rigorously justified norm prior are different inputs.

The closest sampled pseudohyperbolic distance about .98884325 and the illustrative count 821 are geometric diagnostics within this ambient norm-prior model. Repeated samples at one location do not create additional analytic zeros; the count is neither a sufficient data requirement nor a lower bound for every possible physically informed recovery scheme. The proof text correctly records these limitations.

No direct physical residue file is consumed. The selected q comes only from the approved linear certificate. No held-out nonlinear target is input or output. The implementation and note distinguish ambient bounded-analytic interpolation from the much narrower GR response class and explicitly preserve continuous-data uniqueness and the Route O block.

## Preserved review evidence and scope

`data/raw/p4/real_continuation_independent_review/` contains:

- `unit_tests.log`: six tests after the noise-guard repair; `post_fix_unit_tests.log` passes all seven after the extremal-boundary repair.
- `math_checks.py/json/log`: independent Pick-matrix disk derivation, conformal aspect/boundary checks, canonical/raw physical-factor lineage, all 15 case replays and the repaired negative-error API probe.
- `precision_and_edge_checks.json/log`: actual 17-node precision sensitivity and the boundary-extremal status limitation.
- `post_fix_edge_checks.json/log`, `post_fix_math_checks.log`: independent verification of the boundary repair and unchanged actual-data/formula checks.
- `error_lineage.json/log`: all 17 independently recomputed empirical errors.
- `execution_provenance.json`: commands, exit status, versions and code/data hashes.

Practical real-data recovery remains **UNRESOLVED for this implementation, these data and these declared hypotheses**. Rigorous GR analytic norm bounds, certified source/observation errors and controlled finite-packet cutoff/DC errors remain missing. These results cannot be promoted to a theorem of physical nonuniqueness, information loss, failed Phase 3 identifiability or Phase 5 readiness.
