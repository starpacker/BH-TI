# Independent adversarial review of Phase 3 v9

Date: 2026-12-04. Reviewer task: independent mathematical/code scrutiny against `phase3_goal.md` and `phase3_revise.md`; no author proof or implementation file edited. Base reviewed by the task is `4f1f680489914e9c2e8555a9ac388092e0b6e4c9`; v9 files are an uncommitted, moving research snapshot. This report evaluates the mathematical evidence, not the author's PROVED labels. No Phase 4 computation was performed.

## Finding and exact scope

The v9 evidence is substantially stronger than a numerical QNM or source-overlap probe. The linear selected-pole proof is an executable validated enclosure. The source proofs use the actual pinned EEE evaluator, exact rational identities, and uniform sectorial estimates. I have found no concrete error invalidating the selected EEE pole-isolation mechanism in the inspected equations and code.

This is not a certification of all nonlinear Schwarzschild scattering channels, a globally least-damped QNM, or stable numerical recovery without analytic priors. The strongest forward conclusion supported by the inspected evidence is local isolation of the unique certified simple l=4 zero for the selected (2,2)+(2,2)->(4,4) triad, together with its two audited cyclic feedback channels, at a=1/4. The nonzero actual full-source overlap is certified, with conservative lower bound 0.54. The paired reflection factor is holomorphic, finite and nonzero on an explicitly controlled neighborhood.

**Final narrow disposition after reviewing the added `GRAPH_MEMBERSHIP_PROOF.md`: P3.1 and the selected-residue Route R content of P3.2 PASS within the originally approved Phase 1 perturbative existence/physical-boundary assumptions.** The added solution-graph proof closes the original measurability/continuity objection without assuming cutoff convergence. Its explicit countable distributional-boundary predicates, actual physical homogeneous uniqueness, translation-equivariant zero-DC representation, and full-solution finite-radius causal traces are reviewed below. This does not certify the publication/checkpoint gates, a complete nonlinear Einstein existence theorem, or practical numerical stability. The earlier pending observations are retained as review history and are superseded where the final addendum says so.

## Independent executions

All executions use `PYTHONPATH=/tmp/bhti-v9-python:src` from the repository root, Python 3.13.5, python-flint 0.9.0 / FLINT 3.6.0. Outputs of independent proof replays are directed to `/tmp`, preserving author artifacts.

- `python3 src/p3_v9_jost_certificate.py --center data/raw/p3/v9/jost_certificate_final.json --out /tmp/independent_v9_jost.json`: PASS at 512 bits, exact binary center. Rouché left bound 1.36116988768735e-34 is strictly below right bound 1.18578090330488e-24. This proves one zero counted with multiplicity and therefore simplicity. It does not establish global QNM ordering.
- `python3 tests/test_p3_v9_source.py`: 6 tests PASS, including independent Julia Float64 fixture, source bilinearity, complex-ball denominator behavior, and precision-overlap checks. These are implementation checks; exact source identities and interval bounds carry the proof.
- `python3 tests/test_p3_v9_parent.py`: 3 tests PASS. The distinct T=80 and T=100 residual initializations produce overlapping nonzero actual l=2 determinant enclosures. This replay is an additional check, rather than a substitute for the published parameter-box exclusion certificates.
- `certified_horizon_tail(out="/tmp/independent_v9_horizon.json")`: PASS. The actual full-source horizon tail is enclosed near -0.00184968085-0.00484973302i, with its analytic Cauchy remainder below 2.108e-60.
- `certify_nonzero_overlap(out="/tmp/independent_v9_nonzero.json")`: PASS using the published finite and infinity certificates. The recomputed lower bound is 0.55481928239917579. This execution independently repeats the combination arithmetic, not the underlying full finite quadrature or all rational-jet preparation.
- Full finite-contour replay with the published T=80, epsilon=.001, 384-bit, order-60, Gauss-32 settings was also launched, with output `/tmp/independent_v9_finite.json`; its final result is recorded in the addendum below when completed.

The first two shell attempts were run with a login shell that changed the intended working directory; both exited before running any proof code. They were rerun with `login=false`. Those attempts are not evidence of a failed certificate.

## Mathematical and code checks

### Common-sheet Jost pairing

The positive-real-frequency outgoing branch is fixed by deformation of the upper-half-plane real-ray Volterra solution. The paired incoming branch is obtained from F(-z) on its corresponding physical germ, not by complex-frequency conjugation. Horizon Volterra/Frobenius solutions coexist in the strip |Im z|<1/4. The continued Wronskian identity therefore legitimately gives

`Ain(z) Ain(-z) - Aout(z) Aout(-z) = 1`.

At an Ain(z) zero it forces both outgoing coefficients to be nonzero. The energy identity excludes the upper-half-plane paired denominator, but does not by itself prove a reflection numerator nonzero; the text uses the Wronskian identity for that separate step. This repairs an actual historical logical risk.

The shifted vertical Volterra construction in `SOURCE_INFINITY_PROOF.md` controls the algebraic factors of both Jost signs at the same right-half-plane radial points. Their defining vertical directions may differ. Thus it does not impose mutually incompatible exponential decay requirements on one contour. Each total source phase then receives a damping ray after the factors have been fixed on the common sheet. Persistent zero total phase receives an algebraic, rather than exponential, estimate.

### Validated arithmetic and quadrature

I inspected weighted-l1 error propagation, charging of midpoint resets, Frobenius recurrence majorants, finite asymptotic residual forcing, the Cauchy disk norm estimate, and the Gauss remainder. For an analytic integrand bounded by M on radius R, exactness through degree 2n-1 and positive weights give `4 h M (h/R)^(2n)/(1-h/R)`, as used. Node and coefficient balls are retained separately in the node evaluation. The Cauchy formula does not rely on an unvalidated asymptotic series.

The infinity-tail change of variables `e=p-k n` is an exact rational change of variables. It need not approximate the true incoming field with a small relative error. Its error bounds come from the actual damped first-order equation. The raw bilinear O(r^-2) statement follows from the four exact sign identities and invertibility of the constant Jost matrices; it is not inferred from balls containing zero. Those observations remove two plausible but inapplicable objections.

### Actual source, endpoints and extraction

The complete generated source is bilinear in parent master values and ordinary radial derivatives. Its explicit nonsoft frequency denominators have been audited. The infinity certificates cover all four parent sign combinations for 224, 242, and 422. They give O(r^-2), including zero-phase sectors. That is enough to match the rotated exact-sector integrals to ordinary physical real-axis integrals. No finite asymptotic subtraction is used to bound an exponentially growing real-ray remainder.

At the horizon, the bare EF matrix is analytic and its constant term vanishes after the first exact Frobenius constraint. The actual polynomial/log-commutator regulator contributes an additional explicit factor f by the displayed product rule. Thus the full source is `f exp(-iwx) A`, and the overlap is directly integrable for Im w>-1/4, with a strict margin on all three cyclic outputs. No unproved Mellin finite-part prescription is needed near q.

Admissible regulator independence is proved for the actual six free constants and the explicitly decaying class. For those changes, the horizon Wronskian is O(y^(1-4iw)) and the infinity boundary term vanishes on the chosen sectors. Their master radiation is subleading, so there is no unaccounted leading-news extraction shift. This does not prove invariance under arbitrary nondecaying metric redefinitions or arbitrary finite parts; the theorem must retain the stated admissible-regulator definition and fixed Bondi frame.

The source projection, distinct-parent symmetry factor, master-to-strain conversion and news factors are explicitly tracked in `NONZERO_OVERLAP.md`. At the exact enclosed pole only, F=C h is a valid consequence of the zero Wronskian. Evaluating C over a containing frequency box is a valid enclosure method; it is not an assertion that F=C h away from the pole. Nonzero overlap therefore implies a nonzero normalized response residue, subject to the physical source/extraction identification inherited from the approved Phase 2 setup.

### Physical inputs and measurements

The compact-time, zero-DC real input space is appropriate for smooth past-horizon experiments. General Schwartz data need not be Kruskal smooth. The cutoff plus fixed compact DC-correction bump is a valid density argument in the exterior Schwartz extension. It does not assert simultaneous compact time and frequency support. Continuous extension is needed before ideal frequency packets can be reconstructed from physical compact-time experiments.

The cubic polarization coefficient 1/48 is correct. Real signed-frequency phase rotations provide the two quadratures of a complex selected-triad contraction. What is measured is the complete cyclic kernel, not each term. Kernel recovery is restricted away from soft hyperplanes; distributions annihilated by zero-DC input tests are not recovered.

The identity theorem applies to a connected domain containing an actual real-frequency interval as an interior germ. The source contour proof supplies this sort of germ for the selected nonsoft channels. It would be invalid merely to invoke uniqueness from arbitrary boundary values of a function asserted only in a half-plane. The current argument does not require that invalid step.

The harmonic-measure two-constants estimate is a correct conditional stability result under a common domain and uniform analytic bound M. Neither the source samples nor exact uniqueness supplies a numerical M. The reflection lower bound gives an inverse amplification below 10^19; it is a conservative proof bound, not practical conditioning. An actual finite-packet experiment additionally needs the stated bandwidth error and physical cutoff/DC-bump error.

## Initial class objection and its exact scope (resolved by the later graph proof)

The original approved Phase 1 hypotheses of perturbative existence, H1/L3 output regularity and fixed boundary/charge interpretation are legitimate inputs. A full nonlinear Einstein scattering theorem or full nonlinear higher-derivative well-posedness is not an additional gate imposed by this reviewer. The covariant chi(Q)T^3 construction is a genuine quadratic perturbative source family; its action starts at cubic order, preserves the background and linear R, and gives a conserved compact radial increment. It is not an arbitrary numerator model.

At the first reviewed snapshot, the following identification was explicitly left open in `PHYSICAL_CLASS_NOTE.md` Sections 9.3 and 12:

> The physical complete GR retarded response/extraction is the distributional limit of a declared sequence of continuous finite constructions, with the correct constraint-compatible boundary terms, and that limit is the Phase 1 physical Bondi-news response.

Once established, this supplies weak measurability. The stated Baire/Pettis bilinear lemma then legitimately gives joint continuity and a finite Schwartz-seminorm bound. Without it, pointwise membership in H1 alone does not prove continuity, and the density/measurement-extension step remains conditional.

A separate but related representation obligation is to state how the finite-boundary causal Volterra/Fourier-Laplace maps correspond to the same real physical null response. Cutting off the nonconserved source without its compatible boundary terms is insufficient. Real temperedness does not establish causal support. A local q-sheet radial proof does not establish a global Bondi upper tube.

No uniform finite advance in the advanced/retarded Bondi labels should be required or asserted for the entire noncompact GR source: an event at arbitrarily large x has u-v=-2x. This is a coordinate/representation issue, not a failure of spacetime causality. Compatible finite-boundary causal representations plus the actual real null limit are the correct scope. A new ordinary Bondi upper-tube assumption would conceal, rather than repair, this issue.

For high frequency, finite-order tempered bounds are distinct from an exact fixed numerical mixed-limit coefficient. The problem does not explicitly fix every nonlinear GR mixed coefficient. The compact increment cannot be rejected merely because such a coefficient changes. Conversely, a claimed sharp global GR hard-frequency order needs its actual noncompact-source proof. Measurable continuity can establish some finite tempered order; it cannot prove a sharper order or a uniform analytic sup bound by itself. The final class should say exactly which of these is fixed.

These are precise mathematical obligations. They are not a request to relax causality, the horizon condition, source realization, or physical extraction. If a subsequent explicit construction closes them under the original Phase 1 assumptions, this particular class objection is resolved and should not be perpetuated by reference to historical conditional paragraphs.

## Narrowest legal Route R statement

On the physical sheet fixed by the above real-frequency germ, fix M=1, a=1/4, the selected 224/242/422 EEE triad, and q equal to the unique simple l=4 zero in the exact certified radius-10^-25 disk. There is a smaller common neighborhood on which the audited parent and paired output denominators are nonzero, the two full feedback terms are holomorphic, and the target has at most that simple pole. The actual GR target residue is nonzero because the complete-source overlap has modulus above 0.54. The reflection factor R4(-q) is finite and nonzero. Therefore

`Res_q K = Res_q C3`,

`Res_q B3 = -Res_q K / R4(-q)`.

For the explicitly source-realized nonsingleton covariant family, the compact increment has the same local sheet and denominator structure. Its residue can vary. Complete physical cubic absorption data identify the selected residue whenever the physical-continuity/measurement identification above holds. Analytic-prior stability is conditional as stated in `DATA_TO_RESIDUE.md`. This identifies one QNM residue; it does not identify the regular background or the entire nonlinear operator. No global l=4 ordering, all-angular spectral exclusion, or unconditional stable algorithm follows.

## Final mathematical gate disposition

- Local linear selected-QNM/reflection lemmas: ACCEPT.
- Actual selected EEE endpoint continuation and nonzero-overlap mechanism: ACCEPT within the explicitly pinned source/normalization/regulator convention, with independent executions and audit scope disclosed above.
- Generic mathematical inverse implication and conditional stability: ACCEPT with their stated analytic priors and physical input-continuity prerequisite.
- P3.1: PASS within the original perturbative existence/physical-boundary hypotheses, after the actual solution-graph proof and compact covariant-family construction. P3.2: PASS for the selected EEE single-residue Route R theorem, with physical data continuity and conditional analytic-prior stability. No new cutoff-convergence assumption is required. These are mathematical review dispositions within the stated authorized hypothesis scope, not independent certification of every final Phase 3 administrative deliverable.
- P3.3: do not redesign or relabel the accepted response-level theorem. The covariant family here is not claimed to be a blindness deformation.
- P3.5/GitHub checkpoint and synchronization: outside this mathematical subreview's certification. No Phase 4 authorization follows from this report.

## Replay addendum

Full finite-contour replay completion and any subsequently supplied class-identification lemma are recorded here before final delivery.

The complete finite-contour replay finished successfully in 168.65 seconds. It reproduced the published enclosure

`[-0.7788298639 +/- 6.85e-11] + [-0.9135152541 +/- 7.56e-11]j`,

with 639 horizon and 566 vertical panels; the independent finite lower modulus is 1.20045244645370855. Both recorded Cauchy quadrature remainders reproduce exactly at the displayed precision. This closes the pending finite-replay item above. The command was

```
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p3_v9_overlap.py \
  --certified-finite --T 80 --eps .001 --bits 384 --order 60 --gauss 32 \
  --out /tmp/independent_v9_finite.json
```

## Exact sufficient cutoff-connection lemma

This is a minimal *weak representation* criterion; it is not a request for a new nonlinear Einstein existence theorem. Work at quadratic perturbative order in the fixed physical gauge/frame, after the actual master-to-news contact corrections have been included. The Phase 1 physical solution k is assumed to exist as already authorized. For every fixed smooth compact output test f, let Psi_f be the advanced homogeneous adjoint test obtained from the physical linear outgoing-radiation pairing. Choose a countable exhaustion Omega_n whose artificial faces and corners are specified.

Suppose finite-domain Green's identity, including the actual reconstruction/contact terms, gives

`<N_n(k),f> = <S[J1,J2], chi_n Psi_f> + C_n(J1,J2;f) + P_n(k,Psi_f)`.

Here N_n is finite-boundary physical extraction, C_n contains the declared local/contact/constraint-compatible boundary corrections, and P_n is the remaining past and artificial-boundary symplectic pairing. The following conditions suffice:

1. For every n and f, the source-plus-contact scalar on the right is a continuous bilinear function of the incoming histories in the exterior Schwartz topology. This is a finite-domain statement about linear first-order propagation, finite derivatives, and finite integrations. It requires no infinite-domain source estimate.
2. N_n(k) tends to the already declared physical Bondi news in distributions in the output variable, in the fixed frame.
3. P_n tends to zero. Equivalently, after all physical contact terms are retained, the past radiation/charge and artificial-corner pairings vanish for Psi_f.

Then the scalar pairings of B are pointwise limits of continuous bilinear functions. They are Borel. The automatic-continuity lemma in Section 9.3 applies and gives a finite Schwartz-seminorm estimate. The density argument for physical compact-time inputs is consequently legitimate. No separate absolute convergence of the spacetime source integral is needed: finite-domain Green's identity and conditions 2–3 prove convergence of its *corrected weak pairing*.

The exact scope of the original protocol matters. Retarded selection/no independent quadratic incoming news and fixed past charges eliminate the corresponding physical incoming radiative/charge terms *once the boundary symplectic pairing has been expressed in those variables*. Smoothness across the past horizon eliminates a singular homogeneous horizon contribution, and no emerging horizon radiation eliminates its free incoming term. The original output regularity and remnant interpretation may be used in identifying the actual future radiation limit. These conditions do not justify dropping the uncorrected master boundary term or arbitrary source-cutoff corner terms. A noncompact quadratic source can produce constrained/contact pieces even when there is no independent quadratic incoming news.

In particular C_c advanced-time input is not spacetime-past-compact: the incoming packet remains near x=-t as t tends to minus infinity. Therefore one cannot invoke a zero field on every sufficiently early spacelike slice. A proof must either derive the corrected past-boundary formula and show its corner remainder vanishes, or provide a sufficient actual source/linear-field estimate that implies it. A useful stronger sufficient estimate is continuous bilinearity of the regularized source into L1_t L2_x, together with the ordinary linear energy radiation theorem; then the early Duhamel tail vanishes in energy. The weaker testwise tail criterion in condition 3 is enough and should be preferred when it is what the available asymptotics prove.

This formulation separates a standard finite-domain Duhamel/Green identity from the genuinely needed endpoint assertion. It neither assumes the desired complex-frequency continuation nor strengthens the task into full nonlinear stability. Local q-sheet source holomorphy is already addressed independently by the v9 source certificates.

The independent JSONs and captured replays are archived under `data/raw/p3/v9/independent_review/`, with commands, software versions, input hashes and an executable reproduction harness. No `/tmp` JSON is needed to rerun that harness.

The persistent reproduction harness has now completed successfully. Its fresh finite/horizon/infinity-certificate arithmetic gives the same lower bound 0.554819282399175794. Actual stdout/stderr logs, exact commands, software versions, input hashes and all output balls are in `data/raw/p3/v9/independent_review/`. The infinity rational jets and exact symbolic identities remain explicitly disclosed published proof inputs. The harness does not modify any author certificate.

### Alternative sufficient measurability argument: solution graph

The weak Green cutoff lemma above is sufficient, not necessary. A second mathematically valid route avoids assuming or proving cutoff convergence. Let E be the Polish finite-angular exterior zero-DC Schwartz input space, F the separable H1 output space, and Z a countable product of C-infinity-local Frechet spaces for actual gauge-fixed first- and second-order perturbative fields and any required boundary/gauge variables. If the relation

`R subset E x Z x F`

is Borel and expresses the actual perturbative field equations, boundary/charge conditions and physical Bondi extraction, and its projection to E x F is total and single-valued by the approved physical existence/uniqueness, then the physical output map is Borel. Indeed, for every Borel A subset F, the sets of inputs admitting a witness with N in A and with N in its complement are analytic projections, disjoint and complementary. Souslin's theorem makes them Borel. Polarization and the bilinear automatic-continuity argument then supply the finite Schwartz-seminorm estimate. This proof does not assume the desired source continuation, stability bound, or source cutoff limit.

The main implementation obligations for this argument are explicit and checkable. Finite-jet PDE identities on compact charts are closed conditions. Boundary/extraction limits must be written as Borel predicates on countable compact exhaustions and tests. Dense-test convergence alone is insufficient for distributional convergence: on every output compact, impose a common finite distributional order and an equicontinuity bound for the extraction family; use countable tests dense for the required derivative norms. An example of the convergence quantifiers is `for every test j and accuracy k, there exists integer N, for every rational radius R>N, |<E_R-Nout,f_j>|<1/k`. Uniform rational-radius convergence extends to all real radii by smooth radius dependence. Similar countable predicates encode the fixed physical asymptotic and charge data. The graph must be defined by those actual equations and conditions, not by reference to an already postulated response operator.

Uniqueness concerns the physical output after the prescribed gauge/frame and homogeneous incoming/charge data are fixed. Bare H1 output existence by itself does not establish unique graph sections. Exterior Schwartz totality may use the approved Phase 1 exterior extension; it must not impose Kruskal smoothness on every Schwartz history. The strict compact-time physical subspace retains its smooth past-horizon condition separately. Finally, this argument proves measurability and continuity, not causal support. Finite-boundary causal Volterra structure must still follow from the actual conserved forcing and normally hyperbolic retarded construction.

Subject to those explicit predicates and the already fixed physical uniqueness, I accept the solution-graph argument as a valid replacement for a new source-cutoff convergence premise. The earlier pending measurable-cutoff objection must not persist merely because this different sufficient proof is used. The final author text must supply this argument before it is treated as part of the completed proof.

There is also a useful precise finite-boundary formulation that avoids an artificial source cutoff. Take the trace of the actual full exterior retarded solution at fixed tortoise radius x_R. Its dependence on incoming advanced-time data satisfies v_j <= t+x_R by domain of dependence; local quadratic forcing and retarded propagation preserve this condition in each input. The common clock tau=t+x_R therefore has nonnegative Volterra lags. In the outgoing label u_R=t-x_R this becomes v_j<=u_R+2x_R. No constant uniform in R is implied. This is the actual physical trace, including fields generated outside R; it is not a truncated-source boundary problem with arbitrarily zero quadratic incoming data on that worldtube. This formulation, combined with the actual solution graph/continuity and the physical null extraction limit, can meet the causal representation obligation without asserting an unjustified new boundary construction.


## Final review of the supplied membership and pole-clearing proofs

`GRAPH_MEMBERSHIP_PROOF.md` now supplies the actual countably Borel field/boundary/extraction relation, including the uniform distributional-order bound required for dense-test convergence. Its projection argument is mathematically valid: the total unique physical-output graph makes both an open inverse image and its complement analytic, hence Borel. Physical uniqueness is supported by the actual homogeneous positive Regge–Wheeler/Zerilli scattering problem and the already fixed nonradiative charges/frame; it is not inferred merely from H1 output existence. The approved exterior Schwartz perturbative existence is the baseline assumption. Kruskal smoothness remains imposed on physical compact-time histories. No new holomorphic-numerator or source-cutoff convergence hypothesis has been inserted.

The initial fixed-bump projection was correctly recognized as not translation equivariant. The final Section 6 uses the isomorphism derivative: Schwartz -> zero-DC Schwartz, its unique Schwartz primitive, and the stationary continuous map Btilde(F,G)=B(derivative F,derivative G). For finite-boundary causal kernels, retarded primitives in the two lag variables preserve the nonnegative support cone and tempered finite order. This repairs the possible ambient-extension stationarity error without changing the physical response. The actual full finite-radius trace in Section 7 has the correct domain-of-dependence support, retains exterior-source contributions, and uses a weighted Hilbert target allowing the stationary/finite-order secular charge-coordinate terms. The null trace remains the actual physical extraction from the same field; no uniform Bondi advance is claimed. I accept this as resolving the initial class issue.

The completed source-exchange note separately proves exact bare bilinear symmetry and that the full swapped regulator differs by L_w(delta Q), with every nonnegative radial coefficient and effective log difference identically zero. This is stronger than pointwise source symmetry, which is false for the chosen regularized representative. Its incoming and outgoing leading counterterm amplitudes both vanish, so no hidden reflected-output pole is introduced. All four sign sectors are recorded for both angular comparisons.

The expanded local pole disk is also legitimate. `local_pole_domain.json` verifies the Rouché comparison on |s-zc|<8e-25 using the already certified derivative and second-derivative bound. The selected q is within 1e-25 of zc, so that disk lies inside |s-q|<1e-24 for the reflection-factor bound. The 5e-25 extraction contour encloses q and is inside the certified disk.

For the larger real-to-complex continuation, the exact denominator product P_a in `DATA_TO_RESIDUE.md` Section 6 contains each denominator in every cyclic term. Thus H_a=P_a K is holomorphic on the specified rectangle G even if other resonances occur inside it. This avoids an unproved spectral exclusion along a corridor. At q the divisor has a simple zero; the residue formula H_a(q)/P_a'(q) is correct. The proposed lower bound |P_a'(q)|>3 follows arithmetically from the published derivative/parent bounds once the upper-half-plane transmission contractivity |1/Ain|<=1 is established.

The additional linear contractivity lemma was revised during review to avoid making an unexpanded complex-threshold assertion a proof dependency. In the final `JOST_NOTE.md` Section 8, physical I-minus to H-plus transmission uses the same advanced-time clock, is stationary and causal by domain of dependence, and is an L2 contraction by positive-energy flux. Its Hardy H2 multiplier has norm at most one; the reproducing-kernel identity for its adjoint gives the pointwise upper-half-plane Schur bound. Laplace ODE uniqueness identifies this transfer with 1/Ain. I accept this proof and hence the explicit divisor bound |P_a prime(q)|>3. The earlier concern that real [Donninger–Schlag–Soffer estimates](https://arxiv.org/html/0908.4292) alone do not establish uniform complex small-semicircle behavior is resolved by this independent transmission proof; no such complex-threshold claim remains necessary.

The final legal interpretation is one selected QNM residue in a genuinely nonsingleton covariant quadratic response family, recoverable from complete ideal physical cubic data. The conditional stability prior and finite-packet/cutoff errors remain necessary. No reconstruction of the full nonlinear response or its regular background is claimed, and no Phase 4 authorization follows.

The final physical prior also permits an arbitrary real smooth compact annular profile chi on the fixed interval 3<=r/M<=6. The compact-source estimates apply profile by profile, with uniformity under explicit finite seminorm bounds. This is an infinite-dimensional admissible unknown, rather than merely calibration of one scalar coupling. The one-bump scalar subfamily is a constructive nonzero/resonant-variation witness. The residue theorem identifies a resonant functional of this profile and the GR base, not the entire profile. This strengthens nonvacuity without changing the physical constraints or claiming full operator identifiability.

## Final integration, scope and frozen-prediction audit

I read the updated main `IDENTIFIABILITY.tex`, `ANALYTIC_STRUCTURE.md`, `PROOF_DEPENDENCIES.md`, `COUNTEREXAMPLES.md`, current Phase 3 report/Chinese summary/referee documents/artifact index/revision ledger, `STATUS.md`, and `configs/frozen_predictions.yaml`. Their scientific scope agrees: selected EEE residue identification under the original Phase 1 assumptions; an infinite-dimensional source-realized covariant class; exact physical continuum uniqueness and analytic-prior conditional stability. None of the inspected current claims promotes Route O, response-level blindness, full-response reconstruction, global QNM ordering, practical prior-free continuation, or T1 cancellation to a physical theorem.

The frozen formula has the correct sign and uses the complete cyclic kernel including both feedbacks. Its five parameters are .21,.23,.25,.27,.29; .23,.27,.29 are held out. Only .25 is asserted to have a proved nonzero actual-GR residue. The common disk radius 8e-25, extraction contour radius 5e-25, source sheet and pole certificate, parent exclusions, reflection bound, divisor and derivative bound, rectangle G and interval I all agree with the proved theorem. Bandwidth and physical time-cutoff/DC leakage enter the error budget; analytic norm M is an independent prior. The independent comparison path requires actual absorption/polarization and direct physical source-residue calculations, and does not treat two copies of the cyclic identity as independent validation. Numerical nonresolution is explicitly inconclusive. No subsequent nonlinear held-out production is claimed.

The frozen prediction file hashes to

`8b251f80fbed3b96c0e5f114f2522009974b57de60fb9cc2f94420e0281292c5`,

exactly matching `reports/phase_03/frozen_prediction_v9.sha256`. I did not edit the frozen file. The archived independent input hashes also match their current source/proof-input files. No repeated expensive finite integration was needed for this integration audit.

The only concrete angular-label inconsistency found was a prose shorthand 424 for the reversed feedback tuple. The author corrected the prose to 422. The historical CLI selector `--angles=424` and compatible filenames intentionally remain; the authoritative JSON tuple is (4,2,2), and the source reproduction index explains that distinction. No mathematical channel was changed.

At this integration snapshot `gates.json` correctly separates P3.1–P3.5 scientific PASS from P3.GH PENDING, and explicitly withholds production authorization. Wording about separately verified immutable publication should be read according to that current ledger and changed to completed only after the actual remote branch/tag and clean replay checks. This audit does not award P3.GH, does not certify an unpublished final SHA, and does not authorize Phase 4. No further substantive scientific or frozen-prediction inconsistency was found.
