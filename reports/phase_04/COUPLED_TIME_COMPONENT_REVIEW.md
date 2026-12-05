# Independent review: complete-source coupled time-domain component

Date: 2026-12-05. Reviewed untracked implementation snapshot at HEAD `5461d8d7af89e2574d926060d83e8a18bc9e0a0c`, with base `dead501429b3fc6ae5a179b63d96dfc4678af83e`. The PI authorization, original PROJECT.md Phase 4 requirements, current progress ledger, coupled preregistration and contraction normalization were read. This is one scoped independent review, including the added candidate analysis module. No author code, proof, original output or live job was changed or restarted. No agent was spawned. Earlier incoming-memory minor findings are outside this review.

## Prioritized findings

**Important code/admission defect — a completed contraction does not authenticate its full registered clock/window.** `src/p4_coupled_packet_analysis.py:analyze` checks only final u_stop plus generic spacing in `summarize`. It does not require the registered start, dt/row count, or T-to-u coordinate relation. With the naturally terminal T2 coarse claim/resources/metadata and archives unchanged, a review-owned waveform copy dropping all u<0 is admitted: Gamma3 changes from 8.3725943383e-5 to 4.3056540784e-6, a 94.86% reduction. A uniformly decimated waveform and a waveform with T increased by123 everywhere are also admitted. The actual original coarse file has all12225 rows and the expected start/stop; this is an admission defect, not evidence that its history is missing.

Require the expected initial T/u, registered interior cadence, possible shortened final step, complete row count and T/u relation before admitting a registered complete contraction. Preserve these pre-fix fixtures and reviewed analyzer hash. Reproduction: `data/raw/p4/coupled_time_component_review/admission_checks.py`, JSON/log and clearly labeled `admission_fixture/` copies. No malformed fixture is physical evidence.

**Important physical-readiness limitation — feedback-source matching is not yet accurately qualified on coarse.** The actual terminal coarse maxima give `max|SK-qR² SE| / max(source scale)` of approximately .08443, .08598 and .0001431. These are ratios of separately maximized quantities, not pointwise relative bounds, but the roughly8.6% discrepancies in the two feedback channels are material. Reporting only the small absolute1.9e-9 would hide their scale. The present `CANDIDATE_NOT_VALIDATED` designation is appropriate. Determine how these discrepancies converge and propagate into the three child amplitudes and cancellation-sensitive contraction before treating the run as physical validation. No fixed formula error is inferred from this one coarse run.

**Scientific validation boundary — the nonlinear coupling itself lacks a manufactured end-to-end nonzero-source test.** The 24-field manufacture explicitly uses `physical_sources=false`; it validates transport, matching, forcing, counters and extraction geometry. The complete-source fixture validates its separate runtime kernel. Their conjunction does not independently validate nonzero full-source/filter/primitive coupling over time. The actual coarse run exercises that branch, but it remains the candidate under examination. Physical child-waveform/finite-packet comparisons, source/constraint refinement and the original error ledger are still required. This is a gap in the available scientific validation, not a finding that bulk source terms were omitted.

**Critical:** no definite critical source/sign/channel/matching defect was identified in the reviewed implementation. No additional minor repair is requested from earlier incoming-memory reviews.

## Complete source and field mapping

The runtime uses the full rational KS115 operators per channel and exterior49/54/54 operators. It does not substitute an incoming Taylor series for a bulk source. Fresh independent checks reconstruct every exported rational coefficient and operator label against the authenticated exact inventories. All six CSV hashes and every transitive Julia include are checked against the scientific dependency archive.

The physical parent master is chi_t, so a source derivative order p acts on chi_(p+1). The runtime uses this shift, including p=-1 becoming chi0. For the exterior radial basis,

`psi[chi_k] = -q² W[chi_k] - Phi[chi_(k+1)]/f`.

The loader rejects exterior radial slots requiring an unavailable seventh jet instead of silently dropping them. Parent basis0 values, causal filtered slots and zeta slots are filled consistently; unsupported filtered zeta is rejected. The physical angular factor multiplies each complete local/primitive coefficient once. Initialized source memory already carries its factor and is not multiplied again.

The channel pairing `(2,3),(1,3),(1,2)` produces all three mixed children with outputs l2,l2,l4 and includes both signed difference feedbacks. The distinct histories sharing the l2,m2 harmonic remain independently labeled; no identical-parent half factor is applied to their mixed coefficient.

The code forms totals `SK=C0K+IK` and `SE=C0E+IE`, evolves `IK_t=C1K`, `IE_u=C1E`, and supplies SK=S/f and SE=S/(f q²) to the corresponding differential equations. Comparing the total sources at the worldtube is correct; separate local/primitive pieces depend on the algebraic realization and must not be independently equated.

An independent review check uses the same arbitrary on-shell parent jets in both charts at R=200, shifts them from chi to physical master, evaluates all rational operators, and compares both totals with the entire pinned generated SourceEEE. All three orderings and three signed/complex frequency pairs pass below1e-65 times max(1,source). This is a same-point source/mapping consistency test, not a PDE waveform benchmark. The fresh248 runtime tests also cover linear scaling, finite radii, signs, regular endpoint values and authentication failures. Endpoint references are correctly labeled as the proved regular inventories rather than independent original-source evaluations at singular coordinates.

## Causal filters and meaningful constraints

For J=(1+4dT)^-1, the implemented filter satisfies `F_t=(Phi-F)/4`. For zeta=2JG, it satisfies `zeta_t=G/2-zeta/4`. These factors and signs are correct, and time differentiation commutes with them given the same true-past constants. All21 parent jet fields have their own constrained realizations rather than free physical auxiliary data.

Independent algebra gives the auxiliary combination

`C=f zeta+Y+2 UH F`, with `C_t=-C/4`

for the source-free parent equations. The same derivative Yr appears in both formulas, so its cancellation also explains why this diagnostic is roundoff-small with a common stencil. This is useful implementation evidence, but cannot independently establish that numerical jets solve the correct physical wave equation.

The distinct first-order reduction condition is `Phi_r=(X-Y)/(1+c)`. In the continuum its defect has zero time derivative. Discrete derivatives, nonconstant coefficients and matching closures can create numerical reduction errors; those must be controlled separately from C. A review-owned sixth-order centered derivative check on the terminal coarse interior gives small absolute late-time defects, with field-dependent relative values saved in `final_reduction_check.csv`. That final-slice check is not a bound over the full interaction interval, where the source is generated.

Actual coarse global time-jet ratios reach about .00165 in KS and .00174 in the exterior. Independent differentiation of the evolved parent PiChi0 output gives parent-news relative L2 differences `[4.83e-5,2.41e-4,3.21e-3]`; child-news differentiation differences are `[6.66e-8,1.57e-7,8.02e-7]`. These are numerical consistency diagnostics, not independent Einstein/source/news benchmarks. They must converge with the actual fields and source-conditioned error budget.

## Initial data, soft memory and corner scope

The registered physical worker starts the KS interior and all its causal filters/source memories at zero only after checking compact support at the largest ghost radius. With T0=-R-6width-margin, the incoming advanced time is before support throughout the interior and seeded ghost history. Earlier ring entries are therefore known past data, not arbitrary zero boundary radiation.

The initial outgoing-null exterior is nonzero: it contains the entire prescribed incoming pulse and its finite asymptotic tails. Parent order5 data initialize chi0..chi6 from the same prescribed input and differentiated recurrence. Children use the source-derived high-precision finite order6 initializer and retain the static log coefficient. They do not replace it by an independently chosen incoming second-order wave.

At fixed r, dT=du=dt, and stationary radial source coefficients commute with the causal output primitive. Therefore the exterior initial primitive must include the actual finite incoming past at each v(u0,q), whereas the true-past interior primitive can start at zero. The code makes this split. At q=0 the initialized IE equals M and A=-2M is explicitly checked. It does not reset output memory at the initial null slice.

The parent time-jet initializer is analytically differentiated within the retained incoming hierarchy, not an exact solution of the untruncated parent PDE. Consequently PDE jet commutation and initial radial reconstruction still carry finite-series error. The actual coarse maximum parent initial reconstruction defect is about3.10e-6, and the child maximum is about1.61e-9. Neither is an exact corner certificate. Uniform corner remainders, initial outgoing precursor, high-order parent/child residuals and their evolution remain physical error obligations, with the registered order/slice controls required. A well-resolved terminal M alone cannot establish those properties.

## Matching, source joining and physical extraction

The worldtube projection `X=-c qR² Z_R` is valid because the static logarithm vanishes at qR. The ghost physical derivative reconstructs `q²W=q²[Z+A log(q/qR)]`; the counter is retained. Ghosts use the earlier exterior u at the same KS T, with an explicit delay>3dt and an accepted-history ring that rejects unavailable/evicted data. No current-step field is sampled at the wrong null clock, and neither child X nor Y is arbitrarily set to zero.

The exterior is sourced directly throughout q∈[0,qR], including all incoming/outgoing products. Its source coefficients remain complete finite-q rational functions. At q=0, source primitives and the known counter retain the finite limits of this represented system; that fact does not prove full retarded corner regularity.

Recovering exterior Pi from Z_u with the actual interior pi_R trace is correct for a static A: the analytic counter has zero time derivative. The parent news uses g_l Phi_chi2 and the child news uses g_L Pi_child at scri, consistently with the approved regulated-master TT prescription. Code does not introduce another unreviewed quadratic news fit. This relies on the same published regularized master/source convention already documented in PHYSICAL_NORMALIZATION.md; independent physical waveform checks remain necessary.

The contraction normalization in the new note is internally consistent. The exchange-summed distinct-parent source gives mixed n2=2B. The two real harmonic partners give2Re(n1 n2), the quadratic energy cross term gives another2, and the physical energy pairing is1/(32pi). Thus the labeled cubic absorption is `Gamma3=-Re integral sum(n1_k n2_ij)/(8pi)`, and the corresponding K-based frequency expression has1/(4pi). No fitted amplitude/phase or extra angular factor is justified. This is a labeled mixed coefficient; it does not pretend the three selected children are the full unpolarized waveform including self couplings.

## Launcher and terminal coarse evidence

The launcher archives all42 scientific dependencies, including all transitive Julia modules, actual SourceEEE vendor bytes, runtime rational tables, initial-source inventories, physical inputs and profiles. Review checks authenticate the observed claim snapshots and archive bytes. Profile bytes are checked against the supplied ancestral preregistration commit. Both Python and native output guards preserve existing/partial attempts; claims/logs and outputs are exclusively created. Existing running jobs were not restarted or modified.

The T2 coarse attempt naturally reached terminal0 with12224 steps and12225 output rows. Read-only analysis of its complete original history gives Gamma3=8.3725943383e-5 and channel integrals

- `0.00641013-0.00538371i`;
- `0.00612362-0.00765593i`;
- `-0.01463801+0.01285094i`.

The cancellation ratio is about .0561. The last64 contribution to Gamma is about1.98e-18, explicitly a tail diagnostic rather than a late-time upper bound. No independent finite-packet frequency reference or physical gate conclusion follows from these candidate numbers. Other concurrently launched attempts were only observed through read-only claim/archive checks and are not represented here as completed validation.

## Fresh verification

Julia commands used `/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no`, OPENBLAS_NUM_THREADS=1 and the specified depot. Python used `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`.

| Test | Fresh result |
|---|---|
| `tests/p4_complete_time_source.jl` | 248/248 PASS,3.2s |
| `tests/p4_coupled_time_evolution.jl` | 12/12 PASS,9.8s; manufactured branch |
| `tests/p4_coupled_initial_data.jl` | 103/103 PASS,20.8s |
| `tests/test_p4_coupled_packet_jobs.py` | 3/3 PASS |
| `tests/test_p4_coupled_packet_analysis.py` | 4/4 PASS |

Total370 fresh assertions/tests pass. The independent `review_checks.py` verifies all rational exports, nine original-source/same-parent chart joins, exact constraint identities and archived dependency coverage. Additional review-owned checks demonstrate the admission defect, inspect the actual coarse diagnostic scales, and compare the saved terminal radial reduction. Logs, scripts, raw results and reviewed source hashes are under `data/raw/p4/coupled_time_component_review/`.

## Allowed conclusion

The reviewed code assembles a genuine independent coupled time-domain candidate using the complete pinned source, all three labeled children, causal memories/filters and matched scri extraction. No inverse transform of scattered frequency output supplies its PDE fields. The scoped algebra/source checks pass; the manufactured test validates the transport/extraction assembly only.

The complete-clock admission defect needs repair. The actual coarse source mismatch and jet/reconstruction errors need diagnosis, refinement and conservative propagation. Full physical two-packet waveform/cubic comparisons, normalization/soft/endpoint checks, the original benchmarks and production error ledger remain necessary. No held-out nonlinear residue or Phase5 work was executed in this review. P4.5 and the Phase4 production goal remain unachieved.
