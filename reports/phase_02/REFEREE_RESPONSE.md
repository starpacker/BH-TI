# Point-by-point response to mandatory Phase 2 revision

Authority: `phase2_revise.md`, reviewed v1 commit a54b86750c2a617dc5e8aaba1680a90870aae9b0. Scope is Phase 2 only; all earlier checkpoints are preserved.

## Task 1 — complete quadratic Einstein source

Replaced the unsupported Python interaction with the complete published Bucciotti et al. solver, immutable upstream 5831ae75e20b31489ef2034c8bbb13a53c5d4a3d. The entire source, Mathematica derivation, regulator, metric/gauge reconstruction and generated expressions are vendored under MIT. Source bytes are verified against immutable upstream. Physical crosswalk: `theory/P2_NORMALIZATION.md`; source provenance and hashes: `literature/solver_provenance.md`, `upstream_manifest.json`, `external_sha256.json`. The approximate probe and old results remain UNVALIDATED_APPROXIMATE_SOURCE_PROBE, with historical reports preserved. No physical source validity is deferred to Phase 4.

## Task 2 — Green-function normalization

The published horizon-normalized homogeneous h and unit outgoing eout give W=2iω ain and Aout=∫hSdr*/W. `p2v3_green_rescaling.jl` actually rescales both parents and h by arbitrary complex factors, finding a relative Q change 3.77e−11. `p2v3_matching.jl` independently integrates eout inward from infinity and evaluates W at r=10,20,50, finding defects ≈4.36e−11; tests scaling both homogeneous bases and the unit-incoming W=2iω. These 27 matching/W checks and the earlier 2 rescaling tests pass. The historical unit-incoming Python W fix is not substituted for this physical-source check.

## Task 3 — physical Bondi news

The corrected v2 gauge reconstruction and scattering regulator already make second-order strain follow the master amplitude map. The STF/spin contraction is 1/√2, not one; `p2v3_stf_spinweight.py` checks it and unit tensor norm including odd m. Physical news is n=−iω√2 A_strain, and B=i(ω1+ω2)Q/(2√2 ω1ω2). The 2 is exchange of distinct inputs in symmetric B(J,J). Signed derivatives, phases, angular factors, factorial conventions, both feedback labels and the prior master rescaling are documented explicitly. Actual all-signs-reversed and feedback reality tests, exchange and two-tone normalization tests pass. Axial physical extraction is not claimed.

## Task 4 — published complex benchmark

All four T1–T4 sum-channel complex values are compared to the stored published unequal-frequency table, retaining amplitude/phase error and the table's error envelope. An additional **independent upstream time-domain** reference at exact stored w=0.2997268776 agrees with the new FD execution at relative complex error 1.25135e−5 and phase error −7.43910e−6 rad. The time-domain table's documented sqrt(70)/6 angular conversion and single-mode 1/2 are retained. These are distinct from linear flux conservation and from newly executing a time-domain code ourselves. Evidence: `results/benchmarks/p2v3_complex.csv`, `data/raw/p2/v3/td_benchmark_exact.csv`, `checks_final.log`.

## Task 5 — all preregistered triads and forbidden control

All 12 cyclic coefficients from T1–T4 are saved with complex linear amplitudes, physical B, three C, full K, phase, cancellation and propagated uncertainty. T1 is not resolved at >10u under the conservative budget. T2–T4 are above threshold. No triad is removed. Independent finite-band corroboration uses separately assembled parent convolutions/output contractions, with quadrature and solver variations; final values are in `p2_packet_v3.json` and the report.

BBB is an analytical selection-rule zero. The initially attempted upstream OOO call at even angular sum returned nonzero **invalid-domain** values. Its derivation notebook had already imposed odd angular sum and the Julia API lacked a domain check. This failed attempt is retained in `bbb_control.csv`; the validated wrapper now rejects forbidden labels and red/green guard tests are retained. No printed zero is claimed as an executed numerical control, and the failed call is not interpreted as GR parity violation. This limitation is explicit rather than concealed.

## Task 6 — error budget

Boundary/source-tail R=1000,2000,4000,8000; adaptive ODE tolerances 1e−9/1e−10/1e−11; Tsit5/Vern9 comparison; quadrature orders 6/8/12; horizon/source cutoffs; asymptotic matching orders/radii and independent outgoing integration; free regularization; complex benchmark discrepancy; reality/exchange; Green scaling. Source-horizon instability at T3 is included fully. Every absolute cyclic difference is summed conservatively, with a common external-reference floor, and uK=sum uC. Packet sensitivities are measured on actual band nodes. `ERROR_BUDGET.md` states estimation limits; no statistical standard errors or rigorous error proof are invented.

## Task 7 — continuous-frequency feasibility

The prior naive QNM dominance argument is withdrawn. `theory/FEASIBILITY.md` identifies all shared Jost factors, especially A4(−s), and a specifically oriented A4(s) retarded-pole candidate. It defines a non-singleton constrained overlap/remainder class, known complex R, residue conversion/conditioning, analytic assumptions and an explicit shared-residue/zero-residue/branch-cut falsifier. The actual GR member still needs a continuation/boundedness proof. None of the tested real points gives 10% channel isolation. This is a Phase 2 candidate with a derivation route, not an executed or approved Phase 3 theorem.

## Task 8 — integrity, reports and checkpoint

All historical failures, approximate results, unsuccessful controls and new raw runs are retained. REPORT, STATUS, gates and ARTIFACTS are synchronized with the actual evidence. PROJECT.md remains byte-identical to the reviewed version. The new evidence is published on research/phase-02 at a fresh immutable review tag; exact full SHA and pinned evidence links are provided in the final handoff after remote verification. Earlier tags are neither moved nor deleted. Reproduction commands and a clean physical T2 replay are included. The independent whole-branch reviewer found two important gaps (packet independence and singleton inverse class), which were repaired and verified without a claim of PI approval.

**STOP AFTER PHASE 2 — awaiting PI re-review and explicit authorization for any Phase 3 work.**
