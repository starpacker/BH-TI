# Phase4 progress evidence manifest

Status: IN_PROGRESS, not final handoff. No final review tag or P4.GH PASS is claimed.

Current complete packet/control evidence supersedes older partial rows
below: COUPLED_PACKET_REFINEMENT_PROGRESS.md (22 admitted TD profiles and
all nine complex coefficients each), PACKET_ENDPOINT_VALIDATION.md
(12 actual separate endpoint controls), PACKET_DATA_REQUIREMENTS.md
(quantitative real-data/bandwidth limitations), BOUNDED_ENVELOPE and
INPUT_ENVELOPE independent reviews plus responses. Full current Python
131/131 and actual resources are in packet_endpoint_all_python_tests.log
and its resources.json. New native endpoint9 and independently instrumented
40 assertions are retained. Six bounded24/32/48 physical references and
the compact-input/full-source spectral certificates are included.
The global inventory pins their actual input/helper closure; standalone
certificate lineage limitations remain disclosed. Refined64 live prefixes
are excluded until terminal/admitted. No final gate is implied.

Supplemental actual child radius/tolerance comparisons are in
PACKET_CHILD_BOUNDARY_VALIDATION.md and packet_child_boundary_controls/.
The clean e46d970 component replay has committed logs/results under
data/raw/p4/endpoint_clean_replay/. The explicit conservative integration
protocol is theory/phase4/PACKET_ERROR_AGGREGATION_PROTOCOL.md, committed
before the live refined64 outcomes are admitted.

| Gate or PI task | Exact current evidence |
|---|---|
| PI approval, immutable baseline | PI_AUTHORIZATION.md; approved_baseline_sha256.json; data/raw/p4/preservation_audit.json; previous_remote_tags.txt |
| P4.1 partial: source and news map | theory/phase4/PHYSICAL_NORMALIZATION.md; src/p4_physical.py; src/jl/p4_production.jl; literature/solver_provenance.md; INITIAL_INDEPENDENT_REVIEW.md |
| P4.2 | configs/validation.yaml; configs/p4_linear_grid.csv; src/jl/p4_linear_validation.jl; src/p4_linear_analyze.py; data/raw/p4/linear_{coarse,medium,fine,boundary,horizon}.csv; results/benchmarks/linear_validation.json; linear_error_envelope.csv |
| P4.3 | src/jl/p4_benchmarks.jl; src/jl/p4_td_reference.jl; src/p4_benchmark_analyze.py; data/raw/p4/benchmarks_*.csv; td_reference.csv; results/benchmarks/nonlinear_validation.json; immutable upstream parity-plane and TD reference tables |
| P4.4 partial | All5 benchmark/linear variants, raw finite and corrected source integrals, per-complex-amplitude variation; ERROR_BUDGET.md; still missing complete residue/packet refinements |
| P4.5 outstanding | TIME_DOMAIN.md; upstream_root_audit.json; 61 independent LINEAR evolutions plus completed full-source coupled quadratic coarse/medium candidates for T2/T1; COUPLED_TIME_COMPONENT.md, scoped reviews/responses; fine/controls/full physical comparison incomplete |
| P4.6 partial | tests/p4_production_integration.jl; data/raw/p4/production_integration.csv/log; results/benchmarks/cyclic_regression.json; angular_stf_regression.log; tests/test_p4_physical.py |
| PI Task5 linear subset | data/raw/p4/jost_certificate_replay.json/log; actual_conditioning.json/log; src/p4_conditioning.py; theory/phase4/COMPLEX_LINEAR_EXTENSION.md; COMPLEX_CERTIFICATION.md |
| Independent scoped review | INITIAL_INDEPENDENT_REVIEW.md; REVIEW_RESPONSE.md; data/raw/p4/initial_independent_review/* |
| Conditioning, independent paths, readiness | CONDITIONING.md; INDEPENDENT_PATHS.md; PHASE5_READINESS.md; all explicit missing work retained |
| Tests/reproduction/resources | tests/test_p4*.py; data/raw/p4/*_red.log and *_green.log; unit_regression.log; *resources.json; software_versions.json; root REPRODUCE.md |
| Final P4.GH | Not yet executed; progress branch publication is not final tagged review checkpoint |

`evidence_sha256.json` inventories current Phase4 evidence with sizes and SHA256, excluding itself. Relative paths in that file are repository-relative. Current raw files are ordinary tracked text/JSON/CSV and need no external data store. Initial numerical jobs use the pinned immutable upstream MIT code and existing runtime/depot; all upstream source and reference bytes remain preserved.

Third-party dependencies/license: external/BlackHoleNonlinearities.jl/LICENSE (MIT), Project.toml and Manifest.toml; Julia1.12.4. Python versions in software_versions.json and approved requirements-phase3-v9.txt. Runtime/depot are installed outside Git; clean setup uses normal public Julia/Python package installation. No credentials, private data, licensed publisher full text or external messages are included.

Failed initial /usr/bin/time launch is retained in data/raw/p4/linear_resources.log. No numerical output was produced by that failed launch. Subsequent numerical logs distinguish actual execution and scope from literature inputs and software tests.

## Subsequent source/residue and real-data evidence

- Complete refined endpoint: src/p4_overlap_tail.py; theory/phase4/CONTROLLED_OVERLAP_TAIL.md; data/raw/p4/overlap_tail_refined.json/log; tail_independent_review/*; TAIL_INDEPENDENT_REVIEW.md.
- Direct physical interval: src/p4_direct_certificate.py; theory/phase4/DIRECT_RESIDUE_NORMALIZATION.md; data/raw/p4/direct_residue_certificate.json/log.
- Independently integrated gravitational reference: src/p4_direct_residue.py; direct_residue_{coarse,medium,fine,boundary,regulator,rescaling}.json/log; direct_source_versions/*; results/benchmarks/direct_residue_validation.json; direct_independent_review/*; DIRECT_RESIDUE_INDEPENDENT_REVIEW.md.
- Actual real kernels: src/jl/p4_real_kernel_data.jl; data/raw/p4/real_kernel_{R2000,R4000}*.csv/log and real_kernel_channels_*; data/processed/p4/real_kernel_*_canonical.csv. Original input-grid error retained; canonical endpoint lineage explicit.
- Conditional real continuation: src/p4_real_continuation.py; theory/phase4/REAL_DATA_CONTINUATION.md; real_continuation_assessment.json/log; historical pre-endpoint assessment retained under history/; real_continuation_independent_review/*; REAL_CONTINUATION_INDEPENDENT_REVIEW.md.
- All new tests and RED/GREEN error-reproduction logs are retained. Tests distinguish estimated direct numerical errors from interval reference, exact serialized-ball radii, data completeness, bounded interpolation and invalid error/prior inputs.
- Complete complex PathA: src/jl/p4_precision_source.jl, p4_complex_fields.jl, p4_laurent.jl, p4_complex_kernel.jl; src/p4_tail_moments.py and p4_complex_absorption.py. Source fixture, signed-zero regression, provenance/geometry/nonfinite RED/GREEN logs, actual real_T2/probe/coarse raw channels and all8 tails; complex_A_coarse_comparison.json; COMPLEX_PATH_INDEPENDENT_REVIEW.md and complex_path_independent_review_20261204/.The16/32/64-node hierarchy and separate64-node boundary study are complete; the original fine partial/resume lineage remains preserved. Comparison and control reports distinguish point estimates from interval enclosures.
- Exact local time-source compiler: src/p4_time_source.py; tests/test_p4_time_source.py; time_source_validation.json/log (27 comparisons, not PDE evidence); theory/phase4/TIME_SOURCE_COMPILER.md. Independent packet evolution remains NOT_RUN.
- NEXT_COMPLEX_PATH.md records the original method and remaining work; COMPLEX_CYCLIC_IMPLEMENTATION.md documents the executed coarse contour without a convergence/interval claim.

- Symbolic-radius full source: src/p4_time_radial_source.py; tests/test_p4_time_radial_source.py; time_radial_source_operators.json/log, exact49/54/54 time terms and all3-ordering specialization checks. Full Python regression now70/70, complex_progress_full_suite_with_radial.log. Still no PDE evolution claim.

## Completed64-node contour and packet scaffolding

- complex_A_fine_{channels,tails,evaluated,comparison}.csv/json and complex_A_fine_assembly.json; all64 actual nodes. Original interrupted40-node files/code and missing-accounting disclosure: history/interrupted_complex_fine_v1/. Completed remaining8-node chunk records and source versions: complex_A_fine_nodes* and complex_resume_source_v1/. src/p4_complex_assembly.py checks every node/sector/hash; no interpolation.
- tests/p4_contour_schedule.jl; contour_schedule_red/green.log; kernel integration body preserved across scheduling-only resumption.
- src/p4_packet_inputs.py; packet_input_validation.json/log and input RED/GREEN logs. Source definitions were preregistered at6f21e2e. Unit norm/DC/analytic derivatives do not count as GR outputs.
- src/jl/p4_wave_evolution.jl; tests/p4_wave_evolution.jl; wave_geometry_green.log (17 geometry/potential checks and13 manufactured transport checks). Initial unresolved-edge failures preserved. No P4.5 claim.
- packet_scaffold_full_suite.log:76/76 Python tests after restoring pinned temporary dependencies. Failed-environment log and dependency_restore.log retained; persistent runtime is outside Git.

## Completed boundary/controls and horizon-regular source

- Boundary64: complex_A_boundary_nodes{0_7,...,56_63}_channels/tails/metadata/resources/log; complete assembly/evaluated outputs and exact source snapshots in complex_controls_source_v1. All worker resources terminal0 and disjoint64-node inventory verified.
- Point controls: complex_A_{regulator,rescaling,exchange}_channels/tails/metadata/resources/evaluated/log; independently changed actual source/fields and all8 sectors. Numerical comparison: src/p4_complex_controls.py; complex_controls_comparison.json/log. These are single-node checks.
- KS source: src/p4_ks_source.py; tests/test_p4_ks_source.py; theory/phase4/KS_SOURCE_REGULARIZATION.md; ks_source_operators.json/log and RED/GREEN.345 exact full-source time operators, all horizon denominators cancelled on shell.
- KS local equations/method: src/jl/p4_ks_evolution.jl; tests/p4_ks_evolution.jl and p4_ks_manufactured.jl; ks_evolution_* and ks_manufactured_* logs.38 local checks and10 manufactured evolution checks; no physical GR packet claim.
- Independent scoped review: KS_AND_CONTROLS_INDEPENDENT_REVIEW.md; ks_controls_independent_review/* contains fresh exact algebra/source inventory, provenance, boundary and comparison replay. Review metadata-number minor repaired with complex_scale_metadata_RED/GREEN tests; author disposition below/ledger. No second review pass requested.
- Full current Python regression/resources: post_review_full_python_suite.log and corresponding resources JSON. This is software validation, not a physical Phase4 gate.

## Actual independent linear packets and complete exterior preparation

- Preregistration6ddd738: configs/validation.yaml ks_linear_packet_qualification_v2. Same physical inputs/thresholds; pure linear scope explicit.
- src/jl/p4_{time_boundary,linear_packet,linear_packet_run}.jl; src/p4_linear_packet_jobs.py.45 successful physical parent evolutions: linear_packet_{case}_slot{slot}_{profile}_{wave,final,metadata,resources}.csv/txt/json plus actual logs; exact seven input files archived in linear_packet_source_versions. Duplicate T1slot2/T2slot1 parent alias explicit.
- src/p4_linear_packet_analysis.py and p4_linear_packet_budget.py; linear_packet_qualification.json/log; results/benchmarks/linear_packet_carriers.json; LINEAR_PACKET_VALIDATION.md. Actual output differentiated to physical leading news; signed complex carrier and independent-control errors, not whole-band/second-order acceptance.
- Independent LINEAR_PACKET_INDEPENDENT_REVIEW.md and linear_packet_independent_review/*; important provenance admission gap repaired with four adversarial RED/GREEN subcases and current45-record reanalysis. Exact old analyzer preserved at the recorded hash, fixture links portable. Author disposition: LINEAR_PACKET_REVIEW_RESPONSE.md.
- Python85/85: linear_packet_full_python_suite.log/resources.json. New Julia37/12 boundary/history checks and actual logs. Initial worker docstring failure preserved in linear_packet_history/launcher_docstring_failure.
- Candidate full exterior: CHARACTERISTIC_EXTERIOR_PLAN.md, src/p4_characteristic_identity.py and p4_characteristic_source.py; exact full49/54/54 finite-q operator conversion and coordinate identity results/logs. No exterior/nonlinear PDE orP4.5 PASS claim.

The worker input CSV archive preserves its original CRLF bytes and SHA256.
.gitattributes disables text normalization for hashed worker-input archives;
CR-at-EOL is accepted as the source format, not rewritten to change evidence.

Matched-component artifacts: MATCHED_EXTERIOR_INDEPENDENT_REVIEW.md, MATCHED_EXTERIOR_REVIEW_RESPONSE.md, MATCHED_LINEAR_PACKET_VALIDATION.md; incoming-particular artifacts: INCOMING_PARTICULAR_INITIAL_DATA.md, incoming_particular_probe.csv/log/summary.json, incoming_initial_source_terms_manifest_order4.json and exact rational CSVs. Full incoming-memory/corner qualification and physical quadratic evolution are incomplete.

Current progress inventory: **1045 exact SHA256/byte entries** in evidence_sha256.json; all508 approved Phase2/3 baseline files independently verified unchanged. Full Python92 tests and865 Julia component assertions passed. This count is an evidence inventory, not a gate-completion argument.

High-precision finite INITIAL progress: HIGH_PRECISION_INCOMING_MEMORY.md, independent review/response; exact primitive CSV/identity generators; highprecision_input_flux_fixture and highprecision_native_memory independent references; incoming_memory_v1_i{1..6}_{nine_profiles} initial/polynomial/result/metadata/resource/claim/log files; immutable source_versions; qualification JSON and shared-node comparison RED/GREEN. All54 native arithmetic targets pass; no complete quadratic GR packet or P4.5 acceptance.

Latest high-precision progress inventory: **1552 exact SHA256/byte entries**. All508 approved baseline files unchanged; Python100 tests and Julia950 component assertions passed. Input-memory arithmetic is resolved; mandatory evolved quadratic packets remain outstanding.


## Fine coupled packets, independent complex coefficients and initial controls

Current progress is detailed in COUPLED_PACKET_REFINEMENT_PROGRESS.md. Both fine native runs and all eight initial controls are complete with terminal0 resources, immutable42-file source maps, full wave/initial CSVs, terminal state binaries and authenticated analyses. Raw prefixes are coupled_packet_{T1,T2}_{fine,initial_order4,initial_order5,initial_margin60,primitive_half}_attempt1. The14-row coupled_packet_initial_controls_summary.json includes six hierarchy rows plus eight controls. Live refined/boundary/time prefixes are excluded from the immutable publication selection.

- Optional field parallelism: separate preregistered profile atf1fc295; p4_coupled_parallel.jl;4/6-thread tests and fresh2-thread regression; COUPLED_PARALLEL_REVIEW.md and coupled_parallel_independent_review/*. Full physical threaded-medium output matches serial bits; no speedup demonstrated.
- Direct child references: all six packet_fd_children_{T1,T2}_{coarse,medium,fine}_attempt1 jobs,54 saved physical coefficients/486 source nodes; src/p4_packet_reference_analysis.py; both packet_{T1,T2}_fine_complex_comparison.json/log. Child grids frozen at0754b7d before source evaluation.
- PACKET_CHILD_REFERENCE_REVIEW.md/REVIEW_RESPONSE.md; packet_child_reference_independent_review/* independently checks genuine raw normalization and signed numerical FT. One redundant raw overlap/Ain admission join remains a documented deferred Minor.
- parallel_child_full_python_suite.log/resources.json:123/123 pass. parallel_child_julia_regression/*:383/383 fresh assertions, scoped2-thread/operator/source/initial checks, not physical accuracy gates.
- radial_coefficient_integrability/reproduce.py,attempt1/certificate.json/summary.json/log and theory/phase4/RADIAL_COEFFICIENT_INTEGRABILITY.md:345 exact radial coefficient bounds, explicitly no full frequency/packet-tail bound.

All508 approved baseline files and frozen prediction remain unchanged. No final phase-04-review-v1 or Phase5 result is part of this progress snapshot.
