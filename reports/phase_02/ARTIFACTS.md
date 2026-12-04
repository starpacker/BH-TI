# Phase 2 v3 evidence manifest

| Gate | Primary evidence |
|---|---|
| P2.1 | configs/p2_preregister.yaml; configs/p2_v3_numerics.toml; src/jl/bhti_qfactor.jl; src/jl/p2_triads.jl; data/raw/p2/v3/triads_*.csv; results/p2_triads_v3.csv; theory/P2_NORMALIZATION.md |
| P2.2 | results/p2_triads_v3.csv; reports/phase_02/ERROR_BUDGET.md; src/jl/p2_packet.jl; p2_packet_validation.jl; p2_packet_direct.jl; src/p2_packet_analyze.py; data/raw/p2/v3/packet*.csv; results/p2_packet_v3.json |
| P2.3 | theory/FEASIBILITY.md; actual complex full products/eta in results/p2_triads_v3.csv |
| P2.4 | theory/CYCLIC_KERNEL.tex; tests/verify_phase1_algebra.py; data/raw/p2/v3/phase1_algebra.log; theory/FEASIBILITY.md |
| P2.5 | literature/solver_provenance.md; upstream_manifest.json; external_sha256.json; external/BlackHoleNonlinearities.jl/; results/benchmarks/p2v3_complex.csv; data/raw/p2/v3/td_benchmark_exact.csv; replay_resources.json; clean_checkout_replay.log; clean_checkout_resources.json; REPRODUCE.md |
| P2.GH | REPORT.md; gates.json; this manifest; evidence_sha256.json; verified branch research/phase-02 and immutable phase-02-review-v3 checkpoint reported at handoff |

All raw complex amplitudes and source-integral values are stored in the raw cyclic CSVs, including failed/unsuccessful evaluations. Numerical log files are under data/raw/p2/v3/. Input source hashes and vendor hashes allow the exact implementation to be audited. Full technical response: REFEREE_RESPONSE.md. Chinese handoff: EXECUTIVE_SUMMARY_ZH.md. Whole-branch independent review and fixes: INDEPENDENT_REVIEW.md. No independent PI scientific approval is inferred from the code review.

External dependency: complete vendored BlackHoleNonlinearities.jl tree, 129 files, about24 MB, immutable commit5831ae75e20b31489ef2034c8bbb13a53c5d4a3d, MIT licence retained. All files and sizes/hashes are listed in literature/external_sha256.json. Runtime Julia1.12.4 and installed depot are not committed; upstream Project/Manifest pin packages. Public source and data require no credentials. No oversized external scientific evidence or paid compute is required for this checkpoint.

Historical evidence remains available: results/history/p2_triads_approximate_v1.csv, src/p2_rwz_probe.py and data/raw/p2/p2_run*.log are UNVALIDATED_APPROXIMATE_SOURCE_PROBE. Earlier stale reports/manifest/feasibility claims are preserved under reports/phase_02/history and in old immutable tags. They do not satisfy a scientific gate. data/raw/p2/v3/bbb_control.csv is OUT_OF_DOMAIN_SOLVER_FAILURE; BBB null is analytic only. The initially underresolved direct packet quadrature and missing /usr/bin/time attempt are also retained rather than concealed.

The manifest's own byte hash is not recursively embedded. Final full SHA, pinned report/gate/manifest URLs, tag resolution and clean replay outcome are supplied in the final Chinese handoff.
