# Coupled complete-source time evolution: current evidence

Current refinement/child-reference update: [COUPLED_PACKET_REFINEMENT_PROGRESS.md](COUPLED_PACKET_REFINEMENT_PROGRESS.md). Fine packets and all eight initial controls below have now completed; descriptions of them as live are the preserved earlier snapshot. Overall target remains NOT_MET.

Phase4 remains IN_PROGRESS / target NOT_MET. This component has executed genuine independent quadratic PDE candidates; P4.5 validation is incomplete. No scattered FD output initializes or drives their fields.

The full bulk runtime retains115 rational KS operators per channel and49/54/54 exterior operators, including causal filters and source primitives. The21 constrained parent-jet fields and three labeled children evolve jointly with the compact null exterior through scri. The incoming particular is finite order6, parents order5; static logs, true past constants and polynomial tails remain present. It is not an exact GR corner certificate.

## Actual completed time-domain runs

| Case | Grid | Physical Gamma3 | Feedback source-join global-scale ratios |
|---|---|---:|---|
| T2 | coarse | 8.3725943383e-05 | 0.0844343, 0.0859831 |
| T2 | medium | 0.000137838256843 | 0.00280768, 0.00299098 |
| T1 | coarse | -3.39015063889e-05 | 0.027857, 0.0370519 |
| T1 | medium | 2.47163673142e-06 | 0.000898201, 0.00120038 |

The source ratios divide separately maximized defects and scales. They are not pointwise relative bounds. The coarse feedback mismatch near8.6% is underresolved and retained; medium T2 is about0.30%. Auxiliary roundoff cancellation alone cannot validate radial reduction or source accuracy. Parent/child output derivative diagnostics are saved separately, not presented as independent Einstein benchmarks.

Both fine runs are separate active computations at this progress snapshot; their uncompleted histories are excluded from the immutable progress inventory. Do not restart a live process on an observation timeout.

## Independent frequency comparison

The preregistered Hermite mesh integrates the full compact input spectra, with actual K=C1+C2+C3. Initial coarse results are T2 Gamma3=1.3995298557761417e-4 and T1=3.6814582192904535e-6. The medium TD values differ by about1.51% and32.9%, respectively. These are preliminary comparisons, not P4.5 PASS: quadrature/radial controls, runtime vendor pinning, child Fourier coefficients and all remaining error terms still matter.

The first FD launchers did not enforce BHN_ROOT. Their source archive is weaker than a runtime source selection record. Live T1 observations recorded the override unset but do not retroactively attest terminal coarse environments. Pinned attempt2 runs retain full runtime vendor/environment records and actual source hashes; all attempt1 outputs and two preclaim archive-race failures are preserved. No physical source or normalization was fitted to the observed answers.

## Review, verification and unresolved scope

COUPLED_TIME_COMPONENT_REVIEW.md independently checks full rational/source/chart consistency and identifies a complete-clock admission defect. It is fixed with a failing-first regression and rejection of all three saved malformed fixtures; the complete original histories retain their Gamma values. PACKET_FD_COMPONENT_REVIEW.md identifies ambient vendor selection and non-atomic shared archives. The fixes pin the actual vendor and atomically publish complete content addresses; concurrent publication and foreign-vendor rejection checks pass. Review responses retain readiness limitations.

The17-command Julia regression passes1275 assertions. The113-test Python pass predates the additional child-grid and two FD launcher regressions; its exact log is retained. The updated final Python suite passes116/116 in234.289s (coupled_fd_review_fixed_python.log). These are software checks and do not award physical gates.

Mandatory outstanding work includes complete fine/remaining refinements, source-conditioned error propagation, incoming order/slice/corner/precursor controls, physical complex child Fourier references, finite-band/soft/spectral and late-time remainder control, independent two-packet cubic comparison, complete uncertainty and clean reproduction. The original24/32/48 bounded-band reference controls are not silently awarded by this additional Hermite candidate.

Preregistrations:5461d8d7af89e2574d926060d83e8a18bc9e0a0c (coupled hierarchy) andde98fb7e379e32d4083805509981221a07c25654 (frequency grids). Frozen Phase3 predictions, all508 protected files and PROJECT.md remain unchanged; no held-out nonlinear residue or Phase5 execution.

## Reproduction

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 -m unittest discover -s tests -p "test_*.py" -v
OPENBLAS_NUM_THREADS=1 JULIA_DEPOT_PATH=/liuyutian/BH_TI/tools/depot /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_coupled_time_evolution.jl
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_coupled_packet_jobs.py packet_T2_generic coarse --out /tmp/bhti-fresh-T2-coarse --preregistered 5461d8d7af89e2574d926060d83e8a18bc9e0a0c
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_coupled_packet_analysis.py /tmp/bhti-fresh-T2-coarse --out /tmp/bhti-fresh-T2-coarse-analysis.json
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_packet_fd_jobs.py packet_T2_generic coarse --out /tmp/bhti-fresh-FD-T2-coarse
```

Use a genuinely unused output prefix; every partial attempt must be preserved. Native serial final-state binaries use Julia Serialization; include the archived coupled module before deserializing. Raw CSVs remain the portable waveform evidence.


## Runtime-pinned independent FD hierarchy

Both cases now have completed pinned attempt2 runs at all5/9/13 quadrature levels. Every new resource record exits0 and binds the actual vendor environment; all native logs attest the source pin. The source/normalization and grids are unchanged by the launcher repairs. Unsampled soft/spectral and physical error obligations remain open.

| Case | Nodes per dimension | Gamma3 |
|---|---:|---:|
| T2 | 5 | 0.0001399529855776 |
| T2 | 9 | 0.0001399526015032 |
| T2 | 13 | 0.0001399527132447 |
| T1 | 5 | 3.68145821929e-06 |
| T1 | 9 | 3.681896246273e-06 |
| T1 | 13 | 3.681457508151e-06 |

Raw reconstruction is recorded in data/raw/p4/packet_fd_pinned_hierarchy_summary.json; this is not a rigorous quadrature enclosure.
