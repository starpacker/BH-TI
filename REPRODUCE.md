# Phase4 complete production replay — actual clean execution passed

Use a clean checkout, Python dependencies from requirements-phase4.txt and Julia1.12.4. Both completed refined64 raw records are mandatory; outputs must be new and external:

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 python src/p4_reproduction.py --out /tmp/bhti-phase4-new-replay --julia /absolute/path/to/julia
```

This runs all145 Python tests, regenerates benchmark/complete-complex tables from raw outputs, replays selected-pole/linear/source/direct and compact-input/spectral certificates, and evaluates both completed independent packet ledgers. Versions, commit/inventory/code bindings, exact commands, stage logs and resources are retained. It refuses dirty inputs, incomplete records and output reuse. Multi-hour native GR evolutions remain archived raw inputs, not rerun by this analysis command. See reports/phase_04/REPRODUCTION_GUIDE.md for exact scope. Actual full runtime evidence is archived under data/raw/p4/final_clean_replay/result.json and stage logs:22stages and145tests passed from scientific snapshot e48dfedb59117f1d109bb1e65491ca7f6857f3d1. Final package changes only metadata/evidence, with scientific inputs/code preserved. Earlier preparation commands below remain historical evidence.

# Phase4 in-progress reproduction (authorized Phase4 only)

Current new controls and mathematical evidence are reproduced in a fresh
disposable checkout, preserving the archived originals. Set PYTHONPATH to
`src` plus the installed requirements and use the recorded Julia/depot.
Scripts with exclusive output guards intentionally reject overwriting.
Use an output-copy/disposable directory for replays, preserving dependencies
and input hashes:

```bash
python -m unittest discover -s tests -p 'test_*.py' -v
julia --startup-file=no tests/p4_packet_endpoint_options.jl
python data/raw/p4/packet_endpoint_batch/analyze.py
python data/raw/p4/coupled_packet_control_coefficients/reproduce.py
python data/raw/p4/packet_data_requirements/reproduce.py
```

Endpoint physical generation uses p4_packet_fd_jobs.py with case/profile,
`--endpoint --out NEW_PREFIX`, optionally `--children`; twelve jobs and
four-thread maximum orchestration are recorded in packet_endpoint_batch/.
Do not run that fixed-attempt generator on archived prefixes. The compact
input derivative/Fourier/Gamma/child certificate scripts and exact review
replays are under data/raw/p4/input_fourier_envelope/ and
input_envelope_independent_review/. Review snapshots are content-addressed
in reviewed_proof_snapshots/index.json. Verify the global inventory and
review bindings before reusing these certificates; their standalone
dependency closures are explicitly incomplete. These replays do not
establish a total physical solver error or execute held-out residues.

Current report/gates supersede older preparation narratives below. The
final Phase4 clean production handoff remains incomplete.

New complete complex PathA (run regeneration in a disposable checkout to
preserve archived failures/logs; medium/fine jobs may take tens of minutes):

```bash
OPENBLAS_NUM_THREADS=1 JULIA_DEPOT_PATH=/liuyutian/BH_TI/tools/depot /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_complex_kernel.jl real_T2
OPENBLAS_NUM_THREADS=1 JULIA_DEPOT_PATH=/liuyutian/BH_TI/tools/depot /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_complex_kernel.jl coarse
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p4_complex_absorption.py real_T2
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p4_complex_absorption.py coarse
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p4_time_source.py --out /tmp/replayed_time_source.json
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p4_time_radial_source.py --out /tmp/replayed_radial_time_source.json
```

The32/64-node profiles use worker/analyzer labels medium/fine. These are
only a=.25 development calculations on the frozen contour. No PathB or
target identity builds K. Numerical field/tail errors remain estimates;
local time-operator validation is not a finite-packet PDE benchmark.

This section reproduces the completed initial numerical validation, not a complete production framework. Phase3 remains approved at42f5940d966c18c761675c114a25a98363b44634. No Phase5 or held-out nonlinear targets are run. Original phase instructions follow below as historical approved checkpoints.

Use the existing pinned Julia environment in external/BlackHoleNonlinearities.jl and requirements-phase3-v9.txt plus NumPy/SciPy. Set JULIA_DEPOT_PATH to your instantiated depot and OPENBLAS_NUM_THREADS=1. Commands from repo root:

```bash
python -m unittest discover -s tests -p 'test_*.py'
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_linear_validation.jl data/raw/p4
python src/p4_linear_analyze.py
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_benchmarks.jl data/raw/p4
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_td_reference.jl data/raw/p4/td_reference.csv
python src/p4_benchmark_analyze.py
julia --project=external/BlackHoleNonlinearities.jl tests/p4_production_integration.jl data/raw/p4/production_integration.csv
python src/p3_v9_jost_certificate.py --center data/raw/p3/v9/jost_certificate_final.json --out data/raw/p4/jost_certificate_replay.json
python src/p4_conditioning.py
```

Set PYTHONPATH to include src and the installed python-flint packages. Initial run commands/resources are retained in data/raw/p4/*resources.json. These development runs take a few CPU minutes and about2GiB peak RSS per Julia process in the recorded environment. No new upstream edits or large downloads are needed. Do not run historical scripts that overwrite approved Phase2/3 evidence.

Additional executed development-anchor paths (no held-out targets):

```bash
python src/p4_overlap_tail.py
python src/p4_direct_certificate.py
python src/p4_direct_residue.py --variant coarse --out data/raw/p4/direct_residue_coarse.json
python src/p4_direct_residue.py --variant medium --out data/raw/p4/direct_residue_medium.json
python src/p4_direct_residue.py --variant fine --out data/raw/p4/direct_residue_fine.json
python src/p4_direct_residue.py --variant boundary --out data/raw/p4/direct_residue_boundary.json
python src/p4_direct_residue.py --variant regulator --out data/raw/p4/direct_residue_regulator.json
python src/p4_direct_residue.py --variant rescaling --out data/raw/p4/direct_residue_rescaling.json
python src/p4_direct_analyze.py
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_real_kernel_data.jl data/raw/p4 R2000
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_real_kernel_data.jl data/raw/p4 R4000
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_real_kernel_data.jl data/raw/p4 R2000 endpoints
julia --project=external/BlackHoleNonlinearities.jl src/jl/p4_real_kernel_data.jl data/raw/p4 R4000 endpoints
python src/p4_real_continuation.py
```

Run numerical regeneration in a clean disposable checkout so committed raw logs and historical failures remain preserved in the working research tree. Refined source/physical-residue interval outputs are certificates under documented inputs; independently integrated DOP853 errors are estimated. Real continuation intentionally reports unresolved cases with conditional analytic priors, not a physical reconstruction PASS. Exact input hashes and independent replay evidence are archived in reports/phase_04/ARTIFACTS.md.

Remaining required work and current gate states: reports/phase_04/gates.json and docs/superpowers/plans/2026-12-04-phase4-production.md.

---

# Current Phase3 revision9 reproduction

From the repository root, install requirements-phase3-v9.txt in an isolated
Python environment. In the prepared workspace python-flint is installed in
/tmp/bhti-v9-python, so commands below use that PYTHONPATH; in a virtualenv
use PYTHONPATH=src instead. Python/platform and exact FLINT versions are
recorded in data/raw/p3/v9/independent_review/software.json.

```bash
PYTHONPATH=/tmp/bhti-v9-python:src python3 -m unittest discover -s tests -p 'test_p3_v9_*.py' -v
PYTHONPATH=/tmp/bhti-v9-python:src python3 tests/verify_phase3_v9_evidence.py
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p3_v9_jost_certificate.py --center data/raw/p3/v9/jost_certificate_final.json --out /tmp/replayed_q4.json
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p3_v9_parent_certificate.py --five
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p3_v9_local_domain.py
PYTHONPATH=/tmp/bhti-v9-python:src python3 src/p3_v9_tail_bound.py
PYTHONPATH=/tmp/bhti-v9-python:src python3 data/raw/p3/v9/independent_review/reproduce.py
```

The last command takes several minutes and captures actual command logs,
software/input hashes and a fresh complete finite/horizon/infinity replay.
It re-executes the published validated algorithms, not a second integrator
implementation. The helper writes replay outputs in independent_review;
use a disposable checkout to keep historical evidence bytes untouched.
The expected full-overlap lower modulus is greater than .54.

The complete exact-source symbolic commands and expected distinct cases
are in theory/research_v9/SOURCE_REPRODUCTION.md. Optional exact scalar
coefficient caches in /tmp are not required and regenerate from source.
The full-source Julia cross-check is:

```bash
OPENBLAS_NUM_THREADS=1 julia --project=external/BlackHoleNonlinearities.jl src/jl/p3_v9_source_fixture.jl
```

Preserved regression/audit checks (numpy/scipy are the existing Phase2/v8
dependencies) are tests/verify_phase1_algebra.py,
tests/verify_phase2_evidence.py, tests/verify_phase3_causality.py and
tests/verify_phase3_v8_evidence.py. The latter now explicitly checks the
archived v8 BLOCKED ledger, not the new v9 target. No Phase4/5 production
command belongs to this Phase3 replay.

# Historical Phase1 reproducibility instructions

## Environment
- Python 3.13.18 (`sympy 1.14.0`, `numpy 2.3.5`, `mpmath 1.3.0`)

## Commands
Run the Phase 1 symbolic verification suite:
```bash
python3 tests/verify_phase1_algebra.py
```
Expected output:
```text
PASS: Kerr endpoint S2, S3, S4 verified symbolically.
PASS: 8-sign polarization estimator verified symbolically.
PASS: Derivative blindness identity verified symbolically.
```

## Phase 2 revision v3 — complete published GR source

Use Julia 1.12 (executed here with 1.12.4) and Python 3 with numpy, scipy and sympy. The complete upstream solver is vendored at its immutable commit, with the original Manifest.toml. Install dependencies once:

```bash
julia --project=external/BlackHoleNonlinearities.jl -e 'using Pkg; Pkg.instantiate()'
```

In the prepared workspace, the executable is `../tools/julia-1.12.4/bin/julia` and `JULIA_DEPOT_PATH=../tools/depot` (use absolute paths if invoking from another directory). No runtime binary or depot is committed. Initial Julia JIT compilation costs about a minute per fresh process; subsequent solves typically take fractions of a second to a second. Set OPENBLAS_NUM_THREADS=1 for these small CPU jobs.

From the repository root:

```bash
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_triads.jl R2000 2000
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_validation.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_additional_checks.jl
julia --project=external/BlackHoleNonlinearities.jl tests/p2v3_horizon_check.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_checks_final.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_packet.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_packet_validation.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_packet_direct.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_packet_direct.jl 17 3
python3 src/p2_analyze.py
python3 src/p2_packet_analyze.py
```

The first command creates the header/input used by later validation scripts. Raw filenames carry parameter labels; executing production commands again replaces the corresponding reproducible file. For evidence-preserving new experiments choose distinct labels. The failed forbidden BBB outputs in `bbb_control.csv` are retained; the current validated wrapper rejects that domain and the additional-check script asserts rejection without overwriting them. The archived pre-guard wrapper is in reports/phase_02/history; use BHN_ROOT pointing to the vendored solver if replaying that historical invalid-domain attempt. Its nonzero BBB numbers are not physical results.

Verification commands:

```bash
python3 -m unittest discover -s tests
python3 tests/p2v3_stf_spinweight.py
python3 tests/verify_phase1_algebra.py
python3 tests/verify_phase2_evidence.py
julia --project=external/BlackHoleNonlinearities.jl tests/p2v3_upstream_identity.jl
julia --project=external/BlackHoleNonlinearities.jl tests/p2v3_green_rescaling.jl
julia --project=external/BlackHoleNonlinearities.jl tests/p2v3_domain_guard.jl
julia --project=external/BlackHoleNonlinearities.jl tests/p2v3_matching.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p2_replay.jl
```

The minimal physical replay evaluates all three T2 cyclic terms and compares full K to the frozen value, tests W independently and rejects invalid OOO labels. `data/raw/p2/v3/replay_resources.json` records wall/CPU/RAM for the actual replay; its log has the measured complex values. The full historical approximate Python probe is not rerun as GR evidence.

Primary outputs: results/p2_triads_v3.csv; results/p2_packet_v3.json; results/benchmarks/p2v3_complex.csv. Detailed extraction, error directions, failed runs and verdicts: theory/P2_NORMALIZATION.md and reports/phase_02/REPORT.md, ERROR_BUDGET.md, REFEREE_RESPONSE.md. Review tag phase-02-review-v3 must resolve to the handoff SHA; earlier review tags are immutable.

## Historical Phase3 review-v8 — BLOCKED at that checkpoint

This phase validates the accepted RESPONSE_LEVEL_NOT_GR theorem and falsifies the Gaussian causal membership. Passing these commands does not prove RouteR/RouteO or authorize Phase4. PROJECT and the accepted BLINDNESS.tex remain unchanged.

Use the same pinned Julia environment and numpy/scipy/sympy dependencies as Phase2. From the repository root, with a prepared JULIA_DEPOT_PATH and OPENBLAS_NUM_THREADS=1:

```bash
julia --project=external/BlackHoleNonlinearities.jl src/jl/p3_linear_data.jl
julia --project=external/BlackHoleNonlinearities.jl src/jl/p3_linear_fine.jl
python3 src/p3_v8_validation.py
python3 tests/verify_phase3_causality.py
python3 -m unittest discover -s tests
python3 tests/verify_phase3_v8_evidence.py
julia --project=external/BlackHoleNonlinearities.jl src/jl/p3_replay.jl
```

The first two commands regenerate actual complex Schwarzschild-linear R on the packet supports with boundary checks. The third regenerates the independent physical-STF/time/finite-difference and analytic-Gaunt/noncircular-frequency/cyclic paths. Output includes nonzero coarse finite-difference residuals and explicit derivative error bounds. Linear physical data and actual signed checks are in data/raw/p3/v8; raw complex fields and summaries are in data/processed/p3/v8.

Initial settings: configs/p3_v8_validation.json. Additional frequency/time/angular/boundary and memory checks: configs/p3_v8_refinements.json. These refinements/verification cutoffs are not preregistered Phase5 physical predictions. At v8 the physical prediction was withdrawn; that record is now reports/phase_03/history/v8_final/frozen_predictions.yaml, with the original Gaussian prediction under history/v7. The current configs/frozen_predictions.yaml contains the new revision9 theorem-derived physical prediction.

Historical regression: `python3 tests/p3_v7_causality_red.py` intentionally exits nonzero and reproduces the Gaussian causal-growth failure; its expected failure is saved in data/raw/p3/v8/gaussian_causality_red.log. It is not part of the passing unittest suite. `verify_phase3_route_o.py` is retained only as an explicitly labelled toy-R Gaussian algebra fixture, not Schwarzschild validation. `verify_phase3_pole_isolation.py` checks arithmetic on historical approximate values only and cannot prove pole isolation.

`p3_replay.jl` re-solves four actual Schwarzschild-linear coefficients and compares them with stored data (8 assertions). A clean remote-checkout replay and exact evidence/source hashes are recorded at the final checkpoint. Runtime/depot remain external; the pinned solver/source is committed and unchanged. This is a limited falsification/validation calculation, no new nonlinear production solver or paid computation.

LaTeX proof sources are provided independently of logs. No PDF compilation is claimed when no LaTeX engine is installed. The mathematical statements and their conditional physical hypotheses require reading the proof; a passing script is not a proof of an unestablished physical assumption.

### Persistent local runtime and resumed fine data

Pinned temporary dependencies may disappear between execution environments. The current persistent installation is /liuyutian/BH_TI/tools/python-phase4; use PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src, or install requirements-phase4.txt in a clean isolated environment. Optional exact coefficient caches regenerate from the pinned source and are not proof inputs.

A complete fresh fine run uses the ordinary worker label fine. The archived interrupted run was completed with fine40 48, fine48 56, fine56 64 positional node windows (spaces separate CLI arguments), followed by python3 src/p4_complex_assembly.py and python3 src/p4_complex_absorption.py fine. The global grid remains64, never8. Archived source versions must be restored to their original relative paths in an isolated checkout if reproducing that historical assembly; current worker versions may later add controls. Original40-node resource accounting is explicitly unavailable.

Physical input-only replay: python3 src/p4_packet_inputs.py --out /tmp/packet_inputs_replay.json. Manufactured transport: Julia tests/p4_wave_evolution.jl. These commands do not execute or replace a GR packet benchmark.

Current Phase4 progress controls (no full-phase acceptance implied):

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_complex_controls.py
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_ks_source.py
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_ks_source.py --out data/raw/p4/ks_source_operators.json
OPENBLAS_NUM_THREADS=1 JULIA_DEPOT_PATH=/liuyutian/BH_TI/tools/depot /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_ks_evolution.jl
```

The first command reads complete independently executed hierarchy/boundary/
point-control data and reports numerical changes, not certified errors.
The latter commands test exact source conversion/local equations; they do
not produce a GR packet or satisfy P4.5. In a clean environment install
requirements-phase3-v9.txt and the existing production runtime requirements;
the absolute tools directory is a local dependency installation, not a
required proof input. All optional exact source caches can be regenerated
from the pinned complete source.

Independent physical linear packet carrier stage (quadratic gate incomplete):

```bash
python3 src/p4_linear_packet_jobs.py packet_T2_generic coarse 1
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_linear_packet_analysis.py
PYTHONPATH=src python3 src/p4_linear_packet_budget.py
OPENBLAS_NUM_THREADS=1 JULIA_DEPOT_PATH=/liuyutian/BH_TI/tools/depot /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_time_boundary.jl
OPENBLAS_NUM_THREADS=1 JULIA_DEPOT_PATH=/liuyutian/BH_TI/tools/depot /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_linear_packet_smoke.jl
python3 src/p4_characteristic_identity.py
python3 src/p4_characteristic_source.py
```

Worker refuses overwriting any existing attempt; execute it in a clean output
tree after inspecting/preserving prior/live work. All45 registered runs are
already included with waveform/final state, terminal resources and archived
exact inputs. Analysis consumes their actual PDE news derivatives and signed
physical R references. Current guard authenticates the full source map,
worker command, archived parameters and metadata. The review snapshot and
historical malicious admission fixture are explicitly distinguished from
current corrected behavior in its REPLAY.md and author response.

The last two commands only verify candidate exterior coordinates and all
complete source coefficients; they do not evolve a nonlinear packet.


# Phase4 matched exterior and finite incoming particular progress

These commands verify components/initial data, not complete P4.5:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_matched_packet_analysis.py
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_incoming_initial_inventory.py --order 4
OPENBLAS_NUM_THREADS=1 /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_incoming_particular.jl
OPENBLAS_NUM_THREADS=1 /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_incoming_initial_source.jl
```

The registered matched jobs retain their exact source versions and terminal resource records. Incoming-particular probe replay instructions and unresolved Float64 moments are stated in reports/phase_04/INCOMING_PARTICULAR_INITIAL_DATA.md. Preserve the original twelve outputs; neither those probes nor the independent operator manufacture constitute evolved quadratic GR evidence.


# Phase4 high-precision incoming INITIAL memory

This verifies component arithmetic and finite initializer controls, not a nonlinear packet gate:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_incoming_memory_analysis.py
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_incoming_memory_jobs.py
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_incoming_memory_analysis.py
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_incoming_memory_comparison.py
OPENBLAS_NUM_THREADS=1 /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_highprecision_input_flux.jl
OPENBLAS_NUM_THREADS=1 /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_incoming_leading_primitive.jl
OPENBLAS_NUM_THREADS=1 /liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no tests/p4_incoming_memory.jl
```

All54 original attempts already exist and must not be overwritten. For a fresh diagnostic replay use a NEW prefix, e.g. `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_incoming_memory_jobs.py run 3 medium --out /tmp/unique-p4-initial-memory-replay`. The wrapper refuses existing evidence, authenticates the unchanged preregistered contract/input pairs, captures exact input archives and terminal resources. The independent MP reference is not passed to the source primitive constructor. Reference/identity generators are included in their raw directories; run them only in a disposable checkout to preserve original log/metadata bytes. Native/ideal constants, non-interval scope and remaining corner/PDE obligations are stated in the technical report and review response.


## Coupled quadratic packet candidate (2026-12-05 progress)

Use reports/phase_04/COUPLED_TIME_COMPONENT.md for current native launch, complete-clock admission and independent FD reference commands. Profiles were committed before execution at5461d8d7af89e2574d926060d83e8a18bc9e0a0c andde98fb7e379e32d4083805509981221a07c25654. Complete raw candidate runs are not a P4.5 PASS. Preserve every partial output and choose an unused prefix. No held-out nonlinear residue is authorized.


## Current complete-source packet refinements and complex child references

The full update and limitations are in reports/phase_04/COUPLED_PACKET_REFINEMENT_PROGRESS.md. Existing raw prefixes are immutable; use new output paths for any reproduction. These commands only reanalyze completed actual data:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_coupled_packet_analysis.py data/raw/p4/coupled_packet_T2_fine_attempt1 --out /tmp/bhti-fresh-T2-fine-analysis.json
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p4_packet_reference_analysis.py data/raw/p4/packet_fd_children_T2_fine_attempt1 --td data/raw/p4/coupled_packet_T2_fine_attempt1 --cyclic data/raw/p4/packet_fd_T2_fine_attempt2 --out /tmp/bhti-fresh-T2-fine-comparison.json
python3 data/raw/p4/radial_coefficient_integrability/reproduce.py --out /tmp/bhti-fresh-radial-coefficients
```

Replace T2 by T1 for the second original case. Actual child source production uses p4_packet_fd_jobs.py with --children and an unused prefix; its source grids were committed before source evaluation at0754b7d. Optional field-parallel profiles were preregistered separately atf1fc295; the original5461d8d serial profile remains unchanged. Execution-mode equivalence is bitwise at the completed threaded-medium case; no speedup or refinement gate is inferred. The child-reference review's redundant raw overlap/Ain admission join is a documented deferred Minor; all genuine saved nodes pass that stronger relation independently. No new final Phase4 checkpoint is claimed by this progress documentation.
