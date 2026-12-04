# Reproducibility Instructions (Phase 1)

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
