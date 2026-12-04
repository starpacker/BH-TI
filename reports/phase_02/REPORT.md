# Phase 2 Technical Report (Revised — Honest BLOCKED Status)

## 1. Executive Verdict
- **Scientific Gates:** `P2.1`, `P2.2`, `P2.3`, `P2.5` are **BLOCKED**; `P2.4` is **PASS**.
- **GitHub Checkpoint Gate (`P2.GH`):** **PASS** (`research/phase-02`, tag `phase-02-review-v2`).
- **Reason for BLOCKED:** `src/p2_rwz_probe.py` and `results/p2_triads.csv` used a leading-order approximate source and are hereby reclassified as `UNVALIDATED_APPROXIMATE_SOURCE_PROBE`. Obtaining the complete published second-order Schwarzschild Einstein source (`jredondoyuste/BlackHoleNonlinearities.jl`, arXiv:2609.20934v2) requires a Julia runtime, which is not installed in the sandbox and requires PI authorization for substantial downloads (`PROJECT.md` Section 0.1).

## 2. Exact Authorized Scope
Phase 2 only. Preserved `phase-02-review-v1` (`a54b86750c2a617dc5e8aaba1680a90870aae9b0`) and all Phase 1 checkpoints. No Phase 3 work executed.

## 3. Completed Fixes & Reclassifications
- **Task 1 (Source Reclassification):** Reclassified `src/p2_rwz_probe.py` and `results/p2_triads.csv` as `UNVALIDATED_APPROXIMATE_SOURCE_PROBE`.
- **Task 2 (Green-Function Normalization):** Fixed the Wronskian inconsistency in `src/p2_rwz_probe.py` (`W = 2j * om3` matching unit-incoming-amplitude `psi_in = psi_hor / A_in`) and added `test_greens_rescaling_invariance()` (`max diff = 7.448e-16`).
- **Tasks 3–7:** Blocked pending Julia/`BlackHoleNonlinearities.jl` or PI-authorized implementation of the complete Brizuela–Martín-García–Tiglio second-order Einstein source.

## 4. Gate Table

| ID | Status | Evidence Path | Measured Value / Status | Criterion |
|---|---|---|---|---|
| P2.1 | BLOCKED | `src/p2_rwz_probe.py` (`UNVALIDATED_APPROXIMATE_SOURCE_PROBE`) | Missing Julia / full 2nd-order Einstein source | Complete GR cyclic terms |
| P2.2 | BLOCKED | `results/p2_triads.csv` (reclassified) | Cannot claim pure-GR nonzero $K$ | $>10 u_K$ in pure GR |
| P2.3 | BLOCKED | `theory/FEASIBILITY.md` | Deferred pending valid GR data | Schwarzschild-specific theorem candidate |
| P2.4 | PASS | `tests/verify_phase1_algebra.py` | Symbolic exact zero | Derivative blindness (`RESPONSE_LEVEL_NOT_GR`) |
| P2.5 | BLOCKED | `reports/phase_02/REPORT.md` | Julia runtime unavailable | Provenance & benchmarked solver |
| P2.GH | PASS | `https://github.com/starpacker/BH-TI` | `research/phase-02`, `phase-02-review-v2` | Remote commit & tag verified |

## 5. Requested PI Decision
Authorize installing Julia + `BlackHoleNonlinearities.jl` (arXiv:2609.20934v2) in the sandbox to execute Tasks 1, 3–7 of Phase 2, or provide an alternative validated complex second-order scattering reference.

STOPPED — awaiting PI authorization
