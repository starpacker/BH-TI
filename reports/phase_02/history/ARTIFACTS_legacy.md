# Phase 2 Artifact Manifest

| Gate | Evidence Paths | Notes |
|---|---|---|
| P2.1 | `configs/p2_preregister.yaml`, `results/p2_triads.csv`, `data/raw/p2/p2_run.log` | 4 preregistered EEE triads + 1 BBB control, all 3 cyclic terms saved. |
| P2.2 | `results/p2_triads.csv`, `src/p2_rwz_probe.py` | $|K|/u_K \ge 1.7 \times 10^4 > 10$, `flux_err` $\le 1.32 \times 10^{-10}$. |
| P2.3 | `theory/FEASIBILITY.md` | Candidate Phase 3 Route R + explicit falsifier. |
| P2.4 | `tests/verify_phase1_algebra.py`, `theory/FEASIBILITY.md` | Derivative blindness verified; labeled `RESPONSE_LEVEL_NOT_GR`. |
| P2.5 | `src/p2_rwz_probe.py`, `theory/FEASIBILITY.md` | Provenance, runtime (~18s), and route to Phase 4 documented. |
| P2.GH | `reports/phase_02/REPORT.md`, `reports/phase_02/gates.json` | Remote branch `research/phase-02` and tag `phase-02-review-v1` verified. |
