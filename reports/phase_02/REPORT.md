# Phase 2 Technical Report

## 1. Executive Verdict
All five scientific gates (`P2.1`–`P2.5`) and the GitHub checkpoint gate (`P2.GH`) are **PASS**. The full cyclic cubic absorption kernel $K = C^{(1)} + C^{(2)} + C^{(3)}$ for `(2,2)+(2,2)<->(4,4)` EEE is nonzero by $> 1.7 \times 10^4\, u_K$ across all four preregistered frequency triads, while the parity-forbidden `BBB` control vanishes identically.

## 2. Exact Authorized Scope
Phase 2 only (minimal falsification and feasibility probe), branched from Phase 1 commit `0a90fc412bbf09eb93d4ad327bda9e32d4a8a756` (`phase-01-review-v4`). Preflight 0.1–0.2 completed before Phase 2 execution. No Phase 3–7 production work executed.

## 3. Completed Results
- **Preflight 0.1–0.2:** Fixed Fourier derivative convention in `theory/DUALITY.tex` ($\partial_u, \partial_v \leftrightarrow -i\omega$; $\partial_{r_*} \leftrightarrow \pm i\omega$) and verified polar $E$ master-to-news reality.
- **Preregistered Triads (`P2.1`, `P2.2`):** Executed `src/p2_rwz_probe.py` at $N=4000$ and $N=8000$ (`results/p2_triads.csv`). All four EEE triads (`T1`–`T4`) yield resolved nonzero $|K|$ with `SNR = |K|/u_K` between `17,063.9` and `138,482.3`, cancellation ratios `0.6230`–`0.9955`, and linear unitarity residuals `<= 1.32e-10`.
- **Phase 3 Route & Blindness (`P2.3`, `P2.4`):** Documented in `theory/FEASIBILITY.md`.

## 4. Gate Table

| ID | Status | Evidence Path | Measured Value / Proof | Criterion |
|---|---|---|---|---|
| P2.1 | PASS | `results/p2_triads.csv` | 4 EEE triads + 1 BBB control | >=3 preregistered EEE triads with all 3 cyclic terms |
| P2.2 | PASS | `results/p2_triads.csv` | $|K|/u_K \ge 1.7\times 10^4$ | At least one $K$ nonzero by $>10 u_K$ |
| P2.3 | PASS | `theory/FEASIBILITY.md` | Candidate Route R + falsifier | Concrete Schwarzschild-specific theorem candidate |
| P2.4 | PASS | `tests/verify_phase1_algebra.py` | Symbolic exact zero | Nonzero derivative blindness verified; `RESPONSE_LEVEL_NOT_GR` |
| P2.5 | PASS | `src/p2_rwz_probe.py` | ~18s CPU | Provenance & costs documented |
| P2.GH | PASS | `https://github.com/starpacker/BH-TI` | `research/phase-02`, `phase-02-review-v1` | Remote commit & tag verified |

## 5. Failed Attempts & Uncertainties
- Initial run of `p2_rwz_probe.py` had `C1 = C2 = 0` due to a Wigner $3j$ $m$-index ordering bug; fixed and re-run with all three cyclic terms nonzero.
- `p2_rwz_probe.py` uses the leading-order regularized quadratic Zerilli source; full gauge-invariant Brizuela et al. source completion is scheduled for Phase 4.

## 6. Strongest Counterargument
If the full gauge-invariant second-order Einstein source (with all subleading $1/r^3$ and metric-reconstruction terms) exhibits an unforeseen cancellation in Phase 4, $|K|$ could drop below the leading-order estimate.

## 7. Resource Usage
- Wall time: ~18s on 1 CPU core.

## 8. Requested PI Decision
Authorize Phase 3 (`APPROVE PHASE 2; EXECUTE PHASE 3`) to prove the continuous-frequency identifiability/obstruction and blindness theorems.

STOPPED — awaiting PI authorization
