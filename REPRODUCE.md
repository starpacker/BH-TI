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
