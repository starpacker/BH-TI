# Actual-source proof certificate reproduction

The generated EEE source is pinned by SHA256 `f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327`. All scripts run from the repository root. SymPy supplies exact algebraic/rational arithmetic; python-flint, if installed in `/tmp/bhti-v9-python`, accelerates it but does not replace it by floating point. Omit that optional PYTHONPATH component if it is unavailable.

```bash
python src/p3_v9_source_structure.py
PYTHONPATH=src python src/p3_v9_source_structure.py --gauge-dependencies
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py --angles=424
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py --raw-basis
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py --raw-basis --angles=424
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py --horizon-matrix
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py --horizon-matrix --angles=424
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py --exchange
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_bare_exchange.py
```

Every listed command has exited0 in this investigation. JSONL artifacts append successful records; repeated verification records are retained. Count unique angular/sign or angular/basis combinations rather than raw line counts. The expected distinct cases are12 sign tails,12 raw infinity basis entries,3 horizon matrices,2 regulator exchange comparisons (each with4 directions and direct coefficient checks), and8 literal bare-exchange entries.

The historical CLI selector `--angles=424` actually selects the reversed
tuple `(l1,l2,L)=(4,2,2)`, abbreviated422 in the proofs. Its old selector
and log filenames are preserved for reproducibility; it does not denote
a `(4,2,4)` channel. JSONL angle arrays are the authoritative labels.

The optional `/tmp/bhti-v9-tail-coeff-*.json` files cache exact scalar coefficients. A fresh run without these files recomputes them from the complete pinned generated expression. Cache entries contain exact numerator/denominator algebraic coefficients and the source SHA; they are not required scientific inputs and introduce no floating tolerance. All final identities use exact numerator/zero tests and formal remainder precision checks.

The scripts print stage timings and write the corresponding JSONL artifacts. Raw logs retained here include `SOURCE_TAIL_IDENTITIES.log`, `SOURCE_TAIL_424_IDENTITIES.log`, `SOURCE_RAW_BASIS_IDENTITIES.log`, `SOURCE_RAW_BASIS_424_IDENTITIES.log`, `SOURCE_HORIZON_MATRIX_IDENTITIES.log`, `SOURCE_HORIZON_MATRIX_424_IDENTITIES.log`, `SOURCE_EXCHANGE_IDENTITIES.log`, `SOURCE_EXCHANGE_IDENTITIES_RECHECK.log`, and `SOURCE_BARE_EXCHANGE_IDENTITIES.log`. The denominator and free-gauge audit are reproduced by the first two commands. `SOURCE_CERTIFICATE_AUDIT.log` records consistency assertions and Python compilation.

Two earlier mathematical approaches were insufficient and remain explicitly superseded:

- Finite inverse-r subtraction alone does not bound an exponentially growing real-ray remainder. The completed proof instead uses exact shifted vertical Jost constructions and sectorwise rotated contours, with a direct rational source-matrix r^-2 identity.
- Brute-force exact horizon Frobenius expansions at orders8 and6, with all regulator coefficients present, were stopped for cost before completing an identity. Their progress logs do not establish a theorem. The successful replacement is the finite bare EF matrix, the exact first-Frobenius constant identity, and the explicit HREG product rule restoring the complete regulator. The full-source compatibility JSON marks this proof route rather than claiming a completed brute-force expansion.

The optional 90-digit probes (`--tail-probe`, `--mixed-tail-probe`) were early falsification checks. They are labeled uncertified in their raw logs and are not used to prove any source identity or remainder bound. No production Phase4/5 computation is involved.
