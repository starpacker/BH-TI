# Independent finite-packet quadratic absorption comparison

The two original compact inputs, A07,width64 and held-out AH2,width96,
have now been evaluated with independent actual E/B homogeneous solves.
All ten cases—three levels, outer-boundary and horizon variation for each
input—satisfy the original P4.2 flux and transmission-probability tolerances.
This completes a numerical quadratic-matching component, not P5.2.

| Frozen input | Fine A2 E | Fine A2 B | Absolute difference |
|---|---:|---:|---:|
| A07,width64 |0.00298310719030310|0.00298310719026122|4.19e-14|
| AH2,width96 |0.00761275251797254|0.00761275251798138|8.84e-15|

The largest flux residual across all profiles is6.791455e-9, below1e-6.
The largest transmission difference divided by its original allowed
tolerance is1.137342e-4, below1. No response identity is imposed in the
actual E/B solver calls. Physical normalization uses1/(32pi²), both
signed spectra, and the coherent same-angular sum before taking its
modulus squared. The theoretical A2 equality is independent of this test.

The omitted frequency contribution is strictly positive and rigorously
bounded, including the unbounded Fourier tail. Fine A2 complement bounds
are8.325213e-16 for A07 and5.042571e-16 for AH2. The parent Cauchy factor
retains interference outside the union of numerical carrier intervals.
No physical spectral support is truncated.

An independent reviewer replayed all ten grids/weights, amplitudes,
probabilities, flux residuals, source archives, native snapshot and
terminal records. All four workers exited0 in at most28.81seconds.
The review found an omitted coarse-to-medium positive uncertainty term
in the initial v1 analyzer. A regression on the actual data failed for
that omission and passed after correction. The corrected v2 ledger adds
coarse/medium, medium/fine, boundary, horizon and spectral contributions
positively. The initial result and exact original analyzer are retained
in `results/phase05/A_finite_A2_v1.json` and
`data/raw/p5/A_finite_A2_review_v1/original_analysis.py`.

The finite-core combined uncertainty remains **empirical**. Fixed512-point
normalization quadrature and binary64 arithmetic are not independently
isolated by this hierarchy. The positive sum must not be described as a
complete rigorous true-error radius. The original P4.2 numerical agreement
flags are valid; this uncertainty limit and the remaining cubic/control
requirements keep P5.2 and P5.8 pending.

Raw data: `data/raw/p5/A_finite_A2_v1`. Corrected result:
`results/phase05/A_finite_A2_v2.json`. Theory:
`theory/phase5/FINITE_A2_NUMERICAL_COMPARISON.md`.
Independent reviewer: `/root/d2_final_numerical_review`.

Replay to a new output file:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/p5_finite_A2_analysis.py --directory data/raw/p5/A_finite_A2_v1 --out /tmp/A-finite-A2-replay-new.json
```
