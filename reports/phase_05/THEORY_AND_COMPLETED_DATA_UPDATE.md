# Theory and completed-data update

Scope: intermediate Phase5 evidence, not final acceptance or Phase6 review.
No protected baseline, frozen prediction, physical input or acceptance
threshold was changed. Existing fine PDE execution remains in the background.

## Completed physical results now analyzed

The compact finite-frequency core calculation has all12 new terminal cases:
two frozen witnesses, medium/fine levels, XYZ/XXZ/YYZ. The reconstructed
full-history phase0 values include every cyclic and repeated-parent term:

| Witness | Width | Coarse | Medium | Fine |
|---|---:|---:|---:|---:|
| A07 | 64 | 0.000140001873 | 0.000140028490 | 0.000140036080 |
| AH2 held out | 96 | 0.000268541428 | 0.000268589468 | 0.000268601822 |

These are values on parent-frequency core rectangles, not certified
full-spectrum answers. Positive summed medium-to-fine cyclic/repeated-term
changes are9.990e-9 and1.317e-8 respectively. The very loose rigorous omitted
repeated-parent bounds remain a decisive limitation; smooth reference-chart
supplementation or a stronger valid estimate is still needed. Tiny observed
AH2 diagonal core values do not establish zero full diagonal contractions.

Independent full-history PDE results for A07:

| Level | Physical A3 | Relative difference from matching FD core | Physical child44 finite-window real-pair L2 |
|---|---:|---:|---:|
| coarse | 0.000137920543 | 0.0148664 | 0.05661328 |
| medium | 0.000139972308 | 0.000401218 | 0.05664298 |

The finite-window native channel3 real overlaps have moduli0.03209109 and
0.03218203. These obey the derived physical Cauchy--Schwarz lower inequality
when read as approximations to exact quantities; their solver error has not
yet been closed, so they are not certified nonzero lower bounds. Three
levels, controls and combined-error consistency remain required. No tail
upper bound was inferred from the last64-time-unit diagnostic.

All five frozen B complex comparisons are now complete, including the three
held-out parameters:

| a | Role | Relative complex discrepancy | Path A empirical absolute u | Path B empirical absolute u |
|---|---|---:|---:|---:|
| .21 | specified | 6.003324e-9 | 3.823094e-8 | 2.984506e-8 |
| .23 | held out | 6.003717e-9 | 5.683667e-8 | 3.065856e-8 |
| .25 | approved anchor | 6.004284e-9 | 8.317165e-8 | 3.220586e-8 |
| .27 | held out | 6.004535e-9 | 1.218300e-7 | 3.463027e-8 |
| .29 | held out | 6.004645e-9 | 1.812544e-7 | 3.814975e-8 |

Every comparison meets its recorded complex numerical criteria; individual
cyclic and positive pre-cancellation errors are retained. These estimates
are not rigorous total nonlinear interval errors. All existing75real-data
continuation diagnostics remain unresolved, and physical finite-packet
measurement errors are still missing. P5.4 is not awarded by complex access.

## New proved reductions and independent mathematical review

1. `theory/phase5/D1_PHYSICAL_WAVEFORM_LOWER_BOUND.md` derives the exact
   physical factor16pi connecting the reference contraction to a second-order
   news norm lower bound. It handles the formal(S,S,Z) adapter, its factor2
   child and the finite-window test separately from full-line absorption.
   Independent read-only review found no issue.
2. `theory/phase5/B_PHYSICAL_DATA_ERROR_TRANSFER.md` combines the preserved
   Schwarzschild divisor theorem and approved actual linear certificate to
   give a uniform residue error amplification upper bound1.679924323162654.
   It derives finite-packet averaging and real-data error propagation without
   assuming that a packet measures a point kernel. Independent review found
   one minor equality-boundary wording issue, corrected in the current text.
   A large sufficient continuation bound is never called an impossibility
   lower bound or physical non-identifiability theorem.
3. `theory/phase5/REAL_PACKET_KERNEL_CERTIFICATION.md` proves finite-radial
   Cauchy--Gauss control, integrated oscillatory horizon Taylor remainders and
   all-eight-sign real-ray infinity moments. Independent review checked
   the signed horizon phase, sharp analytic continuation, gamma branches,
   recurrence and tortoise-coordinate amplitude correction with no issue.
   These formulas have not yet been executed as a sharpened certificate and
   do not change the retained zero-containing attempt4 result. Missing244/444
   source identities still require their own proof.

The reviewer is an independent read-only agent, `/root/p5_d2_theory_review`.
These scoped checks are not final independent campaign acceptance. The
already committed D2 angular/regular-curve reduction remains conditional
on actual continuum GR coefficient enclosures.

## Analysis failure preserved and corrected

The first compact-core analysis consistency check scaled binary64 native
summation error by already-cancelled integrated cyclic answers. Four AH2
repeated-parent cases fail that arithmetic check despite agreement to
roughly1e-29 absolute: cancellation takes place within the frequency
quadrature itself. Diagnostics show un-cancelled node masses near1e-12.
The corrected native-replay check uses a positive pre-integration mass and
conservative standard gamma_n arithmetic bound. It is a summation
consistency check, not an altered physical acceptance tolerance or a total
source/solver error bound. All12cases then pass. Initial executed source
and failure description are preserved under
`data/raw/p5/registration/A_compact_hierarchy_analysis_versions/`.

## Reproducibility

Use the registered Python dependency path and single BLAS thread:

```bash
cd /liuyutian/BH_TI/repo
export PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src
export OPENBLAS_NUM_THREADS=1
python3 src/p5_compact_hierarchy_analysis.py --out /tmp/p5_core_hierarchy.json
python3 src/p5_composite_pde_analysis.py \
  --directory data/raw/p5/A_PDE/A07/medium/attempt1 \
  --out /tmp/p5_medium_pde.json
python3 src/p5_residue_comparison.py --a 0.23 --out /tmp/p5_a023_comparison.json
python3 src/p5_completed_evidence_summary.py --out /tmp/p5_completed_summary.json
```

Repeat the single-parameter comparison at each frozen value; do not overwrite
production results. Underlying results, their exact source/data bindings and
the combined diagnostic record are in results/phase05/. No accepted witness,
real-data reconstruction, P5.7 result or whole Phase5 completion is claimed.
