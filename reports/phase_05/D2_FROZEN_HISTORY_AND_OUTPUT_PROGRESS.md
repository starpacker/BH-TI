# D2 history freeze and independent physical output progress

Historical milestone snapshot. The later independent core certificate and
rigorous nonzero physical-news result are in D2_PHYSICAL_PROJECTED_DIFFERENCE.md.
The full Phase5 remains incomplete.

The exact histories are frozen at commit
`3fe28cf85dc03fa6ebeb99ce6a4cd5fcb1121f0f`, before all new independent output
runs: A=(0,0), B=(pi/2048,y*), with y* the unique root of the actual full
cubic functional. Both phase-rounding uncertainties are retained. The
midpoint input's cubic difference is bounded by2.010e-8; it is not identified
with the exact root. See configs/p5_D2_frozen_histories.yaml and
D2_FROZEN_HISTORIES.md.

Independent native published-source evaluation completed18 point-operator
checks across the three registered levels for all six variable interactions
of output modes44/42. It then completed the first fixed42 test projection
on576,1024 and2304 nodes. The unpolarized single-B complex pairings are:

| Level | H_V1a on its numerical frequency core |
|---|---|
| coarse | 7.000991734875089e-5 + 2.127943951305014e-5 i |
| medium | 7.037366620094917e-5 + 2.1389402084003633e-5 i |
| fine | 7.046283124255644e-5 + 2.1416327395332995e-5 i |

These are actual compact-input source integrals, not a center-frequency
kernel multiplied by a guessed Gaussian factor. Their Fourier measure
(2pi)^-2 was checked against an independent time-domain Parseval integral.
The physical full difference requires both additional interactions:

    Hdelta=2[(exp(-ih)-1)(H_V1a+H_V1b)
                     +(exp(i(y*-h))-1)H_V2],
    ||delta N42||_pair >= 2|Hdelta|.

The other interactions and all frequency complements have not been set to
zero. The initial global majorants were too broad; those unsuccessful
certificates remain archived. A completed campaign of495 canonical profiles
and6166 continuous full-source kernel cells now gives:

| Quantity | Certified absolute upper bound |
|---|---:|
| H_V1b, entire frequency plane | 7.170126315502569e-8 |
| H_V2, entire frequency plane | 8.199996076413855e-8 |
| H_V1a outside the intended fine numerical core | 2.223969353826105e-6 |

Single-output polynomial bounds and exact rational convolution audits retain
all uncomputed, soft and noncompact contributions. The last bound also uses
the known majorant density on fractional boundary cells; only its INSIDE
portion is subtracted. This is a computational domain refinement, with no
physical spectral cutoff. The original failed auxiliary complex disk and its
successful smaller-disk retry on the same real domain are both archived.

Both registered fine-grid control runs completed2304 native nodes each:

| Control | H_V1a on the numerical frequency core |
|---|---|
| boundary | 7.048658159499358e-5 + 2.142340749855157e-5 i |
| horizon/source regulator | 7.047432943367923e-5 + 2.1419814973948823e-5 i |

The fixed-phase main projected norm scale is4.51883500552e-7. The rigorous
complements and other terms contribute at most1.52336789087e-8 in that norm.
The sum of observed resolution, boundary and horizon variations is
5.09946951228e-7 in the complex H core pairing. This is an empirical
diagnostic, not a certified bound on the fine-core error. A VALID absolute
fine-core pairing error E below4.21234771347e-6 would suffice for the
projected10-error test, according to the retained conditional budget.
No such E has yet been certified, and projected uncertainty is not silently
identified with full unprojected waveform uncertainty.

All physical histories, complete published source, unit-news convention,
zero-past conditions and original scientific thresholds are unchanged.
P5.7 and the overall Phase5 remain PENDING. Next work is certification of
native main-core field/quadrature/arithmetic errors and the required
waveform error transfer, alongside the remaining Phase5 gates.

Evidence: data/raw/p5/D2_N42_single_output_refinement_v1,
D2_N42_main_fractional_complement_v1, D2_N42_conditional_error_budget_v2,
and the two control projection directories. Twelve targeted regression
tests passed after the control-profile extension; the earlier full suite
passed243 tests before that extension.

Independent read-only review found no Critical/Important issue in the
single-output refinement,495-profile lineage and exact real-domain
coverage, auxiliary-disk retry, or fractional-cell proof. It replayed the
fractional certificate (160 cells) and both conditional budgets exactly.
All reported acceptance flags remain false.
