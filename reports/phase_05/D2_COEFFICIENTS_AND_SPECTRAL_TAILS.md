# Strict spectral tails and full-continuum D2 coefficient enclosures

**Subtarget completed. The full Phase5 gates remain pending.**

The four coefficients of the registered physical phase polynomial

    F(x,y)=c0+2Re[f1 exp(ix)+f2 exp(iy)+f12 exp(i(x-y))+f122 exp(i(x-2y))]

have rigorous full-continuum complex-disk enclosures. In this table, `±R`
means an absolute complex disk of radius R, not a statistical uncertainty.
Displayed centers/radii are conservatively rounded from the machine certificate.

| Coefficient | Center | Radius upper bound |
|---|---:|---:|
| f1 | 4.606832e-5 + 2.583412e-6 i | 5.623e-6 |
| f2 | 1.015187e-4 + 1.007344e-5 i | 3.415e-6 |
| f12 | 0 | 2.941e-8 |
| f122 | 0 | 1.318e-9 |

In particular, **|f1|>4.05e-5 and |f2|>9.86e-5**. The cross disks are
upper bounds on the actual complex coefficients; their zero centers do
not assert vanishing physical cross responses.

The primary machine certificate is
[data/raw/p5/D2_complete_coefficients_v1/certificate.json](../../data/raw/p5/D2_complete_coefficients_v1/certificate.json).
It binds all674 actual complex parent-cell integrals, their canonical profile
lineages, source snapshots, frozen selection, complete corrections and cross
certificates. All674 integrals completed successfully. Every selected-cell
profile hash and all positive remainder sums were independently rechecked.

## Physical constraints and normalization

The complete published exchange-summed Einstein `SourceEEE.jl` is unchanged,
with SHA256 `f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327`.
Zero-past canonical fields, both real partners, all three cyclic terms,
repeated histories, all eight exterior sign sectors, horizon and infinity
remainders, and the entire real frequency plane are retained. There is no
physical hard frequency cutoff and no enlarged response class or added
inverse-response analytic prior. Local complex Ain zero exclusion is a
computed fact about the fixed physical forward solution.

For each prescribed complex component, the physical real pair has
`2 integral |n_lm|^2 du=1`, so its incident radiative energy is1/(32*pi).
The native complex phase amplitude obeys

    Gamma=integral K Jhat1 Jhat2 Jhat3 dw1 dw2/(16*pi^3), K=C1+C2+C3.
    G=GammaXYZ+GammaXXZ/2+GammaYYZ/2.
    f1=G_A01/2; f2=G_AH2/sqrt(7).

The f2 factor follows the exact all-cyclic angular/reality identity, including
repeated histories. It is not fitted to the packet data. Constant c0 cancels
from the equal-absorption difference and its phase derivatives.

## Complete error accounting

The finite parent rectangle has1225 disjoint cells per main history.
337 per history were integrated as correlated complex frequency models;
all888 uncomputed cells per history retain their complete physical kernel
modulus times actual packet spectral L1 mass. The frozen positive sums are
1.987773922466e-7 and1.951103883386e-7 in Gamma units respectively (rounded
up here). Separate actual certificates bound the whole nonparent XYZ
complement and both full repeated triples, including all soft and
noncompact spectral contributions. No unknown correction is assigned zero.

The computed-parent radius already contains frequency Taylor remainders,
canonical normalization and field errors, finite radial Gauss error,
charged horizon omission, all signed infinity moments/source remainders,
and arithmetic. The machine key `parent_complex_arithmetic_radius` denotes
that complete intrinsic radius, not floating-point rounding alone.
The nonparent, repeated and uncomputed-parent disks are then added with
their exact physical weights. Errors are retained before cyclic cancellation.

The detailed proof is
[CORRELATED_CONTINUUM_D2_CERTIFICATION.md](../../theory/phase5/CORRELATED_CONTINUUM_D2_CERTIFICATION.md).
The complete correction and cross certificates are in
`data/raw/p5/D2_main_actual_corrections_v1` and
`data/raw/p5/D2_cross_actual_coefficients_v1`. Their manifests, resource
ledgers, exact convolution audits and executed-source hashes are checked by
the final aggregator. The earlier native A07/AH2 strict spectral-complement
components remain available in `results/phase05/A_partitioned_compact_v1.json`;
those component bounds alone do not certify the native core solver/quadrature.

## What the coefficients now prove

Using the actual coefficient disks, the first registered phase-grid point
(0,0) has `|Fy|>=1.325419710695e-5` (rounded down). The sufficient finite-step
IFT test proved in `D2_REGULAR_CURVE_AND_OUTPUT.md` succeeds for pi/2048:
there is a unique exact equal-F root throughout that displacement in the
certified lifted rectangle, with `|Fy|>6.6270e-6` along the path. Earlier
listed steps failed this particular sufficient bound; that is not proof
that their actual roots do not exist. The calculation is saved in
`data/raw/p5/D2_coefficient_regular_point_v1`.

This supplies a rigorous regular-curve existence ingredient. It does not
freeze the selected physical histories or independently confirm their
second-order outgoing-news difference. Those remain required for P5.7;
no full Phase5 gate is awarded by this subtarget.

## Verification and replay

The full231-test suite passed. After the final upper-endpoint audit fix,
all3 targeted aggregation tests passed, including a regression that accepts
a dominating non-overlapping upper bound and rejects an insufficient one.
The fix retains the larger frozen bound and changes no physical input,
calculation or scientific threshold. The old guard and its diagnostic are
retained in `data/raw/p5/D2_continuum_verification_v1`.

All3265 protected baseline files, the committed preregistration and published
source remain unchanged. The independent mathematical/code review found no
Critical or Important defect for the frozen domains; its final artifact
check independently covered all674 cells and their bindings.

The complex-cell campaign took4001.81 seconds wall time with16 process
workers. Its resource file explicitly labels sampled CPU/RSS measurements
as samples/lower bounds, not exact terminal rusage. Full profile/correction
campaign resource ledgers are retained separately.

Exact replay commands are in [D2_REPRODUCE.md](D2_REPRODUCE.md). The original
REPRODUCE.md remains byte-identical so the historical Phase4 snapshot tests
continue to validate their original evidence without bypasses.
