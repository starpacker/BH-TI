# Frozen held-out AH2: resolved full-continuum cubic absorption defect

The **cubic part** of the originally registered AH2,width96 finite witness
is now rigorously resolved at the unchanged frozen phase0. P5.2 remains
pending its finite numerical A2/control requirements and the distinct
A07,width64 witness. The held-out label and both physical inputs are unchanged.

All cyclic, repeated-parent, soft and noncompact contributions are included.
The exact angular identity gives

    G_AH2=sqrt(7) f2,
    G=GammaXYZ+(GammaXXZ+GammaYYZ)/2.

Here f2 is the already certified full-continuum D2 coefficient, not a
stationary or parent-core approximation. The new producer exactly replays
that coefficient certificate, checks all674 saved coefficient-cell hashes,
repeats the all-cyclic/signed Wigner audit, and verifies36 actual native
medium/fine files against their lineage. The square-root multiplication
and native centering are charged with outward complex arithmetic.

At the frozen phase, A3_EEE=Re(G). A3_BBB=0 by the original even-l
odd-axial parity theorem; this is an analytic zero. The certified bounds,
rounded conservatively here, are

- True cubic defect lower bound: **2.5955986e-4**.
- Native fine scalar estimate: **2.686018218947e-4**.
- Complete scalar error relative to that actual estimate: **<=9.041956e-6**.
- True signal / complete scalar error: **>=28.7061**, exceeding10.

The error includes displacement of the actual independent native estimate
from the certified center. It is not merely the upstream disk radius or
the small native hierarchy change. No unknown source/spectral correction
is assigned zero and no threshold is changed.

The two E/B incident histories have equal physical spectra/energy and
analytically identical A2, including same-angular parent interference.
The existing inversion-parity proof excludes their equivalence under
O(3), time translation and the approved frame transformations. A separate
actual E/B finite-input linear computation has now completed three levels
plus boundary/horizon controls for both registered inputs. All10cases
satisfy original P4.2; see A_FINITE_A2_REVIEW.md. Its core errors remain
empirical; overall control/error acceptance and A07 are still required.

Evidence: `data/raw/p5/AH2_full_continuum_cubic_v1/certificate.json`,
its `coefficient_replay/` and `angular_audit.json`;
`src/p5_AH2_cubic_certificate.py`;
`theory/phase5/FLUX_MATCHING_AND_RESTRICTED_SYMMETRY.md`.

Replay:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/p5_AH2_cubic_certificate.py --outdir /tmp/AH2-cubic-replay-new
```

The output path must be absent; every earlier attempt is preserved.
