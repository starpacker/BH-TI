# Current coupled time-domain status — 2026-12-05

Both original packets now have completed coarse/medium independent full-source quadratic PDE candidates. The fine runs and independent real-frequency comparisons are in progress; P4.5 remains incomplete. COUPLED_TIME_COMPONENT.md records actual contractions, source mismatch, physical news checks and remaining errors. No inverse transform of scattered FD output supplies the PDE.

The following dated preparation records are historical and are superseded by that current component report where they say no quadratic evolution exists. Their failed probes and qualifications remain evidence.

Current development:45 actual independent linear parent evolutions and
controls are complete; see LINEAR_PACKET_VALIDATION.md and independent
review. This supersedes older statements that no physical linear time
output exists. No complete quadratic GR wave-packet result orP4.5 PASS
follows; the earlier benchmark limitations below remain applicable.

# Independent finite-packet and time-domain validation — evidence audit

Current implementation update: packet cases/grids are preregistered,
physical compact input/primitive/DC checks pass, and an independent
characteristic transport scaffold passes manufactured flat-space tests.
These are not actual coupled GR packet runs. Details and preserved failures:
PACKET_IMPLEMENTATION_STATUS.md. P4.5 remains unsatisfied.

P4.5 is not satisfied by current evidence. Phase4 remains in progress; no finite-packet PDE comparison has yet been executed.

The immutable upstream repository contains Julia frequency-domain equations and generated sources, Mathematica derivations, figure data and independent monochromatic TD reference points. Root listing rechecked through the GitHub connector at pinned commit5831ae75e20b31489ef2034c8bbb13a53c5d4a3d: data/raw/p4/upstream_root_audit.json. Existing vendored files are byte-preserved. This establishes the inspected artifact contents, not an exhaustive claim that no other public implementation exists.

The published method is described in Bucciotti et al. v2 SectionIV.1: Kerr–Schild time/radius evolution, multidomain Chebyshev spatial discretization and RK4 stepping, inner boundary inside the horizon, driven incoming outer characteristic and asymptotic quadratic particular-solution correction. Primary source: https://arxiv.org/html/2609.20934v2#S4.SS1 . It supplies methodological provenance and stored independent complex values, not two matched compact-time packet runs.

The Phase4 scripts compare the stored monochromatic complex amplitudes under the exact published normalization. These checks support phase validation only. A fresh finite-packet solver must independently evolve the linear fields and complete quadratic Einstein source; a Fourier transform of a scattering output does not qualify. The source's inverse-frequency factors need a causal time-operator treatment and correct constraint/primitive initial data. Omitting such terms or replacing them with a local approximate source would violate authorization.

Outstanding: an executable independently validated second-order GR PDE path, two physical packets (generic and cancellation/control), three resolutions and boundary variations, matched STF news extraction, complex waveform and independently contracted cubic absorption. No epsilon^3 scaling of a truncated polynomial is accepted as physical validation.

Preparatory implementation now exists: src/p4_time_source.py compiles the
complete regularized source exactly at each exterior grid radius into real
time derivatives and retarded parent/output primitives. All27 manufactured
local-field comparisons against the full source pass at90 decimal digits
(maximum normalized difference about1.06e-88). Exact coefficients, actual
values and provenance are archived in data/raw/p4/time_source_validation.json.
See theory/phase4/TIME_SOURCE_COMPILER.md for support, normalization and
remaining primitive/boundary obligations. This is not a PDE evolution and
does not promote P4.5.

If these requirements cannot be executed, the handoff must mark P4.5 BLOCKED. Current task state is uncompleted implementation, not evidence that independent time evolution is impossible. No external messages to authors have been sent or authorized.


Matched-exterior / incoming-initial progress (2026-12-04):16 registered physical LINEAR matched evolutions completed. High-carrier fine R discrepancy9.103e-5; initial-slice sensitivity5.228e-5 absolute. Finite second-order INITIAL hierarchy is implemented and tested, but12 probes expose tiny source memories unresolved at Float64 (maxerror1.371e-17). Complete quadratic GR packet/P4.5 remains NOT_RUN. See MATCHED_LINEAR_PACKET_VALIDATION.md and INCOMING_PARTICULAR_INITIAL_DATA.md; no original gate, physical class or frozen target changed.


High-precision finite-initial update: all54 registered native input-moment arithmetic goals now pass (maxerror2.43812e-29); the previous12 Float64 failures remain preserved. Native/ideal input rounding is separated (max4.05944e-26). Source primitive is computed causally as exact flux plus local terms at all stages; no endpoint fit. Initial-order/slice/radial/precision controls and original shared-node arrays are documented in HIGH_PRECISION_INCOMING_MEMORY.md. Full GR corner/precursor propagation and complete quadratic packet/cubic comparisons remain incomplete; P4.5 is NOT_RUN.
