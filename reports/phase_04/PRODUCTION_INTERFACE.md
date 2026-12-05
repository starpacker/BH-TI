# Production solver interface and physical data contracts

This is the Phase4 development interface. Final readiness remains subject
to the gate ledger and complete error integration. Only approved nonheldout
development inputs are allowed; Phase5 is not authorized.

| Required capability | Executable interface | Physical convention and evidence |
|---|---|---|
| Incoming Bondi news | p4_packet_inputs.Packet, registered packet_input_parameters.csv; native p4_packet_profile.jl | Compact chi, J=g chi second derivative, exact zero DC, fixed unit-flux amplitudes and signed carriers; no fitted spectrum or FD scattered initial data. |
| Complex E/B reflection | p4_production.jl:p4_news_factor and p4_scatter; p4_linear_validation.jl | Physical axial incoming/outgoing maps differ in sign; raw master amplitudes and physical phases are retained. PHYSICAL_NORMALIZATION.md and480 signed linear benchmark rows. |
| Real full EEE and signed differences | p4_production.jl:p4_scatter and p4_cyclic | Mode tuple(parity,ell,m,signed real omega), actual full published source, both difference feedbacks; returns B,R,C1,C2,C3,K and raw overlap/Jost diagnostics. |
| Mixed allowed parity | Same p4_scatter parity adapter and published generated sectors | Angular/Wigner and fixed-STF conversion included once; three published eee/eoo/ooe benchmarks plus signed eoo/eoe controls. Forbidden even-l BBB is analytically excluded, not reported as a numerical GR zero. |
| Packet FD quadrature | p4_packet_fd_jobs.py plus native p4_packet_fd_run.jl | Exclusive output prefix, immutable grid/profile registration, complete archived scientific map, runtime source attestation and terminal resources. Operations: cyclic, children, bounded, endpoint, endpoint_children. |
| Actual independent packet PDE | p4_coupled_packet_jobs.py plus p4_coupled_packet_run.jl | Independent24-field KS/matched outgoing-null evolution, complete source/filters/primitives and physical q=0 news. Native initial, full time history and terminal state retained. Optional field parallelism was tested for bitwise equivalence. |
| Absolute-clock physical coefficients | p4_packet_reference_analysis.py and p4_coupled_packet_analysis.py | Fourier sign exp(+i s u), no time/phase/amplitude alignment. n2_mixed=2B; polarized Gamma3=-Re integral sum n1*n2/(8pi). Histories must reach registered terminal clock before admission. |
| Selected complex q4 and sheet | p3_v9_jost_certificate.py; p4_conditioning.py | Exact approved binary center, selected pole disk1e-25 and frozen contour5e-25. Actual inverse R<5.04, certified derivative and parent connection factors; no off-axis real-conjugation shortcut. |
| Complete complex thermodynamic kernel | p4_complex_kernel.jl; p4_complex_absorption.py; p4_complex_assembly.py | Actual independent canonical Taylor fields, complete high-precision Einstein source, all cyclics/eight exterior sectors;16/32/64 nodes plus separate boundary. K is built without a direct gravitational residue. |
| Direct gravitational residue | p4_direct_residue.py; p4_direct_certificate.py | Independent DOP853/full-source quadrature and determinant differentiation; separate interval reference with approved finite/horizon pieces and refined infinity residual transport. No subtraction of feedbacks or final K identity builds this reference. |
| Real-data reconstruction | p4_real_continuation.py | Actual complete17-node real kernels, pole-cleared H, declared independent analytic priors and conditional disks. Current recovery is unresolved; monochromatic samples are not relabelled finite-packet absorption measurements. |
| Reproducible uncertainty | p4_packet_error_ledger.py; existing direct/complex analyzers | Positive absolute complex variations before cancellation; identified conditional interval components distinguished from empirical totals. Partial/live finer profiles are rejected. The ledger reports numerical criteria, not overall approval. |

## Source, extraction and causality

The vendor is the immutable complete published solver, recorded by
upstream/external manifests. Local adapters, time compiler and precision
promotion have explicit provenance and independent checks; vendor source
bytes are unchanged. The source-to-master-to-TT-strain-to-news chain is
inherited with the reconstruction correction, rather than identifying an
arbitrary second-order master with physical news.

Finite-radius incoming conditions are derived from the actual matched
field, not set to zero simply at a worldtube. Causal primitives have zero
past constants and retain late static/memory terms. Initial exterior
particular data are finite-series approximations, with independent
order/slice/primitive controls; they are not exact full-corner data.

The real-frequency compact-input spectral proof is a known-GR forward
bound under the original physical hypotheses. It preserves parent soft
contributions and physical shear memory. It is not a uniform analytic norm
for the unknown Phase3 inverse class, nor a new physical information-loss
theorem. Regulator transformations must preserve the declared physical
incoming/extraction conditions; arbitrary master changes are not assumed
harmless.

## Operational use

Run from the repository root with the pinned Julia project/depot and
Python requirements. Supply a new output prefix; all native job drivers
refuse partial or complete prefix reuse. Exact commands, software versions,
input bytes and resource logs are retained per run. Analysis can use a
clean checkout with content-addressed input archives; launch-time absolute
paths are not used as substitutes for archived byte identity.

Stationary real and bulk PDE arithmetic is binary64. The complex contour
has a256/384/512-bit hierarchy; initial-memory input arithmetic has
MP192/256 controls. A tighter-tolerance profile is not relabelled as a
higher arithmetic precision. Direct interval references do not certify a
separate numerical path merely because its point lies inside them.

No independent full-GR scaling claim is made from a polynomial explicitly
truncated at cubic order. This interface extracts perturbative physical
coefficients; any later independently required physical scaling experiment
must use its authorized genuine outputs and protocol.
