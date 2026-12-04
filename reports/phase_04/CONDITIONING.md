# Reconstruction conditioning — interim measured evidence

This report is IN_PROGRESS, not a Phase5 feasibility approval. Linear enclosures below are rigorous using the documented extension of approved interval algorithms. Nonlinear errors and practical real-data continuation remain unresolved.

## Actual linear factors

Freshly replayed selected-pole certificate: data/raw/p4/jost_certificate_replay.json. The exact frozen center, radius1e-25 pole disk and radius5e-25 contour remain unchanged.

Direct Wronskian extraction using independently propagated h(-q), F(-q), F(q), without a nonlinear target identity, gives:

- R4(-q)≈-.144315021+.136177533i.
- .1984216364614 < |R4(-q)| < .1984216367469.
- 1/|R4(-q)| <5.03977296949.
- 11.8578090187 < |D4'(q)| <11.8578090503.

Raw outward-rounded enclosures, states, basis W consistency and runtime are in data/raw/p4/actual_conditioning.json; proof in theory/phase4/COMPLEX_LINEAR_EXTENSION.md. These linear values do not involve any held-out nonlinear source computation. The inverse-reflection factor is moderate; the original1e19 was a proof bound, not a measured numerical condition number.

## Frozen complex contour

For a uniform absolute error epsilon_C in complete K on the prescribed contour, the residue division contributes less than2.51988648475e-24 epsilon_C, plus separate uncertainty from R(q). This does not assert that epsilon_C is easy to achieve: K contains an output pole and must be evaluated with all source and normalization errors.

Evaluating a Jost determinant that is O(radius) on this tiny contour by cancellation of O(1) field terms requires approximately25 additional decimal guard digits. This is a determinant-evaluation issue, not an assertion that multiplying a correctly resolved pole integral by the radius necessarily loses25 digits. The approved512-bit propagation already resolves its linear certificate. The finite source/endpoint bounds may set a much larger practical error floor than arithmetic.

## Nonlinear limitation still to close

The approved full-overlap certificate proves nonzero with a relatively broad absolute infinity-tail bound (about.65 versus finite contribution magnitude about1.2). That interval certificate alone does not demonstrate a1% production residue reference. Tail improvement and independent source-overlap/quadrature normalization are mandatory. A midpoint from that certificate is not a1% physical benchmark.

Real-data reconstruction must use H=P K with its analytic norm prior and explicitly propagated physical packet errors. Exact uniqueness supplies no numerical procedure or feasible data count. Conditioning diagnostics and a controlled continuation implementation are still required. Finite-bandwidth, compact-time cutoff, zero-DC correction and analytic-prior sensitivity have not yet been numerically certified; do not replace this path with complex data and call it validated.
