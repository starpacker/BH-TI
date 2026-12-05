# Response to the bounded-packet and real radial-envelope review

The scoped independent review found no Critical/Important issue. The
registered bounded operation, all six physical grids and the actual
real-frequency Zerilli/regular-auxiliary bounds are accepted within their
stated forward scope. No physical acceptance gate follows from this
component review alone.

Minor, deferred: the frozen FD column `asymptotic_order` actually selects
the published `oo` QuadGK quadrature order. It is not a Jost asymptotic
truncation order. The precision-labelled profile changes Float64 ODE and
quadrature tolerances/order; it is not an arithmetic precision sweep.
Frozen table bytes and actual raw results are preserved. New endpoint
profiles use the accurate name `quad_order`.

The bounded diagonal changes pair order, input transform order, band and
radius together. It is a coupled diagnostic. Independent Hermite order,
radius and tolerance controls isolate other contributions; an actual
full-source spectral complement supplies the separate rigorous omitted
frequency bound. The adaptive stationary ODE is not relabelled as a
uniform radial-grid experiment. The independently evolved PDE retains
its own three-level radial/time hierarchy.

Review snapshots preceding status-only clarification are recorded in
`data/raw/p4/reviewed_proof_snapshots/index.json`. No proof algorithm,
physical field, input class, acceptance threshold or frozen prediction
was changed in response to the Minor finding.
