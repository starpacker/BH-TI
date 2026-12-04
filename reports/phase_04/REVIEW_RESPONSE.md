# Initial review response

Independent scoped review: INITIAL_INDEPENDENT_REVIEW.md; execution evidence under data/raw/p4/initial_independent_review/.

1. Linear false-PASS from forged recorded flux: repaired. Analyzer recomputes flux from actual R,T, checks initial horizon current, and recomputes physical R/T from raw Ain/Aout. Main production analysis now explicitly requires raw master-amplitude columns. The schema-free algebra fixture API is not used for gate evidence. Reproducing tests failed before the changes and pass afterward; raw data still meet all thresholds.
2. Nonlinear duplicate/mismatched/half-convention weakness: repaired. Duplicate or absent IDs, wrong sector/frequency, nonfinite diagnostics, wrong1/2 conversion or unresolved Wronskian are rejected. Actual benchmark rows pass unchanged.
3. Minor TD Green diagnostic check: repaired after initial review. TD rows require the exact preregistered ordered frequencies, finite Q and W diagnostic, and W error<=1e-6. Reproducing tests failed before addition and pass after. This threshold checks solver consistency; it does not convert one-grid stored TD references into convergence-certified finite-packet simulations.

Full tests and production analyzers rerun after repairs. No physical threshold, frozen prediction, held-out label or raw numerical data changed to accommodate a failure. Independent residue paths and finite-packet PDE remain outstanding.
