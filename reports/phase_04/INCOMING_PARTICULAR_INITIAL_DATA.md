# Finite incoming particular hierarchy and unresolved tiny soft moments

This component constructs a FINITE incoming asymptotic initial particular solution from the complete published Einstein-source coefficients. It is neither a bulk PDE source replacement nor a certificate of exact full-GR retarded corner/precursor data. P4.5 remains NOT_RUN.

Let the parent primitive coefficients be F_n(v), F_0=chi. All parent time jets are generated from the same prescribed chi and exact finite radial recurrence; no free auxiliary fields are added. The actual complete source coefficients through the requested incoming order are compiled by p4_incoming_source_series.py. The exported rational CSV includes authenticated order, angular labels and pinned vendor hash; p4_incoming_initial_source.jl checks them and restores the physical angular factor exactly once. All548/693/693 order4 terms are retained.

For source coefficients S_(n+1)=c0_n+P_n, the initializer solves

    Q'=B_output Q-diag(1/(2n))*(c0+P),  P'=c1,
    Q0=0, Q=P=0 in the true past.

The parent samples retain their own causal primitive tails. The combined constant block matrix is nilpotent. After the compact input, the compiler supplies the full remaining polynomial local forcing; exact finite polynomial recursion continues Q and P. Ending local forcing does not reset P. For the order4 zero-carrier224 test all548 terms individually vanish late by their derivative degree (saved exact degree audit); its accumulated P1 and resulting late Q remain nonzero. A separate manufactured nonzero late forcing checks that nonzero supplied polynomials are retained.

The leading exact polynomial is the finite Legendre F_l(v/r), with F_l(2)=0, F_l'(2)=M/2 and A=-2M. The field evaluator uses its factorization around z=v/r=2 to retain the q log q term and a finite regular remainder Z=W-A log(q/qR), including its exact q=0 limit. Lower polynomial coefficients and the counter contribution to Phi are retained. The coefficient correction from representing the proved leading recurrence canonically is reported as leading_roundoff_defect. It is a coefficient diagnostic, NOT a propagated field/initial-corner error bound.

Tests:29 causal/forcing/polynomial/tiny-q/derivative assertions and21 full-source/jet/provenance/angular/memory assertions pass. The source-memory manufacture independently compares the actual source ODE against70-digit compact INPUT flux quadrature, yielding M=.0007440476190197634996… for ell2+2->4, zero carriers, A=1,width2,m=0. This is a strong input/source check but not an independent nonlinear scattering benchmark. Failed startup, wrong late-forcing test assumption and zero-past/metadata RED logs are preserved. Prototype source CSVs are retained with their original hashes under incoming_initial_source_prototype_v1.

## Actual registered-input diagnosis

Twelve finite INITIAL probes were executed: six cyclic parent pairs from the registered T2/T1 physical inputs, steps .1 and .05. This is not a nonlinear residue or evolved quadratic packet. The full high-precision compact input-memory reference is independent of the source ODE and already preserved in packet_input_memory.json.

Maximum absolute source-memory discrepancy is1.37062e-17; the .05 maximum is1.25106e-17. Several actual moments are1e-18. At T2ref3,h=.05 the source ODE gives approximately -2.23460e-18-8.00656e-18i whereas the independent input identity gives -1.69533e-18 real. Refinement does not reliably reduce this cancellation/roundoff floor. These tiny moments are **UNRESOLVED**. They are not set to zero, fitted or counted as physical validation. The maximum1600-cell radial integration constraint diagnostic is1.6058e-9, an empirical discretization diagnostic only.

The initializer must not be admitted to physical quadratic production merely because its software tests pass. Next: use the exact source identity

    P(D1,D2)-c D1^2 D2^2=(D1+D2) L(D1,D2)

to compute its leading causal output primitive as the physical flux primitive plus the known local term. Evaluate the compact input flux with higher precision before converting finite fields to the evolution arithmetic. Compare that representation against the full local source and both time steps. This uses a proved identity and prescribed inputs; it does not fit an outgoing response or loosen a physical constraint. Preserve current failed moments and separately quantify all remaining initial-order/corner/precursor errors.

The probe currently writes its fixed output files. Replay it only in a disposable checkout with the existing probe outputs moved to a preserved archive; do not overwrite the original evidence. The production worker pattern with an explicit output path and terminal resource capture remains to be applied before further physical runs.

Independent review: INCOMING_PARTICULAR_INDEPENDENT_REVIEW.md and response. Minor numerical representation distinction: sample() uses unprojected late_delta while the late field() uses canonical absolute_Q. The reported coefficient defect does not propagate the difference to a field norm. Exact leading primitive identities for all three complete sources were additionally verified and saved under data/raw/p4/incoming_primitive_identity; high-precision integration remains next work.

Final progress regression: Python92/92, wall218.219s, childmaxRSS256964KiB; twelve Julia component commands865/865 assertions. Logs/resources are incoming_initial_full_python_suite.* and incoming_initial_julia_regression.json plus its per-command logs. These verify software/components, not outstanding physical gates. All508 approved baseline SHA256 entries remain unchanged.
