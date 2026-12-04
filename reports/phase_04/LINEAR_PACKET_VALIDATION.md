# Independent physical linear packet carrier qualification

Status: actual independent time evolution with carrier comparisons and
empirical controls. No quadratic GR packet, whole-band waveform comparison,
or P4.5 acceptance is claimed. All original thresholds remain unchanged.

## Physical method and scope

The stage was registered in configs/validation.yaml at6ddd738 before any
physical run. It uses exactly the two previously registered compact news
inputs. Evolving chi, with master phi=chi_T and n=g_l chi_TT, preserves
zero DC and zero past constants. The independent KS characteristic/RK4
radial/time grid uses the actual Schwarzschild Zerilli potential. No
frequency-domain scattered waveform is fed into this evolution.

Incoming causal asymptotic primitives are integrated in advanced v=T+r.
An independently evolving outgoing finite asymptotic series supplies the
outer characteristic; ghost data use previously accepted history at the
correct outgoing u=T+r-2x. The leading G0/G0prime is recovered after all
incoming/finite-radius coefficients are removed. Physical output news is
g_l times the time derivative of the evolved G0prime, with no fitted
phase or amplitude. At the inner r=1.5 excision both characteristics leave
the domain; no arbitrary horizon input is imposed. These are finite
numerical approximations, tested by independent boundary/order variations.

Five distinct parents suffice: T1 slot2 and T2 slot1 are the exact same
prescribed linear history, explicitly aliased rather than counted as a
sixth independent run. Each has coarse/medium/fine plus six independent
controls, for45 terminal successful actual evolutions. Comparison uses the
actual signed complex R from the separately validated published linear
frequency solver; only the prescribed INPUT Fourier transform is used in
the carrier denominator.

## Actual fine carrier results

| Parent | l | omega | relative complex discrepancy | phase discrepancy (rad) |
|---|---:|---:|---:|---:|
| T2 slot1 |2| .25 |3.3614e-7|3.3255e-7|
| T2 slot2 |2| .35 |4.6512e-7|1.3458e-7|
| T2 slot3 |4| -.60 |1.0973e-5|1.5843e-7|
| T1 slot1 |2| .15 |1.3987e-6|1.3987e-6|
| T1 slot3 |4| -.40 |1.5382e-6|1.2890e-6|

The maximum medium/fine relative carrier change is3.3961e-4, below the
original one-percent condition. The coarse l4,-.60 discrepancy is1.1037e-2;
this underresolved coarse value is preserved, not advertised as a final
benchmark passing one percent. Fine and medium are separately evolved.

Across all parents the largest relative control changes are9.90e-6 for
R200->400,4.09e-10 for inner1.5->1.25,4.10e-4 for boundary order3->2,
1.41e-6 for order3->4,1.40e-13 for halving input primitive step, and
4.08e-8 for retarded stop400->640. The fine output differentiation/IBP
check differs by at most1.69e-9 relative, with endpoint terms retained.
Primitive tails and output-window DC are saved, not set to zero.

The per-carrier absolute empirical ledger adds spatial/time hierarchy,
outer/inner, asymptotic order, primitive, cutoff, differentiation, quadrature
and independent reference-variation terms without cancellation. The largest
relative sum is4.7032e-4. It is a descriptive empirical envelope, not an
interval or unconditional error bound. It does not relax the original
magnitude/phase thresholds. Raw mode energies are recorded but do not
constitute a complete independent horizon/energy-flux validation.

## Review, failures, reproducibility and remaining work

LINEAR_PACKET_INDEPENDENT_REVIEW.md checks the exact asymptotic recurrence,
characteristic stencils/clocks, causal history delays, complete45 source/
command/archive records, and physical extraction. Its important analysis
provenance admission finding and metadata width/g gap are fixed with four
adversarial RED/GREEN subcases; all four analysis tests pass. The pre-fix
analyzer and original independent review remain archived. See
LINEAR_PACKET_REVIEW_RESPONSE.md. Current full Python regression85/85;
new Julia boundary/history checks37/12 pass. Existing input588 and KS
local/manufactured38/10 evidence remains available separately.

Worker: src/jl/p4_linear_packet_run.jl; input/boundary/evolution modules in
src/jl/p4_{packet_profile,time_boundary,linear_packet,ks_evolution}.jl.
Each run records physical parameters, complete worker source/config/input
hashes, a terminal resource record, actual waveform and final radial state.
Exact source versions are archived; the initial launcher-docstring failure
is retained. The wrapper refuses overwriting any existing attempt.

Reproduction:

    python3 src/p4_linear_packet_jobs.py packet_T2_generic coarse 1
    PYTHONPATH=src python3 src/p4_linear_packet_analysis.py
    PYTHONPATH=src python3 src/p4_linear_packet_budget.py

Run the worker only in a fresh output tree or preserve existing attempts
first; inspect live/terminal state before resuming. Linear hierarchy and
control profiles are the registered ones, never nonlinear held-out cases.
Results: linear_packet_qualification.json, linear_packet_controls_batch.json,
results/benchmarks/linear_packet_carriers.json and all actual per-run logs.

Still required: whole-band waveform and complete quadratic source/news,
nonlinear incoming particular and mixed exterior sectors, retarded auxiliary
constraints, both physical quadratic packet comparisons and cubic energy
contraction, and complete production uncertainty/reproduction. The new
characteristic exterior equations and complete regular source coefficients
are implementation preparation, not execution of those requirements.
