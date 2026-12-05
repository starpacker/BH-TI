# Registered real-frequency packet endpoint controls

The published solver's `rmin` is an exponent: its linear horizon initial
radius is `2+10^(-rmin)`. The EEE default `quad_rmin=3` starts the source
integral at `2+10^(-3)`. These are separate numerical approximations.
Neither the existing outer-radius study nor the ODE-tolerance study
isolates them. The new table is registered before any of these source
evaluations. All old tables, compact inputs and grids remain frozen.

Use both registered development packets, with the already committed
`fd_grid_{case}_n9.csv` complete cyclic quadratures and
`fd_child_grid_{case}_n9.csv` nine complex mixed-child coefficients.
The existing medium reference has horizon exponent 5 and source exponent
3. `source4` and `source5` change only the source cutoff to exponents 4
and 5. `linear6` changes only the linear initial radius to exponent 6.
Rmax=4000, ODE and source tolerances=1e-10, QuadGK order=8, the 9-point
Hermite rule and its 1024-point full compact-input transforms are fixed.
`quad_order` refers to QuadGK, not asymptotic extraction order.

Execute three profiles times two packets times two operations: twelve
jobs. The complete published EEE source, all three cyclic terms, signed
channels, and mixed-news=2B normalization are retained. In every profile
the source exponent must not exceed the horizon exponent; otherwise the
source evaluation would require extrapolating below the linear solution's
initial point. The same linear initial radius is used for parent, output
and contracted reflection factors.

Archive all scientific inputs, commands, runtime vendor attestation and
resources, use exclusive attempt prefixes and require complete numerical
histories. Compare absolute complex changes of individual weighted
channels and all nine child coefficients, as well as the signed real
cubic contraction. Cancellation at T1 must not turn a relative change of
a tiny contraction into a universal waveform accuracy assertion.

These are numerical error estimates, not interval bounds on the omitted
horizon integral or all endpoint errors. Smaller cutoffs can worsen
Float64 cancellation. Preserve such outcomes and include them in the
error ledger. No new physical prior, residue target, held-out evaluation,
frequency contour, or acceptance threshold is introduced.
