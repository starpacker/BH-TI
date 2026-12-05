# Field-parallel evaluation and further physical packet controls

The completed serial coarse/medium candidates and FD5/9/13 references are
preserved at b2cee1ec8c1086750b3a068513a43fd0d3ab4ce1. The original coupled
profile CSV and all physical inputs remain unchanged. Source, normalization,
frozen predictions and PROJECT.md thresholds are unchanged.

The serial fine runs cost about .07 seconds per step over roughly48900
steps. A meaningful next joint half-step refinement would cost approximately
four times more; the remaining initial/boundary/time controls are also needed.
Parallel execution distributes independent field columns and source channels
across six Julia CPU threads, with barriers between parent recovery, source
evaluation, child updates, and accepted ghost reconstruction. It preserves
each column's arithmetic order. Manufactured forcing callbacks use their
original serial scratch buffers. No parallel reduction changes a physical
contraction or source sum.

The deliberately nonzero two-domain operator fixture compares serial/parallel
state arrays and all four output streams, including causal histories and
diagnostics, bit for bit. Its constructed initial fields are not registered
retarded GR packet data; this is a concurrency test, not P4.5 validation.
Four- and six-thread checks precede the registered physical control.

configs/p4_coupled_parallel_profiles.csv freezes the following new runs before
execution, without altering the original serial profile file:

- threaded_medium: same complete physical T2 medium case at six threads,
  to compare real waveforms and contractions against the preserved serial
  medium output and measure actual runtime; not a resolution comparison.
- refined64: a genuine next joint refinement, dr=.0625, Ne12800, dt=.0125,
  for both original packets. No cached fields or responses are reused.
- parallel initial order4/5, margin60, primitive half, extended time, half
  time-step, inner1.25 and outer400 controls: the original physical control
  geometries and inputs, evaluated with the same field-parallel kernel.

The physical control must confirm field/output agreement before parallel
results qualify for the error ledger. If threading changes a numerical answer,
retain the failure and diagnose it. Observed coarse underresolution is not
removed from the hierarchy. If the finest two resolved coefficients fail1%,
continue meaningful refinement; the packet agreement threshold remains2%
and combined errors, with the original absolute rule for near-zero controls.

The native worker checks the actual thread count, and the launcher records
it along with the immutable extra profile table and complete source versions.
The analyzer authenticates either the original serial contract or this extra
registered parallel contract, including its full accepted time window. The
shared content-addressed archive is published atomically under concurrency.
No physical gate follows from thread equivalence or a speed measurement.
