# Response to the distinct packet FD component review

Both important launcher findings are fixed in one pass, with new failing-first
tests. The runtime environment now explicitly pins BHN_ROOT to the archived
vendored tree and records the relevant settings. The native worker rejects a
foreign override before loading QFactor, verifies the actual full SourceEEE
pin and prints the selected source path/hash. A real isolated foreign-vendor
invocation exits1 with the expected rejection; it executes no scattering.

Content-addressed archives now write and fsync a private temporary file before
an atomic no-clobber link, remove the temporary name and verify the winner's
complete bytes. Sixty-four concurrent publications across sixteen threads
all obtain the same complete file; a corrupt existing address is rejected
and never overwritten. All five FD launcher tests pass. Raw fix evidence is
under data/raw/p4/packet_fd_component_review/author_fix/.

The two T2 preclaim failures are preserved in fd_preclaim_failures_observation.json,
explicitly copied from observed terminal tool output rather than presented as
native execution logs. All archive bytes were valid at the later audit; that
does not deny a transient partial-publication race. Attempt1 native outputs
remain preserved. The running T1 environment was observed unset; that is not
a retroactive assertion about already terminal workers. New attempt2 runs
record and enforce actual vendor selection, without changing the numerical
method, source, frequency grids or physical normalization.

No re-review is requested for these fixes. The original bounded-band controls
and unsampled soft/spectral remainders remain scientific obligations. The
child-grid API prepares input weights; it is not an executed child scattering
reference. No coarse comparison, constant-kernel check or quadrature-level
agreement awards P4.5. The full production error ledger remains incomplete.
