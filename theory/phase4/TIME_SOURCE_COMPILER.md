# Complete EEE source: exact time-operator compilation

Status: local source compiler validated; independent GR PDE evolution remains
NOT_RUN. This result does not satisfy P4.5.

`src/p4_time_source.py` evaluates every assignment of the immutable complete
regularized source over the exact algebraic frequency localization used by
the approved source-denominator proof. At each specified rational exterior
radius, each of its four value/radial-derivative basis coefficients has form

    sum c_pq(r) u^p v^q / [u^a v^b (u+v)^c].

No bare-source substitution or radial/frequency series is used. The six
free regulator constants have their original zero values. The nonzero
common angular factor KK*JS000 is restored separately using exact Wigner
symbols; it has not been discarded as a physical normalization.

For Fourier convention exp(-i omega t), this term becomes

    c_pq(r) i^(p+q-a-b-c)
       I_out^c[(d_t^(p-a) X1)(d_t^(q-b) X2)],

where I denotes the retarded primitive with its constant fixed at the past
endpoint. A negative parent derivative order denotes its retarded primitive.
Every resulting time coefficient is checked exactly real. This equality is
algebraic on nonsoft frequencies. In the upper Laplace tube the primitives
are convergent causal operators; their extension to physical histories must
retain these fixed constants and the actual charge/memory conditions.

Local derivatives preserve support. Parent primitives and the primitive of
the product only add nonnegative lags. Hence the compiled source itself
preserves the retarded Volterra cone. Its transform is analytic for positive
input imaginary parts, with polynomial frequency and inverse-height bounds:
there are no introduced poles other than the audited soft factors. This
statement is about the local source in its common spacetime clock, not a
uniform Bondi-time advance or a replacement for the null-infinity proof.

The raw validation covers all three cyclic angular orderings, three radii
2.125,3,5, and three independent frequency pairs (27 comparisons). It
compares the real time-operator symbol with the original full-source RPN
evaluator at 90 decimal digits and arbitrary independent parent values and
radial derivatives. Positive imaginary-frequency exponentials decay in the
past, so their primitive symbols also follow directly from ordinary time
integrals. These manufactured local fields are not claimed to be a new GR
packet experiment. Exact coefficients, actual comparison values and errors,
source/compiler hashes and execution time are archived in
`data/raw/p4/time_source_validation.json` and its log.

The following work remains necessary: evaluate the retarded operators on
fields produced by an independent hyperbolic evolution, impose incoming
physical news and no independent quadratic incoming data, evolve the full
second-order equation, and extract physical news with all regularization
corrections under matched finite-boundary conventions. Two finite-packet
cases, their convergence/boundary errors and absorption contractions still
require actual execution. Neither a symbol test nor an inverse transform
of frequency-domain output can replace that evidence.
