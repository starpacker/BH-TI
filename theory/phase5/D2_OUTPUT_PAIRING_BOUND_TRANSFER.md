# Source-majorant transfer for a fixed physical output test

Status: independently reviewed with no Critical/Important findings. The
original source proof derives 2B before the external reflection factor; the
transfer retains all original physical/source hypotheses. The initial global numerical bounds
were too broad; later single-output refinements and the independent main-core
certificate now resolve the fixed physical projection. No full-waveform
uncertainty gate is awarded by this transfer alone.

For one actual output channel k, the approved physical kernel convention
writes C_k=-(-1)^m R_k B_k. The full source-overlap representation bounds
B_k directly by the canonical normalized target field times the full parent
source and its physical prefactor. The reflected-reference factor R_k is
external to that overlap. The positive source polynomial used in
p5_d2_cross_coefficient_bounds.polynomial contains no reflection factor:
its derivation replaces the external real-frequency |R_k| by at most1.
Consequently the same R-independent overlap bound applies to B_k directly.
This conclusion must be checked at that derivation stage; it does NOT
follow by dividing a measured bound on C_k by a possibly small reflection.

The polynomial sums three nonnegative channel majorants. Retaining the sum
is therefore conservative for its target output channel. The complete
published source, regular KS identities, physical news normalization,
zero-past primitive/filter operators and real-frequency bounds17/29 remain
unchanged. No inverse-response norm assumption is introduced.

For the fixed complex test coefficient q with real-pair norm1,

    H = integral conj(q(t)) B(n1,n2)(t) dt
      = integral B(w1,w2) Jhat1(w1) Jhat2(w2)
          conj(qhat(w1+w2)) dw1 dw2/(2pi)^2.

The real/even compact envelope makes its conjugate spectrum exactly the
negative-carrier input spectrum at w3=-w1-w2. The old Gamma majorant routine
uses the additional factor1/(4pi), so a verified output transfer yields
`|H| <= 4pi * old_majorant(physical parent carriers,negative q carrier)`.
All soft and noncompact frequencies are included by the old exact positive
convolution and derivative-envelope far bound. These bounds may be too
large; numerical failure to establish separation is retained, never fixed
by setting a cross interaction or tail to zero.

The actual cases are V1b=(ell2,-.35;ell4,.50;test ell4,-.35) with magnetic
labels(-2,4,-2), and V2=(ell4,.50;ell4,-.64;test ell4,-.35) with labels
(4,-2,-2). Their positive-polynomial diagnostics are stored separately
from the actual native main-projection data. Their transfer status and
numerical usefulness must be assessed before a total waveform lower bound
can be asserted.
