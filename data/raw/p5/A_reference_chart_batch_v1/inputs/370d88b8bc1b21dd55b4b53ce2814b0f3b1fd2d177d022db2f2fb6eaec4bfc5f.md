# Numerical partition of the unchanged compact-source integral

The very loose parent-only diagonal complement bounds are retained in
data/raw/p5/A_compact_complements_v1. They prevent acceptance of the old
parent-core quadrature by itself. No physical constraint, input, selected
phase or scientific threshold is changed below.

At each existing coarse/medium/fine outer core B=6,7,8, choose a smooth
cutoff c_i in [0,1], equal to one for |tau_i|<=B-1 and zero for
|tau_i|>=B. Also choose d(omega) in [0,1], zero for |omega|<=.005 and
one for |omega|>=.01. These are integration weights, not modifications
of the physical compact inputs or their noncompact spectra. Define

    p12=c1 c2,
    p23=(1-c1)c2 c3 d(omega1),
    p31=c1(1-c2)c3 d(omega2).

Their sum S is nonnegative and is at most
c1c2+c1c3+c2c3-2c1c2c3<=1. The final polynomial is the probability of at
least two successes in three independent Bernoulli variables, or can be
checked at the vertices of the unit cube since it is multiaffine.

S=1 wherever two cutoffs equal one and the remaining d equals one. On
any pair inner core L=B-1, closure gives a missing-parent frequency at
least a-2L/width. The worst fine-level value is .03125 for A07 and
.0841666... for AH2, across XYZ/XXZ/YYZ. Thus it exceeds .01. Main parent
pair cores are already nonsoft. Therefore S=1 on the union U_L of all
three pair inner cores, and

    |Gamma-Gamma_S| <= int_(U_L complement) P product |chi_hat_i|.

The existing positive-source majorant applies unchanged. The bound must
use the INNER core7 at the fine level, not the prospective hard union8
bound. The code's explicit whole-cell missing-frequency test now uses
.01. For the union7 geometry this gives the same cells as the previous
.005 diagnostic, but it directly matches partition unity.

The saved main-chart native fields remain valid. Their numerical weights
must be multiplied by c1c2 before adding the other charts; adding charts
to the original unweighted parent rectangle would double count overlap.
All absolute errors are propagated before adding cyclic contributions
and before the final full-history combination.

All coordinate changes have absolute Jacobian one. Each reference chart
uses the full product of the three prescribed Packet spectra and the
same Legendre measure (B/width)^2 wi wj/(2pi)^2. No factor2 is introduced
by switching charts. With identical physical parent angular labels,

    C(omega2,omega1,omega3)=(C2,C1,C3)(omega1,omega2,omega3).

Canonical grids with omega2 centered at a or b and omega3 at -(a+b)
therefore suffice. XYZ uses center b for chart23 and a for chart31;
XXZ uses a twice; YYZ uses b twice. For chart31 swap the two parent
frequencies and the saved C1/C2 columns. Independently recompute physical
spectra and partition weights in each use. Every native tuple still
contains all three independently evaluated cyclic GR source channels.
Keep symmetry_factor=false. Apply full-history factors1,.5,.5 once.

Nodes with d=0 need no radial solve. Such rows must explicitly say that
the integration weight vanishes; they must never be labeled as measured
zero GR responses. The remaining complement, including all soft regions,
is still charged by the positive bound above.

A separate read-only mathematical investigation confirmed this algebra,
frequency geometry, exchange rule and cell-convolution indexing. It
identified the union8/inner7 mismatch and .005/.01 mismatch before any
supplemental GR production or gate acceptance. This is a scoped proof
check, not the final whole-campaign independent review.
