# Actual l=2 parent denominator exclusion

This linear statement does not establish source holomorphy or nonzero overlap.
It addresses the one lower-half-plane parent denominator not excluded by
positive-energy arguments at the selected a=1/4 and q4.

The actual l=2 potential, M=1, is

    U2=V2/f=56/[3(2r+3)^2]+4/(3r^2)+2/r^3.

The executable `src/p3_v9_parent_certificate.py` applies the same validated
Cauchy Taylor integrator and residual Volterra bound as `JOST_NOTE.md`, with
this potential. It evaluates the full square enclosing the certified q4 disk,
shifted by −1/4, rather than replacing q4 by its approximate center. The domain
is .50<Re z<.62, −.11<Im z<−.08. Its outgoing construction is the continuation
from positive real frequencies along r=3+it. There Im(z dx/dt)>.39, so the
outgoing backward Volterra construction and its forced residual bounds hold.
The code uses the safe lower bound |z|>.50 in the Volterra kernel.

For the horizon Frobenius recurrence the polynomial coefficients are

    A=u(u+2)^2(2u+7)^2,
    B=[2(u+2)−2iz(u+2)^3](2u+7)^2,
    C=−24(u+2)^3−24(u+2)^2−36(u+2)−18.

The unknown c_n has denominator 196n(n−4iz). At N=160, R=1/4 the executed
recurrence majorant is <90.502 while its denominator lower bound is >195.54.
Hence the convergent horizon tail is enclosed by the same induction and
differentiated geometric series as in `JOST_NOTE.md`.

For a finite outgoing polynomial P=sum a_n/r^n, order50, form its full exact
residual H=fP''+2P'/r²+2izP'−U2P. In t=1/r its denominator is (2+3t)^2.
Since |2+3/r|>=2 on r=3+iτ, the residual integral is bounded by

    JE <= (1/4) sum_{k>=2}|Hnumerator_k| T^(1−k)/(k−1).

The code retains interval coefficients even when they cancel symbolically;
their radii are included. The common safe bound JV<=20/T+1/T² applies to
this smaller potential. The weighted initial error is the sum of the
Volterra value/derivative tails plus all coordinate rounding radii.

Each exact dyadic ODE step uses an analytic disk of at most half the pole
distance. The Cauchy remainder is exp(MR)||y|| (h/R)^51/(1−h/R). External
errors propagate by the actual weighted complex logarithmic norm of the
straight segment, with its diagonal real part enclosed over a rectangle.
This keeps damping but makes no unjustified norm contraction assumption.
Every midpoint reset is charged. The final determinant is

    D2=n pF−pH m+2iz n m = 2iz A_in,2(z).

The executed certificate `data/raw/p3/v9/parent_certificate.json` encloses

    D2(q4−1/4)=−.69749012141466317761−.25508029638577315119 i,
    |D2(q4−1/4)| > .74266979679753737535.

Thus the parent denominator is nonzero throughout the complete certified
square. At a=±1/4 on the real axis conserved flux gives
|A_in,2|²−|A_out,2|²=1, excluding both real parent/output denominators.
The remaining variable mirrored denominators A_in,2(1/4−q4) and
A_in,4(−q4) lie in the upper half-plane and cannot vanish by the nonreal
self-adjoint eigenvalue argument in `JOST_NOTE.md`.

This proves there is a common open neighborhood of q4 on which every
explicit feedback denominator is nonzero. It does not exclude singularities
of the continued source integral. It also does not certify absence of all
other resonances on a large real-to-complex corridor.

Reproduce with `PYTHONPATH=/tmp/bhti-v9-python python
src/p3_v9_parent_certificate.py`. Tests additionally recompute the determinant
from the distinct T=100 residual endpoint and check interval overlap.

The `--five` mode additionally certifies a=.21,.23,.25,.27,.29 on a full
radius10^−22 frequency box, larger than the common local reconstruction
disk. `src/p3_v9_local_domain.py` executes the larger l=4 Rouché comparison
and checks its inclusion in the reflection-factor neighborhood. These
certificates do not evaluate the nonlinear prediction at the held-out a
values.
