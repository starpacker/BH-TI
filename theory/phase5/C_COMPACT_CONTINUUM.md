# Compact-input continuum blindness (RESPONSE_LEVEL_NOT_GR)

This applies the approved theorem in theory/BLINDNESS.tex to the actual
six Phase5 compact-time incident packets. It is a statement about the
constructed response, not a new gravitational field equation or a member
of the strict Schwarzschild inverse class.

Each incident news component is the second derivative of a C-infinity
compact primitive. Thus J and J' are in L2, and Jhat(0)=0 exactly. The
physical real-axis Schwarzschild reflection obeys |R_l(omega)|≤1. The
reflected physical-news vector X=RJ therefore belongs to H1(R;W), with
W=W2 plus W4, and ||X||2≤||J||2, ||X'||2≤||J'||2. These assertions use
the actual physical reflection multiplier, not an interpolant at zero.

An H1 function on the line has a continuous representative vanishing at
both infinities. In finite-dimensional W, the same holds componentwise.
For the approved scalar-Gaunt symmetric trilinear form C and its STF lift Q,

    delta n2 = d_t Q(X,X) = 2 Q(X,X'),
    delta A3 = -1/(16pi) int <X,delta n2> dt
             = -1/(24pi) [C(X,X,X)]_-infinity^infinity = 0.

The finite angular addition theorem gives
||Q(U,V)||2≤sqrt(14/(4pi))||U||2||V||2. Sobolev embedding then implies
delta n2 is L2 and its integrated memory is zero. The same bound controls
the endpoint primitive on finite numerical windows. The full signed
cyclic difference is proportional to

    -i(omega1+omega2+omega3) C_angular R1 R2 R3 = 0

on every closed signed frequency triple, including nonresonant tails of
the compact inputs. The numerical tests independently evaluate all three
terms, time contraction, and a nonzero physical-mode change. They do not
infer continuum zero from an FFT period or from a measured subtraction.

Nonzero waveform significance uses a finite observed time interval; its
L2 norm is a lower test for a nonzero full continuum response. Rigorous
input tails, conditional arithmetic, and empirical in-band errors are
listed separately in results/phase05/C_absolute_ledger_v3.json. Review of
that numerical error model remains required before the formal gate.
