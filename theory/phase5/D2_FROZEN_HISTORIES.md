# Frozen exact D2 histories and independent confirmation contract

The registered selection gives history A at(0,0) and history B at
(pi/2048,y*). The exact y* is the unique root of the **actual** full-GR
F(pi/2048,y)-F(0,0)=0 in the certified lifted interval. It is not the root
of a fitted or midpoint phase polynomial. The precise frozen definition,
evidence hashes and exact dyadic isolation radius are in
`configs/p5_D2_frozen_histories.yaml`.

The existing coefficient/IFT certificates prove existence and uniqueness
throughout the path, preserving the complete physical source, all cyclics,
repeats and spectral leakage. The input invariant certificate separates
all phase pairs modulo2pi, so the nonzero first-phase displacement excludes
O(3)/time-translation equivalence in the original fixed Bondi frame. Energy
and A2 are exactly unchanged; A3 equality is at cubic order only.

The numerical phase seed is approximately -0.0003995865170, with a rigorous
phase-radius uncertainty approximately0.001565281243. This is large relative
to the displacement and must not be discarded. Both its uncertainty and
the first-phase floating rounding error are saved. The same-coefficient
absorption difference of the simulation seed is bounded by2.010e-8,
below the original1.4e-7 absolute scale. That fact is not a proof that the
rounded simulation input is the exact equal-A3 root.

Independent waveform evidence must propagate both phase uncertainties,
including all parent-reference and reference-reference interactions. The
exact phase support derived in D2_REGULAR_CURVE_AND_OUTPUT.md permits

    delta N42 = (exp(-ih)-1)V1 + (exp(i(y*-h))-1)V2,

with all terms retained. V1 has the two fixed-parent/first-reference
interactions; V2 is the two-reference interaction. A fixed physical test
waveform may prove a mode L2 lower bound by Cauchy--Schwarz, but its
actual GR pairings, full-frequency leakage and absolute errors must be
computed. Nominally different carrier bands do not make V2 zero.

The original three-axis A07 PDE adapter is not a six-component D2 solver.
A complete output adapter or independent full-source packet contraction
must be validated before P5.7 can pass. Pointwise B(2,4,4)/B(4,4,4)
preflight evaluations test that required operators run; they are not packet
waveforms, absorption confirmation or gate acceptance.
