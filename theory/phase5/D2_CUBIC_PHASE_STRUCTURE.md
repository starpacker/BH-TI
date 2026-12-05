# Exact D2 phase structure, with all cross-triad terms retained

Status: signed-mode inventory/structural identity, not measured GR coefficients or an equal-absorption witness.

The registered real incident history has six nominal components and their six reality partners. Parents have ell2,m=2,2,1,1 and no variable phase. The two references have ell4,m=-4,-2 and phases Phi1,Phi2; their partners carry opposite phases and the exact tensor-reality sign. Every component is the specified compact-time pulse, not a delta-frequency tone.

A3[J]=Gamma3[J,J,J]/6, where Gamma3 is the full symmetric physical trilinear contraction. In an unordered signed-component triple its weight is the product of the reality signs divided by the factorials of repeated component counts. The exact angular magnetic closure and actual Wigner3j selection leave30 unordered triples. The executable inventory retains all of them, including every repeated component and every nonzero nominal frequency mismatch. Listed3j values are angular-selection diagnostics; actual physical source coefficients already contain their angular factors and must not be multiplied by these again.

The phase-dependent angular patterns are:

- Two m=2 parents plus the m=-4 reference: exponent Phi1, and conjugates. Includes both repeated-parent terms.
- Two m=1 parents plus the m=-2 reference: exponent Phi2, and conjugates. Includes both repeated-parent terms.
- The m=-4 reference, the m=+2 partner of the second reference, and an m=2 parent: exponent Phi1-Phi2, and conjugates. These are actual cross-triad terms.
- The m=-4 reference and two copies of the second reference's m=+2 partner: exponent Phi1-2Phi2, and conjugates. This includes the reference-reference Einstein source, not only2x2->4 source.

Parent-only allowed triples supply a phase-independent real constant c0. Therefore, exactly,

A3(Phi1,Phi2)=c0+2Re[f1 exp(iPhi1)+f2 exp(iPhi2)
 +f12 exp(i(Phi1-Phi2))+f122 exp(i(Phi1-2Phi2))].

Every f is the corresponding COMPLETE finite-band Einstein-source contraction, with all cyclic feedbacks, continuum frequency convolution and absolute uncertainties. This expression specifies phase powers and multiplicity only. No coefficient is assumed nonzero, fitted to an intended curve, borrowed from a synthetic response or inferred from a target identity.

The nominal frequency sums of the cross terms are not0. They cannot be set to zero: the incident histories are compact in time and have noncompact Fourier tails. Their actual coefficients must be evaluated or bounded. This exact phase inventory holds including those tails; leakage changes the coefficients but cannot create additional phase powers.

The same c0 appears for both compared histories and cancels algebraically in their A3 difference. If this identity is used to avoid an unnecessary common-background computation, that cancellation must be explicit and no fabricated total A3 value may be reported. It is not permission to drop any phase-dependent cross coefficient or to neglect independent source errors.

The prescribed regular-point search, exact/validated equal-A3 curve, committed selected histories, high-resolution confirmation and resolved second-order physical waveform difference are still required. The independent input-invariant certificate supplies non-symmetry only after actual distinct phase histories are chosen.

Reproduction:

PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 src/p5_two_phase_structure.py --out data/raw/p5/D2/cubic_magnetic_inventory.json
