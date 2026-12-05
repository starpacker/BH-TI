# D2 analytical reduction review

Scope: the new Phase5 proof note
`theory/phase5/D2_REGULAR_CURVE_AND_OUTPUT.md`, its executable symbolic audit,
and the registered physical input inventory. This is an interim mathematical
review, not the Phase6 audit or an award of a Phase5 gate.

Reviewed base: `ad241eb7b4b6607fbe12f18885d04dffb26731af`.
Independent read-only reviewer: `/root/p5_d2_theory_review`.
No GR execution, physical input changes or threshold changes were involved.

The reviewer found no critical or important mathematical issue. The signed
Wigner transfer in all three cyclic terms, the AH2-to-D2 coefficient
normalization, discrete grid Parseval, the quantitative continuation
rectangle, the full second-order output magnetic inventory and the
Cauchy--Schwarz waveform lower test were independently checked. The added
root-rounding bound and correlated common-coefficient difference bound
were also checked.

Two minor issues were corrected before this checkpoint:

1. The initial audit reduced powers modulo16 before checking for aliasing,
   making one assertion tautological. It now retains integer powers before
   the alias check. The separate symbolic constant-term Parseval computation
   was correct in both versions.
2. The physical test-waveform bound now explicitly requires a strictly
   positive norm upper bound Q, excluding division by zero.

Both symbolic executions passed20 checks. Results are
`data/raw/p5/D2/theory_reduction_audit_v1.json` and `_v2.json`.
The first result is retained. Its executed script and proof text are
archived by SHA256 in `data/raw/p5/D2/theory_reduction_versions/`;
the old proof was reconstructed byte-for-byte after the additional
analytical section was written and checked against its recorded SHA.
The v2 record binds the current script and proof. Supporting symbolic checks
are bookkeeping evidence, not independent evidence for a nonzero GR response.

Reproduce the preferred audit in a fresh output file:

```bash
cd /liuyutian/BH_TI/repo
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 \
  python3 src/p5_d2_theory_audit.py --out /tmp/p5_d2_theory_audit.json
```

The strongest remaining objection is substantive: the exact compact AH2
coefficient is not yet rigorously separated from zero, and the other physical
cross-sector coefficients are not yet enclosed. Hence no registered first
certified grid point, validated finite step, frozen equal-A3 history pair or
resolved physical outgoing difference follows yet. P5.7 remains PENDING.

The useful positive result is an exact route for reusing a completed AH2
coefficient certificate: f2=G_H/sqrt(7) and the grid identity then force a
regular point somewhere on the original grid, without weakening any physical
constraint or assuming the cross terms vanish. Subsequent point selection,
finite-step certification and waveform verification remain mandatory.
