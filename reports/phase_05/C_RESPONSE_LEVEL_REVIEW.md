# Original P5.5 accepted after independent physical/error review

**P5.5 PASS. Scope: RESPONSE_LEVEL_NOT_GR.** This awards only the original
response-level gate. P5.8 and the full Phase5 target remain pending.

The independent reviewer checked all six registered deterministic packets,
including held-out C6, both widths, multiple angular modes and phases.
The scalar-Gaunt invariant and physical STF construction use the approved
response modification, with no subtraction of a measured projection to
force its contraction to zero. Actual Schwarzschild reflection comes from
the unchanged published Zerilli solver, with verified production-source,
Project/Manifest, native CSV, worker and reflection-grid provenance.

The continuum argument is the combination of `theory/BLINDNESS.tex`,
`theory/BLINDNESS_DOMAIN_V8.md` and
`theory/phase5/C_COMPACT_CONTINUUM.md`. Its fixed-frame and residual-gauge
restrictions remain. The response is not asserted to solve modified GR
equations or to belong to the stricter causal Schwarzschild inverse class.
No GR non-identifiability conclusion is inferred from this construction.

## Actual numerical acceptance

The complete v3 ledger replays exactly, and all56 ledger lineage hashes
match. The independent review also verifies the six actual reflection-grid
campaigns and their executed source archives. The original three levels,
boundary, horizon-regulator, independent midpoint interpolation, extended
time/frequency window and input Fourier controls are retained.

Across the six packets, physical-mode waveform signal / estimated error
ranges from about2.18e6 to2.72e7, exceeding10. The largest combined cubic
error estimate is4.665911e-10, below the frozen absolute scale1.4e-7.
Every full time contraction and every independent full signed-frequency
contraction is zero-consistent within that packet's estimated error and
smaller than the frozen threshold. Their mutual differences are also
within those errors.

| Packet | Full signed-frequency delta A3 | Time/frequency difference |
|---|---:|---:|
| C1 |7.47e-22|2.49e-21|
| C2 |-9.05e-22|7.12e-22|
| C3 |-4.55e-22|2.61e-21|
| C4 |5.62e-21|5.35e-21|
| C5 |-1.93e-21|1.17e-21|
| C6 |-6.12e-22|6.94e-21|

The reviewer independently repeats the complete noncircular signed
convolution for every packet, recovering each saved response spectrum.
Additional97-time-point reconstruction defects are at most1.69e-15;
signed-reality defects are at most1.40e-16.

The saved three `cyclic_integrals` per packet describe **one selected
angular triad**, not every angular triad in that packet. The complete
packet test is supplied separately by the full signed convolution and
full time contraction. The selected-triad diagnostic is not substituted
for that complete test.

## What the uncertainty statement means

The original P5.5 permits conservative combined **estimated** errors.
The ledger combines positive absolute contributions before cancellation.
Compact-input soft/hard tail components are rigorous under the approved
physical passivity hypotheses. In-band ODE, interpolation and sampling
components are empirical estimates; arithmetic uses its explicit
conditional operation-count model. These classifications remain part of
the acceptance. No strict total interval enclosure is claimed.

The full-derivative continuum identity controls the contraction's omitted
time endpoints. A finite time window suffices for a nonzero waveform
lower test; it is not used to assert that all late-time news vanishes.

Historical raw `gate_PASS=false` and v3 `formal_P5_5_gate_awarded=false`
remain unchanged: they correctly describe their pre-review status.
Acceptance is recorded separately in `gates.json` and
`data/raw/p5/C_gate_review_v1/certificate.json`. The latter includes a fresh
exact ledger replay, all56 hash checks and each full-packet time/frequency
acceptance comparison. The independent reviewer was
`/root/p5_interval_kernel_review`; no implementation was delegated.

Replay without changing any historical data:

```bash
mkdir /tmp/C-gate-review-replay-new
cp data/raw/p5/C_gate_review_v1/executed_audit.py /tmp/C-gate-review-replay-new/
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python /tmp/C-gate-review-replay-new/executed_audit.py
```

Use an absent output directory. The audit writes a new review-result JSON;
its original certificate, input datasets, raw results and historical
scientific flags are preserved.
