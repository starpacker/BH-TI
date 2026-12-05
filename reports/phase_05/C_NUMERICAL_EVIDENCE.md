# Experiment C numerical evidence — interim

All six registered compact-time packets satisfy the numerical tests in the preferred v3 error ledger. Formal P5.5 acceptance remains pending independent error/precision review. Every result is RESPONSE_LEVEL_NOT_GR.

|Packet|Physical-mode change L2|Estimated absolute waveform error|Estimated cubic error|
|---|---:|---:|---:|
|C1|0.0166074582|6.06e-09|1.84e-10|
|C2|0.0128306158|4.72e-10|1.69e-11|
|C3|0.0220235922|4.39e-09|1.29e-10|
|C4|0.0205906895|6.71e-09|3.54e-10|
|C5|0.0275628292|7.31e-09|2.23e-10|
|C6|0.0191376615|8.79e-09|4.67e-10|

Measured cubic changes have magnitude at most 7.55e-21, consistent with the positive estimated error sums and below the unchanged 1.4e-7 absolute threshold. The waveform signal exceeds ten times estimated error on every packet. These are estimated numerical conclusions, not rigorous total-error enclosures.

Actual Schwarzschild even-parity radial solutions were computed on the complete three positive lattices through omega=1.5, as well as independent midpoints, R=8000 boundary and the horizon control. All real negative partners include (-1)^m. Zero frequency is treated by exact input DC cancellation and a separately bounded soft strip; no radiative division at omega=0 is performed.

The time calculation uses explicit inverse quadrature on a nonperiodic observed window and STF angular integration. The independent frequency calculation retains the full non-circular output convolution. Time-window extension doubles the window and halves the frequency step. Eight profiles and six packets give 48 actual evaluations.

Input soft/hard spectral errors have an Arb continuum component based on physical passivity and exact input H1/Sobolev bounds. In-band resolution, interpolation, endpoint and input-quadrature changes are empirical. Arithmetic uses a stated conditional operation-count model. Earlier ledgers v1/v2 and exact source versions remain available, with their supersession explained in C_error_ledger_source_binding.json.

The response modification is not a GR solution or a demonstrated member of the strict causal Schwarzschild inverse class. This experiment does not prove physical nonresonant GR information loss. D1 and D2 remain separate, incomplete physical requirements.
