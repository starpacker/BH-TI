# Executed packet endpoint controls

All twelve preregistered jobs completed with return code0, and their full
scientific maps, frozen grids, native vendor attestations,81 numerical
nodes and saved contractions/coefficients passed admission. Preregistration
is25647898f95130e30e9ae9b7b3a005dec5526f38. Reproduce analysis with
`data/raw/p4/packet_endpoint_batch/analyze.py`; comparison.json records
absolute complex channel/coefficient changes and all signed contractions.
Native resource records and the batch resources.json contain actual costs.

The medium baseline uses linear exponent5/source exponent3. Source4/5
vary only the source cutoff; linear6 varies only the linear initial
radius. All use n9, R4000, tolerances1e-10 and QuadGK order8. `rmin` is an
exponent, not radius5. No extrapolation below the initialized linear field
is permitted.

| Case | Control | Gamma3 | Sum absolute weighted-channel changes /4pi | Largest relative complex child change |
|---|---|---:|---:|---:|
| T2 | source4 | 1.399534520621e-4 | 7.78514e-9 | 8.53212e-6 |
| T2 | source5 | 1.399426048113e-4 | 1.36279e-8 | 4.28770e-5 |
| T2 | linear6 | 1.399525699246e-4 | 4.08530e-10 | 1.39830e-6 |
| T1 | source4 | 3.681333651072e-6 | 3.06388e-9 | 1.98579e-5 |
| T1 | source5 | 3.683186945507e-6 | 3.99819e-9 | 1.79622e-5 |
| T1 | linear6 | 3.681929200706e-6 | 1.16195e-10 | 1.12127e-6 |

The fourth column propagates absolute complex changes before cyclic
cancellation; it is more conservative than using the Gamma difference
alone. The child column compares all nine signed absolute-clock complex
coefficients with the old n9 medium result. Individual absolute changes
are retained in the machine-readable record. The finer source cutoff is
not monotonically more accurate in Float64, so neither source5 nor linear6
is silently substituted as an exact answer.

These are empirical endpoint sensitivities, not rigorous bounds on the
omitted horizon interval. All outputs keep the full published source,
actual signed parent/output/reflection solves, physical news normalization
and complete cyclic assembly. No source term, memory mode or physical
constraint was removed.

The distinct independent review found no Critical/Important/Minor issue.
It exercised40 native forwarding assertions,9 option tests,4 Python
tests, actual completed records, portable replay, negative admission
fixtures and backward compatibility. That software result is not a
physical gate award; the endpoint variations join the full error ledger.
