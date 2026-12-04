# Phase 2 revised technical report — complete published Einstein source

Date: 2026-12-04. Scope: Phase 2 revision only; PROJECT.md is unchanged. No Phase 3 theorem, broad production solver or nonlinear numerical-relativity experiment has been executed. Historical v1/v2 tags and approximate-source artifacts are retained.

## Scientific outcome

The published Bucciotti et al. scattering solver is running, and all three physical EEE cyclic coefficients have been computed for all four preregistered triads. The full cubic response is numerically supported as nonzero at T2–T4 under the declared conservative estimated uncertainty; T1 does not meet the >10u criterion. This supports the principal vacuum-GR nonzero-response conjecture on the tested domain, without proving a continuum theorem. The finite-band T2 mixed-contraction and remaining verification results are tabulated in the generated results and final verification section below.

The previous apparent positive result was based on an unsupported approximate source and remains UNVALIDATED_APPROXIMATE_SOURCE_PROBE. It is not used to satisfy a gate. Runtime installation is no longer an active blocker.

## Physical source and normalization

Immutable upstream commit: `5831ae75e20b31489ef2034c8bbb13a53c5d4a3d` of https://github.com/jredondoyuste/BlackHoleNonlinearities.jl . Complete MIT-licensed source and derivation notebooks are vendored. Scientific reference: https://arxiv.org/abs/2609.20934v2 . `literature/solver_provenance.md`, `upstream_manifest.json` and `external_sha256.json` provide provenance and hashes.

`theory/P2_NORMALIZATION.md` derives the physical crosswalk. The upstream source includes scattering regularization and corrected second-order metric/gauge extraction; its regular master is mapped directly to strain. For orthonormal real STF E modes n=−iω√2 A_strain, and for the symmetric no-factorial B(J,J), B=i(ω1+ω2)Q/(2√2 ω1ω2). The 1/2 is input exchange, not an extra perturbative factorial. Angular factors are already in Q. R=aout/ain, Ck=−(−1)^mk R(wk)B(wi,wj). All three channels are solved separately with their actual signed frequencies.

The old project's X master has scale X=Ψ_upstream/√2; DUALITY.tex now says so explicitly. Accepted Phase 1 physical tensor statements are retained. The signed-time derivative is −iω for both advanced and retarded time. Axial physical extraction is not inferred from the EEE calculation.

## Complex data and validation

Primary raw results: `data/raw/p2/v3/triads_R4000.csv`; complete processed values including Q, R, B, C1–C3, K, individual uncertainties and cancellation ratio: `results/p2_triads_v3.csv`. Original T1–T4 frequencies and labels remain unchanged in `configs/p2_preregister.yaml`; numerical validation is frozen separately in `configs/p2_v3_numerics.toml`.

Positive-output wrapper identity, all-signs-reversed reality, mixed-sign reality and exchange, physical STF normalization, Green-function rescaling and Wronskian checks have actual logs in `data/raw/p2/v3/`. The negative-output adaptation changes only wavelength spacing and tail-window widths to |ωout|. It retains signed frequencies in the source, waves, Green denominator and news factors.

The four published unequal-frequency complex reference values are reproduced well within 1%; amplitude and phase discrepancies are retained in `results/benchmarks/p2v3_complex.csv`. A further independent upstream time-domain complex reference at w=0.2997268776 is reproduced with relative complex discrepancy 1.2513503388e−5 and phase error −7.4391034913e−6 rad (`td_benchmark_exact.csv`). The upstream TD table is one-grid data with an extraction spread, not a new convergence-certified simulation by this project. This provenance is explicit and is not replaced by linear flux checks.

## Reliability and unsuccessful checks

`ERROR_BUDGET.md` details independent outer-radius, tolerance, adaptive mesh, quadrature, horizon, source-tail, matching, free-regularization, phase, normalization and benchmark checks. Every observed absolute complex change is charged to the corresponding cyclic error; uK=sum uCk. The external physical-reference uncertainty floor is applied to every channel. Near-zero output is separately explored and excluded from gate evidence because its boundary sensitivity is much worse.

The strongest cutoff sensitivity occurs at T3 when evaluating the source very close to the horizon; it is included rather than dismissed as convergence. T1's strong cancellation lowers its significance below ten under the complete budget. These are preserved negative outcomes.

An attempted forbidden BBB call returned nonzero numbers because the upstream generated OOO formula presupposes the allowed parity domain. Its notebook explicitly substitutes parity=−1 and uses the projector in its own tests; the bare Julia API does not check it. `bbb_control.csv` is therefore a preserved OUT_OF_DOMAIN_SOLVER_FAILURE, not a physical result. A local domain guard now rejects this use, with red/green test logs. BBB=0 for these even-l inputs is ANALYTIC_SELECTION_RULE_ZERO only. No independent forbidden-source numerical evolution or physical axial benchmark is claimed.

## Finite packet and inverse-problem feasibility

`src/jl/p2_packet.jl` evaluates the actual complete-GR response on a compact-frequency smooth T2 packet, with halfwidths 0.003,0.003,0.006 and conjugate angular/frequency modes for reality. The time profiles are Schwartz. Gauss orders 5,9,13 test convolution convergence. A direct strain-to-news mixed contraction is evaluated independently of the K conversion path and compared with the integrated cyclic kernel. Additional packet-specific solver variants control error transfer across the band. This is a narrow-band physical convolution, not nonlinear time evolution or a frozen-tone polynomial masquerading as a packet.

`theory/FEASIBILITY.md` replaces the old naive QNM dominance claim with a conditional oriented-retarded-pole candidate, explicit Jost denominator audit, shared mirrored poles, assumptions, analytic route and falsifiers. It explicitly leaves nonzero residue, holomorphy, bounds, relation to a real band and noise stability open for Phase 3. The only claim for P2.3 is that this is a concrete Schwarzschild-specific candidate worth testing, not an established inverse theorem.

Derivative blindness remains the accepted exact response-level identity on smooth decaying tensors. Its label is RESPONSE_LEVEL_NOT_GR, with units, memory, reality and causal-scattering limitations stated in FEASIBILITY.md. Phase 1 fixtures are software/algebra evidence only.

## Gate ledger and handoff

The synchronized gate ledger is `gates.json`; exact artifact paths are in `ARTIFACTS.md`. `REFEREE_RESPONSE.md` answers all eight revision tasks. Generated final values and resource/replay evidence are appended after verification. The GitHub checkpoint must be independently verified before P2.GH is reported PASS. New review tag: phase-02-review-v3, without moving earlier tags. Stop after publication; PI re-review is required before any Phase 3 work.

## Verified complex cyclic response (primary R=4000)

All quantities below use the physical STF-news convention defined above. Uncertainty is absolute complex-radius uncertainty.

| Triad | C1 | C2 | C3 | K | uK | \|K\|/uK | cancellation | phase(K), rad |
|---|---|---|---|---|---|---|---|---|
| T1 | -0.028672502+0.067114267i | -0.046373820+0.111944001i | 0.076522676-0.178949265i | 0.001476354+0.000109003i | 0.000307693 | 4.8112 | 0.003808 | 0.0736990 |
| T2 | -0.120660367+0.111445665i | -0.112445066+0.161363373i | 0.295387122-0.262824424i | 0.062281689+0.009984615i | 0.00061434 | 102.6743 | 0.083400 | 0.1589612 |
| T3 | -0.163192934+0.075631671i | -0.019345602+0.061876013i | 0.309642066+0.023520224i | 0.127103530+0.161027907i | 0.00783267 | 26.1912 | 0.369481 | 0.9025978 |
| T4 | -0.084064700+0.003976448i | -0.016439457+0.019943945i | 0.287238404-0.012126469i | 0.186734246+0.011793924i | 0.000567502 | 329.7019 | 0.470709 | 0.0630751 |

Individual cyclic uncertainties and all raw complex Q/R/B/amplitudes are in the CSV, not rounded away in this table. T1 is a preserved below-threshold result; no exact zero or failure of the other triads is inferred.

The physical replay passed5 checks and reproduced T2 K exactly to displayed precision. Measured replay cost including Julia startup/JIT:70.9805 s wall,70.4910 s CPU (0.01958 CPU h), peak RSS1,894,460 KiB (about1.81 GiB), zero GPU. The162 recorded cyclic production/validation evaluations total139.11 s within their timers, excluding startup and some JIT overhead; packet calculations and repeated process compilation are additional. Campaign-wide CPU/RAM were not instrumented retrospectively and are not invented. The timed reproducible replay is the reliable resource benchmark. Dependencies are pinned; no paid computation was used.

## Final finite-packet verification

K-convolution at order13 gives Γ3=1.5022989066400835e−9 with estimated u=2.5463510820496385e−11. Independently assembled output-grid parent convolutions give Γ3=1.4984546319681928e−9 with u=8.186428996717571e−11 (>18.30u). The difference3.844274671890721e−12 is below combined comparison uncertainty1.0732780078767209e−10. The three direct cyclic contractions are −2.909568814604426e−9, −2.711220904260342e−9 and +7.119244350832960e−9.

The independent path recomputes physical Q/R at each leg's own output/parent coordinates. It does not reuse C or K arrays from the first integration. Coarse order5 underresolved the sum-leg convolution and was retained; that leg was refined through9/13/17. The other legs retain conservative5/9/13 spreads. Boundary, deep source-horizon cutoff, tighter tolerance/higher quadrature and free-regulator changes on25 actual packet nodes contribute an absolute band envelope. These are estimated numerical controls, not rigorous uniform error certification or a time-domain GR evolution.

Scientific gates P2.1–P2.5 meet their Phase2 criteria. T1 remains below the >10u criterion; the all-triad preservation requirement is satisfied. P2.GH is finalized only after independently verifying the published branch/tag and pinned evidence. Exact full SHA and remote/clean-checkout replay verification accompany the final handoff. All limitations in the report remain binding; no Phase3 approval is implied.

The contract's canonical `results/p2_triads.csv` now contains the same revised physical data as `p2_triads_v3.csv`. The previous contents are byte-preserved at `results/history/p2_triads_approximate_v1.csv` and in the old immutable review tags, classified UNVALIDATED_APPROXIMATE_SOURCE_PROBE. This changes the current deliverable without rewriting historical evidence.

## Clean remote-checkout replay and final checkpoint

The computational commit1011c75e2bcc28961d0512be6fe4d1d42913ec13 was pushed and independently matched by git ls-remote; the GitHub connector fetched the gate file at that exact SHA. A fresh clone **from GitHub** checked out that commit and passed the two Python regression tests, complete evidence/vendor-hash audit and all-three-channel Julia physical replay (5/5). All computation-source hashes matched and the clone working tree remained clean. Logs/resources: data/raw/p2/v3/clean_checkout_replay.log and clean_checkout_resources.json. Measured fresh-checkout replay wall time 69.2346s; max RSS 1870332KiB.

This final reporting/checkpoint commit retains those identical calculation sources. All six gates P2.1–P2.5 and P2.GH are PASS when the final branch and annotated phase-02-review-v3 tag are verified at handoff. The final commit SHA cannot be embedded inside itself; the handoff supplies its full SHA and pinned report/gate/manifest links. No Phase1/older Phase2 tag was moved.

**STOPPED — awaiting PI re-review. No Phase3 execution or self-approval.**
