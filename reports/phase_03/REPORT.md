# Phase3 v8 — causal physical-admissibility revision

## Verdict

**PHASE3_TARGET_NOT_MET. P3.2 BLOCKED.** RouteR remains CONDITIONAL_CANDIDATE_NOT_PROVED; RouteO remains BLOCKED. The strict causal, source, soft and high-frequency requirements have not been weakened to manufacture information loss. Conversely no proof shows those constraints remove every physical ambiguity. The principal research question remains unresolved.

Reviewed baseline: c6442b78dbf3400ad05a548061a1769d797e2ee5, phase-03-review-v7, independently matched against remote research/phase-03 and the annotated tag. Authoritative instructions are archived as PI_GOAL_V8.md and PI_REVISION_V8.md. PROJECT.md, accepted BLINDNESS.tex, approved Phase2 solver and canonical physical data are preserved exactly. No Phase4/5 production work was executed.

## 1. Corrections to rejected claims

The v7 Gaussian multiplier's inverse two-input kernel is positive on all real lags; the frequency multiplier grows as exp(6M²y²) along the upper tube z1=z2=iy. Entirety and lack of new poles do not establish causal tempered response. Its claimed strict physical membership and resulting RouteO theorem are withdrawn. The old code's toy reflection is retained as an algebra fixture, with its printed PASS label corrected to ALGEBRA_ONLY. Original files, reports, frozen prediction and logs remain byte-preserved under history/v7 and immutable v7.

The original scalar-Gaunt STF derivative theorem and negative Cayley–Hamilton result remain accepted as RESPONSE_LEVEL_NOT_GR, not as proof of physical class membership. BLINDNESS.tex is unchanged. BLINDNESS_DOMAIN_V8.md clarifies its existence/nonzero wording and a zero-DC input domain without redesigning the accepted proof.

## 2. Strict causal/source class audit

CAUSAL_ADMISSIBILITY.tex gives explicit retarded Volterra support, Fourier–Laplace tube growth and a conditional finite-boundary membership proof from local constrained hyperbolic propagation. It does not promote a finite-boundary proof to the full Bondi scattering limit. In the chosen asymptotic labels a local event at x=r* has u−v=−2x; a uniform lag bound cannot be assumed solely from spacetime causality. Joint source/tail/extraction estimates, prompt/contact terms, threshold branches, parent/output Jost structure and source-derived joint high-frequency/soft behavior remain required.

A nontrivial strictly physical source family containing both GR and a distinct candidate is not established. Arbitrarily declaring holomorphic source-overlap freedom, or engineering a forced scalar-wave source, does not prove locality, Einstein constraints, gauge compatibility or physical news extraction. Holding the exact GR source fixed only gives its unique forward response, not a nontrivial inverse theorem. P3.1 is therefore BLOCKED on the strict membership/nontriviality requirement, while priors, unknowns, data and equivalence are explicitly defined.

The causal-support audit also proves two limited general facts. A fully three-time-symmetric causal common smoothing filter is supported on the total time diagonal, hence is polynomial/contact rather than a nonzero smooth memory filter. For arbitrary test histories and an ordinary locally integrable causal response kernel, exact cubic invisibility forces the regular kernel to vanish almost everywhere by isolating the latest output time. Contact distributions and transformations through a possibly noncausal/unbounded R inverse are outside that proposition. These results show why physical constraints can matter; they are not new Schwarzschild inverse theorems or a proof of physical injectivity here.

The local derivative candidate is causal relative to X=RJ, but incident-to-Bondi support, required high-frequency/soft data and a strict source realization remain unproved. A common symmetric rational repair has an explicit prohibited upper-tube pole. The nine required properties are tabulated without assuming any missing one. No replacement passes all nine.

## 3. RouteR audit

The explicit Jost factors retain all three cyclic legs, including the shared A4(−s) factor. Complete asymptotic source phases are 0,±2a,±2(s−a),±2s; splitting/rotating only the output wave does not control all terms. L2 feedback holomorphy and L3 complete-source continuation remain OPEN. L4 target residue nonvanishing remains OPEN: an allowed angular channel or nonzero real-frequency response can have a removable output pole.

A Wronskian identity gives a conditional relation a_in(z)a_in(−z)−a_out(z)a_out(−z)=1 with explicit paired-Jost continuation/finiteness hypotheses, including exchange of the two infinity bases on one common continuation sheet. This avoids the invalid inference that absence of bound states excludes reflection zeros, but it does not establish those physical continuation hypotheses or a quantitative conditioning constant at q4. L5 remains conditional/open at the physical level. Approximate fundamental QNM arithmetic is not a proof of a complete isolated simple-pole disk.

IDENTIFIABILITY.tex proves only the conditional meromorphic residue implication and contamination inequality once all these premises are supplied. It is labelled generic and conditional. No real-band stability, physical finite-bandwidth residue recovery or nonzero physical overlap is inferred from it.

## 4. Independent mathematical validation with actual Schwarzschild R

Task5 now uses actual complex linear Schwarzschild reflection data produced by the pinned Phase2 solver, at outer radii2000/4000/8000, plus an independent finer frequency grid. Direct positive/negative solves check reality. This is limited Phase3 validation of the accepted mathematical identity, not a production nonlinear solver.

PathA constructs physical STF tensor harmonics on spherical quadrature grids, recovers mode coefficients through tensor contractions, forms/lifts the scalar product and takes a fourth-order finite-difference time derivative. PathB uses independent analytic Gaunt coefficients, noncircular signed-frequency convolution and separately assembled cyclic contributions. PathC checks the STF Gram, scalar Gaunt projection and angular refinement. The field change is computed independently of its cubic contraction, not by subtracting a measured projection or imposing a zero.

The incident continuum packets are C-infinity compact-frequency envelopes away from zero with signed reality partners, hence finite-energy Schwartz histories with zero linear memory. Discrete Fourier sums approximate these packets; frequency-step/window and time-step refinements expose periodization and differentiation errors rather than claiming an infinite periodic series has finite energy.

At the finest independent time grid N=8192,dw=0.002, the nonzero field norm is about4.07765e−4, versus spectral norm4.07772e−4. The direct time cubic change is−8.01438e−12, within the independently calculated derivative contraction error bound4.74536e−11. The frequency contraction is about1.76e−22 and the full sampled cyclic relative defect about2.62e−16, with individually nonzero cyclic integrals. Time residuals decrease by factors≈15.1 and15.8 under halving dt, consistent with the derivative discretization; no finite residual is relabelled exact zero. STF normalization/projector errors are around1e−15, the finest edge amplitude ratio≈1.04e−6 and the periodic derivative sum around1e−19 (a discrete consistency check only). Nonperiodic window integrals and Q endpoints are separately recorded; the continuum memory claim follows from the decaying-endpoint proof. Raw fields, complex amplitudes and all coarse residuals are retained.

These are actual-Schwarzschild-linear examples of a generic accepted response-level identity. They do not validate a new vacuum-GR waveform, causal incident-to-output deformation or RouteO membership. Gaussian causal failure and local-relative-X support are independently tested; full physical causal membership remains an analytical obligation.

## 5. Literature, predictions and gate discipline

literature/phase3_novelty_audit.md distinguishes published forward GR scattering, scalar radiation-field/scattering theorems, nonlinear inverse problems with rich source-to-solution observations, and the much smaller cubic absorption datum. None is used as an analogy to supply a missing nonlinear gravitational lemma. The generic support/projection identities do not meet the black-hole-specific novelty target.

The Gaussian frozen prediction is withdrawn, preserved verbatim in history/v7. configs/frozen_predictions.yaml explicitly states WITHDRAWN_NO_PHYSICAL_REPLACEMENT, P3.5 BLOCKED and no production authorization. configs/p3_v8_validation.json records only the initial settings frozen before the independent mathematical checks and is not a replacement physical Phase5 prediction. Additional .002 frequency-step, larger-time-grid, finer-angle/radius and nonperiodic-memory checks are explicitly listed as refinements in configs/p3_v8_refinements.json; later verification tolerances are not preregistered predictions. No T1 low-frequency scaling is fitted or asserted; full matched Einstein-source asymptotics remain necessary.

Current scientific gates: P3.1 BLOCKED; P3.2 BLOCKED; P3.3 PASS (accepted mathematical theorem with explicit limitations); P3.4 PASS (audited counterexamples and proof dependencies); P3.5 BLOCKED. P3.GH records publication integrity only and cannot compensate for P3.2. Actual tests passing cannot turn the phase target into PASS.

## 6. Handoff and PI decision

Deliver complete proofs of the limited valid statements, executable independent tests, raw data/logs, current proof ledger and the preserved invalidated constructions. Final publication is on research/phase-03 with a fresh phase-03-review-v8 tag; earlier tags remain immutable. Full final SHA, pinned proof/report/gate/prediction links and remote/clean-checkout verification are supplied at handoff.

A PI decision is needed on the next research direction: prioritize a rigorous constrained source-class/causal-limit theorem or the full complex Einstein-source continuation/residue proof, or explicitly approve a separately versioned objective. No option is treated as permission to weaken physical constraints, claim information loss or enter Phase4. **STOPPED — awaiting PI re-review.**

## Verification/resource record

The combined local replay passed four Python regressions, the symbolic causality audit, the evidence/gate audit and eight independently recomputed physical-linear coefficients. Measured replay cost:21.8846s wall,20.8635s CPU, peakRSS1,253,140KiB, no GPU. These are measured limited-replay resources, not retrospective whole-campaign costs. Raw data/source regeneration is reproducible with REPRODUCE.md; no paid computation or Phase4 nonlinear production was used.

The fresh-context reviewer independently recomputed the seven saved time contractions and identified proof/reporting qualifications, all addressed as recorded in REFEREE_SELF_REVIEW.md. Generic limited propositions remain generic; no missing physical lemma is promoted to PROVED. Final publication/source/hash and clean-checkout evidence is recorded in the checkpoint handoff.

## Clean remote replay and publication integrity

Computational evidence commitf721b0c97bde8a24b1ff887bb7cdf875f5f20ed5 was pushed, independently matched by git ls-remote and fetched at its exact SHA through the GitHub connector. A fresh clone from GitHub passed Python4/4, the causal/evidence audits and actual-Schwarzschild-linear Julia8/8; its working tree remained clean and all computation source hashes matched. Measured replay wall time20.4444s; logs/resources are in data/raw/p3/v8/clean_checkout_replay.log and clean_checkout_resources.json.

The final reporting commit contains identical computation/proof sources. P3.GH is PASS once final research/phase-03 and annotated phase-03-review-v8 resolve to that commit and pinned files are verified at handoff. The full final SHA cannot be embedded inside itself; it is supplied in the final Chinese handoff with immutable links. Scientific P3.1/P3.2/P3.5 remain BLOCKED, P3.3/P3.4 PASS. **PHASE3_TARGET_NOT_MET. No Phase4 authorization or execution.**
