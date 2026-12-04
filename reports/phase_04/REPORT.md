# Phase4 technical progress report

## Verdict

IN_PROGRESS — target NOT_MET. P4.2 and P4.3 currently PASS; all other mandatory gates remain uncompleted. This is a progress checkpoint, not a Phase4 acceptance handoff. Phase5 is unauthorized and has not been executed.

## Authority and preserved target

PI approved phase-03-review-v9 at42f5940d966c18c761675c114a25a98363b44634 and authorized Phase4 only. Exact directive: PI_AUTHORIZATION.md. Branch research/phase-04 starts at that exact SHA. PROJECT.md and configs/frozen_predictions.yaml are unchanged.508 approved scientific files are byte-protected by approved_baseline_sha256.json, including Phase2 data, complete upstream source, all Phase3 identities/certificates and prior failures. Previous tags recorded in data/raw/p4/previous_remote_tags.txt. Route O remains blocked; no physical nonresonant information-loss claim.

## Completed numerical and analytical work

The fixed STF orientation gives T_B.mbar.mbar=+i T_E.mbar.mbar. Combining this with corrected published incoming/outgoing axial master phases derives n_B,in=-i omega g_l Ain and n_B,out=+i omega g_l Aout. Thus physical R_B=-Aout/Ain. Derivation and full mixed-parity conversion: theory/phase4/PHYSICAL_NORMALIZATION.md. Source: Bucciotti et al. v2 Eqs14,18,19,25; no fitted amplitude factors or upstream edits. Existing EEE conventions are unchanged.

A thin real-frequency production adapter calls the complete immutable Einstein solver, converts to physical news and records all three cyclic contributions. Complex continuation and independent residue paths are not implemented by this adapter. Existing nonheldout T2 gives K=.06227963327590347+.009985856693079886i, differing from approved Phase2 by2.40166e-6, inside approved uK=6.14340e-4. Each individual C also lies within its approved uncertainty. Actual eoo and odd-angular-sum eoe negative-frequency controls pass reality. Forbidden even-l BBB is still an analytic parity zero plus an input-domain rejection, not a numerical zero experiment.

The preregistered linear sweep covers12 frequencies .05–1.0, l2/l4, both parities and positive/negative frequencies, across three tolerances plus independent boundary/horizon variations:480 raw complex rows. Worst unit-flux residual5.30310e-8; E/B transmission relative mismatch8.62505e-8; small-transmission absolute mismatch3.08251e-15. All meet original P4.2 thresholds. Complex Chandrasekhar discrepancy<=3.81387e-8. Full table and conservative empirical variation envelope: results/benchmarks/linear_validation.json and linear_error_envelope.csv.

Three external published second-order cases, eee/eoo/ooe at parent frequency .404589188766, reproduce resolved magnitudes to<=1.92611e-5 relative. Their phase differences<=6.14831e-6rad. Fine/medium relative complex differences<=9.04861e-6. Five distinct parameter variants retain boundary, source, regulator and horizon sensitivity. The mixed polarization-table coefficient is a half-kernel by its documented2ip b convention; both raw kernel and comparison values are stored.

Two independently published monochromatic time-evolution complex references at exact frequencies .121377 and .3195435306 agree to<=7.10105e-5 in magnitude and<=8.15302e-6rad in phase. They support P4.3, not finite-packet P4.5. No relaxed reference uncertainty threshold is used. Results: results/benchmarks/nonlinear_validation.json.

The selected-pole certificate was freshly replayed at512 bits with unchanged exact center and strict Rouché inequality. New direct validated Wronskian extraction encloses |R4(-q)| in(.1984216364614556,.1984216367467954), inverse reflection<5.03977296949 and |D4'(q)| in(11.85780901873,11.85780905021). This only uses actual linear fields; no nonlinear target identity is used as a computation. Proof and raw balls: COMPLEX_CERTIFICATION.md, theory/phase4/COMPLEX_LINEAR_EXTENSION.md, data/raw/p4/actual_conditioning.json.

An independent scoped reviewer verified physical normalization, half-kernel convention, proof extension and coefficient extraction, independently replayed the root and conditioning enclosures, and recomputed raw linear diagnostics. Two analyzer false-PASS vulnerabilities were reproduced and repaired with failing/passing tests. See INITIAL_INDEPENDENT_REVIEW.md and REVIEW_RESPONSE.md. This is not the final Phase6 certification or a second nonlinear integrator.

## Gate evidence

Machine-readable authoritative progress ledger: gates.json. P4.2 and P4.3 PASS with the above direct physical numerical comparisons and scoped independent review. P4.1/P4.4/P4.5/P4.6/P4.7/P4.GH remain NOT_RUN at full required scope; relevant subparts are complete but must not be promoted to full gate success.

## Remaining requirements and strongest counterargument

The decisive counterargument to readiness is valid: real linear agreement and rerunning approved proof code do not establish a production nonlinear residue framework. Actual full cyclic complex-contour computation, independently assembled direct source-overlap residue, practical real-data/finite-packet continuation, justified norm prior, endpoint error improvement and two independent finite-packet PDE/cubic-absorption validations remain mandatory. The broad approved nonzero-overlap interval is not a1% reference. Moderate reflection amplification does not eliminate tiny-contour determinant cancellation or analytic-continuation instability.

INDEPENDENT_PATHS.md, CONDITIONING.md, TIME_DOMAIN.md, ERROR_BUDGET.md and PHASE5_READINESS.md explicitly describe these boundaries. Current source/regulator/horizon combined variation still needs separate attribution for the mixed channels. No finite-packet solver is substituted by inverse FFT. If unavailable after implementation/search, the final P4.5 gate must be BLOCKED.

## Execution failures and resources

The first runtime wrapper failed because /usr/bin/time is absent; Julia did not start. Failed launch log retained, replaced by Python subprocess/resource accounting. All subsequent completed Julia numerical jobs returned0. Resource logs retain command, wall and CPU time and peak RSS. Real sweeps and benchmark checks total a few CPU minutes; peak per-process RSS about1.9e6KiB. Exact software/input hashes are retained; no paid compute or full numerical relativity used. Unit tests remain implementation checks and do not substitute for any physical benchmark.

## Continuation

Continue Phase4 under the existing authorization. No additional PI decision is requested for the already-authorized work. Final phase-04-review-v1 tag and immutable handoff will be created after the execution/evidence audit; this progress checkpoint does not claim that stop condition has been reached.
