# Current Phase4 progress — 2026-12-05

Current refinement update: both independent complete-source packets now finish coarse/medium/fine, plus all eight initial controls. Nine complex child coefficients per case have direct full-source FD references. Medium/fine Gamma changes still fail the original1% criterion; refined64 and boundary/time controls remain live. See COUPLED_PACKET_REFINEMENT_PROGRESS.md. Phase4 remains NOT_MET; no physical gate is promoted.

Complete-source coupled quadratic time evolution is executed for T2/T1 at coarse and medium. T2 medium Gamma3=1.378382568e-4 versus independent FD coarse1.399529856e-4; T1 medium2.471636731e-6 versus3.681458219e-6. These preliminary comparisons do not close P4.5. Fine/controls, complex child coefficients and full error budgets remain open. See COUPLED_TIME_COMPONENT.md and the two new scoped reviews/responses. P4.2/P4.3 remain PASS; Phase4 target NOT_MET, no final tag or Phase5.

The dated preparation narrative below is retained as history; current gate status is gates.json and the component report.

# Phase4 technical progress report

Current linear-packet update:45 actual independent physical parent evolutions (five distinct inputs, three levels and six controls) complete; fine carrier max relative discrepancy1.0973e-5, medium/fine max3.3961e-4. Current Python suite85/85 and new Julia boundary/history37/12 pass. Full quadratic packets andP4.5 remain NOT_RUN. LINEAR_PACKET_VALIDATION.md and independent review give precise scope.

Current update: the complete16/32/64 contours and separate64-node R100/T200 boundary are executed. Fine/boundary residue change9.35214e-15; single-node regulator/rescaling/exchange controls and independent scoped replay are complete. Exact horizon-regular full-source compiler and KS manufactured evolution are validated within their explicitly limited scope. Current Python regression81/81 and Julia input/local/manufactured checks588/38/10 pass. Physical GR packet evolution and complete production error ledger remain outstanding; P4.5 NOT_RUN. Later/current ledger sections supersede historical running notes below.


## Verdict and scope

IN_PROGRESS — positive production-readiness target NOT_MET. P4.2/P4.3 PASS; no other full gate is promoted by partial checks. Direct PathB is checked at a=1/4. Complete complex PathA executes the16/32-node frozen contours;64-node fine is running. Real-data continuation remains unresolved. Full contour error validation and independent packet time evolution remain outstanding. No Phase5 authorization or execution.

PI approval: phase-03-review-v9 at42f5940d966c18c761675c114a25a98363b44634, exact directive PI_AUTHORIZATION.md. Branch research/phase-04 starts there. PROJECT.md and frozen_predictions.yaml remain unchanged;508 approved source/theory/data files are byte-protected. All previous tags and failures preserved. RouteO remains blocked; no physical nonresonant information-loss claim. Held-out a=.23,.27,.29 nonlinear residue targets untouched.

## Completed physical interface and benchmarks

Latest hierarchy update:32-node medium PathA is now complete. Its
reconstructed ResB is approximately-.02963367630705331-.03254371567422682i,
relative discrepancy7.24374e-9 against the independent DOP853 fine result;
the numerical point also lies inside the separate certified direct interval.
This is reference containment, not a certified PathA error enclosure.
The64-node fine job remains live. Full Python regression now70/70; exact
symbolic-radius source operators (49/54/54 terms) pass specialization checks
for all three cyclic angular orderings. No PDE validation is inferred.

The fixed STF orientation T_B=epsilon T_E gives T_B.mbar.mbar=+i T_E.mbar.mbar. The corrected published master/strain maps therefore yield n_B,in=-i omega g_l Ain and n_B,out=+i omega g_l Aout, so physical R_B=-Aout/Ain. Independent tensor and physical-tone tests, actual linear phase checks and scoped independent review support this crosswalk. Derivation: theory/phase4/PHYSICAL_NORMALIZATION.md. No source approximation, fitted factors or upstream edits.

The thin production adapter executes the complete source and all3 cyclic contributions with actual signed frequencies. T2 development gives K=.06227963327590347+.009985856693079886i; its2.40166e-6 difference from approved Phase2 lies within approved uK=6.14340e-4. Every C passes its own error comparison. Direct mixed eoo/eoe negative-frequency controls pass reality. Forbidden even-l BBB remains an analytic parity zero plus an API guard, not an executed numerical zero experiment.

The preregistered linear sweep has480 raw complex rows:12 frequencies .05–1.0, l2/l4, E/B and ±frequency, across3 tolerances plus separate boundary/horizon variants. Worst flux residual5.30310e-8, E/B transmission relative mismatch8.62505e-8, small-probability absolute mismatch3.08251e-15; all original P4.2 criteria pass. Complex Chandrasekhar discrepancy<=3.81387e-8. Three published eee/eoo/ooe coefficients agree in magnitude to<=1.92611e-5 relative; phase errors<=6.14831e-6rad. Two independent published monochromatic TD references agree to<=7.10105e-5 magnitude and8.15302e-6rad phase. No reference-uncertainty relaxation. These satisfy P4.3, not finite-packet P4.5. Raw/derived tables in results/benchmarks/.

## New controlled source overlap and direct gravitational path

Fresh selected-pole replay retains exact center,1e-25 root disk and5e-25 contour. Actual linear inverse reflection is<5.03977296949, and11.8578090187<|D4'(q)|<11.8578090503. Independent interval replays and proof review verify the fixed-sheet extraction.

The old absolute infinity-tail disk about.6505 is preserved, and a new finite-polynomial residual transport certificate now encloses the complex tail with field error<1.76e-11. It uses the full exact rational source EBCD jets, actual interval states, finite-polynomial residuals and Cauchy remainders; no infinite asymptotic-series convergence or fitted tail power is assumed. Full Iplus≈-.7107837567-.8342788429i has relative rectangular radius<1.71e-10. Code/proof: p4_overlap_tail.py and theory/phase4/CONTROLLED_OVERLAP_TAIL.md. Independent exact-residual and midpoint-quadrature checks verify algebra/orientation. The approved finite/horizon calculation is reused explicitly.

Direct physical conversion uses Aout(q) Iplus/D4'(q), actual parent Ain disks and independently derived master/news factors. The input-exchange2 is retained. No K, feedback subtraction or final thermodynamic target identity is an input. The physical bilinear news residue has modulus≈.04401418188 and relative interval rectangle radius<1.588e-8. Canonical parent-amplitude identification and normalization were independently reviewed.

Separately assembled complex DOP853 fields, full arbitrary-precision source evaluation, Gauss–Legendre integrals, parent Wronskians and finite-difference determinant derivatives give

    Res B3≈-.02963367653-.03254371544i.

Three refinements plus separate T80/120 boundary are executed. Fine/medium relative change2.87e-11; conservative estimated relative error≈7.76e-7 is dominated by derivative step sensitivity. Medium/fine/boundary final values lie in the separate interval; the coarse estimate misses it and remains retained. Individual numerical Dprime values are not certified by final B agreement. Actual c1m2=1 source and arbitrary complex homogeneous-scale controls change the residue by1.11e-14 and1.26e-11 relative, respectively. Raw scaled quantities are preserved. Independent fine replay reproduces the stored result. Results: direct_residue_validation.json and DIRECT_RESIDUE_INDEPENDENT_REVIEW.md.

## Executed real-data continuation and limitation

Two actual Julia radial/tolerance/quadrature variants execute all3 cyclic terms at17 Chebyshev–Lobatto real nodes on frozen I. Every Q,B,R,Ain/Aout, W and finite/corrected source integral is retained. The first cosine expression printed the upper node slightly outside I by one floating ulp. It is retained as a grid error, excluded, and replaced by explicitly rerun frozen endpoints. The canonical source row lineage is independently verified.

Physical P=product|Ain|^2 and H=P K are checked against102 raw cyclic records. A high-precision conformal rectangle/disk map and exact bounded-analytic Schur/Pick disk algorithm, with an explicit cardinal/Blaschke noise inequality, support real-data continuation under declared |H|<=M. Priors100,1e4,1e8 are sensitivity hypotheses, not fitted to a direct target or claimed independently certified GR bounds.

All15 noisy cases (1/3/5/9/17 nodes,3 priors) are unresolved.17-node nominal incompatibility persists at120/200 digits; uncertain physical data are not refuted. Closest sample pseudohyperbolic distance≈.988843,17-node Blaschke modulus≈.835618 and cardinal target sensitivity≈1.27e11. Observed floating-frequency/source-arithmetic sensitivity2.59255e-4 is included; maximal estimated H error≈.06094. This is not a physical discontinuity. A geometric count≈821 is only a diagnostic, not a sufficient measurement requirement. No physical information-loss claim follows from the larger bounded-analytic diagnostic class. Exact continuous uniqueness from Phase3 remains intact.

No independently justified uniform GR norm prior or compact-time packet noise map has yet been supplied. Practical real-absorption reconstruction is therefore not established, and complex data have not been silently substituted for this path. See REAL_CONTINUATION_INDEPENDENT_REVIEW.md and CONDITIONING.md.

## Remaining required work and strongest objection

New complex PathA evidence: actual C1+C2+C3, all8 exterior sectors and physical news are evaluated on the unchanged frozen16-node contour. Coarse reconstructed ResB differs from independent PathB by1.87962e-6 relative. Feedback integrals are actually computed, not replaced by zeros. Real T2 regression passes original uncertainties. The32/64 hierarchy is running. Provenance/nonfinite-value/geometry screens were repaired after independent review; no source term or contour changed. See COMPLEX_PATH_INDEPENDENT_REVIEW.md and theory/phase4/COMPLEX_CYCLIC_IMPLEMENTATION.md. The exact complete-source time compiler also passes27 local comparisons, but provides no independent PDE output. The remaining requirements below concern full validation, not absence of the coarse implementation.

The objection to production readiness is still valid: source/linear agreement and a direct gravitational residue do not constitute independent thermodynamic recovery. Actual full C1+C2+C3 evaluation on the unchanged tiny complex contour, substantive independent A/B comparison, a justified real-data prior/conditioning verdict, physical bandwidth/cutoff/DC error studies and two independent second-order GR finite-packet PDE/contraction validations remain mandatory. A Fourier transform of frequency output will not satisfy the time-domain gate. BBB cannot be certified by a hard-coded zero.

Full gate ledger: gates.json. P4.1/P4.4/P4.5/P4.6/P4.7/P4.GH remain uncompleted at their full scope; subpart progress does not pass them. PHASE5_READINESS.md remains NOT_READY.

## Failures, review, resources and reproduction

All execution failures retained: absent /usr/bin/time before any Julia execution, exact equality of a serialized interval radius, default Arb display-radius widening and a second parse-rounding issue, endpoint grid rounding, coarse DOP853 misses, nominal real-data incompatibilities and analyzer false-PASS/API weaknesses. No physical threshold changed to accommodate them. Reproducing tests failed before repairs and pass afterward. Exact dyadic complex serialization and a tiny outward decimal reporting margin now cover the exact published balls.

Four scoped independent reviews and their actual commands, hashes, outputs and math checks are preserved under data/raw/p4/. These are not final Phase6 certification. Numerical jobs use existing pinned Julia1.12.4/Python/Flint infrastructure. Individual DOP853 jobs use about.2GiB peak RSS and15–90 seconds; Julia jobs about2GiB. Per-run wall times, available resource records and explicit incomplete CPU/peak accounting are retained; no paid compute, large downloads or full numerical relativity. Software tests are not physical gate evidence.

Reproduction commands in REPRODUCE.md; evidence map ARTIFACTS.md. Continue Phase4 under existing PI authorization. Final phase-04-review-v1 and immutable final handoff are not yet created; this progress checkpoint is not the stop condition.

## Latest complete fine contour and independent packet scaffolding

All64 frozen contour nodes are now executed. Fine ResB is approximately-.02963367630717294-.03254371567442302i, differing from independent DOP853 by7.24506e-9 relative. Medium/fine change is5.22103e-12; the fine point lies inside the separate direct interval. This does not certify PathA numerical error. Source/versioned chunk assembly preserves the original interruption and accounts explicitly for unavailable initial-process CPU totals. Independent boundary/normalization/regulator controls remain required.

Physical compact inputs and five-level manufactured transport are implemented, with76/76 full Python tests,17 Julia geometry/potential checks and13 flat transport checks passing. Cases/grids were preregistered before GR evolution. No actual coupled GR packet waveform or absorption comparison is supplied yet; P4.5 remains uncompleted. See PACKET_IMPLEMENTATION_STATUS.md.


Matched-exterior / incoming-initial progress (2026-12-04):16 registered physical LINEAR matched evolutions completed. High-carrier fine R discrepancy9.103e-5; initial-slice sensitivity5.228e-5 absolute. Finite second-order INITIAL hierarchy is implemented and tested, but12 probes expose tiny source memories unresolved at Float64 (maxerror1.371e-17). Complete quadratic GR packet/P4.5 remains NOT_RUN. See MATCHED_LINEAR_PACKET_VALIDATION.md and INCOMING_PARTICULAR_INITIAL_DATA.md; no original gate, physical class or frozen target changed.


High-precision finite-initial update: all54 registered native input-moment arithmetic goals now pass (maxerror2.43812e-29); the previous12 Float64 failures remain preserved. Native/ideal input rounding is separated (max4.05944e-26). Source primitive is computed causally as exact flux plus local terms at all stages; no endpoint fit. Initial-order/slice/radial/precision controls and original shared-node arrays are documented in HIGH_PRECISION_INCOMING_MEMORY.md. Full GR corner/precursor propagation and complete quadratic packet/cubic comparisons remain incomplete; P4.5 is NOT_RUN.
