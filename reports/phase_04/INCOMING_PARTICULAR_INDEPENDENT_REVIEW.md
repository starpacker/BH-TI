# Independent review: finite causal incoming particular initializer

Date: 2026-12-04. Base HEAD `583ecfa42ee08a2d96e6500e73caefab780a6e9f`. Reviewed the new finite incoming particular/source/probe modules, rational inventory exporter and exact incoming-source compiler, with INITIAL_MEMORY_LOG.md as mathematical context. This is a new feature review, not another review of the matched-exterior implementation. No author implementation, physics, original data or running job was changed or restarted. Fresh review evidence is under `data/raw/p4/incoming_particular_independent_review/`.

## Findings by priority

**Critical:** none identified in the stated finite INITIAL-hierarchy scope.

**Important physical-readiness limitation, already disclosed by the author:** the Float64 table does not resolve every actual incoming memory moment. Among the twelve saved probes, the maximum absolute moment error is 1.37062e-17 when both step sizes are included; the maximum for step .05 alone is 1.25106e-17. For T2 reference slot3 the step .05 error is about 4.73 times the true moment, and for T1 reference slot3 it is about 1.97 times the true moment. Halving the coupled table/parent-primitive step does not systematically reduce all errors. The resulting complex numerical memory, and therefore A=-2M, cannot be treated as an accurately established physical coefficient for these unresolved cases. A finite leading-polynomial projection cannot recover an input moment lost to cancellation. The current component is honestly INITIAL-only and does not award a physical gate; this is a prerequisite for physical use rather than a newly hidden implementation defect.

**Minor API/diagnostic clarity:** `sample()` continues the original numerically integrated `late_delta`, whereas the late branch of `field()` uses the projected `absolute_Q` leading coefficients and exactly factored Legendre polynomial. They represent two slightly different numerical polynomials after canonicalization. The correction is recorded as `leading_roundoff_defect`, but this is an absolute coefficient diagnostic, not a propagated field/constraint error bound. Document this distinction for consumers and retain the correction when comparing the sampled hierarchy with the extracted physical field. No incorrect derivative formula was found in the projected field implementation. The present code and probes do not claim the diagnostic is a rigorous error enclosure.

No additional important code defect was identified in the reviewed finite-initial scope. This review does not certify full retarded corner data or nonlinear production.

## Forced hierarchy and causal constants

Let the supplied complete incoming source expansion be Shat=S/(f q²)=sum q^(n-1)[c0_n(v)+P_n(v)], where P_n'=c1_n and all output primitives have zero past constants. The actual incoming coefficient equation is

`Q_n' = sum_m B_nm Q_m - [c0_n+P_n]/(2n)`, with Q0=0.

The constructor's upper-left recurrence block, -1/(2n) coupling to each P_n, and lower forcing c1_n implement precisely this equation. The sign of the physical source and the radial power shift are correct: Shat power n-1 corresponds to S/f power n+1. All Q and P states start at the actual compact-input past; no output primitive is arbitrarily reset after the pulse.

The system matrix is nilpotent. Its finite late polynomial continuation retains both endpoint states and every supplied polynomial forcing coefficient. The chosen polynomial degree is sufficient for the nilpotent forced system. Endpoint source matching prevents an immediate discontinuity between the integrated and supplied late forcing. It is not a proof that an arbitrary caller supplied the true late source; physical callers remain responsible for that input. The supplied SourceModel derives it from the same constrained parent jets and recurrence.

The independent manufactured test is meaningful: it checks nontrivial Q1/Q2 against analytic polynomials inside and beyond the source interval, nonzero primitive memory, continued forcing after support, the physical radial derivative, and very small q limits. It does not merely test zero fields or reconstruct the desired memory by subtraction.

## Complete source inventory, jets and angular factors

The compiler expands every rational operator coefficient of the complete authenticated source to the registered incoming radial order. The physical incoming master is phi=d_v chi. For the original fixed-t radial derivative,

`psi=(1/f) sum q^n d_v² chi_n - sum n q^(n+1) d_v chi_n`.

Independent symbolic expansion verifies the implemented radial descriptors through q³ for each admitted parent derivative order. The coefficient expansion retains both local terms and the one causal output primitive; it rejects unsupported negative chi jets, excessive jets or extra primitives rather than discarding them. This is an exact coefficient statement for the finite initial expansion, not a replacement for the finite-q bulk source.

All three order4 inventories were freshly recompiled and reproduced the stored rational CSV bytes and manifest hashes exactly. The load path authenticates the requested CSV bytes, embedded order and angular ordering, exact header, term indices, finite rational coefficients and actual published vendor source pin. SourceModel then checks the inventory ordering against both actual parent ell values and output ell, requires compatible parent/source orders and widths, and derives all time jets from one prescribed chi per parent. It introduces no independent physical jet data.

The angular factor is deliberately external to the scalar rational inventory and applied once. The saved twelve-probe input file's factors agree independently with the physical magnetic projections for the corresponding 224 and 242 orderings. Its inventory SHA values match the actual stored files. The test also rejects an incompatible angular ordering. Hash binding authenticates these approved artifacts; it is not an independent derivation of the published Einstein source.

## Canonical leading part, logarithm and extraction

For the physical finite hierarchy, the leading late memory polynomial is the source-derived Legendre expression `M/[l(l+1)] [P_l(1-z)-1]`, with z=qv. The implemented leading coefficients obey its recurrence. The constructor checks numerical higher-degree/leading defects before replacing those components with this exact analytic structure. This enforces a separately derived source/asymptotic identity, not a target nonlinear residue or desired experimental outcome.

The check tolerance scales with the whole absolute polynomial coefficient norm. It does not control relative error in a cancellation-sensitive M, nor does the coefficient correction supply a uniform corner remainder. Converting already integrated Float64 polynomial coefficients to 256-bit arithmetic for translation cannot recover lost moment accuracy.

Writing z=2+x with `x=q[u+4log(f/(2q))]` makes the exact leading cancellation at z=2 explicit. The l=2 and l=4 implementations of leading Phi, its z derivative and the derivative-minus-M/2 agree with direct polynomial expansion. Independent differentiation verifies the regular-W formula and each lower-degree term. In particular

`d_q z = u+4log(f/2)-4/f-4log(q)`.

Subtracting A log(q/qR), A=-2M, yields the implemented finite limit

`Z(0)=M/2 [u-4log(2)-4] + sum_n Q[n,n-1] 2^(n-1) + A log(qR)`.

The q=0 Phi limit is zero in this finite leading hierarchy. The code retains the source-driven log coefficient and analytic cancellation at tiny q, rather than evaluating two divergent pieces and resetting their remainder. Before the incoming support reaches a finite-q point, regular_W=-A log(q/qR) correctly cancels the analytic counter and reconstructs physical W=0 there.

These are exact formulas for the chosen finite polynomial representation, subject to its computed coefficient error. They do not prove that the full retarded GR corner has no additional terms, that its remainder is uniform in v~2r, or that its exact A equals the unresolved Float64 estimate.

## Fresh checks and actual probe interpretation

Fresh component commands used `/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no`:

| Test | Fresh result |
|---|---|
| `tests/p4_incoming_particular.jl` | 29/29 PASS; 3.8 s |
| `tests/p4_incoming_initial_source.jl` | 21/21 PASS; 5.0 s |

`PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 tests/test_p4_incoming_source_series.py` passed 2/2 tests in 4.595 s. These include all three complete-source orderings, the full original Einstein evaluator, 90-digit complex frequencies and expected fourth-order asymptotic residual reduction. Total: 52 fresh component tests pass.

`PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 data/raw/p4/incoming_particular_independent_review/algebra_checks.py` verifies the independent descriptor expansion, both exact field/regular-limit formulas, all three inventory byte/hash reproductions, probe angular/hash provenance, and all twelve serialized memory error/log-A calculations. Results are in `checks.json` and `algebra_checks.log`; reviewed inputs are hashed in `reviewed_inputs.json`. Two initial reviewer-harness issues—symbolic logarithm normalization and decimal versus exact binary64 reparsing—were corrected in the harness only; their failure logs are preserved separately.

The source test compares an actual nonzero, resolved source moment with a separate high-precision compact INPUT overlap and checks the constrained parent jets. This provides a meaningful finite-source test, rather than a bulk evolution or full-corner certificate. The saved probes are not repeated physical evolutions. Their N1600 initial reconstruction constraint varies from roughly 6.6e-13 to 1.6e-9, without a corresponding grid hierarchy in this probe artifact. It is a finite numerical consistency diagnostic, not a certified physical truncation bound. Step refinement simultaneously changes parent primitive and particular integration, so it does not isolate those error contributions.

The maximum absolute errors quoted above were independently recomputed from the exact binary64 moments represented by the CSV and the supplied high-precision input references. The source moment is bilinear in the signed complex inputs; no extra conjugation or carrier-selection zero has been imposed. Tiny nonzero reference moments and larger measured errors are retained rather than relabeled as numerical zeros.

## Narrow allowed conclusion and remaining work

The component correctly implements the reviewed finite forced initial hierarchy, authenticated complete-source Taylor inventory, causal primitive tails and analytic leading-log representation. Its current tests support that implementation statement. The twelve actual probes expose cancellation limits that prevent blanket physical initialization accuracy claims.

Required before physical nonlinear production: resolve or conservatively bound every needed moment and its propagated log/field error; control the initial hierarchy's order, slice, uniform corner remainder and outgoing precursor; qualify source/parent primitive and jet constraints; retain the exact bulk-source residual and exterior mixed sectors; supply the physical second-order Bondi-news map; and execute independent matched nonlinear packets with full refinement and propagated uncertainty. No held-out nonlinear target or Phase 5 work was run. P4.5 and full production-level GR validation remain incomplete.
