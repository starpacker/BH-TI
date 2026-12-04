# Independent review: compact characteristic exterior and matched KS operator

Date: 2026-12-04. Base HEAD `b8d20f9900f2d9d40a17b9cb06dcd3f78e881d11`, with the new uncommitted exterior/matching/initial-memory component reviewed. This is a separate one-pass feature review. Previous review reports are unchanged. Author code, proof notes, original data and running jobs were not edited or restarted. Fresh review evidence is under `data/raw/p4/matched_exterior_independent_review/`.

## Prioritized findings

No critical or important mathematical/code defect was identified in the component's stated manufactured-operator scope. This is not approval of physical matched packet production or a complete nonlinear initial-value problem.

**Minor API clarity issue:** when `log_coefficient` is nonzero, the evolved array named W and returned fields `W`/`exterior_W` store the finite remainder Z, not the physical W=Phi_q. The input callback `initial_W` likewise supplies Z in that branch. The current manufacture uses this convention correctly, and the matching code explicitly reconstructs physical q²W. However, the returned result does not carry the counter coefficient and the field name invites a future consumer to differentiate/reconstruct the wrong physical field. Document the stored-variable convention at these APIs or return a clearly named remainder together with its static counter metadata. This is a clarity/maintenance issue, not a missing counter term in present calculations.

**Mandatory physical limitation:** the exact full-source memory identity and the finite incoming hierarchy logarithm do not certify the full retarded corner data. The notes explicitly preserve this distinction. Initial outgoing precursor, uniform remainder control, additional possible polyhomogeneous structure and causal primitive constants remain physical qualification work. No finite-W-at-scri assumption may erase a logarithmic term. These are outstanding research obligations, rather than a defect hidden by the present manufactured tests.

## Exterior equation, source sign and extraction

Independent chain-rule calculation starting from the original Schwarzschild operator gives, at fixed outgoing u,

`L Phi/f = f q^4 W_q + (2q^3-6q^4)W + 2q^2 W_u - U Phi`.

Consequently the implemented equation has transport term `-f q² W_q/2`, algebraic term `-(q-3q²)W`, potential `U Phi/(2q²)`, and source **+** `S/(2f q²)`. The code's source argument is the complete scaled Shat=S/(f q²), not S itself. Its potential expression has the finite endpoint limit l(l+1). The q=0 endpoint supplies the asymptotic recurrence, not an arbitrary independent incoming waveform.

Recovering Phi by integration from the actual interior trace has the correct sign: `Phi(q)=Phi_R-integral_q^qR W`. The finite integration stencil is exact for degree-five W. The compact-domain derivative and integral use polynomial cardinal weights; the positive q transport uses an inward-sided stencil with a one-sided outflow closure at qR. The fresh long forced test checks one manufactured case to u=1200 at the declared maximum CFL, not unconditional stability or physical waveform accuracy.

At fixed KS time, `Phi_r=-Phi_u/c-q²W`. Hence `X_KS=-c q²W` and `Y_KS=(1+1/c)Phi_u+q²W`. At fixed Schwarzschild t, the parent derivative needed by the complete source is `-q²W-Phi_u/f`. All signs and time charts in the reviewed formulas agree with these identities.

At the worldtube `u=T+R-2x(R)` and du=dT. The evolved exterior radial derivative supplies only X, while the actual interior Phi supplies the integration trace. Interior Y evolves under the shared KS operator. The code does not replace the physical interface with X=0 or Y=0. Recovering Pi from the evolved exterior time derivative with trace pi_R gives G0prime directly at q=0. For a directly evolved master, g_L G0prime is the corresponding leading news map; a parent chi primitive requires the additional time derivative. Physical second-order Bondi corrections still require their separately derived implementation and validation.

The matched API accepts independent source/initial/history callbacks. Its equations support the full source; the manufactured callbacks are not an execution of that full Einstein source. Physical callers must ensure KS and exterior source callbacks describe the same physical field at the correct chart and satisfy all auxiliary/initial constraints.

## Causality, history and finite tails

Ghost sampling uses the earlier exterior null time at the same KS T, rather than the current worldtube u. The explicit minimum-delay >3dt guard places every RK-stage ghost query safely within already accepted history. The buffer capacity includes the maximum physical delay plus eight time steps; cubic interpolation uses accepted stored fields with their actual timestamps. It rejects nonfinite/unordered records, future requests and evicted data. Zero prehistory requires the explicit known-support flag; the matched operator instead seeds its finite past buffer with the supplied physical/manufactured history callback.

The supplied prehistory is a real initial-data obligation, not generated physical knowledge. Manufactured exact prehistory makes the interface test possible; a physical run must obtain it from controlled incoming data and any nonzero exterior precursor.

The incoming null initializer preserves all causal primitives beyond compact support. Its continuation is the exact finite polynomial exponential of the strictly lower-triangular recurrence matrix, with constants inherited from the end of the compact input. It does not reset them to zero after the pulse. At fixed u, v=u+2r+4log(r/2-1); the field derivative includes the derivative of v and therefore the `-2/(f q²)` term. The supplied q=0 W limit is consistent with the leading coefficients of the retained finite primitive tails, and Phi tends to zero for these finite linear incoming hierarchies. This is an initializer approximation, not the exact retarded scattering solution by declaration. Its residual, corner regularity and precursor require separate physical studies.

## Exact source memory and static logarithm

The unchanged exact source audit was replayed against the supplied complete characteristic-source inventory into a review-owned destination and reproduced the original JSON exactly. It retains all primitive-source contributions at scri. The remainders are `(2/9)u^4`, `15u^4`, `15u^4` for 224,242,422, and the respective P-c u²v² remainders on division by u+v vanish. With the stated Fourier convention, u²v² is exactly the multiplier of chi1_vv chi2_vv. Its causal output primitive can leave a nonzero constant even though each physical incoming news has zero DC. The angular factor is restored once and the product is bilinear; adding an unrequested complex conjugation would change the physical signed-channel result.

An independently derived finite leading recurrence gives the exact polynomials

- l=2: `S z²/4-S z/2`;
- l=4: `7S z⁴/32-7S z³/8+9S z²/8-S z/2`.

They equal `S/[l(l+1)] [P_l(1-z)-1]`, vanish at z=2 and have derivative S/2 there. Substitution of v/r=2-4q log q+O(q) yields A=-2S for the leading logarithm in **that finite initial hierarchy**. A third-order l=4 leading truncation misses the required cancellation. This review does not infer a uniform corner error bound or the exact full-GR retarded A from this calculation; the document explicitly declines those claims.

For fixed known A, the analytic counter Phi contribution `A[qR-q+q log(q/qR)]` has derivative A log(q/qR), vanishes at the worldtube, and tends to A qR at scri. The implementation retains that nonzero scri contribution. Substituting W=Z+A log(q/qR) gives precisely the implemented additional RHS `A[-f q/2-(q-3q²)log(q/qR)]`, with zero scri limit. The physical q²W also tends to zero despite logarithmically divergent W. Because A is static, no counter time derivative is omitted from Pi recovery. The worldtube projection remains correct since log(qR/qR)=0; the ghost matching explicitly restores the counter at each ghost radius. Physical source-free linear evidence scope rejects a free nonzero A.

This analytic subtraction preserves a specified representation. It neither derives a physical A automatically nor validates source/corner behavior not yet controlled.

## Fresh verification evidence

All Julia tests used `/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia --startup-file=no`, writing only fresh review logs. The original matched-memory test had already completed with 19 assertions before the independent rerun; its job/log was not restarted or overwritten.

| Scoped command | Fresh result |
|---|---|
| `tests/p4_characteristic_exterior.jl` | 25/25 PASS; 6.5 s |
| `tests/p4_incoming_null_data.jl` | 15/15 PASS; 1.9 s |
| `tests/p4_causal_ring.jl` | 11/11 PASS; 1.2 s |
| `tests/p4_ks_grid_operator.jl` | 64/64 PASS; 0.6 s |
| `tests/p4_characteristic_memory.jl` | 6/6 PASS; 2.7 s |
| `tests/p4_matched_evolution.jl` | 19/19 PASS; 8.1 s |

Total: 140 fresh assertions pass. The independent Python command `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src python3 data/raw/p4/matched_exterior_independent_review/review_checks.py` verifies the original-operator transformation, source sign, matching identities, analytic counter derivatives/limits, finite Legendre hierarchy, and exact source-audit replay. Its results are `checks.json` and `review_checks.log`; reviewed file hashes are in `reviewed_inputs.json`.

The matched manufacture's finest errors are 8.35e-8 for A=0 and 8.47e-8 for A=.03+.02i, with refinement ratios exceeding eight. The long characteristic exterior error is 1.80e-6 after 12000 steps. The separate nonzero-counter error is 2.77e-9. These are manufactured-solution convergence observations, not physical GR packet or certified interval errors.

## Narrow allowed conclusion and required next physics

The implemented compact exterior/matched differential operator and the static-log representation pass independent algebra and manufactured convergence checks. Causal accepted-history transfer is consistent with the registered matching geometry. The exact source identity demonstrates why causal soft tails must be retained. No physical matched packet has yet been qualified by this component.

Required next work includes controlled full retarded initial/corner/history data and residuals; incoming subtraction with its exact residual retained; physical matched linear packet/scri extraction qualification; complete nonlinear source and all mixed exterior sectors; causal output primitives, parent jets and auxiliary constraint monitoring; physical second-order Bondi-news corrections; interface and initial-slice/order/radial/time refinement; conservative propagated error accounting; and both independent nonlinear packet/energy comparisons. No nonlinear/P4.5 PASS or overall production-readiness conclusion follows from this component.
