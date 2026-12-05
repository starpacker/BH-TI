# Independent review: bounded packet reference and real-frequency radial envelope

Date: 2026-12-05. Scope is NEW work since `2e49f69485bca4075fdcbbb7839217b8269ba8cc`: the bounded FD selector/grid/admission and the homogeneous forward-envelope argument. Bounded profiles and six input grids were frozen at `1037d0c1bcc194c3943028ad7fe0d229c07d480e`. Earlier launcher, parallel and child-reference fixes were not re-reviewed. No author code, proof, original evidence or live job was changed/restarted; no agent was spawned. Fresh evidence is under `data/raw/p4/bounded_envelope_independent_review/`. Lightweight Python/SymPy checks used one numerical CPU thread.

## Severity and narrow assessment

**Critical / Important new implementation or mathematical defect:** none identified in the reviewed scope. The finite-rectangle quadrature has the correct compact-input measure and unchanged cyclic normalization. The stated unit-incident real-frequency homogeneous bounds17/29 and regular auxiliary estimates survive the independent analytic and exact-algebra checks below.

**Minor reporting clarification:** the new bounded table inherits the column name `asymptotic_order`, but its value is passed to `oo`, which the current `_qfactor_signed` implementation uses as QuadGK quadrature order. It is not an asymptotic-series truncation setting. Treat it as the actual numerical parameter used; do not count it as an executed asymptotic-truncation study. No change to the frozen table or live calculation is needed to document this distinction. The author acknowledged this clarification during review.

**Scientific limitations, not newly hidden defects:** the three bounded profiles jointly change pair quadrature, input Fourier quadrature, bandwidth and—in the first refinement—outer radius. Their differences are coupled diagnostics, not isolated estimates for those four error sources. The adaptive radial method does not execute the originally listed stationary uniform-dr hierarchy. The homogeneous forward envelope does not close a full packet spectral/soft remainder or establish an unknown inverse-response-class norm. These distinctions are essential to the allowed conclusion, even if finite-band answers agree closely.

## A. Finite bounded-band operation

For half-width a, the map `omega1=carrier1+a*x`, `omega2=carrier2+a*y` has determinant a². Consequently the implemented weight

`a² w_i w_j Jhat1(omega1) Jhat2(omega2) Jhat3(-omega1-omega2)/(2pi)²`

is the correct two-variable Fourier measure. The third frequency is determined by closure; it is not independently clipped. Input transforms retain the original compact C-infinity window and omega² DC factor. There is no infinite-Gaussian input replacement, fitted amplitude or phase.

The frozen values are genuinely24/32/48 pair orders,256/512/1024 input-transform orders and half-widths6/64,7/64,8/64. All six grids were regenerated and matched the frozen byte snapshots and numerical node/weight values. The two independent input-product checks pass. Those constant-kernel checks validate input/measure consistency; their small difference from a complete time product is not a physical-kernel tail bound.

For both fixed cases, the full rectangular domains avoid all three exact soft lines, not merely zero-valued quadrature nodes: the first two frequencies stay positive and their sum stays positive. The omitted complement nevertheless includes near-soft, opposite-sign and arbitrarily high-frequency regions. The code correctly labels their bound NOT_ESTABLISHED.

The native `bounded` operation selects only the separate frozen profile/grid and invokes the same complete `p4_cyclic` source calculation. All three signed cyclic terms and both feedback channels remain present. Angular/reality factors and physical mixed-source conventions are unchanged; the physical contraction remains `Re sum(weight*K)/(4pi)`, with K=C1+C2+C3. No additional factor2 or conjugation is introduced by the bounded selector.

### Admission, portability and actual completed output

The launcher binds the separate profile and bounded grid to the new preregistration; the selector is mutually exclusive with the child operation. Admission authenticates the correct command/operation, selected profile bytes, complete scientific archive map, source/runtime attestation, frozen grid and complete exact-node history. A Hermite attempt relabeled bounded is rejected by the supplied test. Legacy Hermite and child records still admit successfully after the new selector.

A review-owned relocated copy of a completed bounded record, with obsolete archive path prefixes, replays to the identical Gamma through content-addressed archive rebasing and hash verification. This exercises portable admission without weakening its byte checks. It does not create another physical calculation.

Only naturally terminal0 resources were admitted. At the review snapshot these are the two band_coarse attempts, each576 nodes with all three cyclic contributions:

| Case | Finite-band Gamma3 | Recorded maximum W defect |
|---|---:|---:|
| T2 generic | 1.399459033943362e-4 | 9.433e-11 |
| T1 cancellation | 3.6756150298324168e-6 | 4.649e-11 |

Independent compensated summation of their raw weights and three C columns reproduces these values to floating-point rounding. The remaining medium/fine attempts lack terminal resources at the snapshot and are not admitted as completed evidence. No live source call was restarted or altered.

These are rectangle integrals. Their proximity to another reference is not proof that the omitted full-frequency contribution is small. W diagnostics concern homogeneous consistency and do not enclose full source, radial-tail or spectral integration errors.

### Exact control scope

The profile sequence changes `(n,input_order,a,rmax)` together: `(24,256,6/64,2000)`, `(32,512,7/64,4000)`, `(48,1024,8/64,4000)`. A difference between rows cannot be called a pure band error or pure frequency-quadrature error. Independent variations or justified conservative bounds are still needed when assigning individual ledger entries.

The actual stationary radial integration is the published adaptive ODE/QuadGK method. The original stationary spacings.5/.25/.125 are not executed by this operation, even though matching spacings occur in the independent PDE hierarchy. The separate radius/tolerance controls remain separate evidence. This review does not infer equivalence or permission to waive an original requirement from the adaptive implementation. The original physical thresholds and PI process remain binding.

## B. Uniform real-frequency homogeneous envelope

The proof concerns the actual l=2,4 Zerilli potential, real nonzero omega, and the horizon-ingoing physical solution divided by its incoming **master** amplitude. It does not use unit incoming news. Existence and differentiated radiation asymptotics are the standard physical real-frequency Jost assumptions explicitly stated in the note.

### Actual potential and one-barrier geometry

The review independently parses the literal numerator and denominator of VZ from the vendored HomogeneousSolutions.jl, rather than trusting only the reproducer's copied expression. It verifies equality with V=fU. The inequalities `L/(2r²)<=U<=L/r²`, U>0, U'<0 and `|U'|<=3U/r` follow from positive shifted rational coefficients; the positive decomposition also explains the derivative inequality directly.

The reproducer's Descartes argument is valid: the shifted V' numerator has one sign change, positive value at r=3 and negative value at r=4, while its denominator is positive. Independently, an exact Sturm count finds one positive shifted critical point, and the numerator is square-free. Thus the exterior has one simple maximum in(3,4), with no extra turning regions omitted. `Vmax<=L/27` follows from maximizing f/r² at r=3.

### Allowed/forbidden energy argument

Independent real/imaginary-component algebra verifies

`E=|u_x|²+(k²-V)|u|²`, `E_x=-V_x|u|²`, k=|omega|.

On the rising side E is bounded above by its horizon limit2k²|T|²; on the falling side it is bounded above by its infinity limit2k²(1+|R|²). Conserved current gives `|R|²+|T|²=1`; it also excludes a zero incoming amplitude. The directions of both energy inequalities are correct. The proof does not incorrectly assume E is positive inside a forbidden interval.

In allowed regions these yield the stated derivative bounds sqrt2*k and2k. In the far allowed subregions V<=k²/2 they give amplitudes2 and2sqrt2. If k²>=2Vmax these cover the whole exterior.

For the remaining frequencies, both half-potential points exist. The outer half point b satisfies `b<=sqrt(2L)/k`. Its inner segment endpoint is at or beyond the peak, where x>0, and x(b)<2b. Thus integrating the outer derivative bound gives `2sqrt2+4sqrt(2L)`, uniformly even as k approaches zero.

For the inner segment, W=U/r lies between L/128 and L/8 on[2,4]. The at-most-two potential ratio therefore gives `(r_c-2)/(r_a-2)<=32` and `Delta x<=2+2log32`. Combining k²<2L/27 with the inner derivative bound gives the stated uniform inner estimate. No hidden positive-frequency cutoff is introduced.

If k²<Vmax, the finite forbidden interval has

`(|u|²)_xx=2|u_x|²+2(V-k²)|u|²>=0`.

Convexity bounds it above by its endpoint maximum. At and above the barrier peak there is no such interval; splitting the allowed region at the peak covers the remaining case. Turning-point equalities follow by continuity. The numerical comparisons to17/29 are conservative and correct. Hence the argument supports `|u|<=17` for l2 and `|u|<=29` for l4 for every r>2 and real nonzero omega.

### Volterra cancellation and the regular auxiliary

For v=u_x+i omega u, the equation is `v_x=i omega v+Vu`. The ingoing horizon condition removes the homogeneous Volterra constant, and the horizon integral converges because V is integrable there. The unit-modulus real-frequency factors give

`|Areg| <= C_l/f integral_2^r U dr <= C_l L/2`.

The exact derivative identity `Phi_r=Areg-i omega Phi` gives the claimed derivative bound. The filter multiplier has modulus<=1, so P introduces no new inverse-frequency factor on the real axis.

The review independently derives the radial kernel phase from `2x(r)-r=r+4log((r-2)/2)`: it is `exp[i omega(y-z)] (y/z)^(4i omega)`. For real omega its power has modulus1 and integrates to y/(1-4i omega). Subtracting the actual constant U_H Phi(r), then dividing by f, gives exactly the note's Eq9, including the **positive** `r U_H Phi/(1-4i omega)` term and r²/y² integral coefficient. No missing factor of r,2 or f was found.

Near the horizon, `|U'|<=3U_H/2` and the already established Phi derivative bound give the O(y²) integral remainder. Bounding r<=3 produces precisely

`|zeta|<=C_l U_H[(39+9L)/4+9|omega|]`.

The certified inner polynomial coefficients are2511/112 and243/28 for l2, and26499/112 and1089/28 for l4, before multiplication by C_l. The nonsingular far bound at r>=3 is smaller than the near bound's constant term in both cases. The causal horizon cancellation is therefore retained rather than estimated as two separate singular terms. Rescaling z=yt and dominated convergence, using the physical ingoing Jost limit, also supplies the regular horizon extension; no artificial cutoff or free auxiliary constant is needed.

### What the theorem does not establish

The modulus-one arguments require real frequency. They do not provide a complex upper-tube/Bromwich bound. The estimates concern actual even-parity homogeneous fields, not arbitrary numerical fields with reduction/jet errors or all possible response operators. News/chi normalization and time-jet powers must still be supplied separately.

Combining these envelopes with exact radial coefficient integrability can support individual nonsoft forward overlap estimates. It does not by itself justify the output retarded primitive at soft frequency, a distributional/Fubini pairing, quantitative integration of the full compact Fourier envelopes or an omitted packet remainder. The formal news s² cancellation of one1/s factor is not that missing proof. No lower reflection bound, inverse-conditioning certificate or norm prior on an unknown response class follows. The note correctly keeps those conclusions NOT_ESTABLISHED and does not alter the frozen response-class definition.

## Fresh evidence and conclusion

- Bounded component tests:4/4 PASS,1.272s.
- Fresh exact reproducer output is exactly equal as JSON to the original algebra certificate; original evidence is untouched.
- Independent literal-potential extraction, shifted inequalities, Sturm/simple-root checks, energy identity, Volterra subtraction and numerical constants pass.
- All six bounded grids match preregistration; both terminal coarse records, portable replay and both legacy operation branches authenticate successfully.
- Independent compensated raw-node reconstruction confirms both finite-band Gamma values.

Scripts, logs, JSON results and reviewed hashes are under `data/raw/p4/bounded_envelope_independent_review/`. Initial reviewer-harness symbolic-normalization issues were corrected only in the harness and their failure logs are retained; they were not author proof or implementation failures. No new physical source production was executed.

The bounded operation is a consistent finite-rectangle reference with the stated control-method qualifications. The real-frequency proof supplies a valid homogeneous forward ingredient under its stated physical Jost assumptions. Neither result is a full packet-tail bound, numerical production certificate, inverse-response norm prior or P4.5 acceptance. Remaining source-conditioned errors, independent refinements, initial/corner/time/boundary effects and full-frequency uncertainty still determine Phase4 readiness.
