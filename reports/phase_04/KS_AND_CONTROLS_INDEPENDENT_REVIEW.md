# Independent scoped review: KS complete source and complex controls

Review date: 2026-12-04. Base HEAD: `47858b47bf66ebd9b994f0465d5caf82b904b056`; reviewed uncommitted changes. This is one independent agent review pass, requested by the implementation coordinator. The PI authorization and PROJECT.md Phase 4 requirements were read. This review awards no Phase 4 gate and does not certify production readiness. No held-out nonlinear target, physical PDE benchmark, or new Julia scattering calculation was executed.

## Findings, in priority order

No critical or important defect was identified within the stated algebra/compiler and completed-control scope. This is a narrow mathematical/code assessment, not blanket physical approval.

**Minor robustness issue — numeric rescaling metadata are not parsed.** `src/p4_complex_absorption.py:51` validates `homogeneous_scale_case=arbitrary_v1`, regulator choice, and exchange flag, but does not validate the `homogeneous_scales` numeric line. A metadata copy with that line replaced by `homogeneous_scales=UNPARSEABLE_WRONG_SCALES` is accepted. The reproduction is recorded in `data/raw/p4/ks_controls_independent_review/metadata_robustness.json`. This does not invalidate the present run: independent raw `D`, both `Ain`, and integral scaling checks verify the actual intended complex factors. A future provenance hardening change should parse the numeric values or explicitly treat this line as informational, continuing to check raw quantities. No implementation was edited during review.

**Production obligations remain open.** The compiler is an on-shell identity and the controls are numerical estimates. They supply neither independently evolved finite packets nor uniform certified complex-contour error bounds. In particular P4.5 remains NOT_RUN; no software-test result here changes that status.

## Mathematical checks and physical constraints

Starting independently from `d_x=f d_r+beta d_T` and `d_t=d_T`, squaring the former gives the coefficients in equation (1), including `beta' Phi_T` and `f' Phi_r`. Dividing the original wave equation by f yields the displayed source `S_full/f`; solving for acceleration gives `-S_K/(1+beta)`. The null labels `v=T+r`, `u=T+r-2x` follow directly from the original Schwarzschild labels.

An exact symbolic check verifies `LHS(2)-f G = L_parent`, where `L_parent` is the entire left side of (1). Thus (2) holds on shell without removing a physical term. Eliminating `Phi_TT` from (1) also gives exactly (4). Direct rational evaluation gives `U_2(2)=27/28`, `U_4(2)=121/28`; both `(U-UH)/f` quotients have finite rationally cancelled limits at r=2. These checks are implemented independently of the compiler in the review harness.

For the stated convention `exp(-i omega T)`, J has multiplier `1/(1-4i omega)`, causal kernel `(1/4) exp(-T/4) Theta(T)`, and auxiliary pole `-i/4`. Applying the retarded inverse to (2), with zero past constants, yields (3) and `zeta=2JG`. No independent physical field is introduced provided the filter data and the constraint (3) are enforced. Arbitrary zeta/filter initialization would enlarge the system and would be incorrect. Likewise all parent/output soft primitives need their specified causal constants; algebra alone does not implement these initial conditions. The note explicitly preserves these conditions. The pole is a property of this realization, not evidence of a new gravitational resonance. A future PDE implementation must demonstrate constraint preservation and regular evaluation of the cancelled coefficients.

For the complete source matrix, the original radial derivative transforms to `Phi_r-2i omega Phi/(r-2)`. This yields exactly the displayed E matrix, including its division by f. Substitution of `Phi_r=A Phi+f zeta` gives all four displayed T entries. All 224, 242 and 422 orderings are compiled; there is no near-horizon mask or selected-term truncation. The exact localization rejects uncancelled r-2 factors and unsupported filters. Powers of `i` in time/frequency conversion are consistent with `(-i u)^n (-i v)^m (-i(u+v))^-c`. The emitted coefficients are exactly real; the rational filter obeys the corresponding signed-frequency reality relation. Negative parent orders and output primitives are retained. The angular factor is factored and restored once, rather than deleted.

The fresh source tests check exact pole cancellation for every matrix and equality against the entire original evaluator on arbitrary homogeneous-parent jets at 90 digits and radii 1.8, 2.125, 3, 5. The inside-horizon point is an algebraic check only. The source pin remains `f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327`.

## Completed complex controls

The Julia diff changes actual source input (`c1m2=1`), actual homogeneous fields/normalizations, and parent order. Rescaling multiplies `field`, D, Ain, Aout and the relevant horizon diagnostic together. The raw overlap scales by the product `-0.678+0.601i` while `D Ain1 Ain2` scales by the same product, so the normalized Q/B/C remain invariant. This is a legitimate normalization control, not a no-op. Raw D/Ain scaling residuals are about 1e-101 and raw integral scaling residuals about 1e-70. Regulator finite-integral changes are approximately 3820, 84093, 696, compensated by corresponding infinity changes; the nontrivial raw changes support the claimed source variation. The maximum normalized regulator change is about 2.05e-14 and exchange change about 1.04e-13 at the tested point.

Regulator, rescaling and exchange have exactly one node and three cyclic channels, each with all eight exterior sectors through tail order 32. Their single-node status is explicit; none is a full-contour regulator/rescaling/exchange control. Boundary has all 64 frozen contour nodes, 192 channel rows and 47616 tail rows. Its R=100,T=200 comparison to fine R=80,T=160 preserves the center, radius 5e-25, a=.25, all signed cyclic frequencies and the other fine settings. It is a coupled outer-boundary/transport-length variation, not an isolated error decomposition.

The maximum fine-to-boundary per-channel relative changes are approximately 2.32e-15, 4.51e-13, 9.35e-15. The residue-K relative change is 9.35e-15. These are empirical differences, not interval bounds; the existing output labels them accordingly. All three cyclic terms form K directly. No direct gravitational residue or target-identity rearrangement enters the reviewed construction.

Every registered dataset passed current metadata and geometry validation. All eight boundary windows have terminal successful resource records and matching archived executable-input hashes. Independent read-only reassembly reproduces the assembled channel/tail bytes exactly, with complete disjoint node coverage. Stored evaluated-input and comparison-input hashes were checked. The unchanged comparison code was run with output redirected to a review-owned directory and reproduced the current comparison JSON exactly, including the added finite/infinity changes.

## Fresh execution evidence

Run from the repository root, with `PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src`:

- `python3 -m unittest discover -s tests -p 'test_p4_complex_*.py'`: 13 tests PASS, 2.288 s; `complex_tests.log`.
- `python3 tests/test_p4_ks_source.py`: 2 tests PASS, 84.236 s; `ks_tests.log`.
- `python3 data/raw/p4/ks_controls_independent_review/review_checks.py`: exact symbolic, geometry, archived provenance, boundary assembly, input-hash and comparison-replay checks PASS; `review_checks.log` and `checks.json`.
- `python3 src/p4_ks_source.py --out data/raw/p4/ks_controls_independent_review/ks_source_operators_replay.json`: PASS: exact JSON equality with the supplied inventory, 115 operators per ordering, parent orders -1 through 5; `ks_inventory_replay.log` and `reviewed_inputs.json`.

All fresh review artifacts are under `data/raw/p4/ks_controls_independent_review/`. The replay uses existing pinned coefficient caches and records that fact; it is not a cache-free independent derivation of the published Einstein source. The review did not edit implementation, proofs, frozen inputs, original logs, or controls datasets.

## Allowed conclusion and next obligations

The reviewed on-shell horizon-regular compiler preserves the complete audited EEE source and admits the explicitly constrained causal auxiliary realization. The completed boundary data and point controls are internally consistent with their stated numerical scope. They are useful development evidence.

Still required before production/packet claims: actual independent KS evolution with consistent auxiliary constraints and physical initial/boundary data; physical incoming and outgoing news extraction; full endpoint/particular solutions; both registered finite packets and independent energy contractions; temporal/spatial/boundary/extraction refinement; remaining physical benchmarks and normalization checks; and a complete propagated error ledger. Full-contour or uniform regulator/rescaling/exchange control requires further evidence if claimed. P4.5 remains NOT_RUN and the overall Phase 4 production objective remains unachieved.
