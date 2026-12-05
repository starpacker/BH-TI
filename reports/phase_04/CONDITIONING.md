# Reconstruction conditioning — executed development assessment

The Phase4 numerical framework is validated; practical real-data recovery remains unresolved. The actual linear factors and direct residue are tightly controlled. Complete complex16/32/64-node cyclic contours and a separate64-node boundary are executed; independent complete-source PDE fine packets and original controls are executed, with next refinement/error integration pending. Real-data continuation remains unresolved. The finite-packet data costs are now quantified in PACKET_DATA_REQUIREMENTS.md and its executable assessment.

## Actual pole and linear factors

Fresh selected-pole certificate: data/raw/p4/jost_certificate_replay.json. Frozen binary center, radius1e-25 pole disk and radius5e-25 contour unchanged.

Direct validated Wronskian extraction gives R4(-q)≈-.144315021+.136177533i, .1984216364614<|R4(-q)|<.1984216367469 and inverse reflection<5.03977296949. The determinant derivative modulus lies in(11.8578090187,11.8578090503). Proof: theory/phase4/COMPLEX_LINEAR_EXTENSION.md; raw enclosures: actual_conditioning.json. Independent replay verified the values.

For uniform absolute complete-K contour error epsilon_C, the reflection/residue division contributes<2.51988648475e-24 epsilon_C, with separate R uncertainty. This does not assert that epsilon_C is achievable. Resolving D≈O(5e-25) by cancellation of O(1) field terms needs about25 decimal guard digits. The approved512-bit linear propagation resolves its certificate; full source errors must still be propagated.

## Direct gravitational reference and source endpoint

The new exact-residual tail subtracts a finite polynomial reference and rigorously bounds the actual field difference. No convergent infinite Jost series or fitted tail exponent is assumed. The full source overlap is≈-.7107837567-.8342788429i with relative rectangular radius<1.71e-10. The old.6505 absolute tail disk is preserved unchanged; the refined tail error is<1.76e-11. Code, bounds and exact serialization: p4_overlap_tail.py and overlap_tail_refined.json; independent math review verifies residual transport and analytic integration.

Combining physical master/news factors, parent normalization disks and determinant derivative gives a direct physical residue modulus≈.04401418188 and relative interval rectangle radius<1.588e-8. Independently integrated DOP853 result≈-.02963367653-.03254371544i has conservative empirical relative uncertainty≈7.76e-7. The dominant numerical uncertainty is the direct derivative finite-difference step variation, not source overlap or reflection amplification. Details: direct_residue_validation.json and DIRECT_RESIDUE_INDEPENDENT_REVIEW.md.

## Actual real data and conditional continuation

Executed17 real Chebyshev–Lobatto nodes on exact frozen I=[.800,.818], a=.25, with all3 actual cyclic contributions at two radial/tolerance/quadrature variants. Every Q,B,R, incoming amplitude and raw/corrected source integral is retained. Canonical endpoint selection and strict data audit preserve I; the original one-ulp-outside upper node is retained and excluded.

The observed one-ulp frequency perturbation changed fine H by2.59255e-4. This generated-source floating-arithmetic sensitivity is charged as an empirical error floor, not interpreted as a physical discontinuity. With all source/variant floors, the largest estimated absolute H error is about.06094. These remain estimates, not rigorous measured-data bounds.

The frozen rectangle is conformally mapped to the disk; Schur/Pick interpolation gives exact target disks under a declared |H|<=M prior, and an explicit cardinal/Blaschke inequality propagates noise. Priors100,1e4,1e8 were declared before evaluation, never fitted to the direct residue. All15 noisy evaluations (1/3/5/9/17 samples and3 priors) are UNRESOLVED at this data/prior scale. The17-node nominal exact interpolation is incompatible under these M at both120 and200 digits; uncertain physical data are not thereby refuted.

The closest sampled pseudohyperbolic target distance is≈.988843 and17-node Blaschke modulus≈.835618. Cardinal target sensitivity is≈1.27e11. The illustrative count≈821 derived from repeatedly using the best sampled distance is only an optimistic geometric diagnostic, not a sufficient number of independent physical observations; repeated measurements do not create independent analytic zeros.

No independently justified uniform GR norm M has yet been certified. The bounded-analytic ambient class is a conditioning tool, not a relaxed physical candidate class or a physical loss theorem. Exact Phase3 real-data uniqueness remains valid. Current computation therefore does not establish practical recovery from real absorption data, and direct complex access is not substituted silently.

## Still required

The current real-reconstruction feasibility result is negative at the declared data/prior scale. PACKET_DATA_REQUIREMENTS.md quantifies why the conservative17-node estimate remains vacuous even with zero nominal noise, and why width64 packets cannot localize their8sigma output core inside frozen I. No uniform unknown-class analytic norm is silently supplied by the known-GR forward envelope. Complete-source PDE/FD comparisons and reviewed fixed-input spectral complements are separate forward validation evidence. Joint PDE refinement and final error integration are complete; the actual clean production replay passed, with immutable handoff verified at publication. The existing real monochromatic kernels are not packet absorption measurements. No Phase5 held-out result has been used.
