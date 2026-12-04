# Next complex-contour implementation — research plan, not result

Status: IMPLEMENTED; real T2 regression and frozen16/32-node complete contours executed.
The64-node fine run is live; no full convergence or interval PASS is yet
claimed for PathA. See COMPLEX_CYCLIC_IMPLEMENTATION.md. This note records
the original method and remaining certification work, not a completed gate.
No extra nonlinear held-out cases, contour changes or source truncation are authorized.

## Proposed independent PathA

Retain the full published Julia Einstein source. Its Float64 coefficient arithmetic has measured one-ulp frequency sensitivity in real H; a local high-precision adapter is scientifically justified. Do not edit vendor bytes. Derive a Julia module from the pinned source via explicit, reproducible AST transformations: Float64 conversions become BigFloat, pi becomes high-precision pi, scalar integer-only division and square roots promote correctly, while exponent integers remain integers. Any derived file/module needs source hash, exact transformation record, MIT attribution, and comparisons to the independent Python exact-angular RPN evaluator. No physical term is removed.

Use independent Julia generic high-precision ODE integration for the homogeneous equations. Approximate horizon data by exact-recurrence Frobenius values with residual bounds. Construct each canonical outgoing F(z) on r=3+i sign(Re z)T, then integrate to r=3. Construct F(-z) on its opposite defining ray. **Do not define the lower-frequency outgoing sheet solely by a truncated growing real-r asymptotic condition**, which can conceal an incoming Stokes admixture. Solve finite-real-r fields and coefficients using these fixed-sheet bases. Test W[F(-z),F(z)]=2iz against interval/independent linear values.

For each signed source pair u,v and output w=u+v, compute the actual Green numerator integral h_w S[h_u,h_v] dx and divide by D_w and parent Ain factors. Use the complete full source with physical angular labels; no target-residue identity or feedback subtraction supplies this integral. Physical news conversion follows the separately reviewed adapter. Reflection in Ck is R(-w), evaluated on the common sheet, **not off-axis conjugation**.

Finite r integration can be along the real interval from a horizon cutoff to R. For the exterior tail, decompose every h into Ain F(-z)+Aout F(z). There are8 output/parent sign sectors; total phases are0,±2u,±2v,±2w. Use complete finite-polynomial Jost/source jets to expand each tail, keeping every sector and coefficient. Source raw-basis O(r^-2) identities for224/242/422 justify structural leading zeros, never observed smallness.

Factor exp(i tau x)=exp(i tau r) (r/2-1)^(2i tau), expand the finite rational/log-binomial factors consistently, and integrate terms r^(-n+2i tau)exp(i tau r). For tau!=0 their analytic primitives involve upper incomplete Gamma with the branch continued from the corresponding signed-real physical germ:

    2^(-2i tau) (-i tau)^(n-1-2i tau)
       Gamma(1-n+2i tau,-i tau R).

For tau=0 use R^(1-n)/(n-1). Branch signs, Jacobian and continuation must be derived/tested independently before scientific use. A source-integral ray R+t exp(±i pi/4), chosen from sign(Re tau), damps the nonzero phases here and stays in a closed right sector; it is a useful independent quadrature check. No tau=0 source tail is discarded.

For endpoint control, finite-polynomial Jost residuals and the approved right-sector Volterra construction give remainder bounds. A uniform vertical defining-path residual integral is bounded in terms of Re r (e.g. full-line inverse-power moments), even when that path points opposite the eventual source ray. Cauchy disks inside the sector control derivatives. The approved raw source matrix is O(r^-2); bound its4 coefficient functions on an exterior w-circle using complete-source ball evaluation. Propagate the Jost errors through this bilinear matrix and the output factor, then integrate. This avoids an unjustified convergent infinite asymptotic series or arbitrary fitted tails. Where finite ODE/quadrature certification is unavailable, distinguish the estimated numerical error explicitly.

Finally execute actual K=C1+C2+C3 at16/32/64 nodes on **the frozen radius5e-25 circle about the exact approved binary center**. Direct trapezoidal residue is radius*mean(exp(i theta) K(s_theta)); record C1,C2,C3 before summation. Divide the independently extracted Res K by the known R(-q) as PathA reconstruction, and compare against PathB's source-only interval and independent DOP853 result. Feedback contour integrals must be evaluated, not set to zero in the code. Parent exclusions and source holomorphy proof are already pinned inputs. The need for about25 extra determinant digits is real; a wider contour cannot silently replace the frozen one.

## Separate remaining time-domain work

P4.5 still needs actual independent GR PDE evolution, not inverse Fourier output synthesis. The exact rational frequency-to-time compiler is now implemented in src/p4_time_source.py: all three angular orderings, three radii and three frequency pairs pass27 full-source symbol comparisons. See TIME_SOURCE_COMPILER.md. The audited denominators u,v,u+v become retarded input/output primitives, with polynomial factors as time derivatives. Complete regularized source coefficient caches are source-hashed exact rational functions; the bare-source environment is not used. Temporal derivative/primitive initial data, constraints and corrected physical extraction still need implementation in an actual PDE solver. The local compiler checks remain preparatory evidence, not finite-packet GR validation.
