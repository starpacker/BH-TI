# Independent residue calculation paths

Phase4 remains IN_PROGRESS. Direct gravitational PathB is implemented and checked at the approved a=1/4 development anchor. Complete complex-contour PathA and the two independent finite-packet PDE cases remain outstanding.

| Path | Current implementation | Actual evidence and limit |
|---|---|---|
| B: direct gravitational residue | src/p4_direct_residue.py independently integrates complex DOP853 fields and complete Einstein-source quadratures, numerical determinant derivatives, parent Wronskians and direct STF master/news factors | Three precision/quadrature levels, separate T80/120 boundary, actual c1m2 regulator and arbitrary complex homogeneous-scale controls; data/raw/p4/direct_residue_*.json. Errors empirical. |
| B: interval reference | src/p4_overlap_tail.py and src/p4_direct_certificate.py combine approved finite/horizon integration with new controlled full-source tail, certified linear derivative, parent amplitude disks and independent physical conversion | Complete overlap relative rectangle radius<1.71e-10; physical residue radius<1.588e-8 relative. Exact input/proof provenance retained. This reference reuses approved finite integration, clearly distinguished from independent DOP853 implementation. |
| A: real-frequency pole-cleared reconstruction | src/jl/p4_real_kernel_data.jl executes all3 cyclic kernels at17 actual real nodes, two radial/tolerance/quadrature variants; src/p4_real_continuation.py implements bounded-analytic Schur disks with explicit noise conditioning on frozen G/I | Executed with preregistered M priors100/1e4/1e8; all practical noisy recoveries UNRESOLVED. No independently certified uniform GR M or packet-error inputs are silently supplied. No direct residue is an input. |
| A: complete complex contour | NOT_YET_IMPLEMENTED | Must evaluate actual C1+C2+C3 on unchanged radius5e-25 contour, including both feedbacks and all errors. Cannot obtain K from -R times PathB. |

The direct physical news residue is about-.02963367653-.03254371544i. DOP853 fine/medium relative change2.87e-11, conservative estimated relative uncertainty7.76e-7 dominated by numerical derivative-step sensitivity. Medium/fine/boundary final residues lie in the separate interval rectangle; the coarse estimate misses the sharper source/residue enclosure and is retained. Individual DOP853 determinant-derivative estimates need not lie in the much sharper rigorous derivative interval; no false certification is inferred from final residue agreement.

Regulator variation changes the directly computed residue by1.11e-14 relative; actual complex homogeneous rescaling changes it by1.26e-11 relative. These are executed full-source controls, not merely algebraic cancellation tests. Full source, raw scaled overlap and normalized overlap are separately recorded.

Substantive implementation differences: real-kernel PathA uses the compiled published Julia source with adaptive real-r Green integration and cyclic assembly. PathB uses independently assembled SciPy complex DOP853 field integration, arbitrary-precision scalar source evaluation, Gauss–Legendre overlap quadrature and physical master/news extraction. The common complete Einstein equations and immutable q location are allowed physical inputs. The complete complex-contour A implementation must preserve this independent comparison; sharing the final target identity to generate either comparator is prohibited.

Scope and assumptions: original approved perturbative class and sheet, zero independent quadratic incoming news, fixed STF frame. Only a=.25 nonlinear residue evaluated. Held-out .23/.27/.29 remain untouched. Real-data numerical instability is not a physical information-loss result or RouteO obstruction.

Independent reviews: TAIL_INDEPENDENT_REVIEW.md, DIRECT_RESIDUE_INDEPENDENT_REVIEW.md, REAL_CONTINUATION_INDEPENDENT_REVIEW.md. No review constitutes final Phase6 approval.
