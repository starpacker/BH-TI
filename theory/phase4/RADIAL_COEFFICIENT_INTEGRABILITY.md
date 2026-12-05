# Complete-source radial coefficient bound

This is one established ingredient for a future real-frequency packet-tail estimate. It is **not** a complete frequency-tail bound, an incoming-corner certificate, a physical response-class restriction or a P4 gate.

The lossless KS inventory represents the full transformed source S/f, with115 operators in each of224,242,422. Its rational radial coefficients use descending polynomial coefficients. All345 have degree−2 or−3, positive leading denominator coefficient, and nonnegative denominator coefficients. The exact inventory is authenticated in the certificate. No source term is omitted or combined by numerical cancellation.

## Elementary exact bound

Write c(r)=P_m(r)/Q_n(r), with descending numerator coefficients p_j and denominator coefficients q_j. Assume n−m≥2, q_0>0 and q_j≥0. Put z=1/r and e=n−m−2≥0. Then

    integral_2^infinity |c(r)| dr
      = integral_0^(1/2) z^e |sum_j p_j z^j| / (sum_j q_j z^j) dz
      <= sum_j |p_j|/[q_0 (e+j+1) 2^(e+j+1)].

The inequality follows from the triangle inequality and sum q_j z^j≥q_0 for real z≥0. It includes both endpoints as ordinary absolutely convergent improper integrals. Every right-hand side is evaluated with exact rational arithmetic; no quadrature tolerance, floating-point enclosure or resolution-difference estimate is used.

`data/raw/p4/radial_coefficient_integrability/attempt1/certificate.json` records all345 exact rational bounds and operator labels. The sums of these unweighted coefficient bounds are approximately7060.57,184224.67,171837.60 for224,242,422. These large numbers are conservative triangle bounds, **not** response amplitudes or packet errors. Angular factors, parent fields, parent derivatives, horizon filters and output primitives have not been absorbed into them.

## Remaining obligations

A bound for the contracted packet response still needs uniform physical real-frequency parent/output estimates, the regular horizon cancellation in the auxiliary basis, soft/output-primitive treatment with the actual compact inputs, and a rigorous integration of the resulting spectral envelope outside the bounded numerical band. No Gaussian replacement of the compact input is permitted. No uniform analytic-norm prior for an unknown response class follows from this forward coefficient bound. Until those dependencies are established, the soft/spectral remainder remains NOT_ESTABLISHED.

## Reproduction

From the repository root, using a genuinely unused output directory:

```bash
python3 data/raw/p4/radial_coefficient_integrability/reproduce.py --out /tmp/bhti-fresh-radial-coefficient-bound
```

Expected: EXACT_RADIAL_COEFFICIENT_INTEGRABILITY_ONLY,345 operators. Original source and all frozen theoretical targets are unchanged.
