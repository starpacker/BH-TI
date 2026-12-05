# Actual real EEE kernel enclosure: scope and mathematical dependencies

The executed source is `executed_source.py`; its SHA256 equals
`implementation_sha256` in `certificate.json`. The working source subsequently
received a docstring-only correction acknowledging the optional full enclosure.

Actual target: signed frequencies (0.23,0.41,-0.64), angular labels
(2,2),(2,2),(4,-4). Real boxes |delta omega1|,|delta omega2|<=1e-30,
omega3=-(omega1+omega2), are enclosed. This angular point is the task assigned
to this calculation; it is not silently substituted for the D2 m=1 triad or
for a finite packet integral.

The actual complete source pin is
f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327.
No baseline source, preregistration, packet, regulator or physical assumption
was edited. No phase history was selected or frozen by this calculation.

1. Canonical horizon solutions use the exact Zerilli Frobenius recurrence.
   For real frequency, |n-4 i omega|>=n; the checked recurrence majorant proves
   the omitted Taylor coefficient bound. Every midpoint reset is charged.
2. Canonical outgoing Jost initialization is on the real axis, using a finite
   asymptotic polynomial P only as a residual approximant. If JE=int|H|dr and
   JV=int|U|dr, then |m-P|<=exp(JV/|omega|) JE/|omega| and
   |p-pP|<=JE+JV|m-P|. The bound uses the real outgoing Volterra kernel,
   not the pole-specific Fplus=C*h identity. Signed-real conjugation is exact.
3. Validated Taylor marching and finite Wronskians enclose Ain and Aout.
   Every required Ain and D_out excludes zero. The physical news factor is
   -i omega sqrt((ell+2)!/[2(ell-2)!]).
4. Pinned exact raw-source identities prove each rational bilinear source
   matrix entry is O(r^-2). All spatial source poles lie outside |1/r|<=1/32,
   as in the approved SOURCE_INFINITY_PROOF.md section10 and
   INFINITY_TAIL_BOUND.md. Full-circle interval Cauchy bounds and retained
   Laurent coefficients enclose their entire omitted rational remainder.
   Volterra bounds on both real Jost signs and the certified connection
   amplitudes give absolute infinity-tail bounds containing all eight sectors.
   No oscillatory cancellation is assumed; signs and phase rates are listed.
5. Pinned full-source horizon identities make the EF-stripped source/y analytic.
   Its Cauchy circle at |y|=3/16 lies inside the proved Frobenius disk |y|<1/4.
   For real frequencies the extracted y^(-4i omega) phase has modulus one.
   This yields rigorous bounds on the entire omitted 0<y<=1/8 integral.
6. The finite radial contribution is an interval range integral: on each exact
   panel, Taylor/Cauchy bounds enclose every actual field value, then the full
   source and extracted phase. Multiplying the complete integrand range by
   panel length encloses the integral. No empirical quadrature error is used.
7. Physical B, C and their sum K use the established complex adapter's
   normalization, with all source/error balls propagated before summing.

Executed result: K is enclosed by [+/-8.08e4]+i[+/-8.07e4]. It contains zero.
The finite source expression's interval dependency and conservative horizon
Cauchy bound dominate the width. This is an actual, but very weak, full
forward bound. It does not resolve a nonzero kernel, a D2 packet coefficient,
the registered nonzero partial derivative, a continuation rectangle or P5.7.

The next required numerical precision improvements are: Cauchy-Gauss finite
radial integration with dense validated fields; integrated horizon Taylor
series with a Cauchy remainder; and signed real-ray exterior moments with
explicit polynomial-Jost residual bounds. Existing moment formulas support
either real sign and exact zero phase; no global upper-ray damping assumption
is needed. A useful packet derivative still requires validated frequency-box
quadrature and spectral-complement bounds after the point-kernel precision
problem is solved.
