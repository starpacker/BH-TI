# Certified nonzero actual EEE overlap at the selected l=4 pole

The executed certificate proves

\[
 |I_+(1/4,q_4)|>0.54,
 \qquad
 I_+(a,s)=\int_\Gamma F_{4,+}(s,r)
 S_{EEE}[h_2(a),h_2(s-a)](r)\,\frac{dr}{f(r)}.
\]

Here \(M=1\), \(f=1-2/r\), \(x=r+2\log(r/2-1)\), and the angular labels are \((\ell_1,m_1)=(2,2)\), \((\ell_2,m_2)=(2,2)\), \((\ell,m)=(4,4)\). Every parent is normalized by \(h_\ell(z)\sim e^{-izx}\) at the horizon; the target is normalized by \(F_{4,+}(s)\sim e^{isx}\) at infinity. The fixed source is the **complete** generated, regularized EEE Einstein source, with its actual default regulator coefficients. Its SHA256 is

```
f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327
```

The machine-readable conclusion is [overlap_nonzero_certificate.json](../../data/raw/p3/v9/overlap_nonzero_certificate.json). The proof is an enclosure of the full contour, rather than a numerical quadrature convergence comparison.

## 1. Selected pole and the common physical sheet

The exact pole is the unique simple zero in [jost_certificate_final.json](../../data/raw/p3/v9/jost_certificate_final.json), in the radius \(10^{-25}\) disk about

\[
q_4=0.80917837753223914069378919549
       -0.09416396098892324940579979805i+O(10^{-25}).
\]

The certificate center is a binary rational, not the displayed decimal approximation. The finite-contour evaluator reconstructs that center and charges its conversion radius when forming a containing complex ball. Thus every interval calculation includes the same exact \(q_4\). See [JOST_NOTE.md](JOST_NOTE.md) for the Rouché/simple-zero proof and physical outgoing continuation, and [SOURCE_INFINITY_PROOF.md](SOURCE_INFINITY_PROOF.md) plus [SOURCE_HORIZON_PROOF.md](SOURCE_HORIZON_PROOF.md) for continuation of the complete source integral on this common sheet. The vertical logarithm is continued from real \(r>2\).

Put \(a=1/4\), \(b=q_4-a\). We use the contour from \(r=2\) to \(3\) on the real axis and then \(r=3+it\), \(t\ge0\). All three frequencies are nonzero and avoid the explicit source and horizon-resonance denominators.

## 2. Exact factoring and the target horizon relation

Define bounded factored fields

\[
 n_j=e^{i\omega_j x}h_2(\omega_j),\quad
 p_j=f\partial_r n_j,\qquad
 m=e^{-isx}F_{4,+}(s),\quad p_m=f\partial_r m.
\]

They solve the actual Zerilli equations

\[
 n_r=p/f,\quad p_r=U_2n+2i\omega p/f;
 \qquad m_r=p_m/f,\quad (p_m)_r=U_4m-2is p_m/f.
\]

On the upper ray the parents are propagated forward and the target backward. The weighted logarithmic norm retains the damping in each direction. Since \(s=a+b\) and the complete source is bilinear, the exponential factors cancel exactly in the upper-ray integrand:

\[
 \frac{m}{f}\,
 S_{EEE}\!\left[n_a,\frac{p_a-ia n_a}{f},
 n_b,\frac{p_b-ib n_b}{f};r\right]dr.
\]

The source receives ordinary radial master derivatives, as required by `HomogeneousSolutions.jl`, rather than tortoise derivatives.

At the **exact pole only**, the zero Wronskian implies

\[
 F_{4,+}(q_4)=C(q_4)h_4(q_4),\qquad
 C(s)=e^{2isx(3)}\frac{m(s,3)}{n_4(s,3)}.
\]

The certified ball is approximately \(C=0.3567288056-0.8345362716i\), excluding zero. On the real horizon segment we therefore use \(C n_4 e^{-isx}\) for the target. We evaluate the displayed ratio over a frequency box containing the pole; equality with the target is needed only at \(q_4\), and is not asserted at other points of that box. Equivalently \(h_4=A_{4,\mathrm{out}}F_{4,+}\) at the pole, with \(A_{4,\mathrm{out}}=1/C\ne0\).

## 3. Finite contour enclosure

[overlap_finite_T80.json](../../data/raw/p3/v9/overlap_finite_T80.json) encloses the segment \([2+10^{-3},3]\) and the vertical segment \([3,3+80i]\):

\[
 I_{\rm finite}\in
 [-0.7788298639\pm6.85\,10^{-11}]
 +i[-0.9135152541\pm7.56\,10^{-11}].
\]

The engine uses 384-bit Acb arithmetic, validated Taylor ODE propagation of order 60, certified Arb Gauss–Legendre nodes and positive weights of order 32, and 639 real plus 566 vertical panels. Frobenius initial remainders follow from an explicit convergent coefficient majorant. The outgoing initial remainder uses the finite inverse-radius polynomial's rigorous residual/Volterra bound, not convergence of an asymptotic series. Every midpoint reset is charged to an external weighted error ball.

For an analytic panel integrand bounded by \(M\) on a disk of radius \(R\), with panel half-width \(h<R\), the Gauss remainder is bounded by

\[
 \frac{4hM(h/R)^{2n}}{1-h/R}.
\]

This follows by Cauchy coefficient bounds, exactness through degree \(2n-1\), and the positive Gauss weights summing to \(2h\). Full-source interval evaluations and analytic ODE norm bounds supply \(M\). The recorded total quadrature remainder bounds are below \(9.1\,10^{-29}\) and \(9.2\,10^{-31}\). Field and coefficient uncertainties are separately present in all node evaluations.

The source parser preserves the immutable upstream expressions and exact angular radicals. For interval stability it applies the exact field identities \(A/(BC)=(A/B)/C\) and \(A/B^k=((A/B)/B)\cdots\), including CSE denominator products. Thus a rectangular enclosure of a product cannot create an artificial zero divisor when the primitive factors exclude zero.

## 4. Both omitted endpoint tails

The horizon identity is an exact rational bare-source matrix identity combined with the explicit regulator product rule, recorded in [SOURCE_HORIZON_IDENTITIES.jsonl](SOURCE_HORIZON_IDENTITIES.jsonl) and [SOURCE_HORIZON_PROOF.md](SOURCE_HORIZON_PROOF.md). It proves \(S_{\rm strip}=O(y)\), \(y=r-2\), for the actual ingoing parents. The complete horizon integrand is \(y^{-4iq_4}A(y)\) with analytic \(A\).

[overlap_horizon_tail.json](../../data/raw/p3/v9/overlap_horizon_tail.json) integrates 30 Acb Laurent/Taylor coefficients explicitly over \(0<y<10^{-3}\). Sixty-four certified arc boxes on \(|y|=1/8\) give \(\sup|A|<3.835\,10^6\); Cauchy bounds give an integrated remainder below \(2.11\,10^{-60}\). This proves

\[
 I_H\in[-0.00184968085\pm3.66\,10^{-12}]
 +i[-0.00484973302\pm4.43\,10^{-12}],\qquad |I_H|<0.005191.
\]

For infinity, all four exact parent-sign source identities imply that the full bilinear source matrix is \(O(r^{-2})\): the two factored formal Jost columns have an invertible constant matrix with determinant \(-2i\omega\). This is an exact matrix implication, not a small floating-point coefficient test.

[infinity_tail_certificate.json](../../data/raw/p3/v9/infinity_tail_certificate.json) uses finite incoming polynomials only as an algebraic change of variables, certified zero-free polynomial disks, 61-term Acb rational jets with Cauchy remainders, and actual forward ODE bounds on \(n,p\). It proves the absolute bound

\[
 \left|\int_{3+80i}^{3+i\infty}\cdots\right|
 <0.650524984148486.
\]

No asymptotic-Jost convergence assumption enters this bound. Its derivative error variable is bounded using the actual damped forward equation; it need not be asymptotically small.

## 5. Nonzero inequality and physical normalization

Adding the finite and horizon balls gives a center near

\[
 -0.780679545-0.918364987i.
\]

Subtracting the absolute infinity radius from the **lower** modulus of that center ball gives

\[
 |I_+(1/4,q_4)|\ge0.55481928239917>0.54.
\]

The upstream normalization is explicit. `Source.jl:make_source` applies only the projection sign \((-1)^{m_1+m_2}=+1\) here. `QFactor.jl` identifies the generated Einstein kernel as exchange-summed and uses symmetry factor one for distinct parent tuples; \(a\ne b\), so its identical-parent factor \(1/2\) does not apply. No extra manual factor of two is added. The chosen regulated representative need not be pointwise exchange symmetric; the computation retains its complete prescribed regulator and does not replace it by a single ordered bare vertex.

Let \(D_4(s)=W(h_4,F_{4,+})=2isA_{4,\mathrm{in}}(s)\). The upstream Green coefficient is proportional to

\[
 \frac{A_{4,\mathrm{out}}(q_4) I_+(1/4,q_4)}
 {D_4'(q_4)A_{2,\mathrm{in}}(a)A_{2,\mathrm{in}}(b)}
\]

in its residue at \(q_4\). Every remaining normalization factor is nonzero: the simple-zero certificate gives \(D_4'(q_4)\ne0\); the ball for \(C\) gives \(A_{4,\mathrm{out}}\ne0\); flux conservation on the positive real axis gives \(|A_{2,\mathrm{in}}(a)|\ge1\); and [parent_certificate.json](../../data/raw/p3/v9/parent_certificate.json) proves \(|D_2(b)|>0.7426697967\). The strain conversion is \(\mathrm{atoh}_4/\mathrm{atoh}_2^2=\sqrt{10}/2\), and all EEE parity phases are one. The news factor \(is/(2\sqrt2ab)\) from `src/p2_analyze.py:news_b` is also nonzero here. Thus the selected pole has a nonzero residue in the actual normalized GR EEE response, not just in an arbitrary master-field scaling.

This establishes the selected pole's nonzero actual-source coupling. It does not assert that this pole is globally fundamental or exclude poles of other angular channels.

## Reproduction

From the repository root, with python-flint 0.9 installed on the stated path:

```bash
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_overlap.py \
  --certified-finite --T 80 --eps .001 --bits 384 --order 60 --gauss 32 \
  --out data/raw/p3/v9/overlap_finite_T80.json
PYTHONPATH=/tmp/bhti-v9-python:src python -c \
  'from p3_v9_overlap import certified_horizon_tail; certified_horizon_tail()'
PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_bound.py --certificate
PYTHONPATH=/tmp/bhti-v9-python:src python -c \
  'from p3_v9_overlap import certify_nonzero_overlap; certify_nonzero_overlap()'
```

The pole, exact source identities and infinity-tail preparation artifacts are prerequisite proof inputs, with their own reproduction commands in the linked notes. The accompanying tests verify the independent Julia source fixture, ball precision stability, source bilinearity, complex-disk denominator handling, actual Zerilli/Frobenius relations, canonical Jost Wronskian, and ball-snapshot/Laurent arithmetic.
