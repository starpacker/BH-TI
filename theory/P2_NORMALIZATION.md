# Physical EEE normalization and Einstein-source crosswalk (revision v3)

This supersedes the identification of the old approximate master amplitudes with physical news. Only EEE physical coefficients are interpreted. Units G=M=c=1; e^{-iωt}; r*=r+2 log(r/2−1). All angular labels are explicit.

## 1. Complete source provenance

Primary source: Bucciotti et al., arXiv:2609.20934v2, https://arxiv.org/html/2609.20934v2 . Exact implementation: https://github.com/jredondoyuste/BlackHoleNonlinearities.jl/tree/5831ae75e20b31489ef2034c8bbb13a53c5d4a3d . MIT licence preserved in external/BlackHoleNonlinearities.jl/LICENSE. `literature/upstream_manifest.json` verifies immutable upstream bytes of source, solver and benchmark. The entire 24 MB upstream tree is vendored, including derivation notebooks and Mathematica expressions, not just a proposed interaction vertex.

The metric expansion in Eq. (1) uses no perturbative factorial. Eq. (5) is δR[h2]=−δ²R[h1]. Its RW-gauge reduction uses the Eq. (6) master and the RW/Zerilli radial operator. The complete EEE source is in `mma/SourceEEE.wl`, with coefficient representation `mma/CoefficientsEEE.wl`, generated numerical form `jl/generated/SourceEEE.jl` (coefficients_eee and source_eee). `mma/EEE.nb`, shared `H.wl`, `Linear.wl`, `Source.wl`, and `diffeoQ.wl` retain the derivation and metric/gauge transformations. These full expressions, including all four products ψ1ψ2, ψ1'ψ2, ψ1ψ2', ψ1'ψ2', replace the unsupported single-term source. No local model-form truncation is made.

The angular prefactor in coefficients_eee is 3j(l1,l2,l;m1,m2,−m1−m2) sqrt[(2l+1)(2l1+1)(2l2+1)/(4π)], multiplying the remaining spin-coupling 3j factors and radial expressions. `make_source` adds (−1)^{mout}. Therefore Q already contains the full angular coefficient: no additional 3j may be multiplied into B. All primary m are even; independent STF checks include odd m.

## 2. Reconstruction and regularization

The second-order RW metric includes both linear reconstruction of ψ2 and quadratic lower-order metric terms. Transformation to asymptotic TT gauge contains the second-order gauge vector, the iterated first-order gauge term with coefficient 1/2, and its action on h1. This gauge coefficient is unrelated to the no-factorial perturbative expansion.

The regularized master Ψ2=ψ2+Υ uses four bilinear structures with Laurent coefficients Δ1,…,Δ4. Its source is Sreg=Sbare+Lout Υ. The coefficients remove unphysical growth for all incoming/outgoing combinations and fix the radiative TT strain at both orders. The v2 corrected reconstruction is essential: using an old QNM-only subtraction for arbitrary scattering would not suffice. The remaining cfree coefficients change regularization within its allowed family; their numerical invariance is tested.

In these regulated variables, the paper's Eq. (19) strain map holds at second as well as first order: A_strain,out=a_l(A_even−i A_odd), A_strain,in=a_l(A_even+i A_odd), a_l=sqrt[(l+2)!/(l−2)!]/2. The nonlinear metric/gauge terms are already included through Υ. Adding a second extra asymptotic quadratic correction to this amplitude would double count them.

## 3. Spin strain to real STF news

Let T_E=N_l(D_AD_B−q_AB D²/2)Y_lm, N_l=sqrt[2(l−2)!/(l+2)!], and mbar=(eθ−i eφ)/sqrt2. Direct contraction gives T_E mbar mbar= {}_{−2}Y_lm/sqrt2; its tensor L2 norm is one. `tests/p2v3_stf_spinweight.py` checks this for positive/negative/even/odd m and checks the tensor norm. The asymptotic metric is h_AB=r C_AB+… and C_AB mbar^A mbar^B=r(h+−i h×). Thus C_E=√2 A_strain and

    n_E(ω)=−iω √2 A_strain(ω)=−iω sqrt[(l+2)!/(2(l−2)!)] A_master(ω).

Both ∂u and ∂v give −iω. Incoming and outgoing radial derivatives have opposite signs; they do not change the time derivative rule. R_E=aout/ain. The prior DUALITY.tex uses a different master scale X=A_master/√2; its physical normalization formula remains valid with this explicit crosswalk. Do not identify X with the upstream Ψ.

For EEE, signed reality is A_lm(ω)*=(−1)^m A_l,−m(−ω); the conversion factor obeys F(−ω)=F(ω)*. The extracted B obeys the corresponding three-index reality relation. No spin-weight complex strain is treated as a real STF coefficient.

## 4. Exchange, factorials, and B

Write Nout=ε RJ+ε² B(J,J)+… . For two distinct parent tones, B(J,J) includes 2 B(J1,J2). Upstream Q with symmetry_factor=false is exchange-summed and gives the physical cross-tone amplitude A2=Q A1 A2. Consequently

    B_news(w1,w2) = i(w1+w2) Q(w1,w2) / [2√2 w1 w2].

There is no extra perturbative 2!; the displayed 2 is input exchange. On the diagonal the upstream single-tone convention has Q_single=Q_kernel/2. All T1–T4 parents are distinct. This expression is applied equally to the sum-frequency and the two independently solved difference-frequency channels. `tests/test_p2_news.py` checks an explicit two-tone strain/news example and signed reality.

For signed triad (2,2,w1),(2,2,w2),(4,−4,−w1−w2), let output k be the conjugate angular label and frequency −wk. Following CYCLIC_KERNEL.tex:

    Ck=−(−1)^mk R_lk(wk) B_news(wi,wj),    K=C1+C2+C3.

Every difference-frequency solve uses its actual mixed-sign inputs. The wrapper uses |wout| only for quadrature spacing/window widths, while retaining signed wout in the wave equation, source, Wronskian and conversion. Negative-output results are checked against a direct all-signs-reversed calculation. This does not infer feedback from an unrelated sum channel.

## 5. Green function and physical boundaries

The homogeneous solution h is unit ingoing at the future horizon, with 10th-order Frobenius initial data at r=2+10^{-rmin}. At infinity h=ain ein+aout eout, with unit outgoing eout and 30th-order asymptotic matching. No incoming second-order radiation is prescribed. With W=h ∂r*eout−eout ∂r*h=2iω ain,

    A2_master = ∫ h Sreg dr* / (2iω ain).

The integration measure in r is dr/f. Rescaling h by ch rescales both numerator and ain by ch. Rescaling either first-order homogeneous input multiplies both source and its incoming amplitude; physical Q remains unchanged. An additional rescaling of eout cancels between W and the final coefficient of unit eout. `tests/p2v3_green_rescaling.jl` exercises arbitrary complex scales on both parents and h; W is evaluated independently from local asymptotic eout and numerical h at three radii. The previous unit-incoming Python Green normalization fix remains historical, not the primary GR calculation.

Quadrature uses wavelength panels, with a leading 1/R tail subtraction from window averages at R/2 and R. Raw and extrapolated integrals are both retained. The tail estimator is checked with R=1000,2000,4000,8000, and source cutoff, quadrature order, tolerance, solver and regularization variations; it is not treated as an exact tail bound.

## 6. Domain audit and failed forbidden-channel execution

An attempted OOO execution at (l1,l2,lout)=(2,2,4) returned nonzero coefficients; raw values are preserved in `data/raw/p2/v3/bbb_control.csv` and MUST NOT be interpreted as physical GR BBB response. Investigation of `mma/OOO.nb` found `parity=-1` explicitly substituted for (−1)^(l1+l2+l), and the notebook's own TestZero routine multiplies by the parity projector. The generated coefficients are therefore formulas on the parity-allowed domain, not a general angular projector for forbidden inputs. The bare upstream API omits that domain check. EEE primary calls have even angular sum and are within their derivation domain.

The wrapper now rejects forbidden parity and invalid angular/zero-frequency labels. `tests/p2v3_domain_guard.jl` failed twice before the guard was added and passes afterward. This is input validation, not a fabricated zero experiment. For even-l BBB the exact parity selection rule gives B_BBB=0 and K_BBB=0 analytically. No independent full forbidden-source angular projection or axial metric-to-news numerical validation is claimed in this phase. The failed out-of-domain call is a solver-domain failure, not evidence against parity invariance or against the EEE result.
