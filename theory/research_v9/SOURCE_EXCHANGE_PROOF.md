# Physical input exchange for the actual full regularized EEE source

Date: 2026-12-04. All finite identities below have been executed with exact algebraic/rational arithmetic. This addresses an essential distinction: the default **full regulated source is not pointwise exchange-symmetric**, whereas its physical scattering amplitude is. A statement that a local counterterm is frequency-holomorphic would not suffice: a nonzero incoming counterterm amplitude could create an R_L(w) pole. The certificate below explicitly excludes that amplitude.

## 1. Exact bare-source symmetry

`src/p3_v9_bare_exchange.py` evaluates the four raw bilinear basis entries of the bare Einstein source and its parent-swapped expression, with all regulator coefficients set to zero. Arithmetic is in the exact localization of QQ(i,sqrt(2),sqrt(3),sqrt(5))[u,v,r] at the actual linear denominators. The angular factors are normalized by the common nonzero KK*JS000, with exact JS ratios.

For both (l1,l2,L)=(2,2,4) and (2,4,2), and all four basis pairs, the exact numerator of

    S_bare(l1,u;l2,v)-S_bare(l2,v;l1,u)

is zero. This is an identity in r,u,v, not a finite asymptotic test. The eight records are in `SOURCE_BARE_EXCHANGE_IDENTITIES.jsonl` and the raw log in `SOURCE_BARE_EXCHANGE_IDENTITIES.log`. The reversed (4,2,2) comparison is included in the second identity.

The physical m-dependent factor is unchanged under exchange: the Wigner permutation contributes (-1)^(l1+l2+L)=+1 in these EEE channels, and all remaining m dependence is in the common KK. Thus the normalized identity is the physical angular identity.

## 2. The regulator difference is an admissible decaying change

Let Q and Q_swapped be the polynomial regulator expressions defined in SOURCE_HORIZON_PROOF.md, after exchanging the parent value/derivative slots as well as labels/frequencies. Define delta Q=Q-Q_swapped. The exact effective logarithmic coefficient vector is

    (clog1,clog2,(u/v)clog2,-clog1/(uv)).

`src/p3_v9_tail_identity.py --exchange` proves this vector is exactly invariant under the same parent exchange, with slots 2 and 3 interchanged. Therefore the logarithmic commutator terms cancel exactly and

    S_full-S_full,swapped = L_w(delta Q), w=u+v.               (E1)

The executable also directly compares every polynomial regulator coefficient: **all** delta c[j,k] with k>=0 vanish identically. Consequently delta Cj=a_j/r+b_j/r^2, with frequency-rational a_j,b_j. This is an explicit member of the decaying admissible regulator class already proved in SOURCE_INFINITY_PROOF.md; it need not be parameterized by the original six free constants. The exact direct coefficient check excludes nondecaying incident amplitudes for arbitrary bounded parent value/derivative data, before using a Jost expansion. The fresh direct-check log is SOURCE_EXCHANGE_IDENTITIES_RECHECK.log.

As independent corroboration, the same executable substitutes finite, precision-tracked exact Jost expansions into delta Q, separately for (++),(--),(+-),(-+). For both angular comparisons all coefficients r^d with d>=0 vanish exactly. The propagated formal precision is 8, so no unavailable coefficient is treated as zero. Uniform exact Jost asymptotics then imply, in every direction sector,

    delta Q = exp(i(sigma1 u+sigma2 v)x) O(r^-1),             (E2)

with differentiated bounds. The incoming (--) and outgoing (++) statements are separately present in the certificate; neither is inferred by conjugation at complex frequencies. Records and logs are `SOURCE_EXCHANGE_IDENTITIES.jsonl` and `SOURCE_EXCHANGE_IDENTITIES.log`.

At the horizon both Q and Q_swapped have analytic EF-stripped amplitudes, because their coefficient functions are analytic at r=2 and every parent derivative is multiplied by f. Therefore exp(iwx)delta Q is analytic at the horizon.

## 3. Equality of the complete Green overlap and of physical news

Apply Green's identity to (E1):

    delta I = integral h_L(w)L_w(delta Q)dx
            = [h_L partial_x(delta Q)-(partial_x h_L)delta Q]_ends.

The horizon boundary term vanishes for Im w>-1/4 by the explicit O(y^(1-4iw)) formula in SOURCE_INFINITY_PROOF.md. At infinity it vanishes for real frequencies by (E2), and on the common continuation sheet by sectorwise damped contours and the zero-phase algebraic bound. Hence

    I(l1,u;l2,v)=I(l2,v;l1,u)                                (E3)

for the **complete** source. Parent normalization factors commute under exchange; the master-to-strain angular factor and the physical-news prefactor i w/(2 sqrt(2) u v) are symmetric. Therefore the physical bilinear B is exchange-symmetric.

This argument also verifies preservation of the physical incoming condition. Equation (E2) eliminates the order-r^0 incoming counterterm amplitude in the (--) sector, so it cannot induce a hidden R_L(w) contribution. It likewise eliminates the order-r^0 outgoing counterterm amplitude. Thus both input orderings use the same incoming/outgoing TT normalization and the same condition of no independent quadratic incoming radiation. This is why a single ordered-source overlap, with the fixed exchange-summed-to-bilinear convention, gives the physical residue; averaging incompatible incoming prescriptions is unnecessary.

## 4. Absolute TT normalization and its precise prior

The absolute reconstruction identity is the published Einstein metric-to-TT derivation, not an inference from E3. In the pinned source paper, Eq. (25) identifies the regulated master amplitudes with the leading TT metric coefficients for both incoming and outgoing waves; Eqs. (18)-(19) give the zero quadratic incoming condition and the strain conversion, while Eq. (32) is the Green overlap implemented here. These are the physical reconstruction conventions already used in the approved Phase2 source. [Bucciotti et al., Second-order scattering response of a Schwarzschild black hole, Secs. III-IV](https://arxiv.org/html/2609.20934).

The new exact calculations establish that this fixed normalization survives parent exchange and the actual free regulator choices. They do not claim arbitrary metric/gauge redefinitions or finite-part prescriptions preserve it. A nondecaying master transformation requires its explicit TT extraction correction and lies outside the decaying class proved here.
