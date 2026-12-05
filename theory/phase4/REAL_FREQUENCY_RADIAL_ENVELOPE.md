# Real-frequency radial envelope for the physical Schwarzschild homogeneous fields

This note derives a uniform **forward** bound for the actual l=2,4 Zerilli equation and its regular KS auxiliary basis. Exact rational potential/constant checks are executed in `data/raw/p4/real_frequency_envelope/attempt1/certificate.json`. The displayed ODE, energy and Volterra arguments carry the analytic proof; the algebra script alone does not prove them. The bounded-envelope independent review found no Critical/Important issue in this proof. Its exact reviewed text is preserved in `data/raw/p4/reviewed_proof_snapshots/index.json`.

The result does not supply an analytic-norm prior for unknown response operators, certify a numerical PDE solution, justify complex Bondi Bromwich inversion, or close a complete packet spectral remainder. No physical response class or frozen prediction is changed.

## 1. Fixed equation and statement

Use M=1, f=1−2/r, x=r+2 log(r/2−1), Fourier exp(−i omega t), lambda=(l−1)(l+2)/2 and L=l(l+1). The actual published even potential is V=f U, where

    U=2 lambda²(2lambda+3)/[3(lambda r+3)²]
        +2lambda/(3r²)+2/r³.

The exact algebra script independently reconstructs the literal VZ expression from the pinned published homogeneous solver and verifies this equality.

For a real nonzero omega, let u solve

    u_xx+(omega²−V)u=0,
    u~T exp(−i omega x) at the horizon,
    u~exp(−i omega x)+R exp(+i omega x) at infinity.

Thus u=h/A is normalized to unit incoming **master** amplitude, not unit incoming news. News/chi factors are retained separately when using this estimate. The conserved current gives |R|²+|T|²=1. In particular A is nonzero: a horizon-normalized solution with A=0 would have currents −omega and +omega|O|² at its two ends, which cannot agree. The asymptotic derivatives obey the corresponding differentiated radiation limits, as for the physical real-frequency Jost solutions.

**Radial envelope.** For every r>2 and every real omega!=0,

    |u| <= C_l,             C_2=17, C_4=29.                 (1)

Write the KS field and auxiliaries as

    Phi=exp[i omega(x−r)] u,
    Areg=exp[i omega(x−r)](u_x+i omega u)/f,
    P=Phi/(1−4i omega),
    zeta=(Areg−2 U_H P)/f,   U_H=U(2).

Here Areg is a radial combination, not the incoming Jost amplitude A. P is the physical causal horizon filter; zeta is the actual on-shell regular auxiliary basis, without free homogeneous auxiliary data. The bounds are

    |Phi| <= C_l,  |P| <= C_l,
    |Areg| <= C_l L/2,
    |Phi_r| <= C_l (L/2+|omega|),                         (2)
    |zeta| <= C_l U_H [(39+9L)/4+9|omega|].              (3)

These bounds include the regular horizon limits. U_H=27/28 for l2 and121/28 for l4. They do not assert analytic continuation of a real-frequency conjugation identity.

## 2. Specific properties of the actual potential

The positive rational decomposition above gives U>0, U'<0 and |U'|<=3U/r. Exact rational identities prove

    L/(2r²) <= U <= L/r²,              r>=2.              (4)

For example, the upper/lower differences for l2 are

    L/r²−U = 6(8r²+3r−3)/[r³(2r+3)²],
    U−L/(2r²) = 3(4r³−4r²+3r+6)/[r³(2r+3)²].

For l4 they are

    L/r²−U = 2(33r²+r−1)/[r³(3r+1)²],
    U−L/(2r²) = 2(45r³−3r²+4r+1)/[r³(3r+1)²].

Their shifted numerator/denominator coefficients at r=y+2 are positive, as certified exactly. Consequently V<=L f/r²<=L/27.

The numerator of V_r, after its positive denominator is cleared and r=y+2 is substituted, has descending coefficients

    l2: −96, −816, −2520, −2604, 2310, 5292;
    l4: −1080, −8046, −19782, −11298, 21294, 23716.

There is exactly one sign change. Descartes' rule gives one positive root counted with multiplicity, while the positive derivative at r=3 and negative derivative at r=4 bracket it. Hence V has one simple maximum at r_p in(3,4), rises from zero to it, then decreases to zero. Since f>0, monotonicity in r and x is equivalent. This specific positive single-barrier geometry is essential to the argument below.

## 3. Energy estimates in the allowed regions

It suffices to use k=|omega|. Define

    E=|u_x|²+(k²−V)|u|²,    E_x=−V_x |u|².              (5)

On the increasing side of the barrier, E<=E(−infinity)=2k²|T|²<=2k². On the decreasing side, E<=E(+infinity)=2k²(1+|R|²)<=4k². These statements follow by integrating the exact derivative; they do not assert E is positive in a forbidden region.

Where V<=k², they imply

    |u_x|<=sqrt(2)k on the inner side,
    |u_x|<=2k on the outer side.                         (6)

Where V<=k²/2, they additionally imply |u|<=2 on the inner side and |u|<=2sqrt(2) on the outer side. If k²>=2Vmax this covers the entire exterior, proving(1) immediately.

Otherwise there are two half-potential points V=k²/2, one on each side. The only remaining intervals are those between these half points and the turning points V=k², or the peak when no forbidden region exists.

## 4. Controlling travel lengths to the barrier

For the outer half point b, (4) implies k²/2=V(b)<=L/b², so b<=sqrt(2L)/k. The endpoint c on its inner side is either the outer turning point or the peak, hence c>=r_p>3. Since x(c)>x(3)>0 and log(z)<=z,

    k[x(b)−x(c)] < k x(b) < 2kb <=2sqrt(2L).

Integrating(6) from b toward c bounds |u| everywhere in that allowed segment by

    2sqrt(2)+4sqrt(2L).                                  (7)

For the inner half point a and its endpoint c, both radii lie in[2,4]. Write y=r−2 and V=y W, where W=U/r. Equation(4) gives

    L/128 <= W <= L/8 on[2,4].

The potential ratio V(c)/V(a) is at most2, so y_c/y_a<=32. Consequently

    x(c)−x(a) <=2+2log(32).

Since k²<2Vmax<=2L/27, integrating the inner derivative bound in(6) bounds |u| throughout that allowed segment by

    2+4sqrt(L/27)[1+log(32)].                            (8)

These estimates concern finite intervals for each k>0, but their right sides are uniform in k; no k-dependent lower cutoff is introduced.

If k²<Vmax, the remaining forbidden interval satisfies

    (|u|²)_xx=2|u_x|²+2(V−k²)|u|²>=0.

A convex function on this finite interval is bounded above by its endpoint maximum. Thus(7),(8) also control its entire interior. If k²>=Vmax, all points are allowed; split at the peak and apply the same inner/outer arguments. Equality at a turning point follows by continuity.

Finally 2sqrt(2)<3, sqrt(3)<7/4 and sqrt(10)<13/4 show that(7) is strictly below17 and29 for L=6 and20. The estimate log(32)<4 follows already from the first five positive terms of exp(4), whose sum is103/3>32. Since sqrt(6/27)<1/2 and sqrt(20/27)<1, (8) is below12 and22, respectively. All exterior regions are covered, proving(1). The proof works for either sign of a real omega; no nonreal reality identity is used.

## 5. Uniform radial derivative and regular auxiliary

Set v=u_x+i omega u. The homogeneous equation gives

    v_x=i omega v+V u.

The horizon-ingoing condition makes exp(−i omega x)v tend to zero as x→−infinity. Since V is integrable in x at that endpoint, its Volterra representation is

    v(x)=exp(i omega x) integral_(-infinity)^x exp(−i omega t)V(t)u(t)dt.

Using(1),(4), and dx=dr/f,

    |Areg(r)| <= C_l/f integral_2^r U(rho)d rho
        <= C_l L/f (1/2−1/r)=C_l L/2.

The exact identity Phi_r=Areg−i omega Phi proves(2).

To control zeta one must subtract its actual horizon cancellation, not bound its two singular terms separately. Put y=r−2. The same Volterra formula gives

    Areg(r)=(r/y) integral_0^y exp[i omega(y−z)]
                      (y/z)^(4i omega) U(2+z)Phi(2+z) dz.

For real omega the power has modulus1 and its integral is y/(1−4i omega). Subtracting the constant U_H Phi(r) yields exactly

    zeta = r U_H Phi(r)/(1−4i omega)
       +(r²/y²) integral_0^y (y/z)^(4i omega)
          {exp[i omega(y−z)]U(2+z)Phi(2+z)−U_H Phi(r)} dz.       (9)

On2<=r<=3, |U'|<=3U_H/2=:K and U<=U_H. Equations(1),(2), the fundamental theorem of calculus and |exp(i theta)−1|<=|theta| give the integrand bound

    C_l {U_H |omega|(y−z)+K z
                      +U_H(L/2+|omega|)(y−z)}.

Its integral is at most C_l y²[K+U_H L/2+2U_H|omega|]/2. Since r<=3, (9) proves

    |zeta|<=C_l U_H[(39+9L)/4+9|omega|].

For r>=3, f>=1/3 and the nonsingular triangle estimate gives

    |zeta|<=3C_l(L/2+2U_H).

For both specified l values, this constant is smaller than the constant term of the previous near-horizon bound, as checked exactly. This proves(3) globally. The cancellation in(9) also controls the horizon limit; no finite-radius cutoff or free auxiliary initial constant is used.

## 6. What this supplies and what it does not

The complete KS source's parent order p acts on chi_(p+1), with p+1>=0. For a physical separated parent whose incoming chi amplitude is one, its time jets therefore add powers |omega|^(p+1), while each horizon filter has multiplier modulus<=1. Basis0 is controlled by C_l and basis1 by(3). Combined with the345 exact radial coefficient integrals in RADIAL_COEFFICIENT_INTEGRABILITY.md, these give polynomial real-frequency bounds for each nonsoft stationary source-overlap term, including the output homogeneous factor C_L. They apply to actual homogeneous solutions, not to an arbitrary numerical field with commutation errors.

A full contracted packet bound still needs its physical normalization, the output retarded primitive, soft/distributional limits and the integration of the actual compact chi Fourier envelopes. Formally the reference news contributes g_l s² chi_hat(−s) and |R|<=1, which compensates a single output primitive1/s. Promoting this formal cancellation to a complete physical all-frequency remainder requires a justified limiting/pairing argument. That argument and the quantitative exterior spectral integration are not established by this note. The full soft/spectral remainder remains NOT_ESTABLISHED.

The result is restricted to actual real-frequency Schwarzschild homogeneous fields. It provides no upper-tube bound for the Bondi map and no uniform norm prior on the unknown inverse-response class. No nonresonant information-loss conclusion follows.

## Reproduction

```bash
python3 data/raw/p4/real_frequency_envelope/reproduce.py --out /tmp/bhti-fresh-real-frequency-envelope
```

The exact script checks the actual potential identity, exterior inequalities, unique peak geometry and every numerical constant used here. Fresh output and source hashes are separate from the original Phase3 certificates; no frozen file is modified.
