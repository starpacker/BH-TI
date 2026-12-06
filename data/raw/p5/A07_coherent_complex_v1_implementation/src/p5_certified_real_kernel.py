"""Actual EEE real-frequency kernel certification attempt, with explicit gaps.

Certifies canonical horizon/outgoing linear solutions and complete local
Einstein source values. With --full it also encloses the complete physical
three-cyclic kernel, including both feedbacks and all radial endpoints. The
conservative enclosure can contain zero and does not prove D2 regularity.
Never uses a pole proportionality identity.
"""
import argparse
import hashlib
import json
import math
import os
import resource
import sys
import time
from pathlib import Path
from flint import arb, acb, ctx
import p3_v9_jost_certificate as j
from p3_v9_overlap import polynomial, BallLaurent
from p3_v9_source import coefficients_eee, source_eee, source_sha256, PINNED_SHA256

ROOT = Path(__file__).resolve().parents[1]
I = acb(0, 1)


def _check(w, ell):
    if not w.imag.is_zero() or not abs(w.real).lower() > 0 or ell not in (2, 4):
        raise ValueError('requires nonzero real frequency box and ell2/4')


def _zero(e):
    return acb(arb(0, j.up(e)), arb(0, j.up(e)))


def horizon_state(w, ell, order=160, include_coefficients=False):
    """Frobenius n,p=f dn/dr at r=17/8; h=exp(-iwx)n, n(2)=1.

    Induction on the polynomial recurrence bounds |c_n| R^n by Cmax.
    For real w, |n-4iw|>=n, giving the stated denominator lower bound.
    """
    _check(w, ell)
    L = arb((ell-1)*(ell+2))/2
    rr = [acb(2), acb(1)]
    r2 = j.polymul(rr, rr)
    r3 = j.polymul(r2, rr)
    den = j.polymul([2*L+3, L], [2*L+3, L])
    A = j.polymul([acb(0), acb(1)], j.polymul(r2, den))
    B = j.polymul(j.polyadd([acb(4), acb(2)], [-2*I*w*v for v in r3]), den)
    C = j.polyadd([-2*L**2*(L+1)*v for v in r3],
                  j.polyadd([-6*L**2*v for v in r2], [-36*L-18, -18*L]))
    c = [acb(1)]
    for n in range(1, order+1):
        v = sum((A[k]*(n+1-k)*(n-k)*c[n+1-k] for k in range(2, len(A)) if n+1-k >= 0), acb(0))
        v += sum((B[k]*(n-k)*c[n-k] for k in range(1, len(B)) if n-k >= 0), acb(0))
        v += sum((C[k]*c[n-1-k] for k in range(len(C)) if n-1-k >= 0), acb(0))
        c.append(-v/(4*(2*L+3)**2*n*(n-4*I*w)))
    R = arb(1)/4
    major = sum((j.az(A[k])*R**(k-1) for k in range(2, len(A))), arb(0))
    major += sum((j.az(B[k])*R**k for k in range(1, len(B))), arb(0))/(order+1)
    major += sum((j.az(C[k])*R**(k+1) for k in range(len(C))), arb(0))/(order+1)**2
    lower = 4*(2*L+3)**2
    if not major < lower:
        raise ArithmeticError('real-frequency Frobenius majorant failed')
    cmax = max(j.az(v)*R**k for k, v in enumerate(c))
    u = arb(1)/8
    ratio = u/R
    en = j.up(cmax*ratio**(order+1)/(1-ratio))
    ep = j.up(cmax/R*ratio**order*((order+1)-order*ratio)/(1-ratio)**2/17)
    meta = dict(
        majorant=str(major), denominator_lower=str(lower), order=order,
        cauchy_radius=str(R), Cmax=str(cmax), remainder_n=str(en), remainder_p=str(ep))
    if include_coefficients:
        meta['coefficients'] = c
    return [polynomial(c, u)+_zero(en), polynomial([k*v for k, v in enumerate(c) if k], u)/17+_zero(ep)], meta


def _propagate(state, left, right, w, ell, sign, order=60):
    """Certified real-ray Taylor march with charged midpoint resets.

    Weighted l1 norm |n|+3|p| has logarithmic norm bounded by
    max(3|U|, |1/f|/3), since real-frequency diagonal is imaginary.
    """
    r = arb(left)
    end = arb(right)
    E = j.up(j.rounding(state[0])+3*j.rounding(state[1]))
    y = [j.mid(v) for v in state]
    L = arb((ell-1)*(ell+2))/2
    count = 0
    while r != end:
        direction = 1 if end > r else -1
        R = min(arb(1), (r-2)/2, r/2, (L*r+3)/(2*L))
        step = min(arb(1)/32, R/8, abs(end-r))
        dr = direction*step
        aa = 1+2/(r-2-R)
        uu = 2*L**2*(2*L+3)/(3*(L*r+3-L*R)**2)+2*L/(3*(r-R)**2)+2/(r-R)**3
        M = j.up(max(3*uu, aa/3+2*j.az(w)*aa))
        aa_coeff = [2*(-1)**k/(r-2)**(k+1)+(1 if k == 0 else 0) for k in range(order)]
        uu_coeff = [2*L**(k+2)*(2*L+3)*(-1)**k*(k+1)/(3*(L*r+3)**(k+2))
                    +2*L*(-1)**k*(k+1)/(3*r**(k+2))
                    +(-1)**k*(k+1)*(k+2)/r**(k+3) for k in range(order)]
        coeffs = [[y[0]], [y[1]]]
        for n in range(order):
            coeffs[0].append(sum((aa_coeff[k]*coeffs[1][n-k] for k in range(n+1)), acb(0))/(n+1))
            coeffs[1].append(sum((uu_coeff[k]*coeffs[0][n-k]+sign*2*I*w*aa_coeff[k]*coeffs[1][n-k]
                                  for k in range(n+1)), acb(0))/(n+1))
        rem = j.up((M*R).exp()*j.norm(y)*(step/R)**(order+1)/(1-step/R))
        lo = min(r, r+dr)
        U = 2*L**2*(2*L+3)/(3*(L*lo+3)**2)+2*L/(3*lo**2)+2/lo**3
        lognorm = j.up(max(3*U, (1+2/(lo-2))/3))
        z = [polynomial(c, dr) for c in coeffs]
        E = j.up((step*lognorm).exp()*E+rem+j.rounding(z[0])+3*j.rounding(z[1]))
        y = [j.mid(v) for v in z]
        r += dr
        count += 1
    return [y[0]+_zero(E), y[1]+_zero(E/3)], dict(steps=count, weighted_error=str(E), order=order)


def outgoing_state(w, ell, radius=80, order=40):
    """Unit outgoing m,p=f m_r at real r=radius, with Volterra residual bound.

    For real w, the outgoing Volterra kernel has modulus <=1/|w|.
    U=V/f and dx=dr/f give JV=int_R^inf |U|dr. The polynomial
    residual H=f Prr+f' Pr+2iw Pr-U P has JE=int|H|dr.
    Thus |m-P|<=exp(JV/|w|)*JE/|w| and |p-pP|<=JE+JV*|m-P|.
    Asymptotic series convergence is not assumed.
    """
    _check(w, ell)
    L = arb((ell-1)*(ell+2))/2
    R = arb(radius)
    if not R > 3:
        raise ValueError('outgoing real boundary must exceed3')
    # Exact Arb recurrence; imported mpmath helper is intentionally not used.
    U = [acb(0)]*(order+2)
    for k in range(order):
        U[k+2] = 2*(2*L+3)/3*(-1)**k*(k+1)*(3/L)**k
    U[2] += 2*L/3
    U[3] += 2
    a = [acb(1)]
    for n in range(1, order+1):
        v = sum((U[k]*a[n+1-k] for k in range(2, n+2)), acb(0))
        a.append((n*(n-1)*a[n-1]-(2*n*(n-2)*a[n-2] if n >= 2 else 0)-v)/(2*I*w*n))
    base = [acb(0)]*(order+4)
    for n, v in enumerate(a):
        base[n+2] += (n*(n+1)-2*L/3)*v
        base[n+3] += (-2*n*(n+2)-2)*v
        base[n+1] -= 2*I*w*n*v
    residual = j.polymul(base, [L**2, 6*L, arb(9)])
    for n, v in enumerate(a):
        residual[n+2] -= 2*L**2*(2*L+3)/3*v
    JE = arb(0)
    for n, v in enumerate(residual):
        if n >= 2:
            JE += j.az(v)*R**(1-n)/(L**2*(n-1))
        elif not v.is_zero():
            raise ArithmeticError('nonintegrable outgoing residual')
    JV = (2*(2*L+3)/3+2*L/3)/R+1/R**2
    mu = abs(w.real).lower()
    em = j.up((JV/mu).exp()*JE/mu)
    ep = j.up(JE+JV*em)
    val = sum((v/R**n for n, v in enumerate(a)), acb(0))
    der = (1-2/R)*sum((-n*v/R**(n+1) for n, v in enumerate(a)), acb(0))
    return [val+_zero(em), der+_zero(ep)], dict(radius=radius, order=order, residual_integral=str(JE),
        potential_integral_bound=str(JV), real_frequency_lower=str(mu), remainder_m=str(em), remainder_p=str(ep))


def source_matrix_tail_bound(angles, magnetic, u, v, exterior=80, arcs=64, terms=28):
    """Actual rational source matrix exterior bound, all four raw entries.

    Pinned raw-basis identities remove all powers below z^2 exactly. Source
    spatial poles (r=0,2 and negative Zerilli poles) lie outside |z|<=1/32;
    see the approved SOURCE_INFINITY_PROOF.md section10 and
    INFINITY_TAIL_BOUND.md. No empirical small residual is called a zero.
    Cauchy controls every omitted rational Taylor coefficient. This is a
    convergent rational source expansion, not a convergent Jost expansion.
    """
    path = ROOT/'theory/research_v9/SOURCE_RAW_BASIS_IDENTITIES.jsonl'
    identities = [json.loads(line) for line in path.read_text().splitlines()]
    matching = [r for r in identities if r['angles'] == list(angles)
                and r.get('status') == 'EXACT_RATIONAL_IDENTITY_VERIFIED'
                and not r['forbidden_coefficients'] and r['precision'] >= 2
                and r['source_sha256'] == source_sha256()]
    if {tuple(r['basis']) for r in matching} != {(0,0), (0,1), (1,0), (1,1)}:
        raise ArithmeticError('missing pinned exact raw source identities')
    if angles not in ((2,2,4), (2,4,2), (4,2,2)):
        raise ValueError('uncertified angular radial pole inventory')
    cf = coefficients_eee(*angles, *magnetic, u, v, backend='acb')
    radius = arb(1)/32
    R = arb(exterior)
    ratio = 1/(R*radius)
    if not ratio < 1:
        raise ValueError('exterior must lie inside certified source Taylor disk')
    basis = [(1,0,1,0), (1,0,0,1), (0,1,1,0), (0,1,0,1)]
    bounds = []
    entries = []
    zformal = BallLaurent({1:1})
    for values in basis:
        jet = source_eee(cf, *values, 1/zformal)
        if jet.precision < terms:
            raise ArithmeticError('insufficient tracked rational source precision')
        if any(not c.contains(0) for k,c in jet.terms.items() if k < 2):
            raise ArithmeticError('interval source contradicts exact raw identity')
        M = arb(0)
        for k in range(arcs):
            theta0 = 2*arb.pi()*(2*k+1)/(2*arcs)
            theta = arb(theta0.mid(), j.up(theta0.rad()+arb.pi()/arcs))
            z = radius*(I*theta).exp()
            val = source_eee(cf, *values, 1/z)/(z*z)
            if not val.is_finite():
                raise ArithmeticError('source Cauchy boundary enclosure failed')
            M = max(M, j.az(val))
        point = sum((j.az(jet.terms.get(k, acb(0)))*R**(2-k) for k in range(2,terms)), arb(0))
        point += M*ratio**(terms-2)/(1-ratio)
        integral = sum((j.az(jet.terms.get(k, acb(0)))*R**(1-k)/(k-1) for k in range(2,terms)), arb(0))
        remainder = M*radius**(2-terms)*R**(1-terms)/((terms-1)*(1-ratio))
        bounds.append(j.up(point))
        entries.append(dict(basis=list(values), source_times_r2_bound=str(j.up(point)),
            source_absolute_integral_bound=str(j.up(integral+remainder)),
            cauchy_boundary_bound=str(M), cauchy_integral_remainder=str(j.up(remainder)),
            coefficients={str(k):str(jet.terms.get(k, acb(0))) for k in range(2,terms)}))
    return bounds, dict(status='CERTIFIED_FULL_RATIONAL_SOURCE_MATRIX_EXTERIOR_BOUNDS',
        exterior_radius=exterior, cauchy_radius=str(radius), terms=terms, arcs=arcs,
        exact_source_sign_identity_count=4, exact_raw_identity_artifact=str(path),
        exact_raw_identity_sha256=hashlib.sha256(path.read_bytes()).hexdigest(), entries=entries)


def horizon_overlap_bounds(freqs, order=160, arcs=64):
    """Absolute actual omitted horizon overlap, 0<r-2<=1/8.

    Full EF-stripped source/y is analytic by pinned exact horizon identities.
    A Cauchy circle at |y|=3/16 bounds it on the entire omitted interval.
    The real-frequency extracted phases have modulus one, including y^-4iw.
    """
    ells = [2,2,4]
    ms = [2,2,-4]
    path = ROOT/'theory/research_v9/SOURCE_HORIZON_IDENTITIES.jsonl'
    identities = [json.loads(line) for line in path.read_text().splitlines()]
    coeff = []
    cmax = []
    for w,ell in zip(freqs,ells):
        _,meta = horizon_state(w,ell,order,include_coefficients=True)
        coeff.append(meta['coefficients'])
        cmax.append(arb(meta['Cmax']))
    R = arb(1)/4
    circle = arb(3)/16
    eps = arb(1)/8
    bounds = []
    records = []
    for target in range(3):
        left,right = [k for k in range(3) if k != target]
        angles = [ells[left],ells[right],ells[target]]
        if not any(row['angles']==angles and row.get('status')=='EXACT_RATIONAL_IDENTITY_VERIFIED'
                   and row['source_sha256']==source_sha256() and not row['forbidden_coefficients']
                   for row in identities):
            raise ArithmeticError('missing exact full horizon identity')
        cf = coefficients_eee(*angles,ms[left],ms[right],freqs[left],freqs[right],backend='acb')
        M = arb(0)
        for k in range(arcs):
            theta0 = 2*arb.pi()*(2*k+1)/(2*arcs)
            theta = arb(theta0.mid(),j.up(theta0.rad()+arb.pi()/arcs))
            y = circle*(I*theta).exp()
            ratio = j.az(y)/R
            if not ratio < 1:
                raise ArithmeticError('horizon source arc outside Frobenius disk')
            states = []
            for index in (left,right):
                c = coeff[index]
                en = j.up(cmax[index]*ratio**(order+1)/(1-ratio))
                ed = j.up(cmax[index]/R*ratio**order*((order+1)-order*ratio)/(1-ratio)**2)
                n = polynomial(c,y)+_zero(en)
                dn = polynomial([j*v for j,v in enumerate(c) if j],y)+_zero(ed)
                states.append((n,dn-I*freqs[index]*(2+y)/y*n))
            value = source_eee(cf,*states[0],*states[1],2+y)/y
            if not value.is_finite():
                raise ArithmeticError('nonfinite horizon Cauchy source bound')
            M = max(M,j.az(value))
        no = cmax[target]/(1-eps/R)
        bound = j.up(eps*(2+eps)*no*M)
        bounds.append(bound)
        records.append(dict(target_index=target,overlap_modulus_bound=str(bound),
            endpoint_epsilon=str(eps),cauchy_circle=str(circle),arcs=arcs,source_divided_by_y_bound=str(M),
            identity_artifact=str(path),identity_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return bounds,records


def finite_overlaps(freqs, end=80, max_step='0.125', order=60, horizon_order=160):
    """Validated interval range integration on the actual finite real ray.

    Each complete integrand range on a panel is multiplied by the exact
    panel length. This needs no empirical quadrature remainder. It is
    deliberately conservative and may yield a broad, zero-containing ball.
    """
    ells = [2,2,4]
    ms = [2,2,-4]
    states = [horizon_state(w,ell,horizon_order)[0] for w,ell in zip(freqs,ells)]
    errors = [j.up(j.rounding(y[0])+3*j.rounding(y[1])) for y in states]
    states = [[j.mid(v) for v in y] for y in states]
    cfs = []
    for target in range(3):
        left,right = [k for k in range(3) if k != target]
        cfs.append(coefficients_eee(ells[left],ells[right],ells[target],ms[left],ms[right],freqs[left],freqs[right],backend='acb'))
    totals = [acb(0),acb(0),acb(0)]
    r = arb(17)/8
    endpoint = arb(end)
    panels = 0
    started = time.time()
    while r < endpoint:
        R = min(arb(1),(r-2)/2,r/2)
        h = min(arb(max_step),R/8,endpoint-r)
        interval = acb(arb((r+h/2).mid(),j.up(h/2+(r+h/2).rad())))
        drange = acb(arb(h/2,j.up(h/2)))
        ranges = []
        next_states = []
        next_errors = []
        for index,(w,ell,y,E) in enumerate(zip(freqs,ells,states,errors)):
            L = arb((ell-1)*(ell+2))/2
            aa = [2*(-1)**k/(r-2)**(k+1)+(1 if k==0 else 0) for k in range(order)]
            uu = [2*L**(k+2)*(2*L+3)*(-1)**k*(k+1)/(3*(L*r+3)**(k+2))
                  +2*L*(-1)**k*(k+1)/(3*r**(k+2))+(-1)**k*(k+1)*(k+2)/r**(k+3) for k in range(order)]
            a = [[y[0]],[y[1]]]
            for n in range(order):
                a[0].append(sum((aa[k]*a[1][n-k] for k in range(n+1)),acb(0))/(n+1))
                a[1].append(sum((uu[k]*a[0][n-k]+2*I*w*aa[k]*a[1][n-k] for k in range(n+1)),acb(0))/(n+1))
            am = 1+2/(r-2-R)
            um = 2*L**2*(2*L+3)/(3*(L*r+3-L*R)**2)+2*L/(3*(r-R)**2)+2/(r-R)**3
            M = j.up(max(3*um,am/3+2*j.az(w)*am))
            rem = j.up((M*R).exp()*j.norm(y)*(h/R)**(order+1)/(1-h/R))
            range_error = j.up((M*h).exp()*E+rem)
            ranges.append([polynomial(a[0],drange)+_zero(range_error),polynomial(a[1],drange)+_zero(range_error/3)])
            U0 = uu[0]
            lognorm = j.up(max(3*U0,(1+2/(r-2))/3))
            nxt = [polynomial(c,h) for c in a]
            next_errors.append(j.up((h*lognorm).exp()*E+rem+j.rounding(nxt[0])+3*j.rounding(nxt[1])))
            next_states.append([j.mid(v) for v in nxt])
        f = 1-2/interval
        x = interval+2*(interval/2-1).log()
        for target in range(3):
            left,right = [k for k in range(3) if k != target]
            nl,pl = ranges[left]; nr,pr = ranges[right]
            source = source_eee(cfs[target],nl,(pl-I*freqs[left]*nl)/f,nr,(pr-I*freqs[right]*nr)/f,interval)
            value = ranges[target][0].conjugate()*source*(2*I*freqs[target]*x).exp()/f
            if not value.is_finite():
                raise ArithmeticError('nonfinite validated finite radial source panel')
            totals[target] += h*value
        states = next_states
        errors = next_errors
        r += h
        panels += 1
    return totals,dict(status='CERTIFIED_FINITE_REAL_RADIAL_INTERVAL_INTEGRALS',
        left='17/8',right=str(endpoint),panels=panels,max_step=max_step,taylor_order=order,
        elapsed_seconds=time.time()-started,endpoint_weighted_errors=[str(e) for e in errors],
        method='Exact panel length times validated whole-panel integrand range; all Taylor, field, input-box and rounding errors enclosed.')


def certify(radius='0', order=100, outgoing=False, tails=False, full=False):
    started = time.time()
    if source_sha256() != PINNED_SHA256:
        raise ArithmeticError('complete Einstein source pin mismatch')
    rad = arb(radius)
    if not rad >= 0 or not rad < arb('0.001'):
        raise ValueError('requires narrow nonnegative real radius')
    a = acb(arb('0.23', rad))
    b = acb(arb('0.41', rad))
    # Dependent exact closure: c=-(a+b); rectangular interval overencloses it.
    freqs = [a, b, -(a+b)]
    ells = [2, 2, 4]
    ms = [2, 2, -4]
    states = []
    records = []
    linear = []
    for w, ell in zip(freqs, ells):
        state, meta = horizon_state(w, ell, order=order)
        state, march = _propagate(state, arb(17)/8, 3, w, ell, 1)
        states.append(state)
        records.append(dict(omega=str(w), ell=ell, horizon_frobenius=meta, propagation=march,
                            state_at_r3=[str(v) for v in state]))
        if outgoing:
            out, init = outgoing_state(w, ell)
            out, omarch = _propagate(out, 80, 3, w, ell, -1)
            n, p = state
            m, q = out
            x = arb(3)+2*(arb(3)/2-1).log()
            # h=e^-iwx n=Ain e^-iwx conj(m)+Aout e^iwx m.
            # W(h,Fplus)=n(q+iwm)-(p-iwn)m=2iw Ain.
            Ain = (n*q-p*m+2*I*w*n*m)/(2*I*w)
            Aout = ((p-I*w*n)*m.conjugate()-n*(q.conjugate()-I*w*m.conjugate()))/(2*I*w)*( -2*I*w*x).exp()
            linear.append(dict(omega=str(w), ell=ell, outgoing_initialization=init, propagation=omarch,
                outgoing_state_at_r3=[str(v) for v in out], Ain=str(Ain), Aout=str(Aout),
                incoming_amplitude_excludes_zero=not Ain.contains(0),
                physical_news_map=str(-I*w*arb(math.factorial(ell+2)//(2*math.factorial(ell-2))).sqrt()),
                flux_balance_residual=str(abs(Ain)**2-abs(Aout)**2-1)))
    sources = []
    exterior_tails = []
    f = arb(1)/3
    for target in range(3):
        left, right = [k for k in range(3) if k != target]
        cf = coefficients_eee(ells[left], ells[right], ells[target], ms[left], ms[right], freqs[left], freqs[right], backend='acb')
        nl, pl = states[left]
        nr, pr = states[right]
        value = source_eee(cf, nl, (pl-I*freqs[left]*nl)/f, nr, (pr-I*freqs[right]*nr)/f, acb(3))
        if not value.is_finite():
            raise ArithmeticError('nonfinite complete EEE source enclosure')
        sources.append(dict(target_index=target, parent_indices=[left, right],
            output_ell=ells[target], output_m=-ms[target], output_omega=str(-freqs[target]),
            source_at_r3=str(value), stripped_exponential='exp(-i*(omega_left+omega_right)*x)'))
        if outgoing:
            from p3_v9_overlap import parse_acb_ball
            scale = acb(1)
            for k in (left, right):
                ain = parse_acb_ball(linear[k]['Ain'])
                if ain.contains(0):
                    raise ArithmeticError('physical incoming normalization unresolved')
                g = -I*freqs[k]*arb(math.factorial(ells[k]+2)//(2*math.factorial(ells[k]-2))).sqrt()
                scale *= g*ain
            x = arb(3)+2*(arb(3)/2-1).log()
            sources[-1]['physical_unit_incoming_news_source_at_r3'] = str(
                value*(-I*(freqs[left]+freqs[right])*x).exp()/scale)
            sources[-1]['normalized_source_scope'] = 'Complete local master-equation source for two parents of unit physical incoming-news Fourier coefficient; not outgoing news.'
        if tails:
            if not outgoing:
                raise ValueError('source tails require certified outgoing/scattering fields')
            from p3_v9_overlap import parse_acb_ball
            angles = (ells[left], ells[right], ells[target])
            _, matrix = source_matrix_tail_bound(angles, (ms[left], ms[right]), freqs[left], freqs[right])
            values = []
            derivatives = []
            amplitude_pairs = []
            for k in range(3):
                ain = j.az(parse_acb_ball(linear[k]['Ain']))
                aout = j.az(parse_acb_ball(linear[k]['Aout']))
                Jv = arb(linear[k]['outgoing_initialization']['potential_integral_bound'])
                mu = abs(freqs[k].real).lower()
                N = j.up((Jv/mu).exp())
                values.append(j.up(N*(ain+aout)))
                derivatives.append(j.up(N*(ain+aout)*(j.az(freqs[k])+Jv)/(1-arb(2)/80)))
                amplitude_pairs.append((ain, aout))
            raw_integrals = [arb(e['source_absolute_integral_bound']) for e in matrix['entries']]
            total = values[target]/(1-arb(2)/80)*(
                raw_integrals[0]*values[left]*values[right]
                +raw_integrals[1]*values[left]*derivatives[right]
                +raw_integrals[2]*derivatives[left]*values[right]
                +raw_integrals[3]*derivatives[left]*derivatives[right])
            sectors = []
            for so in (-1,1):
                for s1 in (-1,1):
                    for s2 in (-1,1):
                        tau = (so+s1)*freqs[left]+(so+s2)*freqs[right]
                        weight = amplitude_pairs[target][int(so == 1)]*amplitude_pairs[left][int(s1 == 1)]*amplitude_pairs[right][int(s2 == 1)]
                        sectors.append(dict(signs=[so,s1,s2], tau=str(tau), amplitude_modulus_product_bound=str(j.up(weight))))
            exterior_tails.append(dict(target_index=target,
                status='CERTIFIED_ABSOLUTE_FULL_EIGHT_SECTOR_REAL_INFINITY_TAIL',
                overlap_modulus_bound=str(j.up(total)), exterior_radius=80,
                source_matrix=matrix, sectors=sectors,
                method='Absolute real-ray integration, |exp(i*tau*x)|=1; exact raw O(r^-2) source identities, convergent rational Laurent/Cauchy remainder, exact Jost Volterra amplitude bounds. No sign sector omitted.'))
    full_result = {}
    if full:
        if not tails:
            raise ValueError('full kernel requires both outgoing fields and certified tails')
        from p3_v9_overlap import parse_acb_ball
        horizon_bounds,horizon_records = horizon_overlap_bounds(freqs,order=order)
        finite,finite_meta = finite_overlaps(freqs,horizon_order=order)
        channels = []
        K = acb(0)
        for target in range(3):
            left,right = [k for k in range(3) if k != target]
            u,v = freqs[left],freqs[right]
            w = -freqs[target]
            overlap = finite[target]+_zero(horizon_bounds[target]+arb(exterior_tails[target]['overlap_modulus_bound']))
            ain_left = parse_acb_ball(linear[left]['Ain'])
            ain_right = parse_acb_ball(linear[right]['Ain'])
            ain_target = parse_acb_ball(linear[target]['Ain'])
            aout_target = parse_acb_ball(linear[target]['Aout'])
            D = 2*I*w*ain_target.conjugate()
            if any(z.contains(0) for z in (D,ain_left,ain_right)):
                raise ArithmeticError('full physical kernel divisor unresolved')
            gs = [arb(math.factorial(ell+2)//(2*math.factorial(ell-2))).sqrt() for ell in ells]
            B = I*w*gs[target]*overlap/(2*u*v*gs[left]*gs[right]*D*ain_left*ain_right)
            reflection = aout_target/ain_target
            C = -reflection*B
            K += C
            channels.append(dict(target_index=target,finite_overlap=str(finite[target]),
                complete_overlap=str(overlap),D_out=str(D),B=str(B),reflection=str(reflection),C=str(C)))
        full_result = dict(status='CERTIFIED_COMPLETE_REAL_EEE_KERNEL_ENCLOSURE',
            K=str(K),nonzero_certified=not K.contains(0),channels=channels,
            horizon_endpoints=horizon_records,finite_radial=finite_meta,
            physical_normalization='B=i*w*g_out*I/(2*u*v*g1*g2*D_out*Ain1*Ain2); C=-R(reference)*B; K=sum(C); g_l=sqrt((l+2)!/[2(l-2)!]).',
            normalization_reference='src/p4_complex_absorption.py: Q=atoh_ratio*I/(D*Ain1*Ain2), B=i*w*Q/(2*sqrt(2)*u*v)',
            scope='A possibly broad interval enclosure of the actual full real-frequency cyclic kernel, including both feedbacks and all endpoints. A zero-containing enclosure does not certify a nonzero signal or the D2 packet derivative.')
    return dict(status='CERTIFIED_COMPLETE_REAL_EEE_KERNEL_ENCLOSURE' if full else 'CERTIFIED_REAL_FREQUENCY_LINEAR_AND_LOCAL_EEE_INTERMEDIATE',
        full_physical_kernel_certified=full, elapsed_seconds=time.time()-started, bits=ctx.prec,
        parameter_radius=str(rad), exact_center=['0.23', '0.41', '-0.64'], closure='omega3=-(omega1+omega2)',
        source_sha256=source_sha256(), implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        dependency_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [ROOT/'src/p3_v9_source.py', ROOT/'src/p3_v9_overlap.py',
                      ROOT/'src/p3_v9_jost_certificate.py', ROOT/'configs/p5_preregister.yaml']},
        horizon_basis='unit canonical ingoing master amplitude at horizon, zero independent homogeneous admixture',
        horizon_fields=records, outgoing_linear=linear, cyclic_sources=sources,
        certified_exterior_tails=exterior_tails,
        complete_kernel=full_result,
        unresolved=[*([] if full else ['full radial source integrals in all three cyclic channels']),
            *([] if tails else ['all signed exterior sectors and rigorously integrated infinity source tails']),
            *([] if full else ['omitted near-horizon source integrals for all channels',
            'physical unit-incoming-news quadratic response and cyclic contraction']),
            'D2 finite-packet derivative'],
        existing_upper_ray_tail_obstruction=dict(
            formula='kappa=2*(omega.real.lower()-2*abs(omega).upper()/T), T=80',
            kappa_at_negative_parent=str(2*(freqs[2].real.lower()-2*j.az(freqs[2])/80)),
            required_positive_threshold=str((1+arb(2)/80)/3),
            consequence='The approved p3 upper-ray forward-damping inequality fails for the negative-frequency feedback parent; its pole-specific source-tail certificate cannot be applied.',
            required_extension='Replaced here, when --tails is used, by all8-sector absolute real-ray source-tail bounds. Sharper signed moments remain optional.'),
        scope='Full kernel enclosure, with no nonzero or packet-derivative claim.' if full else 'Local full Einstein source on certified canonical horizon fields. Not outgoing Bondi news or a kernel enclosure.')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--radius', default='1e-30')
    p.add_argument('--bits', type=int, default=384)
    p.add_argument('--order', type=int, default=160)
    p.add_argument('--outgoing', action='store_true')
    p.add_argument('--tails', action='store_true')
    p.add_argument('--full', action='store_true')
    p.add_argument('--out', required=True)
    args = p.parse_args()
    ctx.prec = args.bits
    result = certify(args.radius, args.order, args.outgoing, args.tails, args.full)
    usage = resource.getrusage(resource.RUSAGE_SELF)
    result['resources'] = dict(user_seconds=usage.ru_utime, system_seconds=usage.ru_stime,
        maxrss_KiB=usage.ru_maxrss, threads=1,
        thread_environment={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS']},
        command=sys.argv, python_version=sys.version)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ['status','full_physical_kernel_certified','elapsed_seconds','resources']},indent=2))
    if result['complete_kernel']:
        print(json.dumps({k:result['complete_kernel'][k] for k in ['K','nonzero_certified']},indent=2))
