"""Ball exclusion of the l=2 parent pole at z=q4-1/4.

Uses the same Cauchy/Volterra certificate as p3_v9_jost_certificate, with
the actual l=2 potential. No tabulated resonance locations are assumed.
"""
import json
import time
import sys
import hashlib
from pathlib import Path
from flint import acb, arb, ctx
import p3_v9_jost_certificate as j

ctx.prec = 384
I = acb(0, 1)
L = arb(2)


def ucoeff(r, k):
    return (2*L**(k+2)*(2*L+3)*(-1)**k*(k+1)/(3*(L*r+3)**(k+2))
            + 2*L*(-1)**k*(k+1)/(3*r**(k+2))
            + (-1)**k*(k+1)*(k+2)/r**(k+3))


def horizon(z, N=160):
    rr = [acb(2), acb(1)]
    r2 = j.polymul(rr, rr)
    r3 = j.polymul(r2, rr)
    den = j.polymul([acb(7), acb(2)], [acb(7), acb(2)])
    A = j.polymul([acb(0), acb(1)], j.polymul(r2, den))
    B = j.polymul(j.polyadd([acb(4), acb(2)], [-2*I*z*v for v in r3]), den)
    C = j.polyadd([-24*v for v in r3],
                 j.polyadd([-24*v for v in r2], [acb(-90), acb(-36)]))
    c = [acb(1)]
    for n in range(1, N+1):
        v = sum((A[k]*(n+1-k)*(n-k)*c[n+1-k]
                 for k in range(2, len(A)) if n+1-k >= 0), acb(0))
        v += sum((B[k]*(n-k)*c[n-k]
                  for k in range(1, len(B)) if n-k >= 0), acb(0))
        v += sum((C[k]*c[n-1-k]
                  for k in range(len(C)) if n-1-k >= 0), acb(0))
        c.append(-v/(196*n*(n-4*I*z)))
    R = arb(1)/4
    major = (sum((j.az(A[k])*R**(k-1) for k in range(2, len(A))), arb(0))
             + sum((j.az(B[k])*R**k for k in range(1, len(B))), arb(0))/(N+1)
             + sum((j.az(C[k])*R**(k+1) for k in range(len(C))), arb(0))/(N+1)**2)
    lower = 196*(1-4*j.az(z.imag)/(N+1))
    if not major < lower:
        raise ArithmeticError('horizon majorant failed')
    cm = max(j.az(v)*R**k for k, v in enumerate(c))
    u = arb(1)/8
    nval = sum((v*u**k for k, v in enumerate(c)), acb(0))
    p = (arb(1)/17)*sum((k*v*u**(k-1) for k, v in enumerate(c) if k), acb(0))
    ratio = u/R
    en = cm*ratio**(N+1)/(1-ratio)
    enp = cm/R*ratio**N*((N+1)-N*ratio)/(1-ratio)**2/17
    error = j.up(en+3*enp+j.rounding(nval)+3*j.rounding(p))
    return [j.mid(nval), j.mid(p)], error, {'majorant': str(major), 'denominator_lower': str(lower)}


def outgoing(z, T=80, N=50):
    U = [acb(0)]*(N+2)
    for k in range(N):
        U[k+2] = 2*(2*L+3)/3*(-1)**k*(k+1)*(3/L)**k
    U[2] += 2*L/3
    U[3] += 2
    a = [acb(1)]
    for n in range(1, N+1):
        v = sum((U[k]*a[n+1-k] for k in range(2, n+2)), acb(0))
        a.append((n*(n-1)*a[n-1]-(2*n*(n-2)*a[n-2] if n >= 2 else 0)-v)/(2*I*z*n))
    r = acb(3, T)
    m = sum((v/r**k for k, v in enumerate(a)), acb(0))
    p = (1-2/r)*sum((-k*v/r**(k+1) for k, v in enumerate(a)), acb(0))
    base = [acb(0)]*(N+4)
    for k, v in enumerate(a):
        base[k+2] += (k*(k+1)-2*L/3)*v
        base[k+3] += (-2*k*(k+2)-2)*v
        base[k+1] += -2*I*z*k*v
    residual = j.polymul(base, [acb(L**2), acb(6*L), acb(9)])
    for k, v in enumerate(a):
        residual[k+2] -= 2*L**2*(2*L+3)/3*v
    JE = arb(0)
    for k, v in enumerate(residual):
        if k >= 2:
            JE += j.az(v)*arb(T)**(1-k)/(L**2*(k-1))
        elif not v.is_zero():
            raise ArithmeticError('nonintegrable residual')
    # U2 < 20/t^2+2/t^3 on r=3+it, |2z| denominator >=2*.54.
    JV = arb(20)/T+arb(1)/T**2
    mu = arb('.50')
    em = (JV/mu).exp()*JE/mu
    ep = JE+JV*em
    error = j.up(em+3*ep+j.rounding(m)+3*j.rounding(p))
    return [j.mid(m), j.mid(p)], error, {'residual_integral': str(JE)}


def step(y, r, dr, z, sign, N=50):
    R = min(arb(1), abs(r-2).lower()/2, abs(r).lower()/2, abs(2*r+3).lower()/4)
    h = j.az(dr)
    if not h/R < arb('.2'):
        raise ArithmeticError('Taylor step too large')
    am = 1+2/(abs(r-2).lower()-R)
    um = (arb(56)/3/(abs(2*r+3).lower()-2*R)**2
          + arb(4)/3/(abs(r).lower()-R)**2+2/(abs(r).lower()-R)**3)
    M = max(j.up(3*um), j.up(am/3+2*j.az(z)*am))
    rem = (M*R).exp()*j.norm(y)*(h/R)**(N+1)/(1-h/R)
    aa = [2*(-1)**k/(r-2)**(k+1)+(1 if k == 0 else 0) for k in range(N)]
    uu = [ucoeff(r, k) for k in range(N)]
    ys = [[y[0]], [y[1]]]
    for n in range(N):
        ys[0].append(sum((aa[k]*ys[1][n-k] for k in range(n+1)), acb(0))/(n+1))
        ys[1].append(sum((uu[k]*ys[0][n-k]+sign*2*I*z*aa[k]*ys[1][n-k]
                          for k in range(n+1)), acb(0))/(n+1))
    out = []
    for coeff in ys:
        v = coeff[-1]
        for x in reversed(coeff[:-1]):
            v = v*dr+x
        out.append(v)
    # Exact rectangular enclosure of the straight segment, including z ball.
    rc = r+dr/2
    rb = acb(arb(rc.real.mid(), j.up(abs(dr.real)/2)), arb(rc.imag.mid(), j.up(abs(dr.imag)/2)))
    ar = rb/(rb-2)
    diag = ((dr/h)*sign*2*I*z*ar).real.upper()
    lognorm = max(j.up(3*j.az(ucoeff(rb, 0))), j.up(j.az(ar)/3+diag))
    return [j.mid(v) for v in out], j.up(rem+j.rounding(out[0])+3*j.rounding(out[1])), j.up((h*lognorm).exp())


def determinant(z, T=80):
    if not (arb('.50') < z.real and z.real < arb('.62')
            and arb('-.11') < z.imag and z.imag < arb('-.08')):
        raise ValueError('outside proved parent domain')
    states = []
    errors = []
    metadata = []
    for kind in ('hor', 'out'):
        if kind == 'hor':
            y, e, meta = horizon(z)
            r = acb(arb(17)/8)
        else:
            y, e, meta = outgoing(z, T=T)
            r = acb(3, T)
        steps = 0
        while j.az(r-3) > arb('1e-100'):
            if kind == 'hor':
                dr = acb(min(arb(1)/128 if r.real < arb('2.5') else arb(1)/32, 3-r.real))
            else:
                dr = acb(0, -min(arb(1)/8 if r.imag >= 1 else arb(1)/16, r.imag))
            y, local, amp = step(y, r, dr, z, 1 if kind == 'hor' else -1)
            e = j.up(amp*e+local)
            r = j.mid(r+dr)
            steps += 1
        states.append([j.ball(y[0], e), j.ball(y[1], e/3)])
        errors.append(e)
        metadata.append(dict(meta, steps=steps, final_error=str(e)))
    H, F = states
    D = H[0]*F[1]-H[1]*F[0]+2*I*z*H[0]*F[0]
    return D, metadata


if __name__ == '__main__':
    root = Path(__file__).resolve().parents[1]
    cert = json.loads((root/'data/raw/p3/v9/jost_certificate_final.json').read_text())
    pairs = cert['center_binary']
    c = acb(arb(int(pairs[0][0]))*arb(2)**int(pairs[0][1]), arb(int(pairs[1][0]))*arb(2)**int(pairs[1][1]))
    # A square enclosing the full certified q disk. This does not replace q by
    # its numerical midpoint in the exclusion calculation.
    rho = arb('1e-22') if '--five' in sys.argv else arb(cert['radius'])
    q = acb(arb(c.real.mid(), j.up(rho+c.real.rad())),
            arb(c.imag.mid(), j.up(rho+c.imag.rad())))
    start = time.time()
    records = []
    for avalue in (['.21', '.23', '.25', '.27', '.29'] if '--five' in sys.argv else ['.25']):
        D, meta = determinant(q-arb(avalue))
        passed = bool(abs(D).lower() > 0)
        rec = dict(status='CERTIFIED_NONZERO_PARENT' if passed else 'FAILED_EXCLUSION',
                   a=avalue, parent='l=2, z=q4-a', determinant=str(D), modulus_lower=str(abs(D).lower()),
                   q_box_radius=str(rho), endpoint_T=80, precision_bits=ctx.prec, integration=meta)
        records.append(rec)
        print(json.dumps(rec), flush=True)
        if not passed:
            raise SystemExit(1)
    result = (dict(status='CERTIFIED_ALL_FIVE_PARENTS', records=records)
              if '--five' in sys.argv else records[0])
    result.update(elapsed_seconds=time.time()-start,
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  pole_certificate_sha256=hashlib.sha256((root/'data/raw/p3/v9/jost_certificate_final.json').read_bytes()).hexdigest())
    path = root/('data/raw/p3/v9/five_parent_certificates.json' if '--five' in sys.argv
                 else 'data/raw/p3/v9/parent_certificate.json')
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2), flush=True)
