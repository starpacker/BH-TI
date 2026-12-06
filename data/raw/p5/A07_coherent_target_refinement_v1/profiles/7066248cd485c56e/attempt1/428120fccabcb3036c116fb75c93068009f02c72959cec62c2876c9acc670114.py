"""Exact outgoing residual cancellations, valid on real frequency boxes.

All asymptotic coefficients are rational polynomials in Y=1/(2 i omega).
Only an exact polynomial zero is deleted. This avoids interval dependency
creating fictitious low degree residuals when omega has a finite radius.
The asymptotic series is truncated, with its Volterra remainder charged.
"""
from functools import lru_cache
from flint import fmpq, fmpq_poly, arb, acb
import p3_v9_jost_certificate as j


@lru_cache(None)
def exact_polynomials(ell,order):
    if ell not in (2,4) or order<2:raise ValueError('ell2/4 and order>=2 required')
    L=fmpq((ell-1)*(ell+2),2);Y=fmpq_poly([0,1]);zero=fmpq_poly([])
    U=[fmpq(0) for _ in range(order+2)]
    for k in range(order):U[k+2]=2*(2*L+3)/3*(-1)**k*(k+1)*(3/L)**k
    U[2]+=2*L/3;U[3]+=2
    a=[fmpq_poly([1])]
    for n in range(1,order+1):
        value=n*(n-1)*a[n-1]-sum((U[k]*a[n+1-k] for k in range(2,n+2)),zero)
        if n>=2:value-=2*n*(n-2)*a[n-2]
        a.append(Y*value/fmpq(n))
    base=[fmpq_poly([]) for _ in range(order+4)]
    for n,p in enumerate(a):
        base[n+2]+=(n*(n+1)-2*L/3)*p
        base[n+3]+=(-2*n*(n+2)-2)*p
        if n:
            if p[0]:raise ArithmeticError('asymptotic coefficient lacks exact Y factor')
            base[n+1]-=n*fmpq_poly(list(p)[1:])
    residual=[fmpq_poly([]) for _ in range(order+6)]
    for k,p in enumerate(base):
        for offset,factor in enumerate([L*L,6*L,9]):residual[k+offset]+=factor*p
    for n,p in enumerate(a):residual[n+2]-=2*L*L*(2*L+3)/3*p
    if any(residual[:order+2]):raise ArithmeticError('outgoing recurrence cancellation failed exactly')
    # Tuples keep the cache immutable across callers.
    return tuple(tuple(p) for p in a),tuple(tuple(p) for p in residual)


def evaluate(poly,Y):
    value=acb(0)
    for coefficient in reversed(poly):value=value*Y+acb(coefficient)
    return value


def outgoing_state(w,ell,radius=80,order=40):
    w=acb(w);R=arb(radius)
    if not w.imag.is_zero() or not abs(w.real).lower()>0 or not R>3:
        raise ValueError('nonzero real frequency box and R>3 required')
    L=arb((ell-1)*(ell+2))/2;mu=abs(w.real).lower();Y=1/(2*acb(0,1)*w)
    polys,residual=exact_polynomials(ell,order)
    a=[evaluate(p,Y) for p in polys]
    JE=sum((j.az(evaluate(p,Y))*R**(1-n)/(L**2*(n-1))
            for n,p in enumerate(residual) if p),arb(0))
    JV=2*L*(2*L+3)/(3*(L*R+3))+2*L/(3*R)+1/R**2
    em=j.up((JV/mu).exp()*JE/mu);ep=j.up(JE+JV*em)
    noise=lambda x:acb(arb(0,j.up(x)),arb(0,j.up(x)))
    value=sum((v/R**n for n,v in enumerate(a)),acb(0))
    derivative=(1-2/R)*sum((-n*v/R**(n+1) for n,v in enumerate(a)),acb(0))
    return [value+noise(em),derivative+noise(ep)],dict(radius=radius,order=order,
        residual_integral=str(JE),potential_integral_bound=str(JV),
        real_frequency_lower=str(mu),remainder_m=str(em),remainder_p=str(ep),
        exact_cancelled_residual_degrees=order+2,
        residual_method='Exact rational polynomials in 1/(2*i*omega); all low degrees vanish algebraically')
