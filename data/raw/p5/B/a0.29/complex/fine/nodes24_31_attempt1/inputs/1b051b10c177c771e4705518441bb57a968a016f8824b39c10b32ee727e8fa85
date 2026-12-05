"""Exterior analytic moments on the fixed signed physical continuation sheet.

No source, residue identity or direct reference is an input. Principal log
of -i*tau continues from its corresponding nonzero signed-real frequency
without crossing its negative-real cut in the authorized frequency chambers.
"""
import mpmath as mp

def tail_moment(tau,n,R):
    tau=mp.mpc(tau);R=mp.mpf(R)
    if R<=2 or n<2:raise ValueError('exterior R>2 and integrable Laurent order n>=2 required')
    if tau==0:return R**(1-n)/(n-1)
    lam=-1j*tau
    return mp.power(2,-2j*tau)*mp.power(lam,n-1-2j*tau)*mp.gammainc(1-n+2j*tau,lam*R,mp.inf)
