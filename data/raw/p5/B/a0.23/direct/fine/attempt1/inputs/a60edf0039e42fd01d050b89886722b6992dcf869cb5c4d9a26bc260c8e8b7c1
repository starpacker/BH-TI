"""Physical STF adapter for the immutable published solver.

Fixed T_B=epsilon T_E, epsilon_theta,phi=+1, so T_B.mbar.mbar=+i*T_E.mbar.mbar.
See theory/phase4/PHYSICAL_NORMALIZATION.md. No GR solver or target identity here.
"""
from decimal import Decimal
from math import factorial, sqrt


def _parity(p):
    if p not in ('E','B'):
        raise ValueError('physical parity must be E or B')
    return p


def master_to_news(parity, ell, omega, direction):
    _parity(parity)
    if direction not in ('in','out') or ell < 2 or int(ell)!=ell:
        raise ValueError('radiative ell>=2 and direction in/out required')
    if omega == 0:
        raise ValueError('soft mode requires separate charge/memory treatment')
    sign = -1 if parity=='B' and direction=='out' else 1
    return -1j*omega*sqrt(factorial(ell+2)/(2*factorial(ell-2)))*sign


def physical_reflection(parity, aout, ain):
    _parity(parity)
    if ain == 0:
        raise ValueError('zero incoming amplitude; use meromorphic certificate')
    return (1 if parity=='E' else -1)*aout/ain


def strain_q_to_news_b(q, w1, w2, parities=('E','E','E')):
    if len(parities)!=3:
        raise ValueError('two input parities and one output parity required')
    for p in parities:_parity(p)
    if w1 == 0 or w2 == 0 or w1+w2 == 0:
        raise ValueError('zero-frequency conversion outside radiative interface')
    zeta=[1 if p=='E' else 1j for p in parities]
    return 1j*(w1+w2)*zeta[0]*zeta[1]*q/(2*sqrt(2)*w1*w2*zeta[2])


def cyclic_kernel(bilinear_coefficients, reflections, triad_m):
    if any(len(x)!=3 for x in (bilinear_coefficients,reflections,triad_m)):
        raise ValueError('exactly three independently supplied cyclic contributions required')
    if any(int(m)!=m for m in triad_m) or sum(triad_m)!=0:
        raise ValueError('signed angular triad must have integer m summing to zero')
    terms=[-(-1)**int(m)*r*b for b,r,m in zip(bilinear_coefficients,reflections,triad_m)]
    return terms,sum(terms)


def require_development_a(a):
    value=Decimal(str(a))
    if value not in (Decimal('.21'),Decimal('.25')):
        raise ValueError('Phase4 nonlinear residue label must be approved nonheldout a=.21 or .25')
    return value
