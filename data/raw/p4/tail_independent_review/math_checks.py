"""Reviewer checks: exact residual algebra and independent reference-jet quadrature.

No new nonlinear source evaluation; the quadrature uses approved E Laurent jets.
"""
import json,sys,hashlib
from pathlib import Path
import sympy as s
import mpmath as mp
from flint import acb,arb,ctx
import p4_overlap_tail as p
import p3_v9_tail_bound as tb
from p3_v9_overlap import parse_acb_ball

root=Path(__file__).resolve().parents[4]
out=Path(__file__).resolve().parent
ctx.prec=384
w=s.Symbol('w');checks=[]
for ell,sign,z in [(2,-1,s.Rational(1,4)),(4,1,s.Rational(4,5)-s.I/10)]:
    L=s.Rational((ell-1)*(ell+2),2)
    U=2*L**2*(2*L+3)*w**2/(3*(L+3*w)**2)+2*L*w**2/3+2*w**3
    coeff=[s.Integer(1)]
    for k in range(1,11):
        candidate=s.Symbol('c');P=sum(c*w**j for j,c in enumerate(coeff))+candidate*w**k
        dr=-w*w*s.diff(P,w)
        H=(1-2*w)*(-w*w*s.diff(dr,w))+(2*w*w+sign*2*s.I*z)*dr-U*P
        equation=s.expand(s.together(H*(L+3*w)**2)).coeff(w,k+1)
        # Rational expression has an exactly canceled denominator.
        equation=s.Poly(s.cancel(H*(L+3*w)**2),w).coeff_monomial(w**(k+1))
        coeff.append(s.solve(equation,candidate)[0])
    P=sum(c*w**j for j,c in enumerate(coeff));dr=-w*w*s.diff(P,w)
    H=(1-2*w)*(-w*w*s.diff(dr,w))+(2*w*w+sign*2*s.I*z)*dr-U*P
    numerator=s.Poly(s.cancel(H*(L+3*w)**2),w)
    assert all(numerator.coeff_monomial(w**k)==0 for k in range(12))
    checks.append({'ell':ell,'sign':sign,'exact_residual_valuation':min(m[0] for m,c in numerator.terms())})

fields=json.loads((root/'data/raw/p3/v9/overlap_finite_T80_fields.json').read_text())
prep=json.loads((root/'data/raw/p3/v9/tail_bound_preparation.json').read_text())
q=parse_acb_ball(fields['q_box']);a=acb(arb(1)/4);b=q-a
aa=p.polynomial_coefficients(a,2,10,-1);ab=p.polynomial_coefficients(b,2,10,-1)
for x,y in zip(aa,tb.incoming_coefficients(a)):assert x.overlaps(y)
for x,y in zip(ab,tb.incoming_coefficients(b)):assert x.overlaps(y)
po=p.polynomial_coefficients(q,4,10,1)
E=tb.Series({int(k):parse_acb_ball(c) for k,c in prep['jets']['E']['coefficients'].items()},prep['jets']['E']['precision'])
ref=E*tb.Series(dict(enumerate(aa)))*tb.Series(dict(enumerate(ab)))*tb.Series(dict(enumerate(po)))/(1-2*tb.Series({1:1}))
mp.mp.dps=70
def midpoint(z):return mp.mpc(z.real.mid().str(100,radius=False),z.imag.mid().str(100,radius=False))
d={k:midpoint(c) for k,c in ref.terms.items()};T=mp.mpf(80);r0=3+1j*T
primitive=sum(c*r0**(1-k)/(k-1) for k,c in d.items())
def integrand(u):
    if u==0:return -1j*d.get(2,0)/T
    r=3+1j*T/u
    return 1j*T/u**2*sum(c/r**k for k,c in d.items())
quadrature=mp.quad(integrand,[0,.25,.5,.75,1])
assert abs(quadrature-primitive)<mp.mpf('1e-60')
replay=json.loads((out/'overlap_tail_replay.json').read_text())
full=parse_acb_ball(replay['full_overlap'])
result={'exact_residual_checks':checks,'incoming_polynomial_matches_approved':True,
        'reference_jet_precision':ref.precision,'quadrature_minus_primitive':str(quadrature-primitive),
        'quadrature_scope':'Independent mpmath integration of midpoint Laurent reference only; not a new rigorous source integration.',
        'serialized_full_relative_radius':str((full.real.rad()+full.imag.rad())/abs(full).lower()),
        'internal_reported_full_relative_radius':replay['full_relative_rectangle_radius_upper'],
        'python_version':sys.version,'mpmath_version':mp.__version__,'sympy_version':s.__version__,
        'source_sha256':hashlib.sha256(Path(p.__file__).read_bytes()).hexdigest()}
(out/'math_checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
