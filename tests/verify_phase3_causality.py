"""Exact/symbolic causal-admissibility falsifiers, not a Route O proof."""
from pathlib import Path
import json
import sympy as s
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
a,b,M=s.symbols('a b M',real=True,positive=True)
A=s.Matrix([[2,1],[1,2]])*M**2
assert s.det(A)==3*M**4
x=s.Matrix([a,b]);exponent=s.simplify((x.T*A.inv()*x)[0]/4)
assert s.simplify(exponent-(a*a-a*b+b*b)/(6*M*M))==0
# Nonzero inverse-filter support at negative input lags.
k=lambda t,u:np.exp(-(t*t-t*u+u*u)/6)/(4*np.pi*np.sqrt(3))
assert k(-1,0)>0 and k(0,-1)>0 and k(-10,-10)>0
# Exact UHP growth, with no selected polynomial degree masquerading as proof.
y=s.symbols('y',positive=True)
phi=s.exp(-((s.I*y)**2+(s.I*y)**2+(-2*s.I*y)**2))
assert s.simplify(s.log(phi)-6*y*y)==0
# Symmetric rational repair's advanced output denominator vanishes in the tube.
gamma=s.symbols('gamma',positive=True)
assert s.simplify(gamma+s.I*(s.I*gamma/2+s.I*gamma/2))==0
# Retarded support intersection: no non-diagonal time triple lies in all three
# output-latest cones. Finite grid illustrates the separate distribution proof.
count=0
for t0 in range(-2,3):
 for t1 in range(-2,3):
  for t2 in range(-2,3):
   all_cones=(t0>=t1 and t0>=t2 and t1>=t0 and t1>=t2 and t2>=t0 and t2>=t1)
   assert all_cones==(t0==t1==t2)
   count+=all_cones
# A causal local derivative is tested relative to its own X-history only.
t=np.linspace(-2,3,1001);u=2*t-1;inside=abs(u)<1
X=np.zeros_like(t);Xp=np.zeros_like(t)
X[inside]=np.exp(1-1/(1-u[inside]**2))
Xp[inside]=X[inside]*(-4*u[inside])/(1-u[inside]**2)**2
D=2*X*Xp
assert np.max(abs(D[t<0]))==0 and np.max(abs(D))>0
# Conditional Jost connection identity, not a numerical QNM nonvanishing proof.
q,ai,ao,b_i,b_o=s.symbols('q ai ao bi bo',nonzero=True)
# W at infinity divided by 2iq equals ai*bi-ao*bo; at a QNM ai=0.
assert s.solve(s.Eq(-ao*b_o,1),b_o)==[-1/ao]
# Counterexample: a nonzero real-axis response can have zero target residue.
z,p=s.symbols('z p');expr=(z-p)/(z-p)
assert s.residue(expr,z,p)==0
res={'Gaussian_filter_causality':'REFUTED','Gaussian_inverse_negative_lag_value':float(k(-1,0)),
 'Gaussian_log_growth':'6 M^2 y^2','rational_symmetric_candidate':'upper-tube pole at z1=z2=i gamma/2',
 'symmetric_filter_support':'total diagonal; proof in theory/CAUSAL_ADMISSIBILITY.tex',
 'local_derivative_causality':'relative to X only; incident-to-output physical causality UNPROVED',
 'Jost_nonvanishing':'conditional Wronskian identity only; no unsupported reflection-zero claim',
 'RouteR':'CONDITIONAL_CANDIDATE_NOT_PROVED','RouteO':'BLOCKED'}
(ROOT/'data/processed/p3/v8/causality_audit.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2));print('PASS: falsifiers and conditional identities; no physical R/O theorem claimed.')
