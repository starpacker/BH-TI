"""Exact coordinate identities for candidate characteristic exterior; no PDE run."""
from pathlib import Path
import sympy as s,json,hashlib
q=s.symbols('q',positive=True);f=1-2*q
P,Pu,Pq,Pqq,Puq,V,S=s.symbols('P Pu Pq Pqq Puq V S')
# At fixed t, d_x=-d_u-f*q^2*d_q; d_t=d_u.
# Squaring and subtracting d_t^2 gives this complete chain-rule expression.
a=-f*q*q
L=2*f*q*q*Puq+a*s.diff(a,q)*Pq+a*a*Pqq-V*P
expected=2*Puq+f*q*q*Pqq+(2*q-6*q*q)*Pq-V/(f*q*q)*P
assert s.cancel(L/(f*q*q)-expected)==0
# Solving L=S for W_u reproduces the regular PDE in the plan.
sol=s.solve(L-S,Puq)[0]
rhs=-f*q*q*Pqq/2-(q-3*q*q)*Pq+V*P/(2*f*q*q)+S/(2*f*q*q)
assert s.cancel(sol-rhs)==0
# Master derivatives at the worldtube in u vs KS T charts.
r=s.symbols('r',positive=True);c=(r-2)/(r+2);beta=2/r
pi,D=s.symbols('pi D');W=-r*r*(D+pi/c);X=pi+c*D
assert s.cancel(-c*W/r**2-X)==0
# Schwarzschild fixed-t radial derivative in outgoing u chart.
assert s.cancel(-W/r**2-pi/(1-2/r)-(D+beta/(1-2/r)*pi))==0
root=Path(__file__).resolve().parents[1]
out=dict(status='EXACT_COORDINATE_IDENTITIES_NOT_EXTERIOR_SOLVER_VALIDATION',identities=['complete wave operator','regular W_u equation','worldtube incoming characteristic','fixed-t source radial derivative'],sympy=s.__version__,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(root/'data/raw/p4/characteristic_identities.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
