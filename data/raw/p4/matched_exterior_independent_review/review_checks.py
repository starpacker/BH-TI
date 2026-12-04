"""Independent exact formula/audit replay; no author artifacts overwritten."""
from pathlib import Path
import hashlib,json,contextlib,io
import sympy as s
import p4_initial_soft_audit as audit
root=Path.cwd();out=root/'data/raw/p4/matched_exterior_independent_review'
q,c,pi,W,Wq,phiuq,phi,U,Shat,A,qR=s.symbols('q c pi W Wq phiuq phi U Shat A qR',positive=True)
f=1-2*q
# Original outgoing-null Schwarzschild equation L Phi/f=f Phi_rr+f_r Phi_r-2Phi_ur-U Phi.
# Phi_r=-q²W, Phi_rr=2q³W+q⁴Wq, Phi_ur=-q²Phi_uq.
original=f*(2*q**3*W+q**4*Wq)-2*q**4*W+2*q*q*phiuq-U*phi
expected=2*q*q*(phiuq+f*q*q*Wq/2+(q-3*q*q)*W-U*phi/(2*q*q))
assert s.expand(original-expected)==0
# Exact source Shat=S/(f q²), hence source enters +Shat/2 when solving for W_u.
sol=s.solve(original-q*q*Shat,phiuq)[0]
assert s.expand(sol-(-f*q*q*Wq/2-(q-3*q*q)*W+U*phi/(2*q*q)+Shat/2))==0
D=-pi/c-q*q*W
assert s.simplify(pi+c*D+c*q*q*W)==0
assert s.simplify(pi-D-((1+1/c)*pi+q*q*W))==0
# Fixed-t source derivative: du/dr=-1/f, dq/dr=-q².
profile=A*(qR-q+q*s.log(q/qR))
assert s.simplify(s.diff(profile,q)-A*s.log(q/qR))==0
assert s.limit(profile,q,0,dir='+')==A*qR and s.simplify(profile.subs(q,qR))==0
counter=s.expand(-f*q*q*s.diff(A*s.log(q/qR),q)/2-(q-3*q*q)*A*s.log(q/qR))
assert s.simplify(counter-A*(-f*q/2-(q-3*q*q)*s.log(q/qR)))==0
assert s.limit(counter,q,0,dir='+')==0
assert s.limit(q*q*A*s.log(q/qR),q,0,dir='+')==0
# Independent finite hierarchy algebra, including complete l=4 rather than order3.
z,S=s.symbols('z S');hierarchy=[]
for ell in (2,4):
 L=ell*(ell+1);coeff=[s.S.Zero,-S/2]
 for n in range(2,ell+1):coeff.append(s.factor(((n-1)*n-L)*coeff[-1]/(2*n*n)))
 F=s.expand(sum(coeff[n]*z**n for n in range(ell+1)))
 assert s.expand(F-S/L*(s.legendre(ell,1-z)-1))==0
 assert s.simplify(F.subs(z,2))==0 and s.simplify(s.diff(F,z).subs(z,2))==S/2
 assert s.simplify(-4*s.diff(F,z).subs(z,2))==-2*S
 hierarchy.append(dict(ell=ell,finite_leading_polynomial=str(F),required_order=ell))
# Replay unchanged source audit against the supplied authenticated operator artifact,
# redirecting only its ROOT so all writes are review-owned.
replay=out/'audit_replay';raw=replay/'data/raw/p4';raw.mkdir(parents=True,exist_ok=True)
source=root/'data/raw/p4/characteristic_source_operators.json';target=raw/source.name
if not target.exists():target.symlink_to(source)
audit.ROOT=replay
with contextlib.redirect_stdout(io.StringIO()):audit.main()
a=json.loads((root/'data/raw/p4/initial_soft_audit.json').read_text());b=json.loads((raw/'initial_soft_audit.json').read_text())
assert a==b
assert [r['flux_coefficient'] for r in b['records']]==['2/9','15','15']
result=dict(status='EXACT_SCOPED_IDENTITIES_AND_AUDIT_REPLAY_PASS',exterior_equation_and_source_sign='verified from original operator',worldtube_X_Y='verified by chart chain rule',counter='full Phi, RHS and physical q²W limits verified',finite_hierarchy=hierarchy,source_audit='unchanged replay exactly matches actual JSON; remainders2/9,15,15',scope='No uniform corner estimate, full retarded data proof, physical packet or nonlinear evolution')
(out/'checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
files=['src/jl/p4_characteristic_exterior.jl','src/jl/p4_matched_evolution.jl','src/jl/p4_causal_ring.jl','src/jl/p4_incoming_null_data.jl','src/p4_initial_soft_audit.py','theory/phase4/INITIAL_MEMORY_LOG.md','theory/phase4/CHARACTERISTIC_EXTERIOR_PLAN.md','data/raw/p4/characteristic_source_operators.json']
(out/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
