"""Independent exact PDE derivation of the finite KS asymptotic identities.

This verifies algebra only, with arbitrary symbolic coefficient functions.
It does not implement a physical boundary or certify its truncation errors.
"""
from pathlib import Path
import hashlib,json
import sympy as s

def main():
 r,z=s.symbols('r z',positive=True);f=1-2/r;U=s.Function('U')(r);records=[]
 for direction in (1,-1):
  fields=[s.Function('F'+str(n))(z) for n in range(5)]
  phi=sum(F/r**n for n,F in enumerate(fields))
  dx=lambda x:f*s.diff(x,r)+direction*s.diff(x,z)
  actual=s.expand((dx(dx(phi))-s.diff(phi,z,2)-f*U*phi)/f)
  expected=sum(-direction*2*n*s.diff(F,z)/r**(n+1)+n*(n+1)*F/r**(n+2)-2*n*(n+2)*F/r**(n+3)-U*F/r**n for n,F in enumerate(fields))
  assert s.cancel(actual-expected)==0
  c=(r-2)/(r+2);ur=1 if direction==1 else -1/c
  D=s.diff(phi,r)+ur*s.diff(phi,z);pi=s.diff(phi,z)
  X=pi+c*D;Y=pi-D
  if direction==1:
   expectedX=(1+c)*sum(s.diff(F,z)/r**n for n,F in enumerate(fields))-c*sum(n*F/r**(n+1) for n,F in enumerate(fields))
   expectedY=sum(n*F/r**(n+1) for n,F in enumerate(fields))
  else:
   expectedX=-c*sum(n*F/r**(n+1) for n,F in enumerate(fields))
   expectedY=2/f*sum(s.diff(F,z)/r**n for n,F in enumerate(fields))+sum(n*F/r**(n+1) for n,F in enumerate(fields))
  assert s.cancel(X-expectedX)==0 and s.cancel(Y-expectedY)==0
  records.append(dict(direction='incoming' if direction==1 else 'outgoing',N=4,arbitrary_coefficient_functions=True,PDE_identity='EXACT_ZERO',characteristic_identities='EXACT_ZERO'))
 root=Path(__file__).resolve().parents[1]
 out=dict(status='EXACT_FINITE_SERIES_IDENTITIES_NOT_PHYSICAL_BOUNDARY_VALIDATION',records=records,
  sympy=s.__version__,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 (root/'data/raw/p4/ks_boundary_identities.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
