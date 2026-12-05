"""Complete-source incoming Taylor coefficients for controlled INITIAL data.

Every coefficient through the requested order is retained. These series are
not a replacement for the full finite-q nonlinear evolution source.
"""
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import json,hashlib
import sympy as sp
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
q=sp.Symbol('q')
def taylor_coefficients(expression,degree):
 num,den=sp.fraction(sp.cancel(expression));num=sp.Poly(num,q);den=sp.Poly(den,q)
 d0=den.nth(0)
 if d0==0:raise ValueError('initial source needs an explicit singular treatment')
 out=[]
 for n in range(degree+1):out.append(sp.cancel((num.nth(n)-sum(den.nth(k)*out[n-k] for k in range(1,n+1)))/d0))
 return out

def descriptors(basis,parent_order,degree):
 out=[]
 if basis==0:
  for n in range(degree+1):out.append((n,parent_order+1,n,sp.S.One))
 elif basis==1:
  for n in range(degree+1):
   for h in range(degree-n+1):out.append((n,parent_order+2,n+h,sp.Integer(2)**h))
  for n in range(1,degree):out.append((n,parent_order+1,n+1,-sp.Integer(n)))
 else:raise ValueError('unsupported complete-source radial basis')
 return out

@lru_cache(None)
def compile_incoming(angles,initial_order=4):
 angles=tuple(angles)
 if angles not in ((2,2,4),(2,4,2),(4,2,2)) or not 4<=initial_order<=6:raise ValueError('registered complete incoming initial hierarchy required')
 path=ROOT/'data/raw/p4/characteristic_source_operators.json';data=json.loads(path.read_text())
 source=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
 if hashlib.sha256(source.read_bytes()).hexdigest()!=data['source_sha256']:raise ValueError('actual full source provenance changed')
 row=next(r for r in data['records'] if tuple(r['angles'])==angles);degree=initial_order-1;terms=defaultdict(lambda:sp.S.Zero)
 for op in row['operators']:
  coeff=taylor_coefficients(sp.sympify(op['coefficient'],locals={'q':q}),degree)
  left=descriptors(op['basis1'],op['parent1_order'],degree);right=descriptors(op['basis2'],op['parent2_order'],degree)
  for n1,j1,p1,c1 in left:
   for n2,j2,p2,c2 in right:
    for k in range(degree-p1-p2+1):
     if coeff[k]==0:continue
     if min(j1,j2)<0 or max(j1,j2)>6 or op['output_primitive'] not in (0,1):raise ValueError('unsupported retarded jet/primitive, no term may be dropped')
     terms[k+p1+p2,op['output_primitive'],n1,j1,n2,j2]+=coeff[k]*c1*c2
 return tuple(dict(power=key[0],primitive=key[1],radial1=key[2],jet1=key[3],radial2=key[4],jet2=key[5],coefficient=str(sp.cancel(value))) for key,value in sorted(terms.items()) if value!=0)

def incoming_frequency_coefficients(z,ell,N):
 L=mp.mpf((ell-1)*(ell+2))/2
 U={j:2*(2*L+3)/3*(-1)**(j-2)*(j-1)*(3/L)**(j-2)+(2*L/3 if j==2 else 0)+(2 if j==3 else 0) for j in range(2,N+2)}
 a=[mp.mpc(1)]
 for n in range(1,N+1):
  numerator=(n-1)*n*a[n-1]-(2*(n-2)*n*a[n-2] if n>=2 else 0)-sum(U[j]*a[n+1-j] for j in range(2,n+2))
  a.append(numerator/(-2j*z*n))
 return a

def evaluate_symbol(rows,u,v,angles,rho):
 N=max(max(t['radial1'],t['radial2']) for t in rows);a=incoming_frequency_coefficients(u,angles[0],N);b=incoming_frequency_coefficients(v,angles[1],N)
 out=mp.mpc(0)
 for t in rows:
  coeff=mp.mpf(str(sp.N(sp.sympify(t['coefficient']),mp.mp.dps+10)))
  out+=coeff*rho**t['power']*a[t['radial1']]*(-1j*u)**t['jet1']*b[t['radial2']]*(-1j*v)**t['jet2']*(-1j*(u+v))**(-t['primitive'])
 return out

def main():
 import argparse
 parser=argparse.ArgumentParser();parser.add_argument('--order',type=int,default=4);args=parser.parse_args()
 records=[]
 for angles in ((2,2,4),(2,4,2),(4,2,2)):
  rows=compile_incoming(angles,args.order);records.append(dict(angles=angles,terms=rows,count=len(rows)))
 p=ROOT/'data/raw/p4/characteristic_source_operators.json'
 out=dict(status='COMPLETE_INCOMING_INITIAL_SOURCE_SERIES_NOT_BULK_PDE_SOURCE',initial_order=args.order,source_inventory_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),compiler_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records,physical_master='phi=d_v chi',radial_derivative='psi=(1/f)*d_v phi-sum n*F_n/r^(n+1)',soft_constants='All output primitives start in the true past; their late tails must be retained',remainder_status='initial asymptotic truncation still requires physical/corner error control')
 path=ROOT/f'data/raw/p4/incoming_source_series_order{args.order}.json';path.write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(dict(status=out['status'],order=args.order,counts=[r['count'] for r in records]),indent=2))
if __name__=='__main__':main()
