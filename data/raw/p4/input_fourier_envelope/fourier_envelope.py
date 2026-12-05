"""Validated Fourier envelopes of the universal compact INPUT base.

Periodic trapezoid aliases are charged using certified L1 derivative bounds;
Taylor interpolation and all Arb arithmetic errors are included. No GR output.
"""
from pathlib import Path
from flint import arb,ctx
import math,json,argparse,hashlib,time

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--derivatives',required=True,type=Path);parser.add_argument('--out',required=True,type=Path);parser.add_argument('--N',type=int,default=8192);parser.add_argument('--max-index',type=int,default=1304);parser.add_argument('--degree',type=int,default=32);a=parser.parse_args()
 assert a.N in (4096,8192,16384) and 0<a.max_index<a.N//2 and 20<=a.degree<=40
 data=json.loads(a.derivatives.read_text());assert data['status']=='CERTIFIED_COMPACT_INPUT_DERIVATIVE_L1_BOUNDS'
 assert 'attempt1' not in str(a.derivatives),'known invalid initial cap prototype excluded'
 M=[int(v['strict_integer_bound']) for v in data['bounds']];assert len(M)==13
 ctx.prec=192;a.out.mkdir(parents=True,exist_ok=False);started=time.monotonic()
 dx=arb(16)/a.N;H=arb.pi()/16;kappa=2*arb.pi()/dx;taumax=arb.pi()*a.max_index/8;alpha=(kappa-taumax).lower();assert alpha>0
 aliases=[]
 for m in range(a.degree+1):
  norm=sum(arb(math.comb(12,p))*6**(m-p)*M[12-p]/math.factorial(m-p) for p in range(min(m,12)+1))
  aliases.append((arb(24)*norm/(11*alpha**12)).upper())
 remainder=(arb(M[0])*(6*H)**(a.degree+1)/math.factorial(a.degree+1)).upper()
 weights=[[] for _ in range(a.degree+1)];nodes=[]
 for k in range(3*a.N//8):
  x=k*dx
  if k<=5*a.N//16:f=(-(x*x)/2).exp()
  else:
   s=x-5;b=(-1/s).exp();other=(-1/(1-s)).exp();f=(-(x*x)/2).exp()*other/(b+other)
  z=f*dx*(1 if k==0 else 2)
  for m in range(a.degree+1):
   weights[m].append(z);z=z*x/(m+1)
  nodes.append(x)
 records=[]
 for j in range(a.max_index+1):
  tau=arb.pi()*j/8;cosines=[];sines=[]
  for x in nodes:
   phase=tau*x;cosines.append(phase.cos());sines.append(phase.sin())
  coeff=[]
  for m in range(a.degree+1):
   trig=cosines if m%2==0 else sines
   sign=(-1)**(m//2) if m%2==0 else (-1)**((m+1)//2)
   value=sign*sum(w*t for w,t in zip(weights[m],trig))
   value+=arb(0,aliases[m]);coeff.append(value)
  bound=sum(abs(c).upper()*H**m for m,c in enumerate(coeff))+remainder
  lower=(tau-H).lower()
  if lower>0:
   for k in range(13):
    candidate=arb(M[k])/lower**k
    if candidate<bound:bound=candidate
  exponent=0
  while not bound<arb(2)**exponent:exponent+=1
  while bound<arb(2)**(exponent-1):exponent-=1
  assert bound<arb(2)**exponent
  records.append(dict(index=j,center='pi*'+str(j)+'/8',half_width='pi/16',Fourier_modulus_ball_upper=str(bound.upper()),strict_power2_bound=exponent,coefficient_balls=list(map(str,coeff))))
  if j%32==0:print(json.dumps(dict(index=j,total=a.max_index+1,elapsed=time.monotonic()-started)),flush=True)
 result=dict(status='CERTIFIED_COMPACT_INPUT_FOURIER_ENVELOPE',scope='Actual universal compact prescribed INPUT only; no GR packet-tail or response-norm bound.',N=a.N,period=16,degree=a.degree,derivative_order=12,alias_bounds=list(map(str,aliases)),Taylor_remainder=str(remainder),derivatives_sha256=hashlib.sha256(a.derivatives.read_bytes()).hexdigest(),reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),far_tail='min_{0<=j<=12} M_j/abs(tau)^j with M_j from the certified derivative input',records=records)
 with (a.out/'fourier.json').open('x') as f:json.dump(result,f,indent=2)
 print(json.dumps(dict(status=result['status'],cells=len(records),elapsed=time.monotonic()-started)),flush=True)
if __name__=='__main__':main()
