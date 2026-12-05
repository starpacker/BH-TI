"""Rigorous L1 derivative bounds of the actual universal compact INPUT base.

f(x)=exp(-x²/2)W(x), W=1 on|x|<=5,0 on|x|>=6, with the registered C-infinity transition.
No nonlinear scattering or response-class prior is evaluated here.
"""
from pathlib import Path
import argparse,json,hashlib,math,time
from flint import arb,arb_series,ctx

def main():
 p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
 ctx.prec=192;order=12;taylor=8;ctx.cap=order+taylor+1;Y=1024;cells=2048;started=time.monotonic()
 # Exact integer P_j(1/s) in d^j exp(-1/s)=exp(-1/s)P_j(1/s).
 polynomials=[[1]]
 for j in range(order):
  old=polynomials[-1];new=[0]*(len(old)+2)
  for k,c in enumerate(old):
   new[k+2]+=c
   if k:new[k+1]-=k*c
  polynomials.append(new)
 tiny=[];large=[];ymax=arb(Y)/(Y-1)
 for P in polynomials:
  tiny.append((arb(-Y).exp()*sum(abs(c)*Y**k for k,c in enumerate(P))).upper())
  large.append(sum(abs(c)*ymax**k for k,c in enumerate(P)).upper())
 lower=(-ymax).exp().lower();q=[(1/lower).upper()]
 for j in range(1,order+1):
  q.append((q[0]*sum(math.comb(j,k)*(tiny[k]+large[k])*q[j-k] for k in range(1,j+1))).upper())
 T=[sum(math.comb(j,k)*tiny[k]*q[j-k] for k in range(j+1)).upper() for j in range(order+1)]
 # Absolute Hermite polynomial bound for Gaussian derivatives on|x|<=6; drop Gaussian<=1.
 H=[[1],[0,1]]
 for j in range(1,order):
  result=[0]*(j+2)
  for k,c in enumerate(H[-1]):result[k+1]+=c
  for k,c in enumerate(H[-2]):result[k]-=j*c
  H.append(result)
 G=[sum(abs(c)*6**k for k,c in enumerate(P)) for P in H]
 endpoint=[sum(math.comb(j,k)*G[j-k]*T[k] for k in range(j+1)).upper() for j in range(order+1)]
 eta=arb(1)/Y;step=(1-2*eta)/cells;central=[arb(0) for _ in range(order+1)]
 for i in range(cells):
  midpoint=eta+(arb(i)+arb(1)/2)*step
  assert midpoint.is_exact() and step.is_exact()
  radius=step/2
  def jet(z):
   x=5+z;b=(-1/z).exp();other=(-1/(1-z)).exp();gaussian=(-(x*x)/2).exp()
   return gaussian-gaussian*b/(b+other) if i<cells//2 else gaussian*other/(b+other)
  series=jet(arb_series([arb(midpoint.mid(),radius.upper()),1],prec=order+taylor+1))
  point=jet(arb_series([midpoint,1],prec=order+taylor+1))
  assert min(series.prec,point.prec)>=order+taylor+1,'Arb series cap silently discarded requested derivatives'
  assert all(series[j].is_finite() and point[j].is_finite() for j in range(order+taylor+1))
  for j in range(order+1):
   direct=abs(series[j]).upper()*math.factorial(j)
   cell=sum(abs(point[j+k]).upper()*math.factorial(j+k)*radius**k/math.factorial(k) for k in range(taylor))
   cell+=abs(series[j+taylor]).upper()*math.factorial(j+taylor)*radius**taylor/math.factorial(taylor)
   if direct<cell:cell=direct
   central[j]+=2*step*cell
  if i%256==0:print(json.dumps(dict(cell=i,cells=cells,elapsed=time.monotonic()-started)),flush=True)
 bounds=[]
 for j in range(order+1):
  # Core plus an overcounting full Gaussian bound, central transitions, and four tiny endpoint corrections.
  bound=(2*arb.pi()*math.factorial(j)).sqrt()+central[j]+4*eta*endpoint[j]
  exponent=0
  while not bound<arb(2)**exponent:exponent+=1
  bounds.append(dict(order=j,L1_ball_upper=str(bound.upper()),strict_integer_bound=2**exponent,
   central_transition_bound=str(central[j].upper()),four_endpoint_corrections=str((4*eta*endpoint[j]).upper())))
 root=Path(__file__).resolve().parents[4]
 result=dict(status='CERTIFIED_COMPACT_INPUT_DERIVATIVE_L1_BOUNDS',function='exp(-x^2/2)*registered_Cinfinity_window_5_6',bits=ctx.prec,cells=cells,central_Taylor_degree=taylor-1,central_remainder_derivative_order=order+taylor,endpoint_eta='1/1024',bounds=bounds,
  scope='Universal prescribed INPUT Fourier envelope ingredient; not a nonlinear packet error bound.',reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),input_definition_sha256=hashlib.sha256((root/'src/p4_packet_inputs.py').read_bytes()).hexdigest())
 with (a.out/'derivatives.json').open('x') as f:json.dump(result,f,indent=2)
 print(json.dumps(dict(status=result['status'],bounds=[r['strict_integer_bound'] for r in bounds],elapsed=time.monotonic()-started)),flush=True)
if __name__=='__main__':main()
