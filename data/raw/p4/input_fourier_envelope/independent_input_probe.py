"""Independent numerical INPUT transform checks, not additional rigorous enclosures."""
from pathlib import Path
import json,mpmath as mp
from flint import arb,ctx
root=Path(__file__).resolve().parent;data=json.loads((root/'fourier_attempt1/fourier.json').read_text());ctx.prec=192
records=[]
for j in [0,15,20,21,32,60,128,326,1304]:
 values=[]
 for digits in [60,90]:
  mp.mp.dps=digits;tau=mp.pi*j/8
  core=mp.sqrt(2*mp.pi)*mp.exp(-tau*tau/2)*mp.re(mp.erf((5-1j*tau)/mp.sqrt(2)))
  def integrand(x):
   if x<=5:w=mp.mpf(1)
   elif x>=6:return mp.mpf(0)
   else:
    s=x-5;b=mp.exp(-1/s);other=mp.exp(-1/(1-s));w=other/(b+other)
   return 2*mp.exp(-x*x/2)*w*mp.cos(tau*x)
  transition=mp.quad(integrand,[5+mp.mpf(k)/32 for k in range(33)])
  values.append(core+transition)
 ball=arb(data['records'][j]['coefficient_balls'][0]);value=arb(mp.nstr(values[-1],100))
 record=dict(index=j,value_at60=mp.nstr(values[0],65),value_at90=mp.nstr(values[1],95),coefficient_ball=str(ball),inside_coefficient_ball=ball.contains(value),difference_60_90=mp.nstr(abs(values[0]-values[1]),30))
 records.append(record);print(json.dumps(record),flush=True)
 assert record['inside_coefficient_ball']
with (root/'independent_input_probe.json').open('x') as f:json.dump(dict(scope=__doc__,records=records),f,indent=2)
