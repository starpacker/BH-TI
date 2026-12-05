"""Independent numerical off-grid input checks; not a second interval integrator."""
from pathlib import Path
from flint import arb,ctx
import json,mpmath as mp,hashlib
root=Path(__file__).resolve().parent;table=root/'fourier_attempt2/fourier.json';d=json.loads(table.read_text());ctx.prec=192;step=arb.pi()/8;H=step/2;records=[]
for text in ['1','3.123','7.91','8','10.3','15.1']:
 tau=arb(text);j=int(round(float(tau/step)));h=tau-j*step;assert abs(h)<H;cs=list(map(arb,d['records'][j]['coefficient_balls']));value=cs[-1]
 for c in reversed(cs[:-1]):value=value*h+c
 value+=arb(0,arb(d['Taylor_remainder']).upper());points=[]
 for digits in [60,90]:
  mp.mp.dps=digits;t=mp.mpf(text);core=mp.sqrt(2*mp.pi)*mp.exp(-t*t/2)*mp.re(mp.erf((5-1j*t)/mp.sqrt(2)))
  def fn(x):
   if x==6:return mp.mpf(0)
   if x==5:w=mp.mpf(1)
   else:
    s=x-5;b=mp.exp(-1/s);o=mp.exp(-1/(1-s));w=o/(b+o)
   return 2*mp.exp(-x*x/2)*w*mp.cos(t*x)
  points.append(core+mp.quad(fn,[5+mp.mpf(k)/32 for k in range(33)]))
 inside=value.contains(arb(mp.nstr(points[-1],100)));assert inside,text
 record=dict(tau=text,index=j,point_ball=str(value),value_at90=mp.nstr(points[-1],95),numerical_difference_60_90=mp.nstr(abs(points[0]-points[1]),30),inside_point_ball=inside);records.append(record);print(json.dumps(record),flush=True)
with (root/'off_grid_probe.json').open('x') as f:json.dump(dict(scope=__doc__,fourier_sha256=hashlib.sha256(table.read_bytes()).hexdigest(),reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records),f,indent=2)
