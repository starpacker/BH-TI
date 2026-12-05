"""Apply the already proved sufficient IFT inequalities to actual coefficient disks."""
import json,hashlib
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p3_v9_jost_certificate import az
ctx.prec=384;I=acb(0,1);path=ROOT/'data/raw/p5/D2_complete_coefficients_v1/certificate.json';raw=path.read_bytes();c=json.loads(raw)['coefficients']
centers={k:acb(arb(v['center_real']),arb(v['center_imag'])) for k,v in c.items()};eps={k:arb(v['radius_upper']).upper() for k,v in c.items()}
U={k:(az(centers[k])+eps[k]).upper() for k in c};checked=[];point=None
for j in range(16):
 for k in range(16):
  x=2*arb.pi()*j/16;y=2*arb.pi()*k/16
  v=2*(I*centers['f2']*(I*y).exp()-I*centers['f12']*(I*(x-y)).exp()-2*I*centers['f122']*(I*(x-2*y)).exp()).real
  err=2*(eps['f2']+eps['f12']+2*eps['f122']);v+=arb(0,err.upper())
  checked.append(dict(indices=[j,k],Fy=v.str(70,more=True)))
  if not v.contains(0):point=(j,k,x,y,abs(v).lower());break
 if point is not None:break
if point is None:raise ValueError('no certified regular grid point')
j,k,x,y,d=point;L=2*(U['f1']+U['f12']+U['f122']);A=2*(U['f12']+2*U['f122']);B=2*(U['f2']+U['f12']+4*U['f122'])
steps=[]
for power in range(3,13):
 h=arb.pi()/2**power;delta=(d-A.upper()*h.upper()).lower();certified=False
 if delta>0:
  r=(delta/(2*B.upper())).mid();m=(d-A.upper()*h.upper()-B.upper()*r).lower()
  lhs=(L.upper()*h.upper()).upper();rhs=(m*r).lower();certified=m>0 and lhs<rhs
 else:r=arb(0);m=arb(0);lhs=arb(0);rhs=arb(0)
 steps.append(dict(displacement=f'pi/{2**power}',certified=certified,vertical_radius=str(r),Fy_path_modulus_lower=str(m),
   horizontal_variation_upper=str(lhs),vertical_bracket_lower=str(rhs)))
 if certified:break
out=dict(status='ACTUAL_D2_COEFFICIENT_DISKS_CERTIFY_REGULAR_GRID_AND_SUFFICIENT_FINITE_STEP',grid_checked=checked,
 selected_regular_grid_indices=[j,k],Fy_modulus_lower=str(d),L=str(L.upper()),A=str(A.upper()),B=str(B.upper()),steps=steps,
 finite_step_exists=any(s['certified'] for s in steps),coefficient_certificate_sha256=hashlib.sha256(raw).hexdigest(),
 theorem='theory/phase5/D2_REGULAR_CURVE_AND_OUTPUT.md section3',implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 earlier_failed_steps_scope='Only failure of this sufficient bound; no assertion that earlier exact roots do not exist.',
 exact_history_inputs_frozen=False,independent_waveform_confirmation=False,scientific_gate_awarded=False)
(Path(__file__).parent/'certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
