"""Exact numerical-domain refinement, keeping the whole physical frequency plane."""
import json,hashlib
from fractions import Fraction as F
from pathlib import Path
from flint import arb,ctx
from p5_campaign import ROOT
from p5_compact_complement import old,upper_rational
import p5_d2_cross_coefficient_bounds as cross
ctx.prec=256;out=Path(__file__).parent;prior=ROOT/'data/raw/p5/D2_N42_single_output_refinement_v1'
namespace=dict(vars(cross));exec(compile((prior/'single_output_polynomial.py').read_text(),str(prior/'single_output_polynomial.py'),'exec'),namespace);P,lineage=namespace['polynomial']([2,4,4],[2,-4,2])
text=(prior/'parent_rectangle_bound.py').read_text().replace('return dict(ells=ells,magnetic=ms,','return dict(chi_exact_rational=str(chi),ells=ells,magnetic=ms,')
(out/'instrumented_bound.py').write_text(text);exec(compile(text,str(out/'instrumented_bound.py'),'exec'),namespace)
fd=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json').read_text());ds=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json').read_text())
r=namespace['bound_case']([2,4,4],[2,-4,2],['.15','-.50','.35'],96,old,fd,ds,polynomial_override=P,inner_union=8)
chi=F(r['chi_exact_rational']);B=[old.quantize_upper(arb(x['Fourier_modulus_ball_upper']),128) for x in fd['records']];step=arb.pi()/8;H=step/2
full=[j for j in range(-30,31) if abs(j*step)+H<=8];partial=[j for j in range(-30,31) if abs(j*step)-H<8 and j not in full]
indices=sorted(full+partial);records=[]
for j in indices:
 for k in indices:
  if j in full and k in full:continue
  cs=[old.ball(F(3,20))+j*step/96,old.ball(F(-1,2))+k*step/96,-old.ball(F(3,20))-old.ball(F(-1,2))-(j+k)*step/96]
  hs=[H/96,H/96,step/96]
  if not all(abs(c)-h>arb(1)/100 for c,h in zip(cs,hs)):raise ValueError('partial boundary cell leaves the proven soft-safe region')
  Q=[F(old.quantize_upper(abs(c)+h,40),2**40) for c,h in zip(cs,hs)]
  poly=sum((v*Q[0]**a*Q[1]**b*Q[2]**c for (a,b,c),v in P.items()),F(0))
  pcell=chi*F(B[abs(j)]*B[abs(k)]*max(B[abs(j+k+d)] for d in [-1,0,1]),2**384)*poly
  records.append(dict(j=j,k=k,coefficient_of_step_squared=str(pcell)))
# Use fresh high precision only for geometric areas. The majorant constants
# above are the exact SAME256-bit upward quantized rationals as the FFT sum.
ctx.prec=384;step=arb.pi()/8;H=step/2;removed=arb(0)
for row in records:
 fractions=[]
 for index in [row['j'],row['k']]:
  left=index*step-H;right=index*step+H;length=min(right,arb(8))-max(left,arb(-8))
  if not length.lower()>0:raise ValueError('invalid positive boundary intersection')
  fractions.append((length/step).lower())
 removed+=old.ball(F(row['coefficient_of_step_squared']))*step**2*fractions[0]*fractions[1]
old_bound=arb(r['Gamma_complex_phase_modulus_bound']).upper();correction=removed.lower();new=(old_bound-correction).upper()
if not 0<new<old_bound:raise ValueError('fractional refinement invalid')
result=dict(status='RIGOROUS_FULL_FREQUENCY_MAIN_COMPLEMENT_WITH_PARTIAL_CELL_AREAS',
 H_spectral_complement_upper=str((4*arb.pi()*new).upper()),old_full_cell_H_upper=str((4*arb.pi()*old_bound).upper()),
 Gamma_unit_full_cell_complement_upper=str(old_bound),Gamma_unit_partial_inside_majorant_lower=str(correction),partial_cells=len(records),cells=records,
 physical_scope='No physical cutoff. The old FFT sum is an explicit piecewise constant majorant. Only its known density on the portion INSIDE the intended native8sigma parent rectangle is removed. The entire outside region, soft strips and infinity remain charged.',
 core_rounding_scope='Native core quadrature, field and rounding errors are separate; this bounds only the complement of the intended exact rectangle.',
 source_bound=r,source_lineage=lineage,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scientific_gate_awarded=False)
(out/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(result['H_spectral_complement_upper'], 'partial_cells',len(records))
