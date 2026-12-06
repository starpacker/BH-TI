"""Refine physical waveform error rather than only one test projection."""
import copy,hashlib,json
from fractions import Fraction as F
from pathlib import Path
from flint import arb,ctx,fmpq
from p5_campaign import ROOT
from p5_waveform_core_error import overlap_error_squared
ctx.prec=384;out=Path(__file__).parent
selection=ROOT/'data/raw/p5/D2_N42_B_core_norms_v1/selection_manifest.json';error=ROOT/'data/raw/p5/D2_N42_B_core_waveform_error_partial_v1/certificate.json'
m=json.loads(selection.read_text());r=json.loads(error.read_text());old={(x['j'],x['k']) for x in m['rows'] if x['selected']};available={(x['j'],x['k']) for x in m['rows'] if x.get('selectable',True) and not x['selected']}
rows=[x for x in r['rows'] if (x['j'],x['k']) not in old]
def ranking(x):
 a=F(x['u'][1])-F(x['u'][0]);b=F(x['v'][1])-F(x['v'][0]);a,b=min(a,b),max(a,b)
 return float(F(x['error'])**2*(a*a*b-a**3/3))
order=sorted([x for x in rows if (x['j'],x['k']) in available],key=ranking,reverse=True);chosen=set();attempts=[]
for n in range(0,len(order)+32,32):
 chosen={(x['j'],x['k']) for x in order[:n]};remaining=[x for x in rows if (x['j'],x['k']) not in chosen];q=overlap_error_squared(remaining)
 bound=(arb(fmpq(q.numerator,q.denominator))/(2*arb.pi())**3).sqrt().upper();attempts.append(dict(cells=len(chosen),uncomputed_complex_time_L2_bound=bound.str(100,more=True)))
 if bound<=arb('1e-6'):break
else:raise ArithmeticError('the uncomputed waveform budget remains unresolved')
result=copy.deepcopy(m)
for x in result['rows']:x['selected']=(x['j'],x['k']) in chosen
H=sum((arb(x['H_modulus_upper']).upper() for x in result['rows'] if not x['selected']),arb(0)).upper();result.update(selected_cells=len(chosen),uncomputed_H_modulus_upper=H.str(100,more=True),supplemental_scope='Additional actual B models for ALL-TIME waveform core uncertainty. Original355 models are retained separately; standalone supplemental H certificate is broad and not the final joint certificate.',already_integrated_core_selection_sha256=hashlib.sha256(selection.read_bytes()).hexdigest(),positive_waveform_error_source_sha256=hashlib.sha256(error.read_bytes()).hexdigest(),uncomputed_waveform_budget='1e-6',uncomputed_complex_time_L2_bound=bound.str(100,more=True),selection_attempts=attempts,physical_thresholds_changed=False,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
with (out/'selection_manifest.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')
print('Additional full-source models:',len(chosen),'remaining entire-time core bound:',bound,flush=True)
