"""Refine the same physical B output using its own source channel, not cyclic sum."""
import json,inspect,hashlib
from fractions import Fraction as F
from pathlib import Path
from flint import ctx,arb
from p5_campaign import ROOT
from p5_compact_complement import old
import p5_d2_cross_coefficient_bounds as cross
ctx.prec=256;out=Path(__file__).parent
text=inspect.getsource(cross.polynomial)
if text.count('[(0,1,2),(1,2,0),(2,0,1)]')!=1:raise ValueError('source slots changed')
text=text.replace('[(0,1,2),(1,2,0),(2,0,1)]','[(0,1,2)]')
(out/'single_output_polynomial.py').write_text(text);namespace=dict(vars(cross));exec(compile(text,str(out/'single_output_polynomial.py'),'exec'),namespace);single=namespace['polynomial']
text2=inspect.getsource(cross.bound_case).replace('sums={};total=F(0)','sums={};total=F(0);removed_total=F(0)').replace('            value-=covered','            removed_total+=coefficient*F(covered,2**(384+Qbits*(p+q+r)))\n            value-=covered').replace('return dict(ells=ells,magnetic=ms,','return dict(removed_coefficient_of_step_squared=str(chi*removed_total),ells=ells,magnetic=ms,')
(out/'audit_bound.py').write_text(text2);exec(compile(text2,str(out/'audit_bound.py'),'exec'),namespace);bound=namespace['bound_case']
fd=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json').read_text());ds=json.loads((ROOT/'data/raw/p4/input_fourier_envelope/attempt3/derivatives.json').read_text())
base=ROOT/'data/raw/p5/D2_N42_tight_core_campaign_v1';bp=ROOT/'data/raw/p5/D2_N42_other_pairing_tight_bounds_v2';raw=(base/'manifest.json').read_bytes();manifest=json.loads(raw);parent=json.loads((bp/'certificate.json').read_text())
if hashlib.sha256(raw).hexdigest()!=parent['manifest_sha256']:raise ValueError('wrong source cell chain')
step=arb.pi()/8;H=step/2;answers=[];resources=[]
for ci,case in enumerate(manifest['cases']):
    P,lineage=single(case['ells'],case['magnetic']);full,_=cross.polynomial(case['ells'],case['magnetic'])
    if any(v<0 or v>full.get(k,F(0)) for k,v in P.items()):raise ValueError('single source is not a positive sub-polynomial')
    complement=bound(case['ells'],case['magnetic'],case['carriers'],96,old,fd,ds,polynomial_override=P,inner_union=7)
    centers=list(map(F,case['carriers']));explicit=F(0);uncomputed=F(0);core=arb(0);count=0
    for index,row in enumerate(case['cells']):
        j,k=row['indices'];cs=[old.ball(centers[0])+j*step/96,old.ball(centers[1])+k*step/96,-old.ball(centers[0])-old.ball(centers[1])-(j+k)*step/96]
        Q=[F(old.quantize_upper(abs(c)+h,40),2**40) for c,h in zip(cs,[H/96,H/96,step/96])]
        evaluate=lambda poly:sum((v*Q[0]**a*Q[1]**b*Q[2]**c for (a,b,c),v in poly.items()),F(0))
        ratio=evaluate(P)/evaluate(full);pcell=F(row['positive_majorant_coefficient_of_step_squared'])*ratio;explicit+=pcell
        if not row['selected']:uncomputed+=pcell;continue
        path=bp/'cells'/f'case{ci}'/f'{index:05d}.json';payload=path.read_bytes();record=json.loads(payload)
        if record['ells']!=case['ells'] or record['magnetic']!=case['magnetic']:raise ValueError('wrong actual source cell')
        target=next(r for r in record['cyclics'] if r['target']==2)
        candidate=(arb(row['physical_native_K_input_mass_upper']).upper()*arb(target['C_modulus_upper']).upper()).upper()
        core+=min((old.ball(pcell)*step**2).upper(),candidate);count+=1;resources.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(payload).hexdigest()))
    if explicit!=F(complement['removed_coefficient_of_step_squared']):raise ValueError('single-output exact positive convolution identity failed')
    g=(arb(complement['Gamma_complex_phase_modulus_bound']).upper()+old.ball(uncomputed)*step**2+core).upper()
    answers.append(dict(component=['V1b','V2'][ci],H_modulus_upper=str((4*arb.pi()*g).upper()),single_output_Gamma_unit_bound=str(g),entire_source_complement=complement,
        exact_positive_convolution_identity=True,computed_cells=count,computed_core_upper=str(core.upper()),uncomputed_coefficient_of_step_squared=str(uncomputed),source_lineage=lineage))
# A conservative intended-parent-rectangle complement for the main V1a core.
ells=[2,4,4];ms=[2,-4,2];carriers=['.15','-.50','.35'];P,_=single(ells,ms)
rect=inspect.getsource(cross.bound_case).replace('            value-=covered','            covered=int(sum(x*y for x,y,s in zip(cc,D[r],safe3) if s))\n            value-=covered')
(out/'parent_rectangle_bound.py').write_text(rect);exec(compile(rect,str(out/'parent_rectangle_bound.py'),'exec'),namespace);rbound=namespace['bound_case']
main=[]
for half in [6,7,8]:
    r=rbound(ells,ms,carriers,96,old,fd,ds,polynomial_override=P,inner_union=half)
    main.append(dict(intended_parent_halfwidth_sigma=half,H_spectral_complement_upper=str((4*arb.pi()*arb(r['Gamma_complex_phase_modulus_bound']).upper()).upper()),source_bound=r))
result=dict(status='RIGOROUS_SINGLE_OUTPUT_PAIRING_BOUNDS_WITH_ORIGINAL_FULL_SOURCE',other_interactions=answers,main_spectral_complements=main,
 component_scope='Only the measured B output is selected; all its source operators and all physical frequencies remain. The three distinct N42 phase-dependent interactions are not discarded.',
 source_cell_ledger=resources,parent_bound_certificate_sha256=hashlib.sha256((bp/'certificate.json').read_bytes()).hexdigest(),
 exact_real_partner_conjugation=True,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scientific_gate_awarded=False,
 core_scope='Main complement encloses outside the intended mathematical parent rectangle via a slightly smaller union of full Fourier cells. Native quadrature/rounding errors remain separate.')
(out/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(dict(other=[dict(component=r['component'],H=r['H_modulus_upper']) for r in answers],main=[dict(half=r['intended_parent_halfwidth_sigma'],H=r['H_spectral_complement_upper']) for r in main]),indent=2))
