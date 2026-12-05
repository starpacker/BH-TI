"""Disjoint exact-source spectral core cells and immutable profile requests.

No input spectrum is cut off. Every noncomputed cell remains charged by its
original positive full-source majorant, together with the unbounded tail.
"""
import argparse,hashlib,itertools,json,math
from fractions import Fraction as F
from pathlib import Path
from flint import arb,ctx
from p5_campaign import ROOT
from p5_compact_complement import old,upper_rational
def polynomial(ells,ms):
    if ells!=[2,2,4] or ms!=[2,2,-4]:raise ValueError('fixed main repeated harmonics only')
    P,bindings=old.polynomial()
    return P,[dict(approved_complete_source_inventory_sha256=bindings)]
from p5_input_bounds import normalization_interval

CASES=[([2, 2, 4], [2, 2, -4], ['.15', '.15', '-.50']), ([2, 2, 4], [2, 2, -4], ['.35', '.35', '-.50']), ([2, 2, 4], [2, 2, -4], ['.23', '.23', '-.64']), ([2, 2, 4], [2, 2, -4], ['.41', '.41', '-.64'])]


def native_kernel_mass_factor(ells):
    g=arb(1)
    for ell in ells:g*=arb(12 if ell==2 else 180).sqrt()
    return g/(16*arb.pi()**3)


def core_cells(carriers,width,inner=7):
    centers=list(map(F,carriers));step=arb.pi()/8;H=step/2;delta=width*sum(centers)
    core=[j for j in range(-int(4*inner),int(4*inner)+1) if abs(j*step)+H<=inner]
    nearest=int((old.ball(delta)/step+arb(1)/2).floor().unique_fmpz())
    qs=[q for q in range(-nearest-4*inner,-nearest+4*inner+1) if abs(q*step+old.ball(delta))+step<=inner]
    candidates=set(itertools.product(core,core))
    for q in qs:
        for k in core:
            if q-k not in core:candidates.add((q-k,k))
        for j in core:
            if q-j not in core:candidates.add((j,q-j))
    cells=[]
    for j,k in sorted(candidates):
        boxes=[(old.ball(centers[0])+j*step/width,H/width),
            (old.ball(centers[1])+k*step/width,H/width),
            (-old.ball(centers[0])-old.ball(centers[1])-(j+k)*step/width,step/width)]
        if all(abs(c)-h>arb(1)/100 for c,h in boxes):cells.append((j,k))
    return cells


def build(outdir,budget='1e-9',minimum_frequency='.06'):
    outdir=Path(outdir);outdir.mkdir(parents=True,exist_ok=False);ctx.prec=256
    fdpath=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json'
    baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    if hashlib.sha256(fdpath.read_bytes()).hexdigest()!=baseline[str(fdpath.relative_to(ROOT))]:raise ValueError('approved input Fourier envelope changed')
    fd=json.loads(fdpath.read_text());B=[old.quantize_upper(arb(r['Fourier_modulus_ball_upper']),128) for r in fd['records']]
    step=arb.pi()/8;H=step/2;width=96;requests={};cases=[]
    complement_path=ROOT/'data/raw/p5/D2_main_repeat_complements_v1.json'
    complements=json.loads(complement_path.read_text())['cases']
    for case_index,(ells,ms,carriers) in enumerate(CASES):
        centers=list(map(F,carriers));delta=width*sum(centers)
        nearest=int((old.ball(delta)/step+arb(1)/2).floor().unique_fmpz())
        if not abs(old.ball(delta)-nearest*step)<H:raise ArithmeticError('input shift not enclosed by the original three cells')
        P,lineage=polynomial(ells,ms);degree=max(map(sum,P));denominator=math.lcm(*(v.denominator for v in P.values()))
        integer_coeff={key:int(value*denominator)*2**(40*(degree-sum(key))) for key,value in P.items()}
        chi=F(width)
        for ell,carrier in zip(ells,carriers):chi*=upper_rational(normalization_interval(carrier,width))/old.GLOW[ell]
        rows=[]
        for j,k in core_cells(carriers,width):
            q=j+k
            numeric_centers=[old.ball(centers[0])+j*step/width,old.ball(centers[1])+k*step/width,
                -old.ball(centers[0])-old.ball(centers[1])-q*step/width]
            halves=[H/width,H/width,step/width]
            Q=[old.quantize_upper(abs(c)+h,40) for c,h in zip(numeric_centers,halves)]
            powers=[[v**n for n in range(degree+1)] for v in Q]
            pvalue=sum(c*powers[0][p]*powers[1][r]*powers[2][s] for (p,r,s),c in integer_coeff.items())
            Fproduct=B[abs(j)]*B[abs(k)]*max(B[abs(q+nearest+d)] for d in [-1,0,1])
            # Exact rational coefficient of step^2 in this very same
            # positive envelope, with the original dyadic quantization.
            pcell=chi*F(Fproduct*pvalue,2**(384+40*degree)*denominator)
            mass=old.ball(chi*F(Fproduct*Q[0]**2*Q[1]**2*Q[2]**2,2**(384+240)))*step**2*native_kernel_mass_factor(ells)
            eligible=all(abs(c)-h>arb(minimum_frequency) and 8*h<abs(c).lower() for c,h in zip(numeric_centers,halves))
            keys=[];specifications=[]
            for ell,base,index,multiple,c,h in zip(ells,[centers[0],centers[1],-centers[0]-centers[1]],[j,k,-q],[1,1,2],numeric_centers,halves):
                key=f'{ell}:{base}:{index}:{multiple}';keys.append(key)
                specifications.append(dict(id=key,ell=ell,carrier_base=str(base),cell_index=index,
                    half_width_multiple=multiple,center=c.str(90,more=True),scale=h.str(90,more=True),
                    degree=max(20,math.ceil(((ell-1)*(ell+2)/2+.25)/(2*float(abs(c).lower())*math.log(8)))+10),
                    radius=256 if abs(c).lower()<arb('.12') else 128))
            rows.append(dict(indices=[j,k],positive_majorant_coefficient_of_step_squared=str(pcell),
                original_majorant_cell_upper=str((old.ball(pcell)*step**2).upper()),
                physical_native_K_input_mass_upper=str(mass.upper()),eligible=eligible,profiles=keys,
                _weight=pcell,_specifications=specifications))
        # Ordering only chooses where to spend computation. It changes no
        # physical input, registered selection rule or acceptance threshold.
        rows.sort(key=lambda r:r['_weight'],reverse=True)
        remaining=sum((r['_weight'] for r in rows),F(0));selected=0
        for row in rows:
            row['selected']=False
            if not old.ball(remaining)*step**2>arb(budget):break
            if not row['eligible']:continue
            row['selected']=True;selected+=1;remaining-=row['_weight']
            for request in row['_specifications']:requests[request['id']]=request
        for row in rows:
            row.setdefault('selected',False);row.pop('_weight');row.pop('_specifications')
        complement=complements[case_index]
        if list(map(F,complement['exact_decimal_carriers']))!=centers:raise ValueError('wrong source complement case')
        residual=(arb(complement['Gamma_complex_phase_modulus_bound'])+old.ball(remaining)*step**2).upper()
        cases.append(dict(ells=ells,magnetic=ms,carriers=carriers,width=width,source_lineage=lineage,
            strict_union7_complement_upper=complement['Gamma_complex_phase_modulus_bound'],
            uncomputed_core_majorant_coefficient_of_step_squared=str(remaining),
            total_remaining_original_source_bound=str(residual),selected_cells=selected,total_cells=len(rows),cells=rows))
        print(json.dumps(dict(case=case_index,selected_cells=selected,total_cells=len(rows),remaining_bound=str(residual))),flush=True)
    result=dict(status='FROZEN_NUMERICAL_CERTIFICATION_REQUESTS_NOT_D2_COEFFICIENTS',cases=cases,profiles=list(requests.values()),
        computational_uncomputed_core_budget=budget,computational_min_frequency=minimum_frequency,
        physical_scope='All excluded computational cells retain their full original source bounds. No input filter, physical constraint relaxation, or analytic response-class prior.',
        normalization='Native physical unit-news K mass includes product(g)/(16*pi^3) relative to chi-envelope monomial(2,2,2).',
        complement_sha256=hashlib.sha256(complement_path.read_bytes()).hexdigest(),
        fourier_sha256=hashlib.sha256(fdpath.read_bytes()).hexdigest(),
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (outdir/'executed_manifest_source.py').write_bytes(Path(__file__).read_bytes())
    with (outdir/'manifest.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(json.dumps(dict(profile_requests=len(requests))),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--outdir',type=Path,required=True);p.add_argument('--budget',default='1e-9')
    p.add_argument('--minimum-frequency',default='.06');a=p.parse_args();build(a.outdir,a.budget,a.minimum_frequency)
