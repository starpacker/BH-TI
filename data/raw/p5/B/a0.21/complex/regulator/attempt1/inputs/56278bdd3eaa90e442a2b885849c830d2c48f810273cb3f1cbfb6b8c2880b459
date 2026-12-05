"""Exact registered signed-mode/phase inventory; no fabricated GR coefficients."""
import hashlib,json,math
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
from sympy.physics.wigner import wigner_3j
from p5_campaign import ROOT,load_registration
PREREG='129dd04e8d224dac4bb8b8831b17540f6f5eeb02'


def inventory():
    d=load_registration(ROOT,PREREG)['experiment_D2'];modes=[]
    for k,t in enumerate(d['triads']):
        for j,(ell,m,omega) in enumerate([*t['parents'],t['reference']]):
            phase=[0,0]
            if j==2:phase[k]=1
            for sign in (1,-1):
                modes.append(dict(id=f'triad{k+1}_{j+1}_'+('primary' if sign==1 else 'reality'),ell=ell,m=sign*m,omega=str(sign*Decimal(omega)),phase_power=[sign*x for x in phase],reality_prefactor=1 if sign==1 else (-1)**abs(m)))
    rows=[];groups={}
    for indexes in combinations_with_replacement(range(len(modes)),3):
        mm=[modes[i] for i in indexes];ells=[m['ell'] for m in mm];ms=[m['m'] for m in mm]
        if sum(ms)!=0 or sum(ells)%2 or max(ells)>sum(ells)-max(ells):continue
        angular=wigner_3j(*ells,*ms)
        if angular==0:continue
        counts=Counter(indexes);weight=Fraction(math.prod(m['reality_prefactor'] for m in mm),math.prod(math.factorial(n) for n in counts.values()))
        phase=[sum(m['phase_power'][j] for m in mm) for j in (0,1)]
        row=dict(modes=mm,phase_power=phase,weight_multiplying_exact_signed_Gamma3=str(weight),angular_3j_exact_selection_diagnostic=str(angular),nominal_frequency_sum=str(sum((Decimal(m['omega']) for m in mm),Decimal(0))),frequency_sum_is_not_an_exclusion_rule=True)
        groups.setdefault(str(tuple(phase)),[]).append(len(rows));rows.append(row)
    harmonics=sorted({tuple(r['phase_power']) for r in rows if r['phase_power']!=[0,0]})
    return dict(status='EXACT_REGISTERED_CUBIC_PHASE_INVENTORY_NOT_GR_COEFFICIENT_DATA',preregistration=PREREG,signed_component_count=len(modes),triples=rows,group_row_indexes=groups,nonconstant_harmonics=[list(h) for h in harmonics],
        formula='A3=c0+2Re[f1 exp(iPhi1)+f2 exp(iPhi2)+f12 exp(i(Phi1-Phi2))+f122 exp(i(Phi1-2Phi2))]',
        weight_rule='A3=Gamma3[J,J,J]/6; unordered signed triples have weight1/product(repetition factorial), times exact signed-reality prefactors. Gamma3 is full3cyclic physical contraction. Do not multiply another angular coefficient: listed3j is a selection diagnostic only.',
        physical_coefficients_computed=False,equal_A3_curve_proved=False,second_order_GR_waveform_computed=False,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),preregistration_sha256=hashlib.sha256((ROOT/'configs/p5_preregister.yaml').read_bytes()).hexdigest())


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=inventory()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps({'status':r['status'],'signed_components':r['signed_component_count'],'triples':len(r['triples']),'harmonics':r['nonconstant_harmonics']}))
