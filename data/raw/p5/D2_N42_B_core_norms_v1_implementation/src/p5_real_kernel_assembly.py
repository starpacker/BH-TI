"""Assemble separately certified real integrals; no target identity or fit."""
import argparse,csv,hashlib,json,math
from pathlib import Path
from flint import acb,arb,ctx
from p3_v9_overlap import parse_acb_ball
from p5_campaign import ROOT


def build():
    ctx.prec=384;parts={};lineage=[]
    for part,attempt in [('horizon',1),('finite',2),('tail',2),('linear',2)]:
        path=ROOT/f'data/raw/p5/D2_real_integrals/{part}/attempt{attempt}/result.json'
        r=json.loads(path.read_text());source=path.parent/'executed_integral_source.py'
        if hashlib.sha256(source.read_bytes()).hexdigest()!=r['implementation_sha256']:
            raise ValueError('executed component source changed')
        if r['part']!=part or r['parameter_radius']!='1e-30':raise ValueError('different declared physical rectangle')
        if r['closure']!='freqs[2]=-(freqs[0]+freqs[1])' or len(r['frequencies'])!=3:raise ValueError('incorrect dependent frequency closure')
        for value,center,multiple in zip(r['frequencies'],['.23','.41','-.64'],[1,1,2]):
            frequency=parse_acb_ball(value);expected=arb(center)
            domain=acb(arb(expected.mid(),multiple*arb('1e-30')))
            if not frequency.imag.is_zero() or not frequency.contains(domain):raise ValueError('component does not enclose the requested real rectangle')
            if abs(frequency.real.mid()-expected)>arb('1e-100') or frequency.real.rad()>multiple*arb('1.1e-30'):
                raise ValueError('different component center or radius')
        for name,digest in r['dependencies_sha256'].items():
            if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:raise ValueError('component dependency changed')
        parts[part]=r;lineage.append(dict(path=str(path.relative_to(ROOT)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    linear_path=ROOT/lineage[-1]['path']
    if hashlib.sha256(linear_path.read_bytes()).hexdigest()!=parts['tail']['linear_input_sha256']:raise ValueError('tail connection amplitudes use another linear certificate')
    eps=arb(parts['finite']['metadata']['epsilon']);end=arb(parts['finite']['metadata']['end'])
    if any(arb(h['epsilon'])!=eps for h in parts['horizon']['metadata']):raise ValueError('horizon/finite endpoints do not join')
    if end!=80 or any(arb(t['radius'])!=end or len(t['sectors'])!=8 for t in parts['tail']['metadata']):raise ValueError('finite/tail endpoints or signed sectors incomplete')
    if [r['ell'] for r in parts['linear']['metadata']]!=[2,2,4]:raise ValueError('wrong physical angular multipoles')
    z=parse_acb_ball;u=acb(arb('.23',arb('1e-30')));v=acb(arb('.41',arb('1e-30')))
    fs=[u,v,-u-v];gs=[arb(12).sqrt(),arb(12).sqrt(),arb(180).sqrt()];channels=[];K=acb(0)
    for target in range(3):
        i,j=[k for k in range(3) if k!=target]
        overlap=sum((z(parts[p]['integrals'][target]) for p in ['horizon','finite','tail']),acb(0))
        Ai=z(parts['linear']['metadata'][i]['Ain']);Aj=z(parts['linear']['metadata'][j]['Ain'])
        At=z(parts['linear']['metadata'][target]['Ain']);Ot=z(parts['linear']['metadata'][target]['Aout'])
        w=-fs[target];D=2*acb(0,1)*w*At.conjugate()
        if any(a.contains(0) for a in [D,Ai,Aj,At]):raise ArithmeticError('physical divisor unresolved')
        B=acb(0,1)*w*gs[target]*overlap/(2*fs[i]*fs[j]*gs[i]*gs[j]*D*Ai*Aj)
        C=-Ot/At*B;K+=C
        channels.append(dict(index=target+1,overlap=str(overlap),B=str(B),C=str(C),D_out=str(D)))
    comparisons=[]
    for label in ['coarse','medium','fine','boundary','horizon_regulator']:
        path=ROOT/f'data/raw/p5/A/AH2/EEE/{label}/batch_v1_attempt1/data_cyclic.csv'
        rows=list(csv.DictReader(path.open()))
        values=[acb(r['C_re'],r['C_im']) for r in rows]
        comparisons.append(dict(label=label,C=list(map(str,values)),K=str(sum(values,acb(0))),
            K_absolute_gap_midpoint=str(abs(sum(values,acb(0))-K).mid()),
            native_values_inside_interval=all(z(ch['C']).contains(q) for ch,q in zip(channels,values)),
            scope='Independent native values have empirical solver/source/boundary errors; interval containment of an uncorrected decimal point is not required.',
            data_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return dict(status='ACTUAL_REAL_FULL_KERNEL_INTERVAL_RESULT_PENDING_INDEPENDENT_REVIEW',
        exact_declared_domain='u=.23+[-1e-30,1e-30], v=.41+[-1e-30,1e-30], w3=-(u+v), all real',
        angular=[[2,2],[2,2],[4,-4]],K=str(K),nonzero_interval=not K.contains(0),
        channels=channels,independent_native_comparisons=comparisons,lineage=lineage,
        scope='Actual complete three-cyclic physical kernel on one tiny real rectangle. This is NOT a finite-packet coefficient or a D2 derivative certificate.',
        D2_coefficient_certified=False,scientific_gate_awarded=False,
        analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps({k:r[k] for k in ['status','K','nonzero_interval','D2_coefficient_certified']}))
