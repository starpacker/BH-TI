"""Lossless rational raw S/f matrices for the actual EEE source.

Recompute KS algebra privately, then invert its exact basis transformation.
Exporting combined polynomials preserves source cancellations before interval
evaluation. No physical source, regulator or approved module is edited.
"""
import argparse,hashlib,json,time
from pathlib import Path
import sympy as sp
from p5_campaign import ROOT
from p3_v9_source import PINNED_SHA256,source_sha256

ALLOWED=((2,2,4),(2,4,2),(4,2,2),(2,4,4),(4,2,4),(4,4,2),(4,4,4))


def export(angles,out):
    angles=tuple(angles);out=Path(out)
    if angles not in ALLOWED:raise ValueError('registered EEE multipoles only')
    if source_sha256()!=PINNED_SHA256:raise ValueError('published source changed')
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic()
    baseline=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files']
    paths=[ROOT/'src/p4_time_radial_source.py',ROOT/'src/p4_ks_source.py'];texts=[];bindings={}
    for path in paths:
        data=path.read_bytes();h=hashlib.sha256(data).hexdigest()
        if h!=baseline[str(path.relative_to(ROOT))]:raise ValueError('approved algebra module changed')
        texts.append(data.decode());bindings[str(path.relative_to(ROOT))]=h;(out/(h+'.py')).write_bytes(data)
    old='if angles not in ((2,2,4),(2,4,2),(4,2,2)):'
    if texts[0].count(old)!=1:raise ValueError('unexpected angular gate')
    radial=texts[0].replace(old,'if angles not in '+repr(ALLOWED)+':')
    needle='return dict(operators=tuple(operators),certificate='
    if texts[1].count(needle)!=1:raise ValueError('unexpected return protocol')
    ks_source=texts[1].replace(needle,'return dict(operators=tuple(operators),_localized=T,_algebra=t,certificate=')
    rns={'__file__':str(paths[0]),'__name__':'_p5_raw_radial'};exec(compile(radial,str(paths[0]),'exec'),rns)
    ns={'__file__':str(paths[1]),'__name__':'_p5_raw_ks'};exec(compile(ks_source,str(paths[1]),'exec'),ns)
    ns['compile_radial']=rns['compile_radial'];record=ns['compile_ks'](angles)
    T=record['_localized'];t=record['_algebra'];C=t.convert
    u=C(t.u);v=C(t.v);r=C(t.FIELD.gens[2]);I=C(sp.I);f=(r-2)/r
    A=lambda w,l:-I*w+2*C(sp.Rational(27 if l==2 else 121,28))/(1-4*I*w)
    B1=(2*I*u/(r-2)-A(u,angles[0]))/f
    B2=(2*I*v/(r-2)-A(v,angles[1]))/f;D=1/f
    raw={(0,0):T[0,0]+B2*T[0,1]+B1*T[1,0]+B1*B2*T[1,1],
         (0,1):D*T[0,1]+B1*D*T[1,1],(1,0):D*T[1,0]+D*B2*T[1,1],(1,1):D*D*T[1,1]}
    rows=[]
    for key,value in raw.items():
        exponents=list(value.exponents)
        if exponents[-2:]!=[0,0]:raise ArithmeticError('auxiliary filters did not cancel exactly')
        terms=[]
        for powers,coefficient in sorted(value.numer.items()):
            a=t.ALG.to_sympy(coefficient);real=sp.simplify(sp.re(a));imag=sp.simplify(sp.im(a))
            if not real.is_Rational or not imag.is_Rational:raise ArithmeticError('unsupported nonrational source coefficient')
            terms.append(dict(powers=list(powers),real=str(real),imag=str(imag)))
        degree=max(p['powers'][2] for p in terms) if terms else -1
        gap=sum(exponents[3:7])-degree
        if gap<2:raise ArithmeticError('raw source/f matrix lacks proved O(r^-2)')
        rows.append(dict(basis=list(key),denominator_exponents=exponents,numerator=terms,radial_degree_gap=gap))
    result=dict(status='EXACT_COMPLETE_RAW_SOURCE_OVER_F_MATRICES',angles=angles,records=rows,
        denominator_factors=['u','v','u+v','r','r-2','2*r+3','3*r+1','1-4*i*u','1-4*i*v'],
        angular_factor='KK*JS000*sqrt((2*l1+1)*(2*l2+1)*(2*lout+1)/(4*pi)), restored exactly once',
        source_sha256=source_sha256(),ks_certificate=record['certificate'],approved_source_bindings=bindings,
        transforms='Invert zeta=(Phi_r-A*Phi)/f and undo the KS phase derivative; no operator term removed.',
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed_seconds=time.monotonic()-started)
    (out/'executed_source.py').write_bytes(Path(__file__).read_bytes())
    (out/'private_radial_source.py').write_text(radial);(out/'private_ks_source.py').write_text(ks_source)
    with (out/'matrix.json').open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(json.dumps(dict(angles=angles,terms=[len(a['numerator']) for a in rows],gaps=[a['radial_degree_gap'] for a in rows],elapsed_seconds=result['elapsed_seconds'])),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--angles',required=True,nargs=3,type=int);p.add_argument('--outdir',required=True,type=Path)
    a=p.parse_args();export(a.angles,a.outdir)
