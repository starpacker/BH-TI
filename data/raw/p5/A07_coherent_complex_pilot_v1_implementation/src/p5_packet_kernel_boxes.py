"""Actual complete physical complex kernels on continuous real rectangles.

Normalized canonical frequency Taylor fields are integrated by radial
Cauchy-Gauss, with a charged horizon and eight signed infinity sectors.
This is a kernel certificate, not yet its frequency convolution.
"""
import argparse,gzip,hashlib,json,time
from functools import lru_cache
from pathlib import Path
from flint import acb,arb,fmpq,ctx
from p5_campaign import ROOT
from p3_v9_overlap import polynomial
from p3_v9_source import PINNED_SHA256,source_sha256
from p5_frequency_scattering import analytic_remainder
from p5_frequency_jost_taylor import noise
from p5_frequency_profiles import near_horizon
from p5_raw_source_matrix import RawSourceMatrix
from p5_regular_source_matrix import RegularSourceMatrix
from p5_normalized_signed_tail import normalized_tail
import p3_v9_jost_certificate as j


def prepare_field(field):
    field['_coefficients']=tuple(acb(arb(re),arb(im)) for re,im in field['coefficients'])
    field['_bound']=arb(field['analytic_modulus_bound']).upper()
    field['_radius']=arb(field['analytic_parameter_radius'])


def value(field,t):
    coeff=field['_coefficients'];error=analytic_remainder(field['_bound'],len(coeff)-1,abs(t).upper()/field['_radius'])
    return polynomial(coeff,acb(t))+noise(error)


@lru_cache(maxsize=128)
def load_profile(path):
    path=Path(path)
    if path.suffix=='.gz':
        with gzip.open(path,'rt') as h:r=json.load(h)
    else:r=json.loads(path.read_text())
    if r['status']!='ACTUAL_NORMALIZED_CANONICAL_FREQUENCY_TAYLOR_GAUSS_FIELDS_NOT_PACKET_COEFFICIENT':raise ValueError('wrong canonical field certificate')
    for name,digest in r['dependencies_sha256'].items():
        if hashlib.sha256((path.parent/(digest+'.py')).read_bytes()).hexdigest()!=digest:raise ValueError('executed canonical source archive changed')
    c=arb(fmpq(r['center_exact']));s=arb(fmpq(r['scale_exact']))
    if not c.is_exact() or not s.is_exact():raise ValueError('profile domain precision insufficient')
    r['_center']=c;r['_scale']=s;previous=arb(r['horizon_endpoint']);prepare_field(r['master_reflection'])
    for panel in r['panels']:
        left=arb(panel['left']);right=arb(panel['right'])
        if previous!=left or not right>left or len(panel['nodes'])!=r['gauss_order']:raise ValueError('radial Gauss field coverage is incomplete')
        previous=right
        for node in panel['nodes']:prepare_field(node['n']);prepare_field(node['psi'])
    if previous!=r['exterior_radius']:raise ValueError('finite Gauss fields do not join infinity')
    r['_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    return r


def kernel_box(paths,frequencies,ells,ms):
    ctx.prec=384;start=time.monotonic()
    if source_sha256()!=PINNED_SHA256:raise ValueError('published complete source changed')
    records=[load_profile(str(p)) for p in paths];fs=list(map(acb,frequencies));parameters=[]
    if not (fs[0]+fs[1]+fs[2]).contains(0):raise ValueError('no real closure-plane point in requested boxes')
    for record,w,ell in zip(records,fs,ells):
        if record['ell']!=ell or not w.imag.is_zero() or not w.real.abs_lower()>0:raise ValueError('wrong real canonical field domain')
        c=record['_center'];s=record['_scale']
        if not abs(w.real-c).upper()<s:raise ValueError('frequency request is not strictly inside the exact field domain')
        parameters.append((w.real-c)/s)
    R=records[0]['exterior_radius'];gauss=records[0]['gauss_order'];count=len(records[0]['panels'])
    if any(r['exterior_radius']!=R or r['gauss_order']!=gauss or len(r['panels'])!=count for r in records):raise ValueError('different canonical Gauss geometries')
    reflections=[value(r['master_reflection'],t) for r,t in zip(records,parameters)]
    tail,tailmeta=normalized_tail(fs,ells,ms,reflections,radius=R)
    horizon=[]
    for r,w,ell in zip(records,fs,ells):
        c=w.real.mid();s=w.real.rad();eta=max(8*s,arb('1e-40'))
        h=near_horizon(c,s,ell,eta);lower=arb(r['complex_Ain_modulus_lower']).lower()
        if not lower>0:raise ValueError('complex normalization lower bound lost')
        horizon.append([arb(h['bounds'][0]).upper()/lower,arb(h['bounds'][1]).upper()/lower])
    channels=[];totalK=acb(0);gs=[arb(12 if ell==2 else 180).sqrt() for ell in ells]
    for target in range(3):
        i,jj=[s for s in range(3) if s!=target]
        angles=tuple(ells[s] for s in [i,jj,target]);matrix=RawSourceMatrix(angles,(ms[i],ms[jj]),fs[i],fs[jj])
        regular=RegularSourceMatrix(angles,(ms[i],ms[jj]),fs[i],fs[jj])
        hbound=arb(0);hr=arb(arb(33)/16,arb(1)/16)
        for (basis,_,_),entry in zip(regular.rows,regular.entries_z(1/hr)):
            hbound+=j.az(entry)*horizon[i][basis[0]]*horizon[jj][basis[1]]*horizon[target][0]/8
        finite=acb(0);qerror=arb(0)
        for panel_index in range(count):
            panels=[r['panels'][panel_index] for r in records];panel=panels[target]
            if any((p['left'],p['right'])!=(panel['left'],panel['right']) for p in panels):raise ValueError('radial Gauss partitions differ')
            left=arb(panel['left']);right=arb(panel['right']);h=right-left;Rg=arb(panel['radial_analytic_radius'])
            rr=acb(arb(left+h/2,Rg),arb(0,Rg));x=rr+2*(rr/2-1).log()
            bounds=[]
            for p in panels:bounds.append([arb(p['normalized_n_cauchy_modulus']).upper(),arb(p['normalized_psi_cauchy_modulus']).upper()])
            M=arb(0)
            for (basis,_,_),entry in zip(matrix.rows,matrix.entries_z(1/rr)):
                M+=j.az(entry)*bounds[i][basis[0]]*bounds[jj][basis[1]]*bounds[target][0]
            M*=j.az((2*acb(0,1)*fs[target]*x).exp())
            ratio=h/(2*Rg)
            if not 0<ratio<1:raise ValueError('Gauss analytic error geometry invalid')
            qerror+=2*h*M*ratio**(2*gauss)/(1-ratio)
            for node_index in range(gauss):
                nodes=[p['nodes'][node_index] for p in panels];r=arb(nodes[target]['r']);weight=arb(nodes[target]['weight'])
                if any(n['r']!=nodes[target]['r'] or n['weight']!=nodes[target]['weight'] for n in nodes):raise ValueError('Gauss nodes are not identical across fields')
                n=[value(a['n'],t) for a,t in zip(nodes,parameters)]
                psii=value(nodes[i]['psi'],parameters[i]);psij=value(nodes[jj]['psi'],parameters[jj])
                x=r+2*(r/2-1).log();source=matrix.source(n[i],psii,n[jj],psij,r)
                finite+=weight*n[target].conjugate()*source*(2*acb(0,1)*fs[target]*x).exp()
        overlap=finite+tail[target]+noise(j.up(hbound+qerror))
        C=-reflections[target]*gs[target]*overlap/(4*fs[i]*fs[jj]*gs[i]*gs[jj]);totalK+=C
        channels.append(dict(target=target,C=C.str(70,more=True),finite_normalized_overlap=finite.str(70,more=True),
            infinity_normalized_overlap=tail[target].str(70,more=True),horizon_positive_overlap_bound=str(j.up(hbound)),
            finite_gauss_positive_error=str(j.up(qerror)),infinity_sector_count=len(tailmeta[target]['sectors'])))
    return dict(status='ACTUAL_FULL_COMPLEX_REAL_KERNEL_BOX_NOT_PACKET_COEFFICIENT',K=totalK.str(70,more=True),channels=channels,
        exact_frequency_superset_intervals=[dict(center=str(w.real.mid().fmpq()),half_width=str(w.real.rad().fmpq())) for w in fs],
        scope='Uniform on the real closure-plane subset of exact dyadic intervals only. Complete cyclics and charged horizon, certified finite Gauss and all8infinity sectors.',
        profile_lineage=[dict(path=str(p),sha256=r['_sha256']) for p,r in zip(paths,records)],
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),bits=ctx.prec,elapsed_seconds=time.monotonic()-start,
        D2_coefficient_certified=False,scientific_gate_awarded=False)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--profiles',nargs=3,type=Path,required=True)
    p.add_argument('--u',required=True);p.add_argument('--v',required=True);p.add_argument('--halfwidth',required=True)
    p.add_argument('--out',required=True,type=Path);a=p.parse_args();ctx.prec=256
    fs=[acb(arb(a.u,arb(a.halfwidth))),acb(arb(a.v,arb(a.halfwidth)))];fs.append(-fs[0]-fs[1])
    result=kernel_box(a.profiles,fs,[2,2,4],[2,2,-4])
    with a.out.open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(json.dumps(dict(K=result['K'],elapsed_seconds=result['elapsed_seconds'])))
