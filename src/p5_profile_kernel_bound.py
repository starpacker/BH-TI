"""Continuous real full-kernel modulus bounds from actual canonical profiles."""
import argparse,hashlib,json
from pathlib import Path
from functools import lru_cache
from flint import acb,arb,ctx,fmpq
from p3_v9_overlap import parse_acb_ball
from p5_campaign import ROOT
from p5_regular_source_matrix import RegularSourceMatrix
import p3_v9_jost_certificate as j


def profile_domain(record):
    center=arb(fmpq(record['center_exact']));scale=arb(fmpq(record['scale_exact']))
    if not center.is_exact() or not scale.is_exact():raise ValueError('domain dyadics do not fit current precision')
    if not scale>0:raise ValueError('profile frequency scale must be positive')
    # This is an outward source/tail bounding box, not the declared field
    # domain. Only the exact center +/- scale is certified by the profile.
    return center,scale,acb(arb(center,scale))


def validate_radial_partition(record):
    intervals=[record['near_horizon']]+record['panels'];previous=arb(2)
    for row in intervals:
        left=arb(row['left']);right=arb(row['right'])
        if left!=previous or not right>left:raise ValueError('canonical radial coverage has a gap/overlap')
        previous=right
    if previous!=80:raise ValueError('canonical finite coverage does not join the infinity tail')


def normalized_tail_envelope(w,ell,radius):
    w=acb(w);R=arb(radius);mu=abs(w.real).lower();W=j.az(w)
    if not w.imag.is_zero() or not mu>0:raise ValueError('real nonzero frequency interval required')
    L=arb((ell-1)*(ell+2))/2
    JV=2*L*(2*L+3)/(3*(L*R+3))+2*L/(3*R)+1/R**2
    N=(JV/mu).exp();f=1-2/R;UH=arb(27 if ell==2 else 121)/28
    A=2*UH/abs(1-4*acb(0,1)*w).lower()
    # Unit incident solution: m_minus+R_reflect*exp(2iwx)*m_plus.
    # |R_reflect|<=1, |m_+/-|<=N, |f*m_+/-_r|<=JV*N.
    return j.up(2*N),j.up(2*N*((JV+W)/f**2+A/f))


def source_tail_bounds(matrix,radius=80,arcs=64):
    R=arb(radius);rho=arb(1)/32
    if not R*rho>=1:raise ValueError('exterior radius is outside the source disk')
    maxima=[arb(0)]*4
    for k in range(arcs):
        mid=2*arb.pi()*(2*k+1)/(2*arcs)
        theta=arb(mid.mid(),j.up(mid.rad()+arb.pi()/arcs))
        z=rho*(acb(0,1)*theta).exp()
        for q,value in enumerate(matrix.entries_z(z)):
            if not value.is_finite():raise ArithmeticError('source Cauchy disk contains an unresolved pole')
            maxima[q]=max(maxima[q],j.az(value/(z*z)))
    return [j.up(M/R) for M in maxima]


@lru_cache(maxsize=1024)
def immutable_profile(path):
    path=Path(path);record=json.loads(path.read_text())
    if record['status']!='RIGOROUS_REAL_FREQUENCY_CANONICAL_PROFILE_NOT_PACKET_COEFFICIENT':raise ValueError('wrong physical canonical profile')
    validate_radial_partition(record)
    for name,digest in record['dependencies_sha256'].items():
        archived=path.parent/(digest+'.py')
        if not archived.exists() or hashlib.sha256(archived.read_bytes()).hexdigest()!=digest:
            raise ValueError('canonical executed dependency missing or changed')
    return record,hashlib.sha256(path.read_bytes()).hexdigest()


def bound_from_profiles(paths,ells,ms):
    ctx.prec=256;records=[];lineage=[]
    for path,ell in zip(paths,ells):
        path=Path(path);record,digest=immutable_profile(str(path))
        if record['ell']!=ell:raise ValueError('wrong physical canonical multipole')
        records.append(record);lineage.append(dict(path=str(path),sha256=digest))
    domains=[profile_domain(r) for r in records];ws=[r[2] for r in domains]
    if not (ws[0]+ws[1]+ws[2]).contains(0):raise ValueError('closure plane is outside the declared frequency boxes')
    lowers=[arb(r['Ain_modulus_lower']) for r in records]
    if any(not a>=1 for a in lowers):raise ValueError('real flux normalization lower bound lost')
    count=len(records[0]['panels'])
    if any(len(r['panels'])!=count for r in records):raise ValueError('radial profiles use different partitions')
    normalized=[]
    for record,lower in zip(records,lowers):
        h=record['near_horizon'];panels=[dict(left=h['left'],right=h['right'],bounds=[h['bounds'][0],h['bounds'][1]])]
        panels += [dict(left=p['left'],right=p['right'],bounds=[p['bounds'][0],p['bounds'][2]]) for p in record['panels']]
        normalized.append([dict(p,left=p['left'],right=p['right'],bounds=[arb(v)/lower for v in p['bounds']]) for p in panels])
    tailfields=[normalized_tail_envelope(w,l,80) for w,l in zip(ws,ells)]
    C=[];matrix_lineage=[]
    for i,jj,k in [(0,1,2),(1,2,0),(2,0,1)]:
        matrix=RegularSourceMatrix(tuple(ells[s] for s in [i,jj,k]),(ms[i],ms[jj]),ws[i],ws[jj])
        matrix_lineage.append(dict(path=str(matrix.path.relative_to(ROOT)),sha256=hashlib.sha256(matrix.path.read_bytes()).hexdigest()))
        finite=arb(0)
        for a,b,target in zip(normalized[i],normalized[jj],normalized[k]):
            if (a['left'],a['right'])!=(b['left'],b['right']) or (a['left'],a['right'])!=(target['left'],target['right']):
                raise ValueError('radial interval mismatch')
            left=arb(a['left']);right=arb(a['right']);rr=arb(((left+right)/2).mid(),j.up((right-left)/2))
            source=arb(0)
            for (basis,_,_),entry in zip(matrix.rows,matrix.entries_z(1/rr)):
                source+=j.az(entry)*a['bounds'][basis[0]]*b['bounds'][basis[1]]
            finite+=(right-left)*source*target['bounds'][0]
        tail=arb(0)
        for (basis,_,_),integral in zip(matrix.rows,source_tail_bounds(matrix)):
            tail+=integral*tailfields[i][basis[0]]*tailfields[jj][basis[1]]*tailfields[k][0]
        gs=[arb(12 if l==2 else 180).sqrt() for l in ells]
        pref=gs[k]/(4*abs(ws[i]*ws[jj]).lower()*gs[i]*gs[jj])
        C.append(dict(target=k,normalized_overlap_finite_upper=str(j.up(finite)),
            normalized_overlap_tail_upper=str(j.up(tail)),C_modulus_upper=str(j.up(pref*(finite+tail)))))
    K=j.up(sum((arb(c['C_modulus_upper']) for c in C),arb(0)))
    return dict(status='CONTINUOUS_REAL_COMPLETE_KERNEL_MODULUS_BOUND_NOT_PACKET_COEFFICIENT',
        source_bounding_frequency_supersets=list(map(str,ws)),
        exact_certified_frequency_intervals=[dict(center=r['center_exact'],half_width=r['scale_exact']) for r in records],
        ells=ells,magnetic=ms,K_modulus_upper=str(K),cyclics=C,
        profile_lineage=lineage,source_matrix_lineage=matrix_lineage,
        implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        scope='Uniform on the real closure-plane subset of the EXACT RATIONAL certified intervals only. Source bounding supersets do not enlarge the certified field domain. All cyclics/endpoints included.',
        D2_coefficient_certified=False,scientific_gate_awarded=False)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--profiles',nargs=3,required=True,type=Path)
    p.add_argument('--ells',nargs=3,required=True,type=int);p.add_argument('--magnetic',nargs=3,required=True,type=int)
    p.add_argument('--out',required=True,type=Path);a=p.parse_args();result=bound_from_profiles(a.profiles,a.ells,a.magnetic)
    with a.out.open('x') as h:json.dump(result,h,indent=2);h.write('\n')
    print(result['K_modulus_upper'])
