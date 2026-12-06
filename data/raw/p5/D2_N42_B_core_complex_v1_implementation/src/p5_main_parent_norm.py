"""Cheap complete real kernel bounds from normalized Gauss fields and energy."""
import hashlib
from functools import lru_cache
from pathlib import Path
from flint import acb,arb,ctx
from p5_packet_kernel_boxes import load_profile,value
from p5_frequency_profiles import near_horizon
from p5_raw_source_matrix import RawSourceMatrix
from p5_regular_source_matrix import RegularSourceMatrix
from p5_normalized_signed_tail import raw_source_integrals
import p3_v9_jost_certificate as j


@lru_cache(maxsize=256)
def horizon_bounds(path):
    record=load_profile(path)
    h=near_horizon(record['_center'],record['_scale'],record['ell'],arb(record['eta']))
    L=arb(record['complex_Ain_modulus_lower']).lower()
    if not L>0:raise ValueError('canonical normalization lower bound lost')
    return [arb(x).upper()/L for x in h['bounds']]


def parent_kernel_modulus(paths,frequencies,ells,ms):
    ctx.prec=384;records=[load_profile(str(p)) for p in paths];fs=list(map(acb,frequencies));parameters=[]
    for r,w,l in zip(records,fs,ells):
        if r['ell']!=l or not w.imag.is_zero() or not abs(w.real-r['_center']).upper()<r['_scale']:raise ValueError('frequency cell outside canonical field domain')
        parameters.append((w.real-r['_center'])/r['_scale'])
    count=len(records[0]['panels']);R=records[0]['exterior_radius'];waves=[]
    for record,w,t,ell in zip(records,fs,parameters,ells):
        if len(record['panels'])!=count or record['exterior_radius']!=R:raise ValueError('canonical radial domains differ')
        mu=w.real.abs_lower();W=j.az(w);L=arb((ell-1)*(ell+2))/2;panels=[]
        if not mu>0:raise ValueError('physical real frequency interval crosses zero')
        for p in record['panels']:
            left=arb(p['left']);right=arb(p['right']);h=right-left;node=p['nodes'][len(p['nodes'])//2]
            r=arb(node['r']);f=1-2/r;n=j.az(value(node['n'],t));der=j.az(value(node['psi'],t))
            # The profile psi is the phase-stripped PHYSICAL radial
            # derivative. Therefore |h_x|=f|psi|, not |p| or |omega*n|.
            E=(n*n+(f.upper()*der/mu)**2).sqrt()
            U=2*L**2*(2*L+3)/(3*(L*left+3)**2)+2*L/(3*left**2)+2/left**3
            E=j.up(E*(h*U/(2*mu)).exp())
            panels.append([E,j.up(W*E/(1-2/left))])
        JV=2*L*(2*L+3)/(3*(L*R+3))+2*L/(3*R)+1/arb(R)**2;N=(JV/mu).exp()
        waves.append(dict(panels=panels,tail=[j.up(2*N),j.up(2*N*(W+JV)/(1-2/arb(R)))],
            horizon=horizon_bounds(str(paths[len(waves)]))))
    gs=[arb(12 if ell==2 else 180).sqrt() for ell in ells];total=arb(0);channels=[]
    for target in range(3):
        i,jj=[s for s in range(3) if s!=target];angles=tuple(ells[s] for s in [i,jj,target]);magnetic=(ms[i],ms[jj])
        matrix=RawSourceMatrix(angles,magnetic,fs[i],fs[jj]);regular=RegularSourceMatrix(angles,magnetic,fs[i],fs[jj])
        finite=arb(0)
        for index in range(count):
            ps=[r['panels'][index] for r in records];p=ps[0]
            if any((a['left'],a['right'])!=(p['left'],p['right']) for a in ps):raise ValueError('canonical radial partitions differ')
            left=arb(p['left']);right=arb(p['right']);r=arb((left+right)/2,j.up((right-left)/2));bound=arb(0)
            for (basis,_,_),entry in zip(matrix.rows,matrix.entries_z(1/r)):
                bound+=j.az(entry)*waves[i]['panels'][index][basis[0]]*waves[jj]['panels'][index][basis[1]]*waves[target]['panels'][index][0]
            finite+=(right-left)*bound
        tail=arb(0)
        for (basis,_,_),integral in zip(matrix.rows,raw_source_integrals(matrix,R)):
            tail+=integral*waves[i]['tail'][basis[0]]*waves[jj]['tail'][basis[1]]*waves[target]['tail'][0]
        horizon=arb(0);r=arb(arb(33)/16,arb(1)/16)
        for (basis,_,_),entry in zip(regular.rows,regular.entries_z(1/r)):
            horizon+=j.az(entry)*waves[i]['horizon'][basis[0]]*waves[jj]['horizon'][basis[1]]*waves[target]['horizon'][0]/8
        pref=gs[target]/(4*fs[i].abs_lower()*fs[jj].abs_lower()*gs[i]*gs[jj]);C=j.up(pref*(finite+tail+horizon));total+=C
        channels.append(dict(target=target,C_modulus_upper=str(C),finite_overlap_modulus_upper=str(j.up(finite)),
            horizon_overlap_modulus_upper=str(j.up(horizon)),tail_overlap_modulus_upper=str(j.up(tail))))
    return dict(status='RIGOROUS_COMPLETE_REAL_KERNEL_MODULUS_FROM_PHYSICAL_ENERGY',K_modulus_upper=str(j.up(total)),channels=channels,
        scope='Uniform on requested real frequency cell intersected with exact closure. Horizon, physical-energy panel coverage and complete infinity included.',
        profile_sha256=[r['_sha256'] for r in records],implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        D2_coefficient_certified=False)
