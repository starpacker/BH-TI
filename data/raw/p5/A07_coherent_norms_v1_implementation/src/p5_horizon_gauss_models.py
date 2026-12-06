"""Regular complete-source horizon integration, with every omitted part charged."""
import time
from functools import lru_cache
from flint import acb,arb,acb_series,ctx
from p5_packet_kernel_boxes import load_profile,prepare_field
from p5_main_frequency_profiles import saved_field
from p5_frequency_jost_taylor import horizon_coefficients,horizon_disk,noise
from p5_regular_source_matrix import RegularSourceMatrix
from p5_taylor_signed_tail import real_frequency_box
from p5_frequency_taylor_model import TM
from p3_v9_overlap import polynomial
import p3_v9_jost_certificate as j


def model_field(field,t):
    result=TM(0)
    for coefficient in reversed(field['_coefficients']):result=result*t+coefficient
    T=t.abs_bound()/field['_radius'];N=len(field['_coefficients'])
    return result.with_error(field['_bound']*T**N/(1-T))


@lru_cache(maxsize=128)
def horizon_profile(path):
    record=load_profile(path);degree=record['degree'];ctx.cap=degree+1
    c=record['_center'];s=record['_scale'];eta=arb(record['eta']);ell=record['ell'];order=160
    lower=arb(record['complex_Ain_modulus_lower']).lower()
    Ain=acb_series([acb(arb(re),arb(im)) for re,im in record['Ain_coefficients']])
    data=dict(degree=degree,scale=s,eta=eta,complex_Ain_modulus_lower=lower,
        normalization_parameter_radius=arb(record['normalization_parameter_radius']),inverse_Ain=1/Ain)
    w=acb_series([acb(c),acb(s)]);a=2*arb(27 if ell==2 else 121)/28/(1-4*acb(0,1)*w)
    cs,_,_,_=horizon_coefficients(w,ell,order)
    ds=[(k+1)*cs[k+1]-a*cs[k] for k in range(1,order)]+[-a*cs[-1]]
    disk=horizon_disk(c,eta,ell,order);C=disk['Cmax'];R0=arb(1)/4
    wb=acb(arb(c,eta),arb(0,eta));cb,_,_,_=horizon_coefficients(wb,ell,order)
    ab=2*arb(27 if ell==2 else 121)/28/(1-4*acb(0,1)*wb)
    db=[(k+1)*cb[k+1]-ab*cb[k] for k in range(1,order)]+[-ab*cb[-1]]
    def bounds(Y):
        if not 0<Y<R0:raise ValueError('horizon evaluation outside certified Frobenius disk')
        q=Y/R0;en=C*q**(order+1)/(1-q)
        ez=(2+Y)*C/R0**2*(q**(order-1)*((order+1)-order*q)/(1-q)**2+j.az(ab)*R0*q**order/(1-q))
        bn=sum((j.az(v)*Y**k for k,v in enumerate(cb)),arb(0))+en
        bz=(2+Y)*sum((j.az(v)*Y**k for k,v in enumerate(db)),arb(0))+ez
        return list(map(j.up,[bn,bz,en,ez]))
    eps=arb(1)/4096;end=arb(1)/8;gauss=12;roots=[arb.legendre_p_root(gauss,k,weight=True) for k in range(gauss)]
    omitted=bounds(eps);panels=[];y=eps
    while y<end:
        h=min(y/2,end-y);Rg=y/2;yd=acb(arb(y+h/2,Rg),arb(0,Rg));Y=j.az(yd)
        bn,bz,_,_=bounds(Y);nodes=[]
        for root,weight in roots:
            delta=y+h*(1+root)/2;Y=abs(delta).upper();bn0,bz0,en,ez=bounds(Y)
            n=acb_series([0]);z=acb_series([0])
            for value in reversed(cs):n=n*delta+value
            for value in reversed(ds):z=z*delta+value
            z*=2+delta
            n=acb_series([n[k]+noise(en*(s/eta)**k) for k in range(degree+1)])
            z=acb_series([z[k]+noise(ez*(s/eta)**k) for k in range(degree+1)])
            nf=saved_field(n,bn0,data,16);zf=saved_field(z,bz0,data,16);prepare_field(nf);prepare_field(zf)
            nodes.append(dict(y=delta,weight=h*weight/2,n=nf,zeta=zf))
        panels.append(dict(left=y,right=y+h,radius=Rg,n_cauchy=j.up(bn/lower),zeta_cauchy=j.up(bz/lower),nodes=nodes));y+=h
    return dict(center=c,scale=s,epsilon=eps,end=end,gauss=gauss,panels=panels,
        omitted_normalized_fields=[j.up(omitted[0]/lower),j.up(omitted[1]/lower)])


def horizon_taylor(paths,frequencies,ells,ms,targets=(0,1,2)):
    start=time.monotonic();records=[horizon_profile(str(p)) for p in paths]
    params=[(w-r['center'])/r['scale'] for w,r in zip(frequencies,records)]
    boxes=[real_frequency_box(w) for w in frequencies];results=[];metadata=[]
    for target in targets:
        i,jj=[s for s in range(3) if s!=target];angles=tuple(ells[s] for s in [i,jj,target]);magnetic=(ms[i],ms[jj])
        matrix=RegularSourceMatrix(angles,magnetic,boxes[i],boxes[jj])
        # Frequency Taylor coefficient source matrices use the same exact
        # full regular KS representation, evaluated below through the raw
        # polynomial exporter with a generic coefficient backend.
        model_matrix=RegularSourceMatrix(angles,magnetic,frequencies[i],frequencies[jj],convert=TM)
        eps=records[0]['epsilon'];rr=arb(2+eps/2,eps/2);omitted=arb(0)
        for (basis,_,_),entry in zip(matrix.rows,matrix.entries_z(1/rr)):
            omitted+=eps*j.az(entry)*records[i]['omitted_normalized_fields'][basis[0]]*records[jj]['omitted_normalized_fields'][basis[1]]*records[target]['omitted_normalized_fields'][0]
        total=TM(0);qerror=arb(0)
        for index in range(len(records[0]['panels'])):
            ps=[r['panels'][index] for r in records];p=ps[0];h=p['right']-p['left'];Rg=p['radius']
            if any(q['left']!=p['left'] or q['right']!=p['right'] for q in ps):raise ValueError('regular horizon charts do not agree')
            y=acb(arb(p['left']+h/2,Rg),arb(0,Rg));r=2+y;x=r+2*(y/2).log();bound=arb(0)
            fields=[[q['n_cauchy'],q['zeta_cauchy']] for q in ps]
            for (basis,_,_),entry in zip(matrix.rows,matrix.entries_z(1/r)):
                bound+=j.az(entry)*fields[i][basis[0]]*fields[jj][basis[1]]*fields[target][0]
            bound*=j.az((2*acb(0,1)*boxes[target]*x).exp());ratio=h/(2*Rg)
            qerror+=2*h*bound*ratio**(2*records[0]['gauss'])/(1-ratio)
            for node_index,node in enumerate(p['nodes']):
                ns=[q['nodes'][node_index] for q in ps];r=2+node['y'];x=r+2*(node['y']/2).log()
                values=[(model_field(n['n'],t),model_field(n['zeta'],t)) for n,t in zip(ns,params)]
                source=model_matrix.source(*values[i],*values[jj],r)
                total+=node['weight']*values[target][0].conjugate()*source*(2*acb(0,1)*frequencies[target]*x).exp()
        result=total.with_error(j.up(omitted+qerror));results.append(result)
        metadata.append(dict(target=target,epsilon=str(eps),end=str(records[0]['end']),panels=len(records[0]['panels']),
            omitted_horizon_positive_bound=str(j.up(omitted)),gauss_positive_error=str(j.up(qerror)),
            total_horizon_model_error=str(result.error),elapsed_seconds=time.monotonic()-start))
    return results,metadata
