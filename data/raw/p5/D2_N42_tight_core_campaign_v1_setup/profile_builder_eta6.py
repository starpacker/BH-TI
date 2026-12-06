"""One-dimensional canonical frequency profiles for rigorous kernel bounds.

Profiles retain actual canonical solutions and a rigorous real-interval Ain
lower bound. They are computational evidence, not packet coefficients.
"""
import argparse,hashlib,json,os,time
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p5_frequency_jost_taylor import FrequencyState,horizon_coefficients,horizon_disk,noise
from p3_v9_overlap import polynomial,parse_acb_ball
import p3_v9_jost_certificate as j


def save_normalization(Ain):
    text=Ain.str(ctx.dps+10,more=True);saved=parse_acb_ball(text)
    return dict(Ain=text,Ain_modulus_lower=str(max(arb(1),saved.abs_lower())))


def near_horizon(center,scale,ell,eta,order=160):
    w=acb(arb(center,scale));cs,_,_,_=horizon_coefficients(w,ell,order)
    disk=horizon_disk(center,eta,ell,order);R=arb(1)/4
    y=arb(arb(1)/16,arb(1)/16);Y=abs(y).upper();ratio=Y/R
    a=2*arb(27 if ell==2 else 121)/28/(1-4*acb(0,1)*w)
    # c1=a*c0 is an exact recurrence identity. Its zero is removed
    # algebraically, never by a numerical tolerance.
    ds=[(k+1)*cs[k+1]-a*cs[k] for k in range(1,order)]+[-a*cs[-1]]
    C=disk['Cmax'];en=C*ratio**(order+1)/(1-ratio)
    ez=(2+Y)*C/R**2*(ratio**(order-1)*((order+1)-order*ratio)/(1-ratio)**2+
                                     j.az(a)*R*ratio**order/(1-ratio))
    n=polynomial(cs,y)+noise(en);z=(2+y)*polynomial(ds,y)+noise(ez)
    return dict(left='2',right='2.125',n=str(n),zeta=str(z),bounds=list(map(lambda a:str(j.az(a)),[n,z])),
        radial_remainder_n=str(j.up(en)),radial_remainder_zeta=str(j.up(ez)),
        exact_identity='c1=2*UH*c0/(1-4*i*omega)')


def build(center,scale,ell,outdir,degree=20,radius=128,radial_order=36,max_step='0.5',max_radius='4'):
    outdir=Path(outdir);outdir.mkdir(parents=True,exist_ok=False);started=time.monotonic();ctx.prec=256
    names=['data/raw/p5/D2_N42_tight_core_campaign_v1_setup/profile_builder_eta6.py','src/p5_frequency_jost_taylor.py','src/p5_exact_jost_asymptotic.py',
        'src/p3_v9_jost_certificate.py','src/p3_v9_overlap.py']
    bindings={}
    for name in names:
        data=(ROOT/name).read_bytes();digest=hashlib.sha256(data).hexdigest();bindings[name]=digest
        (outdir/(digest+'.py')).write_bytes(data)
    c=arb(center);s=arb(scale);w=acb(arb(c.mid(),j.up(s+c.rad())))
    c=w.real.mid();s=w.real.rad();eta=6*s
    if not abs(c).lower()>eta or not eta<arb(1)/4:raise ValueError('frequency disk leaves allowed nonsoft analytic region')
    (outdir/'RUNNING.json').write_text(json.dumps(dict(pid=os.getpid(),omega=str(w),ell=ell)))
    incoming=FrequencyState.incoming(c,s,ell,degree=degree,eta=eta);panels=[]
    march=dict(radial_order=radial_order,max_step=max_step,max_radius=max_radius)
    incoming.advance(8,observer=panels.append,**march);n,p=incoming.enclosure()
    outgoing=FrequencyState.outgoing(c,s,ell,degree=degree,eta=eta,radius=radius)
    outgoing.advance(8,**march);m,q=outgoing.enclosure()
    Ain=(n*q-p*m+2*acb(0,1)*w*n*m)/(2*acb(0,1)*w)
    normalization=save_normalization(Ain)
    incoming.advance(80,observer=panels.append,**march)
    h=near_horizon(c,s,ell,eta)
    result=dict(status='RIGOROUS_REAL_FREQUENCY_CANONICAL_PROFILE_NOT_PACKET_COEFFICIENT',
        omega=w.str(ctx.dps+10,more=True),center=str(c),scale=str(s),eta=str(eta),ell=ell,degree=degree,
        center_exact=str(c.fmpq()),scale_exact=str(s.fmpq()),
        matching_radius=8,outgoing_initialization_radius=radius,march=march,**normalization,
        flux_fallback='For every real nonzero frequency, |Ain|^2-|Aout|^2=1; max(1,computed modulus lower) is valid.',
        near_horizon=h,panels=panels,dependencies_sha256=bindings,
        elapsed_seconds=time.monotonic()-started,D2_coefficient_certified=False)
    with (outdir/'profile.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({key:result[key] for key in ['omega','ell','Ain_modulus_lower','elapsed_seconds']}),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--center',required=True);p.add_argument('--scale',required=True)
    p.add_argument('--ell',required=True,type=int);p.add_argument('--outdir',required=True,type=Path)
    p.add_argument('--degree',type=int,default=20);p.add_argument('--radius',type=int,default=128)
    a=p.parse_args();build(a.center,a.scale,a.ell,a.outdir,a.degree,a.radius)
