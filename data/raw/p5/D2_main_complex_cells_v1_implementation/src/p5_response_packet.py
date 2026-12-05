"""Actual-reflection compact-packet response experiment. RESPONSE_LEVEL_NOT_GR.

Raw numerical evaluations, not a total-error certificate or a GR witness.
"""
import argparse,csv,hashlib,json,time
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import fftconvolve
from scipy.integrate import simpson
from sympy.physics.wigner import gaunt
from p3_v8_validation import angular_basis
from p4_packet_inputs import Packet
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_reflection_jobs import reflection_plan,CORE_SHA

MODES=[(l,m) for l in (2,4) for m in range(-l,l+1)]

def signed_packet(packet,omega,order):
    result=np.zeros((len(omega),len(MODES)),complex)
    for (l,m,carrier),phase in zip(packet['modes'],packet['phases_pi']):
        p=Packet(l,float(carrier),packet['width']);phase=float(phase)*np.pi
        pos=p.news_spectrum(omega,order)*np.exp(1j*phase)
        neg=(-1)**m*(p.news_spectrum(-omega,order)*np.exp(1j*phase)).conj()
        result[:,MODES.index((l,m))]+=pos
        result[:,MODES.index((l,-m))]+=neg
    return result

def inverse_quadrature(omega,spectrum,times):
    dw=float(omega[1]-omega[0])
    return np.exp(-1j*np.outer(times,omega))@spectrum*(dw/(2*np.pi))

@lru_cache(None)
def angular_tensors(nt,nphi):
    modes,Y,Et,Ep,w=angular_basis(nt,nphi)
    if modes!=MODES:raise ValueError('different physical STF mode inventory')
    gram=2*((Et*w)@Et.conj().T+(Ep*w)@Ep.conj().T)
    H=np.einsum('op,ip,jp,p->oij',Y.conj(),Y,Y,w,optimize=True)
    return gram,H

def angular_response(X,Xd,nt,nphi):
    gram,H=angular_tensors(nt,nphi)
    recovered=X@gram;recovered_dot=Xd@gram
    D=np.empty_like(X)
    for o in range(len(MODES)):
        D[:,o]=2*np.einsum('ni,ij,nj->n',recovered,H[o],recovered_dot,optimize=True)
    return D,gram,float(np.max(abs(recovered-X)))

@lru_cache(None)
def gaunt_inventory():
    rows=[]
    for o,(lo,mo) in enumerate(MODES):
        for i,(li,mi) in enumerate(MODES):
            for j in range(i,len(MODES)):
                lj,mj=MODES[j]
                if mi+mj!=mo:continue
                g=float((-1)**mo*gaunt(li,lj,lo,mi,mj,-mo))
                if g:rows.append((o,i,j,g*(1 if i==j else 2)))
    return rows

def spectral_response(omega,X):
    dw=float(omega[1]-omega[0]);n=len(omega)
    outomega=np.arange(-n+1,n)*dw
    Q=np.zeros((2*n-1,len(MODES)),complex)
    active=set(np.flatnonzero(np.max(abs(X),axis=0)>0));products={}
    for o,i,j,g in gaunt_inventory():
        if i not in active or j not in active:continue
        if (i,j) not in products:products[i,j]=fftconvolve(X[:,i],X[:,j],mode='full')*dw/(2*np.pi)
        Q[:,o]+=g*products[i,j]
    return outomega,-1j*outomega[:,None]*Q

def load_reflection(label):
    rows=[];lineage=[]
    for directory in sorted((ROOT/'data/raw/p5/C/reflection'/label).glob('*')):
        if not (directory/'resources.json').exists():continue
        record=json.loads((directory/'resources.json').read_text())
        if record['returncode']!=0:raise ValueError('failed reflection data retained, cannot absorb')
        plan=reflection_plan(label,record['first'],record['stop'])
        if record['core_commit']!=CORE_SHA or record['profile']!=plan['profile']:raise ValueError('reflection source/profile mismatch')
        for name in record['archived_sources'].values():
            p=Path(name)
            if hashlib.sha256(p.read_bytes()).hexdigest()!=p.stem:raise ValueError('reflection executable archive changed')
        raw=list(csv.DictReader((directory/'reflection.csv').open()))
        expected={(l,w) for l in [2,4] for w in plan['frequencies']}
        if len(raw)!=len(expected) or {(int(r['ell']),r['omega_decimal']) for r in raw}!=expected:raise ValueError('incomplete or duplicate actual reflection rows')
        if any(r['retcode']!='Success' or not all(np.isfinite(float(v)) for k,v in r.items() if k!='retcode') for r in raw):raise ValueError('invalid actual linear solve')
        rows+=raw
        lineage.append(dict(directory=str(directory),sha256={f:hashlib.sha256((directory/f).read_bytes()).hexdigest() for f in ['claim.json','resources.json','grid.csv','reflection.csv']}))
    count=reflection_plan(label,0,1)['total']
    if len(rows)!=2*count:raise ValueError('complete registered actual-R lattice required')
    result={}
    for ell in [2,4]:
        part=sorted((r for r in rows if int(r['ell'])==ell),key=lambda r:float(r['omega_decimal']))
        w=np.array([float(r['omega_decimal']) for r in part]);z=np.array([complex(float(r['R_re']),float(r['R_im'])) for r in part])
        if len(set(w))!=count:raise ValueError('overlapping actual-R attempts')
        result[ell]=dict(omega=w,R=z,spline=CubicSpline(w,z,bc_type='not-a-knot',extrapolate=False),maximum_flux_residual=max(float(r['flux_residual']) for r in part))
    return result,lineage

def reflected_spectrum(omega,J,reflection):
    X=np.zeros_like(J);rmin=min(reflection[l]['omega'][0] for l in [2,4])
    for index,(ell,m) in enumerate(MODES):
        mask=(abs(omega)>=reflection[ell]['omega'][0])&(abs(omega)<=reflection[ell]['omega'][-1])
        vals=reflection[ell]['spline'](abs(omega[mask]))
        vals=np.where(omega[mask]<0,vals.conj(),vals)
        X[mask,index]=vals*J[mask,index]
    return X,rmin

def cyclic_integrals(omega,X,packet):
    # Selected real closed angular triple, including both repeated parents.
    # The packet's nominal carriers need not close. The physical spectra do.
    l,m,_=packet['modes'][0];reference=(4,-2*m)
    if reference not in MODES:raise ValueError('selected magnetic closure absent')
    indices=[MODES.index((l,m)),MODES.index((l,m)),MODES.index(reference)]
    angular=float(gaunt(l,l,4,m,m,-2*m));n=len(omega);dw=omega[1]-omega[0]
    values=[]
    for k in range(3):
        i,j=[h for h in range(3) if h!=k]
        conv=fftconvolve(X[:,indices[i]],X[:,indices[j]],mode='full')*dw/(2*np.pi)
        # Output pair sum = -omega_k. Full convolution is retained first.
        aligned=conv[np.arange(n-1,-1,-1)+(n-1)//2]
        values.append(np.sum(-1j*omega*angular*X[:,indices[k]]*aligned)*dw/(2*np.pi))
    return values

def run(label,outdir):
    start=time.monotonic();c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
    settings={'coarse':(1.,.001,.1,12,32,512),'medium':(1.25,.0005,.05,18,48,1024),'fine':(1.5,.00025,.025,24,64,2048),
              'boundary':(1.5,.00025,.025,24,64,2048),'horizon_regulator':(1.5,.00025,.025,24,64,2048),
              'midpoint':(1.5,.00025,.025,24,64,2048),'extension':(1.5,.000125,.05,24,64,2048),
              'input_quadrature':(1.5,.00025,.025,24,64,1024)}
    if label not in settings:raise ValueError('registered central profile required')
    B,dw,dt,nt,nphi,order=settings[label]
    reflection_label='fine' if label in ['extension','input_quadrature'] else label
    reflection,lineage=load_reflection(reflection_label)
    outdir=Path(outdir);claim_attempt(outdir,dict(scope='RESPONSE_LEVEL_NOT_GR',profile=label,reflection_lineage=lineage,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),status='RUNNING_NO_GATE'))
    n=int(round(B/dw));omega=np.arange(-n,n+1)*dw
    packets=c['experiment_C']['packets'];J=np.stack([signed_packet(p,omega,order) for p in packets],axis=1)
    Xf=np.stack([reflected_spectrum(omega,J[:,h],reflection)[0] for h in range(len(packets))],axis=1)
    timehalf=4096 if label=='extension' else 2048
    times=np.arange(int(round(2*timehalf/dt))+1)*dt-timehalf
    X=np.empty((len(times),len(packets),len(MODES)),complex);Xd=np.empty_like(X)
    flat=Xf.reshape(len(omega),-1);active=np.flatnonzero(np.max(abs(flat),axis=0)>0)
    for first in range(0,len(times),256):
        stop=min(first+256,len(times));phase=np.exp(-1j*np.outer(times[first:stop],omega))*dw/(2*np.pi)
        small=phase@flat[:,active];smalldot=phase@(-1j*omega[:,None]*flat[:,active])
        block=np.zeros((stop-first,flat.shape[1]),complex);blockdot=np.zeros_like(block)
        block[:,active]=small;blockdot[:,active]=smalldot
        X[first:stop]=block.reshape(stop-first,len(packets),len(MODES));Xd[first:stop]=blockdot.reshape(stop-first,len(packets),len(MODES))
    results=[]
    for h,p in enumerate(packets):
        D,gram,projection=angular_response(X[:,h],Xd[:,h],nt,nphi)
        contraction=np.sum((X[:,h].conj()@gram.T)*D,axis=1).real
        norm2=np.sum((D.conj()@gram.T)*D,axis=1).real
        of,Df=spectral_response(omega,Xf[:,h]);zero=(len(of)-1)//2;lo=zero-n;hi=zero+n+1
        ctime=-simpson(contraction,x=times)/(16*np.pi)
        cfreq=-np.vdot(Xf[:,h],Df[lo:hi]).real*dw/(32*np.pi**2)
        cyc=cyclic_integrals(omega,Xf[:,h],p)
        # Independent time-domain and non-circular spectral waveform check at
        # fixed nonperiodic times, not a periodic FFT identity.
        picks=np.unique(np.linspace(0,len(times)-1,97,dtype=int))
        Dfreqtime=inverse_quadrature(of,Df,times[picks])
        mismatch=np.max(np.linalg.norm(D[picks]-Dfreqtime,axis=1))
        endpoint=np.linalg.norm(X[[0,-1],h],axis=1)
        tailprimitive=np.sqrt(14/(4*np.pi))*np.sum(endpoint**3)/(24*np.pi)
        row=dict(packet=p['id'],scope='RESPONSE_LEVEL_NOT_GR',profile=label,delta_news_core_L2=float(np.sqrt(simpson(norm2,x=times))),delta_news_frequency_L2=float(np.sqrt(np.sum(abs(Df)**2)*dw/(2*np.pi))),delta_A3_time=float(ctime),delta_A3_frequency=float(cfreq),cyclic_integrals=[[float(v.real),float(v.imag)] for v in cyc],cyclic_sum_modulus=float(abs(sum(cyc))),maximum_time_spectral_waveform_difference=float(mismatch),maximum_STF_recovery_defect=projection,angular_gram_defect=float(np.max(abs(gram-np.eye(len(MODES))))),endpoint_norms=endpoint.tolist(),nominal_endpoint_primitive_tail_bound=float(tailprimitive),tail_bound_scope='For exact reflected field; endpoint quadrature/interpolation errors must still be added',incoming_news_L2_squared=float(np.sum(abs(J[:,h])**2)*dw/(2*np.pi)),flux_diagnostics={str(l):reflection[l]['maximum_flux_residual'] for l in [2,4]},total_error_certified=False,gate_PASS=False)
        results.append(row)
        np.savez_compressed(outdir/(p['id']+'_fields.npz'),omega=omega,input_spectrum=J[:,h],reflected_spectrum=Xf[:,h],output_omega=of,delta_news_spectrum=Df,time=times,reflected_news=X[:,h],delta_news=D,modes=np.array(MODES))
        print(json.dumps(row),flush=True)
    result=dict(scope='RESPONSE_LEVEL_NOT_GR',profile=label,settings=dict(max_frequency=B,dw=dw,dt=dt,angular=[nt,nphi],input_Fourier_order=order,time_interval=[-timehalf,timehalf]),rows=results,reflection_lineage=lineage,wall_seconds=time.monotonic()-start,error_status='Actual evaluations only: R interpolation, hierarchy, soft/hard tails, input quadrature, time extension and rounding ledger pending; no P5.5 PASS')
    with (outdir/'evaluated.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--profile',required=True);p.add_argument('--outdir',required=True,type=Path);a=p.parse_args();run(a.profile,a.outdir)
