"""Independent accepted-blindness checks using actual Schwarzschild R.
RESPONSE_LEVEL_NOT_GR. No causal/source-overlap membership is inferred.
"""
from pathlib import Path
from functools import lru_cache
import csv,json
import numpy as np
import sympy as sp
from sympy.physics.wigner import gaunt
from scipy.special import sph_harm_y
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def angular_basis(nt,np_):
    z,w=np.polynomial.legendre.leggauss(nt)
    th,ph=np.meshgrid(np.arccos(z),2*np.pi*np.arange(np_)/np_,indexing='ij')
    tt,pp=sp.symbols('theta phi',real=True)
    weights=np.repeat(w,np_)*2*np.pi/np_
    modes=[(l,m) for l in (2,4) for m in range(-l,l+1)]
    Y=[];Et=[];Ep=[]
    for l,m in modes:
        y=sp.Ynm(l,m,tt,pp).expand(func=True)
        dtt=sp.diff(y,tt,2)
        dpp=(sp.diff(y,pp,2)+sp.sin(tt)*sp.cos(tt)*sp.diff(y,tt))/sp.sin(tt)**2
        dtp=(sp.diff(y,tt,pp)-sp.cos(tt)/sp.sin(tt)*sp.diff(y,pp))/sp.sin(tt)
        norm=sp.sqrt(sp.Rational(2*sp.factorial(l-2),sp.factorial(l+2)))
        ft=sp.lambdify((tt,pp),norm*(dtt-dpp)/2,'numpy')
        fp=sp.lambdify((tt,pp),norm*dtp,'numpy')
        Y.append(sph_harm_y(l,m,th,ph).ravel())
        Et.append(np.broadcast_to(ft(th,ph),th.shape).ravel())
        Ep.append(np.broadcast_to(fp(th,ph),th.shape).ravel())
    return modes,np.array(Y),np.array(Et),np.array(Ep),weights

def frequency_product(a,b,dw):
    n=len(a)
    return np.convolve(a,b)[n//2:n//2+n]*dw/(2*np.pi)

def inv(a,dw):
    return np.fft.fftshift(np.fft.fft(np.fft.ifftshift(a,axes=0),axis=0),axes=0)*dw/(2*np.pi)

def bump(x):
    out=np.zeros_like(x,dtype=float);mask=abs(x)<1
    out[mask]=np.exp(1-1/(1-x[mask]**2))
    return out

def loadR(fine=False,R=4000):
    path=ROOT/f'data/raw/p3/v8/linear_{"fine_" if fine else ""}R{R}.csv'
    d={}
    for row in csv.DictReader(open(path)):
        key=(int(row['l']),round(float(row['omega']),10))
        d[key]=complex(float(row['R_re']),float(row['R_im']))
    return d

def getR(d,l,w):
    if w<0:return getR(d,l,-w).conjugate()
    key=(l,round(float(w),10))
    if key not in d:raise ValueError(f'missing physical R {key}')
    return d[key]

def packet(n,dw,nt=12,nphi=32,R=4000):
    fine=dw==.002;d=loadR(fine,R)
    modes,Y,Et,Ep,wa=angular_basis(nt,nphi)
    om=(np.arange(n)-n//2)*dw;dt=2*np.pi/(n*dw)
    J=np.zeros((n,len(modes)),complex)
    for l,m,center,width,phase in [(2,2,.25,.06,0),(4,4,.5,.10,.7)]:
        a=bump((om-center)/width)*np.exp(1j*phase)
        J[:,modes.index((l,m))]=a
        J[:,modes.index((l,-m))]=bump((-om-center)/width)*np.exp(-1j*phase)
    Xf=np.zeros_like(J)
    for k,(l,m) in enumerate(modes):
        for h in np.flatnonzero(J[:,k]):Xf[h,k]=getR(d,l,om[h])*J[h,k]
    X=inv(Xf,dw)
    # Path A: explicitly build physical STF tensor, recover its modes by
    # tensor contraction, form scalar product on sphere and lift back to STF.
    Xt=X@Et;Xp=X@Ep
    recovered=2*((Xt*wa)@Et.conj().T+(Xp*wa)@Ep.conj().T)
    scalar=recovered@Y
    q=(scalar**2*wa)@Y.conj().T
    dq=(np.roll(q,2,axis=0)-8*np.roll(q,1,axis=0)+8*np.roll(q,-1,axis=0)-np.roll(q,-2,axis=0))/(12*dt)
    # Integrate the tensor angular contraction directly, not a printed zero.
    dqt=dq@Et;dqp=dq@Ep
    angular_time=2*np.sum((Xt*dqt+Xp*dqp)*wa,axis=1)
    A_time=-2*dt*np.sum(angular_time).real/(32*np.pi)
    norm_time=np.sqrt(dt*np.sum(2*(abs(dqt)**2+abs(dqp)**2)*wa).real)
    # Path B: independent analytic Gaunt + non-circular signed convolution.
    Df=np.zeros_like(Xf)
    active=[k for k in range(len(modes)) if np.max(abs(Xf[:,k]))>0]
    for o,(lo,mo) in enumerate(modes):
        for i in active:
            li,mi=modes[i]
            for j in active:
                lj,mj=modes[j]
                if mi+mj!=mo:continue
                g=float((-1)**mo*gaunt(li,lj,lo,mi,mj,-mo))
                if g: Df[:,o]+=(-1j*om)*g*frequency_product(Xf[:,i],Xf[:,j],dw)
    D=inv(Df,dw)
    norm_freq=np.sqrt(dw/(2*np.pi)*np.sum(abs(Df)**2))
    A_freq=-2*dw/(2*np.pi)*np.vdot(Xf,Df).real/(32*np.pi)
    mismatch=np.sqrt(dt*np.sum(abs(D-dq)**2))/norm_freq
    # Exact symbol of the independent 5-point derivative bounds its expected
    # error against the spectral derivative. No fit is used to force a zero.
    symbol=(8*np.sin(om*dt)-np.sin(2*om*dt))/(6*dt)
    qfreq=np.zeros_like(Df)
    nz=om!=0;qfreq[nz]=Df[nz]/(-1j*om[nz,None])
    # DC has zero derivative for either method and drops out of this bound.
    efd=(-1j*(symbol-om))[:,None]*qfreq
    fd_error_norm=np.sqrt(dw/(2*np.pi)*np.sum(abs(efd)**2))
    xnorm=np.sqrt(dw/(2*np.pi)*np.sum(abs(Xf)**2))
    contraction_derivative_bound=xnorm*fd_error_norm/(16*np.pi)
    per_mode=dw/(2*np.pi)*np.sum(Xf.conj()*Df,axis=0)
    angular_scale=dt*np.sum(abs(angular_time))/(16*np.pi)
    boundary=np.max(abs(X[[0,1,-2,-1]]))/np.max(abs(X))
    memory_norm=np.linalg.norm(np.trapezoid(dq,dx=dt,axis=0))
    periodic_memory_norm=np.linalg.norm(dt*np.sum(dq,axis=0))
    endpoint_q_change=np.linalg.norm(q[-1]-q[0])
    # Actual signed-frequency C1/C2/C3 for the frozen angular triad.
    cyclic=np.zeros(3,complex);max_defect=0.;max_db=0.
    g=float(gaunt(2,2,4,2,2,-4));idx22=modes.index((2,2));idxneg=modes.index((4,-4))
    for h in np.flatnonzero(J[:,idx22]):
        for j in np.flatnonzero(J[:,idx22]):
            w1,w2=om[h],om[j];w3=-w1-w2
            jj=int(round(w3/dw))+n//2
            if jj<0 or jj>=n or abs(J[jj,idxneg])==0:continue
            ws=(w1,w2,w3);ls=(2,2,4);cs=[]
            for k in range(3):
                i,p=[x for x in range(3) if x!=k]
                db=(-1j*(ws[i]+ws[p]))*g*getR(d,ls[i],ws[i])*getR(d,ls[p],ws[p])
                cs.append(-getR(d,ls[k],ws[k])*db);max_db=max(max_db,abs(db))
            max_defect=max(max_defect,abs(sum(cs))/(sum(map(abs,cs)) or 1))
            cyclic+=np.array(cs)*J[h,idx22]*J[j,idx22]*J[jj,idxneg]*(dw/(2*np.pi))**2
    name=f'N{n}_dw{dw}_ang{nt}x{nphi}_R{R}'
    np.savez_compressed(ROOT/f'data/processed/p3/v8/fields_{name}.npz',omega=om,Xf=Xf,delta_news_f=Df,modes=np.array(modes),X_time=X,delta_news_time_angular=dq,time_step=dt)
    result=dict(name=name,n=n,dw=dw,nt=nt,nphi=nphi,rmax=R,
      classification='RESPONSE_LEVEL_NOT_GR; actual Schwarzschild linear R; no strict physical-membership claim',
      angular_gram_error=float(np.max(abs(2*((Et*wa)@Et.conj().T+(Ep*wa)@Ep.conj().T)-np.eye(len(modes))))),
      projection_error=float(np.max(abs(recovered-X))/np.max(abs(X))),
      incoming_energy_norm=float(dw/(2*np.pi)*np.sum(abs(J)**2)),
      delta_news_norm_time=float(norm_time),delta_news_norm_frequency=float(norm_freq),
      fd_error_norm=float(fd_error_norm),fd_contraction_error_bound=float(contraction_derivative_bound),waveform_relative_difference=float(mismatch),delta_A3_time=float(A_time),delta_A3_frequency=float(A_freq),
      absolute_contraction_scale=float(angular_scale),relative_time_cancellation=float(abs(A_time)/(angular_scale or 1)),
      boundary_relative_amplitude=float(boundary),memory_change_norm=float(memory_norm),periodic_derivative_sum=float(periodic_memory_norm),endpoint_Q_change=float(endpoint_q_change),
      cyclic_integrals=[[float(z.real),float(z.imag)] for z in cyclic],
      cyclic_relative_defect=float(max_defect),sampled_nonzero_B=float(max_db))
    print(json.dumps(result));return result

def main():
    results=[]
    for args in [(1024,.004,12,32,4000),(2048,.004,12,32,4000),(2048,.002,12,32,4000),(4096,.002,12,32,4000),(8192,.002,12,32,4000),(2048,.002,24,64,4000),(2048,.002,12,32,8000)]:
        results.append(packet(*args))
    report=dict(scope='accepted response-level theorem validation, NOT RouteO/GR realization',freeze='configs/p3_v8_validation.json',runs=results,
      finite_energy='Continuum C-infinity compact frequency envelopes vanish near zero, so Schwartz incident packets. Discrete inverse transforms approximate these; frequency-step and window refinements monitor periodization.',
      causality='Local derivative is causal as a functional of X=RJ only. No causal inverse R or nonnegative u-v support is assumed or proved.',
      physical_gate_status='P3.2 BLOCKED; passing algebra/packet tests cannot change it.')
    (ROOT/'data/processed/p3/v8/blindness_validation.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
