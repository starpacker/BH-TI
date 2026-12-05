"""Certified fixed-sheet l=4 Zerilli determinant via python-flint balls.

Run with PYTHONPATH=/tmp/bhti-v9-python python src/p3_v9_jost_certificate.py.
All error bounds use Arb arithmetic; midpoint resets are charged to external
weighted error balls, never silently discarded. See JOST_NOTE.md.
"""
from __future__ import annotations
import argparse, json, time, sys, hashlib
import flint
from pathlib import Path
from flint import acb, arb, ctx
ctx.prec = 512
K=arb(3)

def up(x): return arb(x).upper()
def az(x): return up(abs(x))
def mid(z): return acb(z.real.mid(),z.imag.mid())
def rounding(z): return up(z.real.rad()+z.imag.rad())
def norm(y): return up(az(y[0])+3*az(y[1]))
def ball(z,e): return acb(arb(z.real.mid(),up(e)),arb(z.imag.mid(),up(e)))
def polyadd(a,b):
    c=[acb(0) for _ in range(max(len(a),len(b)))]
    for i,x in enumerate(a): c[i]+=x
    for i,x in enumerate(b): c[i]+=x
    return c

def polymul(a,b):
    c=[acb(0) for _ in range(len(a)+len(b)-1)]
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c

def outgoing_coeffs(z,N):
    # U=126 t^2/(3+t)^2+6t^2+2t^3, t=1/r.
    U=[acb(0)]*(N+2)
    for j in range(N): U[j+2]=acb(14)*((-1)**j)*(j+1)/(acb(3)**j)
    U[2]+=6; U[3]+=2
    a=[acb(1)]
    for n in range(1,N+1):
        s=sum((U[k]*a[n+1-k] for k in range(2,n+2)),acb(0))
        a.append((n*(n-1)*a[n-1]-(2*n*(n-2)*a[n-2] if n>=2 else 0)-s)/(2*acb(0,1)*z*n))
    return a

def outgoing_initial(z,T=100,N=60):
    a=outgoing_coeffs(z,N); r=acb(3,T)
    P=sum((v/r**n for n,v in enumerate(a)),acb(0))
    Pr=sum((-n*v/r**(n+1) for n,v in enumerate(a)),acb(0))
    p=(1-2/r)*Pr
    # Residual H=(1-2/r)Prr+2/r^2 Pr+2iz Pr-U P.
    base=[acb(0)]*(N+4)
    for n,v in enumerate(a):
        base[n+2]+=n*(n+1)*v
        base[n+3]+=-2*n*(n+2)*v
        base[n+1]+=-2*acb(0,1)*z*n*v
        base[n+2]+=-6*v; base[n+3]+=-2*v
    residual=polymul(base,[acb(9),acb(6),acb(1)])
    for n,v in enumerate(a): residual[n+2]+=-126*v
    JE=arb(0)
    for n,c in enumerate(residual):
        if n>=2: JE+=az(c)*arb(T)**(1-n)/(9*(n-1))
        elif not c.is_zero(): raise ArithmeticError('nonintegrable residual')
    # |U(3+it)| <= 20/t^2+2/t^3, hence JV<=20/T+1/T^2.
    JV=arb(20)/T+arb(1)/(T*T); mu=arb('0.79'); Q=JV/mu
    em=up(Q.exp()*JE/mu)
    ep=up(JE*(1+JV*Q.exp()/mu))
    error=up(em+3*ep+rounding(P)+3*rounding(p))
    return [mid(P),mid(p)],error,{'N':N,'T':T,'residual_integral':str(JE),'initial_error':str(error)}

def horizon_initial(z,N=200):
    # A nrr+B nr+C n=0 in u=r-2. All polynomials exact.
    A=polymul([acb(0),acb(1)],polymul([acb(4),acb(4),acb(1)],[acb(49),acb(42),acb(9)]))
    B=polymul(polyadd([acb(4),acb(2)],[-2*acb(0,1)*z*v for v in [8,12,6,1]]),[acb(49),acb(42),acb(9)])
    C=polyadd([-126*acb(v) for v in [8,12,6,1]],polyadd(polymul([acb(-12),acb(-6)],[acb(49),acb(42),acb(9)]),[acb(-98),acb(-84),acb(-18)]))
    c=[acb(1)]
    for n in range(1,N+1):
        s=acb(0)
        for j in range(2,len(A)):
            k=n+1-j
            if k>=0: s+=A[j]*k*(k-1)*c[k]
        for j in range(1,len(B)):
            k=n-j
            if k>=0: s+=B[j]*k*c[k]
        for j in range(len(C)):
            k=n-1-j
            if k>=0:s+=C[j]*c[k]
        c.append(-s/(196*n*(n-4*acb(0,1)*z)))
    R=arb(1)/4
    SA=sum((az(A[j])*R**(j-1) for j in range(2,len(A))),arb(0))
    SB=sum((az(B[j])*R**j for j in range(1,len(B))),arb(0))
    SC=sum((az(C[j])*R**(j+1) for j in range(len(C))),arb(0))
    # For all n>N: |196 n(n-4iz)| >=194 n^2, since |Im z|<.11.
    majorant=up(SA+SB/(N+1)+SC/(N+1)**2)
    if not majorant<194: raise ArithmeticError('Frobenius majorant failed')
    Cmax=max([az(v)*R**n for n,v in enumerate(c)])
    u=arb(1)/8; ratio=u/R; r=acb(arb(17)/8)
    nval=sum((v*u**n for n,v in enumerate(c)),acb(0))
    nr=sum((n*v*u**(n-1) for n,v in enumerate(c) if n),acb(0))
    f=1-2/r; p=f*nr
    en=Cmax*ratio**(N+1)/(1-ratio)
    enr=Cmax/R*ratio**N*((N+1)-N*ratio)/(1-ratio)**2
    error=up(en+3*az(f)*enr+rounding(nval)+3*rounding(p))
    return [mid(nval),mid(p)],error,{'N':N,'majorant':str(majorant),'Cmax':str(Cmax),'initial_error':str(error)}

def matrix_coeffs(r,z,sgn,N):
    aa=[]; uu=[]
    for j in range(N):
        a=2*((-1)**j)/(r-2)**(j+1)+(1 if j==0 else 0)
        u=126*((-1)**j)*(j+1)*3**j/(3*r+1)**(j+2)+6*((-1)**j)*(j+1)/r**(j+2)+(((-1)**j)*(j+1)*(j+2))/r**(j+3)
        aa.append(a);uu.append(u)
    return aa,uu

def taylor_step(y,r,dr,z,sgn,N=60):
    # Analytic solution bound on |s-r|<=R with R<=1 and half pole distance.
    # Distances use LOWER bounds; the entire closed disk avoids coefficient poles.
    R=min(arb(1),abs(r-2).lower()/2,abs(r).lower()/2,abs(3*r+1).lower()/6)
    hr=az(dr)/R
    if not hr<arb('0.2'): raise ArithmeticError('Taylor step too large')
    amax=1+2/(abs(r-2).lower()-R)
    umax=126/(abs(3*r+1).lower()-3*R)**2+6/(abs(r).lower()-R)**2+2/(abs(r).lower()-R)**3
    M=max(up(3*umax),up(amax/3+2*az(z)*amax))
    trunc=up((M*R).exp()*norm(y)*hr**(N+1)/(1-hr))
    aa,uu=matrix_coeffs(r,z,sgn,N)
    ys=[[y[0]],[y[1]]]
    factor=sgn*2*acb(0,1)*z
    for n in range(N):
        yn0=sum((aa[j]*ys[1][n-j] for j in range(n+1)),acb(0))/(n+1)
        yn1=sum((uu[j]*ys[0][n-j]+factor*aa[j]*ys[1][n-j] for j in range(n+1)),acb(0))/(n+1)
        ys[0].append(yn0);ys[1].append(yn1)
    out=[]
    for coeff in ys:
        val=coeff[-1]
        for x in reversed(coeff[:-1]): val=val*dr+x
        out.append(val)
    rounding_error=up(rounding(out[0])+3*rounding(out[1]))
    return [mid(v) for v in out],up(trunc+rounding_error)

def integrate(z,kind,T=100,N=60):
    if kind=='out':
        y,error,meta=outgoing_initial(z,T=T); r=acb(3,T); endpoint=acb(3)
    else:
        y,error,meta=horizon_initial(z); r=acb(arb(17)/8);endpoint=acb(3)
    steps=0; localmax=arb(0)
    while az(r-endpoint)>arb('1e-100'):
        R=min(arb(1),abs(r-2).lower()/2,abs(r).lower()/2,abs(3*r+1).lower()/6)
        # Exact dyadic nodes prevent uncharged uncertainty in the independent variable.
        # Outgoing uses 1/8 except near the real axis where it uses 1/16.
        if kind=='out':
            h=min(arb(1)/8 if r.imag>=1 else arb(1)/16,abs(r.imag));dr=acb(0,-h);sgn=-1
            tlow=r.imag-h
            umax=126/(100+9*tlow*tlow)+6/(9+tlow*tlow)+2/(9+tlow*tlow)**arb('1.5')
            amp=(3*h*umax).exp()
        else:
            h=min(arb(1)/128 if r.real<arb('2.5') else arb(1)/32,endpoint.real-r.real)
            dr=acb(h);sgn=1
            # Weighted real-r logarithmic norm <= max(3U,a/3+2b*a).
            rv=r.real;U=126/(3*rv+1)**2+6/rv**2+2/rv**3;a=rv/(rv-2)
            L=max(up(3*U),up(a/3+arb('.22')*a));amp=(h*L).exp()
        y,local=taylor_step(y,r,dr,z,sgn,N=N)
        error=up(amp*error+local);localmax=max(localmax,local)
        r=mid(r+dr);steps+=1
    meta.update(steps=steps,final_error=str(error),max_local_error=str(localmax))
    return y,error,meta

def determinant(z,T=100,N=60):
    if not (arb('.79')<z.real and z.real<arb('.83') and arb('-.11')<z.imag and z.imag<arb('-.08')):
        raise ValueError('frequency outside proved domain')
    yh,eh,mh=integrate(z,'hor',T,N); yf,ef,mf=integrate(z,'out',T,N)
    # h=e^-izx n, F=e^izx m. W=n*pF-pH*m+2iz*n*m.
    H=[ball(v,eh/(1 if j==0 else 3)) for j,v in enumerate(yh)]
    F=[ball(v,ef/(1 if j==0 else 3)) for j,v in enumerate(yf)]
    D=H[0]*F[1]-H[1]*F[0]+2*acb(0,1)*z*H[0]*F[0]
    return D,{'horizon':mh,'outgoing':mf,'D':str(D)}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',default='data/raw/p3/v9/jost_certificate.json');ap.add_argument('--center',help='JSON certificate with an exact binary center; skip Newton proposal');args=ap.parse_args()
    t0=time.time();zc=acb('.809178377532239','-.094163960988922')
    if args.center:
        old=json.loads(Path(args.center).read_text())
        if 'center_binary' in old:
            pairs=old['center_binary']
            zc=acb(arb(int(pairs[0][0]))*arb(2)**int(pairs[0][1]),arb(int(pairs[1][0]))*arb(2)**int(pairs[1][1]))
        else:
            zc=mid(acb(arb(old['center_real']),arb(old['center_imag'])))
    records=[]
    # Approximate Newton iterations use midpoints; final bounds are recomputed.
    dh=acb('1e-18')
    for iteration in range(0 if args.center else 3):
        D,meta=determinant(zc);Dnext,_=determinant(zc+dh)
        der=(Dnext-D)/dh
        records.append({'iteration':iteration,'center':str(zc),'D':str(D),'derivative_approx':str(der),'bounds':meta})
        print(json.dumps({'iteration':iteration,'center':str(zc),'D':str(D),'elapsed':time.time()-t0}),flush=True)
        zc=mid(zc-mid(D)/mid(der))
    D,meta=determinant(zc)
    delta=acb('1e-25');Dp,_=determinant(zc+delta)
    # |D|<3.4e11 on Ω from note; circle radius .005 about either center.
    M2=arb('2.72e16')
    derball=(Dp-D)/delta
    dererr=M2*arb('1e-25')/2
    derball=ball(mid(derball),rounding(derball)+dererr)
    rho=arb('1e-25')
    if not abs(zc-acb('.809178','-.094164'))+rho<arb('.001'):
        raise ArithmeticError('Rouche disk is not contained in D0')
    lhs=up(az(D)+M2*rho*rho/2);rhs=up(0)+abs(derball).lower()*rho
    passed=bool(lhs<rhs)
    result={'status':'CERTIFIED_SIMPLE_ZERO' if passed else 'FAILED_CERTIFICATE','center_real':zc.real.str(100),'center_imag':zc.imag.str(100),'radius':str(rho),'D':str(D),'Dprime':str(derball),'M2':str(M2),'rouche_lhs':str(lhs),'rouche_rhs':str(rhs),'rouche_strict':passed,'records':records,'final_bounds':meta,'elapsed_seconds':time.time()-t0,'precision_bits':ctx.prec,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'python_version':sys.version,'python_flint_version':flint.__version__,'flint_version':flint.__FLINT_VERSION__,'center_binary':[[str(v) for v in zc.real.man_exp()],[str(v) for v in zc.imag.man_exp()]],'scope':'linear l=4 Zerilli only; no fundamental ordering or nonlinear-source claim'}
    p=Path(args.out);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k not in ('records','final_bounds')},indent=2),flush=True)
    if not passed:raise SystemExit(1)
if __name__=='__main__':main()
