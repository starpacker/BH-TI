"""Actual full-EEE QNM overlap numerical probe (not a rigorous certificate).

Stable factored Jost branches are used. F-(w) is outgoing(-w), constructed
on the real ray where -w is in the upper half plane, then marched upward.
F+(w) is constructed on an upper vertical ray and marched backward. All
four parent sectors are multiplied by their combined exponential only after
the full Einstein source has been evaluated on factored parent fields.
"""
from __future__ import annotations
import argparse,json,time,bisect,hashlib
from pathlib import Path
import mpmath as mp
from p3_v9_source import coefficients_eee,source_eee,source_sha256

ROOT=Path(__file__).resolve().parents[1]

def potential_u(r,ell):
    L=mp.mpf((ell-1)*(ell+2))/2
    return 2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r*r)+2/r**3

def tortoise(r):return r+2*mp.log(r/2-1)

def outgoing_coeffs(w,ell,N):
    L=mp.mpf((ell-1)*(ell+2))/2
    U=[mp.mpc(0)]*(N+2)
    for j in range(N):U[j+2]=2*(2*L+3)/3*(-1)**j*(j+1)*(3/L)**j
    U[2]+=2*L/3;U[3]+=2
    a=[mp.mpc(1)]
    for n in range(1,N+1):
        v=sum(U[k]*a[n+1-k] for k in range(2,n+2))
        a.append((n*(n-1)*a[n-1]-(2*n*(n-2)*a[n-2] if n>=2 else 0)-v)/(2j*w*n))
    return a

def outgoing_initial(w,ell,r,N):
    a=outgoing_coeffs(w,ell,N)
    m=sum(v/r**n for n,v in enumerate(a))
    p=(1-2/r)*sum(-n*v/r**(n+1) for n,v in enumerate(a))
    return [m,p]

def _padd(a,b):
    c=[mp.mpc(0)]*max(len(a),len(b))
    for n,v in enumerate(a):c[n]+=v
    for n,v in enumerate(b):c[n]+=v
    return c

def _pmul(a,b):
    c=[mp.mpc(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b):c[i+j]+=v*w
    return c

def horizon_coeffs(w,ell,N=140):
    L=mp.mpf((ell-1)*(ell+2))/2;r=[2,1];r2=_pmul(r,r);r3=_pmul(r2,r)
    den=_pmul([2*L+3,L],[2*L+3,L])
    A=_pmul([0,1],_pmul(r2,den))
    B=_pmul(_padd([4,2],[-2j*w*v for v in r3]),den)
    C=_padd([-2*L**2*(L+1)*v for v in r3],_padd([-6*L**2*v for v in r2],[-36*L-18,-18*L]))
    c=[mp.mpc(1)]
    for n in range(1,N+1):
        v=sum(A[j]*(n+1-j)*(n-j)*c[n+1-j] for j in range(2,len(A)) if n+1-j>=0)
        v+=sum(B[j]*(n-j)*c[n-j] for j in range(1,len(B)) if n-j>=0)
        v+=sum(C[j]*c[n-1-j] for j in range(len(C)) if n-1-j>=0)
        c.append(-v/(4*(2*L+3)**2*n*(n-4j*w)))
    return c

def polynomial(c,x):
    y=c[-1]
    for v in reversed(c[:-1]):y=y*x+v
    return y

def horizon_initial(c,r):
    u=r-2;f=1-2/r
    return [polynomial(c,u),f*polynomial([n*v for n,v in enumerate(c) if n],u)]

def taylor_coeffs(y,r,w,sgn,ell,N=36):
    L=mp.mpf((ell-1)*(ell+2))/2
    aa=[2*(-1)**j/(r-2)**(j+1)+(1 if j==0 else 0) for j in range(N)]
    uu=[2*L**(j+2)*(2*L+3)*(-1)**j*(j+1)/(3*(L*r+3)**(j+2))+2*L*(-1)**j*(j+1)/(3*r**(j+2))+(-1)**j*(j+1)*(j+2)/r**(j+3) for j in range(N)]
    a=[[y[0]],[y[1]]]
    for n in range(N):
        a[0].append(sum(aa[j]*a[1][n-j] for j in range(n+1))/(n+1))
        a[1].append(sum(uu[j]*a[0][n-j]+sgn*2j*w*aa[j]*a[1][n-j] for j in range(n+1))/(n+1))
    return a

class PathSolution:
    """Arbitrary precision Taylor solution on a straight, oriented segment."""
    def __init__(self,y,r0,r1,w,sgn,ell,N=36,step=mp.mpf('.5')):
        self.r0=r0;self.direction=(r1-r0)/abs(r1-r0);length=abs(r1-r0)
        self.starts=[];self.pieces=[];self.order=N
        t=mp.mpf(0)
        while t<length:
            r=r0+self.direction*t
            h=min(step,abs(r-2)/5,length-t)
            a=taylor_coeffs(y,r,w,sgn,ell,N)
            self.starts.append(t);self.pieces.append((r,a))
            dr=self.direction*h;y=[polynomial(c,dr) for c in a];t+=h
        self.final=y
    def __call__(self,r):
        t=mp.re((r-self.r0)/self.direction)
        j=max(0,bisect.bisect_right(self.starts,t)-1)
        r0,a=self.pieces[j]
        return [polynomial(c,r-r0) for c in a]

class Horizon:
    def __init__(self,w,ell,match=3,N=36):
        self.c=horizon_coeffs(w,ell);r0=mp.mpf(17)/8
        self.path=PathSolution(horizon_initial(self.c,r0),r0,mp.mpf(match),w,1,ell,N,mp.mpf('.05'))
    def __call__(self,r):return horizon_initial(self.c,r) if r<=mp.mpf(17)/8 else self.path(r)

def _parts(w,ell,T,match,N,asymN,realR):
    rmatch=mp.mpf(match);top=mp.mpc(match,T)
    outgoing=PathSolution(outgoing_initial(w,ell,top,asymN),top,rmatch,w,-1,ell,N)
    # Canonical incoming branch: -w has Im >=0 and no upper-ray guess.
    down=PathSolution(outgoing_initial(-w,ell,mp.mpf(realR),asymN),mp.mpf(realR),rmatch,-w,-1,ell,N)
    incoming=PathSolution(down.final,rmatch,top,w,1,ell,N)
    return outgoing,incoming

def _amplitudes(w,h,plus,minus,r):
    n,p=h(r);m,pm=plus(r);k,pk=minus(r);e=mp.exp(2j*w*tortoise(r))
    A=mp.matrix([[k,e*m],[pk-1j*w*k,e*(pm+1j*w*m)]])
    return tuple(mp.lu_solve(A,mp.matrix([n,p-1j*w*n])))

def gauss_integrate(fn,left,right,order,panel):
    nodes,weights=mp.gauss_quadrature(order,'legendre');total=mp.mpc(0)
    t=mp.mpf(left);right=mp.mpf(right)
    while t<right:
        end=min(right,t+panel);mid=(t+end)/2;half=(end-t)/2
        total+=half*sum(weights[j]*fn(mid+half*nodes[j]) for j in range(order));t=end
    return total

def incoming_tail_c2(u,v,imag=1j):
    """Exact (-- parents) r^-2 source coefficient divided by KK*JS000.

    Independently established by p3_v9_tail_identity on the complete source.
    Integer common denominator avoids any uncertified binary64 fractions.
    Unit leading Jost amplitudes are assumed; m_s/f has leading term one.
    """
    i=imag
    return (8888*i*u**5*v**3-20613*u**5*v**2-3186*i*u**5*v
        +17776*i*u**4*v**4-20661*u**4*v**3+134514*i*u**4*v**2
        -33696*u**4*v-29160*i*u**4+8888*i*u**3*v**5+20517*u**3*v**4
        +275400*i*u**3*v**3-53028*u**3*v**2+138024*i*u**3*v
        +20565*u**2*v**5+134514*i*u**2*v**4-4752*u**2*v**3
        +327888*i*u**2*v**2-3186*i*u*v**5+14580*u*v**4
        +138024*i*u*v**3-29160*i*v**4)/(29160*u*v*(u+v))

def probe(T=80,eps='1e-5',dps=40,N=36,asymN=32,quad=12,match=3,realR=120,panel=1,sector_diagnostics=False):
    started=time.time();mp.mp.dps=dps
    certificate=json.loads((ROOT/'data/raw/p3/v9/jost_certificate.json').read_text())
    def center(v):return mp.mpf(v.split('+/-')[0].strip('[ '))
    s=mp.mpc(center(certificate['center_real']),center(certificate['center_imag']));a=mp.mpf('.25');b=s-a
    backend=(mp.mpc,mp.sqrt,mp.pi,mp.j)
    cf=coefficients_eee(2,2,4,2,2,a,b,backend=backend)
    rmatch=mp.mpf(match)
    print(json.dumps({'stage':'Jost','T':T,'dps':dps,'elapsed':time.time()-started}),flush=True)
    ha=Horizon(a,2,match,N);hb=Horizon(b,2,match,N);hs=Horizon(s,4,match,N)
    top=mp.mpc(match,T)
    # h_i=e^{-iwi x} n_i. March n_i directly upward: its second
    # homogeneous mode e^{2iwi x} decays, so no branch decomposition is needed.
    na_path=PathSolution(ha(rmatch),rmatch,top,a,1,2,N)
    nb_path=PathSolution(hb(rmatch),rmatch,top,b,1,2,N)
    ps=PathSolution(outgoing_initial(s,4,top,asymN),top,rmatch,s,-1,4,N)
    aa=ab=()
    if sector_diagnostics:
        pa,ma=_parts(a,2,T,match,N,asymN,realR);pb,mb=_parts(b,2,T,match,N,asymN,realR)
        aa=_amplitudes(a,ha,pa,ma,rmatch);ab=_amplitudes(b,hb,pb,mb,rmatch)
    C=mp.exp(2j*s*tortoise(rmatch))*ps(rmatch)[0]/hs(rmatch)[0]
    print(json.dumps({'stage':'quadrature','elapsed':time.time()-started}),flush=True)
    def horizon(logu):
        u=mp.exp(logu);r=2+u;f=u/r;na,qa=ha(r);nb,qb=hb(r);ns,_=hs(r)
        value=source_eee(cf,na,(qa-1j*a*na)/f,nb,(qb-1j*b*nb)/f,r)
        return C*ns*value*mp.exp(-2j*s*tortoise(r))*r
    ih=gauss_integrate(horizon,mp.log(mp.mpf(eps)),mp.log(rmatch-2),quad,mp.mpf(panel))
    # s=a+b cancels all three extracted exponentials exactly. The resulting
    # integrand contains bounded factored fields and no individual large modes.
    def combined_ray(t):
        r=mp.mpc(match,t);f=1-2/r
        va,qa=na_path(r);vb,qb=nb_path(r);vs,_=ps(r)
        da=(qa-1j*a*va)/f;db=(qb-1j*b*vb)/f
        return vs*source_eee(cf,va,da,vb,db,r)*1j/f
    sectors={}
    if sector_diagnostics:
      for ia,sa,fa in ((0,-1,ma),(1,1,pa)):
          for ib,sb,fb in ((0,-1,mb),(1,1,pb)):
              def ray(t):
                  r=mp.mpc(match,t);f=1-2/r;va,qa=fa(r);vb,qb=fb(r);vs,_=ps(r)
                  value=source_eee(cf,va,(qa+sa*1j*a*va)/f,vb,(qb+sb*1j*b*vb)/f,r)
                  phase=s+sa*a+sb*b
                  return aa[ia]*ab[ib]*vs*value*mp.exp(1j*phase*tortoise(r))*1j/f
              sectors[str((sa,sb))]=gauss_integrate(ray,0,T,quad,mp.mpf(panel))
    ray=sum(sectors.values()) if sector_diagnostics else gauss_integrate(combined_ray,0,T,quad,mp.mpf(panel))
    total=ih+ray
    ain_a=na_path(top)[0]/outgoing_initial(-a,2,top,asymN)[0]
    ain_b=nb_path(top)[0]/outgoing_initial(-b,2,top,asymN)[0]
    leading_tail=ain_a*ain_b*cf['KK']*cf['JS_0_0_0']*incoming_tail_c2(a,b,mp.j)/top
    def pair(v):return [mp.nstr(mp.re(v),dps-5),mp.nstr(mp.im(v),dps-5)]
    return dict(status='NUMERICAL_PROBE_NOT_CERTIFIED',integral=pair(total),leading_tail_estimate=pair(leading_tail),leading_tail_corrected_estimate=pair(total+leading_tail),horizon=pair(ih),ray=pair(ray),sectors={k:pair(v) for k,v in sectors.items()},a=pair(a),b=pair(b),s=pair(s),parent_a_amplitudes=[pair(x) for x in aa],parent_b_amplitudes=[pair(x) for x in ab],target_horizon_ratio=pair(C),T=T,epsilon=eps,dps=dps,taylor_order=N,asymptotic_order=asymN,quadrature_order=quad,match=match,canonical_incoming_real_boundary=realR,panel=panel,source_sha256=source_sha256(),elapsed=time.time()-started,scope='finite contour only; horizon cutoff and infinity tail omitted; Taylor/asymptotic/quadrature errors not rigorous',method='direct factored horizon parents upward, target outgoing backward; exact s=a+b exponential cancellation')

def main():
    p=argparse.ArgumentParser();p.add_argument('--certified-finite',action='store_true');p.add_argument('--bits',type=int,default=384);p.add_argument('--gauss',type=int,default=32);p.add_argument('--T',type=int,default=80);p.add_argument('--eps',default='1e-5');p.add_argument('--dps',type=int,default=40);p.add_argument('--order',type=int,default=36);p.add_argument('--asym-order',type=int,default=32);p.add_argument('--quad',type=int,default=12);p.add_argument('--panel',type=float,default=1);p.add_argument('--real-R',type=int,default=120);p.add_argument('--match',type=int,default=3);p.add_argument('--out',default='data/raw/p3/v9/overlap_probe.json');args=p.parse_args()
    if args.certified_finite:
        certified_finite_contour(T=args.T,epsilon=args.eps,bits=args.bits,order=max(60,args.order),gauss=args.gauss,out=args.out);return
    result=probe(T=args.T,eps=args.eps,dps=args.dps,N=args.order,asymN=args.asym_order,quad=args.quad,panel=args.panel,realR=args.real_R,match=args.match)
    Path(args.out).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)

# The following path computes rigorous finite-contour enclosures. It is separate
# from the mpmath probe and does not certify either omitted endpoint tail.
def certified_finite_contour(T=80,epsilon='0.001',bits=384,order=60,gauss=32,out=None,fields_only=False):
    """Certified finite part only; never returns a full-overlap certificate.

    For analytic g on |t-c|<=R, Cauchy bounds its Taylor coefficients by M/R^k.
    Positive Gauss weights sum to 2h and all degrees <2n are exact. Bounding
    the two remainder integrals separately gives 4h M(h/R)^(2n)/(1-h/R).
    """
    import flint
    from flint import arb,acb,ctx
    import p3_v9_jost_certificate as jc
    ctx.prec=bits;started=time.time();I=acb(0,1)
    up=jc.up;az=jc.az;mid=jc.mid;norm=jc.norm;ball=jc.ball
    cert=json.loads((ROOT/'data/raw/p3/v9/jost_certificate_final.json').read_text())
    if cert.get('status')!='CERTIFIED_SIMPLE_ZERO':raise ArithmeticError('missing pole certificate')
    if 'center_binary' in cert:
        pairs=cert['center_binary'];s0=acb(arb(int(pairs[0][0]))*arb(2)**int(pairs[0][1]),arb(int(pairs[1][0]))*arb(2)**int(pairs[1][1]))
    else:s0=mid(acb(arb(cert['center_real']),arb(cert['center_imag'])))
    rho=arb(cert['radius']);s=acb(arb(s0.real.mid(),rho+s0.real.rad()),arb(s0.imag.mid(),rho+s0.imag.rad()))
    a=acb(arb(1)/4);b=s-a;eps=arb(epsilon)
    cf=coefficients_eee(2,2,4,2,2,a,b,backend='acb')
    def zero_ball(radius):return acb(arb(0,up(radius)),arb(0,up(radius)))
    def radius(r,ell):
        L=arb((ell-1)*(ell+2))/2
        return min(arb(1),abs(r-2).lower()/2,abs(r).lower()/2,abs(L*r+3).lower()/(2*L))
    def general_bound(r,R,w,ell):
        L=arb((ell-1)*(ell+2))/2
        am=1+2/(abs(r-2).lower()-R)
        um=2*L**2*(2*L+3)/(3*(abs(L*r+3).lower()-L*R)**2)+2*L/(3*(abs(r).lower()-R)**2)+2/(abs(r).lower()-R)**3
        return up(max(3*um,am/3+2*az(w)*am))
    def coeff(y,r,w,sgn,ell,N):
        L=arb((ell-1)*(ell+2))/2
        aa=[2*(-1)**j/(r-2)**(j+1)+(1 if j==0 else 0) for j in range(N)]
        uu=[2*L**(j+2)*(2*L+3)*(-1)**j*(j+1)/(3*(L*r+3)**(j+2))+2*L*(-1)**j*(j+1)/(3*r**(j+2))+(-1)**j*(j+1)*(j+2)/r**(j+3) for j in range(N)]
        ys=[[y[0]],[y[1]]]
        for n in range(N):
            ys[0].append(sum((aa[j]*ys[1][n-j] for j in range(n+1)),acb(0))/(n+1))
            ys[1].append(sum((uu[j]*ys[0][n-j]+sgn*2*I*w*aa[j]*ys[1][n-j] for j in range(n+1)),acb(0))/(n+1))
        return ys
    def step_bound(r,dr,w,sgn,ell):
        # Weighted l1 logarithmic norm on the actual straight step. Diagonal
        # damping is retained; all off-diagonal magnitudes are upper bounds.
        half=az(dr)/2;rm=r+dr/2
        rb=acb(arb(rm.real.mid(),up(abs(dr.real)/2)),arb(rm.imag.mid(),up(abs(dr.imag)/2)))
        L=arb((ell-1)*(ell+2))/2
        ar=rb/(rb-2)
        U=2*L**2*(2*L+3)/(3*(L*rb+3)**2)+2*L/(3*rb**2)+2/rb**3
        direction=dr/az(dr)
        diag=(direction*sgn*2*I*w*ar).real.upper()
        return up(max(3*az(U),az(ar)/3+diag))
    class CertifiedPath:
        def __init__(self,y,E,r0,r1,w,sgn,ell):
            self.r0=r0;self.direction=(r1-r0)/az(r1-r0);self.w=w;self.sgn=sgn;self.ell=ell
            self.starts=[];self.pieces=[];r=r0;t=arb(0);length=az(r1-r0)
            while t<length:
                R=radius(r,ell);h=min(arb(1)/8,R/8,length-t);dr=self.direction*h
                if h<=0:break
                ys=coeff(y,r,w,sgn,ell,order);M=general_bound(r,R,w,ell)
                rem=up((M*R).exp()*norm(y)*(h/R)**(order+1)/(1-h/R))
                self.starts.append(float(t.mid()));self.pieces.append((r,ys,E,R,M,norm(y)))
                result=[polynomial(c,dr) for c in ys]
                E=up((h*step_bound(r,dr,w,sgn,ell)).exp()*E+rem+jc.rounding(result[0])+3*jc.rounding(result[1]))
                y=[mid(v) for v in result];r=mid(r+dr);t+=h
            self.final=[ball(y[0],E),ball(y[1],E/3)];self.final_error=E
        def __call__(self,r):
            t=((r-self.r0)/self.direction).real
            j=max(0,bisect.bisect_right(self.starts,float(t.mid()))-1)
            r0,ys,E,R,M,Y=self.pieces[j];dr=r-r0;h=az(dr)
            if not h<R:raise ArithmeticError('dense Taylor evaluation outside Cauchy disk')
            rem=up((M*R).exp()*Y*(h/R)**(order+1)/(1-h/R))
            # General local bound also covers uncertainty of certified nodes.
            err=up((M*h).exp()*E+rem)
            result=[polynomial(c,dr) for c in ys]
            return [v+zero_ball(err/(1 if k==0 else 3)) for k,v in enumerate(result)]
    class CertifiedHorizon:
        def __init__(self,w,ell):
            self.w=w;self.ell=ell;self.L=arb((ell-1)*(ell+2))/2;L=self.L;N=160
            rr=[acb(2),acb(1)];r2=jc.polymul(rr,rr);r3=jc.polymul(r2,rr);den=jc.polymul([acb(2*L+3),acb(L)],[acb(2*L+3),acb(L)])
            A=jc.polymul([acb(0),acb(1)],jc.polymul(r2,den));B=jc.polymul(jc.polyadd([acb(4),acb(2)],[-2*I*w*v for v in r3]),den)
            C=jc.polyadd([-2*L**2*(L+1)*v for v in r3],jc.polyadd([-6*L**2*v for v in r2],[acb(-36*L-18),acb(-18*L)]))
            c=[acb(1)]
            for n in range(1,N+1):
                v=sum((A[j]*(n+1-j)*(n-j)*c[n+1-j] for j in range(2,len(A)) if n+1-j>=0),acb(0))
                v+=sum((B[j]*(n-j)*c[n-j] for j in range(1,len(B)) if n-j>=0),acb(0))
                v+=sum((C[j]*c[n-1-j] for j in range(len(C)) if n-1-j>=0),acb(0))
                c.append(-v/(4*(2*L+3)**2*n*(n-4*I*w)))
            R=arb(1)/4
            majorant=sum((az(A[j])*R**(j-1) for j in range(2,len(A))),arb(0))+sum((az(B[j])*R**j for j in range(1,len(B))),arb(0))/(N+1)+sum((az(C[j])*R**(j+1) for j in range(len(C))),arb(0))/(N+1)**2
            lower=4*(2*L+3)**2*(1-4*az(w.imag)/(N+1))
            if not majorant<lower:raise ArithmeticError('horizon Frobenius majorant failed')
            self.c=c;self.N=N;self.R=R;self.Cmax=max(az(v)*R**j for j,v in enumerate(c))
            r0=acb(arb(17)/8);y=self.series(r0);ym=[mid(v) for v in y]
            E=up(jc.rounding(y[0])+3*jc.rounding(y[1]))
            self.path=CertifiedPath(ym,E,r0,acb(3),w,1,ell)
        def series(self,r):
            u=r-2;ratio=az(u)/self.R
            if not ratio<1:raise ArithmeticError('outside horizon majorant disk')
            n=polynomial(self.c,u);nr=polynomial([j*v for j,v in enumerate(self.c) if j],u);f=1-2/r
            en=up(self.Cmax*ratio**(self.N+1)/(1-ratio));enr=up(self.Cmax/self.R*ratio**self.N*((self.N+1)-self.N*ratio)/(1-ratio)**2)
            return [n+zero_ball(en),f*nr+zero_ball(az(f)*enr)]
        def __call__(self,r):return self.series(r) if r.imag.is_zero() and r.real<=arb(17)/8 else self.path(r)
    ha=CertifiedHorizon(a,2);hb=CertifiedHorizon(b,2);hs=CertifiedHorizon(s,4)
    top=acb(3,T);rmatch=acb(3)
    def forward(h,w):
        y=h(rmatch);E=up(jc.rounding(y[0])+3*jc.rounding(y[1]))
        return CertifiedPath([mid(v) for v in y],E,rmatch,top,w,1,2)
    pa=forward(ha,a);pb=forward(hb,b)
    yo,Eo,meta=jc.outgoing_initial(s,T=T,N=60)
    ps=CertifiedPath(yo,Eo,top,rmatch,s,-1,4)
    xmatch=rmatch+2*(rmatch/2-1).log();C=(2*I*s*xmatch).exp()*ps(rmatch)[0]/hs(rmatch)[0]
    fields=dict(status='CERTIFIED_LINEAR_FIELDS',q_center=str(s0),q_radius=str(rho),q_box=str(s),a=str(a),b=str(b),T=T,bits=bits,taylor_order=order,parent_a_state_at_top=[str(v) for v in pa(top)],parent_b_state_at_top=[str(v) for v in pb(top)],output_m_state_at_top=[str(ball(yo[0],Eo)),str(ball(yo[1],Eo/3))],output_initialization=meta,target_horizon_ratio=str(C),source_sha256=source_sha256(),horizon={})
    for key,h in [('a',ha),('b',hb),('s',hs)]:
        fields['horizon'][key]=dict(coefficients=[str(v) for v in h.c],N=h.N,R=str(h.R),Cmax=str(h.Cmax))
    if out:
        fieldpath=Path(out).with_name(Path(out).stem+'_fields.json')
        fieldpath.write_text(json.dumps(fields,indent=2)+'\n')
    if fields_only:return fields
    print(json.dumps({'stage':'certified_fields','elapsed':time.time()-started,'parent_a_error':str(pa.final_error),'parent_b_error':str(pb.final_error),'output_error':str(ps.final_error)}),flush=True)
    nodes=[arb.legendre_p_root(gauss,j,weight=True) for j in range(gauss)]
    def value(r,horizon=False):
        f=1-2/r
        if horizon:
            na,qa=ha(r);nb,qb=hb(r);ns,_=hs(r);x=r+2*(r/2-1).log()
            return C*ns*source_eee(cf,na,(qa-I*a*na)/f,nb,(qb-I*b*nb)/f,r)*(-2*I*s*x).exp()/f
        na,qa=pa(r);nb,qb=pb(r);ms,_=ps(r)
        return ms*source_eee(cf,na,(qa-I*a*na)/f,nb,(qb-I*b*nb)/f,r)/f
    def disk_bound(rc,R,horizon):
        rb=acb(arb(rc.real.mid(),up(R+rc.real.rad())),arb(rc.imag.mid(),up(R+rc.imag.rad())))
        if not abs(rc-2).lower()>2*R:raise ArithmeticError('disk near source pole')
        if horizon:
            fields=[ha(rc),hb(rc),hs(rc)];spec=[(a,2),(b,2),(s,4)]
        else:fields=[pa(rc),pb(rc),ps(rc)];spec=[(a,2),(b,2),(s,4)]
        Bs=[]
        for y,(w,ell) in zip(fields,spec):Bs.append(up((general_bound(rc,2*R,w,ell)*R).exp()*norm(y)))
        am=az(rb/(rb-2));na=zero_ball(Bs[0]);nb=zero_ball(Bs[1])
        da=zero_ball((Bs[0]/3+az(a)*Bs[0])*am);db=zero_ball((Bs[1]/3+az(b)*Bs[1])*am)
        source=source_eee(cf,na,da,nb,db,rb)
        M=up(Bs[2]*az(source)*am)
        if horizon:
            x=rb+2*(rb/2-1).log();M=up(M*az(C)*az((-2*I*s*x).exp()))
        if not M.is_finite():raise ArithmeticError('nonfinite source disk bound at '+str(rc)+'; source='+str(source)+'; B='+str(Bs)+'; a='+str(am))
        return M
    def quadrature(horizon):
        total=acb(0);remainder=arb(0);panels=0;maxM=arb(0)
        current=arb(2)+eps if horizon else arb(0);end=arb(3) if horizon else arb(T)
        while current<end:
            # Exact dyadic panel widths keep every integration endpoint exact.
            rleft=acb(current) if horizon else acb(3,current)
            R0=min(arb(1)/2,abs(rleft-2).lower()/32,abs(rleft).lower()/32)
            hmax=R0/4;step=arb(1)/2
            while not step<=2*hmax:step/=2
            stop=min(end,current+step);h=(stop-current)/2;center=(stop+current)/2
            rc=acb(center) if horizon else acb(3,center)
            R=min(arb(1)/2,abs(rc-2).lower()/32,abs(rc).lower()/32)
            M=disk_bound(rc,R,horizon);maxM=max(maxM,M)
            term=acb(0)
            for node,weight in nodes:
                t=center+h*node;r=acb(t) if horizon else acb(3,t)
                term+=weight*value(r,horizon)
            total+=h*term*(1 if horizon else I)
            remainder+=4*h*M*(h/R)**(2*gauss)/(1-h/R)
            current=stop;panels+=1
            if panels%100==0:print(json.dumps({'stage':'certified_quadrature','horizon':horizon,'panels':panels,'position':str(current),'elapsed':time.time()-started}),flush=True)
        return total+zero_ball(remainder),dict(panels=panels,cauchy_error=str(up(remainder)),max_source_disk_bound=str(maxM))
    ih,mh=quadrature(True);iv,mv=quadrature(False);total=ih+iv
    result=dict(status='CERTIFIED_FINITE_CONTOUR_ONLY',finite_integral=str(total),horizon_integral=str(ih),vertical_integral=str(iv),finite_modulus_lower=str(abs(total).lower()),q_center=str(s0),q_radius=str(rho),q_box=str(s),target_horizon_ratio=str(C),linear_error_bounds={'parent_a_at_top':str(pa.final_error),'parent_b_at_top':str(pb.final_error),'output_at_match':str(ps.final_error)},outgoing_initialization=meta,exact_q_scope='Fplus=C*h4 is used only at the exact enclosed pole; all interval computations cover its containing frequency box.',horizon_cutoff=str(eps),T=T,bits=bits,taylor_order=order,gauss_order=gauss,quadrature_horizon=mh,quadrature_vertical=mv,scope='Only the compact contour is enclosed. Both omitted endpoint tails remain unbounded; this is not a nonzero full-overlap certificate.',source_sha256=source_sha256(),elapsed=time.time()-started)
    if out:Path(out).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True);return result

def parse_acb_ball(value):
    """Read python-flint's displayed complex ball without discarding radii."""
    from flint import acb,arb
    if not isinstance(value,str):return acb(value)
    value=value.strip()
    if value.endswith('j'):
        if ' + ' in value:
            real,imag=value.rsplit(' + ',1)
            return acb(arb(real),arb(imag[:-1]))
        return acb(0,arb(value[:-1]))
    return acb(arb(value))

class BallLaurent:
    """Flat finite Laurent arithmetic with Acb coefficients and tracked order.

    ``precision`` means a formal O(z^precision) remainder; it is not an analytic
    remainder bound. Analytic Cauchy bounds must be supplied independently.
    """
    CAP=48
    INF=10**6
    def __init__(self,terms=None,precision=INF):
        from flint import acb
        terms=terms or {}
        if any(k>=self.CAP for k in terms):precision=min(precision,self.CAP)
        self.precision=precision
        self.terms={k:acb(v) for k,v in terms.items() if k<precision and not acb(v).is_zero()}
    @classmethod
    def cast(cls,value):return value if isinstance(value,cls) else cls({0:value})
    def valuation(self):return min(self.terms) if self.terms else self.precision
    def __neg__(self):return type(self)({k:-v for k,v in self.terms.items()},self.precision)
    def __add__(self,other):
        other=self.cast(other);p=min(self.precision,other.precision);c={k:v for k,v in self.terms.items() if k<p}
        for k,v in other.terms.items():
            if k<p:c[k]=c.get(k,0)+v
        return type(self)(c,p)
    __radd__=__add__
    def __sub__(self,other):return self+-self.cast(other)
    def __rsub__(self,other):return self.cast(other)+-self
    def __mul__(self,other):
        other=self.cast(other)
        if not self.terms and self.precision==self.INF:return type(self)()
        if not other.terms and other.precision==self.INF:return type(self)()
        p=min(self.precision+other.valuation(),other.precision+self.valuation(),self.CAP);c={}
        for j,v in self.terms.items():
            for k,w in other.terms.items():
                if j+k<p:c[j+k]=c.get(j+k,0)+v*w
        return type(self)(c,p)
    __rmul__=__mul__
    def __truediv__(self,other):
        from flint import acb
        other=self.cast(other)
        if not other.terms:raise ZeroDivisionError('formally zero Laurent divisor')
        vb=other.valuation();lc=other.terms[vb]
        if lc.contains(0):raise ZeroDivisionError('uncertain leading Laurent divisor')
        if len(other.terms)==1 and other.precision==self.INF:
            return type(self)({k-vb:v/lc for k,v in self.terms.items()},min(self.precision-vb,self.INF))
        va=self.valuation();p=min(self.precision-vb,other.precision+va-2*vb,self.CAP)
        if not self.terms:return type(self)({},p)
        shift=va-vb;q={};bn={k-vb:v for k,v in other.terms.items() if k>vb}
        for n in range(max(0,p-shift)):
            value=self.terms.get(va+n,acb(0))
            for j,v in bn.items():
                if j<=n:value-=v*q.get(n-j,acb(0))
            q[n]=value/lc
        return type(self)({k+shift:v for k,v in q.items()},p)
    def __rtruediv__(self,other):return self.cast(other)/self
    def __pow__(self,power):
        if not isinstance(power,int):raise TypeError('Laurent powers must be integers')
        if power<0:return self.cast(1)/(self**(-power))
        value=self.cast(1);base=self
        while power:
            if power&1:value=value*base
            power//=2
            if power:base=base*base
        return value

def certified_horizon_tail(fields_path='data/raw/p3/v9/overlap_finite_T80_fields.json',epsilon='.001',terms=30,arcs=64,out='data/raw/p3/v9/overlap_horizon_tail.json',require_identity=True,debug_advance=False):
    """Integrate the Frobenius tail using exact O(y) cancellation and Cauchy."""
    from flint import arb,acb,ctx
    import p3_v9_jost_certificate as jc
    started=time.time();fields=json.loads(Path(fields_path).read_text());ctx.prec=fields['bits']
    if fields['source_sha256']!=source_sha256():raise ArithmeticError('field/source pin mismatch')
    identity_path=ROOT/'theory/research_v9/SOURCE_HORIZON_IDENTITIES.jsonl'
    verified=False
    if identity_path.exists():
        for line in identity_path.read_text().splitlines():
            record=json.loads(line)
            if record.get('angles')==[2,2,4] and record.get('source_sha256')==source_sha256() and record.get('status')=='EXACT_RATIONAL_IDENTITY_VERIFIED' and not record.get('forbidden_coefficients') and record.get('precision',0)>=1:verified=True
    if require_identity and not verified:raise ArithmeticError('exact O(y) horizon identity not yet certified')
    a=parse_acb_ball(fields['a']);b=parse_acb_ball(fields['b']);s=parse_acb_ball(fields['q_box']);I=acb(0,1);C=parse_acb_ball(fields['target_horizon_ratio']);eps=arb(epsilon)
    cf=coefficients_eee(2,2,4,2,2,a,b,backend='acb')
    allc={k:[parse_acb_ball(v) for v in h['coefficients']] for k,h in fields['horizon'].items()}
    Y=BallLaurent({1:1});r=2+Y
    def ef(key,w):
        c=allc[key];n=BallLaurent(dict(enumerate(c)),len(c));nr=BallLaurent({j-1:j*v for j,v in enumerate(c) if j},len(c)-1)
        return n,nr-I*w*r/Y*n
    na,da=ef('a',a);nb,db=ef('b',b);ns,_=ef('s',s)
    print(json.dumps({'stage':'horizon_laurent','terms':terms,'elapsed':time.time()-started}),flush=True)
    S=BallLaurent.cast(source_eee(cf,na,da,nb,db,r))
    forbidden={str(k):str(v) for k,v in S.terms.items() if k<1}
    if not all(v.contains(0) for k,v in S.terms.items() if k<1):raise ArithmeticError('ball source contradicts exact horizon identity')
    # Exact symbolic identity holds for the same Eddington-Finkelstein
    # Frobenius solutions; these coefficients are exactly zero, not merely small.
    if not verified and not debug_advance:
        result={'status':'PENDING_EXACT_HORIZON_IDENTITY','forbidden_balls':forbidden,'source_precision':S.precision,'elapsed':time.time()-started}
        if out:Path(out).write_text(json.dumps(result,indent=2)+'\n')
        return result
    S=BallLaurent({k:v for k,v in S.terms.items() if k>=1},S.precision)
    expc=[acb(1)]
    for n in range(1,BallLaurent.CAP):expc.append(expc[-1]*(-2*I*s)/n)
    expy=BallLaurent(dict(enumerate(expc)),len(expc))
    prefactor=C*(4*I*s*acb(2).log()-4*I*s).exp()
    A=prefactor*ns*r*(S/Y)*expy
    if A.precision<terms:raise ArithmeticError('insufficient tracked formal horizon precision')
    value=acb(0)
    for n in range(terms):
        exponent=n+1-4*I*s
        value+=A.terms.get(n,acb(0))*acb(eps)**exponent/exponent
    def zeroball(e):return acb(arb(0,jc.up(e)),arb(0,jc.up(e)))
    def series(key,y):
        data=fields['horizon'][key];c=allc[key];R=arb(data['R']);N=data['N'];cmax=arb(data['Cmax']);ratio=jc.az(y)/R
        if not ratio<1:raise ArithmeticError('arc outside Frobenius majorant disk')
        val=polynomial(c,y);der=polynomial([j*v for j,v in enumerate(c) if j],y)
        en=jc.up(cmax*ratio**(N+1)/(1-ratio));ed=jc.up(cmax/R*ratio**N*((N+1)-N*ratio)/(1-ratio)**2)
        return val+zeroball(en),der+zeroball(ed)
    R=arb(1)/8;M=arb(0);pi=arb.pi();half=pi/arcs
    for k in range(arcs):
        theta=2*pi*(2*k+1)/(2*arcs)
        y=acb(arb(R*theta.cos(),jc.up(R*half)),arb(R*theta.sin(),jc.up(R*half)))
        ra=2+y;va,dna=series('a',y);vb,dnb=series('b',y);vs,_=series('s',y)
        src=source_eee(cf,va,dna-I*a*ra/y*va,vb,dnb-I*b*ra/y*vb,ra)
        bound=prefactor*vs*ra*(src/y)*(-2*I*s*y).exp()
        if not bound.is_finite():raise ArithmeticError('nonfinite horizon source arc enclosure')
        M=max(M,jc.az(bound))
    beta=4*s.imag.lower();den=terms+1+beta
    if not den>0:raise ArithmeticError('nonintegrable horizon remainder exponent')
    remainder=jc.up(M/R**terms*eps**(terms+1+beta)/((1-eps/R)*den))
    enclosure=value+zeroball(remainder)
    result=dict(status='CERTIFIED_HORIZON_TAIL' if verified else 'CONDITIONAL_ON_UNPROVED_EXACT_HORIZON_IDENTITY',integral=str(enclosure),modulus_upper=str(jc.az(enclosure)),epsilon=str(eps),q_box=fields['q_box'],fields_path=str(fields_path),fields_sha256=hashlib.sha256(Path(fields_path).read_bytes()).hexdigest(),terms=terms,arcs=arcs,cauchy_radius=str(R),cauchy_boundary_bound=str(M),cauchy_remainder=str(remainder),formal_source_precision=S.precision,formal_integrand_precision=A.precision,exact_identity_artifact=str(identity_path),source_sha256=source_sha256(),scope='Horizon omitted interval only; infinity tail remains separate.',elapsed=time.time()-started)
    if out:Path(out).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True);return result

def certify_nonzero_overlap(out='data/raw/p3/v9/overlap_nonzero_certificate.json'):
    """Combine independently bounded finite, horizon and infinity contours."""
    from flint import arb,ctx
    ctx.prec=384
    raw=ROOT/'data/raw/p3/v9'
    paths=[raw/'overlap_finite_T80.json',raw/'overlap_horizon_tail.json',raw/'infinity_tail_certificate.json']
    finite,horizon,infinity=[json.loads(p.read_text()) for p in paths]
    required=('CERTIFIED_FINITE_CONTOUR_ONLY','CERTIFIED_HORIZON_TAIL','CERTIFIED_ABSOLUTE_INFINITY_TAIL_BOUND')
    for record,status in zip((finite,horizon,infinity),required):
        if record.get('status')!=status or record.get('source_sha256')!=source_sha256():
            raise ArithmeticError('uncertified or mismatched source artifact')
    if arb(finite['horizon_cutoff'])!=arb(horizon['epsilon']):
        raise ArithmeticError('horizon cutoff mismatch')
    if arb(finite['T'])!=arb(infinity['T']):raise ArithmeticError('infinity cutoff mismatch')
    fields_path=raw/'overlap_finite_T80_fields.json'
    fields=json.loads(fields_path.read_text())
    preparation=json.loads((raw/'tail_bound_preparation.json').read_text())
    if (fields['q_center']!=finite['q_center'] or fields['q_box']!=finite['q_box']
            or preparation['q_box']!=finite['q_box'] or horizon['q_box']!=finite['q_box']
            or horizon['fields_sha256']!=hashlib.sha256(fields_path.read_bytes()).hexdigest()):
        raise ArithmeticError('different pole or field proof inputs')
    center=parse_acb_ball(finite['finite_integral'])+parse_acb_ball(horizon['integral'])
    radius=arb(infinity['bound']).upper()
    lower=(abs(center).lower()-radius).lower()
    if not lower>arb('.54'):raise ArithmeticError('nonzero overlap inequality failed')
    result=dict(status='CERTIFIED_NONZERO_ACTUAL_EEE_OVERLAP',channel=[2,2,4],magnetic_labels=[2,2,4],a='1/4',b='q4-1/4',pole='unique simple zero in jost_certificate_final.json',q_box=finite['q_box'],corrected_finite_center=str(center),infinity_disk_radius=str(radius),full_modulus_lower=str(lower),conservative_claim='|Iplus(1/4,q4)| > 0.54',source_sha256=source_sha256(),dependencies=[str(p.relative_to(ROOT)) for p in paths],normalization='Unit horizon parents, unit outgoing target Jost. Source is full pinned exchange-summed EEE kernel, projection sign +1, distinct-parent symmetry factor1.',scope='A nonzero selected-q4 actual EEE source overlap; no global mode ordering claim.')
    Path(out).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True);return result

if __name__=='__main__':main()
