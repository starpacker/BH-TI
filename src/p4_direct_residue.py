"""Independent DOP853 full-source direct gravitational residue development path.

No cyclic kernel or thermodynamic target identity is used. Field integration,
quadrature and physical extraction are independently assembled; only the full
published Einstein source and approved q location are shared physical inputs.
All DOP853 and finite-tail uncertainties are EMPIRICAL, not interval bounds.
"""
import argparse,json,time,math,hashlib,resource,sys
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from p3_v9_source import coefficients_eee,source_eee,source_sha256
from p4_physical import require_development_a
ROOT=Path(__file__).resolve().parents[1]


def potential_u(r,ell):
    L=(ell-1)*(ell+2)/2
    return 2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r*r)+2/r**3


def _add(a,b):
    c=[0]*max(len(a),len(b))
    for k,x in enumerate(a):c[k]+=x
    for k,x in enumerate(b):c[k]+=x
    return c


def _mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for k,x in enumerate(a):
        for j,y in enumerate(b):c[k+j]+=x*y
    return c


def horizon_coefficients(z,ell,N=64):
    L=mp.mpf((ell-1)*(ell+2))/2;r=[mp.mpf(2),mp.mpf(1)];r2=_mul(r,r);r3=_mul(r2,r)
    den=_mul([2*L+3,L],[2*L+3,L]);A=_mul([0,1],_mul(r2,den))
    B=_mul(_add([4,2],[-2j*z*x for x in r3]),den)
    C=_add([-2*L**2*(L+1)*x for x in r3],_add([-6*L**2*x for x in r2],[-36*L-18,-18*L]))
    c=[mp.mpc(1)]
    for n in range(1,N+1):
        value=sum(A[k]*(n+1-k)*(n-k)*c[n+1-k] for k in range(2,len(A)) if n+1-k>=0)
        value+=sum(B[k]*(n-k)*c[n-k] for k in range(1,len(B)) if n-k>=0)
        value+=sum(C[k]*c[n-1-k] for k in range(len(C)) if n-1-k>=0)
        c.append(-value/(4*(2*L+3)**2*n*(n-4j*z)))
    return c


def outgoing_coefficients(z,ell,N):
    L=mp.mpf((ell-1)*(ell+2))/2
    U=[mp.mpc(0)]*(N+2)
    for k in range(N):U[k+2]=2*(2*L+3)/3*(-1)**k*(k+1)*(3/L)**k
    U[2]+=2*L/3;U[3]+=2;c=[mp.mpc(1)]
    for n in range(1,N+1):
        v=sum(U[k]*c[n+1-k] for k in range(2,n+2))
        c.append((n*(n-1)*c[n-1]-(2*n*(n-2)*c[n-2] if n>=2 else 0)-v)/(2j*z*n))
    return c


def poly(c,u):
    total=c[-1]
    for x in reversed(c[:-1]):total=total*u+x
    return total


def asymptotic_state(c,r):
    w=1/r;f=1-2/r
    return [poly(c,w),f*sum(-k*v*w**(k+1) for k,v in enumerate(c) if k)]


class FieldPath:
    def __init__(self,z,ell,sign,r0,r1,y,tol):
        self.r0=complex(r0);d=complex(r1)-self.r0;length=abs(d);self.direction=d/length
        z=complex(z)
        def rhs(t,state):
            r=self.r0+self.direction*t;f=1-2/r;n,p=state
            return self.direction*np.array([p/f,potential_u(r,ell)*n+sign*2j*z*p/f])
        self.solution=solve_ivp(rhs,(0,length),np.asarray([complex(x) for x in y]),method='DOP853',rtol=tol,atol=tol,dense_output=True)
        if not self.solution.success:raise ArithmeticError(self.solution.message)
        self.final=self.solution.y[:,-1];self.nfev=self.solution.nfev
    def __call__(self,r):
        t=((complex(r)-self.r0)/self.direction).real
        return [mp.mpc(complex(x)) for x in self.solution.sol(t)]


class Horizon:
    def __init__(self,z,ell,tol,scale=1):
        self.c=[mp.mpc(scale)*c for c in horizon_coefficients(z,ell)];self.z=z
        self.path=FieldPath(z,ell,1,mp.mpf(17)/8,3,self.series(mp.mpf(17)/8),tol)
    def series(self,r):
        y=r-2;f=1-2/r
        return [poly(self.c,y),f*poly([k*x for k,x in enumerate(self.c) if k],y)]
    def __call__(self,r):
        return self.series(r) if r<=mp.mpf(17)/8 else self.path(r)


def outgoing(z,ell,T,N,tol):
    top=mp.mpc(3,T);c=outgoing_coefficients(z,ell,N)
    return FieldPath(z,ell,-1,top,3,asymptotic_state(c,top),tol)


def determinant(z,ell,T,N,tol,scale=1):
    h=Horizon(z,ell,tol,scale=scale);o=outgoing(z,ell,T,N,tol)
    n,p=h(mp.mpf(3));m,pm=o(mp.mpf(3))
    return n*pm-p*m+2j*z*n*m,h,o


def integrate(fn,left,right,order,panel):
    nodes,weights=np.polynomial.legendre.leggauss(order)
    left=mp.mpf(left);right=mp.mpf(right);total=mp.mpc(0)
    while left<right:
        end=min(right,left+panel);mid=(end+left)/2;half=(end-left)/2
        total+=half*sum(mp.mpf(float(weight))*fn(mid+half*mp.mpf(float(node))) for node,weight in zip(nodes,weights))
        left=end
    return total


def physical_residue(overlap,aout_q,dprime,ain1,ain2,a,b):
    # Derive directly from master amplitudes and orthonormal STF news,
    # independently of the scalar spin-strain Q normalization pathway.
    g2=mp.sqrt(mp.factorial(4)/(2*mp.factorial(0)))
    g4=mp.sqrt(mp.factorial(6)/(2*mp.factorial(2)))
    parent1=-1j*a*g2*ain1;parent2=-1j*b*g2*ain2
    return (-1j*(a+b)*g4)*(aout_q*overlap/dprime)/(2*parent1*parent2)


def run(spec):
    start=time.time();mp.mp.dps=spec['source_digits'];require_development_a('.25')
    cert=json.loads((ROOT/'data/raw/p3/v9/jost_certificate_final.json').read_text())
    coords=cert['center_binary'];q=mp.mpc(*(mp.mpf(int(c[0]))*mp.mpf(2)**int(c[1]) for c in coords))
    a=mp.mpf('.25');b=q-a;T=spec['tail_start'];N=spec['asymptotic_order'];tol=float(spec['ode_tolerance']);quad=spec['quadrature_order'];panel=mp.mpf(spec['panel'])
    cf=coefficients_eee(2,2,4,2,2,a,b,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j),**spec.get('cfree',{}))
    scales=[mp.mpc(*z) for z in spec.get('homogeneous_scales',[[1,0],[1,0],[1,0]])]
    ha=Horizon(a,2,tol,scale=scales[0]);hb=Horizon(b,2,tol,scale=scales[1]);hq=Horizon(q,4,tol,scale=scales[2]);oq=outgoing(q,4,T,N,tol)
    top=mp.mpc(3,T);na=FieldPath(a,2,1,3,top,ha(mp.mpf(3)),tol);nb=FieldPath(b,2,1,3,top,hb(mp.mpf(3)),tol)
    x3=3+2*mp.log(mp.mpf(1)/2);Aout=mp.exp(-2j*q*x3)*hq(mp.mpf(3))[0]/oq(mp.mpf(3))[0];C=1/Aout
    def horizon_integrand(logy):
        y=mp.exp(logy);r=2+y;f=y/r;n1,p1=ha(r);n2,p2=hb(r);nq,_=hq(r)
        x=r+2*mp.log(y/2)
        return C*nq*source_eee(cf,n1,(p1-1j*a*n1)/f,n2,(p2-1j*b*n2)/f,r)*mp.exp(-2j*q*x)*r
    eps=mp.mpf('1e-8');split=mp.log(mp.mpf(spec['horizon_cutoff']))
    ih=integrate(horizon_integrand,mp.log(eps),split,quad,panel)+integrate(horizon_integrand,split,0,quad,panel)
    # Independent leading analytic EF coefficient; error is estimated, not certified.
    hsmall=horizon_integrand(mp.log(eps))/(1-4j*q)
    hsmall2=horizon_integrand(mp.log(eps/10))/(1-4j*q)
    # Both normalized leading coefficients should agree; retain their discrepancy.
    horizon_leading_consistency=abs(hsmall-(10**(1-4j*q))*hsmall2)
    def vertical(t):
        r=mp.mpc(3,t);f=1-2/r;n1,p1=na(r);n2,p2=nb(r);m,_=oq(r)
        return 1j*m*source_eee(cf,n1,(p1-1j*a*n1)/f,n2,(p2-1j*b*n2)/f,r)/f
    iv=integrate(vertical,0,T,quad,panel)
    # Independently evaluate the complete finite-polynomial source tail by
    # t=T/y quadrature, rather than reading the analytic interval tail result.
    pa=outgoing_coefficients(-a,2,10);pb=outgoing_coefficients(-b,2,10);ps=outgoing_coefficients(q,4,10)
    ga=na(top)[0]/asymptotic_state(pa,top)[0];gb=nb(top)[0]/asymptotic_state(pb,top)[0]
    def transformed_tail(y):
        t=mp.mpf(T)/y;r=mp.mpc(3,t);f=1-2/r
        n1,p1=asymptotic_state(pa,r);n2,p2=asymptotic_state(pb,r);m,_=asymptotic_state(ps,r)
        return ga*gb*1j*m*source_eee(cf,n1,(p1-1j*a*n1)/f,n2,(p2-1j*b*n2)/f,r)/f*T/y**2
    tail=integrate(transformed_tail,0,1,max(quad,32),1)
    overlap=ih+hsmall+iv+tail
    ain=[]
    for z,h in [(a,ha),(b,hb)]:
        o=outgoing(z,2,T,N,tol);n,p=h(mp.mpf(3));m,pm=o(mp.mpf(3))
        ain.append((n*pm-p*m+2j*z*n*m)/(2j*z))
    derivative=[]
    for delta in (mp.mpf('.0001'),mp.mpf('.00003'),mp.mpf('.00001')):
        plus,_,_=determinant(q+delta,4,T,N,tol,scale=scales[2]);minus,_,_=determinant(q-delta,4,T,N,tol,scale=scales[2])
        derivative.append((plus-minus)/(2*delta))
    dprime=derivative[-1];B=physical_residue(overlap,Aout,dprime,ain[0],ain[1],a,b)
    pair=lambda z:[mp.nstr(mp.re(z),45),mp.nstr(mp.im(z),45)]
    result=dict(status='EXECUTED_DIRECT_GR_RESIDUE_ESTIMATED_ERRORS',spec=spec,a='0.25',q=pair(q),
        physical_B_residue=pair(B),full_source_overlap=pair(overlap/(scales[0]*scales[1])),raw_scaled_source_overlap=pair(overlap),homogeneous_scales=[pair(z) for z in scales],finite_horizon=pair(ih),horizon_leading_tail=pair(hsmall),horizon_leading_consistency=mp.nstr(horizon_leading_consistency,20),horizon_leading_start='1e-8',horizon_leading_check='1e-9',
        finite_vertical=pair(iv),infinity_tail=pair(tail),Aout_q=pair(Aout),parent_Ain=[pair(z) for z in ain],
        Dprime=pair(dprime),Dprime_step_variants=[pair(z) for z in derivative],
        phase3_source_sha256=source_sha256(),source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        method='independent DOP853 fields, Gauss-Legendre full-source integration, numerical transformed infinity tail and direct physical master-news factors',
        error_status='estimated numerical uncertainties; interval certificate comparator is separately evaluated, never used as a target input',
        target_identity_used=False,elapsed_seconds=time.time()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        python=sys.version)
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--variant',required=True);p.add_argument('--out',required=True);args=p.parse_args()
    import yaml
    full_config=yaml.safe_load((ROOT/'configs/validation.yaml').read_text());config=full_config['direct_gravitational_residue_v1']
    if args.variant in [s['name'] for s in config['hierarchy']]:spec=next(s for s in config['hierarchy'] if s['name']==args.variant)
    else:
        controls=full_config['direct_gravitational_residue_controls_v1'];control=next(s for s in controls['cases'] if s['name']==args.variant)
        spec=dict(next(s for s in config['hierarchy'] if s['name']==controls['base_variant']));spec.update(control)
    result=run(spec);(ROOT/args.out).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
if __name__=='__main__':main()
