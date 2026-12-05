"""Validated real-source integral refinements, no off-pole QNM identity.

The mathematical reductions are proved in
theory/phase5/REAL_PACKET_KERNEL_CERTIFICATION.md. Each endpoint remains
separate until a complete physical kernel is assembled and certified.
"""
import hashlib,json,math,time
from pathlib import Path
from flint import arb,acb,ctx
import p3_v9_jost_certificate as j
from p3_v9_overlap import polynomial,BallLaurent
from p3_v9_source import coefficients_eee,source_eee,source_sha256
import p5_certified_real_kernel as old

ROOT=Path(__file__).resolve().parents[1]
I=acb(0,1)


def zero(e):return acb(arb(0,j.up(e)),arb(0,j.up(e)))


def signed_moments(tau,radius,maximum):
    """Certified gamma seed and exact recurrence; every real sign retained."""
    tau=arb(tau);R=arb(radius)
    if not R>0 or maximum<2:raise ValueError('positive radius and degree>=2 required')
    if tau.is_zero():return {n:acb(R**(1-n)/(n-1)) for n in range(2,maximum+1)}
    if tau.contains(0):return {n:zero((R**(1-n)/(n-1)).upper()) for n in range(2,maximum+1)}
    z=-I*tau;nu=-1+2*I*tau
    result={2:(-2*I*tau*arb(2).log()).exp()*z**(-nu)*(z*R).gamma_upper(nu)}
    E=(I*tau*R+2*I*tau*(R/2).log()).exp()
    for n in range(2,maximum):result[n+1]=(E*R**(-n)+I*tau*result[n])/(n-2*I*tau)
    if any(not x.is_finite() for x in result.values()):raise ArithmeticError('nonfinite signed infinity moment')
    return result


def horizon_data(freqs,ells=(2,2,4),order=160):
    data=[]
    for w,l in zip(freqs,ells):
        _,m=old.horizon_state(w,l,order,include_coefficients=True)
        data.append(m)
    return data


def horizon_initial(meta,eps):
    c=meta['coefficients'];N=meta['order'];R=arb(meta['cauchy_radius']);C=arb(meta['Cmax']);eps=arb(eps)
    ratio=eps/R
    if not 0<ratio<1:raise ValueError('horizon endpoint outside certified disk')
    en=j.up(C*ratio**(N+1)/(1-ratio))
    ed=j.up(C/R*ratio**N*((N+1)-N*ratio)/(1-ratio)**2)
    f=eps/(2+eps)
    return [polynomial(c,eps)+zero(en),f*polynomial([k*v for k,v in enumerate(c) if k],eps)+zero(f*ed)]


def _coefficients(y,r,w,ell,order):
    L=arb((ell-1)*(ell+2))/2
    aa=[2*(-1)**k/(r-2)**(k+1)+(1 if k==0 else 0) for k in range(order)]
    uu=[2*L**(k+2)*(2*L+3)*(-1)**k*(k+1)/(3*(L*r+3)**(k+2))
        +2*L*(-1)**k*(k+1)/(3*r**(k+2))+(-1)**k*(k+1)*(k+2)/r**(k+3) for k in range(order)]
    a=[[y[0]],[y[1]]]
    for n in range(order):
        a[0].append(sum((aa[k]*a[1][n-k] for k in range(n+1)),acb(0))/(n+1))
        a[1].append(sum((uu[k]*a[0][n-k]+2*I*w*aa[k]*a[1][n-k] for k in range(n+1)),acb(0))/(n+1))
    return a,uu[0]


def finite_gauss(freqs,end=80,epsilon='0.0078125',max_step='0.125',order=60,gauss=16,horizon_order=160):
    started=time.monotonic();ells=[2,2,4];ms=[2,2,-4];eps=arb(epsilon)
    data=horizon_data(freqs,ells,horizon_order)
    states=[horizon_initial(m,eps) for m in data]
    errors=[j.up(j.rounding(y[0])+3*j.rounding(y[1])) for y in states]
    states=[[j.mid(v) for v in y] for y in states]
    cfs=[]
    for target in range(3):
        left,right=[k for k in range(3) if k!=target]
        cfs.append(coefficients_eee(ells[left],ells[right],ells[target],ms[left],ms[right],freqs[left],freqs[right],backend='acb'))
    nodes=[arb.legendre_p_root(gauss,k,weight=True) for k in range(gauss)]
    r=2+eps;endpoint=arb(end);total=[acb(0)]*3;remainders=[arb(0)]*3;panels=0
    while r<endpoint:
        R=min(arb(1),(r-2)/2,r/2);h=min(arb(max_step),R/8,endpoint-r)
        fields=[];next_states=[];next_errors=[]
        for w,ell,y,E in zip(freqs,ells,states,errors):
            L=arb((ell-1)*(ell+2))/2;a,U0=_coefficients(y,r,w,ell,order)
            am=1+2/(r-2-R)
            um=2*L**2*(2*L+3)/(3*(L*r+3-L*R)**2)+2*L/(3*(r-R)**2)+2/(r-R)**3
            M=j.up(max(3*um,am/3+2*j.az(w)*am));Y=j.norm(y)
            fields.append((a,E,M,Y))
            rem=j.up((M*R).exp()*Y*(h/R)**(order+1)/(1-h/R))
            lognorm=j.up(max(3*U0,(1+2/(r-2))/3))
            nxt=[polynomial(c,h) for c in a]
            next_errors.append(j.up((h*lognorm).exp()*E+rem+j.rounding(nxt[0])+3*j.rounding(nxt[1])))
            next_states.append([j.mid(v) for v in nxt])

        def dense(k,dr,sharp=False):
            a,E,M,Y=fields[k];dist=j.az(dr)
            if not dist<R:raise ArithmeticError('dense field outside certified Taylor disk')
            rem=j.up((M*R).exp()*Y*(dist/R)**(order+1)/(1-dist/R))
            error=j.up((M*dist).exp()*E+rem)
            if sharp:a=[[v.conjugate() for v in row] for row in a]
            return [polynomial(row,dr)+zero(error/(1 if z==0 else 3)) for z,row in enumerate(a)]

        def integrands(dr):
            rr=r+dr;f=1-2/rr;x=rr+2*(rr/2-1).log()
            fs=[dense(k,dr) for k in range(3)];values=[]
            for target in range(3):
                left,right=[k for k in range(3) if k!=target]
                nl,pl=fs[left];nr,pr=fs[right]
                source=source_eee(cfs[target],nl,(pl-I*freqs[left]*nl)/f,nr,(pr-I*freqs[right]*nr)/f,rr)
                nt=dense(target,dr,sharp=True)[0]
                values.append(nt*source*(2*I*freqs[target]*x).exp()/f)
            if any(not z.is_finite() for z in values):raise ArithmeticError('nonfinite physical Gauss integrand')
            return values

        disk_radius=R/4
        disk=acb(arb(h/2,disk_radius),arb(0,disk_radius))
        bounds=list(map(j.az,integrands(disk)))
        for node,weight in nodes:
            values=integrands(acb(h*(1+node)/2))
            for k in range(3):total[k]+=h*weight*values[k]/2
        for k in range(3):
            e=j.up(2*h*bounds[k]*(h/(2*disk_radius))**(2*gauss)/(1-h/(2*disk_radius)))
            total[k]+=zero(e);remainders[k]+=e
        states=next_states;errors=next_errors;r+=h;panels+=1
        if panels%128==0:print(json.dumps(dict(stage='finite_gauss',r=str(r),panels=panels,elapsed=time.monotonic()-started)),flush=True)
    return total,dict(method='Cauchy-Gauss with validated dense canonical fields',panels=panels,gauss_order=gauss,
        epsilon=str(eps),end=str(endpoint),quadrature_remainder_bounds=list(map(str,remainders)),
        final_weighted_field_errors=list(map(str,errors)),elapsed_seconds=time.monotonic()-started,
        scope='Finite radial overlap only. Every endpoint and physical normalization remains separate.')


def integrated_horizon(freqs,epsilon='0.0078125',terms=24,arcs=64,horizon_order=160):
    started=time.monotonic();ells=[2,2,4];ms=[2,2,-4];eps=arb(epsilon);R=arb(3)/16
    metas=horizon_data(freqs,ells,horizon_order);coeff=[m['coefficients'] for m in metas]
    identities=ROOT/'theory/research_v9/SOURCE_HORIZON_IDENTITIES.jsonl'
    records=[json.loads(line) for line in identities.read_text().splitlines()]
    class Jet(BallLaurent):CAP=terms+24
    Y=Jet({1:1});r=2+Y
    jets=[Jet(dict(enumerate(c)),len(c)) for c in coeff]
    sharp=[Jet({k:v.conjugate() for k,v in enumerate(c)},len(c)) for c in coeff]
    derivatives=[Jet({k-1:k*v for k,v in enumerate(c) if k},len(c)-1) for c in coeff]
    total=[];meta=[]
    for target in range(3):
        left,right=[k for k in range(3) if k!=target];angles=[ells[left],ells[right],ells[target]]
        if not any(a['angles']==angles and a.get('status')=='EXACT_RATIONAL_IDENTITY_VERIFIED'
                   and a['source_sha256']==source_sha256() and not a['forbidden_coefficients'] for a in records):
            raise ArithmeticError('missing actual complete-source O(y) identity')
        cf=coefficients_eee(*angles,ms[left],ms[right],freqs[left],freqs[right],backend='acb')
        S=Jet.cast(source_eee(cf,jets[left],derivatives[left]-I*freqs[left]*r/Y*jets[left],
                            jets[right],derivatives[right]-I*freqs[right]*r/Y*jets[right],r))
        if any(not v.contains(0) for k,v in S.terms.items() if k<1):raise ArithmeticError('source contradicts exact horizon identity')
        S=Jet({k:v for k,v in S.terms.items() if k>=1},S.precision)
        expc=[acb(1)]
        for n in range(1,Jet.CAP):expc.append(expc[-1]*2*I*freqs[target]/n)
        F=r*sharp[target]*(S/Y)*Jet(dict(enumerate(expc)),len(expc))
        if F.precision<terms:raise ArithmeticError('insufficient tracked horizon series precision')
        const=(4*I*freqs[target]-4*I*freqs[target]*arb(2).log()).exp()
        value=acb(0)
        for n in range(terms):
            exponent=n+1+4*I*freqs[target]
            value+=const*F.terms.get(n,acb(0))*acb(eps)**exponent/exponent

        def series(k,y,is_sharp=False):
            c=coeff[k];C=arb(metas[k]['Cmax']);radius=arb(metas[k]['cauchy_radius']);ratio=j.az(y)/radius
            if not ratio<1:raise ArithmeticError('horizon Cauchy circle leaves Frobenius disk')
            en=j.up(C*ratio**(horizon_order+1)/(1-ratio))
            ed=j.up(C/radius*ratio**horizon_order*((horizon_order+1)-horizon_order*ratio)/(1-ratio)**2)
            if is_sharp:c=[v.conjugate() for v in c]
            return polynomial(c,y)+zero(en),polynomial([k*v for k,v in enumerate(c) if k],y)+zero(ed)

        M=arb(0)
        for k in range(arcs):
            theta=2*arb.pi()*(2*k+1)/(2*arcs)
            theta=arb(theta.mid(),j.up(theta.rad()+arb.pi()/arcs))
            y=R*(I*theta).exp();rr=2+y
            nl,dl=series(left,y);nr,dr=series(right,y);nt,_=series(target,y,True)
            source=source_eee(cf,nl,dl-I*freqs[left]*rr/y*nl,nr,dr-I*freqs[right]*rr/y*nr,rr)
            bound=rr*nt*(source/y)*(2*I*freqs[target]*y).exp()
            if not bound.is_finite():raise ArithmeticError('nonfinite full horizon Cauchy integrand')
            M=max(M,j.az(bound))
        rem=j.up(M*eps*(eps/R)**terms/((terms+1)*(1-eps/R)))
        total.append(value+zero(rem))
        meta.append(dict(target_index=target,terms=terms,epsilon=str(eps),cauchy_radius=str(R),
            cauchy_bound=str(M),absolute_remainder=str(rem),integral=str(total[-1]),
            identity_sha256=hashlib.sha256(identities.read_bytes()).hexdigest(),elapsed_seconds=time.monotonic()-started))
    return total,meta
