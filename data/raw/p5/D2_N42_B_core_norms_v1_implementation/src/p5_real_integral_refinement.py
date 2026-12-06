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
    # Never propagate a parameter-radius through the unstable high-degree
    # moment recurrence. Evaluate its point midpoint, then add proved real
    # parameter Lipschitz errors to each degree independently.
    t=arb(tau.mid());delta=tau.rad();z=-I*t;nu=-1+2*I*t
    result={2:(-2*I*t*arb(2).log()).exp()*z**(-nu)*(z*R).gamma_upper(nu)}
    E=(I*t*R+2*I*t*(R/2).log()).exp()
    for n in range(2,maximum):result[n+1]=(E*R**(-n)+I*t*result[n])/(n-2*I*t)
    if not delta.is_zero():
        if not R>=4:raise ValueError('nonpoint moment derivative bound requires R>=4')
        psi=R+2*(R/2).log()
        for n in range(2,maximum+1):
            L=(2*psi/(abs(tau).lower()*R*(R+2)) if n==2 else
               R**(2-n)/(n-2)+2*R**(1-n)*((R/2).log()/(n-1)+1/arb(n-1)**2))
            result[n]+=zero(j.up(delta*L))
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


def propagate_energy(state,left,right,w,ell,sign,order=60):
    """Canonical real-frequency march in the physical oscillator energy norm.

    For h_xx+(w²-V)h=0, the Euclidean norm of (h,h_x/|w|)
    has logarithmic derivative at most V/(2|w|). Thus r propagation
    costs exp(int U/(2|w|) dr), without artificial exp(r/3) growth.
    """
    r=arb(left);end=arb(right);mu=abs(w.real).lower();W=j.az(w)
    if not w.imag.is_zero() or not mu>0 or sign not in (-1,1):raise ValueError('nonzero real canonical frequency required')
    E=j.up(2*j.rounding(state[0])+j.rounding(state[1])/mu)
    y=[j.mid(a) for a in state];count=0
    while r!=end:
        direction=1 if end>r else -1
        R=min(arb(1),(r-2)/2,r/2);h=min(arb(1)/32,R/8,abs(end-r));dr=direction*h
        # _coefficients takes sign via its frequency argument. Its U is
        # unchanged; the physical oscillator frequency remains |w|.
        a,_=_coefficients(y,r,sign*w,ell,order)
        L=arb((ell-1)*(ell+2))/2;am=1+2/(r-2-R)
        um=2*L**2*(2*L+3)/(3*(L*r+3-L*R)**2)+2*L/(3*(r-R)**2)+2/(r-R)**3
        M=j.up(max(3*um,am/3+2*W*am))
        rem=j.up((M*R).exp()*j.norm(y)*(h/R)**(order+1)/(1-h/R))
        lo=min(r,r+dr)
        U=2*L**2*(2*L+3)/(3*(L*lo+3)**2)+2*L/(3*lo**2)+2/lo**3
        nxt=[polynomial(c,dr) for c in a]
        E=j.up((h*U/(2*mu)).exp()*E+(2+1/(3*mu))*rem+2*j.rounding(nxt[0])+j.rounding(nxt[1])/mu)
        y=[j.mid(a) for a in nxt];r+=dr;count+=1
    return [y[0]+zero(E),y[1]+zero(2*W*E)],dict(steps=count,energy_error=str(E),method='physical oscillator energy',order=order)


def certify_linear(freqs,radius=80,order=160):
    records=[];x=arb(3)+2*(arb(3)/2-1).log()
    for w,ell in zip(freqs,[2,2,4]):
        inc,hmeta=old.horizon_state(w,ell,order)
        inc,imeta=propagate_energy(inc,arb(17)/8,3,w,ell,1)
        out,init=old.outgoing_state(w,ell,radius=radius)
        out,ometa=propagate_energy(out,radius,3,w,ell,-1)
        n,p=inc;m,q=out
        Ain=(n*q-p*m+2*I*w*n*m)/(2*I*w)
        Aout=((p-I*w*n)*m.conjugate()-n*(q.conjugate()-I*w*m.conjugate()))/(2*I*w)*(-2*I*w*x).exp()
        flux=abs(Ain)**2-abs(Aout)**2-1
        if Ain.contains(0) or not flux.contains(0):raise ArithmeticError('canonical real scattering normalization unresolved')
        records.append(dict(omega=str(w),ell=ell,Ain=str(Ain),Aout=str(Aout),flux_balance_residual=str(flux),
            incoming_amplitude_excludes_zero=True,outgoing_initialization=init,
            horizon_initialization=hmeta,incoming_propagation=imeta,outgoing_propagation=ometa))
    return records


def finite_gauss(freqs,end=80,epsilon='0.0078125',max_step='0.125',order=60,gauss=16,horizon_order=160,use_combined=True):
    started=time.monotonic();ells=[2,2,4];ms=[2,2,-4];eps=arb(epsilon)
    data=horizon_data(freqs,ells,horizon_order)
    states=[horizon_initial(m,eps) for m in data]
    errors=[j.up(2*j.rounding(y[0])+j.rounding(y[1])/abs(w.real).lower()) for y,w in zip(states,freqs)]
    states=[[j.mid(v) for v in y] for y in states]
    cfs=[]
    for target in range(3):
        left,right=[k for k in range(3) if k!=target]
        if use_combined:
            from p5_raw_source_matrix import RawSourceMatrix
            cfs.append(RawSourceMatrix((ells[left],ells[right],ells[target]),(ms[left],ms[right]),freqs[left],freqs[right]))
        else:cfs.append(coefficients_eee(ells[left],ells[right],ells[target],ms[left],ms[right],freqs[left],freqs[right],backend='acb'))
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
            mu=abs(w.real).lower()
            nxt=[polynomial(c,h) for c in a]
            next_errors.append(j.up((h*U0/(2*mu)).exp()*E+(2+1/(3*mu))*rem+2*j.rounding(nxt[0])+j.rounding(nxt[1])/mu))
            next_states.append([j.mid(v) for v in nxt])

        def dense(k,dr,sharp=False):
            a,E,M,Y=fields[k];dist=j.az(dr)
            if not dist<R:raise ArithmeticError('dense field outside certified Taylor disk')
            rem=j.up((M*R).exp()*Y*(dist/R)**(order+1)/(1-dist/R))
            initial_weighted=(1+6*j.az(freqs[k]))*E
            error=j.up((M*dist).exp()*initial_weighted+rem)
            if sharp:a=[[v.conjugate() for v in row] for row in a]
            return [polynomial(row,dr)+zero(error/(1 if z==0 else 3)) for z,row in enumerate(a)]

        def integrands(dr):
            rr=r+dr;f=1-2/rr;x=rr+2*(rr/2-1).log()
            fs=[dense(k,dr) for k in range(3)];values=[]
            for target in range(3):
                left,right=[k for k in range(3) if k!=target]
                nl,pl=fs[left];nr,pr=fs[right]
                dl=(pl-I*freqs[left]*nl)/f;dright=(pr-I*freqs[right]*nr)/f
                source=(cfs[target].source(nl,dl,nr,dright,rr) if use_combined else source_eee(cfs[target],nl,dl,nr,dright,rr)/f)
                nt=dense(target,dr,sharp=True)[0]
                values.append(nt*source*(2*I*freqs[target]*x).exp())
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
        final_oscillator_energy_errors=list(map(str,errors)),source_evaluator='exact combined raw S/f matrices' if use_combined else 'literal full SourceEEE/f',elapsed_seconds=time.monotonic()-started,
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


def _asymptotic_coefficients(w,ell,order=40):
    """Finite outgoing residual approximant; convergence is NOT assumed."""
    L=arb((ell-1)*(ell+2))/2;U=[acb(0)]*(order+2)
    for k in range(order):U[k+2]=2*(2*L+3)/3*(-1)**k*(k+1)*(3/L)**k
    U[2]+=2*L/3;U[3]+=2;a=[acb(1)]
    for n in range(1,order+1):
        v=sum((U[k]*a[n+1-k] for k in range(2,n+2)),acb(0))
        a.append((n*(n-1)*a[n-1]-(2*n*(n-2)*a[n-2] if n>=2 else 0)-v)/(2*I*w*n))
    return a


def signed_exterior(freqs,linear=None,radius=80,terms=64,arcs=64,asymptotic_order=40,use_combined=True):
    """All8signed real-ray sectors, actual source and uniform Jost residuals.

    Each analytic source/amplitude approximant is integrated by signed
    moments; both its Cauchy remainder and its true-Jost residual are charged.
    Linear amplitudes may only be reused from the exact same frequency box.
    """
    from p3_v9_overlap import parse_acb_ball
    started=time.monotonic();ells=[2,2,4];ms=[2,2,-4];R=arb(radius)
    if linear is None:
        path=ROOT/'data/raw/p5/D2_certified_kernel/attempt4/certificate.json'
        record=json.loads(path.read_text());linear=record['outgoing_linear']
        if record['exact_center']!=['0.23','0.41','-0.64'] or not arb(record['parameter_radius']).contains(arb('1e-30')):
            raise ValueError('wrong declared physical rectangle for reused linear data')
        executed=path.parent/'executed_source.py'
        if hashlib.sha256(executed.read_bytes()).hexdigest()!=record['implementation_sha256']:
            raise ValueError('reused linear executed source archive changed')
        for name,digest in record['dependency_sha256'].items():
            if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=digest:raise ValueError('reused linear dependency changed')
        expected=[acb(arb('.23',arb('1e-30'))),acb(arb('.41',arb('1e-30')))]
        expected.append(-(expected[0]+expected[1]))
        if any(w!=e for w,e in zip(freqs,expected)):raise ValueError('reuse requires the identical declared real parameter rectangle')
        if record['source_sha256']!=source_sha256():raise ValueError('linear/source pin differs')
    for w,rec in zip(freqs,linear):
        # Displayed balls are parsed outward. More importantly, these recorded
        # canonical fields certify the declared real .23/.41 radius1e-30 box;
        # require identical midpoint inputs/domain before any reuse.
        if not parse_acb_ball(rec['omega']).contains(w):raise ValueError('reused linear frequency domain does not contain requested box')
    class Jet(BallLaurent):CAP=terms+24
    Z=Jet({1:1});rho=arb(1)/32;ratio=1/(R*rho)
    if not ratio<1:raise ValueError('exterior outside source Laurent convergence disk')
    V=[(1,0),(0,1),(-1,-1)];moment_cache={};results=[];metadata=[]
    for target in range(3):
        left,right=[k for k in range(3) if k!=target];u,v=freqs[left],freqs[right];outw=u+v
        if use_combined:
            from p5_raw_source_matrix import RawSourceMatrix
            cf=RawSourceMatrix((ells[left],ells[right],ells[target]),(ms[left],ms[right]),u,v)
            bounds=[arb(0)]*4
            for arc in range(arcs):
                theta=2*arb.pi()*(2*arc+1)/(2*arcs)
                theta=arb(theta.mid(),j.up(theta.rad()+arb.pi()/arcs));zz=rho*(I*theta).exp()
                for k,entry in enumerate(cf.entries_z(zz)):
                    bounds[k]=max(bounds[k],j.az(entry/(zz*zz)))
            matrix=dict(status='EXACT_SOURCE_OVER_F_MATRIX_CAUCHY_TAIL',
                entries=[dict(source_absolute_integral_bound=str(j.up(M/R)),cauchy_scaled_modulus=str(M)) for M in bounds],
                matrix_data_sha256=hashlib.sha256(cf.path.read_bytes()).hexdigest(),
                proof='Exported exact polynomials have radial degree gap>=2; max principle for M(z)/z² and integral1/r².')
        else:
            cf=coefficients_eee(ells[left],ells[right],ells[target],ms[left],ms[right],u,v,backend='acb')
            _,matrix=old.source_matrix_tail_bound((ells[left],ells[right],ells[target]),(ms[left],ms[right]),u,v,exterior=radius)
        raw_integrals=[arb(e['source_absolute_integral_bound']) for e in matrix['entries']]
        wave_freqs=[outw,u,v];wave_ells=[ells[target],ells[left],ells[right]]
        at=linear[target];al=linear[left];ar=linear[right]
        amplitudes=[(parse_acb_ball(at['Ain']).conjugate(),parse_acb_ball(at['Aout']).conjugate()),
                    (parse_acb_ball(al['Ain']),parse_acb_ball(al['Aout'])),
                    (parse_acb_ball(ar['Ain']),parse_acb_ball(ar['Aout']))]
        polynomials={};jets={};bounds={}
        for k,(w,ell) in enumerate(zip(wave_freqs,wave_ells)):
            for sign in [-1,1]:
                nu=sign*w;c=_asymptotic_coefficients(nu,ell,asymptotic_order)
                polynomials[k,sign]=c
                p=Jet(dict(enumerate(c)))
                dp=Jet({n-1:n*a for n,a in enumerate(c) if n})
                bc=[acb(1)]
                for n in range(1,Jet.CAP):bc.append(bc[-1]*(-2)*(2*I*nu-(n-1))/n)
                phase=Jet(dict(enumerate(bc)),len(bc))
                jets[k,sign]=(phase*p,phase*(I*nu*p/(1-2*Z)-Z**2*dp))
                _,init=old.outgoing_state(nu,ell,radius=radius,order=asymptotic_order)
                em=arb(init['remainder_m']);ep=arb(init['remainder_p']);JV=arb(init['potential_integral_bound'])
                N=(JV/abs(nu.real).lower()).exp();D=N*(j.az(nu)+JV)/(1-2/R)
                ed=(ep+j.az(nu)*em)/(1-2/R)
                bounds[k,sign]=dict(actual=[j.up(N),j.up(D)],approx=[j.up(N+em),j.up(D+ed)],error=[em,j.up(ed)])
        total=acb(0);absolute_error=arb(0);sectors=[]
        for so in [-1,1]:
            for s1 in [-1,1]:
                for s2 in [-1,1]:
                    signs=[so,s1,s2]
                    coeff=amplitudes[0][int(so==1)]*amplitudes[1][int(s1==1)]*amplitudes[2][int(s2==1)]
                    qo,_=jets[0,so];ql,dl=jets[1,s1];qr,dr=jets[2,s2]
                    F=Jet.cast(qo*cf.source(ql,dl,qr,dr,1/Z) if use_combined else qo*source_eee(cf,ql,dl,qr,dr,1/Z)/(1-2*Z))
                    if F.precision<terms:raise ArithmeticError('insufficient exterior Laurent precision')
                    if any(not a.contains(0) for n,a in F.terms.items() if n<2):raise ArithmeticError('source violates pinned raw O(r^-2) identity')
                    # All forbidden terms vanish by the separately proved raw
                    # source matrix identity, not by their observed smallness.
                    F=Jet({n:a for n,a in F.terms.items() if n>=2},F.precision)
                    vector=tuple(-so*V[target][k]+s1*V[left][k]+s2*V[right][k] for k in [0,1])
                    tau=vector[0]*freqs[0].real+vector[1]*freqs[1].real
                    if vector not in moment_cache:moment_cache[vector]=signed_moments(tau,R,terms-1)
                    value=sum((F.terms.get(n,acb(0))*moment_cache[vector][n] for n in range(2,terms)),acb(0))

                    def fields(k,sign,z):
                        nu=sign*wave_freqs[k];c=polynomials[k,sign]
                        p=polynomial(c,z);dp=polynomial([n*a for n,a in enumerate(c) if n],z)
                        phase=(2*I*nu*(1-2*z).log()).exp()
                        return phase*p,phase*(I*nu*p/(1-2*z)-z*z*dp)

                    M=arb(0)
                    for arc in range(arcs):
                        theta=2*arb.pi()*(2*arc+1)/(2*arcs)
                        theta=arb(theta.mid(),j.up(theta.rad()+arb.pi()/arcs));z=rho*(I*theta).exp()
                        ot,_=fields(0,so,z);lp,ld=fields(1,s1,z);rp,rd=fields(2,s2,z)
                        val=(ot*cf.source(lp,ld,rp,rd,1/z)/(z*z) if use_combined else ot*source_eee(cf,lp,ld,rp,rd,1/z)/((1-2*z)*z*z))
                        if not val.is_finite():raise ArithmeticError('nonfinite sector Cauchy enclosure')
                        M=max(M,j.az(val))
                    cauchy=j.up(M*rho**(2-terms)*R**(1-terms)/((terms-1)*(1-ratio)))
                    bo,bl,br=[bounds[k,s] for k,s in enumerate(signs)]
                    residual=arb(0)
                    for entry,(a,b) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
                        error=(bo['error'][0]*bl['actual'][a]*br['actual'][b]
                               +bo['approx'][0]*bl['error'][a]*br['actual'][b]
                               +bo['approx'][0]*bl['approx'][a]*br['error'][b])
                        residual+=raw_integrals[entry]*error/(1-2/R)
                    error=j.up(j.az(coeff)*(cauchy+residual))
                    total+=coeff*value;absolute_error+=error
                    sectors.append(dict(signs=signs,phase_vector=vector,tau=str(tau),
                        amplitude=str(coeff),integral_approximant=str(value),
                        cauchy_bound=str(M),cauchy_integral_remainder=str(cauchy),
                        uniform_Jost_residual_integral=str(j.up(residual)),weighted_absolute_error=str(error)))
        results.append(total+zero(absolute_error))
        metadata.append(dict(target_index=target,terms=terms,radius=radius,source_matrix=matrix,
            sectors=sectors,total_positive_error=str(j.up(absolute_error)),integral=str(results[-1]),elapsed_seconds=time.monotonic()-started))
    return results,metadata
