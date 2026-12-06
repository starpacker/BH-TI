"""Eight signed exterior sectors for actual unit-incident canonical fields.

All normalized incoming amplitudes are1; their outgoing amplitudes are the
actually enclosed master reflections Aout/Ain. This is a lossless forward
normalization and keeps every zero-rate and oscillatory sector.
"""
import math,time
from flint import acb,arb
from p3_v9_overlap import BallLaurent,polynomial
from p5_raw_source_matrix import RawSourceMatrix
from p5_frequency_jost_taylor import outgoing_disk,noise
from p5_exact_jost_asymptotic import exact_polynomials,evaluate
from p5_real_integral_refinement import signed_moments
import p3_v9_jost_certificate as j

I=acb(0,1)


def raw_source_integrals(matrix,radius,bins=32):
    """Exact rational real-z interval integration, including z=0 endpoint."""
    R=arb(radius);totals=[arb(0)]*4
    for b in range(bins):
        z=arb(arb(2*b+1)/(2*bins*R),j.up(1/(2*bins*R)))
        for index,(_,coefficients,exponents) in enumerate(matrix.rows):
            if min(coefficients)<2:raise ValueError('unproved raw infinity cancellation')
            value=sum((c*z**(n-2) for n,c in coefficients.items()),acb(0))
            for base,e in zip([1-2*z,2+3*z,3+z],exponents):value/=base**e
            if not value.is_finite():raise ArithmeticError('source real-z tail enclosure failed')
            totals[index]+=j.az(value)/(bins*R)
    return list(map(j.up,totals))


def normalized_tail(freqs,ells,ms,reflections,radius=128,terms=64,arcs=64):
    start=time.monotonic();R=arb(radius);rho=arb(1)/32;ratio=1/(R*rho)
    if not ratio<1:raise ValueError('exterior outside rational source disk')
    class Jet(BallLaurent):CAP=terms+24
    Z=Jet({1:1});vectors=[(1,0),(0,1),(-1,-1)];moments={};results=[];metadata=[]
    for target in range(3):
        left,right=[s for s in range(3) if s!=target];u,v=freqs[left],freqs[right]
        matrix=RawSourceMatrix(tuple(ells[s] for s in [left,right,target]),(ms[left],ms[right]),u,v)
        integrals=raw_source_integrals(matrix,R)
        wavefreqs=[-freqs[target],u,v];wavells=[ells[target],ells[left],ells[right]]
        amplitudes=[(acb(1),reflections[target].conjugate()),(acb(1),reflections[left]),(acb(1),reflections[right])]
        coeffs={};jets={};bounds={};orders={}
        for k,(w,ell) in enumerate(zip(wavefreqs,wavells)):
            for sign in [-1,1]:
                nu=sign*w;c0=nu.real.mid();eta=j.up(max(nu.real.rad(),arb('1e-50'))*arb('1.000001'))
                candidates=[]
                for order in [16,24,32,40]:
                    disk=outgoing_disk(c0,eta,ell,radius,order)
                    candidates.append((disk['error_n'],order,disk))
                _,order,disk=min(candidates,key=lambda item:item[0]);orders[k,sign]=order
                polys,_=exact_polynomials(ell,order);c=[evaluate(p,1/(2*I*nu)) for p in polys]
                coeffs[k,sign]=c;p=Jet(dict(enumerate(c)));dp=Jet({n-1:n*a for n,a in enumerate(c) if n})
                bc=[acb(1)]
                for n in range(1,Jet.CAP):bc.append(bc[-1]*(-2)*(2*I*nu-(n-1))/n)
                phase=Jet(dict(enumerate(bc)),len(bc))
                jets[k,sign]=(phase*p,phase*(I*nu*p/(1-2*Z)-Z**2*dp))
                L=arb((ell-1)*(ell+2))/2
                JV=2*L*(2*L+3)/(3*(L*R+3))+2*L/(3*R)+1/R**2
                N=(JV/abs(nu.real).lower()).exp();D=N*(j.az(nu)+JV)/(1-2/R)
                en=disk['error_n'];ep=disk['error_p'];ed=(ep+j.az(nu)*en)/(1-2/R)
                bounds[k,sign]=dict(actual=[j.up(N),j.up(D)],approx=[j.up(N+en),j.up(D+ed)],error=[en,j.up(ed)])
        total=acb(0);error_total=arb(0);sectors=[]
        for so in [-1,1]:
            for s1 in [-1,1]:
                for s2 in [-1,1]:
                    signs=[so,s1,s2];amplitude=amplitudes[0][so==1]*amplitudes[1][s1==1]*amplitudes[2][s2==1]
                    qo,_=jets[0,so];ql,dl=jets[1,s1];qr,dr=jets[2,s2]
                    F=Jet.cast(qo*matrix.source(ql,dl,qr,dr,1/Z))
                    if F.precision<terms or any(not a.contains(0) for n,a in F.terms.items() if n<2):
                        raise ArithmeticError('source exterior Laurent precision/identity failed')
                    # Gap>=2 is established by exact source polynomials.
                    F=Jet({n:a for n,a in F.terms.items() if n>=2},F.precision)
                    vector=tuple(-so*vectors[target][a]+s1*vectors[left][a]+s2*vectors[right][a] for a in [0,1])
                    tau=vector[0]*freqs[0].real+vector[1]*freqs[1].real
                    if vector not in moments:moments[vector]=signed_moments(tau,R,terms-1)
                    value=sum((F.terms.get(n,acb(0))*moments[vector][n] for n in range(2,terms)),acb(0))
                    def fields(k,sign,z):
                        nu=sign*wavefreqs[k];c=coeffs[k,sign];p=polynomial(c,z)
                        dp=polynomial([n*a for n,a in enumerate(c) if n],z)
                        phase=(2*I*nu*(1-2*z).log()).exp()
                        return phase*p,phase*(I*nu*p/(1-2*z)-z*z*dp)
                    M=arb(0)
                    for arc in range(arcs):
                        theta=2*arb.pi()*(2*arc+1)/(2*arcs);theta=arb(theta.mid(),j.up(theta.rad()+arb.pi()/arcs))
                        z=rho*(I*theta).exp();ot,_=fields(0,so,z);lp,ld=fields(1,s1,z);rp,rd=fields(2,s2,z)
                        actual=ot*matrix.source(lp,ld,rp,rd,1/z)/(z*z)
                        if not actual.is_finite():raise ArithmeticError('nonfinite signed source Cauchy bound')
                        M=max(M,j.az(actual))
                    cauchy=j.up(M*rho**(2-terms)*R**(1-terms)/((terms-1)*(1-ratio)))
                    bo,bl,br=[bounds[k,s] for k,s in enumerate(signs)];residual=arb(0)
                    for integral,(a,b) in zip(integrals,[(0,0),(0,1),(1,0),(1,1)]):
                        residual+=integral*(bo['error'][0]*bl['actual'][a]*br['actual'][b]+
                            bo['approx'][0]*bl['error'][a]*br['actual'][b]+bo['approx'][0]*bl['approx'][a]*br['error'][b])
                    # Every actual reflection has modulus<=1 by REAL flux.
                    # Its interval's larger displayed modulus is not needed
                    # to bound a remainder multiplied by the true amplitude.
                    amp_upper=min(arb(1),j.az(amplitude));error=j.up(amp_upper*(cauchy+residual))
                    total+=amplitude*value;error_total+=error
                    sectors.append(dict(signs=signs,phase_vector=vector,tau=str(tau),
                        value=str(value),amplitude=str(amplitude),positive_remainder=str(error),
                        Jost_orders=[orders[k,s] for k,s in enumerate(signs)]))
        result=total+noise(error_total);results.append(result)
        metadata.append(dict(target=target,radius=radius,terms=terms,sectors=sectors,
            positive_remainder=str(j.up(error_total)),normalized_integral=str(result),elapsed_seconds=time.monotonic()-start))
    return results,metadata
