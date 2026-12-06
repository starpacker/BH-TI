"""Full signed infinity integrals with correlated frequency Taylor models."""
import time
from flint import acb,arb
from p5_frequency_taylor_model import TM
from p5_taylor_laurent import TaylorLaurent
from p5_raw_source_matrix import RawSourceMatrix
from p5_exact_jost_asymptotic import exact_polynomials,evaluate
from p5_frequency_jost_taylor import outgoing_disk
from p5_moment_taylor_models import moment_models
from p5_normalized_signed_tail import raw_source_integrals
from p3_v9_overlap import polynomial
import p3_v9_jost_certificate as j

I=acb(0,1)


def real_frequency_box(model):
    if not model.affine() or any(not c.imag.is_zero() for c in model.poly):raise ValueError('real affine physical frequency required')
    c=model.poly[0].real.mid();radius=model.poly[0].real.rad()
    radius+=sum((j.az(a) for k,a in enumerate(model.poly) if k),arb(0))
    return acb(arb(c,j.up(radius)))


def tail_taylor(freqs,ells,ms,reflections,radius=128,terms=16,arcs=32,order=8,targets=(0,1,2)):
    started=time.monotonic();R=arb(radius);rho=arb(1)/32;ratio=1/(R*rho)
    if not ratio<1:raise ValueError('invalid source Laurent disk')
    class Jet(TaylorLaurent):CAP=terms+8
    Z=Jet({1:1});vectors=[(1,0),(0,1),(-1,-1)];fs=[real_frequency_box(w) for w in freqs]
    moment_cache={};results=[];metadata=[]
    for target in targets:
        left,right=[s for s in range(3) if s!=target]
        angles=tuple(ells[s] for s in [left,right,target]);magnetic=(ms[left],ms[right])
        matrix=RawSourceMatrix(angles,magnetic,freqs[left],freqs[right],convert=TM)
        scalar_matrix=RawSourceMatrix(angles,magnetic,fs[left],fs[right])
        integrals=raw_source_integrals(scalar_matrix,R)
        entries=matrix.entries_z(Z)
        f=1-2*Z
        # Clear the physical raw radial derivative denominators once.
        scaled_entries=[entry/f**(a+b) for ((a,b),_,_),entry in zip(matrix.rows,entries)]
        wavefreqs=[-freqs[target],freqs[left],freqs[right]];scalarfreqs=[-fs[target],fs[left],fs[right]]
        wavells=[ells[target],ells[left],ells[right]]
        amplitudes=[(TM(1),reflections[target].conjugate()),(TM(1),reflections[left]),(TM(1),reflections[right])]
        jets={};scalar_coefficients={};bounds={}
        for k,(w,sw,ell) in enumerate(zip(wavefreqs,scalarfreqs,wavells)):
            polys,_=exact_polynomials(ell,order)
            for sign in [-1,1]:
                nu=sign*w;sn=sign*sw;Y=1/(2*I*nu);c=[evaluate(p,Y) for p in polys]
                p=Jet(dict(enumerate(c)));dp=Jet({n-1:n*a for n,a in enumerate(c) if n})
                jets[k,sign]=(p,I*nu*p-(1-2*Z)*Z**2*dp)
                scalar_coefficients[k,sign]=[evaluate(p,1/(2*I*sn)) for p in polys]
                eta=j.up(max(sn.real.rad(),arb('1e-50'))*arb('1.000001'))
                disk=outgoing_disk(sn.real.mid(),eta,ell,radius,order)
                L=arb((ell-1)*(ell+2))/2
                JV=2*L*(2*L+3)/(3*(L*R+3))+2*L/(3*R)+1/R**2
                N=(JV/sn.real.abs_lower()).exp();D=N*(j.az(sn)+JV)/(1-2/R)
                en=disk['error_n'];ed=(disk['error_p']+j.az(sn)*en)/(1-2/R)
                bounds[k,sign]=dict(actual=[j.up(N),j.up(D)],approx=[j.up(N+en),j.up(D+ed)],error=[en,j.up(ed)])
        total=TM(0);radial_error=arb(0);sectors=[]
        pairs={}
        for s1 in [-1,1]:
            for s2 in [-1,1]:
                lp,ld=jets[1,s1];rp,rd=jets[2,s2]
                pairs[s1,s2]=sum((entry*a*b for entry,a,b in ((entry,[lp,ld][basis[0]],[rp,rd][basis[1]]) for (basis,_,_),entry in zip(matrix.rows,scaled_entries))),Jet())
        for so in [-1,1]:
            for s1 in [-1,1]:
                for s2 in [-1,1]:
                    signs=[so,s1,s2];amplitude=amplitudes[0][so==1]*amplitudes[1][s1==1]*amplitudes[2][s2==1]
                    qo,_=jets[0,so];ql,dl=jets[1,s1];qr,dr=jets[2,s2]
                    F=Jet.cast(qo*pairs[s1,s2])
                    if F.precision<terms or any(n<2 for n in F.terms):raise ArithmeticError('exact source infinity gap/precision lost')
                    vector=tuple(-so*vectors[target][a]+s1*vectors[left][a]+s2*vectors[right][a] for a in [0,1])
                    if vector not in moment_cache:
                        tau=vector[0]*freqs[0]+vector[1]*freqs[1]
                        moment_cache[vector]=moment_models(tau,radius,terms,geometry="rstar")
                    value=sum((F.terms.get(n,TM(0))*moment_cache[vector][n] for n in range(2,terms)),TM(0))
                    def fields(k,sign,z):
                        sn=sign*scalarfreqs[k];cs=scalar_coefficients[k,sign]
                        p=polynomial(cs,z);dp=polynomial([n*c for n,c in enumerate(cs) if n],z)
                        return p,I*sn*p/(1-2*z)-z*z*dp
                    M=arb(0)
                    for arc in range(arcs):
                        theta=2*arb.pi()*(2*arc+1)/(2*arcs);theta=arb(theta.mid(),j.up(theta.rad()+arb.pi()/arcs));z=rho*(I*theta).exp()
                        ot,_=fields(0,so,z);lp,ld=fields(1,s1,z);rp,rd=fields(2,s2,z)
                        M=max(M,j.az(ot*scalar_matrix.source(lp,ld,rp,rd,1/z)/(z*z)))
                    cauchy=j.up(M*rho**(2-terms)*R**(1-terms)/((terms-1)*(1-ratio)))
                    bo,bl,br=[bounds[k,s] for k,s in enumerate(signs)];residual=arb(0)
                    for integral,(a,b) in zip(integrals,[(0,0),(0,1),(1,0),(1,1)]):
                        residual+=integral*(bo['error'][0]*bl['actual'][a]*br['actual'][b]+
                            bo['approx'][0]*bl['error'][a]*br['actual'][b]+bo['approx'][0]*bl['approx'][a]*br['error'][b])
                    # Actual normalized scattering amplitudes all have
                    # modulus<=1 on the real physical square.
                    error=j.up(cauchy+residual);radial_error+=error;total+=amplitude*value
                    sectors.append(dict(signs=signs,phase_vector=vector,radial_positive_error=str(error),
                        approximant_frequency_model_error=str(value.error)))
        results.append(total.with_error(radial_error));metadata.append(dict(target=target,asymptotic_order=order,
            radial_Laurent_terms=terms,radial_positive_error=str(j.up(radial_error)),
            frequency_model_positive_error=str(results[-1].error),sectors=sectors,elapsed_seconds=time.monotonic()-started))
    return results,metadata
