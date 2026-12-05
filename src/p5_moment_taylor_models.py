"""Rigorous local frequency models for signed exterior moments.

Extract exp(i*tau*psi(R)) before Cauchy-DFT coefficient recovery. Complex
tau is used only for an explicit scalar integral's analytic continuation.
No complex physical reflection or Jost conjugation identity is assumed.
"""
from functools import lru_cache
from flint import acb,arb,ctx
from p5_frequency_taylor_model import TM
from p5_frequency_jost_taylor import noise
import p3_v9_jost_certificate as j

I=acb(0,1)


@lru_cache(maxsize=1024)
def coefficient_table(center_integer,delta_integer,radius,maximum,bits,degree,geometry="psi"):
    ctx.prec=bits;c=arb(center_integer)/10**24;delta=arb(delta_integer)/10**9;R=arb(radius)
    outer=4*delta;inner=2*delta;a=c-outer;b=outer
    if geometry not in ["psi","rstar"]:raise ValueError("unknown moment phase")
    endpoint=R if geometry=="psi" else R-2
    kappa=a/arb(2).sqrt()-b*(1/arb(2).sqrt()+2/endpoint)
    kappa_psi=a/arb(2).sqrt()-b*(1/arb(2).sqrt()+2/R)
    if not kappa>0:raise ArithmeticError('moment Cauchy contour does not certify decay')
    samples=64
    if degree>=samples:raise ValueError('insufficient DFT samples for moment Taylor degree')
    psi=R+2*(R/2).log();sums={n:[acb(0) for _ in range(degree+1)] for n in range(2,maximum)}
    for k in range(samples):
        theta=2*arb.pi()*k/samples;root=(I*theta).exp();tau=c+inner*root;z=-I*tau;nu=-1+2*I*tau
        # I_2 = exp(-2 i tau log2) z^(1-2 i tau) Gamma(-1+2 i tau,zR).
        J=(-I*tau*psi-2*I*tau*arb(2).log()).exp()*z**(-nu)*(z*R).gamma_upper(nu)
        values={2:J}
        for n in range(2,maximum-1+(16 if geometry=="rstar" else 0)):values[n+1]=(R**(-n)+I*tau*values[n])/(n-2*I*tau)
        if geometry=="rstar":
            # Exact rstar=psi+2log(1-2/r). Expand the latter analytic
            # factor only; its omitted binomial series is bounded on |z|=1/4.
            bc=[acb(1)]
            for d in range(1,16):bc.append(bc[-1]*(-2)*(2*I*tau-(d-1))/d)
            beta=j.az(tau.imag);fR=1-2/R;factor=(-2*I*tau*fR.log()).exp()
            q=4/R;Mbc=(2*j.az(tau)*arb(2).log()).exp()
            common=(beta*abs(2*fR.log())).exp()*Mbc*q**16/(1-q)/kappa_psi
            values={n:factor*sum((bc[d]*values[n+d] for d in range(16)),acb(0))+noise(common*R**(-n)) for n in range(2,maximum)}
        inverse_root=root.conjugate() # root is an exact unit-circle point enclosed by this ball.
        powers=[acb(1)]
        for d in range(1,degree+1):powers.append(powers[-1]*inverse_root)
        for n,val in values.items():
            for d,power in enumerate(powers):sums[n][d]+=val*power
    result={};alias=arb(1)/2**samples/(1-arb(1)/2**samples)
    for n,values in sums.items():
        # Factored J_n is bounded by R^-n/kappa on the OUTER t disk|t|<=4.
        M=j.up(R**(-n)/kappa)
        coefficients=[value/(samples*arb(2)**d)+noise(M*4**(-d)*alias) for d,value in enumerate(values)]
        result[n]=(tuple(coefficients),M)
    return result


def moment_models(tau,radius=128,maximum=32,geometry="psi"):
    if ctx.prec<384:ctx.prec=384
    R=arb(radius)
    if tau.is_zero():return {n:TM(R**(1-n)/(n-1)) for n in range(2,maximum)}
    if not tau.affine() or any(not c.imag.is_zero() for c in tau.poly):raise ValueError('signed moment rate must be a real affine frequency expression')
    c0=tau.poly[0].real.mid();sign=1 if c0>0 else -1;positive=tau*sign
    c0=positive.poly[0].real.mid()
    center_integer=int((c0*10**24+arb(1)/2).floor().unique_fmpz());center=arb(center_integer)/10**24
    spread=(positive-center).abs_bound()
    delta_integer=int((spread*10**9).upper().ceil().unique_fmpz())+1;delta=arb(delta_integer)/10**9
    t=(positive-center)/delta;T=t.abs_bound()
    if not T<1:raise ArithmeticError('moment radius quantization failed to enclose the complete rate interval')
    table=coefficient_table(center_integer,delta_integer,radius,maximum,ctx.prec,TM.DEGREE,geometry)
    psi=R+2*((R/2) if geometry=="psi" else (R/2-1)).log();phase=(I*positive*psi).exp();result={}
    for n,(coefficients,M) in table.items():
        poly=TM(0)
        for coefficient in reversed(coefficients):poly=poly*t+coefficient
        tail=j.up(M*(T/4)**(TM.DEGREE+1)/(1-T/4))
        model=phase*poly.with_error(tail)
        result[n]=model if sign==1 else model.conjugate()
    return result
