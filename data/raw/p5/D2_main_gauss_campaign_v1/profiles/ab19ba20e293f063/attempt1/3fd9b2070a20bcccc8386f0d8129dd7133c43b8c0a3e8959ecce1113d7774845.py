"""Joint frequency-series scattering and actually zero-excluding inverses.

These are forward numerical certificates for small specified frequency
disks. No complex inverse or off-real physical flux identity is assumed.
"""
from flint import acb,arb,acb_series,ctx
from p5_frequency_jost_taylor import FrequencyState,noise
from p3_v9_overlap import polynomial
import p3_v9_jost_certificate as j


def coefficient_jet(state,slot):
    ctx.cap=state.degree+1;factor=1 if slot==0 else 2*state.mu
    return acb_series([state.state[slot][k]+noise(factor*state.error/state.rho**k) for k in range(state.degree+1)])


def analytic_remainder(bound,degree,ratio):
    if not 0<=ratio<1:raise ValueError('Taylor evaluation leaves the analytic disk')
    return j.up(bound*ratio**(degree+1)/(1-ratio))


def series_modulus(series,degree,T):
    return j.up(sum((j.az(series[k])*T**k for k in range(degree+1)),arb(0)))


def scattering(center,scale,ell,degree=28,radius=128):
    ctx.cap=degree+1;c=arb(center);s=arb(scale)
    wbox=acb(arb(c.mid(),j.up(s+c.rad())));c=wbox.real.mid();s=wbox.real.rad();eta=8*s
    incoming=FrequencyState.incoming(c,s,ell,degree=degree,eta=eta)
    outgoing=FrequencyState.outgoing(c,s,ell,degree=degree,eta=eta,radius=radius)
    march=dict(radial_order=40,max_step='0.5',max_radius='4')
    incoming.advance(8,**march);outgoing.advance(8,**march)
    n,p=[coefficient_jet(incoming,k) for k in [0,1]]
    m,q=[coefficient_jet(outgoing,k) for k in [0,1]]
    sharp=lambda a:acb_series([a[k].conjugate() for k in range(degree+1)])
    w=acb_series([acb(c),acb(s)]);I=acb(0,1);x=arb(8)+2*arb(3).log()
    Ain=(n*q-p*m+2*I*w*n*m)/(2*I*w)
    Aout=(p*sharp(m)-n*sharp(q))/(2*I*w)*(-2*I*w*x).exp()
    mu=abs(c).lower();mud=mu-eta;W=abs(c).upper()+eta
    if not mud>0:raise ValueError('scattering disk intersects frequency zero')
    B=incoming.bound*outgoing.bound
    MAin=j.up(B*(2*mu+W)/mud)
    MAout=j.up(2*mu*B/mud*(2*eta*abs(x)).exp())
    lower=arb(0)
    for T in [arb(3),arb(2)]:
        tail=analytic_remainder(MAin,degree,T*s/eta)
        variation=sum((j.az(Ain[k])*T**k for k in range(1,degree+1)),arb(0))+tail
        lower=(Ain[0].abs_lower()-variation).lower()
        if lower>0:break
    if not lower>0:raise ArithmeticError('actual complex Ain disk enclosure does not exclude zero')
    inverse=1/Ain;reflection=Aout/Ain
    Aoutbound=series_modulus(Aout,degree,T)+analytic_remainder(MAout,degree,T*s/eta)
    Rbound=j.up(Aoutbound/lower)
    t=arb(0,1);Treal=abs(t).upper()
    Rrange=polynomial([reflection[k] for k in range(degree+1)],acb(t))+noise(analytic_remainder(Rbound,degree,Treal/T))
    return dict(center=c,scale=s,eta=eta,omega=wbox,ell=ell,degree=degree,
        Ain=Ain,Aout=Aout,inverse_Ain=inverse,reflection=reflection,reflection_range=Rrange,
        complex_Ain_modulus_lower=lower,normalization_parameter_radius=T,
        reflection_convention='Master reflection Aout/Ain; physical news reflection has the extra minus sign retained in C.',
        Ain_analytic_bound=MAin,Aout_analytic_bound=MAout,reflection_analytic_bound=Rbound,
        incoming=incoming,outgoing=outgoing,march=march)


def normalized_range(jet,analytic_bound,data,parameter=None):
    """Enclose a normalized canonical field; jet already includes coefficient errors."""
    degree=data['degree'];ctx.cap=degree+1;T=data['normalization_parameter_radius']
    eta=data['eta'];s=data['scale'];lower=data['complex_Ain_modulus_lower']
    numerator_bound=series_modulus(jet,degree,T)+analytic_remainder(analytic_bound,degree,T*s/eta)
    normalized_bound=j.up(numerator_bound/lower);normalized=jet*data['inverse_Ain']
    t=arb(0,1) if parameter is None else arb(parameter)
    result=polynomial([normalized[k] for k in range(degree+1)],acb(t))
    return result+noise(analytic_remainder(normalized_bound,degree,abs(t).upper()/T))
