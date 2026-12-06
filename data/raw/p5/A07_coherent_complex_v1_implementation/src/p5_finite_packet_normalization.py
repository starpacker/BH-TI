"""Continuum compact-input overlap and honest finite-band normalization.

The bound is on specified inputs, never a uniform unknown-response prior.
"""
import math
from fractions import Fraction
from flint import arb,acb,acb_poly,arb_poly,fmpq
from p5_input_bounds import normalization_interval


def compact_overlap(carriers,width):
    qs=list(map(Fraction,carriers));W=arb(width)
    if len(qs)!=3 or sum(qs)!=0 or not W>0:raise ValueError('positive width and exactly closed three carriers required')
    if any(q==0 for q in qs):raise ValueError('registered nonzero carriers required')
    oms=[arb(fmpq(q.numerator,q.denominator)) for q in qs]
    A=math.prod(normalization_interval(w,W) for w in oms)
    exact=acb_poly([1]);ideal_majorant=arb_poly([1]);compact_majorant=arb_poly([1])
    for omega in oms:
        exact*=acb_poly([omega**2+1/W**2,-2*acb(0,1)*omega/W,-1/W**2])
        q=abs(omega);p=arb_poly([q*q+1/W**2,2*q/W,1/W**2])
        ideal_majorant*=p
        compact_majorant*=p+arb_poly([16*q/W+128/W**2,16/W**2])
    alpha=arb(3)/2;moments=[(arb.pi()/alpha).sqrt()]
    for n in range(2,7,2):moments.append((n-1)*moments[-1]/(2*alpha))
    ideal=W*A*sum((exact[2*k].real*m for k,m in enumerate(moments)),arb(0))
    # Both tails |x|>5: actual compact and ideal Gaussian products are
    # bounded separately. Cutoff derivatives obey |chi'|<=8,|chi''|<=128.
    a=arb(5);e=(-alpha*a*a).exp();tail=[(arb.pi()/alpha).sqrt()*(a*alpha.sqrt()).erfc()/2,e/(2*alpha)]
    for n in range(2,7):tail.append((a**(n-1)*e+(n-1)*tail[n-2])/(2*alpha))
    coefficients=ideal_majorant+compact_majorant
    error=(2*W*A*sum((coefficients[n]*tail[n] for n in range(7)),arb(0))).upper()
    Z=ideal+arb(0,error)
    if not Z>0:raise ArithmeticError('actual finite-packet overlap normalization unresolved')
    metadata=dict(status='RIGOROUS_CONTINUUM_SPECIFIED_COMPACT_INPUT_TRIPLE_OVERLAP',Z_interval=Z.str(100,more=True),cutoff_transition_absolute_bound=error.str(100,more=True),
        time_support=[str(-6*W),str(6*W)],zero_DC='Exact from compact primitive with vanishing endpoint jets',
        Fourier_identity='Z=int n1(t)n2(t)n3(t)dt=int Jhat1(u)Jhat2(v)Jhat3(-u-v)du dv/(2pi)^2',
        noncompact_spectrum_retained=True,uniform_inverse_response_prior=False,scientific_gate_awarded=False)
    return Z,metadata


def normalize_measurement(gamma,absolute_error,Z):
    if absolute_error is None:raise ValueError('unknown measurement error cannot be assigned zero')
    e=arb(absolute_error);Z=arb(Z);gamma=acb(gamma)
    if not e>=0 or not Z>0:raise ValueError('nonnegative absolute error and positive overlap required')
    return 4*arb.pi()*(gamma+acb(arb(0,e.upper()),arb(0,e.upper())))/Z
