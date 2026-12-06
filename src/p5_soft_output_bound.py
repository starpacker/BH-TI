"""Checked constants for the physical single-barrier soft-output estimate.

Proof: theory/phase5/SOFT_OUTPUT_TRANSFER_BOUND.md. Fixed even l2/l4 only;
not a new analytic norm prior on an unknown response class.
"""
from flint import arb


def verify_constants():
    margins={}
    for ell,C in [(2,17),(4,29)]:
        L=ell*(ell+1);delta=arb(1)/64
        values=dict(outer_convex=arb(64)-arb(192)/L,outer_uniform=arb(64)**2*L/48-C*C,
            inner_convex=arb(2048)-arb(6400)/L,inner_uniform=arb(2048)**2*L/12800-C*C,
            inner_soft_threshold=arb(C)/512-delta,outer_soft_threshold=arb(C)/384-delta,
            log_constant=arb(384-C))
        if any(not x>0 for x in values.values()):raise ArithmeticError('fixed-potential constant inequality failed')
        margins[str(ell)]={k:v.str(80,more=True) for k,v in values.items()}
    if not 4>2+arb(2).sqrt() or not 2*arb(2).log()>1:raise ArithmeticError('turning-point or tortoise-window margin failed')
    return dict(status='VERIFIED_CONSTANTS_FOR_DERIVED_SINGLE_BARRIER_SOFT_BOUND',all_fixed_potential_constants_verified=True,margins=margins,
        proof_scope='Physical real-frequency horizon-ingoing unit-incident master solutions for the approved single-barrier l2/l4 even potentials. The analytic modulus/energy proof is required in addition to these constant checks.',inverse_response_prior_added=False,scientific_gate_awarded=False)


def radial_weight_bound(ell,k):
    C=arb({2:17,4:29}[ell]);k=arb(k).upper()
    if not k>0:raise ValueError('positive real frequency modulus required')
    near=C if 2048*k>=4*C else 512*k*(1+(C/(512*k)).log())
    far=C/6 if 384*k>=C else 64*k*(1+(C/(384*k)).log())
    return min(C/2,(near+far).upper()).upper()


def logarithmic_square_moment(delta):
    d=arb(delta).upper()
    if not 0<d<=arb(1)/64:raise ValueError('soft interval0<delta<=1/64 required')
    L=(1/d).log()
    return (d*(L*L+4*L+5)).upper()
