"""Rigorous input-only phase separation for the registered D2 histories.

Uses rotation-scalar 3j contractions at exactly closed real frequencies.
Compact-cutoff Fourier error bounded by Gaussian tails, not discarded.
No Einstein scattering or output waveform is inferred by this certificate.
"""
import hashlib,json
from pathlib import Path
from decimal import Decimal
from flint import arb,ctx
import sympy as sp
from sympy.physics.wigner import wigner_3j
from p5_campaign import ROOT,load_registration
PREREG='129dd04e8d224dac4bb8b8831b17540f6f5eeb02'


def exact_arb(x):
    x=sp.sympify(x)
    if x.is_Rational:return arb(int(x.p))/int(x.q)
    if x.is_Mul:
        v=arb(1)
        for a in x.args:v*=exact_arb(a)
        return v
    if x.is_Pow and x.exp==sp.Rational(1,2):return exact_arb(x.base).sqrt()
    if x.is_Pow and x.exp==sp.Rational(-1,2):return 1/exact_arb(x.base).sqrt()
    raise ValueError('unsupported exact Wigner algebra')



def interval_product(*values):
    # Endpoint interval multiplication avoids dependency overestimation of
    # generic midpoint-radius products for very wide positive intervals.
    value=arb(1)
    for other in values:
        candidates=[x*y for x in (value.lower(),value.upper()) for y in (other.lower(),other.upper())]
        low=min(x.lower() for x in candidates);high=max(x.upper() for x in candidates)
        value=low.union(high)
    return value


def certify():
    old=ctx.prec;ctx.prec=384
    try:
        config=load_registration(ROOT,PREREG);d=config['experiment_D2'];w=arb(d['width']);triads=d['triads']
        if not 256*arb(-2).exp()+64+54*arb(-1).exp()<128:raise ArithmeticError('cutoff second-derivative bound not proved')
        # Bounds proved in D2_INPUT_INVARIANTS.md; this wide positive bracket
        # encloses EVERY exact incoming normalization, not fitted quadrature.
        normalization=[];normalization_by_carrier={}
        for t in triads:
            for _,_,freq in [*t['parents'],t['reference']]:
                om=abs(arb(freq));low_norm2=4*w*arb(-1).exp()*om**4
                high_norm2=6*arb.pi().sqrt()*w*(om**4+3*om**2/w**2+arb(3)/(4*w**4)+256/w**2*(om**2+1/(2*w**2))+16384/w**4)
                amin=1/high_norm2.sqrt();amax=1/low_norm2.sqrt()
                if not (amin>arb('0.01') and amax<100):raise ArithmeticError('exact input-normalization bracket not proved')
                normalization.append(dict(carrier=freq,A_lower_enclosure=str(amin),A_upper_enclosure=str(amax)))
                normalization_by_carrier[abs(Decimal(freq))]=amin.lower().union(amax.upper())
        # Integral difference from full Gaussian is supported outside |v|>5w.
        tail=w*(2*arb.pi()).sqrt()*(arb(5)/arb(2).sqrt()).erfc()
        error=arb(0,tail.upper())
        def packet(omega,carrier):
            delta=omega-arb(carrier)
            z=w*delta;gaussian=w*(2*arb.pi()).sqrt()*(-(z*z)/2).exp()
            return interval_product(normalization_by_carrier[abs(Decimal(carrier))],omega**2,gaussian+error)
        def parent(m,omega):
            t=triads[0 if abs(m)==2 else 1]
            if m>0:return sum((packet(omega,mode[2]) for mode in t['parents']),arb(0))
            return (-1)**abs(m)*sum((packet(-omega,mode[2]) for mode in t['parents']),arb(0))
        plus=[];minus=[]
        for t in triads:
            u=arb(t['parents'][0][2]);v=arb(t['parents'][1][2]);out=-(u+v)
            cp=[];cm=[]
            for reference in triads:
                _,mref,carrier=reference['reference'];m=-mref//2
                if m not in (1,2) or 2*m+mref!=0:raise ValueError('registered invariant angular support changed')
                ga=exact_arb(wigner_3j(2,2,4,m,m,mref));gb=exact_arb(wigner_3j(2,2,4,-m,-m,-mref))
                a=interval_product(ga,parent(m,u),parent(m,v),packet(out,carrier))
                b=interval_product(gb,parent(-m,u),parent(-m,v),packet(-out,carrier))
                cp.append(a+b);cm.append(a-b)
            plus.append(cp);minus.append(cm)
        def dominance(matrix):
            return all(abs(matrix[j][j]).lower()>abs(matrix[j][1-j]).upper() for j in range(2))
        cos_ok=dominance(plus);sin_ok=dominance(minus)
        if not cos_ok or not sin_ok:raise ArithmeticError('phase invariants not certified to separate histories: cosine='+str(plus)+' sine='+str(minus))
        return dict(status='CERTIFIED_REGISTERED_INPUT_PHASE_INVARIANTS',preregistration=PREREG,label='PURE_GR_INCIDENT_DATA_GEOMETRY_NOT_SCATTERING_EVIDENCE',precision_bits=384,
            normalization_bracket_proved=True,normalization_universal_bracket=['0.01','100'],normalization_bounds=normalization,
            cutoff_transform_absolute_error_enclosure=str(tail),cosine_matrix=[[str(x) for x in row] for row in plus],sine_matrix=[[str(x) for x in row] for row in minus],
            cosine_matrix_strict_diagonal_dominance=cos_ok,sine_matrix_strict_diagonal_dominance=sin_ok,
            consequence='Both real2x2 blocks invertible; two complex rotational/time-translation scalar input bispectra injectively determine (cosPhi1,sinPhi1,cosPhi2,sinPhi2). Distinct phase pairs modulo2pi are not O(3)/time-translation related in fixed Bondi frame.',
            equality_domain='All phases of the registered exact compact-time family, including cutoff leakage; not merely monochromatic carriers',
            equal_A3_curve_proved=False,outgoing_GR_waveform_difference_proved=False,P5_7_pass=False,
            proof='theory/phase5/D2_INPUT_INVARIANTS.md',source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),preregistration_sha256=hashlib.sha256((ROOT/'configs/p5_preregister.yaml').read_bytes()).hexdigest())
    finally:ctx.prec=old


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=certify()
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','cosine_matrix_strict_diagonal_dominance','sine_matrix_strict_diagonal_dominance','equal_A3_curve_proved','outgoing_GR_waveform_difference_proved')}))
