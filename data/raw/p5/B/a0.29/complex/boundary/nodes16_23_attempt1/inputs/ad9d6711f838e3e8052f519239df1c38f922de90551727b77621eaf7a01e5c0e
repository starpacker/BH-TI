"""Actual linear conditioning at the frozen q4 using validated Jost fields.

No nonlinear source evaluation or held-out target. Reuses interval propagation;
extracts R(-q) directly from Wronskians, not from the nonlinear target identity.
"""
import json,time,hashlib,sys
from pathlib import Path
from flint import acb,arb,ctx
import p3_v9_jost_certificate as j
from p3_v9_overlap import parse_acb_ball
ROOT=Path(__file__).resolve().parents[1]
I=acb(0,1)


def scattering_coefficients(z,x,H,plus,minus):
    n,p=H;m,pm=plus;k,pk=minus
    W=k*pm-pk*m+2*I*z*k*m
    ai=(n*pm-p*m+2*I*z*n*m)/W
    ao=(-2*I*z*x).exp()*(k*p-pk*n)/W
    return ai,ao,W


def state_with_error(z,kind,T=100):
    vals,error,meta=j.integrate(z,kind,T=T)
    return [j.ball(v,error/(1 if k==0 else 3)) for k,v in enumerate(vals)],meta


def certify(out='data/raw/p4/actual_conditioning.json'):
    started=time.time();ctx.prec=512
    cert=json.loads((ROOT/'data/raw/p4/jost_certificate_replay.json').read_text())
    if cert['status']!='CERTIFIED_SIMPLE_ZERO':raise ArithmeticError('selected pole not replayed')
    pairs=cert['center_binary']
    center=acb(*(arb(int(p[0]))*arb(2)**int(p[1]) for p in pairs))
    rho=arb('1e-25');q=acb(arb(center.real.mid(),rho),arb(center.imag.mid(),rho))
    w=-q
    H,mh=state_with_error(w,'hor')
    # Real rational potential gives F(w,r)=conj(F(-conj(w),r)) for real r.
    # Here -conj(w)=conj(q) is in the upper-right chamber; its upper-ray
    # Volterra construction rotates to the physical real-r upper-half-plane germ.
    conjq=q.conjugate();Fc,mc=state_with_error(conjq,'out')
    Fminus=[v.conjugate() for v in Fc]
    Fq,mq=state_with_error(q,'out')
    x=3+2*(acb(3)/2-1).log()
    ai,ao,W=scattering_coefficients(w,x,H,Fminus,Fq)
    if not W.contains(2*I*w):raise ArithmeticError('independent infinity basis Wronskian mismatch')
    if abs(ai).contains(0):raise ArithmeticError('mirrored incoming factor not resolved')
    refl=ao/ai
    if abs(refl).contains(0):raise ArithmeticError('reflection nonvanishing not resolved')
    dp=parse_acb_ball(cert['Dprime'])
    # Cauchy curvature bound extends derivative from center to any exact root.
    dp=j.ball(j.mid(dp),j.rounding(dp)+arb('2.72e16')*2*rho)
    if abs(dp).contains(0):raise ArithmeticError('derivative not resolved')
    result=dict(status='CERTIFIED_ACTUAL_LINEAR_CONDITIONING',precision_bits=ctx.prec,
        q_box=str(q),root_radius='1e-25',frozen_contour_radius='5e-25',
        R4_minus_q=str(refl),R_modulus_lower=str(abs(refl).lower()),R_modulus_upper=str(abs(refl).upper()),
        inverse_R_upper=str((1/abs(refl)).upper()),Ain_minus_q=str(ai),Aout_minus_q=str(ao),
        infinity_basis_W=str(W),expected_W=str(2*I*w),
        determinant_derivative=str(dp),Dprime_modulus_lower=str(abs(dp).lower()),Dprime_modulus_upper=str(abs(dp).upper()),
        contour_uniform_kernel_error_to_residue_upper=str((arb('5e-25')/abs(refl)).upper()),
        determinant_guard_digits='about25 additional decimal digits to resolve O(radius) determinant from O(1) field terms; nonlinear endpoint error is separate',
        proof='theory/phase4/COMPLEX_LINEAR_EXTENSION.md',
        fields=dict(horizon_minus_q=mh,outgoing_conjugate_q=mc,outgoing_q=mq),
        elapsed_seconds=time.time()-started,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        scope='linear GR interval enclosure only; does not certify nonlinear reconstruction or real-data continuation')
    (ROOT/out).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='fields'},indent=2));return result
if __name__=='__main__':certify(sys.argv[1] if len(sys.argv)>1 else 'data/raw/p4/actual_conditioning.json')
