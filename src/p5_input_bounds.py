"""Exact compact-input normalization and noncompact Fourier-tail bounds.

Specific prescribed input bounds only; NEVER an inverse-response analytic M
prior. Reuses the approved dimensionless C-infinity derivative certificate.
"""
import hashlib,json,math
from functools import lru_cache
from pathlib import Path
from flint import arb
ROOT=Path(__file__).resolve().parents[1]


@lru_cache(None)
def derivative_bounds():
    name='data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'
    path=ROOT/name;binding=json.loads((ROOT/'reports/phase_05/approved_baseline_sha256.json').read_text())['files'][name]
    if hashlib.sha256(path.read_bytes()).hexdigest()!=binding:raise ValueError('approved derivative certificate changed')
    data=json.loads(path.read_text())
    if data['status']!='CERTIFIED_COMPACT_INPUT_DERIVATIVE_L1_BOUNDS':raise ValueError('invalid derivative certificate')
    return tuple(int(row['strict_integer_bound']) for row in data['bounds'])


def normalization_interval(omega,width):
    w=arb(width);om=abs(arb(omega))
    if not w>0:raise ValueError('positive physical time width required')
    if not 256*arb(-2).exp()+64+54*arb(-1).exp()<128:raise ArithmeticError('cutoff derivative majorant')
    gaussian=arb.pi().sqrt();a=arb(5);e=(-a*a).exp()
    moments=[gaussian*a.erfc()/2,e/2]
    for k in range(2,5):moments.append((a**(k-1)*e+(k-1)*moments[k-2])/2)
    err0=2*moments[0]
    err1=2*(2*moments[2]+16*moments[1]+64*moments[0])
    err2=2*(2*moments[4]+32*moments[3]+516*moments[2]+4128*moments[1]+16642*moments[0])
    c0=(gaussian-err0).lower().union(gaussian.upper())
    c1=arb(gaussian/2,err1.upper());c2=arb(3*gaussian/4,err2.upper())
    t=om*w;norm2=2*(c2+6*t*t*c1+t**4*c0)/w**3
    if not norm2>0:raise ArithmeticError('normalization unresolved')
    return 1/norm2.sqrt()


def far_moment_bound(omega,width,cutoff,moment=0,power=1):
    om=abs(arb(omega));w=arb(width);B=arb(cutoff)
    if not B>om or power not in (1,2) or moment not in (0,1):raise ValueError('far band beyond carrier; moments0/1 and powers1/2 required')
    A=normalization_interval(omega,width).upper();M=derivative_bounds();candidates=[];t=B-om
    degree=power*(moment+2)
    for j,m in enumerate(M):
        decay=power*j
        if decay<=degree+1:continue
        total=sum((math.comb(degree,h)*om**(degree-h)*t**(h-decay+1)/(decay-h-1) for h in range(degree+1)),arb(0))
        # Covers both frequency signs using |omega-carrier|>=|omega|-|carrier|.
        candidates.append((2*(A*arb(m)*w**(1-j))**power*total).upper())
    return min(candidates)


def soft_moment_bound(omega,width,radius,moment=0,power=1):
    om=abs(arb(omega));w=arb(width);r=arb(radius)
    if not 0<r<om or power not in (1,2) or moment not in (0,1):raise ValueError('positive soft strip below nonzero carrier required')
    A=normalization_interval(omega,width).upper();z=w*(om-r)
    F=(2*arb.pi()).sqrt()*((-(z*z)/2).exp()+(arb(5)/arb(2).sqrt()).erfc())
    degree=power*(moment+2)
    return (2*(A*w*F)**power*r**(degree+1)/(degree+1)).upper()


def incident_derivative_L2_bound(omega,width):
    """One complex news component; its reality partner is a separate mode.

    sup |f^(k)| <= ||f^(k+1)||1/2 by vanishing at both infinities,
    hence ||f^(k)||2 <= sqrt(Mk M_(k+1)/2). Apply Leibniz to phi'''.
    """
    om=abs(arb(omega));w=arb(width);A=normalization_interval(omega,width).upper();M=derivative_bounds()
    total=sum((math.comb(3,k)*om**(3-k)*w.sqrt()*w**(-k)*(arb(M[k])*M[k+1]/2).sqrt() for k in range(4)),arb(0))
    return (A*total).upper()


def continuum_cut_error_bounds(modes,width,cutoff='1.5',soft='0.00125'):
    """Arb continuum bounds for omitted soft/hard reflected spectra.

    Distinct nonzero magnetic pairs are orthogonal. The Q derivative bound
    uses only exact input norms, passivity and the Sobolev inequality.
    """
    if len({(l,abs(m)) for l,m,_ in modes})!=len(modes) or any(m==0 for _,m,_ in modes):
        raise ValueError('distinct nonzero signed angular pairs required')
    L1sq=arb(0);L2sq=arb(0);Ld2sq=arb(0);Jd2sq=arb(0)
    for _,_,carrier in modes:
        a=far_moment_bound(carrier,width,cutoff)+soft_moment_bound(carrier,width,soft)
        b=far_moment_bound(carrier,width,cutoff,power=2)+soft_moment_bound(carrier,width,soft,power=2)
        d=far_moment_bound(carrier,width,cutoff,moment=1,power=2)+soft_moment_bound(carrier,width,soft,moment=1,power=2)
        L1sq+=2*a*a;L2sq+=2*b;Ld2sq+=2*d
        j=incident_derivative_L2_bound(carrier,width);Jd2sq+=2*j*j
    eInf=L1sq.sqrt()/(2*arb.pi());e2=(L2sq/(2*arb.pi())).sqrt();ed2=(Ld2sq/(2*arb.pi())).sqrt()
    Jd2=Jd2sq.sqrt();J2=arb(len(modes)).sqrt();Xinf=(J2*Jd2).sqrt();Aang=(arb(14)/(4*arb.pi())).sqrt()
    return dict(X_L2=e2.upper(),X_Linf=eInf.upper(),D_L2=(2*Aang*(eInf*(Jd2+ed2)+Xinf*ed2)).upper(),incident_derivative_L2=Jd2.upper())
