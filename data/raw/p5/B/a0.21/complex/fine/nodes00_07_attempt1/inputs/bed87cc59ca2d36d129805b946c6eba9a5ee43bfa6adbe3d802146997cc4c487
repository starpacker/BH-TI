"""Rigorous complex full-EEE overlap tail by finite-polynomial subtraction.

The approved source, pole, fields and rational EBCD jets are inputs. Exact
residual transport controls actual parent fields; no convergent infinite
Jost series or free tail fitting is assumed. Only a=1/4 is evaluated.
"""
import json,time,hashlib,sys
from pathlib import Path
from flint import acb,arb,ctx
import p3_v9_jost_certificate as j
import p3_v9_tail_bound as tb
from p3_v9_overlap import parse_acb_ball
from p3_v9_source import source_sha256
ROOT=Path(__file__).resolve().parents[1]
I=acb(0,1)


def serialize_ball(value):
    # Decimal strings of exact dyadic endpoints avoid Arb's adaptive
    # human-display rounding of inexact midpoints to a few correct digits.
    def exact(v):
        n,e=map(int,v.man_exp())
        return str(n<<e) if e>=0 else str(n*5**(-e))+'e'+str(e)
    def component(v):
        return '['+exact(v.mid())+' +/- '+exact(v.rad())+']'
    return component(value.real)+' + '+component(value.imag)+'j' 


def polynomial_coefficients(z,ell,N,sign):
    if sign not in (-1,1):raise ValueError('incoming -1 or outgoing +1 required')
    L=arb((ell-1)*(ell+2))/2
    U=[acb(0)]*(N+2)
    for k in range(N):U[k+2]=2*(2*L+3)/3*(-1)**k*(k+1)*(3/L)**k
    U[2]+=2*L/3;U[3]+=2
    coeff=[acb(1)]
    for n in range(1,N+1):
        s=sum((U[k]*coeff[n+1-k] for k in range(2,n+2)),acb(0))
        coeff.append((n*(n-1)*coeff[n-1]-(2*n*(n-2)*coeff[n-2] if n>=2 else 0)-s)/(sign*2*I*z*n))
    return coeff


def residual_coefficients(z,ell,coeff,sign):
    """Exact numerator of H_sign P, denominator (L+3/r)^2; w=1/r."""
    L=arb((ell-1)*(ell+2))/2
    base=[acb(0)]*(len(coeff)+3)
    for k,c in enumerate(coeff):
        base[k+2]+=(k*(k+1)-2*L/3)*c
        base[k+3]+=(-2*k*(k+2)-2)*c
        base[k+1]+=-sign*2*I*z*k*c
    out=j.polymul(base,[acb(L**2),acb(6*L),acb(9)])
    for k,c in enumerate(coeff):out[k+2]-=2*L**2*(2*L+3)/3*c
    # Exact recurrence, not observed smallness: H P starts at w^(N+2).
    for k in range(len(coeff)+1):
        if not out[k].contains(0):raise ArithmeticError('formal recurrence contradicted')
        out[k]=acb(0)
    return out


def residual_bounds(z,ell,coeff,sign,T):
    numerator=residual_coefficients(z,ell,coeff,sign)
    L=arb((ell-1)*(ell+2))/2
    sup=sum((j.az(c)*T**(-k)/L**2 for k,c in enumerate(numerator) if k>=2),arb(0))
    integral=sum((j.az(c)*T**(1-k)/(L**2*(k-1)) for k,c in enumerate(numerator) if k>=2),arb(0))
    return j.up(sup),j.up(integral)


def damped_transport_l1(initial,forcing_l1,damping):
    damping=arb(damping)
    if not damping>0:raise ValueError('strict positive transport damping required')
    return j.up((initial+forcing_l1)/damping)


def parent_transport(freq,state,T):
    P=polynomial_coefficients(freq,2,10,-1)
    r=acb(3,T);w=1/r;f=1-2/r
    val=tb.polyval(P,w)
    dr=sum((-k*c*w**(k+1) for k,c in enumerate(P) if k),acb(0))
    delta=sum((j.az(c)/T**k for k,c in enumerate(P) if k),arb(0))
    if not delta<1:raise ArithmeticError('incoming polynomial may vanish on tail')
    lower=1-delta;upper=1+delta;A=1+2/T
    N=j.up(j.norm(state)*(3*(20/T+1/T**2)).exp())
    base_damping=2*(freq.real.lower()-2*j.az(freq)/T)
    if not base_damping>A/3:raise ArithmeticError('approved weighted forward damping fails')
    derivative=sum((k*j.az(c)/T**(k+1) for k,c in enumerate(P) if k),arb(0))
    kmax=j.up(A*derivative/lower)
    damping=(base_damping-A*kmax).lower()
    if not damping>0:raise ArithmeticError('residual variable lacks damping')
    e0=j.az(state[1]-f*dr/val*state[0])
    residual_sup,residual_l1=residual_bounds(freq,2,P,-1,T)
    emax=j.up(e0+N*residual_sup/(damping*lower))
    e_l1=damped_transport_l1(e0,N*residual_l1/lower,damping)
    gamma=state[0]/val
    gamma_change=j.up(A/lower*e_l1)
    n_error=j.up(upper*gamma_change)
    nref=j.up(j.az(gamma)*upper)
    meta=dict(norm_bound=str(N),polynomial_min=str(lower),polynomial_max=str(upper),
        initial_residual_variable=str(e0),residual_sup=str(residual_sup),residual_l1=str(residual_l1),
        damping_lower=str(damping),e_uniform_upper=str(emax),e_l1_upper=str(e_l1),
        gamma_at_T=serialize_ball(gamma),gamma_tail_variation_upper=str(gamma_change),n_reference_error_upper=str(n_error))
    return P,gamma,N,nref,n_error,emax,meta


def integrated_jet_bound(record,T,R):
    K=record['precision']
    v=sum((j.az(parse_acb_ball(c))*T**(1-int(k))/(int(k)-1) for k,c in record['coefficients'].items()),arb(0))
    rem=arb(record['cauchy_bound'])*R**(2-K)*T**(1-K)/((K-1)*(1-1/(T*R)))
    return j.up(v+rem)


def certify(out='data/raw/p4/overlap_tail_refined.json'):
    start=time.time();ctx.prec=384
    raw=ROOT/'data/raw/p3/v9'
    paths={k:raw/v for k,v in dict(fields='overlap_finite_T80_fields.json',prep='tail_bound_preparation.json',finite='overlap_finite_T80.json',horizon='overlap_horizon_tail.json').items()}
    fields,prep,finite,horizon=[json.loads(paths[k].read_text()) for k in ('fields','prep','finite','horizon')]
    for x in (fields,prep,finite,horizon):
        if x['source_sha256']!=source_sha256():raise ArithmeticError('source pin mismatch')
    pole=json.loads((raw/'jost_certificate_final.json').read_text())
    if prep['q_center_binary']!=pole['center_binary'] or prep['a']!='1/4':raise ArithmeticError('frozen pole/development label mismatch')
    if len({fields['q_box'],prep['q_box'],finite['q_box'],horizon['q_box']})!=1:raise ArithmeticError('inconsistent q boxes')
    if not fields['status']=='CERTIFIED_LINEAR_FIELDS' or finite['status']!='CERTIFIED_FINITE_CONTOUR_ONLY' or horizon['status']!='CERTIFIED_HORIZON_TAIL':raise ArithmeticError('missing prerequisite certificate')
    identities=[json.loads(x) for x in (ROOT/'theory/research_v9/SOURCE_TAIL_IDENTITIES.jsonl').read_text().splitlines()]
    if {tuple(x['sign']) for x in identities if x['angles']==[2,2,4] and x['source_sha256']==source_sha256() and x['status']=='EXACT_RATIONAL_IDENTITY_VERIFIED' and not x['forbidden_coefficients']}!={(1,1),(1,-1),(-1,1),(-1,-1)}:raise ArithmeticError('missing exact source identities')
    T=arb(fields['T']);R=arb(1)/30;q=parse_acb_ball(fields['q_box']);a=acb(arb(1)/4);b=q-a
    if not (T==80 and arb(prep['radius']).overlaps(R) and prep['incoming_polynomial_order']==10):raise ArithmeticError('unregistered tail contract')
    aa,ga,Na,Nra,dna,ea,ma=parent_transport(a,[parse_acb_ball(x) for x in fields['parent_a_state_at_top']],T)
    ab,gb,Nb,Nrb,dnb,eb,mb=parent_transport(b,[parse_acb_ball(x) for x in fields['parent_b_state_at_top']],T)
    po=polynomial_coefficients(q,4,10,1)
    _,JE=residual_bounds(q,4,po,1,T)
    JV=20/T+1/T**2;mu=arb('.79')
    output_error=j.up((JV/mu).exp()*JE/mu)
    output_bound=j.up((JV/mu).exp())
    integrated={label:integrated_jet_bound(rec,T,R) for label,rec in prep['jets'].items()}
    source_error=j.up((dna*Nb+Nra*dnb)*integrated['E']+Na*eb*integrated['B']+Nb*ea*integrated['C']+ea*eb*integrated['D'])
    source_reference=j.up(Nra*Nrb*integrated['E'])
    field_error=j.up((1+2/T)*(output_bound*source_error+output_error*source_reference))
    # E is the approved full rational source in the exact n/e variables.
    rec=prep['jets']['E'];K=rec['precision']
    E=tb.Series({int(k):parse_acb_ball(c) for k,c in rec['coefficients'].items()},K)
    polynomial=lambda c:tb.Series(dict(enumerate(c)))
    t=tb.Series({1:1})
    ref=E*polynomial(aa)*polynomial(ab)*polynomial(po)/(1-2*t)
    K=ref.precision;r0=acb(3,T)
    value=ga*gb*sum((c*r0**(1-k)/(k-1) for k,c in ref.terms.items()),acb(0))
    diskpoly=lambda c:sum((j.az(v)*R**k for k,v in enumerate(c)),arb(0))
    M=arb(rec['cauchy_bound'])*diskpoly(aa)*diskpoly(ab)*diskpoly(po)/(1-2*R)
    jet_error=j.up(j.az(ga*gb)*M*R**(2-K)*T**(1-K)/((K-1)*(1-1/(T*R))))
    radius=j.up(field_error+jet_error)
    tail=value+acb(arb(0,radius),arb(0,radius))
    full=parse_acb_ball(finite['finite_integral'])+parse_acb_ball(horizon['integral'])+tail
    # Charge all human-readable serialization widening before reporting bounds.
    tail_text=serialize_ball(tail);full_text=serialize_ball(full)
    tail=parse_acb_ball(tail_text);full=parse_acb_ball(full_text)
    result=dict(status='CERTIFIED_REFINED_FULL_SOURCE_OVERLAP',development_a='1/4',q_box=fields['q_box'],T=str(T),bits=ctx.prec,
        tail_integral=tail_text,tail_reference=serialize_ball(value),tail_field_error_upper=str(field_error),tail_jet_error_upper=str(jet_error),
        full_overlap=full_text,full_modulus_lower=str(abs(full).lower()),full_modulus_upper=str(abs(full).upper()),
        full_relative_rectangle_radius_upper=str(j.up((1+arb('1e-40'))*(full.real.rad()+full.imag.rad())/abs(full).lower())),
        parents={'a':ma,'b':mb},output_polynomial_error_upper=str(output_error),
        source_error_integral_upper=str(source_error),reference_source_integral_upper=str(source_reference),
        reference_jet_precision=K,cauchy_radius=str(R),reference_cauchy_bound=str(M),
        source_sha256=source_sha256(),input_sha256={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in paths.items()},
        source_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),elapsed_seconds=time.time()-start,
        scope='Actual full-source overlap at approved development anchor only; not full physical residue normalization or independent path comparison',
        proof='theory/phase4/CONTROLLED_OVERLAP_TAIL.md')
    (ROOT/out).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));return result
if __name__=='__main__':certify(sys.argv[1] if len(sys.argv)>1 else 'data/raw/p4/overlap_tail_refined.json')
