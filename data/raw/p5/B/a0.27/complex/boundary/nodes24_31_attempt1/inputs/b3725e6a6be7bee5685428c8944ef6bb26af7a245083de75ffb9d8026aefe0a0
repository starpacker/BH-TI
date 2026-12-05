"""Exact finite-radius time operator for the COMPLETE published EEE source.

This is a source compiler, not an independent time-domain GR evolution.
All frequency denominators are the audited u,v,u+v. Their inverse powers
are represented by retarded primitives with zero past integration constants.
No radial expansion, source truncation, FFT output synthesis or target
residue identity is used. Vendor bytes and approved proof files are unchanged.
"""
from functools import lru_cache
import mpmath as mp
import sympy as sp
import p3_v9_tail_identity as exact
from p3_v9_source import programs,angular_symbols,source_sha256,PINNED_SHA256


@lru_cache(None)
def compile_at_radius(angles,radius):
    """Return exact real coefficients of local derivatives/causal primitives.

    A term acts on parent value/radial-derivative components (basis0/1):
    coefficient * I_out^c[(d_t^p input1)*(d_t^q input2)].
    A parent order -1 means its retarded time primitive. The common angular
    KK*JS000 is factored out and must be restored by angular_factor.
    Compilation is serial because the approved exact evaluator temporarily
    selects its localized frequency algebra.
    """
    angles=tuple(angles);r=sp.Rational(radius)
    if angles not in ((2,2,4),(2,4,2),(4,2,2)) or r<=2:
        raise ValueError('audited EEE angular ordering and exterior radius required')
    if source_sha256()!=PINNED_SHA256:raise RuntimeError('complete source pin changed')
    cf=exact.coefficients(angles);old=exact.convert;out=[]
    try:
        exact.convert=exact.Localized.cast;exact.square_root.cache_clear()
        cf={k:exact.convert(v) for k,v in cf.items()}
        for first in (0,1):
            for second in (0,1):
                env=dict(cf)
                env.update({'ϕ1':exact.convert(int(first==0)),'ψ1':exact.convert(int(first==1)),
                            'ϕ2':exact.convert(int(second==0)),'ψ2':exact.convert(int(second==1)),
                            'r':exact.convert(r),'pi':exact.convert(1),'im':exact.convert(sp.I)})
                for name,program in programs()[1]:env[name]=exact.execute(program,env)
                value=exact.convert(exact.execute(programs()[2],env))
                a,b,c=value.exponents
                for (p,q),coefficient in sorted(value.numer.items()):
                    n1,n2=p-a,q-b
                    time_coefficient=sp.simplify(exact.ALG.to_sympy(coefficient)*sp.I**(n1+n2-c))
                    if sp.im(time_coefficient)!=0:raise ValueError('time operator violates real-source condition')
                    out.append(dict(basis1=first,basis2=second,parent1_order=n1,parent2_order=n2,
                                    output_primitive=c,coefficient=time_coefficient))
    finally:
        exact.convert=old;exact.square_root.cache_clear()
    return tuple(out)


def angular_factor(angles,m1,m2):
    l1,l2,l=angles;kk,js=angular_symbols(l1,l2,l,m1,m2)
    value=kk*js[0]*sp.sqrt(sp.Rational((2*l+1)*(2*l1+1)*(2*l2+1),4)/sp.pi)
    return mp.mpf(str(sp.N(value,mp.mp.dps+10)))


def evaluate_symbol(operators,u,v,values):
    """Independent two-tone symbol check of the compiled real time operator.

    For Im u,Im v>0 these exponentials vanish in the past, so the primitive
    multipliers also follow directly from convergent time integrals.
    A physical packet PDE calculation is still required separately.
    """
    total=mp.mpc(0)
    for term in operators:
        c=mp.mpf(str(sp.N(term['coefficient'],mp.mp.dps+10)))
        total+=c*(-1j*u)**term['parent1_order']*(-1j*v)**term['parent2_order']*(-1j*(u+v))**(-term['output_primitive'])*values[term['basis1']]*values[2+term['basis2']]
    return total


def validate_compiler(out):
    """Record manufactured local-field checks, explicitly not PDE evidence."""
    import json,hashlib,time
    from pathlib import Path
    from p3_v9_source import coefficients_eee,source_eee
    start=__import__('time').monotonic();mp.mp.dps=90;records=[]
    values=tuple(mp.mpc(*p) for p in (('.4','.2'),('-.3','.6'),('.7','-.1'),('.2','.5')))
    cases=((mp.mpc('.25'),mp.mpc('.35')),(mp.mpc('-.6'),mp.mpc('.35')),
           (mp.mpc('.25','.12'),mp.mpc('-.43','.18')))
    for angles in ((2,2,4),(2,4,2),(4,2,2)):
        for radius in ('2.125','3','5'):
            ops=compile_at_radius(angles,radius);comparisons=[]
            for u,v in cases:
                cf=coefficients_eee(*angles,0,0,u,v,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
                actual=source_eee(cf,*values,mp.mpf(radius))
                compiled=evaluate_symbol(ops,u,v,values)*angular_factor(angles,0,0)
                error=abs(actual-compiled)/max(1,abs(actual))
                if error>mp.mpf('1e-70'):raise ValueError('full-source time compiler comparison failed')
                pair=lambda z:[mp.nstr(mp.re(z),80),mp.nstr(mp.im(z),80)]
                comparisons.append(dict(u=pair(u),v=pair(v),full_source=pair(actual),compiled_source=pair(compiled),relative_error=mp.nstr(error,20)))
            records.append(dict(angles=angles,radius=radius,operators=[dict(t,coefficient=str(t['coefficient'])) for t in ops],comparisons=comparisons))
            print(json.dumps(dict(angles=angles,radius=radius,terms=len(ops),max_relative_error=max(float(x['relative_error']) for x in comparisons))),flush=True)
    data=dict(status='VALIDATED_EXACT_LOCAL_SOURCE_COMPILER_NOT_PDE_EVOLUTION',records=records,
              source_sha256=source_sha256(),compiler_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              full_regularized_source=True,radial_or_frequency_truncation=False,
              independent_GR_packet_evolution_executed=False,
              timing_seconds=time.monotonic()-start)
    Path(out).write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--out',default='data/raw/p4/time_source_validation.json')
    validate_compiler(p.parse_args().out)
