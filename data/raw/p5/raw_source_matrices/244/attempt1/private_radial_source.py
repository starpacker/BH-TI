"""Exact symbolic-radius source compiler; no GR PDE output is claimed.

Reuse the audited exact localization implementation in an isolated namespace.
Extending its polynomial ring by r retains the complete generated source and
eliminates costly repetition at each eventual PDE grid radius. No approved
module globals or source bytes are mutated.
"""
from functools import lru_cache
from pathlib import Path
import importlib.util
import sympy as sp
from sympy.polys.fields import field
from p3_v9_source import source_sha256,PINNED_SHA256

RADIAL=sp.Symbol('r')


@lru_cache(None)
def compile_radial(angles):
    angles=tuple(angles)
    if angles not in ((2, 2, 4), (2, 4, 2), (4, 2, 2), (2, 4, 4), (4, 2, 4), (4, 4, 2), (4, 4, 4)):
        raise ValueError('only audited cyclic EEE orderings are supported')
    if source_sha256()!=PINNED_SHA256:raise RuntimeError('complete source pin changed')
    path=Path(__file__).with_name('p3_v9_tail_identity.py')
    spec=importlib.util.spec_from_file_location('_p4_radial_exact',path)
    t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)
    # Load the full source coefficients in the original two-frequency algebra
    # before extending this private evaluator to three variables.
    cf=t.coefficients(angles)
    t.FIELD,t.u,t.v,r=field('u,v,r',t.ALG)
    t.RING=t.FIELD.ring;t.PU,t.PV,pr=t.RING.gens;t.PW=t.PU+t.PV
    t.ZERO=t.RING.zero;t.ONE=t.RING.one
    # Every radial pole in the full l2/l4 generated expression is among these
    # exact factors. The localization raises on any unfactored denominator.
    t.FACTORS=[t.PU,t.PV,t.PW,pr,pr-2,2*pr+3,3*pr+1]
    t.convert=t.Localized.cast;t.square_root.cache_clear()
    cf={k:t.convert(x.as_expr() if hasattr(x,'as_expr') else x) for k,x in cf.items()}
    out=[]
    for first in (0,1):
        for second in (0,1):
            env=dict(cf)
            env.update({'ϕ1':t.convert(int(first==0)),'ψ1':t.convert(int(first==1)),
                        'ϕ2':t.convert(int(second==0)),'ψ2':t.convert(int(second==1)),
                        'r':t.convert(r),'pi':t.convert(1),'im':t.convert(sp.I)})
            for name,program in t.programs()[1]:env[name]=t.execute(program,env)
            value=t.convert(t.execute(t.programs()[2],env))
            a,b,c,*radial_powers=value.exponents
            denominator=sp.prod(f**p for f,p in zip((RADIAL,RADIAL-2,2*RADIAL+3,3*RADIAL+1),radial_powers))
            grouped={}
            for (p,q,k),coefficient in sorted(value.numer.items()):
                n1,n2=p-a,q-b
                coefficient=sp.simplify(t.ALG.to_sympy(coefficient)*sp.I**(n1+n2-c))
                if sp.im(coefficient)!=0:raise ValueError('nonreal time-source coefficient')
                grouped[n1,n2]=grouped.get((n1,n2),sp.S.Zero)+coefficient*RADIAL**k
            for (n1,n2),numerator in sorted(grouped.items()):
                out.append(dict(basis1=first,basis2=second,parent1_order=n1,parent2_order=n2,
                                output_primitive=c,coefficient=numerator/denominator))
    return tuple(out)


def specialize(operators,radius):
    r=sp.Rational(radius)
    if r<=2:raise ValueError('exterior radius required')
    return tuple(dict(t,coefficient=t['coefficient'].subs(RADIAL,r)) for t in operators)


if __name__=='__main__':
    import json,hashlib,time,argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',default='data/raw/p4/time_radial_source_operators.json')
    args=parser.parse_args();start=time.monotonic();records=[]
    for angles in ((2,2,4),(2,4,2),(4,2,2)):
        ops=compile_radial(angles)
        records.append(dict(angles=angles,operators=[dict(t,coefficient=str(t['coefficient'])) for t in ops]))
        print(json.dumps(dict(angles=angles,operator_terms=len(ops),seconds=time.monotonic()-start)),flush=True)
    Path(args.out).write_text(json.dumps(dict(status='EXACT_COMPLETE_RADIAL_TIME_SOURCE_NOT_PDE_EVOLUTION',
        source_sha256=source_sha256(),compiler_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        records=records,timing_seconds=time.monotonic()-start),indent=2)+'\n')
