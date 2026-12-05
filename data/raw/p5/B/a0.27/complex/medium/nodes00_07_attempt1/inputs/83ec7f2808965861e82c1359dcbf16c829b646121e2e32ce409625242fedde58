"""Literal exact bare EEE source exchange, all r and nonsoft u,v.

No Jost or asymptotic approximation. Evaluate raw bilinear coefficients in
QQ(i,sqrt2,sqrt3,sqrt5)[u,v,r] localized at certified linear denominators.
"""
import json
import time
from pathlib import Path
import sympy as sp
from sympy.polys.fields import field
import p3_v9_tail_identity as t

F,U,V,R=field('u,v,r',t.ALG)
t.FIELD=F;t.u=U;t.v=V;t.RING=F.ring
t.PU,t.PV,PR=t.RING.gens;t.PW=t.PU+t.PV
t.ZERO=t.RING.zero;t.ONE=t.RING.one

def base(value):
    if isinstance(value,type(U)):return value
    return F.from_expr(sp.sympify(value))
t.BASE_CONVERT=base;t.convert=t.Localized.cast;t.square_root.cache_clear()

def environment(angles,first,second,reverse=False):
    l1,l2,ell=angles
    _,js=t.angular_symbols(l1,l2,ell,0,0)
    values=dict(l1=l1,l2=l2,l=ell,ω1=t.convert(V if reverse else U),
                ω2=t.convert(U if reverse else V),M=1,pi=t.convert(1),im=t.convert(sp.I),
                KK=t.convert(1),r=t.convert(R))
    names=('JS_0_0_0','JS_0_1_m1','JS_0_2_m2','JS_1_0_m1','JS_1_1_m2','JS_2_0_m2')
    values.update(zip(names,(t.convert(sp.simplify(j/js[0])) for j in js)))
    for name in t.programs()[3]:
        if name.startswith(('c_','clog_')):values[name]=t.convert(0)
    if reverse:first,second=second,first
    values.update({'ϕ1':t.convert(int(first==0)),'ψ1':t.convert(int(first==1)),
                   'ϕ2':t.convert(int(second==0)),'ψ2':t.convert(int(second==1))})
    return values

def evaluate(env):
    for name,program in t.programs()[1]:env[name]=t.execute(program,env)
    return t.convert(t.execute(t.programs()[2],env))

def certify(angles):
    start=time.monotonic()
    t.FACTORS[:]=[t.PU,t.PV,t.PW,PR,PR-2]
    for ell in sorted(set(angles)):
        t.FACTORS.append(PR+t.ONE.mul_ground(t.ALG.convert(sp.Rational(6,(ell-1)*(ell+2)))))
    results=[]
    for a in [0,1]:
        for b in [0,1]:
            original=evaluate(environment(angles,a,b))
            reverse=evaluate(environment((angles[1],angles[0],angles[2]),a,b,True))
            difference=original-reverse
            assert not difference.numer,'Literal bare source violates parent exchange'
            record=dict(stage='literal_bare_exchange',angles=angles,basis=[a,b],
                        exact_numerator_zero=True,source_sha256=t.source_sha256(),
                        status='EXACT_RATIONAL_IDENTITY_VERIFIED',seconds=time.monotonic()-start)
            print(json.dumps(record,sort_keys=True),flush=True)
            with open(Path(__file__).resolve().parents[1]/'theory/research_v9/SOURCE_BARE_EXCHANGE_IDENTITIES.jsonl','a') as artifact:
                artifact.write(json.dumps(record,sort_keys=True)+'\n')
            results.append(record)
    return results

if __name__=='__main__':
    for angles in [(2,2,4),(2,4,2)]:certify(angles)
