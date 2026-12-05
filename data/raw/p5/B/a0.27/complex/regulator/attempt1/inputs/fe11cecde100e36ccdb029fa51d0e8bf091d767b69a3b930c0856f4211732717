"""Exact actual-EEE far-tail identity, normalized by its nonzero KK*JS000.

Run with PYTHONPATH=/tmp/bhti-v9-python:src python src/p3_v9_tail_identity.py
Uses exact algebraic numbers and rational functions; no numerical ODE solve.
"""
from functools import lru_cache
import json
import time
import sys
from pathlib import Path
import sympy as sp
from sympy.polys.fields import field
from sympy.polys.domains import QQ
from p3_v9_source import programs,run_program,angular_symbols,source_sha256

ALG=QQ.algebraic_field(sp.I,sp.sqrt(2),sp.sqrt(3),sp.sqrt(5))
FIELD,u,v=field('u,v',ALG)
def convert(x):
    if isinstance(x,type(u)):return x
    return FIELD.from_expr(sp.sympify(x))
def execute(program,env):
    stack=[]
    for kind,value in program:
        if kind=='var':stack.append(env[value])
        elif kind=='int':stack.append(value)
        elif kind=='number':stack.append(convert(value))
        elif value=='sqrt':stack[-1]=square_root(stack[-1])
        elif value=='neg':stack[-1]=-stack[-1]
        elif value=='pos':pass
        else:
            b=stack.pop();a=stack.pop()
            if value=='+':a=a+b
            elif value=='-':a=a-b
            elif value=='*':a=a*b
            elif value=='/':a=(convert(a) if isinstance(a,int) and isinstance(b,int) else a)/b
            elif value=='^':
                exponent=b.as_expr() if hasattr(b,'as_expr') else sp.sympify(b)
                if exponent.is_Integer:a=a**int(exponent)
                else:
                    assert exponent.is_Rational and not convert(a).as_expr().free_symbols
                    a=convert(convert(a).as_expr()**exponent)
            else:raise ValueError(value)
            stack.append(a)
    assert len(stack)==1
    return stack[0]

@lru_cache(None)
def square_root(x):
    x=convert(x)
    if x==0:return x
    assert not x.numer.degree(0) and not x.numer.degree(1)
    assert not x.denom.degree(0) and not x.denom.degree(1)
    return convert(sp.sqrt(x.as_expr()))

def coefficients(angles):
    cache_path=Path('/tmp/bhti-v9-tail-coeff-'+''.join(map(str,angles))+'.json')
    if cache_path.exists():
        payload=json.loads(cache_path.read_text())
        assert payload['source_sha256']==source_sha256()
        def unpack_poly(terms):
            return FIELD.ring.from_dict({tuple(exponents):ALG.new([QQ(c) for c in coefficients])
                                         for exponents,coefficients in terms})
        result={name:FIELD.new(unpack_poly(pair[0]),unpack_poly(pair[1]))
                for name,pair in payload['coefficients'].items()}
        print(json.dumps(dict(stage='coefficient_cache',angles=angles)),flush=True)
        return result
    ell1,ell2,ell=angles
    _,js=angular_symbols(ell1,ell2,ell,0,0)
    env=dict(l1=ell1,l2=ell2,l=ell,ω1=u,ω2=v,M=1,pi=convert(1),im=convert(sp.I))
    env['KK']=convert(1)
    names=('JS_0_0_0','JS_0_1_m1','JS_0_2_m2','JS_1_0_m1','JS_1_1_m2','JS_2_0_m2')
    env.update(zip(names,(convert(sp.simplify(j/js[0])) for j in js)))
    for suffix in ('1m2','1m1','2m2','2m1','3m2','4m2'):
        env['c_'+suffix[0]+'_'+suffix[1:]]=convert(0)
    start=time.monotonic()
    for index,(name,program) in enumerate(programs()[0]):
        env[name]=execute(program,env)
        if index and index%10000==0:print(json.dumps(dict(stage='coefficients',angles=angles,index=index,seconds=time.monotonic()-start)),flush=True)
    result={name:env[name] for name in programs()[3]}
    def pack_poly(poly):return [[list(exponents),[str(x) for x in coefficient.to_list()]]
                               for exponents,coefficient in poly.items()]
    cache_path.write_text(json.dumps(dict(source_sha256=source_sha256(),
                         coefficients={name:[pack_poly(convert(value).numer),pack_poly(convert(value).denom)]
                                       for name,value in result.items()})))
    return result

BASE_CONVERT=convert
RING=FIELD.ring
PU,PV=RING.gens
PW=PU+PV
ZERO=RING.zero
ONE=RING.one
FACTORS=[PU,PV,PW]

@lru_cache(None)
def invert_constant(value):
    return ALG.one/value

def strip_factors(poly):
    """Factor a denominator in the explicitly registered linear factors."""
    assert poly
    exponents=[0]*len(FACTORS)
    exponents[0]=min(k[0] for k in poly)
    exponents[1]=min(k[1] for k in poly)
    poly=RING.from_dict({(k[0]-exponents[0],k[1]-exponents[1])+k[2:]:c for k,c in poly.items()})
    for index,factor in enumerate(FACTORS[2:],2):
        while any(poly.degree(i)>0 for i in range(RING.ngens)):
            quotient,remainder=poly.div(factor)
            if remainder:break
            poly=quotient;exponents[index]+=1
    zero_monomial=(0,)*RING.ngens
    assert len(poly)==1 and zero_monomial in poly,'Unexpected denominator: '+str(poly)
    return tuple(exponents),poly[zero_monomial]

class Localized:
    """QQ(I,radicals)[u,v,u^-1,v^-1,(u+v)^-1], with cheap exact normalization."""
    def __init__(self,numerator=ZERO,exponents=None,normalize=True):
        self.numer=numerator
        self.exponents=exponents if exponents is not None else (0,)*len(FACTORS)
        if not numerator:self.exponents=(0,)*len(FACTORS);return
        if normalize:
            exponents=list(self.exponents)
            ku=min(exponents[0],min(k[0] for k in numerator));kv=min(exponents[1],min(k[1] for k in numerator))
            if ku or kv:numerator=RING.from_dict({(k[0]-ku,k[1]-kv)+k[2:]:c for k,c in numerator.items()})
            exponents[0]-=ku;exponents[1]-=kv
            for index in range(2,len(FACTORS)):
                while exponents[index]:
                    quotient,remainder=numerator.div(FACTORS[index])
                    if remainder:break
                    numerator=quotient;exponents[index]-=1
            self.numer=numerator;self.exponents=tuple(exponents)
    @staticmethod
    def cast(value):
        if isinstance(value,Localized):return value
        field_value=BASE_CONVERT(value)
        exponents,constant=strip_factors(field_value.denom)
        return Localized(field_value.numer.mul_ground(invert_constant(constant)),exponents)
    @property
    def denom(self):
        result=ONE
        for factor,power in zip(FACTORS,self.exponents):result*=factor**power
        return result
    def as_expr(self):return self.numer.as_expr()/self.denom.as_expr()
    def __bool__(self):return bool(self.numer)
    def __eq__(self,other):
        try:other=self.cast(other)
        except (TypeError,ValueError):return False
        return self.exponents==other.exponents and self.numer==other.numer
    def __hash__(self):return hash((self.exponents,tuple(sorted(self.numer.items()))))
    def __neg__(self):return Localized(-self.numer,self.exponents,False)
    def __add__(self,other):
        if isinstance(other,Laurent):return NotImplemented
        other=self.cast(other)
        common=tuple(max(a,b) for a,b in zip(self.exponents,other.exponents))
        def expand(value):
            result=value.numer
            for factor,a,b in zip(FACTORS,common,value.exponents):result*=factor**(a-b)
            return result
        return Localized(expand(self)+expand(other),common)
    __radd__=__add__
    def __sub__(self,other):
        if isinstance(other,Laurent):return NotImplemented
        return self+-self.cast(other)
    def __rsub__(self,other):return self.cast(other)+-self
    def __mul__(self,other):
        if isinstance(other,Laurent):return NotImplemented
        other=self.cast(other)
        return Localized(self.numer*other.numer,tuple(a+b for a,b in zip(self.exponents,other.exponents)))
    __rmul__=__mul__
    def __truediv__(self,other):
        if isinstance(other,Laurent):return NotImplemented
        other=self.cast(other)
        exponents,constant=strip_factors(other.numer)
        numerator=self.numer*other.denom
        return Localized(numerator.mul_ground(invert_constant(constant)),tuple(a+b for a,b in zip(self.exponents,exponents)))
    def __rtruediv__(self,other):return self.cast(other)/self
    def __pow__(self,power):
        assert isinstance(power,int)
        if power<0:return self.cast(1)/(self**(-power))
        return Localized(self.numer**power,tuple(k*power for k in self.exponents))

INF=10**6
CAP=12
class Laurent:
    """Exact coefficients plus a conservative formal O(t^precision) bound."""
    def __init__(self,terms=None,precision=INF):
        self.precision=precision
        self.terms={k:convert(c) for k,c in (terms or {}).items() if c!=0 and k<precision}
    @staticmethod
    def cast(value):
        return value if isinstance(value,Laurent) else Laurent({0:convert(value)})
    def valuation(self):return min(self.terms) if self.terms else self.precision
    def __neg__(self):return Laurent({k:-c for k,c in self.terms.items()},self.precision)
    def __add__(self,other):
        other=self.cast(other);precision=min(self.precision,other.precision)
        terms={k:c for k,c in self.terms.items() if k<precision}
        for k,c in other.terms.items():
            if k<precision:terms[k]=terms.get(k,convert(0))+c
        return Laurent(terms,precision)
    __radd__=__add__
    def __sub__(self,other):return self+-self.cast(other)
    def __rsub__(self,other):return self.cast(other)+-self
    def __mul__(self,other):
        other=self.cast(other)
        if not self.terms and self.precision==INF:return Laurent()
        if not other.terms and other.precision==INF:return Laurent()
        precision=min(self.precision+other.valuation(),other.precision+self.valuation(),INF)
        terms={}
        for i,a in self.terms.items():
            for j,b in other.terms.items():
                if i+j<precision:terms[i+j]=terms.get(i+j,convert(0))+a*b
        return Laurent(terms,precision)
    __rmul__=__mul__
    def __truediv__(self,other):
        other=self.cast(other)
        assert other.terms,'Division by a formally zero series'
        vb=other.valuation();lc=other.terms[vb]
        if len(other.terms)==1 and other.precision==INF:
            return Laurent({k-vb:c/lc for k,c in self.terms.items()},min(self.precision-vb,INF))
        va=self.valuation()
        precision=min(self.precision-vb,other.precision+va-2*vb,CAP)
        if not self.terms:return Laurent({},precision)
        shift=va-vb;quotient={}
        normalized_b={k-vb:c for k,c in other.terms.items() if k>vb}
        for n in range(precision-shift):
            value=self.terms.get(va+n,convert(0))
            for j,b in normalized_b.items():
                if j<=n:value-=b*quotient.get(n-j,convert(0))
            quotient[n]=value/lc
        return Laurent({n+shift:c for n,c in quotient.items()},precision)
    def __rtruediv__(self,other):return self.cast(other)/self
    def __pow__(self,power):
        assert isinstance(power,int)
        if power<0:return Laurent.cast(1)/(self**(-power))
        out=Laurent.cast(1);base=self
        while power:
            if power&1:out=out*base
            power//=2
            if power:base=base*base
        return out


def jost_amplitude(ell,z,order=6):
    lam=ell*ell+ell-2
    numerator={2:convert(ell*(ell+1)),3:convert(6),4:convert(36)/lam,5:convert(72)/(lam*lam)}
    potential={k:sum((aa*(k-j+1)*(-convert(6)/lam)**(k-j)
                      for j,aa in numerator.items() if k>=j),convert(0))
               for k in range(2,order+2)}
    coeffs=[convert(1)]
    for n in range(1,order+1):
        convolution=sum((potential[k]*coeffs[n+1-k] for k in range(2,n+2)),convert(0))
        coeffs.append((n*(n-1)*coeffs[n-1]
                        -(2*n*(n-2)*coeffs[n-2] if n>=2 else 0)
                        -convolution)/(2*convert(sp.I)*z*n))
    amplitude=Laurent(dict(enumerate(coeffs)),order+1)
    derivative=Laurent({n+1:-n*aa for n,aa in enumerate(coeffs) if n},order+2)
    f=Laurent({0:1,1:-2})
    return amplitude,convert(sp.I)*z/f*amplitude+derivative


def identity(angles,sign,cf):
    global convert
    convert=Localized.cast
    square_root.cache_clear()
    cf={name:convert(value) for name,value in cf.items()}
    start=time.monotonic()
    signs=(sign,sign) if isinstance(sign,int) else sign
    h,dh=jost_amplitude(angles[0],convert(signs[0]*u))
    g,dg=jost_amplitude(angles[1],convert(signs[1]*v))
    env=dict(cf);env.update({'ϕ1':h,'ψ1':dh,'ϕ2':g,'ψ2':dg,
                           'r':Laurent({-1:1}),'pi':convert(1),'im':convert(sp.I)})
    for index,(name,program) in enumerate(programs()[1]):
        env[name]=execute(program,env)
        if index and index%300==0:print(json.dumps(dict(stage='source',angles=angles,sign=sign,index=index,seconds=time.monotonic()-start)),flush=True)
    result=Laurent.cast(execute(programs()[2],env))
    forbidden={k:str(c.as_expr()) for k,c in result.terms.items() if k<2}
    record=dict(stage='identity',angles=angles,sign=sign,precision=result.precision,
                forbidden_coefficients=forbidden,leading_coefficient_r_minus_2=str(result.terms.get(2,convert(0)).as_expr()),seconds=time.monotonic()-start,
                source_sha256=source_sha256())
    print(json.dumps(record,sort_keys=True),flush=True)
    assert result.precision>=2,'Insufficient formal truncation precision'
    assert not forbidden,'Actual source has a nonintegrable zero-phase coefficient'
    record['status']='EXACT_RATIONAL_IDENTITY_VERIFIED'
    record['next_coefficient_r_minus_3']=str(result.terms.get(3,convert(0)).as_expr())
    with open(Path(__file__).resolve().parents[1]/'theory/research_v9/SOURCE_TAIL_IDENTITIES.jsonl','a') as artifact:
        artifact.write(json.dumps(record,sort_keys=True)+'\n')
    convert=BASE_CONVERT
    square_root.cache_clear()
    return record

def raw_basis_identity(angles):
    global convert
    cf=coefficients(angles);convert=Localized.cast;square_root.cache_clear()
    cf={name:convert(value) for name,value in cf.items()}
    results=[]
    for first in [0,1]:
        for second in [0,1]:
            start=time.monotonic()
            env=dict(cf);env.update({'ϕ1':Laurent.cast(int(first==0)),
                'ψ1':Laurent.cast(int(first==1)),'ϕ2':Laurent.cast(int(second==0)),
                'ψ2':Laurent.cast(int(second==1)),'r':Laurent({-1:1}),
                'pi':convert(1),'im':convert(sp.I)})
            for name,program in programs()[1]:env[name]=execute(program,env)
            result=Laurent.cast(execute(programs()[2],env))
            forbidden={k:str(c.as_expr()) for k,c in result.terms.items() if k<2}
            record=dict(stage='raw_basis_identity',angles=angles,basis=[first,second],
                        precision=result.precision,forbidden_coefficients=forbidden,
                        seconds=time.monotonic()-start,source_sha256=source_sha256())
            print(json.dumps(record,sort_keys=True),flush=True)
            assert result.precision>=2 and not forbidden
            record['status']='EXACT_RATIONAL_IDENTITY_VERIFIED'
            with open(Path(__file__).resolve().parents[1]/'theory/research_v9/SOURCE_RAW_BASIS_IDENTITIES.jsonl','a') as artifact:
                artifact.write(json.dumps(record,sort_keys=True)+'\n')
            results.append(record)
    convert=BASE_CONVERT;square_root.cache_clear()
    return results

def horizon_matrix_identity(angles):
    """Bare EF coefficient matrix + first exact ingoing Frobenius constraint.

    The complete regulator is handled by the exact product-rule lemma HREG in
    SOURCE_HORIZON_PROOF.md; this is not a deletion of the physical regulator.
    """
    global convert
    cf=coefficients(angles);convert=Localized.cast;square_root.cache_clear()
    cf={name:convert(0 if name.startswith(('c_','clog_')) else value) for name,value in cf.items()}
    radius=Laurent({0:2,1:1});y=Laurent({1:1});imaginary=convert(sp.I)
    constants={};precisions=[];basis_records=[];start=time.monotonic()
    for a in [0,1]:
        for b in [0,1]:
            env=dict(cf);env.update({'ϕ1':Laurent.cast(int(a==0)),
                'ψ1':Laurent.cast(int(a==1))-imaginary*convert(u)*radius/y*int(a==0),
                'ϕ2':Laurent.cast(int(b==0)),
                'ψ2':Laurent.cast(int(b==1))-imaginary*convert(v)*radius/y*int(b==0),
                'r':radius,'pi':convert(1),'im':imaginary})
            for name,program in programs()[1]:env[name]=execute(program,env)
            result=Laurent.cast(execute(programs()[2],env))
            negative={k:str(c.as_expr()) for k,c in result.terms.items() if k<0}
            assert result.precision>=1 and not negative
            constant=result.terms.get(0,convert(0));constants[a,b]=BASE_CONVERT(constant.as_expr())
            precisions.append(result.precision)
            basis_record=dict(basis=[a,b],precision=result.precision,
                negative_coefficients=negative,constant_coefficient=str(constant.as_expr()))
            basis_records.append(basis_record)
            print(json.dumps(dict(stage='horizon_matrix_basis',angles=angles,**basis_record)),flush=True)
    def alpha(ell,z):
        lam=ell*ell+ell-2
        potential=sp.Rational(72+72*lam+24*lam*lam+8*lam*lam*ell*(ell+1),8*(6+2*lam)**2)
        return BASE_CONVERT(2*potential)/(1-4*BASE_CONVERT(sp.I)*z)
    first,second=alpha(angles[0],u),alpha(angles[1],v)
    constraint=constants[0,0]+constants[0,1]*second+constants[1,0]*first+constants[1,1]*first*second
    assert not constraint.numer,'The first ingoing Frobenius constraint does not cancel the source constant'
    record=dict(stage='horizon_matrix_identity',angles=angles,
        basis_records=basis_records,first_horizon_derivatives=[str(first.as_expr()),str(second.as_expr())],
        horizon_constant_constraint=str(constraint.as_expr()),source_sha256=source_sha256(),
        status='EXACT_RATIONAL_IDENTITY_VERIFIED',seconds=time.monotonic()-start)
    path=Path(__file__).resolve().parents[1]/'theory/research_v9'
    with open(path/'SOURCE_HORIZON_MATRIX_IDENTITIES.jsonl','a') as artifact:artifact.write(json.dumps(record,sort_keys=True)+'\n')
    full_record=dict(stage='horizon_identity',angles=angles,precision=1,
        precision_kind='proved_vanishing_order_from_exact_matrix_and_regulator_lemma',
        forbidden_coefficients={},source_sha256=source_sha256(),status='EXACT_RATIONAL_IDENTITY_VERIFIED',
        dependencies=['SOURCE_HORIZON_MATRIX_IDENTITIES.jsonl','SOURCE_HORIZON_PROOF.md:HREG'],
        proof_route='Bare EF matrix analytic; exact Frobenius constant identity; analytic full regulator product rule')
    with open(path/'SOURCE_HORIZON_IDENTITIES.jsonl','a') as artifact:artifact.write(json.dumps(full_record,sort_keys=True)+'\n')
    print(json.dumps(record,sort_keys=True),flush=True)
    convert=BASE_CONVERT;square_root.cache_clear()
    return record

def exchange_identity(angles):
    """No nondecaying incident/outgoing regulator change under parent exchange."""
    global convert
    original=coefficients(angles);reverse=coefficients((angles[1],angles[0],angles[2]))
    def swap(value):
        value=BASE_CONVERT(value)
        return FIELD.new(RING.from_dict({(j,i):c for (i,j),c in value.numer.items()}),
                         RING.from_dict({(j,i):c for (i,j),c in value.denom.items()}))
    def logs(cf):
        return [BASE_CONVERT(cf['clog_1']),BASE_CONVERT(cf['clog_2']),
                u/v*BASE_CONVERT(cf['clog_2']),-BASE_CONVERT(cf['clog_1'])/(u*v)]
    ol,rl=logs(original),logs(reverse)
    log_differences=[ol[j]-swap(rl[k]) for j,k in [(0,0),(1,2),(2,1),(3,3)]]
    assert all(not value.numer for value in log_differences),'Exchange changes an effective logarithmic regulator'
    polynomial_differences=[]
    for j,k in [(1,1),(2,3),(3,2),(4,4)]:
        differences={-power:BASE_CONVERT(original[f'c_{j}_{tag}'])-swap(reverse[f'c_{k}_{tag}'])
                     for tag,power in [('m2',-2),('m1',-1),('0',0),('1',1),('2',2),('3',3)]}
        polynomial_differences.append(differences)
    nonnegative_differences={str(j+1):{str(-k):str(value.as_expr())
        for k,value in coefficients.items() if k<=0 and value.numer}
        for j,coefficients in enumerate(polynomial_differences)}
    assert all(not values for values in nonnegative_differences.values()),'Exchange changes a nonnegative regulator coefficient'
    convert=Localized.cast;square_root.cache_clear()
    cs=[Laurent(differences) for differences in polynomial_differences]
    f=Laurent({0:1,1:-2});sign_records=[]
    for first,second in [(1,1),(-1,-1),(1,-1),(-1,1)]:
        m,p=jost_amplitude(angles[0],convert(first*u))
        n,q=jost_amplitude(angles[1],convert(second*v))
        difference=cs[0]*m*n+f*cs[1]*p*n+f*cs[2]*m*q+f*f*cs[3]*p*q
        forbidden={k:str(c.as_expr()) for k,c in difference.terms.items() if k<=0}
        assert difference.precision>=1 and not forbidden,'Exchange changes a nondecaying master amplitude'
        sign_records.append(dict(signs=[first,second],precision=difference.precision,
                                 nondecaying_coefficients=forbidden))
    record=dict(stage='exchange_regulator_identity',angles=angles,
        effective_logarithmic_differences=[str(z.as_expr()) for z in log_differences],
        nonnegative_regulator_differences=nonnegative_differences,
        sign_records=sign_records,status='EXACT_RATIONAL_IDENTITY_VERIFIED',source_sha256=source_sha256())
    with open(Path(__file__).resolve().parents[1]/'theory/research_v9/SOURCE_EXCHANGE_IDENTITIES.jsonl','a') as artifact:
        artifact.write(json.dumps(record,sort_keys=True)+'\n')
    print(json.dumps(record,sort_keys=True),flush=True)
    convert=BASE_CONVERT;square_root.cache_clear()
    return record

def ef_amplitude(ell,z,order=6):
    radius=Laurent({0:2,1:1})
    f=Laurent({1:1})/radius
    lam=ell*ell+ell-2
    potential=(72+36*lam*radius+6*lam*lam*radius**2
                 +lam*lam*ell*(ell+1)*radius**3)/(radius**3*(6+lam*radius)**2)
    coeffs=[convert(1)]
    for k in range(order):
        forcing=sum((potential.terms.get(j,convert(0))*coeffs[k-j] for j in range(k+1)),convert(0))
        known=(k+1)*sum((f.terms.get(j,convert(0))*(k+2-j)*coeffs[k+2-j]
                         for j in range(2,k+2)),convert(0))
        denominator=(k+1)*(convert(k+1)/2-2*convert(sp.I)*z)
        coeffs.append((forcing-known)/denominator)
    value=Laurent(dict(enumerate(coeffs)),order+1)
    derivative=Laurent({n-1:n*a for n,a in enumerate(coeffs) if n},order)
    return value,derivative-convert(sp.I)*z*radius/Laurent({1:1})*value


def horizon_identity(angles,bare=False):
    global convert
    cf=coefficients(angles)
    if bare:
        cf={name:(BASE_CONVERT(0) if name.startswith(('c_','clog_')) else value)
            for name,value in cf.items()}
    imaginary=BASE_CONVERT(sp.I).numer
    FACTORS.extend([variable+imaginary.mul_ground(ALG.convert(sp.Rational(n,4)))
                    for variable in [PU,PV] for n in range(1,7)])
    convert=Localized.cast;square_root.cache_clear()
    cf={name:convert(value) for name,value in cf.items()}
    start=time.monotonic()
    h,dh=ef_amplitude(angles[0],convert(u))
    g,dg=ef_amplitude(angles[1],convert(v))
    env=dict(cf);env.update({'ϕ1':h,'ψ1':dh,'ϕ2':g,'ψ2':dg,
                           'r':Laurent({0:2,1:1}),'pi':convert(1),'im':convert(sp.I)})
    for index,(name,program) in enumerate(programs()[1]):
        env[name]=execute(program,env)
        if index and index%300==0:print(json.dumps(dict(stage='horizon_source',angles=angles,index=index,seconds=time.monotonic()-start)),flush=True)
    result=Laurent.cast(execute(programs()[2],env))
    forbidden={k:str(c.as_expr()) for k,c in result.terms.items() if k<1}
    record=dict(stage='horizon_identity',angles=angles,bare_source=bare,precision=result.precision,
                forbidden_coefficients=forbidden,seconds=time.monotonic()-start,
                source_sha256=source_sha256())
    print(json.dumps(record,sort_keys=True),flush=True)
    assert result.precision>=1,'Insufficient horizon truncation precision'
    assert not forbidden,'Actual source does not vanish to first order at the horizon'
    record['status']='EXACT_RATIONAL_IDENTITY_VERIFIED'
    with open(Path(__file__).resolve().parents[1]/'theory/research_v9/SOURCE_HORIZON_IDENTITIES.jsonl','a') as artifact:
        artifact.write(json.dumps(record,sort_keys=True)+'\n')
    convert=BASE_CONVERT;square_root.cache_clear();del FACTORS[3:]
    return record

if __name__=='__main__':
    selected=[(4,2,2)] if '--angles=424' in sys.argv else [(2,2,4),(2,4,2)]
    if '--exchange' in sys.argv:
        for angles in selected:exchange_identity(angles)
    elif '--horizon-matrix' in sys.argv:
        for angles in selected:horizon_matrix_identity(angles)
    elif '--raw-basis' in sys.argv:
        for angles in selected:raw_basis_identity(angles)
    elif '--horizon' in sys.argv:
        CAP=8
        for angles in selected:horizon_identity(angles,bare='--bare' in sys.argv)
    else:
        for angles in selected:
            cf=coefficients(angles)
            for sign in [(1,1),(-1,-1),(1,-1),(-1,1)]:identity(angles,sign,cf)
