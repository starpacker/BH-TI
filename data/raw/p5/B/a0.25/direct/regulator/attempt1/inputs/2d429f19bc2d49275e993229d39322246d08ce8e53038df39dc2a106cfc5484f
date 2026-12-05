"""Evaluate the complete pinned generated EEE source without altering upstream.

Expressions are parsed to flat reverse Polish programs, avoiding Python's parser
nesting limit. Only the returned, unused ``zq`` closure is omitted. Angular
Wigner symbols are exact SymPy algebraic numbers before backend conversion.
``backend='acb'`` requires python-flint and uses its current precision context.
The programs and run_program permit other numeric rings (e.g. Laurent series).
"""
from functools import lru_cache
from pathlib import Path
import cmath
import hashlib
import re

SOURCE=Path(__file__).resolve().parents[1]/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
PINNED_SHA256='f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327'
TOKEN=re.compile(r'\d+(?:\.\d+)?(?:[eE][+-]?\d+)?|[^\W\d]\w*|[()+*/^\-]',re.UNICODE)
PRECEDENCE={'+':1,'-':1,'*':2,'/':2,'neg':3,'pos':3,'^':4}

def expression_program(expression,factor_names=None,assign_name=None):
    """Julia scalar arithmetic subset, including numeric implicit multiplication."""
    raw=TOKEN.findall(expression)
    if ''.join(raw)!=re.sub(r'\s+','',expression):
        raise ValueError('Unsupported Julia expression: '+expression[:100])
    tokens=[]
    for token in raw:
        if tokens and tokens[-1][0].isdigit() and (token[0].isalpha() or token[0]=='_'):
            tokens.append('*')
        tokens.append(token)
    output=[];ops=[];previous=None
    for token in tokens:
        if token=='sqrt':ops.append(token)
        elif token=='(':ops.append(token)
        elif token==')':
            while ops[-1]!='(':output.append(('op',ops.pop()))
            ops.pop()
            if ops and ops[-1]=='sqrt':output.append(('op',ops.pop()))
        elif token in PRECEDENCE:
            op=token
            if token in ('+','-') and (previous is None or previous in PRECEDENCE or previous=='('):
                op='neg' if token=='-' else 'pos'
            # Prefix unary must not pop a preceding exponent operator.
            if op not in ('neg','pos'):
                while ops and ops[-1] in PRECEDENCE and (PRECEDENCE[ops[-1]]>PRECEDENCE[op] or (PRECEDENCE[ops[-1]]==PRECEDENCE[op] and op!='^')):
                    output.append(('op',ops.pop()))
            ops.append(op)
        elif token[0].isdigit():
            output.append(('int',int(token))) if token.isdigit() else output.append(('number',token))
        else:output.append(('var',token))
        previous=token
    while ops:output.append(('op',ops.pop()))
    return _factor_divisions(output,factor_names,assign_name)

def _factor_divisions(program,factor_names=None,assign_name=None):
    """Divide by scalar factors separately to avoid spurious Acb zero divisors.

    This is an exact field identity: a/(b*c)=(a/b)/c. A rectangular product
    enclosure can contain zero even when every individual factor excludes it.
    The upstream expression and all real algebraic factors remain unchanged.
    Trees are emitted iteratively so deeply nested generated sums remain safe.
    """
    stack=[]
    for kind,value in program:
        if kind!='op':stack.append((kind,value,()));continue
        if value in ('sqrt','neg','pos'):
            stack.append(('op',value,(stack.pop(),)));continue
        right=stack.pop();left=stack.pop()
        if value=='/' and ((right[0]=='op' and right[1] in ('*','^')) or (right[0]=='var' and factor_names is not None and right[1] in factor_names)):
            pending=[right];factors=[]
            while pending:
                node=pending.pop()
                if node[:2]==('op','*'):pending.extend(reversed(node[2]))
                elif node[:2]==('op','^') and node[2][1][0]=='int' and 0<node[2][1][1]<=100:
                    pending.extend([node[2][0]]*node[2][1][1])
                elif node[0]=='var' and factor_names is not None and node[1] in factor_names:pending.append(factor_names[node[1]])
                else:factors.append(node)
            node=left
            for factor in factors:node=('op','/',(node,factor))
            stack.append(node)
        else:stack.append(('op',value,(left,right)))
    if len(stack)!=1:raise ValueError('Invalid scalar program')
    if factor_names is not None and assign_name is not None and ((stack[0][0]=='op' and stack[0][1] in ('*','^')) or stack[0][0]=='var'):
        factor_names[assign_name]=stack[0]
    result=[];pending=[(stack[0],False)]
    while pending:
        node,seen=pending.pop()
        if seen or node[0]!='op':result.append(node[:2])
        else:
            pending.append((node,True))
            pending.extend((child,False) for child in reversed(node[2]))
    return tuple(result)

def run_program(program,env,convert=complex,sqrt=cmath.sqrt):
    """Evaluate flat program; integer divisions enter the selected numeric ring."""
    stack=[]
    for kind,value in program:
        if kind=='var':stack.append(env[value])
        elif kind=='int':stack.append(value)
        elif kind=='number':stack.append(convert(value))
        elif value=='sqrt':stack[-1]=sqrt(stack[-1])
        elif value=='neg':stack[-1]=-stack[-1]
        elif value=='pos':pass
        else:
            b=stack.pop();a=stack.pop()
            if value=='+':a=a+b
            elif value=='-':a=a-b
            elif value=='*':a=a*b
            elif value=='/':a=(convert(a) if isinstance(a,int) and isinstance(b,int) else a)/b
            elif value=='^':a=a**b
            else:raise ValueError(value)
            stack.append(a)
    if len(stack)!=1:raise ValueError('Invalid scalar expression')
    return stack[0]

@lru_cache(None)
def programs():
    if source_sha256()!=PINNED_SHA256:
        raise RuntimeError('EEE generated source differs from the audited pin')
    lines=SOURCE.read_text().splitlines()
    start=next(i for i,s in enumerate(lines) if s.startswith('function source_eee'))
    coefficients=[];source=[];fields=[];factor_names={}
    for line in lines[lines.index('    _ct1 = ω1 ^ 2'):start]:
        if line.startswith('    return'):break
        if ' = ' in line:
            name,expression=line.strip().split(' = ',1)
            coefficients.append((name,expression_program(expression,factor_names,name)))
    result=None;factor_names={}
    for line in lines[start+1:]:
        if line.strip().startswith('return '):result=expression_program(line.strip()[7:],factor_names);break
        if ' = ' in line:
            name,expression=line.strip().split(' = ',1)
            if expression.startswith('cf.'):fields.append(name)
            else:source.append((name,expression_program(expression,factor_names,name)))
    assert result is not None
    return tuple(coefficients),tuple(source),result,tuple(fields)

def source_sha256():return hashlib.sha256(SOURCE.read_bytes()).hexdigest()

def _backend(name):
    if name=='complex':return complex,cmath.sqrt,complex(cmath.pi),1j
    if name=='acb':
        from flint import acb,arb
        return acb,lambda x:acb(x).sqrt(),acb(arb.pi()),acb(0,1)
    if isinstance(name,tuple) and len(name)==4:return name
    raise ValueError('backend must be complex, acb, or (convert,sqrt,pi,i)')

def _algebraic(expr,convert,sqrt):
    """Convert rational radicals recursively, never via a binary64 approximation."""
    import sympy as sp
    if expr.is_Integer:return convert(int(expr))
    if expr.is_Rational:return convert(int(expr.p))/int(expr.q)
    if expr.is_Add:
        return sum((_algebraic(t,convert,sqrt) for t in expr.args),convert(0))
    if expr.is_Mul:
        out=convert(1)
        for t in expr.args:out*= _algebraic(t,convert,sqrt)
        return out
    if expr.is_Pow:
        a,b=expr.args
        if b==sp.Rational(1,2):return sqrt(_algebraic(a,convert,sqrt))
        if b.is_Integer:return _algebraic(a,convert,sqrt)**int(b)
    raise ValueError('Non-radical angular expression: '+str(expr))

@lru_cache(None)
def angular_symbols(l1,l2,l,m1,m2):
    from sympy.physics.wigner import wigner_3j
    spins=((0,0,0),(0,1,-1),(0,2,-2),(1,0,-1),(1,1,-2),(2,0,-2))
    return wigner_3j(l1,l2,l,m1,m2,-m1-m2),tuple(wigner_3j(l1,l2,l,*s) for s in spins)

def coefficients_eee(l1,l2,l,m1,m2,w1,w2,*,backend='complex',**gauge):
    """All coefficients actually read by source_eee, for integer angular labels.

For certified decimal inputs supply strings/acb, not Python float values.
Six free gauge constants default to zero, as in upstream.
"""
    convert,sqrt,pi,imag=_backend(backend)
    angular,js=angular_symbols(l1,l2,l,m1,m2)
    env=dict(l1=l1,l2=l2,l=l,ω1=convert(w1),ω2=convert(w2),M=convert(1),pi=pi,im=imag)
    env['KK']=_algebraic(angular,convert,sqrt)*sqrt(convert((2*l+1)*(2*l1+1)*(2*l2+1))/(4*pi))
    names=('JS_0_0_0','JS_0_1_m1','JS_0_2_m2','JS_1_0_m1','JS_1_1_m2','JS_2_0_m2')
    env.update(zip(names,(_algebraic(x,convert,sqrt) for x in js)))
    for suffix in ('1m2','1m1','2m2','2m1','3m2','4m2'):
        env['c_'+suffix[0]+'_'+suffix[1:]]=convert(gauge.pop('c'+suffix,0))
    if gauge:raise TypeError('Unknown gauge constants: '+str(tuple(gauge)))
    for name,program in programs()[0]:env[name]=run_program(program,env,convert,sqrt)
    result={name:env[name] for name in programs()[3]}
    result['_backend']=backend
    return result

def source_eee(cf,phi1,psi1,phi2,psi2,r):
    """Complete upstream source with arbitrary independent parent values."""
    convert,sqrt,pi,imag=_backend(cf.get('_backend','complex'))
    env=dict(cf);env.update({'ϕ1':phi1,'ψ1':psi1,'ϕ2':phi2,'ψ2':psi2,'r':r,'pi':pi,'im':imag})
    for name,program in programs()[1]:env[name]=run_program(program,env,convert,sqrt)
    return run_program(programs()[2],env,convert,sqrt)
