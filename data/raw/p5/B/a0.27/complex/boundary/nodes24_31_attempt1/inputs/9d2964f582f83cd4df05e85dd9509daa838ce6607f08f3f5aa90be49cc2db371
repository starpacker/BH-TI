"""Exact dependency audit of frequency denominators in the pinned generated EEE source.

This audits expression denominators, not source asymptotic cancellations. No ODE run.
Run: python src/p3_v9_source_structure.py
"""
from pathlib import Path
import re
import sys
import json
import sympy as sp

sys.setrecursionlimit(20000)
ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
TOKEN = re.compile(r'\d+(?:\.\d+)?|[^\W\d]\w*|[-+*/^(),]', re.UNICODE)


def parse_expression(expr, line, denominators):
    tokens = TOKEN.findall(re.sub(r'(\d)(?=[A-Za-z_ω])', r'\1*', expr))
    pos = 0
    def parse(min_precedence=0):
        nonlocal pos
        token = tokens[pos]
        pos += 1
        if token in ('+', '-'):
            node = (token, parse(25))
        elif token == '(':
            node = parse()
            assert tokens[pos] == ')'
            pos += 1
        else:
            node = token
            if pos < len(tokens) and tokens[pos] == '(':
                pos += 1
                arg = parse()
                assert tokens[pos] == ')'
                pos += 1
                node = ('call', token, arg)
        while pos < len(tokens):
            op = tokens[pos]
            prec = {'+': 10, '-': 10, '*': 20, '/': 20, '^': 30}.get(op, 0)
            if prec <= min_precedence:
                break
            pos += 1
            rhs = parse(prec-1 if op == '^' else prec)
            node = (op, node, rhs)
            if op == '/':
                denominators.append((line, rhs))
        return node
    result = parse()
    assert pos == len(tokens), (line, pos, len(tokens), tokens[pos:pos+5])
    return result


def audit(angles):
    definitions, denominators = {}, []
    lines = SOURCE.read_text().splitlines()
    for number, line in enumerate(lines[21:59284], 22):
        if '=' not in line:
            continue
        name, expr = line.strip().split('=', 1)
        assert re.fullmatch(r'[_\w]+', name.strip())
        definitions[name.strip()] = parse_expression(expr.strip(), number, denominators)
    for number, line in enumerate(lines[59324:], 59325):
        stripped = line.strip()
        if stripped.startswith('_t') and ' = ' in stripped:
            name, expr = stripped.split('=', 1)
            definitions[name.strip()] = parse_expression(expr.strip(), number, denominators)
        elif stripped.startswith('return '):
            parse_expression(stripped[7:], number, denominators)
    u, v = sp.symbols('u v')
    cache = {'l1': sp.Integer(angles[0]), 'l2': sp.Integer(angles[1]),
             'l': sp.Integer(angles[2]), 'M': sp.Integer(1), 'im': sp.I,
             'ω1': u, 'ω2': v}
    def evaluate(node):
        if isinstance(node, str):
            if node not in cache:
                cache[node] = evaluate(definitions[node]) if node in definitions else sp.sympify(node)
            return cache[node]
        op = node[0]
        if len(node) == 2:
            return -evaluate(node[1]) if op == '-' else evaluate(node[1])
        if op == 'call':
            assert node[1] == 'sqrt', node[1]
            return sp.sqrt(evaluate(node[2]))
        a, b = evaluate(node[1]), evaluate(node[2])
        if op == '+': return a+b
        if op == '-': return a-b
        if op == '*': return a*b
        if op == '/': return a/b
        if op == '^': return a**b
        raise ValueError(op)
    factors, zero_denominators = {}, []
    for line, denominator in denominators:
        value = sp.factor(evaluate(denominator))
        if value == 0:
            zero_denominators.append(line)
        for factor in sp.Mul.make_args(value):
            if factor.free_symbols.intersection({u, v}):
                if factor.is_Pow:
                    factor = factor.base
                factors.setdefault(str(factor), line)
    return dict(angles=angles, assignments=len(definitions), division_nodes=len(denominators),
                frequency_factors_first_line=factors, zero_denominator_lines=zero_denominators)

def gauge_dependencies():
    from p3_v9_source import programs
    free=('c_1_m2','c_1_m1','c_2_m2','c_2_m1','c_3_m2','c_4_m2')
    dependencies={name:{name} for name in free}
    for name,program in programs()[0]:
        dependencies[name]=set().union(*(dependencies.get(value,set())
                                         for kind,value in program if kind=='var'))
    result={name:sorted(dependencies[name]) for name in programs()[3] if dependencies.get(name)}
    assert all(name.endswith(('_m1','_m2')) for name in result)
    print(json.dumps(dict(free_gauge_dependencies=result),sort_keys=True),flush=True)
    return result

def tail_probe(mixed=False):
    """Falsification only: co-propagating exact-source values, no certified tail claim."""
    import mpmath as m
    from p3_v9_source import coefficients_eee, source_eee
    m.mp.dps = 90
    backend = (m.mpc, m.sqrt, m.pi, m.j)
    def amplitude(ell, z, radius, order=18):
        lam = ell*ell+ell-2
        potential = [m.mpc(0)]*(order+2)
        numerator = {2:ell*(ell+1), 3:6, 4:m.mpf(36)/lam, 5:m.mpf(72)/(lam*lam)}
        for k in range(2, order+2):
            potential[k] = sum((aa*(k-j+1)*(-m.mpf(6)/lam)**(k-j)
                                for j, aa in numerator.items() if k >= j), m.mpc(0))
        coeffs = [m.mpc(1)]
        for n in range(1, order+1):
            convolution = sum((potential[k]*coeffs[n+1-k] for k in range(2, n+2)), m.mpc(0))
            coeffs.append((n*(n-1)*coeffs[n-1]
                            -(2*n*(n-2)*coeffs[n-2] if n >= 2 else 0)
                            -convolution)/(2*m.j*z*n))
        value = sum((aa*radius**(-n) for n, aa in enumerate(coeffs)), m.mpc(0))
        derivative = -sum((n*aa*radius**(-n-1) for n, aa in enumerate(coeffs)), m.mpc(0))
        return value, m.j*z/(1-2/radius)*value+derivative
    for angles, modes in [((2,2,4),(2,2)), ((2,4,2),(-2,4))]:
        cf = coefficients_eee(*angles, *modes, '0.3', '0.5', backend=backend)
        for sign in [1, -1]:
            samples = []
            for integer_radius in [1000, 2000, 4000]:
                radius = m.mpf(integer_radius)
                h, dh = amplitude(angles[0], sign*m.mpf('.3'), radius)
                g, dg = amplitude(angles[1], (-sign if mixed else sign)*m.mpf('.5'), radius)
                value = source_eee(cf, h, dh, g, dg, radius)
                samples.append(dict(r=integer_radius, source=m.nstr(value, 12),
                                    r_squared_source=m.nstr(value*radius*radius, 12)))
            print(json.dumps(dict(status='UNCERTIFIED_ASYMPTOTIC_FALSIFICATION_ONLY',
                                  angles=angles, sign=sign, mixed=mixed, samples=samples)), flush=True)

if __name__ == '__main__':
    if '--gauge-dependencies' in sys.argv:
        gauge_dependencies()
    elif '--tail-probe' in sys.argv or '--mixed-tail-probe' in sys.argv:
        tail_probe(mixed='--mixed-tail-probe' in sys.argv)
    else:
        for angles in [(2, 2, 4), (2, 4, 2), (4, 2, 2)]:
            print(json.dumps(audit(angles), sort_keys=True), flush=True)
