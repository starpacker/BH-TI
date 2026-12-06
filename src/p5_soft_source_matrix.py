"""Exact pole-cleared complete source for compact-chi soft-output estimates.

This represents Q=omega1*omega2*(omega1+omega2)*M_raw, M_raw=S_reg/f, not a replacement
Einstein source or a claim of zero memory. The compensating factors remain
explicit in the physical output formula and incoming-news weights.
"""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from flint import acb, arb
from p5_campaign import ROOT
from p5_raw_source_matrix import RawSourceMatrix, scalar
from p3_v9_source import angular_symbols, _algebraic, PINNED_SHA256


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def source_record(angles):
    path = ROOT/f"data/raw/p5/raw_source_matrices/{''.join(map(str,angles))}/attempt1/matrix.json"
    record = json.loads(path.read_text())
    if record['source_sha256'] != PINNED_SHA256 or record['angles'] != list(angles):
        raise ValueError('wrong complete physical source')
    if digest(path.parent/'executed_source.py') != record['implementation_sha256']:
        raise ValueError('original exact source compiler changed')
    for name, sha in record['approved_source_bindings'].items():
        if digest(ROOT/name) != sha:
            raise ValueError('approved full-source basis transformation changed')
    if len(record['records']) != 4 or {tuple(r['basis']) for r in record['records']} != {(0, 0), (0, 1), (1, 0), (1, 1)}:
        raise ValueError('complete four-basis Einstein source required')
    for row in record['records']:
        exps = row['denominator_exponents']
        if exps[:2] != [1, 1] or exps[2] not in [0, 1] or exps[-2:] != [0, 0] or row['radial_degree_gap'] < 2:
            raise ValueError('unproved frequency pole/radial source structure')
    return path, record


class SoftSourceMatrix(RawSourceMatrix):
    def __init__(self, angles, magnetic, u, v, convert=acb):
        self.path, self.record = source_record(angles)
        self.convert = convert
        angular, js = angular_symbols(*angles, *magnetic)
        alpha = _algebraic(angular*js[0], convert, lambda x: x.sqrt())
        alpha *= (convert((2*angles[0]+1)*(2*angles[1]+1)*(2*angles[2]+1))/(4*convert(arb.pi()))).sqrt()
        self.rows = []
        for row in self.record['records']:
            exps = row['denominator_exponents']
            groups = {}
            for term in row['numerator']:
                p, q, r = term['powers']
                groups.setdefault(r, {}).setdefault(p, {})[q] = convert(scalar(term['real'], term['imag']))
            coefficients = {}
            for r, polynomial in groups.items():
                value = convert(0)
                for p in range(max(polynomial), -1, -1):
                    sub = polynomial.get(p, {})
                    inner = convert(0)
                    for q in range(max(sub, default=0), -1, -1):
                        inner = inner*v+sub.get(q, convert(0))
                    value = value*u+inner
                # Multiplication byu*v*s removes the two parent divisors
                # exactly and leaves s^(1-v_out), a nonnegative power.
                value *= alpha*(u+v)**(1-exps[2])
                degree = sum(exps[3:7])-r
                if degree < 2:
                    raise ValueError('source coefficient no longer decays as r^-2')
                coefficients[degree] = value
            self.rows.append((row['basis'], coefficients, exps[4:7]))


def leading_branch_polynomials(angles):
    """Exact r^-2 plane-wave coefficients, before the common angular factor.

sigma=-1/+1 denotes the incoming/outgoing physical radial derivative
psi≈i*sigma*omega*phi. No reflection coefficient is fitted or set to1.
"""
    import sympy as s
    _, record = source_record(angles)
    u, v = s.symbols('u v', real=True)
    result = {sig: s.Integer(0) for sig in [(-1, -1), (-1, 1), (1, -1), (1, 1)]}
    for row in record['records']:
        exps = row['denominator_exponents']
        leading_degree = sum(exps[3:7])-2
        polynomial = s.Integer(0)
        for term in row['numerator']:
            p, q, r = term['powers']
            if r == leading_degree:
                coefficient = s.Rational(term['real'])+s.I*s.Rational(term['imag'])
                polynomial += coefficient*u**p*v**q
        polynomial *= (u+v)**(1-exps[2])/s.Integer(2**exps[5]*3**exps[6])
        a, b = row['basis']
        for sig in result:
            result[sig] += polynomial*(s.I*sig[0]*u)**a*(s.I*sig[1]*v)**b
    return {sig: s.factor(value) for sig, value in result.items()}
