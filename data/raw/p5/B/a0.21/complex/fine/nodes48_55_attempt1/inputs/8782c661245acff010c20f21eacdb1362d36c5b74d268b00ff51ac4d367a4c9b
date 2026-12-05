"""Development of a rigorous incoming-polynomial upper-ray tail bound.

This file is not a completed full-overlap certificate. Its finite formal
series are coupled to Cauchy bounds, never treated as convergent Jost series.
"""
import json
import time
import sys
import hashlib
from pathlib import Path
from flint import acb, arb, ctx
import p3_v9_source as src
import p3_v9_jost_certificate as j

ctx.prec = 384
I = acb(0, 1)
INF = 10**6
CAP = 64


class Series:
    """Finite Laurent jets with rigorously propagated formal precision."""
    def __init__(self, terms=None, precision=INF):
        self.precision = precision
        self.terms = {k: acb(c) for k, c in (terms or {}).items()
                      if k < precision and not acb(c).is_zero()}
    @staticmethod
    def cast(v):
        return v if isinstance(v, Series) else Series({0: v})
    def valuation(self):
        return min(self.terms) if self.terms else self.precision
    def __neg__(self):
        return Series({k: -c for k, c in self.terms.items()}, self.precision)
    def __add__(self, other):
        other = self.cast(other)
        prec = min(self.precision, other.precision)
        out = {k: c for k, c in self.terms.items() if k < prec}
        for k, c in other.terms.items():
            if k < prec:
                out[k] = out.get(k, acb(0))+c
        return Series(out, prec)
    __radd__ = __add__
    def __sub__(self, other):
        return self+-self.cast(other)
    def __rsub__(self, other):
        return self.cast(other)+-self
    def __mul__(self, other):
        other = self.cast(other)
        if ((not self.terms and self.precision == INF)
                or (not other.terms and other.precision == INF)):
            return Series()
        prec = min(self.precision+other.valuation(), other.precision+self.valuation(), INF)
        out = {}
        for k, a in self.terms.items():
            for l, b in other.terms.items():
                if k+l < prec:
                    out[k+l] = out.get(k+l, acb(0))+a*b
        return Series(out, prec)
    __rmul__ = __mul__
    def __truediv__(self, other):
        other = self.cast(other)
        if not other.terms:
            raise ZeroDivisionError('zero Laurent series')
        vb = other.valuation()
        lc = other.terms[vb]
        if lc.contains(0):
            raise ArithmeticError('indeterminate Laurent valuation')
        if len(other.terms) == 1 and other.precision == INF:
            return Series({k-vb: c/lc for k, c in self.terms.items()}, min(self.precision-vb, INF))
        va = self.valuation()
        prec = min(self.precision-vb, other.precision+va-2*vb, CAP)
        if not self.terms:
            return Series({}, prec)
        shift = va-vb
        out = {}
        for n in range(prec-shift):
            value = self.terms.get(va+n, acb(0))
            for k, b in other.terms.items():
                if vb < k <= vb+n:
                    value -= b*out.get(n-k+vb, acb(0))
            out[n] = value/lc
        return Series({k+shift: c for k, c in out.items()}, prec)
    def __rtruediv__(self, other):
        return self.cast(other)/self
    def __pow__(self, power):
        if not isinstance(power, int):
            raise TypeError('noninteger Laurent power')
        if power < 0:
            return self.cast(1)/(self**(-power))
        out = self.cast(1)
        base = self
        while power:
            if power & 1:
                out *= base
            power //= 2
            if power:
                base *= base
        return out


def incoming_coefficients(z, N=10):
    U = [acb(0)]*(N+2)
    for k in range(N):
        U[k+2] = acb(arb(14)/3)*(-1)**k*(k+1)*(arb(3)/2)**k
    U[2] += arb(4)/3
    U[3] += 2
    a = [acb(1)]
    for n in range(1, N+1):
        s = sum((U[k]*a[n+1-k] for k in range(2, n+2)), acb(0))
        a.append((n*(n-1)*a[n-1]-(2*n*(n-2)*a[n-2] if n >= 2 else 0)-s)/(-2*I*z*n))
    return a


def polyval(a, w):
    out = a[-1]
    for x in reversed(a[:-1]):
        out = out*w+x
    return out


def expression(cf, a, b, aa, ab, w, label):
    """E,B,C,D in S = E n1 n2+B n1 e2+C e1 n2+D e1 e2."""
    f = 1-2*w
    pa = polyval(aa, w)
    pb = polyval(ab, w)
    pra = sum((-k*c*w**(k+1) for k, c in enumerate(aa) if k), 0)
    prb = sum((-k*c*w**(k+1) for k, c in enumerate(ab) if k), 0)
    ka = f*pra/pa
    kb = f*prb/pb
    if label == 'E':
        return src.source_eee(cf, pa, pra-I*a*pa/f, pb, prb-I*b*pb/f, 1/w)/pa/pb
    if label == 'B':
        return src.source_eee(cf, 1, (ka-I*a)/f, 0, 1/f, 1/w)
    if label == 'C':
        return src.source_eee(cf, 0, 1/f, 1, (kb-I*b)/f, 1/w)
    if label == 'D':
        return src.source_eee(cf, 0, 1/f, 0, 1/f, 1/w)
    raise ValueError(label)


def prepare(out=None, cap=64, arcs=128):
    """Compute Laurent enclosures and boundary majorants; no tail claim yet."""
    global CAP
    CAP = cap
    start = time.time()
    root = Path(__file__).resolve().parents[1]
    cert = json.loads((root/'data/raw/p3/v9/jost_certificate_final.json').read_text())
    pair = cert['center_binary']
    c = acb(arb(int(pair[0][0]))*arb(2)**int(pair[0][1]), arb(int(pair[1][0]))*arb(2)**int(pair[1][1]))
    rho = arb(cert['radius'])
    q = acb(arb(c.real.mid(), j.up(rho+c.real.rad())),
            arb(c.imag.mid(), j.up(rho+c.imag.rad())))
    a = acb(arb(1)/4)
    b = q-a
    cf = src.coefficients_eee(2, 2, 4, 2, 2, a, b, backend='acb')
    aa = incoming_coefficients(a)
    ab = incoming_coefficients(b)
    R = arb(1)/30
    deltas = [sum((j.az(c)*R**k for k, c in enumerate(v) if k), arb(0)) for v in (aa, ab)]
    if not all(d < 1 for d in deltas):
        raise ArithmeticError('P has a possible disk zero')
    result = dict(status='TAIL_BOUND_PREPARATION_ONLY', radius=str(R),
                  source_sha256=src.source_sha256(),
                  pole_certificate_sha256=hashlib.sha256((root/'data/raw/p3/v9/jost_certificate_final.json').read_bytes()).hexdigest(),
                  q_center_binary=pair, q_box=str(q), a='1/4',
                  incoming_polynomial_order=10, series_cap=cap, circle_arcs=arcs,
                  P_disk_deltas=[str(d) for d in deltas], jets={})
    for label in 'EBCD':
        jet = expression(cf, a, b, aa, ab, Series({1: 1}), label)
        val = jet.valuation()
        # The E negative powers and coefficients0,1 are exactly zero by the
        # separate symbolic identity; do not infer this from small intervals.
        # For B,C,D retain every structurally present term, including tiny balls.
        # All four physical Jost sign identities imply the entire bilinear
        # source matrix is O(w^2): both factored fundamental matrices have
        # invertible constant term, det=−2iz. This separate exact argument
        # justifies discarding these zero coefficients for every label.
        val = 2
        M = arb(0)
        for k in range(arcs):
            theta0 = 2*arb.pi()*k/arcs
            theta = arb(theta0.mid(), j.up(theta0.rad()+arb.pi()/arcs))
            wc = R*(I*theta).exp()
            value = expression(cf, a, b, aa, ab, wc, label)*wc**(-val)
            if not value.is_finite():
                raise ArithmeticError('circle expression enclosure failed '+label+' arc '+str(k))
            M = max(M, j.az(value))
        record = dict(valuation_lower=val, precision=jet.precision,
                      cauchy_bound=str(j.up(M)),
                      coefficients={str(k): str(v) for k, v in jet.terms.items() if k >= val})
        result['jets'][label] = record
        print(json.dumps(dict(stage='tail_expression', label=label, valuation=val, precision=jet.precision, M=str(M), elapsed=time.time()-start)), flush=True)
    result['elapsed_seconds'] = time.time()-start
    if out:
        Path(out).write_text(json.dumps(result, indent=2)+'\n')
    return result


def parse_ball(value):
    if value.endswith('j'):
        real, imag = value[:-1].rsplit(' + ', 1)
        return acb(arb(real), arb(imag))
    return acb(arb(value))


def certificate():
    """Absolute infinity tail, using exact four-sign source cancellations.

    No asymptotic-Jost error estimate is needed: P is only an algebraic
    change of variables, and its deviation from the true fields is bounded
    by the forward equation. All source rational jets have analytic Cauchy
    remainders.
    """
    root = Path(__file__).resolve().parents[1]
    prep = json.loads((root/'data/raw/p3/v9/tail_bound_preparation.json').read_text())
    fields = json.loads((root/'data/raw/p3/v9/overlap_finite_T80_fields.json').read_text())
    pole_path = root/'data/raw/p3/v9/jost_certificate_final.json'
    if (prep['source_sha256'] != src.source_sha256()
            or prep['pole_certificate_sha256'] != hashlib.sha256(pole_path.read_bytes()).hexdigest()
            or prep['q_center_binary'] != json.loads(pole_path.read_text())['center_binary']
            or prep['a'] != '1/4' or prep['incoming_polynomial_order'] != 10):
        raise ArithmeticError('tail preparation provenance mismatch')
    identities = [json.loads(s) for s in (root/'theory/research_v9/SOURCE_TAIL_IDENTITIES.jsonl').read_text().splitlines()]
    signs = {tuple(rec['sign']) for rec in identities
             if rec['angles'] == [2, 2, 4] and rec.get('status') == 'EXACT_RATIONAL_IDENTITY_VERIFIED'
             and not rec['forbidden_coefficients'] and rec['precision'] >= 2
             and rec['source_sha256'] == src.source_sha256()}
    if signs != {(1, 1), (1, -1), (-1, 1), (-1, -1)}:
        raise ArithmeticError('missing exact four-sign source identities')
    if fields['status'] != 'CERTIFIED_LINEAR_FIELDS' or fields['source_sha256'] != src.source_sha256():
        raise ArithmeticError('uncertified input fields')
    T = arb(fields['T'])
    q = parse_ball(fields['q_box'])
    a = acb(arb(1)/4)
    if not parse_ball(fields['a']).is_exact() or parse_ball(fields['a']) != a:
        raise ArithmeticError('different parent frequency')
    b = q-a
    JV = 20/T+1/T**2
    normbounds = []
    errorbounds = []
    details = []
    for freq, name in [(a, 'a'), (b, 'b')]:
        state = [parse_ball(s) for s in fields['parent_'+name+'_state_at_top']]
        N = j.up(j.norm(state)*(3*JV).exp())
        kappa = j.up(0)+2*(freq.real.lower()-2*j.az(freq)/T)
        if not kappa > (1+2/T)/3:
            raise ArithmeticError('weighted forward damping failed')
        # p_t=iU n−2ω a p; |p|≤|p(T)|+N sup|U|/kappa.
        pm = j.up(j.az(state[1])+N*(20/T**2+2/T**3)/kappa)
        coeff = incoming_coefficients(freq)
        delta = sum((j.az(c)/T**k for k, c in enumerate(coeff) if k), arb(0))
        derivative = sum((k*j.az(c)/T**(k+1) for k, c in enumerate(coeff) if k), arb(0))
        if not delta < 1:
            raise ArithmeticError('P zero on upper tail possible')
        km = j.up((1+2/T)*derivative/(1-delta))
        em = j.up(pm+km*N)
        normbounds.append(N)
        errorbounds.append(em)
        details.append(dict(parent=name, norm_bound=str(N), damping_lower=str(kappa.lower()),
                            p_bound=str(pm), k_bound=str(km), e_bound=str(em)))
    integrated = {}
    R = arb(prep['radius'])
    if not T*R > 1:
        raise ArithmeticError('outside Cauchy evaluation disk')
    for label, rec in prep['jets'].items():
        if rec['valuation_lower'] != 2:
            raise ArithmeticError('wrong structural source valuation')
        K = rec['precision']
        value = arb(0)
        for k, c in rec['coefficients'].items():
            k = int(k)
            if not 2 <= k < K:
                raise ArithmeticError('nonintegrable coefficient')
            value += j.az(parse_ball(c))*T**(1-k)/(k-1)
        rem = arb(rec['cauchy_bound'])*R**(2-K)*T**(1-K)/((K-1)*(1-1/(T*R)))
        integrated[label] = j.up(value+rem)
    Na, Nb = normbounds
    ea, eb = errorbounds
    output_m = j.up((JV/arb('.79')).exp())
    terms = [Na*Nb*integrated['E'], Na*eb*integrated['B'],
             Nb*ea*integrated['C'], ea*eb*integrated['D']]
    bound = j.up(output_m*(1+2/T)*sum(terms))
    result = dict(status='CERTIFIED_ABSOLUTE_INFINITY_TAIL_BOUND',
                  bound=str(bound), T=str(T), parent_bounds=details,
                  integrated_source_bounds={k:str(v) for k,v in integrated.items()},
                  unscaled_contributions=[str(v) for v in terms], output_m_bound=str(output_m),
                  exact_cancellation_dependency='four actual source sign identities and invertible leading Jost matrices',
                  source_sha256=src.source_sha256(),
                  scope='Infinity tail only, integral from r=3+iT to3+i infinity; no horizon or full overlap claim.')
    (root/'data/raw/p3/v9/infinity_tail_certificate.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2), flush=True)
    return result


if __name__ == '__main__':
    root = Path(__file__).resolve().parents[1]
    if '--certificate' in sys.argv:
        certificate()
    else:
        prepare(root/'data/raw/p3/v9/tail_bound_preparation.json')
