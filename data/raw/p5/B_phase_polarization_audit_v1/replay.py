"""Read-only exact replay of sign/phase algebra; no physical measurements."""
import itertools
import json
from pathlib import Path
import sympy as s

x, y, z = s.symbols('x y z')
coefficients = s.symbols('c0:10')
powers = [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1),
          (1, 2, 0), (0, 2, 1), (1, 0, 2), (0, 1, 2), (1, 1, 1)]
polynomial = sum(c*x**a*y**b*z**d for c, (a, b, d) in zip(coefficients, powers))
projected = s.expand(sum(s.prod(sig)*polynomial.subs(dict(zip((x, y, z), sig)), simultaneous=True)
                         for sig in itertools.product([-1, 1], repeat=3))/8)
assert projected == coefficients[-1]
checks = []
for degree in range(2, 7):
    retained = []
    for a in range(degree+1):
        for b in range(degree-a+1):
            c = degree-a-b
            value = sum(i*j*k*i**a*j**b*k**c for i, j, k in itertools.product([-1, 1], repeat=3))//8
            if value:
                retained.append([a, b, c])
    if degree % 2 == 0:
        assert retained == []
    if degree == 3:
        assert retained == [[1, 1, 1]]
    if degree == 5:
        assert retained == [[1, 1, 3], [1, 3, 1], [3, 1, 1]]
    checks.append(dict(degree=degree, retained_powers=retained))
a, b = s.symbols('a b', real=True)
C = a+s.I*b
assert s.simplify(s.re(C)-s.I*s.re(s.I*C)-C) == 0
result = dict(status='EXACT_POLARIZATION_ALGEBRA_AUDIT_NOT_PHYSICAL_MEASUREMENT',
              cubic_general_polynomial_projected=str(projected), degree_checks=checks,
              complex_quadrature_identity_verified=True, higher_order_remainder_provided=False,
              scientific_gate_awarded=False)
assert result == json.loads(Path(__file__).with_name('certificate.json').read_text())
print(json.dumps(dict(status='EXACT_SYMBOLIC_REPLAY_MATCHES_RECORDED_AUDIT', checks=len(checks))))
