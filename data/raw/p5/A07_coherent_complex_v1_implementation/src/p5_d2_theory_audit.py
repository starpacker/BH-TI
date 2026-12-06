"""Exact symbolic audit of D2 reductions; contains no simulated GR responses."""
import argparse
import hashlib
import json
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path

import sympy as s
from sympy.physics.wigner import wigner_3j
from p5_campaign import ROOT
from p5_two_phase_structure import inventory


def audit():
    checks = []

    def require(condition, name):
        if not condition:
            raise ArithmeticError(name)
        checks.append(name)

    base = (2, 2, -4)
    target = (1, 1, -2)
    ratio = 2 / s.sqrt(7)
    cyclic = []
    for order in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        ell = [ [2, 2, 4][i] for i in order ]
        for sign in [1, -1]:
            a = wigner_3j(*ell, *[sign * base[i] for i in order])
            b = wigner_3j(*ell, *[sign * target[i] for i in order])
            require(s.simplify(b / a - ratio) == 0,
                    f'cyclic_{order}_signed_{sign}_Wigner_ratio')
            cyclic.append(dict(order=order, reality_sign=sign,
                               ratio=str(s.simplify(b / a))))

    registered = inventory()
    f2 = [r for r in registered['triples'] if r['phase_power'] == [0, 1]]
    weights = Counter(r['weight_multiplying_exact_signed_Gamma3'] for r in f2)
    require(weights == Counter({'1/2': 2, '1': 1}), 'registered_f2_weights')
    require(all(all(m['id'].startswith('triad2_') and m['id'].endswith('_primary')
                    for m in r['modes']) for r in f2),
            'registered_f2_has_no_hidden_cross_triple')

    a, b, c, d, e, f = s.symbols('a b c d e f', real=True)
    fc = [a+s.I*b, c+s.I*d, e+s.I*f]
    modes = [(0, 1), (1, -1), (1, -2)]
    positive = [s.I*fc[0], -s.I*fc[1], -2*s.I*fc[2]]
    laurent = dict(zip(modes, positive))
    laurent.update({(-h[0], -h[1]): s.conjugate(v)
                    for h, v in zip(modes, positive)})
    terms = {}
    for h, value in laurent.items():
        for k, other in laurent.items():
            # Retain the actual integer powers so the alias check below is
            # independent of reducing the constant coefficient modulo16.
            power = (h[0]+k[0], h[1]+k[1])
            terms[power] = terms.get(power, 0) + value*other
    expected = 2*(a*a+b*b+c*c+d*d+4*(e*e+f*f))
    require(s.expand(terms[(0, 0)]-expected) == 0, 'exact_discrete_Parseval')
    require(len({(x % 16, y % 16) for x, y in laurent}) == 6,
            'no_derivative_harmonic_alias_on_registered_grid')
    require(all(h == (0, 0) or not (h[0] % 16 == h[1] % 16 == 0)
                for h in terms), 'only_constant_survives_grid_average')

    # Triangle bounds come from the integer Fourier multipliers of F itself.
    harmonics = [(1, 0), (0, 1), (1, -1), (1, -2)]
    require([abs(x) for x, y in harmonics] == [1, 0, 1, 1], 'Fx_multipliers')
    require([abs(x*y) for x, y in harmonics] == [0, 0, 1, 2], 'Fxy_multipliers')
    require([y*y for x, y in harmonics] == [0, 1, 1, 4], 'Fyy_multipliers')

    unique = {m['id']: m for row in registered['triples'] for m in row['modes']}
    require(len(unique) == 12, 'all_registered_signed_components_present')
    output = {}
    for M, expected_powers in [(4, {(0, 0), (0, -1), (0, -2)}),
                               (2, {(0, 0), (-1, 0), (-1, 1)})]:
        rows = []
        for p, q in combinations_with_replacement(unique.values(), 2):
            if p['m']+q['m'] != M:
                continue
            angular = wigner_3j(p['ell'], q['ell'], 4, p['m'], q['m'], -M)
            if angular == 0:
                continue
            power = [p['phase_power'][i]+q['phase_power'][i] for i in (0, 1)]
            rows.append(dict(inputs=[p['id'], q['id']], phase_power=power,
                             angular_selection_only=str(angular),
                             bilinear_multiplicity=1 if p['id']==q['id'] else 2))
        require({tuple(row['phase_power']) for row in rows} == expected_powers,
                f'exact_second_order_l4_m{M}_phase_support')
        output[str(M)] = rows

    # Verify both waveform difference factorizations without response values.
    z, zp, t, tp, U0, U1, U2, V0, V1, V2 = s.symbols(
        'z zp t tp U0 U1 U2 V0 V1 V2')
    require(s.expand((U0+zp*U1+zp*zp*U2)-(U0+z*U1+z*z*U2)
                     -(zp-z)*(U1+(zp+z)*U2)) == 0, 'N44_difference_identity')
    # On the unit circle conjugate(z)=1/z.
    require(s.simplify((V0+tp*V1+tp/zp*V2)-(V0+t*V1+t/z*V2)
                       -((tp-t)*V1+(tp/zp-t/z)*V2)) == 0,
            'N42_difference_identity')
    D, A, B, L, h = s.symbols('D A B L h', positive=True)
    r = (D-A*h)/(2*B)
    require(s.expand(r*(D-A*h-B*r)-L*h
                     -((D-A*h)**2-4*B*L*h)/(4*B)) == 0,
            'finite_rectangle_optimized_sufficient_condition')

    bindings = ['configs/p5_preregister.yaml', 'src/p5_two_phase_structure.py',
                'theory/CYCLIC_KERNEL.tex',
                'theory/phase5/D2_REGULAR_CURVE_AND_OUTPUT.md',
                'src/p5_d2_theory_audit.py']
    return dict(status='EXACT_SYMBOLIC_REDUCTION_AUDIT_NOT_GR_DATA',
                checks=checks, count=len(checks), cyclic_ratios=cyclic,
                f2_signed_triples=f2, discrete_derivative_square_mean=str(expected),
                outgoing_pair_inventory=output,
                source_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()
                               for p in bindings},
                exact_GR_coefficients_enclosed=False,
                regular_point_selected=False, exact_equal_A3_histories_frozen=False,
                physical_outgoing_difference_computed=False, P5_7_awarded=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = audit()
    with args.out.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps(dict(status=result['status'], count=result['count'])))
