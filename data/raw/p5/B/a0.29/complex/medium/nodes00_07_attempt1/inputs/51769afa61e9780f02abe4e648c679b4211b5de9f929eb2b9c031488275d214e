"""Enlarge the certified root disk to the common local reconstruction disk."""
import json
from pathlib import Path
from flint import acb, arb, ctx
import p3_v9_jost_certificate as j

ctx.prec = 512
root = Path(__file__).resolve().parents[1]
cert = json.loads((root/'data/raw/p3/v9/jost_certificate_final.json').read_text())
if cert['status'] != 'CERTIFIED_SIMPLE_ZERO':
    raise ArithmeticError('missing simple pole')
pairs = cert['center_binary']
center = acb(arb(int(pairs[0][0]))*arb(2)**int(pairs[0][1]),
             arb(int(pairs[1][0]))*arb(2)**int(pairs[1][1]))
D, meta = j.determinant(center)
delta = acb('1e-25')
Ds, _ = j.determinant(center+delta)
M2 = arb('2.72e16')
dp = (Ds-D)/delta
dp = j.ball(j.mid(dp), j.rounding(dp)+M2*arb('1e-25')/2)
radius = arb('8e-25')
lhs = j.up(j.az(D)+M2*radius**2/2)
rhs = abs(dp).lower()*radius
if not lhs < rhs:
    raise ArithmeticError('larger disk not certified')
if not radius+arb(cert['radius']) < arb('1e-24'):
    raise ArithmeticError('outside reflection nonzero disk')
parents = json.loads((root/'data/raw/p3/v9/five_parent_certificates.json').read_text())
if parents['status'] != 'CERTIFIED_ALL_FIVE_PARENTS':
    raise ArithmeticError('missing parent exclusion')
if len(parents['records']) != 5 or any(x['status'] != 'CERTIFIED_NONZERO_PARENT' for x in parents['records']):
    raise ArithmeticError('bad parent exclusion')
dprime_lower_q = abs(dp).lower()-M2*arb(cert['radius'])
parent_min = min(arb(x['modulus_lower']) for x in parents['records'])
divisor_prime_lower = dprime_lower_q/(2*arb('.85'))*parent_min/(2*arb('.63'))
if not dprime_lower_q > arb('11.85') or not divisor_prime_lower > 3:
    raise ArithmeticError('divisor conditioning failed')
result = dict(status='CERTIFIED_COMMON_LINEAR_POLE_DOMAIN',
              center_binary=cert['center_binary'], radius=str(radius),
              contour_radius='5e-25', pole_enclosure_radius=cert['radius'],
              rouche_lhs=str(lhs), rouche_rhs=str(rhs),
              reflection_modulus_lower='1e-19',
              D4prime_modulus_lower_at_exact_q=str(dprime_lower_q.lower()),
              cleared_divisor_prime_modulus_lower=str(divisor_prime_lower.lower()),
              divisor_bound_dependency='Upper-half-plane |A_in,l|>=1 from the causal passive transmission lemma; real factors from flux.',
              allowed_a=[x['a'] for x in parents['records']],
              source_domain_condition='Actual source common-sheet/horizon/infinity proofs remain separate dependencies.',
              isolation='Exactly one zero of D4, counted with multiplicity, in disk centered at the exact binary center.')
(root/'data/raw/p3/v9/local_pole_domain.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2), flush=True)
