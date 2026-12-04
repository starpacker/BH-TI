"""Verify certificate provenance and the strict revision9 evidence boundary."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import yaml
from flint import arb

R = Path(__file__).resolve().parents[1]
raw = R/'data/raw/p3/v9'
def read(p):
    return json.loads(p.read_text())
def cases(name, key):
    records = [json.loads(x) for x in (R/'theory/research_v9'/name).read_text().splitlines()]
    return {key(x) for x in records if x['status']=='EXACT_RATIONAL_IDENTITY_VERIFIED'}

for name in ['PROJECT.md','theory/BLINDNESS.tex','results/p2_triads.csv','src/jl/bhti_qfactor.jl']:
    old = subprocess.check_output(['git','-C',str(R),'show',f'phase-03-review-v8:{name}'])
    assert old == (R/name).read_bytes(), name
assert hashlib.sha256((R/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl').read_bytes()).hexdigest() == 'f3e87b816478b8a540a6caf3668fb827cd205917623ff62be4f462c409045327'
j = read(raw/'jost_certificate_final.json')
assert j['status']=='CERTIFIED_SIMPLE_ZERO' and j['rouche_strict']
assert arb(j['rouche_lhs']) < arb(j['rouche_rhs'])
d = read(raw/'local_pole_domain.json')
assert d['status']=='CERTIFIED_COMMON_LINEAR_POLE_DOMAIN'
assert arb(d['cleared_divisor_prime_modulus_lower']) > 3
ps = read(raw/'five_parent_certificates.json')
assert ps['status']=='CERTIFIED_ALL_FIVE_PARENTS' and len(ps['records'])==5
assert all(arb(x['modulus_lower'])>arb('.628') for x in ps['records'])
assert len(cases('SOURCE_TAIL_IDENTITIES.jsonl',lambda x:(tuple(x['angles']),tuple(x['sign']))))==12
assert len(cases('SOURCE_RAW_BASIS_IDENTITIES.jsonl',lambda x:(tuple(x['angles']),tuple(x['basis']))))==12
assert len(cases('SOURCE_HORIZON_IDENTITIES.jsonl',lambda x:tuple(x['angles'])))==3
assert cases('SOURCE_HORIZON_IDENTITIES.jsonl',lambda x:tuple(x['angles']))=={(2,2,4),(2,4,2),(4,2,2)}
n = read(raw/'overlap_nonzero_certificate.json')
assert n['status']=='CERTIFIED_NONZERO_ACTUAL_EEE_OVERLAP' and arb(n['full_modulus_lower'])>arb('.54')
ind = read(raw/'independent_review/independent_v9_combined.json')
assert arb(ind['full_modulus_lower'])>arb('.54')
pred = yaml.safe_load((R/'configs/frozen_predictions.yaml').read_text())
assert pred['status']=='FROZEN_THEOREM_DERIVED_PHYSICAL_PREDICTION'
assert len(pred['parameters'])==5 and sum(x['role']=='held_out' for x in pred['parameters'])==3
assert pred['production_authorized'] is False
freeze_hash = (R/'reports/phase_03/frozen_prediction_v9.sha256').read_text().split()[0]
assert freeze_hash==hashlib.sha256((R/'configs/frozen_predictions.yaml').read_bytes()).hexdigest()
g = read(R/'reports/phase_03/gates.json')
assert all(g['gates'][f'P3.{i}']['status']=='PASS' for i in range(1,6))
assert g['gates']['P3.GH']['status'] in {'PENDING','PASS'}
assert g['routes']['O']=='BLOCKED_NO_ADMISSIBLE_OBSTRUCTION'
print('PASS: actual source/root/parent/overlap certificates, independent replay, physical prediction freeze and preserved historical boundaries.')
print('The scientific conclusion is a selected residue under the original protocol hypotheses; no full-response or physical information-loss claim.')
