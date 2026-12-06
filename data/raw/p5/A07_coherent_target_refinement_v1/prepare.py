"""Subdivide the failed target disks; preserve the entire original real core."""
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path
from flint import arb, ctx
from p5_campaign import ROOT


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


ctx.prec = 256
base = Path(__file__).resolve().parent
primary = ROOT/'data/raw/p5/A07_coherent_gauss_v1'
pilot = ROOT/'data/raw/p5/A07_coherent_target_pilot_v1'
original = json.loads((primary/'manifest.json').read_text())
pilot_manifest = json.loads((pilot/'manifest.json').read_text())
pilot_resource = json.loads((pilot/'profile_resources.json').read_text())
if len(pilot_resource['results']) != 1 or pilot_resource['results'][0]['returncode'] != 0:
    raise ValueError('actual half-width pilot success required, not assumed')
step = arb.pi()/(8*64)
H = step/2
profiles = []
mapping = {}
requests = {}
for index in range(-117, 118):
    key = f'4:-3/5:{index}:1'
    request = dict(id=key, ell=4, center=(-arb(3)/5+index*H).str(90, more=True),
                   scale=(H*(1+arb(1)/10**6)).str(90, more=True), degree=28, radius=256)
    if index == 0:
        request = pilot_manifest['profiles'][0]
    else:
        profiles.append(request)
    mapping[str(index)] = request['id']
    requests[index] = request

# Parent certificates are reused; target disks are half as wide. Every
# child rectangle remains in the old real numerical square with no gap.
parents = {r['id']: r for r in original['profiles'] if r['ell'] == 2}
parent_ids = original['cases'][0]['profile_ids']['u']
tiles = 0
effective_weights = F(0)
for j in range(-29, 30):
    for k in range(j, 30):
        for su in [0, 1]:
            for sv in [0, 1]:
                if j == k and su > sv:
                    continue
                uc = arb(3)/10+j*step+(2*su-1)*H/2
                vc = arb(3)/10+k*step+(2*sv-1)*H/2
                for center, index in [(uc, j), (vc, k)]:
                    request = parents[parent_ids[str(index)]]
                    if not abs(center-arb(request['center'])).upper()+H/2 < arb(request['scale']).lower():
                        raise ArithmeticError('subdivision loses an original parent domain')
                r = -2*(j+k)-su-sv+1
                request = requests[r]
                if not abs(-uc-vc-arb(request['center'])).upper()+H < arb(request['scale']).lower():
                    raise ArithmeticError('refined target misses exact child closure')
                effective_weights += F(1, 2) if j == k and su == sv else F(1)
                tiles += 1
assert tiles == 7021 and effective_weights == F(118**2, 2)

result = dict(status='FROZEN_MAIN_PARENT_FIELD_REQUESTS_NOT_PACKET_COEFFICIENTS',
    profiles=profiles, cases=original['cases'], target_half_step_mapping=mapping,
    primary_manifest_sha256=digest(primary/'manifest.json'),
    primary_field_resources_sha256=digest(primary/'profile_resources.json'),
    reused_profiles=[dict(request=pilot_manifest['profiles'][0],
                         resource=pilot_resource['results'][0],
                         resource_manifest=str((pilot/'profile_resources.json').relative_to(ROOT)),
                         resource_manifest_sha256=digest(pilot/'profile_resources.json'))],
    subdivision_proof=dict(child_upper_triangle_rectangles=tiles,
                           exchange_weighted_child_count=str(effective_weights),
                           all_parent_and_target_real_domains_covered=True,
                           parent_cell_bisection_on_both_axes=True,
                           original_real_numerical_square_preserved=True),
    request_preparer_sha256=digest(__file__),
    physical_scope='Original A07 .25/.35/-.60 width64 phase0. All117 initial target Ain-enclosure failures retained. Compute234 narrower target profiles plus reuse1 verified successful half-width pilot. Subdivision changes only the computational partition, not physics or omitted regions.',
    scientific_gate_awarded=False)
with (base/'manifest.json').open('x') as handle:
    json.dump(result, handle, indent=2)
    handle.write('\n')
with (base/'dispatch.py').open('xb') as handle:
    handle.write((primary/'dispatch.py').read_bytes())
print(json.dumps(dict(new_requests=len(profiles), reused_successes=1,
                     child_cells=tiles, all_original_real_domains_covered=True)))
