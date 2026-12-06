"""Freeze numerical field requests for ORIGINAL A07, not a new incident triad.

The midpoint .30 is a computational grid anchor ONLY. The physical input
is the unchanged coherent sum of carriers .25 and .35 plus reference -.60.
No packet coefficient or gate is produced by this preparatory command.
"""
import hashlib
import json
from pathlib import Path

from flint import arb, ctx
from p5_campaign import ROOT, load_registration


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


ctx.prec = 256
base = Path(__file__).resolve().parent
c = load_registration(ROOT, '129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
witness = next(row for row in c['experiment_A']['witnesses'] if row['pair'] == 'A07')
pair = next(row for row in c['experiment_A']['pairs'] if row['id'] == 'A07')
assert witness['width'] == 64 and pair['omega1'] == '0.25' and pair['omega2'] == '0.35'
frozen_path = ROOT/'configs/p5_A_frozen_phases_v1.json'
frozen = next(row for row in json.loads(frozen_path.read_text())['rows'] if row['pair'] == 'A07')
assert frozen['selected_phase_index'] == 0 and frozen['width'] == 64

width = 64
step = arb.pi()/(8*width)
half = step/2
n = 29
anchor = arb(3)/10
low = anchor-(n+arb(1)/2)*step
high = anchor+(n+arb(1)/2)*step
# The whole numerical square contains the original eight-sigma union,
# including the slight difference between .175 and29.5*pi/(8*64).
if not low < arb(1)/8 or not high > arb(19)/40 or not low > 0:
    raise ArithmeticError('coherent numerical square fails intended coverage')

profiles = []
parents = {}
target = {}
for ell, carrier, indices, multiple, mapping in [
        (2, anchor, range(-n, n+1), 1, parents),
        (4, -2*anchor, range(-2*n, 2*n+1), 2, target)]:
    for index in indices:
        key = f'{ell}:{"3/10" if ell == 2 else "-3/5"}:{index}:{multiple}'
        center = carrier+index*step
        scale = multiple*half*(1+arb(1)/10**6)
        profiles.append(dict(id=key, ell=ell, center=center.str(90, more=True),
                             scale=scale.str(90, more=True), degree=28, radius=256))
        mapping[str(index)] = key

dispatcher = ROOT/'data/raw/p5/D2_main_gauss_campaign_v1/dispatch.py'
result = dict(status='FROZEN_MAIN_PARENT_FIELD_REQUESTS_NOT_PACKET_COEFFICIENTS',
    cases=[dict(label='A07_COHERENT_ORIGINAL_WIDTH64', width=64,
                physical_packet_carriers=['.25', '.35', '-.60'],
                parent_coherent_sum=True, frozen_phase_index=0,
                computational_frequency_anchor=['.30', '.30', '-.60'],
                parent_indices=[-n, n], profile_ids=dict(u=parents, v=parents, w=target))],
    profiles=profiles,
    exact_numerical_domain=dict(lower=low.str(90, more=True), upper=high.str(90, more=True),
        covers_registered_eight_sigma_parent_union=True,
        physical_frequencies_excluded=False),
    physical_scope='Unchanged original A07 width64 with physical parents .25/.35 and reference -.60, complete K and coherent repeated terms. Midpoint .30 is ONLY an integration grid anchor. All frequencies outside the numerical square remain in a positive full-source bound.',
    normalization='G=(1/2) integral K (Ja+Jb)(u)(Ja+Jb)(v)Jc(-u-v)du dv/(16pi³); all3 cyclics and physical real partners as established.',
    proof='theory/phase5/A07_COHERENT_PARENT_CERTIFICATION.md',
    source_manifest_sha256=digest(ROOT/'data/raw/p5/D2_main_gauss_campaign_v1/manifest.json'),
    phase_freeze_sha256=digest(frozen_path),
    preregistration_sha256=digest(ROOT/'configs/p5_preregister.yaml'),
    reused_dispatcher_sha256=digest(dispatcher),
    request_preparer_sha256=digest(__file__),
    scientific_gate_awarded=False)
with (base/'manifest.json').open('x') as handle:
    json.dump(result, handle, indent=2)
    handle.write('\n')
with (base/'dispatch.py').open('xb') as handle:
    handle.write(dispatcher.read_bytes())
print(json.dumps(dict(profiles=len(profiles), parent_profiles=len(parents),
                     target_profiles=len(target), physical_carriers=result['cases'][0]['physical_packet_carriers'],
                     computational_anchor_only=result['cases'][0]['computational_frequency_anchor'],
                     contains_eight_sigma_union=True)))
