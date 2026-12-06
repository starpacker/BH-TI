"""Acceptance review replay, preserving raw numerical gate flags and scope."""
import hashlib,json,time
from pathlib import Path
from p5_campaign import ROOT,load_registration
from p5_response_error_ledger import build

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
start=time.monotonic()
path=ROOT/'results/phase05/C_absolute_ledger_v3.json'
saved=json.loads(path.read_text())
replayed=build()
if replayed!=saved:raise ValueError('actual complete error ledger replay differs')
for row in saved['lineage']:
    if digest(ROOT/row['path'])!=row['sha256']:raise ValueError('actual C lineage changed')
fine_path=ROOT/'results/phase05/C/fine/attempt1/evaluated.json'
fine=json.loads(fine_path.read_text())
c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
if [r['packet'] for r in saved['rows']]!=[p['id'] for p in c['experiment_C']['packets']]:raise ValueError('registered packet inventory changed')
rows=[]
for r,f,p in zip(saved['rows'],fine['rows'],c['experiment_C']['packets']):
    if r['packet']!=f['packet'] or r['scope']!='RESPONSE_LEVEL_NOT_GR':raise ValueError('physical response scope changed')
    u=r['estimated_cubic_u'];cut=saved['frozen_absolute_zero_threshold']
    checks=dict(nonzero_over_ten_estimated_errors=r['delta_news_core_L2']>10*r['estimated_waveform_u'],
        full_time_zero_consistent=abs(f['delta_A3_time'])<=u,
        full_frequency_zero_consistent=abs(f['delta_A3_frequency'])<=u,
        time_frequency_difference_within_estimated_error=abs(f['delta_A3_time']-f['delta_A3_frequency'])<=u,
        full_time_below_frozen_threshold=abs(f['delta_A3_time'])<=cut,
        full_frequency_below_frozen_threshold=abs(f['delta_A3_frequency'])<=cut,
        selected_triad_cyclic_zero_consistent=r['cyclic_sum_modulus']<=r['cyclic_combined_u'])
    if not all(checks.values()):raise ValueError('original C numerical gate not satisfied')
    rows.append(dict(packet=r['packet'],role=p['role'],checks=checks,
        physical_mode_waveform_signal_over_estimated_u=r['delta_news_core_L2']/r['estimated_waveform_u'],
        full_delta_A3_time=f['delta_A3_time'],full_delta_A3_frequency=f['delta_A3_frequency'],
        estimated_cubic_u=u,time_frequency_gap=abs(f['delta_A3_time']-f['delta_A3_frequency'])))
result=dict(status='ORIGINAL_P5_5_INDEPENDENT_REVIEW_ACCEPTED_WITH_ESTIMATED_ERRORS',
    scope='RESPONSE_LEVEL_NOT_GR',rows=rows,raw_ledger_replay_exact=True,lineage_hashes_checked=len(saved['lineage']),
    continuum_proofs=['theory/BLINDNESS.tex','theory/BLINDNESS_DOMAIN_V8.md','theory/phase5/C_COMPACT_CONTINUUM.md'],
    uncertainty_classification=saved['classification'],rigorous_total_error_enclosure=False,
    selected_triad_diagnostic_scope='Three saved cyclic_integrals describe one selected angular triad per packet. Full-packet signed convolution and full time contraction are separate.',
    independent_scientific_reviewer='/root/p5_interval_kernel_review',
    P5_5_accepted=True,P5_8_accepted=False,whole_Phase5_completed=False,
    evidence_sha256={str(p.relative_to(ROOT)):digest(p) for p in [path,fine_path,ROOT/'src/p5_response_error_ledger.py',ROOT/'src/p5_response_packet.py']},
    actual_audit_source_sha256=digest(__file__),wall_seconds=time.monotonic()-start)
Path(__file__).with_name('certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(dict(status=result['status'],cases=len(rows),minimum_waveform_signal_over_estimated_u=min(r['physical_mode_waveform_signal_over_estimated_u'] for r in rows),maximum_estimated_cubic_u=max(r['estimated_cubic_u'] for r in rows)),indent=2))
