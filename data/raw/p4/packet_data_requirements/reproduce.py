"""Read-only quantitative localization and existing continuation-bound costs.

These are conditional sufficient-bound diagnostics, not physical lower
bounds, an analytic-prior certificate, or a new residue reconstruction.
"""
from pathlib import Path
import csv,hashlib,json
import mpmath as mp
from p4_real_continuation import rect_to_disk,cardinal_condition,blaschke

ROOT=Path(__file__).resolve().parents[4]
OUT=Path(__file__).resolve().parent
mp.mp.dps=120
paths=['data/raw/p4/real_continuation_assessment.json','data/processed/p4/real_kernel_R4000_canonical.csv','data/raw/p3/v9/jost_certificate_final.json','data/raw/p4/actual_conditioning.json','src/p4_real_continuation.py','configs/frozen_predictions.yaml']
assessment=json.loads((ROOT/paths[0]).read_text())
rows=list(csv.DictReader((ROOT/paths[1]).open()))
root=json.loads((ROOT/paths[2]).read_text())
q=mp.mpc(*(mp.mpf(int(a))*mp.mpf(2)**int(b) for a,b in root['center_binary']))
nodes=[rect_to_disk(mp.mpf(row['s'])) for row in rows]
ordering=assessment['node_order'];nodes=[nodes[k] for k in ordering]
target=rect_to_disk(q)
B,evaluations,boundaries=cardinal_condition(nodes,target)
S_eval=sum(abs(x) for x in evaluations);S_boundary=sum(boundaries)
old=next(x for x in assessment['cases'] if x['count']==17)
assert abs(S_eval/mp.mpf(old['cardinal_target_l1'])-1)<mp.mpf('1e-30')
assert abs(S_boundary/mp.mpf(old['cardinal_boundary_l1'])-1)<mp.mpf('1e-30')
S=S_eval+abs(B)*S_boundary
text=lambda x:mp.nstr(x,40)
records=[]
for budget in (mp.mpf('.01'),mp.mpf('.0001')):
    # The published sufficient disk is S*epsilon_H+2*M*|B|.
    # Split a proposed target budget equally between noise and prior remainder.
    epsilon=budget/(2*S)
    records.append(dict(target_absolute_H_error=text(budget),uniform_H_noise_budget=text(epsilon),
        largest_M_allowed_by_half_budget_remainder=text(budget/(4*abs(B))),
        sigma_per_Pstar_MK_over_r_for_half_noise_budget=text(32/epsilon),
        interpretation='Sufficient allocation in this particular conservative continuation bound, conditional on compatible nominal interpolation and independent analytic priors. Not a necessary cost of all physical reconstruction methods.'))
sample_frequencies=sorted(mp.mpf(row['s']) for row in rows)
spacing=min(b-a for a,b in zip(sample_frequencies,sample_frequencies[1:]))
center=mp.re(q);margin=min(center-mp.mpf('.800'),mp.mpf('.818')-center)
sigma=16/margin
result=dict(scope='CONDITIONAL_DATA_AND_FINITE_PACKET_FEASIBILITY_DIAGNOSTIC_NOT_NEW_PHYSICAL_PRIOR',
    sample_count=len(nodes),blaschke_modulus=text(abs(B)),cardinal_target_l1=text(S_eval),cardinal_boundary_l1=text(S_boundary),
    conservative_uniform_noise_gain=text(S),existing_largest_estimated_H_error=max(assessment['estimated_data_errors'],key=mp.mpf),
    current_M100_zero_noise_prior_remainder=text(200*abs(B)),budget_allocations=records,
    packet_localization=dict(current_width='64',current_two_parent_8sigma_output_halfwidth='.25',
        real_interval=['.800','.818'],illustrative_center=text(center),
        width_sufficient_for_two_parent_8sigma_core_in_interval=text(sigma),
        resulting_compact_input_duration_12sigma=text(12*sigma),
        minimum_sample_spacing=text(spacing),
        width_for_disjoint_two_parent_symmetric_8sigma_output_cores=text(32/spacing),
        symmetric_endpoint_core_fits_interval=False,
        condition='Each parent frequency deviation <=8/sigma implies |delta s|<=16/sigma. This is a sufficient geometric core condition; actual compact spectra have nonzero leakage outside it.'),
    analytic_prior_status='No independently justified uniform unknown-class M or MK is supplied. Forward fixed-input spectral bounds do not supply them.',
    cutoff_DC='Registered news is the second derivative of compact chi, hence zero DC without a posteriori subtraction. Broadening sigma preserves this. Arbitrary truncated histories require the frozen cutoff/DC seminorm error; never set it to zero.',
    physical_conclusion='Existing17 monochromatic samples cannot be relabelled finite-packet absorption observations. Current conditional continuation does not establish practical real-data residue recovery. Direct complex-contour access remains separately identified.',
    arithmetic='120-digit mpmath, numerical diagnostics not interval enclosures',
    input_sha256={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
    code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),heldout_evaluated=False)
with (OUT/'assessment.json').open('x') as f:json.dump(result,f,indent=2)
print(json.dumps(result,indent=2))
