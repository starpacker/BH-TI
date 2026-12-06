"""A fixed-threshold precision budget; unknown native core errors stay unknown."""
import json,hashlib
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
ctx.prec=384
read=lambda p:json.loads(Path(p).read_text())
levels=[read(ROOT/f'results/phase05/D2_N42_projection_main_{n}_v1.json') for n in ['coarse','medium','fine']]
z=[acb(str(r['H_V1a_core'][0]),str(r['H_V1a_core'][1])) for r in levels]
b=read(ROOT/'data/raw/p5/D2_N42_single_output_refinement_v1/certificate.json');f=read(ROOT/'configs/p5_D2_frozen_histories.yaml')
Ub=arb(b['other_interactions'][0]['H_modulus_upper']).upper();Uc=arb(b['other_interactions'][1]['H_modulus_upper']).upper();T=arb(read(ROOT/'data/raw/p5/D2_N42_main_fractional_complement_v1/certificate.json')['H_spectral_complement_upper']).upper()
h=arb.pi()/2048;lxb=2*abs((h/2).sin());lx=lxb.upper();seed=arb(f['history_B']['Phi2_simulation_seed']);eta=arb(f['history_B']['Phi2_phase_radius_upper']).upper();y=arb(seed.mid(),eta)
lxy=(2*abs(((y-h)/2).sin())).upper();S=(4*lxb*abs(z[-1])).lower()
known=(4*(lx*(T+Ub)+lxy*Uc)).upper();variation=(abs(z[0]-z[1])+abs(z[1]-z[2])).upper()
controls=[read(ROOT/f'results/phase05/D2_N42_projection_main_{n}_v1.json') for n in ['boundary','horizon']]
control_variation=sum((abs(acb(str(r['H_V1a_core'][0]),str(r['H_V1a_core'][1]))-z[-1]) for r in controls),arb(0)).upper()
empirical_controls_total=(variation+control_variation).upper()
Emax=(S/(44*lx)-T-Ub-lxy*Uc/lx).lower();empirical_total=(known+4*lx*empirical_controls_total).upper()
result=dict(status='CONDITIONAL_PROJECTED_ERROR_BUDGET_NOT_A_WAVEFORM_CERTIFICATE',main_component_projected_norm_scale=str(S),
 rigorously_bounded_complements_and_other_terms_in_projected_norm=str(known),empirical_native_three_level_core_variation=str(variation),
 maximum_total_native_core_error_for_projected_10error_test=str(Emax),empirical_boundary_and_horizon_variation=str(control_variation),empirical_sum_of_all_available_controls=str(empirical_controls_total),remaining_core_error_allowance_beyond_all_available_controls=str((Emax-empirical_controls_total).lower()),
 conditional_projected_norm_lower_if_core_error_equals_empirical_control_sum=str((S-empirical_total).lower()),conditional_projected_error_if_core_error_equals_empirical_control_sum=str(empirical_total),
 formula='For a VALID bound E on the native fine-core complex pairing error: projected physical norm >= S - [known+4|exp(-ih)-1|E]. S>11*[known+4|exp(-ih)-1|E] is a sufficient projected10error test.',
 missing='A bound E on native field/quadrature/normalization/rounding error is not supplied by observed resolution variation alone. Boundary and horizon/source-regulator variations are included as diagnostics; their sum is not an absolute error bound. Remaining arithmetic/precision and quadrature certification are required. Full unprojected waveform uncertainty is not identified with projected uncertainty.',
 exact_input_phase_handling='Basis pairings are independent of reference phases. Exact h is used analytically; the entire certified y* enclosure is retained in the other-term bound. No root seed is treated as the exact input.',
 core_error_certified=False,projected_10error_certified=False,scientific_gate_awarded=False,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(Path(__file__).parent/'certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
