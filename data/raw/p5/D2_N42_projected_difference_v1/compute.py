"""Certified physical projected difference; not a full-waveform error gate."""
import hashlib,json
from pathlib import Path
from flint import arb,acb,ctx
from p5_campaign import ROOT
ctx.prec=384;out=Path(__file__).parent;read=lambda p:json.loads(Path(p).read_text())
paths={
 'core':'data/raw/p5/D2_N42_B_core_recovered_v1/certificate.json',
 'other':'data/raw/p5/D2_N42_single_output_refinement_v1/certificate.json',
 'tail':'data/raw/p5/D2_N42_main_fractional_complement_v1/certificate.json',
 'native':'results/phase05/D2_N42_projection_main_fine_v1.json',
 'freeze':'configs/p5_D2_frozen_histories.yaml',
 'projection':'configs/p5_D2_output_projection_v1.json'}
r={k:read(ROOT/p) for k,p in paths.items()};core=r['core'];f=r['freeze'];other=r['other']
if not core['native_core_error_certified'] or core['computed_cells']!=355:raise ValueError('main core error uncertified')
H=acb(str(r['native']['H_V1a_core'][0]),str(r['native']['H_V1a_core'][1]));E=arb(core['native_fine_core_absolute_error_upper']).upper();T=arb(r['tail']['H_spectral_complement_upper']).upper()
Ub=arb(other['other_interactions'][0]['H_modulus_upper']).upper();Uc=arb(other['other_interactions'][1]['H_modulus_upper']).upper()
h=arb.pi()/2048;lxball=2*abs((h/2).sin());lx=lxball.upper();seed=arb(f['history_B']['Phi2_simulation_seed']);eta=arb(f['history_B']['Phi2_phase_radius_upper']).upper();y=arb(seed.mid(),eta);lxy=(2*abs(((y-h)/2).sin())).upper()
S=(4*lxball*abs(H)).lower();u=(4*(lx*(E+T+Ub)+lxy*Uc)).upper();lower=(S-u).lower();significant=lower>10*u
result=dict(status='RIGOROUS_PHYSICAL_PROJECTED_SECOND_ORDER_DIFFERENCE_NOT_WHOLE_WAVEFORM_GATE',
 projected_nominal_norm_scale=S.str(100,more=True),complete_projected_absolute_error_upper=u.str(100,more=True),
 physical_full_news_L2_norm_lower_from_Bessel=lower.str(100,more=True),projected_signal_lower_to_error_ratio=(lower/u).lower().str(100,more=True),
 actual_main_core_absolute_pairing_error=E.str(100,more=True),exact_phase_scope='Exact h analytically applied to phase-independent basis. The entire certified y* root enclosure is retained; no seed treated as exact.',
 physical_second_order_news_difference_nonzero_certified=lower>0,projected_10error_certified=significant,
 physical_scope='Both real42 partners and both real quadratures of the frozen unit-norm test. Complete published source and the frozen exact non-isometric equal-cubic histories, all other42interactions and all frequencies retained in rigorous bounds.',
 uncertainty_scope='This u is the complete uncertainty of the two-quadrature orthogonal projection, not the full unprojected waveform L2 uncertainty. Bessel transfers only the SIGNAL lower bound. Full waveform norm-error and independent A3 confirmation remain required by P5.7.',
 whole_physical_waveform_error_certified=False,P5_7_gate_awarded=False,scientific_gate_awarded=False,
 input_sha256={paths[k]:hashlib.sha256((ROOT/paths[k]).read_bytes()).hexdigest() for k in paths},implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
with (out/'certificate.json').open('x') as fp:json.dump(result,fp,indent=2);fp.write('\n')
print(json.dumps({k:result[k] for k in ['status','complete_projected_absolute_error_upper','physical_full_news_L2_norm_lower_from_Bessel','projected_signal_lower_to_error_ratio','projected_10error_certified']},indent=2))
