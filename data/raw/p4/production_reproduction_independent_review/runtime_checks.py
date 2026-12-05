"""Read-only final runtime evidence audit; no new scientific calculations/jobs."""
from pathlib import Path
import hashlib,json,re,subprocess
from p4_packet_error_ledger import Snapshot
ROOT=Path.cwd();CLEAN=Path('/liuyutian/BH_TI/phase4-endpoint-audit-20261205');OUT=Path('/liuyutian/BH_TI/phase4-production-clean-replay-20261205');REVIEW=ROOT/'data/raw/p4/production_reproduction_independent_review'
snapshot=Snapshot() # MUST precede changing the old tracked review or inventory.
r=json.loads((OUT/'result.json').read_text());commands=json.loads((OUT/'commands.json').read_text());commit='e48dfedb59117f1d109bb1e65491ca7f6857f3d1'
assert r['commit']==commit==subprocess.check_output(['git','rev-parse','HEAD'],cwd=CLEAN,text=True).strip()
assert subprocess.check_output(['git','status','--porcelain'],cwd=CLEAN)==b''
assert r['status']=='CLEAN_PRODUCTION_ANALYSIS_AND_PROOF_REPLAY_PASS_NOT_PI_APPROVAL' and r['inputs_unchanged'] and not r['heldout_evaluated'] and not r['new_native_GR_source_jobs']
assert r['published_inventory_sha256']==snapshot.inventory_sha256==hashlib.sha256((CLEAN/'reports/phase_04/evidence_sha256.json').read_bytes()).hexdigest()
assert commands==r['commands'] and len(commands)==22 and all(c['returncode']==0 for c in commands)
assert len({c['label'] for c in commands})==22
for c in commands:assert (OUT/(c['label']+'.log')).is_file() and (OUT/(c['label']+'.log')).stat().st_size>0
assert 'Ran 145 tests in 270.623s\n\nOK' in (OUT/'all_Python_tests.log').read_text()
assert 'Julia=1.12.4 MPFR=4.2.2' in (OUT/'Julia_software.log').read_text()
assert "'python_flint': '0.9.0'" in (OUT/'software.log').read_text()
assert len(r['generated_benchmark_tables'])==9
for name in r['generated_benchmark_tables']:
 assert (OUT/'generated'/name).read_bytes()==(CLEAN/name).read_bytes()==(ROOT/name).read_bytes()
linear=json.loads((OUT/'generated/results/benchmarks/linear_validation.json').read_text());nonlinear=json.loads((OUT/'generated/results/benchmarks/nonlinear_validation.json').read_text());direct=json.loads((OUT/'generated/results/benchmarks/direct_residue_validation.json').read_text())
assert linear['full_grid_P4_2_pass'] and nonlinear['P4_3_numerical_comparisons_pass'] and nonlinear['P4_4_this_benchmark_subset_pass']
assert all(direct[k] for k in ['refinement_within_one_percent','estimated_error_within_one_percent','regulator_and_rescaling_within_one_percent','agrees_with_combined_estimated_and_interval_error'])
# Certificate replay comparisons ignore only elapsed timings, never mathematical values.
def mathematical(value):
 if isinstance(value,dict):return {k:mathematical(v) for k,v in value.items() if k not in ('elapsed','elapsed_seconds')}
 if isinstance(value,list):return [mathematical(v) for v in value]
 return value
pairs=[('compact_derivatives/derivatives.json','data/raw/p4/input_fourier_envelope/attempt3/derivatives.json'),('compact_Fourier/fourier.json','data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json'),('Gamma_complements/spectral_complement.json','data/raw/p4/input_fourier_envelope/complement_attempt1/spectral_complement.json'),('child_complements/child_complement.json','data/raw/p4/input_fourier_envelope/child_complement_attempt1/child_complement.json')]
certificates=[]
for fresh,pinned in pairs:
 a=json.loads((OUT/fresh).read_text());b=json.loads((ROOT/pinned).read_text());assert mathematical(a)==mathematical(b)
 certificates.append({'fresh':fresh,'pinned':pinned,'mathematical_JSON_equal':True,'status':a['status']})
pole=json.loads((OUT/'selected_pole.json').read_text());oldpole=json.loads((ROOT/'data/raw/p4/jost_certificate_replay.json').read_text());assert pole['status']=='CERTIFIED_SIMPLE_ZERO' and pole['rouche_strict']
assert all(pole[k]==oldpole[k] for k in ['center_binary','radius','D','Dprime','M2','rouche_lhs','rouche_rhs','source_sha256'])
for fresh,pinned,status in [('actual_conditioning.json','data/raw/p4/actual_conditioning.json','CERTIFIED_ACTUAL_LINEAR_CONDITIONING'),('full_source_overlap_interval.json','data/raw/p4/overlap_tail_refined.json','CERTIFIED_REFINED_FULL_SOURCE_OVERLAP'),('direct_physical_residue_interval.json','data/raw/p4/direct_residue_certificate.json','CERTIFIED_DIRECT_PHYSICAL_GR_RESIDUE')]:
 a=json.loads((OUT/fresh).read_text());b=json.loads((ROOT/pinned).read_text());assert a['status']==status and mathematical(a)==mathematical(b)
 certificates.append({'fresh':fresh,'pinned':pinned,'mathematical_JSON_equal':True,'status':status})
# Physics/uncertainty values replay exactly; changed publication hashes are provenance, not numerical changes.
def numeric_ledger(value):
 if isinstance(value,dict):return {k:numeric_ledger(v) for k,v in value.items() if k!='published_inventory_sha256'}
 if isinstance(value,list):return [numeric_ledger(v) for v in value]
 return value
packet=[]
for case in ('T2','T1'):
 a=json.loads((OUT/('packet_'+case+'.json')).read_text());b=json.loads((ROOT/f'data/raw/p4/packet_error_ledger/{case}_attempt1.json').read_text());assert numeric_ledger(a)==numeric_ledger(b)
 assert a['numerical_comparison_pass'] and a['numerical_refinement_pass']
 assert a['code_sha256']==hashlib.sha256((ROOT/'src/p4_packet_error_ledger.py').read_bytes()).hexdigest()
 assert a['gamma_assessment']['resolved']==(case=='T2')
 if case=='T1':assert a['gamma_assessment']['scale']==1 and a['gamma_assessment']['relative_refinement_diagnostic']>.01 and not a['gamma_assessment']['physical_nonzero_claim']
 packet.append({'case':case,'gamma_TD':a['gamma_TD'],'gamma_FD':a['gamma_FD'],'combined_uncertainty':a['gamma_assessment']['combined_absolute_uncertainty'],'resolved':a['gamma_assessment']['resolved'],'numerical_flags':True})
a=json.loads((OUT/'residue_error_ledger.json').read_text());b=json.loads((ROOT/'data/raw/p4/residue_error_ledger/attempt1.json').read_text());assert numeric_ledger(a)==numeric_ledger(b)
assert a['finest_two_numerical_pass'] and a['A_B_combined_error_consistency'] and a['A_direct_interval_combined_consistency'] and not a['PathA_interval_certified'] and not a['overall_Phase4_gate_awarded']
# Reviewed orchestration and ledger implementations unchanged in the actual clean replay tree.
preliminary=json.loads((REVIEW/'checks.json').read_text());code={}
for name in ['src/p4_reproduction.py','src/p4_packet_error_ledger.py','src/p4_residue_error_ledger.py']:
 digest=hashlib.sha256((ROOT/name).read_bytes()).hexdigest();assert digest==hashlib.sha256((CLEAN/name).read_bytes()).hexdigest();code[name]=digest
assert code['src/p4_reproduction.py']==preliminary['input_sha256']['src/p4_reproduction.py']
assert code['src/p4_packet_error_ledger.py']=='0b5b10e4732fc206c1e4c246a99aad8871d8586d4e80f1ce9970e6111ae487dd'
assert code['src/p4_residue_error_ledger.py']=='d1ecb53ad7222ac3253ee8e263e5cf03a8d3c3de4652f19419388f3cd8dc5636'
result={'status':'FINAL_CLEAN_RUNTIME_EVIDENCE_CHECKS_PASS_NOT_PI_APPROVAL','commit':commit,'all22_stages_terminal0':True,'all145_tests_pass':True,'all9_generated_tables_byte_identical':True,'fresh_selected_pole_same_math':True,'certificate_comparisons':certificates,'packet_ledger_replays':packet,'residue_ledger_replay_same_numeric_values':True,'clean_tree_verified_now':True,'snapshot_inventory_files':len(json.loads((ROOT/'reports/phase_04/evidence_sha256.json').read_text())['files']),'protected_baseline_files':508,'published_inventory_sha256':snapshot.inventory_sha256,'wall_seconds':r['wall_seconds'],'child_user_seconds':r['child_user_seconds'],'child_maxrss_KiB':r['child_maxrss_KiB'],'scientific_code_sha256':code,'source_result_sha256':hashlib.sha256((OUT/'result.json').read_bytes()).hexdigest(),'commands_sha256':hashlib.sha256((OUT/'commands.json').read_bytes()).hexdigest(),'limitations':'Archived native evolutions are not rerun; proof replay reuses same algorithms and archived prerequisites; empirical and conditional interval errors remain distinct; T1/real continuation unresolved; P4.GH publication/PI approval separate; Phase5 unauthorized.'}
(REVIEW/'runtime_checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
