"""Read-only profile/provenance review, with clearly synthetic rejection fixtures."""
from pathlib import Path
import csv,json,hashlib,subprocess,copy
from p4_coupled_packet_jobs import INPUTS,PROFILE,PARALLEL_PROFILE,profiles,runtime_environment
from p4_coupled_packet_analysis import analyze
root=Path.cwd();out=root/'data/raw/p4/coupled_parallel_independent_review';serial=profiles();parallel=profiles(True)
assert len(INPUTS)==42 and len(set(INPUTS))==42
same=dict(parallel['threaded_medium']);same.pop('threads');same['label']='medium';assert same==serial['medium']
controls={'parallel_initial_order4':'initial_order4','parallel_initial_order5':'initial_order5','parallel_initial_margin60':'initial_margin60','parallel_primitive_half':'primitive_half','parallel_time_extended':'time_extended','parallel_time_half':'time_half','parallel_inner125':'inner125','parallel_outer400':'outer400'}
for new,old in controls.items():
 same=dict(parallel[new]);same.pop('threads');same['label']=old;assert same==serial[old]
refined=parallel['refined64'];fine=serial['fine']
assert float(refined['dr'])==float(fine['dr'])/2 and float(refined['dt'])==float(fine['dt'])/2 and int(refined['exterior_intervals'])==2*int(fine['exterior_intervals'])
for p in parallel.values():assert p['threads']=='6' and runtime_environment(p)['JULIA_NUM_THREADS']=='6'
assert runtime_environment(serial['medium'])['JULIA_NUM_THREADS']=='1'
assert subprocess.check_output(['git','show','f1fc295a172910bf531ffb2ccca8218958e6e16c:'+PARALLEL_PROFILE],cwd=root)==(root/PARALLEL_PROFILE).read_bytes()
assert subprocess.check_output(['git','show','b2cee1ec8c1086750b3a068513a43fd0d3ab4ce1:'+PROFILE],cwd=root)==(root/PROFILE).read_bytes()
legacy=[]
for case in ('T1','T2'):
 for label in ('coarse','medium'):
  prefix=root/f'data/raw/p4/coupled_packet_{case}_{label}_attempt1';record=analyze(prefix)
  legacy.append(dict(prefix=prefix.name,gamma3=record['gamma3'],rows=record['rows'],accepted=True))
actual=root/'data/raw/p4/coupled_packet_T2_threaded_medium_attempt1';claim=json.loads(Path(str(actual)+'_claim.json').read_text())
assert set(claim['input_sha256'])==set(INPUTS)|{PARALLEL_PROFILE} and len(claim['command'])==7
for name,digest in claim['input_sha256'].items():assert hashlib.sha256(Path(claim['archived_inputs'][name]).read_bytes()).hexdigest()==digest
negative=[]
for name in ('missing_extra_map','wrong_profile_argument','wrong_recorded_threads','wrong_native_threads'):
 pref=out/'rejection_fixture'/name/actual.name;pref.parent.mkdir(parents=True,exist_ok=True)
 c=copy.deepcopy(claim);r=copy.deepcopy(claim);r['returncode']=0
 if name=='missing_extra_map':
  for obj in (c,r):obj['input_sha256'].pop(PARALLEL_PROFILE);obj['archived_inputs'].pop(PARALLEL_PROFILE)
 elif name=='wrong_profile_argument':
  for obj in (c,r):obj['command'][-1]=PROFILE
 elif name=='wrong_recorded_threads':
  for obj in (c,r):obj['runtime_environment']['JULIA_NUM_THREADS']='4'
 Path(str(pref)+'_claim.json').write_text(json.dumps(c,indent=2)+'\n');Path(str(pref)+'_resources.json').write_text(json.dumps(r,indent=2)+'\n')
 Path(str(pref)+'_metadata.txt').write_text('scope=COMPLETE_SECOND_ORDER_EEE_CANDIDATE_NOT_VALIDATED\nThreads=4 parallel_fields=true\n')
 try:analyze(pref)
 except ValueError as exc:negative.append(dict(fixture=name,rejected=True,reason=str(exc)))
 else:raise AssertionError('invalid parallel fixture admitted')
summary=dict(status='PARALLEL_PROFILE_AND_BACKWARD_ADMISSION_CHECKS_PASS',legacy_records=legacy,unchanged_original_profiles=True,threaded_medium_geometry_matches_legacy=True,original_control_geometries_preserved=True,refined64='dr/dt halves, exterior intervals doubles relative to serialfine',actual_parallel_claim_archive_inputs=len(claim['input_sha256']),synthetic_rejections=negative,scope='No physical parallel result inferred before terminal completion')
(out/'checks.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
files=['src/jl/p4_coupled_time_evolution.jl','src/jl/p4_coupled_packet_run.jl','src/p4_coupled_packet_jobs.py','src/p4_coupled_packet_analysis.py',PARALLEL_PROFILE,'tests/p4_coupled_parallel.jl','theory/phase4/COUPLED_PARALLEL_PREREGISTRATION.md']
(out/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
