"""Review-only guards and actual small analyzer redirections; no full replay or live reads."""
from pathlib import Path
import contextlib,hashlib,io,json,runpy,sys,tempfile
from unittest.mock import patch
import p4_reproduction as R
import p4_packet_error_ledger as P
ROOT=R.ROOT;OUT=ROOT/'data/raw/p4/production_reproduction_independent_review';result={}
# The actual dirty checkout must be rejected before a destination is created.
with tempfile.TemporaryDirectory() as d:
 target=Path(d)/'never_created'
 with patch.object(sys,'argv',['p4_reproduction','--out',str(target),'--julia','/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia']):
  try:R.main()
  except ValueError as e:assert 'clean checkout' in str(e)
  else:raise AssertionError('dirty checkout admitted')
 assert not target.exists();result['actual_dirty_checkout_rejected_before_output']=True
# Simulate only the git-clean predicate; actual completion guards must still stop before output/Snapshot.
for missing in ('T2','T1'):
 with tempfile.TemporaryDirectory() as d:
  target=Path(d)/'never_created';seen=[]
  def completion(prefix):
   seen.append(prefix.name)
   if missing in prefix.name:raise ValueError('completed resources required')
   return {'returncode':0}
  with patch.object(sys,'argv',['p4_reproduction','--out',str(target),'--julia','/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia']),patch.object(R.subprocess,'check_output',return_value=b''),patch.object(P,'require_completion',side_effect=completion),patch.object(P,'Snapshot',side_effect=AssertionError('Snapshot reached before both terminal guards')):
   try:R.main()
   except ValueError as e:assert 'completed resources' in str(e)
   else:raise AssertionError('live inputs admitted')
  assert not target.exists();result[missing+'_missing_resources_guard_before_snapshot_and_output']=seen
# Adapter edge cases and restoration: readonly reads and unsupported writes remain separate.
with tempfile.TemporaryDirectory() as d:
 base=Path(d);source=base/'raw';source.write_bytes(b'original');destination=base/'fresh'
 original=Path.open
 with R.redirect_outputs({source:destination}):
  with source.open('wb') as f:f.write(b'fresh')
  assert source.read_bytes()==b'original' and destination.read_bytes()==b'fresh'
  for mode in ('a','r+','w+'):
   try:source.open(mode)
   except ValueError:pass
   else:raise AssertionError('unsupported mode admitted')
 assert Path.open is original and source.read_bytes()==b'original';result['adapter_binary_exclusive_modes_and_restore']=True
# Run all three actual small benchmark analyzers with declared outputs; check every original byte unchanged.
benchmarks=[('linear','src/p4_linear_analyze.py',['results/benchmarks/linear_validation.json','results/benchmarks/linear_error_envelope.csv'],['--root',str(ROOT)]),('nonlinear','src/p4_benchmark_analyze.py',['results/benchmarks/nonlinear_validation.json'],[]),('direct','src/p4_direct_analyze.py',['results/benchmarks/direct_residue_validation.json'],[])]
result['actual_analyzers']={}
for label,script,outputs,argv in benchmarks:
 originals={name:(ROOT/name).read_bytes() for name in outputs}
 with tempfile.TemporaryDirectory() as d:
  mapping={ROOT/name:Path(d)/name for name in outputs};stdout=io.StringIO()
  with patch.object(sys,'argv',[script,*argv]),contextlib.redirect_stdout(stdout),R.redirect_outputs(mapping):runpy.run_path(str(ROOT/script),run_name='__main__')
  for name in outputs:
   content=(Path(d)/name).read_bytes();assert (ROOT/name).read_bytes()==originals[name]
   assert content==originals[name]
   destination=OUT/'generated_probes'/name;destination.parent.mkdir(parents=True,exist_ok=True);destination.write_bytes(content)
  (OUT/(label+'_analyzer.log')).write_text(stdout.getvalue());result['actual_analyzers'][label]={'declared_outputs':outputs,'all_generated_bytes_equal_pinned':True,'original_bytes_unchanged':True}
# Report dependency/scope bytes for this pending full replay.
files=['src/p4_reproduction.py','tests/test_p4_reproduction.py','reports/phase_04/evidence_sha256.json','reports/phase_04/approved_baseline_sha256.json']
result['input_sha256']={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files};result['status']='STATIC_GUARDS_AND_ACTUAL_SMALL_ANALYZER_PROBES_PASS_FULL_CLEAN_REPLAY_PENDING'
(OUT/'checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
