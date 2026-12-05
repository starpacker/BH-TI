from pathlib import Path
import csv,json,hashlib,subprocess,tempfile,shutil
import p4_packet_fd_jobs as jobs
from p4_packet_reference_analysis import analyze_fd
ROOT=jobs.ROOT;OUT=ROOT/'data/raw/p4/packet_endpoint_independent_review'
checks={'preregistered':jobs.ENDPOINT_PREREGISTERED,'profiles':{},'admitted':[],'legacy':[],'rejections':[]}
for label,(h,s) in {'source4':(5,4),'source5':(5,5),'linear6':(6,3)}.items():
 for children in (False,True):
  with tempfile.TemporaryDirectory() as d:
   j=jobs.plan('packet_T2_generic',label,Path(d)/'unused',children=children,endpoint=True);jobs.preregistered_inputs(j)
   assert int(j['profile']['horizon_exponent'])==h and int(j['profile']['source_cutoff_exponent'])==s
   assert len(list(csv.DictReader((ROOT/j['grid']).open())))==81
 checks['profiles'][label]=dict(horizon=h,source=s)
for path in sorted((ROOT/'data/raw/p4').glob('packet_fd_endpoint*_resources.json')):
 r=json.loads(path.read_text())
 if r.get('returncode')!=0:continue
 p=Path(str(path)[:-len('_resources.json')]);a=analyze_fd(p)
 checks['admitted'].append(dict(prefix=p.name,result=a))
 for name in ('src/p4_packet_fd_jobs.py','src/jl/p4_packet_fd_run.jl'):
  assert r['input_sha256'][name]==hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
 # Portable prefix replay: only raw output files copied; content-addressed archives resolved in ROOT.
 with tempfile.TemporaryDirectory() as d:
  copy=Path(d)/p.name
  suffixes=['_claim.json','_resources.json','.log','_metadata.txt','_nodes.csv']+(['_coefficients.csv'] if 'coefficients' in a else [])
  for suffix in suffixes:shutil.copyfile(str(p)+suffix,str(copy)+suffix)
  assert analyze_fd(copy)['nodes']==81
  original=Path(str(copy)+'_metadata.txt').read_text()
  Path(str(copy)+'_metadata.txt').write_text(original.replace('horizon_exponent=5','horizon_exponent=4').replace('horizon_exponent=6','horizon_exponent=4'))
  try:analyze_fd(copy)
  except ValueError as e:assert 'endpoint metadata' in str(e);checks['rejections'].append('wrong endpoint metadata '+p.name)
  else:raise AssertionError('bad endpoint metadata admitted')
  Path(str(copy)+'_metadata.txt').write_text(original)
  resource=Path(str(copy)+'_resources.json');saved=json.loads(resource.read_text());bad=dict(saved,returncode=1);resource.write_text(json.dumps(bad))
  try:analyze_fd(copy)
  except ValueError as e:assert 'partial or failed' in str(e);checks['rejections'].append('nonzero terminal '+p.name)
  else:raise AssertionError('failed job admitted')
  resource.write_text(json.dumps(saved))
  nodes=Path(str(copy)+'_nodes.csv');nodes.write_text('\n'.join(nodes.read_text().splitlines()[:-1])+'\n')
  try:analyze_fd(copy)
  except ValueError as e:assert 'incomplete FD node' in str(e);checks['rejections'].append('truncated history '+p.name)
  else:raise AssertionError('truncated job admitted')
for stem in ('packet_fd_T2_coarse_attempt2','packet_fd_children_T2_coarse_attempt1','packet_fd_bounded_T2_band_coarse_attempt1'):
 a=analyze_fd(ROOT/'data/raw/p4'/stem);checks['legacy'].append(dict(prefix=stem,scope=a['scope'],nodes=a['nodes']))
# Record complete scope bytes, actual vendor interpretation, existing-wrapper defaults.
files=['src/p4_packet_fd_jobs.py','src/jl/p4_packet_fd_run.jl','src/p4_packet_reference_analysis.py','tests/test_p4_packet_endpoint.py','tests/p4_packet_endpoint_options.jl','data/raw/p4/packet_endpoint_batch/reproduce.py','theory/phase4/PACKET_ENDPOINT_CONTROLS.md',jobs.ENDPOINT_PROFILE,'src/jl/bhti_qfactor.jl','src/jl/p4_production.jl','external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl','external/BlackHoleNonlinearities.jl/jl/QFactor.jl']
checks['input_sha256']={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in files}
assert subprocess.check_output(['git','show',jobs.ENDPOINT_PREREGISTERED+':'+jobs.ENDPOINT_PROFILE],cwd=ROOT)==(ROOT/jobs.ENDPOINT_PROFILE).read_bytes()
# Compare with the previous bounded-production archive, not HEAD which predates bounded code.
r=json.loads((ROOT/'data/raw/p4/packet_fd_bounded_T2_band_coarse_attempt1_resources.json').read_text())
for name in ('src/p4_packet_fd_jobs.py','src/jl/p4_packet_fd_run.jl'):
 archived=ROOT/r['archived_inputs'][name]
 diff=subprocess.run(['diff','-u',str(archived),str(ROOT/name)],capture_output=True,text=True)
 assert diff.returncode in (0,1)
 (OUT/(Path(name).name+'.vs_bounded.diff')).write_text(diff.stdout)
checks['status']='SCOPED_ENDPOINT_CHECKS_PASS'
(OUT/'checks.json').write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps({k:v for k,v in checks.items() if k not in ('admitted','input_sha256')},indent=2));print('actual_terminal_admissions',len(checks['admitted']))
