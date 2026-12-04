"""Read-only exact identity/provenance and terminal-diagnostic review."""
from pathlib import Path
import hashlib,csv,io,json
import sympy as s
import p4_incoming_memory_analysis as analysis
from p4_incoming_source_series import compile_incoming
ROOT=Path.cwd();OUT=ROOT/'data/raw/p4/high_precision_incoming_memory_review'
ident=json.loads((ROOT/'data/raw/p4/incoming_primitive_identity/identities.json').read_text())
manifest=json.loads((ROOT/'data/raw/p4/incoming_primitive_terms_manifest.json').read_text())
x,y=s.symbols('D1 D2');identities=[]
for row in ident['records']:
 a=tuple(row['angles']);source=[t for t in compile_incoming(a,4) if t['power']==0 and t['primitive']==1]
 exact=s.expand(sum(s.sympify(t['coefficient'])*x**t['jet1']*y**t['jet2'] for t in source))
 local=s.expand(sum(s.sympify(t['coefficient'])*x**t['jet1']*y**t['jet2'] for t in row['terms']))
 c=s.sympify(row['flux_coefficient']);assert s.expand(exact-c*x*x*y*y-(x+y)*local)==0
 assert s.expand(exact-s.sympify(row['complete_leading_c1']))==0
 record=next(r for r in manifest['records'] if tuple(r['angles'])==a)
 path=ROOT/record['file'];assert hashlib.sha256(path.read_bytes()).hexdigest()==record['sha256']
 text=path.read_text().splitlines();header=text[0].split(',');assert header[1:4]==list(map(str,a))
 assert s.Rational(header[4],header[5])==c
 saved=list(csv.DictReader(text[1:]));assert len(saved)==len(row['terms'])
 for old,new in zip(saved,row['terms']):
  assert (int(old['jet1']),int(old['jet2']))==(new['jet1'],new['jet2'])
  assert s.Rational(old['numerator'],old['denominator'])==s.sympify(new['coefficient'])
 identities.append(dict(angles=a,local_terms=len(saved),status='EXACT_SOURCE_IDENTITY_AND_RATIONAL_CSV_VERIFIED'))
for location,key in [('data/raw/p4/incoming_primitive_identity/identities.json','input_sha256'),('data/raw/p4/highprecision_native_memory/metadata.json','inputs'),('data/raw/p4/highprecision_input_flux_fixture/metadata.json','inputs')]:
 data=json.loads((ROOT/location).read_text())
 for path,digest in data[key].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
# All terminal data were observed after completion; no launcher/analysis main is called.
records=[];missing=[]
for i in range(1,7):
 for label in analysis.contract()['profiles']:
  path=ROOT/f'data/raw/p4/incoming_memory_v1_i{i}_{label}_resources.json'
  if not path.exists():missing.append([i,label]);continue
  records.append(analysis.analyze(i,label))
assert len(records)==54 and not missing and all(r['native_moment_resolved'] for r in records)
summary=dict(status='EXACT_IDENTITY_AND_COMPLETE54_TERMINAL_READONLY_REVIEW_PASS',identities=identities,terminal_records=len(records),all_native_moments_resolved=True,maximum_native_error=max(r['absolute_native_error'] for r in records),maximum_ideal_error=max(r['absolute_ideal_error'] for r in records),maximum_initial_constraint=max(r['initial_constraint'] for r in records),records=records,scope='Finite initial hierarchy, not bulk GR, full corner, interval or P4.5 acceptance')
(OUT/'checks.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='records'},indent=2))
files=['src/jl/p4_highprecision_input_flux.jl','src/jl/p4_incoming_memory.jl','src/jl/p4_incoming_particular.jl','src/p4_incoming_primitive_inventory.py','src/p4_incoming_memory_jobs.py','src/p4_incoming_memory_analysis.py','src/jl/p4_incoming_memory_run.jl','configs/validation.yaml']
(OUT/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
