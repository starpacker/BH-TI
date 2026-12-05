"""Preregistered finite INITIAL-memory diagnostics; immutable attempts/resources."""
import argparse,csv,hashlib,io,json,os,resource,subprocess,sys,time
from datetime import datetime,timezone
from pathlib import Path
import yaml
ROOT=Path(__file__).resolve().parents[1]
PREREGISTERED='42647f70be8db32504f1b3c21504dbf295ad063d'
PAIR_FILE='data/raw/p4/incoming_particular_probe_inputs.csv'
PROFILES_FILE='data/raw/p4/incoming_memory_profiles.csv'
INDEX_FILE='data/raw/p4/incoming_memory_inventory_index.csv'
NATIVE_FILE='data/raw/p4/highprecision_native_memory/moments.csv'
CODE=('src/p4_incoming_memory_jobs.py','src/jl/p4_incoming_memory_run.jl','src/jl/p4_incoming_memory.jl','src/jl/p4_highprecision_input_flux.jl','src/jl/p4_incoming_initial_source.jl','src/jl/p4_incoming_particular.jl','src/jl/p4_incoming_null_data.jl','src/jl/p4_packet_profile.jl','src/jl/p4_time_boundary.jl','src/jl/p4_characteristic_exterior.jl')
INPUTS=CODE+('configs/validation.yaml',PAIR_FILE,PROFILES_FILE,INDEX_FILE,NATIVE_FILE,'data/processed/p4/packet_input_parameters.csv','data/raw/p4/incoming_primitive_terms_manifest.json')+tuple(f'data/raw/p4/incoming_initial_source_terms_manifest_order{n}.json' for n in (4,5,6))+tuple(f'data/raw/p4/incoming_initial_source_terms_order{n}_{a}.csv' for n in (4,5,6) for a in ('224','242','422'))+tuple(f'data/raw/p4/incoming_primitive_terms_{a}.csv' for a in ('224','242','422'))
SUFFIXES=('.log','_resources.json','_metadata.txt','_initial.csv','_result.csv','_polynomial.csv','_claim.json')
def registered_bytes(name):return subprocess.check_output(['git','show',PREREGISTERED+':'+name],cwd=ROOT)
def validate_contract(candidate):
 registered=yaml.safe_load(registered_bytes('configs/validation.yaml'))['incoming_memory_initial_v1']
 if candidate!=registered:raise ValueError('initial-memory contract differs from preregistration')
 return candidate
def contract():return validate_contract(yaml.safe_load((ROOT/'configs/validation.yaml').read_text())['incoming_memory_initial_v1'])
def pairs():
 if (ROOT/PAIR_FILE).read_bytes()!=registered_bytes(PAIR_FILE):raise ValueError('registered physical input pairs changed')
 rows=list(csv.DictReader((ROOT/PAIR_FILE).open()))
 expected=[(case,str(ref)) for case in ('packet_T2_generic','packet_T1_cancellation') for ref in (1,2,3)]
 if [(r['case'],r['reference_slot']) for r in rows]!=expected:raise ValueError('unregistered packet pair list')
 return rows
def write_csv(name,records):
 out=io.StringIO(newline='');w=csv.DictWriter(out,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)
 data=out.getvalue().encode();path=ROOT/name
 if path.exists():
  if path.read_bytes()!=data:raise ValueError('refusing to overwrite a different prepared inventory')
 else:path.write_bytes(data)
def prepare():
 c=contract();pairs();write_csv(PROFILES_FILE,[dict(label=label,**values) for label,values in c['profiles'].items()])
 primitive=json.loads((ROOT/'data/raw/p4/incoming_primitive_terms_manifest.json').read_text());index=[]
 for n in (4,5,6):
  inventory=json.loads((ROOT/f'data/raw/p4/incoming_initial_source_terms_manifest_order{n}.json').read_text())
  for row in inventory['records']:
   p=next(x for x in primitive['records'] if x['angles']==row['angles'])
   for item in (row,p):
    if hashlib.sha256((ROOT/item['file']).read_bytes()).hexdigest()!=item['sha256']:raise ValueError('prepared source inventory provenance mismatch')
   index.append(dict(initial_order=n,ell1=row['angles'][0],ell2=row['angles'][1],ell_output=row['angles'][2],source_file=row['file'],source_sha256=row['sha256'],primitive_file=p['file'],primitive_sha256=p['sha256']))
 write_csv(INDEX_FILE,index)
 native=list(csv.DictReader((ROOT/NATIVE_FILE).open()))
 if {(r['case'],r['reference_slot']) for r in native}!={(r['case'],r['reference_slot']) for r in pairs()}:raise ValueError('incomplete independent native references')
 return c
def plan(index,label,prefix):
 c=contract()
 if index not in range(1,7) or label not in c['profiles']:raise ValueError('unregistered initial-memory diagnostic')
 pair=pairs()[index-1];prefix=Path(prefix).resolve()
 if any(Path(str(prefix)+s).exists() for s in SUFFIXES):raise FileExistsError('preserve existing attempt, including partial evidence; refusing overwrite')
 return dict(index=index,label=label,prefix=prefix,pair=pair,profile=c['profiles'][label])
def main():
 p=argparse.ArgumentParser();sub=p.add_subparsers(dest='operation',required=True);sub.add_parser('prepare');run=sub.add_parser('run');run.add_argument('index',type=int);run.add_argument('profile');run.add_argument('--out',type=Path);a=p.parse_args()
 if a.operation=='prepare':prepare();print('prepared nine registered profiles and complete-source orders4/5/6');return 0
 prefix=a.out or ROOT/f'data/raw/p4/incoming_memory_v1_i{a.index}_{a.profile}';job=plan(a.index,a.profile,prefix);prepare();prefix=job['prefix'];prefix.parent.mkdir(parents=True,exist_ok=True)
 hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in INPUTS};archive=ROOT/'data/raw/p4/incoming_memory_source_versions';archive.mkdir(exist_ok=True);archived={}
 for name,digest in hashes.items():
  path=archive/(digest+Path(name).suffix)
  if not path.exists():path.write_bytes((ROOT/name).read_bytes())
  if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError('archived input hash mismatch')
  archived[name]=str(path.relative_to(ROOT))
 cmd=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_incoming_memory_run.jl',str(a.index),a.profile,str(prefix)]
 utc=datetime.now(timezone.utc).isoformat();claim=Path(str(prefix)+'_claim.json')
 with claim.open('x') as out:json.dump(dict(command=cmd,started_UTC=utc,input_sha256=hashes,archived_inputs=archived,scope='FINITE_INITIAL_HIERARCHY_NOT_BULK_GR_OR_CORNER_CERTIFICATE'),out,indent=2)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_DEPOT_PATH='/liuyutian/BH_TI/tools/depot');start=time.monotonic()
 with Path(str(prefix)+'.log').open('x') as out:r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=out,stderr=subprocess.STDOUT)
 usage=resource.getrusage(resource.RUSAGE_CHILDREN)
 Path(str(prefix)+'_resources.json').write_text(json.dumps(dict(command=cmd,started_UTC=utc,returncode=r.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime,input_sha256=hashes,archived_inputs=archived,scope='FINITE_INITIAL_HIERARCHY_NOT_BULK_GR_OR_CORNER_CERTIFICATE'),indent=2)+'\n')
 print(json.dumps(dict(returncode=r.returncode,index=a.index,profile=a.profile)));return r.returncode
if __name__=='__main__':sys.exit(main())
