"""One preregistered matched LINEAR PDE probe; immutable inputs/resources."""
import argparse,hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]
INPUTS=('src/jl/p4_matched_evolution.jl','src/jl/p4_matched_packet_run.jl','src/jl/p4_incoming_null_data.jl','src/jl/p4_characteristic_exterior.jl','src/jl/p4_causal_ring.jl','src/jl/p4_ks_evolution.jl','src/jl/p4_time_boundary.jl','src/jl/p4_packet_profile.jl','configs/validation.yaml','data/processed/p4/packet_input_parameters.csv')
def main():
 p=argparse.ArgumentParser();p.add_argument('case',choices=('packet_T2_generic','packet_T1_cancellation'));p.add_argument('profile',choices=('coarse','medium','fine','initial_order5','initial_order6','initial_margin60','primitive_half','time_extended'));p.add_argument('slot',type=int);a=p.parse_args()
 if (a.case,a.slot) not in (('packet_T2_generic',3),('packet_T1_cancellation',1)):raise ValueError('unregistered matched physical probe')
 prefix=ROOT/f'data/raw/p4/matched_packet_{a.case}_slot{a.slot}_{a.profile}';log=Path(str(prefix)+'.log');res=Path(str(prefix)+'_resources.json')
 if log.exists() or res.exists():raise FileExistsError('existing attempt must be inspected/preserved; refusing duplicate or overwrite')
 hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in INPUTS};archive=ROOT/'data/raw/p4/matched_packet_source_versions';archive.mkdir(exist_ok=True);archived={}
 for name,digest in hashes.items():
  path=archive/(digest+Path(name).suffix)
  if not path.exists():path.write_bytes((ROOT/name).read_bytes())
  assert hashlib.sha256(path.read_bytes()).hexdigest()==digest;archived[name]=str(path.relative_to(ROOT))
 cmd=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_matched_packet_run.jl',a.case,a.profile,str(a.slot)]
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_DEPOT_PATH='/liuyutian/BH_TI/tools/depot');start=time.monotonic();utc=datetime.now(timezone.utc).isoformat()
 with log.open('x') as out:r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=out,stderr=subprocess.STDOUT)
 usage=resource.getrusage(resource.RUSAGE_CHILDREN)
 res.write_text(json.dumps(dict(command=cmd,started_UTC=utc,returncode=r.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime,input_sha256=hashes,archived_inputs=archived,scope='matched actual linear PDE; no complete quadratic GR packet'),indent=2)+'\n')
 print(json.dumps(dict(returncode=r.returncode,resources=str(res.relative_to(ROOT)))));return r.returncode
if __name__=='__main__':sys.exit(main())
