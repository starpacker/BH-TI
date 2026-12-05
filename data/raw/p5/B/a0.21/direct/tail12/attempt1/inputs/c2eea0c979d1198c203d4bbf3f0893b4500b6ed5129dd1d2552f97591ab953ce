"""One registered linear PDE worker with immutable input and resource capture."""
import argparse,hashlib,json,os,resource,subprocess,sys,time
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
INPUTS=('src/jl/p4_linear_packet.jl','src/jl/p4_linear_packet_run.jl','src/jl/p4_time_boundary.jl','src/jl/p4_packet_profile.jl','src/jl/p4_ks_evolution.jl','configs/validation.yaml','data/processed/p4/packet_input_parameters.csv')
def main():
 p=argparse.ArgumentParser();p.add_argument('case',choices=('packet_T2_generic','packet_T1_cancellation'));p.add_argument('profile',choices=('coarse','medium','fine','boundary_outer','boundary_inner','order2','order4','primitive_fine','time_extended'));p.add_argument('slot',type=int,choices=(1,2,3));a=p.parse_args()
 prefix=ROOT/f'data/raw/p4/linear_packet_{a.case}_slot{a.slot}_{a.profile}'
 log=Path(str(prefix)+'.log');record=Path(str(prefix)+'_resources.json')
 if log.exists() or record.exists():raise FileExistsError('existing attempt must be inspected/preserved; refusing to overwrite or duplicate')
 hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in INPUTS}
 archive=ROOT/'data/raw/p4/linear_packet_source_versions';archive.mkdir(exist_ok=True)
 archived={}
 for name,digest in hashes.items():
  target=archive/(digest+Path(name).suffix)
  if not target.exists():target.write_bytes((ROOT/name).read_bytes())
  assert hashlib.sha256(target.read_bytes()).hexdigest()==digest
  archived[name]=str(target.relative_to(ROOT))
 command=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_linear_packet_run.jl',a.case,a.profile,str(a.slot)]
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_DEPOT_PATH='/liuyutian/BH_TI/tools/depot')
 started=datetime.now(timezone.utc).isoformat();start=time.monotonic()
 with log.open('x') as stream:result=subprocess.run(command,cwd=ROOT,env=env,stdout=stream,stderr=subprocess.STDOUT)
 usage=resource.getrusage(resource.RUSAGE_CHILDREN)
 record.write_text(json.dumps(dict(command=command,started_UTC=started,returncode=result.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime,child_system_seconds=usage.ru_stime,input_sha256=hashes,archived_inputs=archived,scope='independent linear PDE only; no quadratic packet/source evolved'),indent=2)+'\n')
 print(json.dumps(dict(returncode=result.returncode,resources=str(record.relative_to(ROOT)))))
 return result.returncode
if __name__=='__main__':sys.exit(main())
