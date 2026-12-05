"""Preregistered full-source coupled EEE candidates; preserve partial attempts."""
import argparse,csv,hashlib,json,os,resource,subprocess,sys,time,tempfile
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]
PROFILE='configs/p4_coupled_packet_profiles.csv'
PARALLEL_PROFILE='configs/p4_coupled_parallel_profiles.csv'
CODE=('p4_coupled_packet_run','p4_coupled_time_evolution','p4_coupled_initial_data','p4_complete_time_source','p4_matched_evolution','p4_causal_ring','p4_characteristic_exterior','p4_ks_evolution','p4_incoming_memory','p4_highprecision_input_flux','p4_incoming_initial_source','p4_incoming_null_data','p4_incoming_particular','p4_packet_profile','p4_time_boundary')
INPUTS=('src/p4_coupled_packet_jobs.py',PROFILE,'configs/validation.yaml','data/processed/p4/packet_input_parameters.csv','data/raw/p4/incoming_particular_probe_inputs.csv','data/raw/p4/incoming_memory_inventory_index.csv','data/raw/p4/complete_time_source_index.csv','data/raw/p4/complete_time_source_manifest.json','external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl')+tuple(f'src/jl/{n}.jl' for n in CODE)+tuple(f'data/raw/p4/complete_time_source_{d}_{a}.csv' for d in ('KS','EXTERIOR') for a in ('224','242','422'))+tuple(f'data/raw/p4/incoming_initial_source_terms_order{n}_{a}.csv' for n in (4,5,6) for a in ('224','242','422'))+tuple(f'data/raw/p4/incoming_primitive_terms_{a}.csv' for a in ('224','242','422'))
SUFFIXES=('_claim.json','.log','_wave.csv','_initial.csv','_final.bin','_metadata.txt','_resources.json')
def profiles(parallel=False):
    with (ROOT/(PARALLEL_PROFILE if parallel else PROFILE)).open() as f:return {r['label']:r for r in csv.DictReader(f)}
def runtime_environment(profile):
    threads=int(profile.get('threads','1'))
    if not 1<=threads<=6:raise ValueError('registered field thread count exceeds resource contract')
    return dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS=str(threads),JULIA_DEPOT_PATH='/liuyutian/BH_TI/tools/depot')
def publish_input(directory,data,suffix):
    directory=Path(directory);directory.mkdir(parents=True,exist_ok=True)
    digest=hashlib.sha256(data).hexdigest();target=directory/(digest+suffix)
    if not target.exists():
        with tempfile.NamedTemporaryFile(dir=directory,prefix='.pending-',delete=False) as f:
            temporary=Path(f.name)
            try:
                f.write(data);f.flush();os.fsync(f.fileno())
                try:os.link(temporary,target)
                except FileExistsError:pass
            finally:temporary.unlink(missing_ok=True)
    if hashlib.sha256(target.read_bytes()).hexdigest()!=digest:raise ValueError('scientific input archive hash mismatch')
    return target
def plan(case,label,prefix,parallel=False):
    if case not in ('packet_T2_generic','packet_T1_cancellation') or label not in profiles(parallel):raise ValueError('unregistered coupled candidate')
    prefix=Path(prefix).resolve()
    if any(Path(str(prefix)+s).exists() for s in SUFFIXES):raise FileExistsError('preserve existing attempt including partial outputs')
    return dict(case=case,label=label,prefix=prefix,profile=profiles(parallel)[label],profile_file=PARALLEL_PROFILE if parallel else PROFILE)
def archive_inputs(directory,extra_inputs=()):
    directory.mkdir(parents=True,exist_ok=True);hashes={};paths={}
    for name in INPUTS+tuple(extra_inputs):
        data=(ROOT/name).read_bytes();digest=hashlib.sha256(data).hexdigest();target=publish_input(directory,data,Path(name).suffix)
        hashes[name]=digest;paths[name]=str(target)
    return hashes,paths
def main():
    p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('profile');p.add_argument('--out',required=True,type=Path);p.add_argument('--preregistered',required=True);p.add_argument('--parallel-profiles',action='store_true');a=p.parse_args()
    profile_file=PARALLEL_PROFILE if a.parallel_profiles else PROFILE
    fixed=subprocess.check_output(['git','show',a.preregistered+':'+profile_file],cwd=ROOT)
    if fixed!=(ROOT/profile_file).read_bytes():raise ValueError('coupled profiles differ from preregistration')
    subprocess.run(['git','merge-base','--is-ancestor',a.preregistered,'HEAD'],cwd=ROOT,check=True)
    job=plan(a.case,a.profile,a.out,a.parallel_profiles);prefix=job['prefix'];prefix.parent.mkdir(parents=True,exist_ok=True)
    hashes,paths=archive_inputs(ROOT/'data/raw/p4/coupled_packet_source_versions',extra_inputs=(PARALLEL_PROFILE,) if a.parallel_profiles else ())
    cmd=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_coupled_packet_run.jl',a.case,a.profile,str(prefix)]
    if a.parallel_profiles:cmd.append(PARALLEL_PROFILE)
    env=runtime_environment(job['profile'])
    utc=datetime.now(timezone.utc).isoformat();record=dict(command=cmd,started_UTC=utc,preregistration=a.preregistered,input_sha256=hashes,archived_inputs=paths,runtime_environment={k:env[k] for k in ('OPENBLAS_NUM_THREADS','JULIA_NUM_THREADS','JULIA_DEPOT_PATH')},scope='COMPLETE_SECOND_ORDER_EEE_CANDIDATE_NOT_VALIDATED')
    with Path(str(prefix)+'_claim.json').open('x') as f:json.dump(record,f,indent=2)
    start=time.monotonic()
    with Path(str(prefix)+'.log').open('x') as f:r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
    u=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(returncode=r.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=u.ru_maxrss,child_user_seconds=u.ru_utime)
    with Path(str(prefix)+'_resources.json').open('x') as f:json.dump(record,f,indent=2)
    print(json.dumps(dict(returncode=r.returncode,case=a.case,profile=a.profile)));return r.returncode
if __name__=='__main__':sys.exit(main())
