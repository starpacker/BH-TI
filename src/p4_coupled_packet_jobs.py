"""Preregistered full-source coupled EEE candidates; preserve partial attempts."""
import argparse,csv,hashlib,json,os,resource,subprocess,sys,time
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]
PROFILE='configs/p4_coupled_packet_profiles.csv'
CODE=('p4_coupled_packet_run','p4_coupled_time_evolution','p4_coupled_initial_data','p4_complete_time_source','p4_matched_evolution','p4_causal_ring','p4_characteristic_exterior','p4_ks_evolution','p4_incoming_memory','p4_highprecision_input_flux','p4_incoming_initial_source','p4_incoming_null_data','p4_incoming_particular','p4_packet_profile','p4_time_boundary')
INPUTS=('src/p4_coupled_packet_jobs.py',PROFILE,'configs/validation.yaml','data/processed/p4/packet_input_parameters.csv','data/raw/p4/incoming_particular_probe_inputs.csv','data/raw/p4/incoming_memory_inventory_index.csv','data/raw/p4/complete_time_source_index.csv','data/raw/p4/complete_time_source_manifest.json','external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl')+tuple(f'src/jl/{n}.jl' for n in CODE)+tuple(f'data/raw/p4/complete_time_source_{d}_{a}.csv' for d in ('KS','EXTERIOR') for a in ('224','242','422'))+tuple(f'data/raw/p4/incoming_initial_source_terms_order{n}_{a}.csv' for n in (4,5,6) for a in ('224','242','422'))+tuple(f'data/raw/p4/incoming_primitive_terms_{a}.csv' for a in ('224','242','422'))
SUFFIXES=('_claim.json','.log','_wave.csv','_initial.csv','_final.bin','_metadata.txt','_resources.json')
def profiles():
    with (ROOT/PROFILE).open() as f:return {r['label']:r for r in csv.DictReader(f)}
def plan(case,label,prefix):
    if case not in ('packet_T2_generic','packet_T1_cancellation') or label not in profiles():raise ValueError('unregistered coupled candidate')
    prefix=Path(prefix).resolve()
    if any(Path(str(prefix)+s).exists() for s in SUFFIXES):raise FileExistsError('preserve existing attempt including partial outputs')
    return dict(case=case,label=label,prefix=prefix,profile=profiles()[label])
def archive_inputs(directory):
    directory.mkdir(parents=True,exist_ok=True);hashes={};paths={}
    for name in INPUTS:
        data=(ROOT/name).read_bytes();digest=hashlib.sha256(data).hexdigest();target=directory/(digest+Path(name).suffix)
        if not target.exists():target.write_bytes(data)
        if hashlib.sha256(target.read_bytes()).hexdigest()!=digest:raise ValueError('scientific input archive hash mismatch')
        hashes[name]=digest;paths[name]=str(target)
    return hashes,paths
def main():
    p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('profile');p.add_argument('--out',required=True,type=Path);p.add_argument('--preregistered',required=True);a=p.parse_args()
    fixed=subprocess.check_output(['git','show',a.preregistered+':'+PROFILE],cwd=ROOT)
    if fixed!=(ROOT/PROFILE).read_bytes():raise ValueError('coupled profiles differ from preregistration')
    subprocess.run(['git','merge-base','--is-ancestor',a.preregistered,'HEAD'],cwd=ROOT,check=True)
    job=plan(a.case,a.profile,a.out);prefix=job['prefix'];prefix.parent.mkdir(parents=True,exist_ok=True)
    hashes,paths=archive_inputs(ROOT/'data/raw/p4/coupled_packet_source_versions')
    cmd=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_coupled_packet_run.jl',a.case,a.profile,str(prefix)]
    utc=datetime.now(timezone.utc).isoformat();record=dict(command=cmd,started_UTC=utc,preregistration=a.preregistered,input_sha256=hashes,archived_inputs=paths,scope='COMPLETE_SECOND_ORDER_EEE_CANDIDATE_NOT_VALIDATED')
    with Path(str(prefix)+'_claim.json').open('x') as f:json.dump(record,f,indent=2)
    start=time.monotonic();env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_DEPOT_PATH='/liuyutian/BH_TI/tools/depot')
    with Path(str(prefix)+'.log').open('x') as f:r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
    u=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(returncode=r.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=u.ru_maxrss,child_user_seconds=u.ru_utime)
    with Path(str(prefix)+'_resources.json').open('x') as f:json.dump(record,f,indent=2)
    print(json.dumps(dict(returncode=r.returncode,case=a.case,profile=a.profile)));return r.returncode
if __name__=='__main__':sys.exit(main())
