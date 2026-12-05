"""Independent real-frequency packet jobs bound to pre-output compact grids."""
import argparse,csv,hashlib,json,os,resource,subprocess,sys,time,tempfile
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
PREREGISTERED='de98fb7e379e32d4083805509981221a07c25654'
CHILD_PREREGISTERED='0754b7db5eec85b2959b920600cbdbf63848bb7c'
PROFILE='configs/p4_packet_fd_profiles.csv'
BOUNDED_PROFILE='configs/p4_packet_bounded_fd_profiles.csv'
BOUNDED_PREREGISTERED='1037d0c1bcc194c3943028ad7fe0d229c07d480e'
ENDPOINT_PROFILE='configs/p4_packet_endpoint_fd_profiles.csv'
ENDPOINT_PREREGISTERED='25647898f95130e30e9ae9b7b3a005dec5526f38'
def runtime_environment():
    return dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH='/liuyutian/BH_TI/tools/depot',BHN_ROOT=str(ROOT/'external/BlackHoleNonlinearities.jl'))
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
    if hashlib.sha256(target.read_bytes()).hexdigest()!=digest:raise ValueError('FD archive hash mismatch')
    return target
def profiles(bounded=False,endpoint=False):
    if bounded and endpoint:raise ValueError('choose exactly one FD profile family')
    with (ROOT/(ENDPOINT_PROFILE if endpoint else (BOUNDED_PROFILE if bounded else PROFILE))).open() as f:return {r['label']:r for r in csv.DictReader(f)}
def plan(case,label,prefix,children=False,bounded=False,endpoint=False):
    if bounded and (children or endpoint):raise ValueError('choose exactly one FD operation')
    available=profiles(bounded,endpoint)
    if case not in ('packet_T2_generic','packet_T1_cancellation') or label not in available:raise ValueError('unregistered FD physical case/profile')
    prefix=Path(prefix).resolve();profile=available[label]
    if endpoint and not 0<int(profile['source_cutoff_exponent'])<=int(profile['horizon_exponent']):raise ValueError('source cutoff must not require linear extrapolation')
    if any(Path(str(prefix)+s).exists() for s in ('_claim.json','.log','_nodes.csv','_coefficients.csv','_metadata.txt','_resources.json')):raise FileExistsError('preserve all partial FD attempts')
    stem='fd_bounded_grid' if bounded else ('fd_child_grid' if children else 'fd_grid')
    return dict(case=case,label=label,profile=profile,prefix=prefix,children=children,bounded=bounded,endpoint=endpoint,profile_file=ENDPOINT_PROFILE if endpoint else (BOUNDED_PROFILE if bounded else PROFILE),grid=f"data/raw/p4/{stem}_{case}_n{profile['order']}.csv")
def inputs(job):
    return ('src/p4_packet_fd_jobs.py','src/jl/p4_packet_fd_run.jl','src/jl/p4_production.jl','src/jl/bhti_qfactor.jl',job.get('profile_file',PROFILE),job['grid'],'data/processed/p4/packet_input_parameters.csv','src/p4_packet_frequency_grid.py','src/p4_packet_inputs.py','external/BlackHoleNonlinearities.jl/Project.toml','external/BlackHoleNonlinearities.jl/Manifest.toml')+tuple(str(p.relative_to(ROOT)) for p in sorted((ROOT/'external/BlackHoleNonlinearities.jl/jl').rglob('*.jl')))
def preregistered_inputs(job):
    registered=ENDPOINT_PREREGISTERED if job.get('endpoint',False) else (BOUNDED_PREREGISTERED if job.get('bounded',False) else (CHILD_PREREGISTERED if job.get('children',False) else PREREGISTERED))
    for name in (job.get('profile_file',PROFILE),job['grid'],'data/processed/p4/packet_input_parameters.csv'):
        if subprocess.check_output(['git','show',registered+':'+name],cwd=ROOT)!=(ROOT/name).read_bytes():raise ValueError('FD input differs from preregistration')
    subprocess.run(['git','merge-base','--is-ancestor',registered,'HEAD'],cwd=ROOT,check=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('case');p.add_argument('profile');p.add_argument('--out',required=True,type=Path);p.add_argument('--children',action='store_true');group=p.add_mutually_exclusive_group();group.add_argument('--bounded',action='store_true');group.add_argument('--endpoint',action='store_true');a=p.parse_args();job=plan(a.case,a.profile,a.out,a.children,a.bounded,a.endpoint);preregistered_inputs(job)
    prefix=job['prefix'];prefix.parent.mkdir(parents=True,exist_ok=True);archive=ROOT/'data/raw/p4/packet_fd_source_versions';archive.mkdir(exist_ok=True);hashes={};paths={}
    for name in inputs(job):
        data=(ROOT/name).read_bytes();h=hashlib.sha256(data).hexdigest();target=publish_input(archive,data,Path(name).suffix)
        hashes[name]=h;paths[name]=str(target.relative_to(ROOT))
    cmd=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','--project=external/BlackHoleNonlinearities.jl','src/jl/p4_packet_fd_run.jl',a.case,a.profile,str(prefix)]
    if a.endpoint:cmd.append('endpoint_children' if a.children else 'endpoint')
    elif a.children:cmd.append('children')
    elif a.bounded:cmd.append('bounded')
    env=runtime_environment()
    scope=('INDEPENDENT_FULL_SOURCE_FD_ENDPOINT_CHILD_COEFFICIENTS_NOT_TAIL_CERTIFICATE' if a.children else 'INDEPENDENT_FULL_SOURCE_FD_ENDPOINT_PACKET_NOT_TAIL_CERTIFICATE') if a.endpoint else ('INDEPENDENT_FULL_SOURCE_FD_BOUNDED_PACKET_NOT_TAIL_CERTIFICATE' if a.bounded else ('INDEPENDENT_FULL_SOURCE_FD_CHILD_COEFFICIENTS_NOT_TAIL_CERTIFICATE' if a.children else 'INDEPENDENT_FULL_SOURCE_FD_PACKET_QUADRATURE_NOT_TAIL_CERTIFICATE'))
    record=dict(command=cmd,kind=cmd[7] if len(cmd)==8 else 'cyclic',started_UTC=datetime.now(timezone.utc).isoformat(),input_sha256=hashes,archived_inputs=paths,preregistration=ENDPOINT_PREREGISTERED if a.endpoint else (BOUNDED_PREREGISTERED if a.bounded else (CHILD_PREREGISTERED if a.children else PREREGISTERED)),runtime_environment={k:env[k] for k in ('BHN_ROOT','OPENBLAS_NUM_THREADS','JULIA_NUM_THREADS','JULIA_DEPOT_PATH')},scope=scope)
    with Path(str(prefix)+'_claim.json').open('x') as f:json.dump(record,f,indent=2)
    start=time.monotonic()
    with Path(str(prefix)+'.log').open('x') as f:r=subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT)
    usage=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(returncode=r.returncode,wall_seconds=time.monotonic()-start,child_maxrss_KiB=usage.ru_maxrss,child_user_seconds=usage.ru_utime)
    with Path(str(prefix)+'_resources.json').open('x') as f:json.dump(record,f,indent=2)
    print(json.dumps(dict(returncode=r.returncode,case=a.case,profile=a.profile)));return r.returncode
if __name__=='__main__':sys.exit(main())
