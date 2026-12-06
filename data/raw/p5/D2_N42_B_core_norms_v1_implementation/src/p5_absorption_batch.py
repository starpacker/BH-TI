"""Amortize Julia loading across the unchanged registered stationary A solves.

No finite packet or scientific gate is certified by this dispatcher.
"""
import argparse,concurrent.futures,csv,hashlib,json,os,resource,subprocess,time
from pathlib import Path
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_absorption_jobs import build_plan
from p4_coupled_packet_jobs import publish_input
from p5_reflection_jobs import CORE_SHA

DRIVER='''include(joinpath(ENV["P5_CORE_SNAPSHOT"],"src/jl/p5_absorption.jl"))
for line in readlines(ARGS[1])[2:end]
    profile,prefix=split(line,',')
    println("START_ACTUAL_CASE ",prefix);flush(stdout)
    p5_absorption(profile,prefix)
    println("END_ACTUAL_CASE ",prefix);flush(stdout)
    GC.gc()
end
'''

def stationary_jobs(config):
    return [(pair['id'],protocol,profile['name'])
            for profile in config['numerics']['real_stationary_profiles']
            for pair in config['experiment_A']['pairs']
            for protocol in config['experiment_A']['allowed_protocols']]

def worker(index,jobs,base,core,c,reg,driver):
    directory=base/f'worker{index}';directory.mkdir()
    manifest=directory/'jobs.csv'
    with manifest.open('x',newline='') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(['profile','prefix'])
        for pair,protocol,profile in jobs:
            plan=build_plan(ROOT,reg,pair,protocol,profile)
            out=ROOT/f'data/raw/p5/A/{pair}/{protocol}/{profile}/batch_v1_attempt1'
            if out.parent.joinpath('attempt1').exists():
                # Preserve every old attempt; the batch claim records its exclusion.
                continue
            claim_attempt(out,dict(**plan,native_source_commit=CORE_SHA,batch=str(base),worker=index))
            row=dict(plan['spec'],pair=pair,protocol=protocol,omega1=plan['pair']['omega1'],omega2=plan['pair']['omega2'])
            spec=out/'profile.csv'
            with spec.open('x',newline='') as sf:
                w=csv.DictWriter(sf,fieldnames=list(row),lineterminator='\n');w.writeheader();w.writerow(row)
            writer.writerow([str(spec),str(out/'data')])
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=c['resources']['depot'],P5_CORE_SNAPSHOT=str(core),P5_PREREGISTERED=reg,BHN_ROOT=str(core/'external/BlackHoleNonlinearities.jl'))
    command=[c['resources']['julia'],'--startup-file=no','--project='+str(core/'external/BlackHoleNonlinearities.jl'),str(driver),str(manifest)]
    start=time.monotonic()
    with (directory/'stdout.log').open('x') as log:
        child=subprocess.Popen(command,cwd=core,env=env,stdout=log,stderr=subprocess.STDOUT)
        (directory/'pid.json').write_text(json.dumps(dict(pid=child.pid,parent_pid=os.getpid())))
        code=child.wait()
    # subprocess resource usage is process-global across the two concurrent
    # children. Do not label that cumulative figure as per-worker usage.
    result=dict(returncode=code,wall_seconds=time.monotonic()-start,command=command,
                status='BATCH_TERMINAL_CHECK_EACH_CASE' if code==0 else 'FAILED_PARTIAL_BATCH_PRESERVED')
    (directory/'resources.json').write_text(json.dumps(result,indent=2)+'\n')
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--preregistered',required=True);a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);core=a.snapshot.resolve()
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA:raise ValueError('wrong core')
    if subprocess.check_output(['git','status','--porcelain'],cwd=core):raise ValueError('modified core')
    base=a.outdir.resolve();jobs=stationary_jobs(c)
    hashes={str(f.relative_to(core)):hashlib.sha256(f.read_bytes()).hexdigest() for directory,pattern in [('src','*.py'),('src/jl','*.jl'),('external/BlackHoleNonlinearities.jl/jl','**/*.jl')] for f in sorted((core/directory).glob(pattern))}
    claim_attempt(base,dict(status='RUNNING_NOT_VALIDATED',scope='STATIONARY_MIXED_GAMMA_NOT_FINITE_A3',preregistration=a.preregistered,native_source_commit=CORE_SHA,native_source_sha256=hashes,jobs=jobs,workers=2,pid=os.getpid(),excluded_old_attempts='Every existing individual attempt1 is preserved and excluded',dispatcher_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))
    driver=publish_input(base/'inputs',DRIVER.encode(),'.jl')
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futures=[pool.submit(worker,index,jobs[index::2],base,core,c,a.preregistered,driver) for index in range(2)]
        results=[f.result() for f in futures]
    u=resource.getrusage(resource.RUSAGE_CHILDREN)
    (base/'resources.json').write_text(json.dumps(dict(workers=results,total_child_user_seconds=u.ru_utime,maximum_child_rss_KiB=u.ru_maxrss,status='TERMINAL_NOT_SCIENTIFIC_VALIDATION'),indent=2)+'\n')
    return 0 if all(r['returncode']==0 for r in results) else 1

if __name__=='__main__':raise SystemExit(main())
