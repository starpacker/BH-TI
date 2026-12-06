"""Registered actual real-frequency data, no complex-residue input."""
import argparse,concurrent.futures,csv,hashlib,json,os,resource,subprocess,time
from pathlib import Path
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_reflection_jobs import CORE_SHA
from p4_coupled_packet_jobs import publish_input

def worker(index,jobs,base,core,c,reg,driver):
    directory=base/f'worker{index}';directory.mkdir();manifest=directory/'jobs.csv'
    with manifest.open('x',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['a','radius','tolerance','order','prefix'])
        for a,r,t,o in jobs:
            out=ROOT/f'data/raw/p5/B/a{a}/real/R{r}/attempt1'
            claim_attempt(out,dict(scope='ACTUAL_STATIONARY_REAL_KERNEL_NOT_FINITE_PACKET',a=a,radius=r,tolerance=t,quadrature_order=o,preregistration=reg,native_core_commit=CORE_SHA,batch=str(base),worker=index))
            w.writerow([a,r,t,o,str(out/'data')])
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=c['resources']['depot'],P5_CORE_SNAPSHOT=str(core),BHN_ROOT=str(core/'external/BlackHoleNonlinearities.jl'))
    command=[c['resources']['julia'],'--startup-file=no','--project='+str(core/'external/BlackHoleNonlinearities.jl'),str(driver),str(manifest)];start=time.monotonic()
    with (directory/'stdout.log').open('x') as log:
        child=subprocess.Popen(command,cwd=core,env=env,stdout=log,stderr=subprocess.STDOUT);(directory/'pid.json').write_text(json.dumps(dict(pid=child.pid,parent_pid=os.getpid())));code=child.wait()
    result=dict(returncode=code,wall_seconds=time.monotonic()-start,command=command,status='TERMINAL_EACH_DATASET_REQUIRES_VALIDATION')
    (directory/'resources.json').write_text(json.dumps(result,indent=2)+'\n');return result

def main():
    p=argparse.ArgumentParser();p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--preregistered',required=True);a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);core=a.snapshot.resolve();base=a.outdir.resolve()
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA or subprocess.check_output(['git','status','--porcelain'],cwd=core):raise ValueError('immutable native core required')
    rd=c['experiment_B']['real_data'];jobs=[(parameter['a'],r,t,o) for r,t,o in zip(rd['radius_profiles'],rd['tolerances'],rd['quad_orders']) for parameter in c['experiment_B']['parameters']]
    hashes={str(f.relative_to(core)):hashlib.sha256(f.read_bytes()).hexdigest() for directory,pattern in [('src/jl','*.jl'),('external/BlackHoleNonlinearities.jl/jl','**/*.jl')] for f in sorted((core/directory).glob(pattern))}
    claim_attempt(base,dict(scope='REAL_STATIONARY_SAMPLES_NOT_FINITE_PACKET_MEASUREMENTS',status='RUNNING_NOT_VALIDATED',preregistration=a.preregistered,jobs=jobs,workers=2,pid=os.getpid(),native_core_commit=CORE_SHA,native_sha256=hashes,dispatcher_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))
    driver=publish_input(base/'inputs',(ROOT/'src/jl/p5_real_kernel_data.jl').read_bytes(),'.jl')
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results=[f.result() for f in [pool.submit(worker,i,jobs[i::2],base,core,c,a.preregistered,driver) for i in range(2)]]
    u=resource.getrusage(resource.RUSAGE_CHILDREN)
    (base/'resources.json').write_text(json.dumps(dict(workers=results,total_child_user_seconds=u.ru_utime,maximum_child_rss_KiB=u.ru_maxrss,status='TERMINAL_NOT_SCIENTIFIC_VALIDATION'),indent=2)+'\n')
    return 0 if all(r['returncode']==0 for r in results) else 1

if __name__=='__main__':raise SystemExit(main())
