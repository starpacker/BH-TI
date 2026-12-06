"""Fixed registered B campaign dispatch from an immutable native source snapshot.

Only schedules actual workers; no scientific result, error bound or gate PASS.
Existing attempts (including partial/failed) are never overwritten/restarted.
"""
import argparse,concurrent.futures,hashlib,json,os,subprocess,sys,time
from pathlib import Path
from p5_campaign import ROOT,load_registration


def make_b_jobs(output_root,registration):
    output_root=Path(output_root).resolve();c=load_registration(ROOT,registration);jobs=[]
    common=['--preregistered',registration]
    def add(kind,a,label,first=None,stop=None):
        if kind=='direct':
            suffix='attempt1';parent=output_root/f'data/raw/p5/B/a{a}/direct/{label}'
            command=[sys.executable,'src/p5_direct_residue.py','--a',a,'--variant',label,*common]
        else:
            suffix='attempt1' if first is None else f'nodes{first:02}_{stop-1:02}_attempt1';parent=output_root/f'data/raw/p5/B/a{a}/complex/{label}'
            command=[sys.executable,'src/p5_complex_jobs.py','--a',a,'--profile',label,*common]
            if first is not None:command+=['--first',str(first),'--stop',str(stop)]
        outdir=parent/suffix;command+=['--outdir',str(outdir)]
        job=dict(id=f'B_{kind}_a{a}_{label}_{suffix}',kind=kind,a=a,profile=label,outdir=str(outdir),command=command)
        if first is not None:job.update(first=first,stop=stop)
        jobs.append(job)
    direct_labels=['boundary','regulator','rescaling','precision','tail8','tail12','tail16','horizon1e-7','horizon1e-9']
    for label in direct_labels:
        for p in c['experiment_B']['parameters']:add('direct',p['a'],label)
    for label in ['regulator','rescaling','exchange','precision']:
        for a in ['0.21','0.23','0.27','0.29']:add('complex',a,label)
    for label in ['medium','fine','boundary']:
        N=c['experiment_B']['path_A_profiles'][label]['nodes']
        for a in ['0.21','0.23','0.27','0.29']:
            for first in range(0,N,8):add('complex',a,label,first,min(N,first+8))
    return jobs


def run_one(job,snapshot,logs):
    out=Path(job['outdir']);base=dict(id=job['id'],outdir=str(out),command=job['command'])
    if out.exists():
        path=out/'resources.json'
        if path.is_file():
            return dict(**base,state='PREEXISTING_TERMINAL_NOT_REDISPATCHED',returncode=json.loads(path.read_text())['returncode'])
        return dict(**base,state='PREEXISTING_PARTIAL_NOT_REDISPATCHED',returncode=None)
    logs=Path(logs);logs.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy();env.update(PYTHONPATH='/liuyutian/BH_TI/tools/python-phase4:'+str(Path(snapshot)/'src'),OPENBLAS_NUM_THREADS='1')
    start=time.time()
    with (logs/(job['id']+'.log')).open('x') as log:
        child=subprocess.Popen(job['command'],cwd=snapshot,env=env,stdout=log,stderr=subprocess.STDOUT)
        code=child.wait()
    return dict(**base,state='NATIVE_FINISHED_SCIENCE_UNVALIDATED' if code==0 else 'NATIVE_FAILED_RETAINED',returncode=code,backend_pid=child.pid,started_unix=start,finished_unix=time.time(),wall_seconds=time.time()-start,solver_attempt_directory_created=out.exists())


def main():
    p=argparse.ArgumentParser();p.add_argument('--plan',required=True,type=Path);p.add_argument('--snapshot',required=True,type=Path);p.add_argument('--snapshot-sha',required=True);p.add_argument('--record-dir',required=True,type=Path);p.add_argument('--workers',type=int,default=8);a=p.parse_args()
    if not 1<=a.workers<=8:raise ValueError('operational amendment caps native B workers at8')
    actual=subprocess.check_output(['git','rev-parse','HEAD'],cwd=a.snapshot,text=True).strip()
    if actual!=a.snapshot_sha:raise ValueError('native snapshot SHA mismatch')
    if subprocess.check_output(['git','status','--porcelain'],cwd=a.snapshot):raise ValueError('native snapshot must be clean')
    plan=json.loads(a.plan.read_text());jobs=plan['jobs'];assert len({j['id'] for j in jobs})==len(jobs)
    for j in jobs:
        out=Path(j['outdir']).resolve()
        if not out.is_relative_to(ROOT/'data/raw/p5'):raise ValueError('job output outside declared Phase5 data tree')
    a.record_dir.mkdir(parents=True,exist_ok=False)
    claim=dict(status='RUNNING_NOT_SCIENTIFIC_VALIDATION',pid=os.getpid(),workers=a.workers,native_source_snapshot=str(a.snapshot.resolve()),native_source_commit=actual,preregistration=plan['preregistration'],plan_sha256=hashlib.sha256(a.plan.read_bytes()).hexdigest(),controller_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),started_unix=time.time(),job_count=len(jobs),jobs=jobs)
    (a.record_dir/'claim.json').write_text(json.dumps(claim,indent=2)+'\n');done=[]
    def checkpoint(terminal=False):
        state=dict(status='TERMINAL_NATIVE_EXECUTION_ONLY' if terminal else 'RUNNING_NOT_SCIENTIFIC_VALIDATION',controller_pid=os.getpid(),native_source_commit=actual,completed=len(done),planned=len(jobs),results=done,updated_unix=time.time())
        tmp=a.record_dir/'progress.pending';tmp.write_text(json.dumps(state,indent=2)+'\n');tmp.replace(a.record_dir/'progress.json')
    checkpoint()
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(run_one,j,a.snapshot,a.record_dir/'logs'):j for j in jobs}
        for future in concurrent.futures.as_completed(futures):
            j=futures[future]
            try:record=future.result()
            except Exception as e:record=dict(id=j['id'],state='CONTROLLER_ERROR_RETAINED',error=repr(e),returncode=None)
            done.append(record);checkpoint();print(json.dumps({k:record.get(k) for k in ('id','state','returncode')}),flush=True)
    checkpoint(True)
    return 0 if all(r.get('returncode')==0 for r in done) else 1

if __name__=='__main__':raise SystemExit(main())
