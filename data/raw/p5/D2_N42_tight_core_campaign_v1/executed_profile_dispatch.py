"""Bounded subprocess campaign for frozen continuous-frequency certificates."""
import argparse,concurrent.futures,hashlib,json,os,subprocess,sys,time
from pathlib import Path
from flint import arb,fmpq,ctx
from p5_campaign import ROOT


def request_is_covered(profile,request):
    ctx.prec=256
    c=arb(fmpq(profile['center_exact']));s=arb(fmpq(profile['scale_exact']))
    rc=arb(request['center']);rs=arb(request['scale'])
    return profile['ell']==request['ell'] and c-s<=(rc-rs).lower() and c+s>=(rc+rs).upper()


def run(base,workers):
    ctx.prec=256;base=Path(base).resolve()
    if not 1<=workers<=16:raise ValueError('reserve at most16one-thread certification workers')
    manifest_path=base/'manifest.json';manifest=json.loads(manifest_path.read_text())
    if manifest['status']!='FROZEN_NUMERICAL_CERTIFICATION_REQUESTS_NOT_D2_COEFFICIENTS':raise ValueError('unfrozen computation request')
    code=ROOT/'src/p5_frequency_profiles.py';commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    implementation=Path(__file__).read_bytes();(base/'executed_profile_dispatch.py').write_bytes(implementation)
    claim=dict(status='RUNNING_NOT_A_D2_COEFFICIENT',workers=workers,manifest_sha256=hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
        native_source_commit=commit,profile_builder_sha256=hashlib.sha256(code.read_bytes()).hexdigest(),pid=os.getpid(),
        dispatcher_sha256=hashlib.sha256(implementation).hexdigest(),requests=len(manifest['profiles']))
    with (base/'profile_dispatch.json').open('x') as h:json.dump(claim,h,indent=2);h.write('\n')
    started=time.monotonic();results=[]
    prior_resource_path=ROOT/'data/raw/p5/D2_cross_core_campaign_v1/profile_resources.json'
    prior_resource=json.loads(prior_resource_path.read_text())
    reusable={r['id']:r for r in prior_resource['results'] if r['returncode']==0}
    def job(request):
        old=reusable.get(request['id'])
        if old:
            path=ROOT/old['directory']/'profile.json'
            if hashlib.sha256(path.read_bytes()).hexdigest()!=old['profile_sha256']:raise ValueError('old canonical profile changed')
            record=json.loads(path.read_text())
            if request_is_covered(record,request):
                return dict(old,reused_from_profile_resource_sha256=hashlib.sha256(prior_resource_path.read_bytes()).hexdigest(),elapsed_seconds=0)
        key=hashlib.sha256(request['id'].encode()).hexdigest()[:16];parent=base/'profiles'/key;parent.mkdir(parents=True,exist_ok=True)
        directory=parent/'attempt1';log=parent/'attempt1.log'
        argv=[sys.executable,str(code),'--center',request['center'],'--scale',request['scale'],'--ell',str(request['ell']),
            '--degree',str(request['degree']),'--radius',str(request['radius']),'--outdir',str(directory)]
        with (parent/'request.json').open('x') as h:json.dump(dict(request,argv=argv),h,indent=2);h.write('\n')
        before=time.monotonic();env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
        with log.open('x') as h:process=subprocess.run(argv,cwd=ROOT,env=env,stdout=h,stderr=subprocess.STDOUT)
        path=directory/'profile.json';entry=dict(id=request['id'],directory=str(directory.relative_to(ROOT)),returncode=process.returncode,
            elapsed_seconds=time.monotonic()-before,log=str(log.relative_to(ROOT)))
        if process.returncode==0:
            record=json.loads(path.read_text())
            if not request_is_covered(record,request):raise ValueError('produced canonical field domain does not cover its request')
            entry['profile_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
        return entry
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
        futures=[executor.submit(job,r) for r in manifest['profiles']]
        for future in concurrent.futures.as_completed(futures):
            results.append(future.result())
            progress=dict(completed=len(results),total=len(futures),failures=sum(r['returncode']!=0 for r in results),elapsed_seconds=time.monotonic()-started)
            temporary=base/'profile_progress.tmp';temporary.write_text(json.dumps(dict(progress,results=results),indent=2)+'\n');temporary.replace(base/'profile_progress.json')
            if len(results)%16==0 or len(results)==len(futures):print(json.dumps(progress),flush=True)
    final=dict(claim,status='TERMINAL_PROFILES_NOT_A_D2_COEFFICIENT',results=results,elapsed_seconds=time.monotonic()-started)
    with (base/'profile_resources.json').open('x') as h:json.dump(final,h,indent=2);h.write('\n')
    if any(r['returncode']!=0 for r in results):raise RuntimeError('failed canonical profiles retained; no coefficient certificate awarded')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True,type=Path);p.add_argument('--workers',type=int,default=16)
    a=p.parse_args();run(a.base,a.workers)
