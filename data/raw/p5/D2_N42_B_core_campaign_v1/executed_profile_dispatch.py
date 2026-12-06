"""Absolute full-source D2 N42 pairing on the unchanged exact8sigma core.

The conjugate chart has carriers(.15,-.50,.35), angles(2,4,4),m(2,-4,2).
All uncomputed cells retain positive bounds. This module never awards a gate.
"""
import argparse,concurrent.futures,gzip,hashlib,json,os,subprocess,sys,time
from pathlib import Path
from flint import acb,arb,ctx
from p5_campaign import ROOT
from p5_frequency_taylor_model import TM
from p5_frequency_profile_campaign import request_is_covered


def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())


def dimensionless_interval(index):
    if not isinstance(index,int) or not -20<=index<=20:raise ValueError('outside the intended exact8sigma rectangle')
    step=arb.pi()/8
    return max(arb(-8),(index-arb(1)/2)*step),min(arb(8),(index+arb(1)/2)*step)


def cell_geometry(j,k):
    a,b=dimensionless_interval(j);c,d=dimensionless_interval(k)
    hx=(b-a)/192;hy=(d-c)/192
    fs=[TM(arb('.15')+(a+b)/192)+TM(hx)*TM.variable(0),TM(arb('-.50')+(c+d)/192)+TM(hy)*TM.variable(1)]
    fs.append(-fs[0]-fs[1])
    return fs,hx,hy


def select_cells(rows,budget):
    rows=sorted(rows,key=lambda r:float(arb(r['H_modulus_upper']).upper()),reverse=True)
    selected=[];remaining=list(rows)
    total=sum((arb(r['H_modulus_upper']).upper() for r in remaining),arb(0)).upper()
    while total>budget and remaining:
        selected.append(remaining.pop(0))
        total=sum((arb(r['H_modulus_upper']).upper() for r in remaining),arb(0)).upper()
    return selected,total


def prepare(base):
    ctx.prec=384;base=Path(base).resolve();base.mkdir(parents=True,exist_ok=False)
    prior=ROOT/'data/raw/p5/D2_main_gauss_campaign_v1';old=read(prior/'manifest.json')['cases'][0]
    oldres=read(prior/'profile_resources.json');entries={r['id']:r for r in oldres['results'] if r['returncode']==0}
    H=arb.pi()/1536;step=arb.pi()/768;requests=[];ids={s:{} for s in ['u','v','w']}
    for slot,ell,carrier,wide,indices in [('u',2,'.15',1,range(-20,21)),('v',4,'-.50',1,range(-20,21)),('w',4,'.35',2,range(-40,41))]:
        for index in indices:
            key=f'{slot}:{index}';ids[slot][str(index)]=key
            request=dict(id=key,ell=ell,center=(arb(carrier)+index*step).str(100,more=True),scale=(wide*H*arb('1.0000001')).str(100,more=True),degree=28,radius=256)
            entry=None
            if slot=='u' and str(index) in old['profile_ids']['u']:entry=entries[old['profile_ids']['u'][str(index)]]
            elif slot=='v':entry=entries[old['profile_ids']['w'][str(index)]]
            elif slot=='w' and index==0:
                path=ROOT/'data/raw/p5/D2_N42_B_core_pilot_v1/target_profile/attempt1/profile.json.gz'
                entry=dict(directory=str(path.parent.relative_to(ROOT)),profile_sha256=digest(path),returncode=0)
            if entry:
                path=ROOT/entry['directory']/'profile.json.gz'
                if digest(path)!=entry['profile_sha256']:raise ValueError('reused normalized field changed')
                with gzip.open(path,'rt') as h:record=json.load(h)
                if not request_is_covered(record,request):raise ValueError('reused field fails exact requested coverage')
                request['reuse']=dict(entry,path=str(path.relative_to(ROOT)),source_resources_sha256=digest(prior/'profile_resources.json') if slot!='w' else None)
            requests.append(request)
    manifest=dict(status='FROZEN_FULL_SOURCE_SINGLE_OUTPUT_CORE_CERTIFICATION_REQUESTS',carriers=['.15','-.50','.35'],ells=[2,4,4],magnetic=[2,-4,2],width=96,
        intended_dimensionless_parent_rectangle=[-8,8],cell_indices=[-20,20],profile_ids=ids,profiles=requests,
        physical_scope='Full exact8sigma core including clipped partial boundary cells. All outside frequencies are separately bounded by the reviewed full-spectrum certificate. No physical cutoff.',scientific_gate_awarded=False)
    (base/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(dict(profiles=len(requests),new=sum('reuse' not in r for r in requests),cells=41**2)),flush=True)


def profiles(base,workers):
    ctx.prec=256;base=Path(base).resolve();manifest=read(base/'manifest.json');started=time.monotonic()
    if manifest['status']!='FROZEN_FULL_SOURCE_SINGLE_OUTPUT_CORE_CERTIFICATION_REQUESTS':raise ValueError('unfrozen output core request')
    if not 1<=workers<=16:raise ValueError('at most16one-thread field workers')
    code=ROOT/'src/p5_main_frequency_profiles.py'
    executed=Path(__file__).read_bytes();(base/'executed_profile_dispatch.py').write_bytes(executed)
    claim=dict(manifest_sha256=digest(base/'manifest.json'),pid=os.getpid(),workers=workers,builder_sha256=digest(code),dispatcher_sha256=hashlib.sha256(executed).hexdigest(),source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip())
    with (base/'profile_dispatch.json').open('x') as h:json.dump(claim,h,indent=2)
    def job(request):
        if 'reuse' in request:return dict(id=request['id'],**request['reuse'],elapsed_seconds=0)
        parent=base/'profiles'/hashlib.sha256(request['id'].encode()).hexdigest()[:16];parent.mkdir(parents=True,exist_ok=False)
        directory=parent/'attempt1';log=parent/'attempt1.log'
        argv=[sys.executable,str(code),'--center',request['center'],'--scale',request['scale'],'--ell',str(request['ell']),'--degree','28','--radius','256','--compressed','--outdir',str(directory)]
        (parent/'request.json').write_text(json.dumps(dict(request,argv=argv),indent=2)+'\n');before=time.monotonic()
        with log.open('x') as h:p=subprocess.run(argv,cwd=ROOT,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),stdout=h,stderr=subprocess.STDOUT)
        r=dict(id=request['id'],directory=str(directory.relative_to(ROOT)),returncode=p.returncode,elapsed_seconds=time.monotonic()-before,log=str(log.relative_to(ROOT)))
        if p.returncode==0:
            path=directory/'profile.json.gz'
            with gzip.open(path,'rt') as h:record=json.load(h)
            if not request_is_covered(record,request):raise ValueError('new normalized field fails exact real coverage')
            r['profile_sha256']=digest(path)
        return r
    results=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for f in concurrent.futures.as_completed([pool.submit(job,r) for r in manifest['profiles']]):
            results.append(f.result());progress=dict(completed=len(results),total=len(manifest['profiles']),failures=sum(r['returncode']!=0 for r in results),elapsed_seconds=time.monotonic()-started)
            (base/'profile_progress.json').write_text(json.dumps(progress)+'\n')
            if len(results)%16==0:print(json.dumps(progress),flush=True)
    resource=dict(claim,status='TERMINAL_NORMALIZED_FIELD_PROFILES_NOT_A_PAIRING',results=results,elapsed_seconds=time.monotonic()-started)
    with (base/'profile_resources.json').open('x') as h:json.dump(resource,h,indent=2)
    if any(r['returncode']!=0 for r in results):raise RuntimeError('failed fields preserved; no core certificate')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','profiles']);p.add_argument('--base',required=True,type=Path);p.add_argument('--workers',type=int,default=16);a=p.parse_args()
    if a.action=='prepare':prepare(a.base)
    else:profiles(a.base,a.workers)
