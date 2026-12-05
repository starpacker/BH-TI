"""Registered exclusive full-cyclic production attempts, no residue comparator."""
import argparse,csv,hashlib,json,os,resource,subprocess,time
from pathlib import Path
from p5_campaign import ROOT,load_registration,frozen_parameter,complex_spec,claim_attempt


def build_plan(root,preregistered,a,profile,first=0,stop=None):
    c=load_registration(root,preregistered);a=frozen_parameter(a,c);s=complex_spec(c,profile)
    stop=s['nodes'] if stop is None else stop
    if not isinstance(first,int) or not isinstance(stop,int) or not 0<=first<stop<=s['nodes']:raise ValueError('invalid disjoint contour node window')
    return dict(a=a,profile=profile,spec=s,first=first,stop=stop,preregistration=preregistered,julia_project='external/BlackHoleNonlinearities.jl')


def main():
    p=argparse.ArgumentParser();p.add_argument('--a',required=True);p.add_argument('--profile',required=True);p.add_argument('--preregistered',required=True);p.add_argument('--outdir',required=True,type=Path);p.add_argument('--first',type=int,default=0);p.add_argument('--stop',type=int);args=p.parse_args()
    plan=build_plan(ROOT,args.preregistered,args.a,args.profile,args.first,args.stop)
    if subprocess.check_output(['git','diff','HEAD','--','src','tests','configs'],cwd=ROOT):raise ValueError('commit executable inputs before production')
    config=load_registration(ROOT,args.preregistered);env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=config['resources']['depot'],P5_PREREGISTERED=args.preregistered)
    inputs=['external/BlackHoleNonlinearities.jl/Project.toml','external/BlackHoleNonlinearities.jl/Manifest.toml','configs/p5_preregister.yaml','configs/frozen_predictions.yaml','configs/p4_q4_binary.csv']
    inputs += [str(f.relative_to(ROOT)) for directory,ext in [('src','*.py'),('src/jl','*.jl')] for f in sorted((ROOT/directory).glob(ext))]
    inputs += [str(f.relative_to(ROOT)) for f in sorted((ROOT/'external/BlackHoleNonlinearities.jl/jl').rglob('*.jl'))]
    hashes={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in inputs}
    out=args.outdir.resolve();cmd=[config['resources']['julia'],'--startup-file=no','--project='+plan['julia_project'],'src/jl/p5_complex_kernel.jl',plan['a'],args.profile,str(out/'profile.csv'),str(out/'data'),str(plan['first']),str(plan['stop'])]
    start=time.monotonic();record=dict(**plan,command=cmd,status='RUNNING_NOT_VALIDATED',input_sha256=hashes,implementation_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),parent_pid=os.getpid(),started_unix=time.time(),environment={k:env[k] for k in ['OPENBLAS_NUM_THREADS','JULIA_NUM_THREADS','JULIA_DEPOT_PATH','P5_PREREGISTERED']})
    claim_attempt(out,record);archive=out/'inputs';archive.mkdir()
    for f,h in hashes.items():
        target=archive/h
        if not target.exists():target.write_bytes((ROOT/f).read_bytes())
    row={k:v for k,v in plan['spec'].items() if k!='scales'};row['exchange']=str(row['exchange']).lower()
    for j,(re,im) in enumerate(plan['spec']['scales'],1):row[f'scale{j}re']=re;row[f'scale{j}im']=im
    with (out/'profile.csv').open('x',newline='') as f:w=csv.DictWriter(f,fieldnames=list(row),lineterminator='\n');w.writeheader();w.writerow(row)
    with (out/'stdout.log').open('x') as log:child=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT);(out/'pid.json').write_text(json.dumps({'pid':child.pid,'parent_pid':os.getpid()}));code=child.wait()
    u=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(returncode=code,status='EXECUTED_NOT_VALIDATED' if code==0 else 'FAILED_PRESERVED',wall_seconds=time.monotonic()-start,child_user_seconds=u.ru_utime,child_system_seconds=u.ru_stime,child_maxrss_KiB=u.ru_maxrss)
    with (out/'resources.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps({k:record[k] for k in ('a','profile','returncode','wall_seconds')}),flush=True)
    return code

if __name__=='__main__':raise SystemExit(main())
