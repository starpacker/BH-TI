"""Thin Phase5 real-frequency sweep adapter; finite histories evaluated separately."""
import argparse,csv,hashlib,json,os,resource,subprocess,time
from decimal import Decimal
from pathlib import Path
from p5_campaign import ROOT,load_registration,claim_attempt


def build_plan(root,registration,pair,protocol,profile):
    import copy
    c=load_registration(root,registration);pairs={p['id']:p for p in c['experiment_A']['pairs']}
    profiles={p['name']:p for p in c['numerics']['real_stationary_profiles']}
    if pair not in pairs or profile not in profiles:raise ValueError('unregistered pair/profile')
    if protocol not in c['experiment_A']['allowed_protocols']:raise ValueError('analytic forbidden channel cannot be dispatched as numeric scattering')
    p=pairs[pair];a,b=Decimal(p['omega1']),Decimal(p['omega2'])
    modes=[[parity,*lm,str(w)] for parity,lm,w in zip(protocol,c['experiment_A']['angular'],(a,b,-a-b))]
    return dict(pair=copy.deepcopy(p),protocol=protocol,profile=profile,spec=copy.deepcopy(profiles[profile]),modes=modes,preregistration=registration,scope='MONOCHROMATIC_MIXED_GAMMA3_PER_UNIT_TIME_NOT_FINITE_HISTORY_A3')


def main():
    p=argparse.ArgumentParser();p.add_argument('--pair',required=True);p.add_argument('--protocol',required=True);p.add_argument('--profile',required=True);p.add_argument('--preregistered',required=True);p.add_argument('--outdir',required=True,type=Path);a=p.parse_args()
    plan=build_plan(ROOT,a.preregistered,a.pair,a.protocol,a.profile);c=load_registration(ROOT,a.preregistered)
    if subprocess.check_output(['git','diff','HEAD','--','src','tests','configs'],cwd=ROOT):raise ValueError('commit executable changes before production')
    inputs=['configs/p5_preregister.yaml','configs/frozen_predictions.yaml','external/BlackHoleNonlinearities.jl/Project.toml','external/BlackHoleNonlinearities.jl/Manifest.toml']
    inputs += [str(f.relative_to(ROOT)) for directory,pattern in [('src','*.py'),('src/jl','*.jl'),('external/BlackHoleNonlinearities.jl/jl','**/*.jl')] for f in sorted((ROOT/directory).glob(pattern))]
    data={f:(ROOT/f).read_bytes() for f in inputs};hashes={f:hashlib.sha256(v).hexdigest() for f,v in data.items()}
    out=a.outdir.resolve();env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=c['resources']['depot'],P5_PREREGISTERED=a.preregistered,BHN_ROOT=str(ROOT/'external/BlackHoleNonlinearities.jl'))
    cmd=[c['resources']['julia'],'--startup-file=no','--project=external/BlackHoleNonlinearities.jl','src/jl/p5_absorption.jl',str(out/'profile.csv'),str(out/'data')]
    record=dict(**plan,input_sha256=hashes,command=cmd,status='RUNNING_NOT_VALIDATED',started_unix=time.time(),parent_pid=os.getpid(),implementation_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),environment={k:env[k] for k in ('OPENBLAS_NUM_THREADS','JULIA_NUM_THREADS','JULIA_DEPOT_PATH','P5_PREREGISTERED','BHN_ROOT')})
    start=time.monotonic();claim_attempt(out,record);archive=out/'inputs';archive.mkdir()
    for f,v in data.items():
        target=archive/hashes[f]
        if not target.exists():target.write_bytes(v)
    row=dict(plan['spec'],pair=a.pair,protocol=a.protocol,omega1=plan['pair']['omega1'],omega2=plan['pair']['omega2'])
    with (out/'profile.csv').open('x',newline='') as f:w=csv.DictWriter(f,fieldnames=list(row),lineterminator='\n');w.writeheader();w.writerow(row)
    with (out/'stdout.log').open('x') as log:
        child=subprocess.Popen(cmd,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT);(out/'pid.json').write_text(json.dumps({'pid':child.pid,'parent_pid':os.getpid()}));code=child.wait()
    u=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(status='EXECUTED_NOT_VALIDATED' if code==0 else 'FAILED_PRESERVED',returncode=code,wall_seconds=time.monotonic()-start,child_user_seconds=u.ru_utime,child_maxrss_KiB=u.ru_maxrss)
    with (out/'resources.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps({k:record[k] for k in ('protocol','profile','returncode','wall_seconds')}));return code

if __name__=='__main__':raise SystemExit(main())
