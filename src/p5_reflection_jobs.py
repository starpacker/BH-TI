"""Actual even-parity linear scattering on the registered C frequency grids."""
import argparse,csv,hashlib,json,os,resource,subprocess,time
from decimal import Decimal
from pathlib import Path
from p5_campaign import ROOT,load_registration,claim_attempt
from p4_coupled_packet_jobs import publish_input

CORE_SHA='da88a128830084f25da1ef890fcdd7ffad356a8c'

def reflection_plan(label,first,stop,config=None):
    steps={'coarse':'0.005','medium':'0.0025','fine':'0.00125',
           'boundary':'0.00125','horizon_regulator':'0.00125','midpoint':'0.00125'}
    if label not in steps:raise ValueError('unregistered reflection profile')
    step=Decimal(steps[label]);count=int(Decimal('1.5')/step)
    if not 0<=first<stop<=count:raise ValueError('invalid grid index interval')
    base='fine' if label=='midpoint' else label
    defaults={'coarse':(1000,'1e-9',5),'medium':(2000,'1e-10',5),
              'fine':(4000,'1e-11',5),'boundary':(8000,'1e-11',5),
              'horizon_regulator':(4000,'1e-11',6)}
    radius,tol,horizon=defaults[base]
    spec=dict(radius=radius,tol=tol,horizon=horizon)
    if config is not None:
        source=next(p for p in config['numerics']['real_stationary_profiles'] if p['name']==base)
        for key,registered in [('radius','radius'),('tol','tolerance'),('horizon','horizon_exponent')]:
            if Decimal(str(spec[key]))!=Decimal(str(source[registered])):raise ValueError('linear profile differs from preregistration')
        grid=config['experiment_C']['frequency_grid']
        if Decimal(str(grid['actual_R_sample_max_abs']))!=Decimal('1.5'):raise ValueError('reflection grid changed')
        if step not in [Decimal(str(x)) for x in grid['actual_R_positive_sample_steps']]:raise ValueError('unregistered reflection sample step')
    offset=Decimal('.5') if label=='midpoint' else Decimal(1)
    return dict(label=label,first=first,stop=stop,total=count,step=str(step),
                frequencies=[str((Decimal(k)+offset)*step) for k in range(first,stop)],
                profile=spec,ells=[2,4],scope='RESPONSE_LEVEL_NOT_GR')

def main():
    p=argparse.ArgumentParser();p.add_argument('--profile',required=True);p.add_argument('--first',type=int,required=True);p.add_argument('--stop',type=int,required=True);p.add_argument('--preregistered',required=True);p.add_argument('--snapshot',required=True,type=Path);p.add_argument('--outdir',required=True,type=Path);a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);plan=reflection_plan(a.profile,a.first,a.stop,c)
    core=a.snapshot.resolve()
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA:raise ValueError('wrong linear core snapshot')
    if subprocess.check_output(['git','status','--porcelain','--untracked-files=no'],cwd=core):raise ValueError('modified core snapshot')
    version=ROOT/'data/raw/p5/C/source_versions'
    files={'driver':Path(__file__).with_name('jl')/'p5_reflection.jl','dispatcher':Path(__file__),
           'preregistration':ROOT/'configs/p5_preregister.yaml'}
    archived={key:str(publish_input(version,path.read_bytes(),path.suffix)) for key,path in files.items()}
    core_files=['external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl','external/BlackHoleNonlinearities.jl/Project.toml','external/BlackHoleNonlinearities.jl/Manifest.toml']
    hashes={f:hashlib.sha256((core/f).read_bytes()).hexdigest() for f in core_files}
    out=a.outdir.resolve();env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=c['resources']['depot'],P5_CORE_SNAPSHOT=str(core))
    cmd=[c['resources']['julia'],'--startup-file=no','--project='+str(core/'external/BlackHoleNonlinearities.jl'),archived['driver'],str(out/'grid.csv'),str(out/'reflection.csv'),str(plan['profile']['radius']),str(plan['profile']['tol']),str(plan['profile']['horizon'])]
    record=dict(**plan,preregistration=a.preregistered,core_commit=CORE_SHA,core_sha256=hashes,archived_sources=archived,command=cmd,started_unix=time.time(),status='RUNNING_NOT_VALIDATED',arithmetic='Float64 ODE; not an interval certificate')
    start=time.monotonic();claim_attempt(out,record)
    with (out/'grid.csv').open('x',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['omega_decimal']);w.writerows([x] for x in plan['frequencies'])
    with (out/'stdout.log').open('x') as log:
        child=subprocess.Popen(cmd,cwd=core,env=env,stdout=log,stderr=subprocess.STDOUT);(out/'pid.json').write_text(json.dumps(dict(pid=child.pid,parent_pid=os.getpid())));code=child.wait()
    u=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(status='EXECUTED_NOT_VALIDATED' if code==0 else 'FAILED_PRESERVED',returncode=code,wall_seconds=time.monotonic()-start,child_user_seconds=u.ru_utime,child_maxrss_KiB=u.ru_maxrss)
    with (out/'resources.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps({k:record[k] for k in ['label','first','stop','status','wall_seconds']}));return code

if __name__=='__main__':raise SystemExit(main())
