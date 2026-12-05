"""Registered coarse full-history A inputs: XYZ, XXZ, YYZ for both witnesses.

No phase selection, higher resolution or PDE is run by this command.
"""
import argparse,concurrent.futures,csv,hashlib,json,os,resource,subprocess,time
from pathlib import Path
import numpy as np
from p5_campaign import ROOT,load_registration,claim_attempt
from p4_packet_inputs import Packet
from p5_reflection_jobs import CORE_SHA
from p4_coupled_packet_jobs import publish_input

def coarse_grid(a,b,width,kind):
    carriers={'XYZ':(a,b,-a-b),'XXZ':(a,a,-a-b),'YYZ':(b,b,-a-b)}[kind]
    x,w=np.polynomial.legendre.leggauss(24);half=6/width
    f1,f2=np.meshgrid(carriers[0]+half*x,carriers[1]+half*x,indexing='ij');f3=-f1-f2
    if any(np.any(f==0) for f in [f1,f2,f3]):raise ValueError('no radiative soft call')
    packets=[Packet(l,o,width) for l,o in zip([2,2,4],carriers)]
    spec=[p.news_spectrum(f,512) for p,f in zip(packets,[f1,f2,f3])]
    parent=half**2*np.outer(w,w)*spec[0]*spec[1]/(2*np.pi)**2
    weight=parent*spec[2]
    return [dict(index=k,omega1=float(f1[i,j]),omega2=float(f2[i,j]),omega3=float(f3[i,j]),weight_re=float(weight[i,j].real),weight_im=float(weight[i,j].imag),parent_weight_re=float(parent[i,j].real),parent_weight_im=float(parent[i,j].imag)) for k,(i,j) in enumerate(np.ndindex(f1.shape))]

def worker(index,jobs,base,core,c,driver):
    out=base/f'worker{index}';out.mkdir();manifest=out/'jobs.csv'
    with manifest.open('x',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['grid','prefix'])
        for p,kind in jobs:w.writerow([str(p/'grid.csv'),str(p/'data')])
    command=[c['resources']['julia'],'--startup-file=no','--project='+str(core/'external/BlackHoleNonlinearities.jl'),str(driver),str(manifest)]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=c['resources']['depot'],P5_CORE_SNAPSHOT=str(core),BHN_ROOT=str(core/'external/BlackHoleNonlinearities.jl'))
    start=time.monotonic()
    with (out/'stdout.log').open('x') as log:
        child=subprocess.Popen(command,cwd=core,env=env,stdout=log,stderr=subprocess.STDOUT);(out/'pid.json').write_text(json.dumps(dict(pid=child.pid,parent_pid=os.getpid())));code=child.wait()
    r=dict(returncode=code,wall_seconds=time.monotonic()-start,command=command);(out/'resources.json').write_text(json.dumps(r,indent=2)+'\n');return r

def main():
    p=argparse.ArgumentParser();p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--preregistered',required=True);a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);core=a.snapshot.resolve();base=a.outdir.resolve()
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA or subprocess.check_output(['git','status','--porcelain'],cwd=core):raise ValueError('immutable core required')
    cases=[(p['pair'],p['width']) for p in c['experiment_A']['witnesses']];pairs={p['id']:p for p in c['experiment_A']['pairs']}
    qp=c['physical_input']['quadrature'];coarse=c['numerics']['real_stationary_profiles'][0]
    if (qp['pair_orders'][0],qp['input_Fourier_orders'][0],qp['core_halfwidth_in_sigma'][0])!=(24,512,6):raise ValueError('coarse input quadrature mismatch')
    if any(coarse[k]!=v for k,v in dict(name='coarse',radius=1000,tolerance=1e-9,order=6,horizon_exponent=5,source_horizon_exponent=3,c1m2=0).items()):raise ValueError('native coarse profile mismatch')
    # These are the unchanged preregistered finite witnesses and coarse grid.
    claim_attempt(base,dict(status='RUNNING_NOT_VALIDATED',scope='FULL_HISTORY_COMPACT_FD_COARSE_NOT_PRIMARY_PDE',preregistration=a.preregistered,native_core_commit=CORE_SHA,cases=cases,workers=4,pid=os.getpid(),dispatcher_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),phase_selected=False,higher_resolution_dispatched=False))
    driver=publish_input(base/'inputs',(ROOT/'src/jl/p5_packet_fd.jl').read_bytes(),'.jl');jobs=[]
    publish_input(base/'inputs',Path(__file__).read_bytes(),'.py')
    publish_input(base/'inputs',(ROOT/'configs/p5_preregister.yaml').read_bytes(),'.yaml')
    for pair,width in cases:
        par=pairs[pair]
        for kind in ['XYZ','XXZ','YYZ']:
            out=ROOT/f'data/raw/p5/A_finite/{pair}/coarse/{kind}/attempt1'
            claim_attempt(out,dict(pair=pair,width=width,kind=kind,preregistration=a.preregistered,native_core_commit=CORE_SHA,batch=str(base),angular=[[2,2],[2,2],[4,-4]],order=24,input_Fourier_order=512,core_sigmas=6,scope='COMPACT_INPUT_QUADRATURE_NOT_ALL_FREQUENCY_BOUND'))
            grid=coarse_grid(float(par['omega1']),float(par['omega2']),width,kind)
            with (out/'grid.csv').open('x',newline='') as f:w=csv.DictWriter(f,fieldnames=list(grid[0]),lineterminator='\n');w.writeheader();w.writerows(grid)
            (out/'input_sha256.json').write_text(json.dumps(dict(grid=hashlib.sha256((out/'grid.csv').read_bytes()).hexdigest(),native_driver=hashlib.sha256(driver.read_bytes()).hexdigest(),dispatcher=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')
            jobs.append((out,kind))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(worker,i,jobs[i::4],base,core,c,driver) for i in range(4)];results=[f.result() for f in futures]
    u=resource.getrusage(resource.RUSAGE_CHILDREN);(base/'resources.json').write_text(json.dumps(dict(workers=results,total_child_user_seconds=u.ru_utime,maximum_child_rss_KiB=u.ru_maxrss,status='TERMINAL_NOT_VALIDATED'),indent=2)+'\n')
    return 0 if all(r['returncode']==0 for r in results) else 1

if __name__=='__main__':raise SystemExit(main())
