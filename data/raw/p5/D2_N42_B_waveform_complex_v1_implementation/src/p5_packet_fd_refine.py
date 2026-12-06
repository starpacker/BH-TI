"""Frozen-phase compact full-history FD hierarchy and independent controls."""
import argparse,concurrent.futures,csv,hashlib,json,os,resource,subprocess
from pathlib import Path
import numpy as np
from p4_packet_inputs import Packet
from p4_coupled_packet_jobs import publish_input
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_packet_fd_coarse import worker
from p5_reflection_jobs import CORE_SHA
PHASE_FREEZE='14335ba'

def packet_grid(a,b,width,kind,n,sigmas,input_order):
    carriers={'XYZ':(a,b,-a-b),'XXZ':(a,a,-a-b),'YYZ':(b,b,-a-b)}[kind]
    x,w=np.polynomial.legendre.leggauss(n);half=sigmas/width
    f1,f2=np.meshgrid(carriers[0]+half*x,carriers[1]+half*x,indexing='ij');f3=-f1-f2
    if any(np.any(f==0) for f in [f1,f2,f3]):raise ValueError('no radiative soft call')
    spectrum=[Packet(l,carrier,width).news_spectrum(f,input_order) for l,carrier,f in zip([2,2,4],carriers,[f1,f2,f3])]
    parent=half**2*np.outer(w,w)*spectrum[0]*spectrum[1]/(2*np.pi)**2;weight=parent*spectrum[2]
    return [dict(index=k,omega1=float(f1[i,j]),omega2=float(f2[i,j]),omega3=float(f3[i,j]),weight_re=float(weight[i,j].real),weight_im=float(weight[i,j].imag),parent_weight_re=float(parent[i,j].real),parent_weight_im=float(parent[i,j].imag)) for k,(i,j) in enumerate(np.ndindex(f1.shape))]

def main():
    p=argparse.ArgumentParser();p.add_argument('--profiles',nargs='+',required=True);p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--preregistered',required=True);a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);core=a.snapshot.resolve();base=a.outdir.resolve()
    phasefile='configs/p5_A_frozen_phases_v1.json';frozen=subprocess.check_output(['git','show',PHASE_FREEZE+':'+phasefile],cwd=ROOT)
    subprocess.run(['git','merge-base','--is-ancestor',PHASE_FREEZE,'HEAD'],cwd=ROOT,check=True)
    if frozen!=(ROOT/phasefile).read_bytes():raise ValueError('phase selection changed')
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA or subprocess.check_output(['git','status','--porcelain'],cwd=core):raise ValueError('immutable native core required')
    levels={'medium':(32,7,1024),'fine':(48,8,2048),'boundary':(48,8,2048),'horizon_regulator':(48,8,2048),'spectral64':(64,8,2048)}
    if len(set(a.profiles))!=len(a.profiles) or any(label not in levels for label in a.profiles):raise ValueError('registered distinct numerical profiles required')
    specs={p['name']:p for p in c['numerics']['real_stationary_profiles']};pairs={p['id']:p for p in c['experiment_A']['pairs']}
    claim_attempt(base,dict(status='RUNNING_NOT_VALIDATED',scope='FULL_HISTORY_COMPACT_FD_NOT_PDE_OR_ALL_FREQUENCY_ERROR',preregistration=a.preregistered,phase_freeze_commit=subprocess.check_output(['git','rev-parse',PHASE_FREEZE],cwd=ROOT,text=True).strip(),native_core_commit=CORE_SHA,profiles=a.profiles,workers=4,pid=os.getpid(),dispatcher_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))
    driver=publish_input(base/'inputs',(ROOT/'src/jl/p5_packet_fd_profiled.jl').read_bytes(),'.jl')
    for p in [Path(__file__),ROOT/phasefile,ROOT/'configs/p5_preregister.yaml']:publish_input(base/'inputs',p.read_bytes(),p.suffix)
    jobs=[]
    for label in a.profiles:
        n,sigmas,input_order=levels[label];spec=specs['fine' if label=='spectral64' else label]
        for witness in c['experiment_A']['witnesses']:
            pair,width=witness['pair'],witness['width'];par=pairs[pair]
            for kind in ['XYZ','XXZ','YYZ']:
                out=ROOT/f'data/raw/p5/A_finite/{pair}/{label}/{kind}/attempt1'
                claim_attempt(out,dict(pair=pair,width=width,kind=kind,order=n,input_Fourier_order=input_order,core_sigmas=sigmas,source_profile=spec,phase_freeze_commit=PHASE_FREEZE,batch=str(base),preregistration=a.preregistered,native_core_commit=CORE_SHA,scope='COMPACT_INPUT_QUADRATURE_NOT_ALL_FREQUENCY_BOUND'))
                grid=packet_grid(float(par['omega1']),float(par['omega2']),width,kind,n,sigmas,input_order)
                for name,rows in [('grid',grid),('profile',[spec])]:
                    with (out/(name+'.csv')).open('x',newline='') as f:
                        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
                (out/'input_sha256.json').write_text(json.dumps(dict(grid=hashlib.sha256((out/'grid.csv').read_bytes()).hexdigest(),profile=hashlib.sha256((out/'profile.csv').read_bytes()).hexdigest(),native_driver=hashlib.sha256(driver.read_bytes()).hexdigest(),dispatcher=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2)+'\n')
                jobs.append((out,kind))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results=[f.result() for f in [pool.submit(worker,i,jobs[i::4],base,core,c,driver) for i in range(4)]]
    u=resource.getrusage(resource.RUSAGE_CHILDREN);(base/'resources.json').write_text(json.dumps(dict(workers=results,total_child_user_seconds=u.ru_utime,maximum_child_rss_KiB=u.ru_maxrss,status='TERMINAL_NOT_VALIDATED'),indent=2)+'\n')
    return 0 if all(r['returncode']==0 for r in results) else 1

if __name__=='__main__':raise SystemExit(main())
