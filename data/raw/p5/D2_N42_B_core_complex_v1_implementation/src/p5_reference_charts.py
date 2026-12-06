"""Supplemental physical operator grids for the proved spectral partition.

Cutoffs are numerical integration weights, never changes to compact inputs.
Native unit weights request an unweighted kernel; its diagnostic native sum
is NOT a packet contraction. The analyzer must recompute all physical weights.
"""
import argparse,concurrent.futures,csv,hashlib,json,os,resource,subprocess
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_packet_fd_coarse import worker
from p5_reflection_jobs import CORE_SHA
from p4_coupled_packet_jobs import publish_input


def carriers(a,b,kind):
    return {'XYZ':(a,b,-a-b),'XXZ':(a,a,-a-b),'YYZ':(b,b,-a-b)}[kind]


def smooth_step(x):
    x=np.asarray(x,dtype=float)
    ans=np.zeros_like(x);ans[x>=1]=1
    k=(x>0)&(x<1)
    u=x[k]
    a=np.exp(-1/u);b=np.exp(-1/(1-u));ans[k]=a/(a+b)
    return ans


def partition_weights(frequencies,centers,width,outer):
    fs=np.asarray(frequencies,dtype=float)
    shape=(3,)+(1,)*(fs.ndim-1)
    tau=width*(fs-np.asarray(centers).reshape(shape))
    c=smooth_step(outer-abs(tau))
    d1=smooth_step((abs(fs[0])-.005)/.005)
    d2=smooth_step((abs(fs[1])-.005)/.005)
    return np.array([c[0]*c[1],(1-c[0])*c[1]*c[2]*d1,
                     c[0]*(1-c[1])*c[2]*d2])


def reference_grid(a,b,width,anchor,n,outer):
    center={'A':a,'B':b}[anchor]
    x,w=np.polynomial.legendre.leggauss(n);half=outer/width
    f2,f3=np.meshgrid(center+half*x,-a-b+half*x,indexing='ij')
    f1=-f2-f3
    freqs=np.array([f1,f2,f3]);swapped=freqs[[1,0,2]]
    if anchor=='A':
        uses=[('XYZ',2,swapped),('XXZ',1,freqs),('XXZ',2,swapped)]
    else:
        uses=[('XYZ',1,freqs),('YYZ',1,freqs),('YYZ',2,swapped)]
    weights={kind+str(chart):partition_weights(ff,carriers(a,b,kind),width,outer)[chart]
             for kind,chart,ff in uses}
    measure=half**2*np.outer(w,w)/(2*np.pi)**2
    active=[];full=[]
    for index,(i,j) in enumerate(np.ndindex(f1.shape)):
        # Decide support exactly on the native binary frequencies. A floating
        # smooth-step underflow must never label a nonzero weight as an exact
        # zero. Active rows may have underflowed diagnostic float weights;
        # they are still sent to the physical radial solver.
        yes=False
        for kind,chart,ff in uses:
            qs=[F(float(ff[k,i,j])) for k in range(3)]
            om=list(map(F,carriers(a,b,kind)))
            tau=[width*(q-o) for q,o in zip(qs,om)]
            if chart==1:
                support=abs(tau[0])>outer-1 and abs(tau[1])<outer and abs(tau[2])<outer and abs(qs[0])>F(1,200)
            else:
                support=abs(tau[0])<outer and abs(tau[1])>outer-1 and abs(tau[2])<outer and abs(qs[1])>F(1,200)
            yes=yes or support
        row=dict(index=index,omega1=float(f1[i,j]),omega2=float(f2[i,j]),omega3=float(f3[i,j]),
                 measure=float(measure[i,j]),status='ACTUAL_UNIT_NEWS_KERNEL_REQUEST' if yes else 'WEIGHT_ZERO_NO_RADIAL_CALL')
        row['native_closure_defect_exact']=str(sum((F(row[k]) for k in ['omega1','omega2','omega3']),F(0)))
        row.update({name:float(v[i,j]) for name,v in weights.items()});full.append(row)
        if yes:
            if min(abs(F(row[k])) for k in ['omega1','omega2','omega3'])<=F(1,200):
                raise ValueError('partition does not justify this nonsoft source call')
            active.append({k:row[k] for k in ['index','omega1','omega2','omega3']}|
                          dict(weight_re=1.,weight_im=0.,parent_weight_re=1.,parent_weight_im=0.))
    return active,full


def write_csv(path,rows):
    if not rows:raise ValueError('empty supplemental operator grid')
    with path.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def main():
    p=argparse.ArgumentParser();p.add_argument('--snapshot',required=True,type=Path)
    p.add_argument('--outdir',required=True,type=Path);p.add_argument('--preregistered',required=True)
    p.add_argument('--profiles',nargs='+',default=['coarse','medium','fine']);a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);core=a.snapshot.resolve();base=a.outdir.resolve()
    levels={'coarse':(24,6),'medium':(32,7),'fine':(48,8)}
    if any(s not in levels for s in a.profiles) or len(set(a.profiles))!=len(a.profiles):raise ValueError('registered levels only')
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA or subprocess.check_output(['git','status','--porcelain'],cwd=core):raise ValueError('immutable native source required')
    phasefile='configs/p5_A_frozen_phases_v1.json'
    if (ROOT/phasefile).read_bytes()!=subprocess.check_output(['git','show','14335ba:'+phasefile],cwd=ROOT):raise ValueError('frozen phases changed')
    claim_attempt(base,dict(status='RUNNING_NOT_VALIDATED',scope='SUPPLEMENTAL_KERNEL_GRIDS_NOT_PACKET_OBSERVABLES',native_core_commit=CORE_SHA,preregistration=a.preregistered,profiles=a.profiles,workers=4,pid=os.getpid(),proof='theory/phase5/REFERENCE_CHART_PARTITION.md'))
    driver=publish_input(base/'inputs',(ROOT/'src/jl/p5_packet_fd_profiled.jl').read_bytes(),'.jl')
    for name in ['src/p5_reference_charts.py','src/p5_packet_fd_coarse.py','src/jl/p5_packet_fd_profiled.jl','configs/p5_preregister.yaml',phasefile,'theory/phase5/REFERENCE_CHART_PARTITION.md']:
        path=ROOT/name;publish_input(base/'inputs',path.read_bytes(),path.suffix)
    pairs={r['id']:r for r in c['experiment_A']['pairs']};profiles={r['name']:r for r in c['numerics']['real_stationary_profiles']};jobs=[]
    for label in a.profiles:
        n,outer=levels[label]
        for witness in c['experiment_A']['witnesses']:
            par=pairs[witness['pair']]
            for anchor in ['A','B']:
                out=ROOT/f"data/raw/p5/A_reference_charts/{witness['pair']}/{label}/{anchor}/attempt1"
                active,full=reference_grid(float(par['omega1']),float(par['omega2']),witness['width'],anchor,n,outer)
                claim_attempt(out,dict(pair=witness['pair'],width=witness['width'],anchor=anchor,order=n,outer_sigma=outer,source_profile=profiles[label],native_core_commit=CORE_SHA,preregistration=a.preregistered,batch=str(base),active_nodes=len(active),total_nodes=len(full),native_weights='unit operator diagnostics; NEVER use native Gamma as packet absorption',zero_row_scope='WEIGHT_ZERO_NO_RADIAL_CALL is zero partition weight, not a measured zero GR response'))
                write_csv(out/'grid.csv',active);write_csv(out/'partition_manifest.csv',full);write_csv(out/'profile.csv',[profiles[label]])
                (out/'input_sha256.json').write_text(json.dumps({name:hashlib.sha256((out/name).read_bytes()).hexdigest() for name in ['grid.csv','partition_manifest.csv','profile.csv']},indent=2)+'\n')
                jobs.append((out,anchor))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results=[f.result() for f in [pool.submit(worker,i,jobs[i::4],base,core,c,driver) for i in range(4)]]
    usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    (base/'resources.json').write_text(json.dumps(dict(workers=results,total_child_user_seconds=usage.ru_utime,maximum_child_rss_KiB=usage.ru_maxrss,status='TERMINAL_NOT_VALIDATED'),indent=2)+'\n')
    return int(any(r['returncode']!=0 for r in results))


if __name__=='__main__':raise SystemExit(main())
