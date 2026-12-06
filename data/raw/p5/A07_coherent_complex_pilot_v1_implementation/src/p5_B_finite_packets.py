"""Actual finite-band complete-GR data on the frozen B real sampling lattice.

No contour response or direct residue is used. Numerical parent-core data
are not mislabeled pointwise K, nor accepted as full-spectrum inversion.
"""
import argparse,concurrent.futures,csv,hashlib,json,os,resource,subprocess,time
from pathlib import Path
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_reflection_jobs import CORE_SHA
from p5_packet_fd_refine import packet_grid
from p5_packet_fd_coarse import worker
from p4_coupled_packet_jobs import publish_input

PREREG='129dd04e8d224dac4bb8b8831b17540f6f5eeb02'


def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def packet_jobs(config):
    rd=config['experiment_B']['real_data'];jobs=[]
    if rd['interval']!=['0.800','0.818'] or rd['packet_widths']!=[64,96]:raise ValueError('frozen real domain or packet widths changed')
    if [p['a'] for p in config['experiment_B']['parameters']]!=['0.21','0.23','0.25','0.27','0.29']:raise ValueError('frozen parameter inventory changed')
    for parameter in config['experiment_B']['parameters']:
        a=parameter['a'];path=ROOT/f'data/raw/p5/B/a{a}/real/R8000/attempt1/data_kernel.csv'
        with path.open() as h:rows=list(csv.DictReader(h))
        if len(rows)!=17 or min(float(r['s']) for r in rows)!=.800 or max(float(r['s']) for r in rows)!=.818:raise ValueError('frozen real-node lattice changed')
        for width in rd['packet_widths']:
            for index,row in enumerate(rows):
                jobs.append(dict(a=a,s=row['s'],node_index=index,width=width,held_out=parameter['role']=='held_out',node_source=str(path.relative_to(ROOT)),node_source_sha256=digest(path)))
    return jobs


def packet_profile(config,label):
    labels=['coarse','medium','fine']
    if label not in labels:raise ValueError('registered B real hierarchy only')
    index=labels.index(label);rd=config['experiment_B']['real_data'];template=config['numerics']['real_stationary_profiles'][index]
    return dict(template,name=label,radius=rd['radius_profiles'][index],tolerance=rd['tolerances'][index],order=rd['quad_orders'][index])


def write_csv(path,rows):
    with Path(path).open('x',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)


def run(core,base,label,workers=4):
    c=load_registration(ROOT,PREREG);core=Path(core).resolve();base=Path(base).resolve()
    if not 1<=workers<=4:raise ValueError('at most4single-thread native workers while16certification workers run')
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA:raise ValueError('wrong immutable native source')
    subprocess.run(['git','diff','--quiet','HEAD','--','src','external'],cwd=core,check=True)
    jobs=packet_jobs(c);spec=packet_profile(c,label);index=['coarse','medium','fine'].index(label);quad=c['physical_input']['quadrature'];n=quad['pair_orders'][index];sigmas=quad['core_halfwidth_in_sigma'][index];input_order=quad['input_Fourier_orders'][index]
    claim_attempt(base,dict(status='RUNNING_FINITE_BAND_FULL_SOURCE_PARENT_CORE_NOT_INVERSION',preregistration=PREREG,native_core_commit=CORE_SHA,profile=spec,order=n,core_sigmas=sigmas,input_Fourier_order=input_order,jobs=jobs,workers=workers,pid=os.getpid(),dispatcher_sha256=digest(__file__),complex_nonlinear_data_input=False,direct_residue_input=False,scientific_gate_awarded=False,
        scope='Actual compact zero-DC inputs and all3cyclic full-source responses. Missing whole-plane, measurement/localization, phase-polarization and numeric controls remain explicit; native Gamma is a core mixed contraction, never pointwise K or reconstructed residue.'))
    driver=publish_input(base/'inputs',(ROOT/'src/jl/p5_packet_fd_profiled.jl').read_bytes(),'.jl')
    for path in [Path(__file__),ROOT/'src/p5_packet_fd_refine.py',ROOT/'src/p5_packet_fd_coarse.py',ROOT/'src/p4_packet_inputs.py',ROOT/'configs/p5_preregister.yaml']:
        publish_input(base/'inputs',path.read_bytes(),path.suffix)
    planned=[];started=time.monotonic()
    for row in jobs:
        out=base/'cases'/f"a{row['a']}_w{row['width']}_n{row['node_index']:02d}"
        claim_attempt(out,dict(row,profile=spec,order=n,core_sigmas=sigmas,input_Fourier_order=input_order,preregistration=PREREG,native_core_commit=CORE_SHA,batch=str(base),kind='XYZ',scope='ACTUAL_FINITE_BAND_CORE_MIXED_CONTRACTION_NOT_POINTWISE_K'))
        a=float(row['a']);b=float(row['s'])-a;grid=packet_grid(a,b,row['width'],'XYZ',n,sigmas,input_order)
        write_csv(out/'grid.csv',grid);write_csv(out/'profile.csv',[spec])
        (out/'input_sha256.json').write_text(json.dumps(dict(grid=digest(out/'grid.csv'),profile=digest(out/'profile.csv'),native_driver=digest(driver)),indent=2)+'\n');planned.append((out,'XYZ'))
    (base/'grid_preparation.json').write_text(json.dumps(dict(cases=len(planned),native_nodes=len(planned)*n*n,wall_seconds=time.monotonic()-started))+'\n')
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        handles=[pool.submit(worker,i,planned[i::workers],base,core,c,driver) for i in range(workers)]
        results=[f.result() for f in handles]
    usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    (base/'resources.json').write_text(json.dumps(dict(status='TERMINAL_PARENT_CORE_DATA_NOT_INVERSION',workers=results,wall_seconds=time.monotonic()-started,total_child_user_seconds=usage.ru_utime,maximum_child_rss_KiB=usage.ru_maxrss,scientific_gate_awarded=False),indent=2)+'\n')
    return int(any(r['returncode']!=0 for r in results))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--snapshot',required=True,type=Path);p.add_argument('--outdir',required=True,type=Path);p.add_argument('--profile',choices=['coarse','medium','fine'],required=True);p.add_argument('--workers',type=int,default=4);a=p.parse_args();raise SystemExit(run(a.snapshot,a.outdir,a.profile,a.workers))
