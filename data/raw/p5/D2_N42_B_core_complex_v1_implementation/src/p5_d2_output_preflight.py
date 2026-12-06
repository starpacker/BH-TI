"""Independent native full-source checks of the six variable D2 output interactions."""
import argparse,csv,hashlib,json,os,resource,subprocess,time,concurrent.futures
from pathlib import Path
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_reflection_jobs import CORE_SHA


def scope():return dict(status='POINTWISE_FULL_SOURCE_OUTPUT_OPERATOR_PREFLIGHT_NOT_PACKET_WAVEFORM',finite_packet_waveform_computed=False,scientific_gate_awarded=False)

def channels():
    specs=[('U1a',2,2,'.15',4,2,'.64',4,2),('U1b',2,2,'.35',4,2,'.64',4,2),('U2',4,2,'.64',4,2,'.64',4,1),
           ('V1a',2,-2,'-.15',4,4,'.50',2,2),('V1b',2,-2,'-.35',4,4,'.50',2,2),('V2',4,4,'.50',4,-2,'-.64',2,2)]
    return [dict(component=n,ell1=l1,m1=m1,omega1=w1,ell2=l2,m2=m2,omega2=w2,ellout=4,mout=mout,physical_polarization_weight=weight) for n,l1,m1,w1,l2,m2,w2,mout,weight in specs]


def projection_spec():
    return json.loads((ROOT/'configs/p5_D2_output_projection_v1.json').read_text())['test_waveform']


def packet_quadrature_level(profile_name):
    if profile_name in ['boundary','horizon_regulator']:return 2
    return ['coarse','medium','fine'].index(profile_name)


def main_packet_grid(profile_name="coarse"):
    import numpy as np
    from p4_packet_inputs import Packet
    test=projection_spec()
    if (test['ell'],test['m'],test['carrier_exact'],test['width'],test['phase'],test['real_pair_norm'])!=(4,2,'0.35',96,0,1):raise ValueError('frozen physical test projection changed')
    level=packet_quadrature_level(profile_name);c=load_registration(ROOT,"129dd04e8d224dac4bb8b8831b17540f6f5eeb02");quad=c["physical_input"]["quadrature"]
    order=quad["pair_orders"][level];fourier_order=quad["input_Fourier_orders"][level];half=quad["core_halfwidth_in_sigma"][level]/96
    x,w=np.polynomial.legendre.leggauss(order)
    u,v=np.meshgrid(-.15+half*x,.50+half*x,indexing='ij');out=u+v
    a=Packet(2,-.15,96);b=Packet(4,.50,96);q=Packet(4,.35,96)
    # Complex L2 pairing H=int conj(q) B dt, with Fourier measure(2pi)^-2.
    # The extra absorption factor(4pi)^-1 does NOT belong here.
    weight=half**2*np.outer(w,w)/(2*np.pi)**2*a.news_spectrum(u,fourier_order)*b.news_spectrum(v,fourier_order)*q.news_spectrum(out,fourier_order).conjugate()
    base=channels()[3];rows=[]
    for n,(i,j) in enumerate(np.ndindex(u.shape)):
        rows.append(dict(**{k:v for k,v in base.items() if k not in ['component','omega1','omega2']},component=f'V1a_{n:04d}',
            omega1=float(u[i,j]),omega2=float(v[i,j]),pairing_weight_re=float(weight[i,j].real),pairing_weight_im=float(weight[i,j].imag)))
    return rows


def run(core,outdir,freeze_commit,packet_main_coarse=False,packet_profile="coarse"):
    c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02');core=Path(core).resolve();outdir=Path(outdir).resolve()
    name='configs/p5_D2_frozen_histories.yaml';frozen=subprocess.check_output(['git','show',freeze_commit+':'+name],cwd=ROOT)
    if frozen!=(ROOT/name).read_bytes():raise ValueError('exact histories must be committed before independent output confirmation')
    subprocess.run(['git','merge-base','--is-ancestor',freeze_commit,'HEAD'],cwd=ROOT,check=True)
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA:raise ValueError('wrong immutable native source core')
    source=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
    if hashlib.sha256(source.read_bytes()).hexdigest()!=hashlib.sha256((core/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl').read_bytes()).hexdigest():raise ValueError('published source differs')
    subprocess.run(['git','diff','--quiet','HEAD','--','src/jl','external/BlackHoleNonlinearities.jl/jl'],cwd=core,check=True)
    projection=ROOT/'configs/p5_D2_output_projection_v1.json'
    if packet_main_coarse:
        if subprocess.check_output(['git','show','HEAD:configs/p5_D2_output_projection_v1.json'],cwd=ROOT)!=projection.read_bytes():raise ValueError('physical test projection must be frozen before packet evaluation')
    job_scope=scope()
    if packet_main_coarse:job_scope.update(status='ACTUAL_COMPACT_PACKET_N42_MAIN_PROJECTION_CORE_NOT_COMPLETE_WAVEFORM',frequency_complement_charged=False,other_output_interactions_included=False)
    script=ROOT/'src/jl/p5_d2_output_preflight.jl';bindings={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),script,ROOT/name,ROOT/'configs/p5_preregister.yaml']}
    if packet_main_coarse:bindings[str(projection.relative_to(ROOT))]=hashlib.sha256(projection.read_bytes()).hexdigest()
    claim_attempt(outdir,dict(**job_scope,freeze_commit=freeze_commit,native_core_commit=CORE_SHA,input_sha256=bindings,workers=2,threads_each=1))
    for p in [Path(__file__),script]: (outdir/p.name).write_bytes(p.read_bytes())
    jobs=[]
    if packet_main_coarse:
        for spec in main_packet_grid(packet_profile):jobs.append(dict(**spec,**next(p for p in c['numerics']['real_stationary_profiles'] if p['name']==packet_profile)))
    else:
        for spec in channels():
            for profile in c['numerics']['real_stationary_profiles'][:3]:jobs.append(dict(**spec,**profile))
    def worker(k):
        directory=outdir/f'worker{k}';directory.mkdir();grid=directory/'input.csv';rows=jobs[k::2]
        with grid.open('x',newline='') as h:w=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
        cmd=[c['resources']['julia'],'--startup-file=no','--project='+str(core/'external/BlackHoleNonlinearities.jl'),str(outdir/script.name),str(grid),str(directory/'output.csv')]
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS='1',JULIA_DEPOT_PATH=c['resources']['depot'],P5_CORE_SNAPSHOT=str(core))
        start=time.monotonic()
        with (directory/'stdout.log').open('x') as h:
            child=subprocess.Popen(cmd,cwd=core,env=env,stdout=h,stderr=subprocess.STDOUT);(directory/'pid.json').write_text(json.dumps(dict(pid=child.pid,command=cmd))+'\n');rc=child.wait()
        return dict(worker=k,returncode=rc,wall_seconds=time.monotonic()-start,input_sha256=hashlib.sha256(grid.read_bytes()).hexdigest())
    start=time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(worker,range(2)))
    usage=resource.getrusage(resource.RUSAGE_CHILDREN);record=dict(**job_scope,workers=results,wall_seconds=time.monotonic()-start,total_child_user_seconds=usage.ru_utime,maximum_child_RSS_KiB=usage.ru_maxrss,
        all_native_processes_completed=all(r['returncode']==0 for r in results),freeze_commit=freeze_commit)
    (outdir/'resources.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record,indent=2));return 0 if record['all_native_processes_completed'] else 1

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--snapshot',required=True);p.add_argument('--outdir',required=True);p.add_argument('--freeze-commit',required=True);p.add_argument('--packet-main-coarse',action='store_true');p.add_argument('--packet-profile',choices=['coarse','medium','fine','boundary','horizon_regulator'],default='coarse');a=p.parse_args();raise SystemExit(run(a.snapshot,a.outdir,a.freeze_commit,a.packet_main_coarse,a.packet_profile))
