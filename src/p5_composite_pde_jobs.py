"""Frozen primary full-history PDE through the unchanged coupled GR evolution."""
import argparse,csv,hashlib,json,os,resource,subprocess,time
from pathlib import Path
from p4_packet_inputs import Packet
from p4_coupled_packet_jobs import publish_input
from p5_campaign import ROOT,load_registration,claim_attempt
from p5_reflection_jobs import CORE_SHA
PHASE_FREEZE='14335ba'

def physical_components(config, selected, width=None):
    """Retain the frozen primary input and the separately registered D1 widths."""
    d1=config['experiment_D1']
    if selected['pair']!='A07' or d1['pair']!='A07' or selected['selected_phase_index']!=0:
        raise ValueError('only the registered A07 phase-zero physical history')
    width=selected['width'] if width is None else width
    if width not in d1['widths']:
        raise ValueError('unregistered D1 packet width')
    pair=next(p for p in config['experiment_A']['pairs'] if p['id']=='A07')
    a,b=float(pair['omega1']),float(pair['omega2']);inputs=[]
    for slot,ell,omega in zip(['X','Y','Z'],[2,2,4],[a,b,-a-b]):
        packet=Packet(ell,omega,width)
        inputs.append(dict(slot=slot,ell=ell,omega=omega,A=packet.A,width=packet.width,g=packet.g))
    return inputs

def main():
    p=argparse.ArgumentParser();p.add_argument('--profile',required=True);p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--preregistered',required=True);p.add_argument('--width',type=int,help='one of the original registered D1 widths; default frozen primary width');a=p.parse_args()
    c=load_registration(ROOT,a.preregistered);core=a.snapshot.resolve();out=a.outdir.resolve()
    frozen_path='configs/p5_A_frozen_phases_v1.json';frozen=subprocess.check_output(['git','show',PHASE_FREEZE+':'+frozen_path],cwd=ROOT)
    subprocess.run(['git','merge-base','--is-ancestor',PHASE_FREEZE,'HEAD'],cwd=ROOT,check=True)
    if frozen!=(ROOT/frozen_path).read_bytes():raise ValueError('selected phases changed')
    selected=next(r for r in json.loads(frozen)['rows'] if r['pair']=='A07')
    if selected['selected_phase_index']!=0:raise ValueError('this physical reference is frozen at phase0')
    if subprocess.check_output(['git','rev-parse','HEAD'],cwd=core,text=True).strip()!=CORE_SHA or subprocess.check_output(['git','status','--porcelain'],cwd=core):raise ValueError('immutable native core required')
    profiles={p['label']:p for p in c['numerics']['PDE_profiles']}
    if a.profile not in profiles:raise ValueError('unregistered PDE resolution')
    q=profiles[a.profile];profile=dict(label=a.profile,inner=q['inner'],outer=q['outer'],dr=q['dr'],exterior_intervals=q['exterior_intervals'],dt=q['dt'],initial_order=q['initial_order'],parent_step=.025,initial_step=.05,bits=q['initial_bits'],initial_margin=20,u_stop=q['u_stop'],threads=c['resources']['PDE_threads_each'])
    inputs=physical_components(c,selected,a.width)
    code=['src/jl/p5_composite_initial.jl','src/jl/p5_composite_pde_run.jl','src/p5_composite_pde_jobs.py',frozen_path,'configs/p5_preregister.yaml']
    hashes={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in code}
    record=dict(status='RUNNING_NOT_VALIDATED',scope='ACTUAL_COMPLETE_SOURCE_PDE_DUPLICATE_FORMAL_AXES_NOT_FD_OUTPUT_SYNTHESIS',profile=profile,native_core_commit=CORE_SHA,phase_freeze_commit=subprocess.check_output(['git','rev-parse',PHASE_FREEZE],cwd=ROOT,text=True).strip(),input_sha256=hashes,physical_input_components=inputs,observables='Physical A3[S+Z]=Gamma[S,S,Z]/2; physical restricted S-only child44=child3/2. Factors from polarization, not fitting.',pid=os.getpid(),preregistration=a.preregistered)
    claim_attempt(out,record);versions=out/'inputs';paths={name:str(publish_input(versions,(ROOT/name).read_bytes(),Path(name).suffix)) for name in code}
    for name,rows in [('profile',[profile]),('incident',inputs)]:
        with (out/(name+'.csv')).open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',JULIA_NUM_THREADS=str(profile['threads']),JULIA_DEPOT_PATH=c['resources']['depot'],P5_CORE_SNAPSHOT=str(core),P5_COMPOSITE_MODULE=paths['src/jl/p5_composite_initial.jl'],P5_INPUT_PARAMETERS=str(out/'incident.csv'))
    command=[c['resources']['julia'],'--startup-file=no','--project='+str(core/'external/BlackHoleNonlinearities.jl'),paths['src/jl/p5_composite_pde_run.jl'],'A07_full_parent_sum',a.profile,str(out/'data'),str(out/'profile.csv')]
    start=time.monotonic()
    with (out/'stdout.log').open('x') as log:
        child=subprocess.Popen(command,cwd=core,env=env,stdout=log,stderr=subprocess.STDOUT);(out/'pid.json').write_text(json.dumps(dict(pid=child.pid,parent_pid=os.getpid())));code=child.wait()
    u=resource.getrusage(resource.RUSAGE_CHILDREN);record.update(returncode=code,status='EXECUTED_NOT_VALIDATED' if code==0 else 'FAILED_PRESERVED',wall_seconds=time.monotonic()-start,child_user_seconds=u.ru_utime,child_maxrss_KiB=u.ru_maxrss,command=command,archived_inputs=paths)
    with (out/'resources.json').open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps({k:record[k] for k in ['status','returncode','wall_seconds']}));return code

if __name__=='__main__':raise SystemExit(main())
