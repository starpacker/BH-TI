"""Physical contractions and independent output-derivative diagnostics.

These summarize a coupled PDE candidate. Refinement and independent FD
agreement are separate mandatory evidence; this module cannot award P4.5.
"""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from p4_coupled_packet_jobs import INPUTS,PROFILE,PARALLEL_PROFILE

def validate_clock(T,u,profile,width):
    T=np.asarray(T,float);u=np.asarray(u,float)
    if T.ndim!=1 or T.shape!=u.shape or not np.isfinite(T).all() or not np.isfinite(u).all():raise ValueError('finite registered T/u clocks required')
    R=float(profile['outer']);dt=float(profile['dt']);off=R-2*(R+2*np.log(R/2-1))
    start=-R-6*float(width)-float(profile['initial_margin']);stop=float(profile['u_stop'])-off
    expected=[start];now=start
    # Reproduce the accepted clock, including its shortened final RK step.
    while now<stop:
        now+=min(dt,stop-now);expected.append(now)
    expected=np.asarray(expected)
    if len(T)!=len(expected) or not np.allclose(T,expected,rtol=0,atol=1e-8):raise ValueError('incomplete or altered registered time history')
    if not np.allclose(u,T+off,rtol=0,atol=1e-8):raise ValueError('registered KS-to-null clock mismatch')

def summarize(t,parent_news,child_news,child_phi,parent_pi,ells):
    t=np.asarray(t,float);fields=[np.asarray(x,complex) for x in (parent_news,child_news,child_phi,parent_pi)]
    if t.ndim!=1 or len(t)<8 or not np.isfinite(t).all() or not (np.diff(t)>0).all():raise ValueError('finite increasing output clock required')
    if any(x.shape!=(len(t),3) or not np.isfinite(x).all() for x in fields):raise ValueError('all three finite evolved channels required')
    if list(ells)!=[2,2,4]:raise ValueError('registered angular channels required')
    # Evolve may shorten its final RK step. Exclude that step from the
    # independent centered derivative, retaining it in all contractions.
    dt=float(np.mean(np.diff(t[:-1])))
    if not np.allclose(np.diff(t[:-1]),dt,rtol=1e-6,atol=1e-11):raise ValueError('unresolved/nonuniform interior output clock')
    pn,cn,cp,pp=fields;g=np.sqrt(np.array([(l-1)*l*(l+1)*(l+2)/2 for l in ells]))
    def derivative(x):return (x[:-5]-8*x[1:-4]+8*x[3:-2]-x[4:-1])/(12*dt)
    def error(reference,reconstructed):
        a=reference[2:-3];norm=np.sqrt(np.sum(abs(a)**2,axis=0));error=np.sqrt(np.sum(abs(a-reconstructed)**2,axis=0))
        return (error/np.maximum(norm,np.finfo(float).tiny)).tolist()
    products=pn*cn;integrals=simpson(products,x=t,axis=0)
    gamma=-float(np.real(integrals.sum()))/(8*np.pi)
    tail=t>=t[-1]-64;tail_value=simpson(products[tail],x=t[tail],axis=0) if tail.sum()>1 else np.zeros(3,complex)
    return dict(scope='COUPLED_PHYSICAL_CANDIDATE_NOT_P4_5_PASS',u_start=float(t[0]),u_stop=float(t[-1]),rows=len(t),gamma3=gamma,
        complex_channel_integrals=[[float(x.real),float(x.imag)] for x in integrals],
        sum_channel_moduli=float(sum(abs(integrals))),cancellation_ratio=float(abs(integrals.sum())/max(sum(abs(integrals)),np.finfo(float).tiny)),
        last64_gamma3=-float(np.real(tail_value.sum()))/(8*np.pi),last64_integral_moduli=[float(abs(x)) for x in tail_value],
        late_time_remainder_bound='NOT_ESTABLISHED; last64 diagnostic is not an upper bound',
        parent_news_derivative_relative_L2=error(pn,g*derivative(pp)),child_news_derivative_relative_L2=error(cn,g*derivative(cp)))

def analyze(prefix):
    prefix=Path(prefix);base=str(prefix)
    resources=json.loads(Path(base+'_resources.json').read_text());claim=json.loads(Path(base+'_claim.json').read_text())
    if resources['returncode']!=0:raise ValueError('failed or partial physical candidate is not admitted as completed')
    if resources['input_sha256']!=claim['input_sha256'] or resources['command']!=claim['command']:raise ValueError('launch/resource provenance mismatch')
    cmd=resources['command'];parallel=len(cmd)==7 and cmd[6]==PARALLEL_PROFILE
    expected=set(INPUTS)|({PARALLEL_PROFILE} if parallel else set())
    if set(resources['input_sha256'])!=expected or set(resources['archived_inputs'])!=expected:raise ValueError('complete scientific input map required')
    if resources['archived_inputs']!=claim['archived_inputs']:raise ValueError('scientific input archive map mismatch')
    if len(cmd) not in (6,7) or (len(cmd)==7 and not parallel) or cmd[:3]!=['/liuyutian/BH_TI/tools/julia-1.12.4/bin/julia','--startup-file=no','src/jl/p4_coupled_packet_run.jl'] or cmd[3] not in ('packet_T2_generic','packet_T1_cancellation') or Path(cmd[5]).name!=prefix.name:raise ValueError('registered physical command required')
    root=Path(__file__).resolve().parents[1]
    import subprocess,io
    profile_file=PARALLEL_PROFILE if parallel else PROFILE
    fixed=subprocess.check_output(['git','show',resources['preregistration']+':'+profile_file],cwd=root)
    if hashlib.sha256(fixed).hexdigest()!=resources['input_sha256'][profile_file] or resources['preregistration']!=claim['preregistration']:raise ValueError('preregistered profile mismatch')
    registered={r['label']:r for r in csv.DictReader(io.StringIO(fixed.decode()))}
    if cmd[4] not in registered:raise ValueError('unregistered physical profile')
    if parallel:
        env=resources.get('runtime_environment',{})
        if env!=claim.get('runtime_environment') or env.get('JULIA_NUM_THREADS')!=registered[cmd[4]]['threads']:raise ValueError('registered parallel runtime environment mismatch')
    for name,digest in resources['input_sha256'].items():
        # Earlier actual attempts recorded absolute launch paths. Resolve the
        # immutable content address inside this checkout for portable replay.
        archive=Path(resources['archived_inputs'][name])
        if archive.name!=digest+Path(name).suffix or archive.parent.name!='coupled_packet_source_versions':raise ValueError('archive content address mismatch')
        archive=root/'data/raw/p4/coupled_packet_source_versions'/archive.name
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:raise ValueError('archived scientific input mismatch')
    metadata=Path(base+'_metadata.txt').read_text()
    if 'COMPLETE_SECOND_ORDER_EEE_CANDIDATE_NOT_VALIDATED' not in metadata:raise ValueError('physical complete-source candidate metadata missing')
    if parallel and f"Threads={registered[cmd[4]]['threads']} parallel_fields=true" not in metadata:raise ValueError('native parallel execution metadata missing')
    with Path(base+'_wave.csv').open() as f:rows=list(csv.DictReader(f))
    t=np.array([float(r['u']) for r in rows]);T=np.array([float(r['T']) for r in rows]);fields=[]
    name='data/processed/p4/packet_input_parameters.csv'
    source=root/'data/raw/p4/coupled_packet_source_versions'/(resources['input_sha256'][name]+'.csv')
    with source.open() as f:inputs=[r for r in csv.DictReader(f) if r['case']==cmd[3]]
    widths={float(r['width']) for r in inputs}
    if len(inputs)!=3 or len(widths)!=1:raise ValueError('registered physical input width missing')
    validate_clock(T,t,registered[cmd[4]],next(iter(widths)))
    for name in ('parent_news','child_news','child_Phi','parent_PiChi0'):
        fields.append(np.array([[complex(float(r[f'{name}_{k}_re']),float(r[f'{name}_{k}_im'])) for k in (1,2,3)] for r in rows]))
    result=summarize(t,*fields,[2,2,4]);result['run_prefix']=str(prefix)
    if abs(result['u_stop']-float(registered[cmd[4]]['u_stop']))>1e-8:raise ValueError('candidate did not reach preregistered stop time')
    result['data_sha256']={s:hashlib.sha256(Path(base+s).read_bytes()).hexdigest() for s in ('_wave.csv','_metadata.txt','_resources.json','_claim.json')}
    result['analysis_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument('prefix',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    result=analyze(a.prefix)
    with a.out.open('x') as f:json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
