"""Physical full-history A3 and restricted-control GR child from completed PDE."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from p4_coupled_packet_analysis import summarize,validate_clock
from p4_packet_inputs import Packet
from p5_campaign import ROOT,load_registration
from p5_reflection_jobs import CORE_SHA

def analyze(directory):
    directory=Path(directory);res=json.loads((directory/'resources.json').read_text());claim=json.loads((directory/'claim.json').read_text())
    if res['returncode']!=0 or res['native_core_commit']!=CORE_SHA:raise ValueError('completed actual source evolution required')
    if res['input_sha256']!=claim['input_sha256'] or res['profile']!=claim['profile']:raise ValueError('native source/profile provenance mismatch')
    for name,digest in res['input_sha256'].items():
        archive=directory/'inputs'/(digest+Path(name).suffix)
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=digest:raise ValueError('evolution input archive changed')
    c=load_registration(ROOT,res['preregistration']);p=res['profile'];registered=next(q for q in c['numerics']['PDE_profiles'] if q['label']==p['label'])
    for key in ['dr','dt','inner','outer','exterior_intervals','initial_order','u_stop']:
        if p[key]!=registered[key]:raise ValueError('unregistered PDE parameters')
    if p['bits']!=registered['initial_bits'] or p['threads']!=c['resources']['PDE_threads_each']:raise ValueError('precision/thread profile mismatch')
    metadata=(directory/'data_metadata.txt').read_text()
    if 'no_frequency_scattered_output_input=true' not in metadata or f"Threads={p['threads']} parallel_fields=true" not in metadata:raise ValueError('native physical execution metadata missing')
    rows=list(csv.DictReader((directory/'data_wave.csv').open()));u=np.array([float(r['u']) for r in rows]);T=np.array([float(r['T']) for r in rows])
    width=res['physical_input_components'][0]['width'];validate_clock(T,u,p,width);fields=[]
    for name in ['parent_news','child_news','child_Phi','parent_PiChi0']:
        fields.append(np.array([[complex(float(r[f'{name}_{k}_re']),float(r[f'{name}_{k}_im'])) for k in [1,2,3]] for r in rows]))
    summary=summarize(u,*fields,[2,2,4]);pn,cn,cp,pp=fields
    # Two formal S slots are identical. Physical incident history is S+Z.
    parent_identity=float(np.max(abs(pn[:,0]-pn[:,1])));feedback_identity=float(np.max(abs(cn[:,0]-cn[:,1])))
    full_A3=summary['gamma3']/2;child44=cn[:,2]/2
    physical_child_norm=float(np.sqrt(2*simpson(abs(child44)**2,x=u)))
    x,w=np.polynomial.legendre.leggauss(2048);v=6*width*x
    inputs=[]
    for r in res['physical_input_components']:
        packet=Packet(r['ell'],r['omega'],r['width']);packet.A=r['A'];inputs.append(packet.news(v))
    incoming_norm=float(2*6*width*np.sum(w*(abs(inputs[0]+inputs[1])**2+abs(inputs[2])**2)))
    outgoing_norm=float(2*simpson(abs(pn[:,0])**2+abs(pn[:,2])**2,x=u))
    return dict(status='ACTUAL_INDEPENDENT_FULL_HISTORY_PDE_NOT_TOTAL_ERROR_ACCEPTANCE',profile=p['label'],physical_full_A3=full_A3,formal_Gamma_S_S_Z=summary['gamma3'],formal_complex_channel_integrals=summary['complex_channel_integrals'],physical_A3_channel_contributions=[[-z[0]/(16*np.pi),-z[1]/(16*np.pi)] for z in summary['complex_channel_integrals']],restricted_D1_child44_real_pair_L2=physical_child_norm,restricted_D1_child44_peak=float(np.max(abs(child44))),physical_input_news_norm_squared=incoming_norm,physical_input_energy=incoming_norm/(32*np.pi),physical_outgoing_linear_news_norm_squared=outgoing_norm,physical_A2_from_finite_PDE_window=(incoming_norm-outgoing_norm)/(32*np.pi),parent_formal_slot_identity_defect=parent_identity,feedback_formal_slot_identity_defect=feedback_identity,extraction_diagnostics=summary,scope='Physical S=X+Y,Z from independently evolved complete GR source. A3=Gamma(S,S,Z)/2 and restricted S-only child44=child3/2 by polarization, with all cyclic feedbacks. Not an FD-synthesized waveform.',uncertainty_status='Three PDE levels and boundary/initial/tail/precision controls pending. Nonzero raw norms alone do not pass P5.2/3/6.',physical_history='S+Z, not2S+Z; coherent parent overlap retained',P5_gate_awarded=False,input_sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in ['claim.json','resources.json','data_wave.csv','data_metadata.txt','incident.csv','profile.csv']},analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--directory',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=analyze(a.directory)
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps({k:r[k] for k in ['profile','physical_full_A3','restricted_D1_child44_real_pair_L2','physical_A2_from_finite_PDE_window','parent_formal_slot_identity_defect']}))
