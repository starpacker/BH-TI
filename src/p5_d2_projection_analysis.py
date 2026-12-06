"""Partial physical N42 packet projections, with no uncomputed term set to zero."""
import argparse,csv,hashlib,json,math,cmath
from pathlib import Path
from p5_reflection_jobs import CORE_SHA
from p5_campaign import ROOT,load_registration

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(p):
    with Path(p).open() as h:return list(csv.DictReader(h))

def analyze(directory):
    directory=Path(directory);claim=json.loads((directory/'claim.json').read_text());res=json.loads((directory/'resources.json').read_text())
    if not res['all_native_processes_completed'] or any(w['returncode'] for w in res['workers']):raise ValueError('native computation incomplete')
    if claim['native_core_commit']!=CORE_SHA or claim['freeze_commit']!=res['freeze_commit']:raise ValueError('wrong source or frozen history')
    for name,sha in claim['input_sha256'].items():
        if name.startswith('src/') and digest(directory/Path(name).name)!=sha:raise ValueError('executed code archive changed')
        if name.startswith('configs/') and digest(ROOT/name)!=sha:raise ValueError('frozen configuration changed')
    ledger={};values=[];count=0;peak=0.;profile=None;ids=set()
    for worker in res['workers']:
        p=directory/f"worker{worker['worker']}";inp=p/'input.csv';out=p/'output.csv'
        if digest(inp)!=worker['input_sha256']:raise ValueError('physical input grid changed')
        a=rows(inp);b=rows(out)
        if len(a)!=len(b):raise ValueError('truncated native output')
        ledger[str(inp)]=digest(inp);ledger[str(out)]=digest(out)
        for x,y in zip(a,b):
            if x['component']!=y['component'] or x['name']!=y['profile'] or not x['component'].startswith('V1a_'):raise ValueError('wrong physical projection row')
            if x['component'] in ids:raise ValueError('duplicate native node')
            ids.add(x['component']);profile=y['profile'] if profile is None else profile
            if y['profile']!=profile:raise ValueError('mixed native resolution levels')
            z=complex(float(y['B_re']),float(y['B_im']));weight=complex(float(x['pairing_weight_re']),float(x['pairing_weight_im']))
            if not all(math.isfinite(t) for t in [z.real,z.imag,weight.real,weight.imag,float(y['Wronskian_error'])]):raise ValueError('nonfinite physical data')
            if abs(float(y['omega_out'])-(float(x['omega1'])+float(x['omega2'])))>1e-12:raise ValueError('output frequency mismatch')
            values.append(z*weight);count+=1;peak=max(peak,float(y['Wronskian_error']))
    expected={'coarse':576,'medium':1024,'fine':2304,'boundary':2304,'horizon_regulator':2304}
    if count!=expected.get(profile):raise ValueError('incomplete registered physical projection')
    H=complex(math.fsum(v.real for v in values),math.fsum(v.imag for v in values));delta=2*(cmath.exp(-1j*math.pi/2048)-1)*H
    return dict(status='ACTUAL_COMPLETE_SOURCE_PARTIAL_N42_PROJECTION_CORE_ONLY',profile=profile,actual_nodes=count,H_V1a_core=[H.real,H.imag],
        main_component_only_difference_pairing=[delta.real,delta.imag],maximum_wronskian_diagnostic=peak,input_output_sha256=ledger,
        resources_sha256=digest(directory/'resources.json'),freeze_commit=claim['freeze_commit'],analysis_sha256=digest(__file__),
        complete_waveform_difference_certified=False,frequency_complement_charged=False,other_interactions_included=False,phase_uncertainty_in_full_waveform_charged=False,
        scope='H_V1a alone is one actual packet response pairing on a finite numerical core. It is not a lower bound on total waveform difference; V1b,V2, full spectrum and absolute errors remain required.',scientific_gate_awarded=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--directory',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args();r=analyze(a.directory)
    with a.out.open('x') as h:json.dump(r,h,indent=2);h.write('\n')
    print(json.dumps({k:r[k] for k in ['status','profile','actual_nodes','H_V1a_core']},indent=2))
