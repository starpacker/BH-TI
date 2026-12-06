"""All registered stationary A results; finite-history gates stay separate."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
from p5_campaign import ROOT,load_registration

def read_case(pair,protocol,profile):
    base=ROOT/f'data/raw/p5/A/{pair}/{protocol}/{profile}'
    directories=[p for p in base.iterdir() if (p/'data_metadata.txt').is_file()]
    if len(directories)!=1:raise ValueError('one complete actual attempt required per registered case')
    directory=directories[0];claim=json.loads((directory/'claim.json').read_text())
    if (claim['pair']['id'],claim['protocol'],claim['profile'])!=(pair,protocol,profile):raise ValueError('wrong case provenance')
    if 'batch' in claim:
        batch=Path(claim['batch']);resource=json.loads((batch/f"worker{claim['worker']}/resources.json").read_text())
        log=(batch/f"worker{claim['worker']}/stdout.log").read_text()
        if resource['returncode']!=0 or 'END_ACTUAL_CASE '+str(directory/'data') not in log:raise ValueError('batch did not finish selected case')
    elif json.loads((directory/'resources.json').read_text())['returncode']!=0:raise ValueError('failed native case')
    records={name:list(csv.DictReader((directory/f'data_{name}.csv').open())) for name in ['linear','cyclic','phases']}
    if len(records['linear'])!=6 or len(records['cyclic'])!=3 or len(records['phases'])!=16:raise ValueError('incomplete actual case rows')
    if [int(r['cyclic']) for r in records['cyclic']]!=[1,2,3] or [int(r['phase_index']) for r in records['phases']]!=list(range(16)):raise ValueError('missing signed cyclic or phase')
    for rows in records.values():
        for r in rows:
            if not all(np.isfinite(float(v)) for k,v in r.items() if k!='parity'):raise ValueError('nonfinite actual stationary data')
    records['C']=np.array([complex(float(r['C_re']),float(r['C_im'])) for r in records['cyclic']])
    records['lineage']=dict(directory=str(directory.relative_to(ROOT)),sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in ['claim.json','data_metadata.txt','data_linear.csv','data_cyclic.csv','data_phases.csv']})
    return records

def build():
    c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02');rows=[];lineage=[];zpair=lambda z:[float(z.real),float(z.imag)]
    for p in c['experiment_A']['pairs']:
      for protocol in c['experiment_A']['allowed_protocols']:
        data={q['name']:read_case(p['id'],protocol,q['name']) for q in c['numerics']['real_stationary_profiles']}
        lineage.extend(d['lineage'] for d in data.values());fine=data['fine'];C=fine['C'];K=sum(C)
        errors={label:abs(data[left]['C']-data[right]['C']) for label,left,right in [('coarse_medium','coarse','medium'),('medium_fine','medium','fine'),('boundary','fine','boundary'),('regulator','fine','horizon_regulator')]}
        uC=sum(errors.values());uK=float(sum(uC))
        phase_rows=[]
        for index,phase in enumerate(fine['phases']):
            phi=float(phase['Phi']);value=float(phase['Gamma3_per_time_from_K']);independent=float(phase['Gamma3_per_time_from_physical_contraction'])
            if abs(value-(K*np.exp(1j*phi)).real/(4*np.pi))>1e-12*max(abs(K),1):raise ValueError('saved phase not computed from measured complete kernel')
            phase_rows.append(dict(index=index,Phi=phi,Gamma3_per_time=value,independent_contraction=independent,absolute_difference=abs(value-independent),estimated_absolute_u=uK/(4*np.pi)))
        linear={(int(r['mode']),r['parity']):r for r in fine['linear']}
        TE=np.array([float(linear[k,'E']['T']) for k in [1,2,3]]);TB=np.array([float(linear[k,'B']['T']) for k in [1,2,3]])
        A2E=float(sum(TE)/(16*np.pi));A2B=float(sum(TB)/(16*np.pi))
        row=dict(pair=p['id'],role=p.get('role'),protocol=protocol,scope='STATIONARY_PER_TIME_NOT_FINITE_HISTORY_A3',C=[zpair(z) for z in C],K=zpair(K),per_cyclic_absolute_u=uC.tolist(),per_cyclic_error_components={k:v.tolist() for k,v in errors.items()},K_absolute_u=uK,Gamma3_amplitude_per_time=float(abs(K)/(4*np.pi)),stationary_amplitude_exceeds_10u=bool(abs(K)>10*uK),phase_rows=phase_rows,linear_A2_rate_EEE=A2E,linear_A2_rate_BBB=A2B,linear_E_B_discrepancy=abs(A2E-A2B),linear_max_relative_transmission_discrepancy=float(max(abs(TE-TB)/np.maximum(TE,np.finfo(float).tiny))),finest_two_cyclic_relative_changes=(abs(data['medium']['C']-C)/np.maximum(abs(C),np.finfo(float).tiny)).tolist(),maximum_flux_residual=max(float(r['flux_balance_abs']) for r in fine['linear']),BBB_cubic='ANALYTIC_EVEN_L_ODD_AXIAL_ZERO_NOT_NUMERIC_SOURCE_RESULT',finite_packet_witness=False,gate_PASS=False)
        rows.append(row)
    return dict(status='ACTUAL_COMPLETE_REGISTERED_STATIONARY_SCAN_EMPIRICAL_ERRORS',registered_cases=240,rows=rows,lineage=lineage,analysis_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),scope='12 pairs, four allowed parity protocols, five profiles, sixteen phases and three full cyclic source contributions per case; finite packet A3, independent PDE, all-frequency error and physical-witness gates remain pending',error_status='Positive sum of actual numerical sensitivities per complex cyclic contribution before summing K; not a rigorous total-error certificate',gate_PASS=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=build()
    with a.out.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(dict(cases=r['registered_cases'],pair_protocol_rows=len(r['rows']),stationary_amplitudes_exceed_10u=sum(x['stationary_amplitude_exceeds_10u'] for x in r['rows']),maximum_E_B_relative_transmission_discrepancy=max(x['linear_max_relative_transmission_discrepancy'] for x in r['rows']),finite_packet_gate_awarded=False)))
