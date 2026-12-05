"""Audit the preregistered linear grid; no synthesis of absent solver data."""
import csv,json,math,argparse
from pathlib import Path
import yaml


def analyze_rows(rows,contract,require_master=False):
    keys={(int(r['ell']),float(r['omega']),r['parity']):r for r in rows}
    expected={(l,s*w,p) for l in contract['multipoles'] for w in contract['frequencies'] for s in (1,-1) for p in ('even','odd')}
    if set(keys)!=expected or len(rows)!=len(expected):
        raise ValueError('missing, duplicate or unregistered linear rows')
    if any(r['retcode']!='Success' for r in rows):raise ValueError('unsuccessful ODE solve')
    metrics=['R_re','R_im','transmission','flux_residual','initial_current_residual']
    if any(not math.isfinite(float(r[k])) for r in rows for k in metrics):raise ValueError('nonfinite solver data')
    threshold=contract.get('thresholds',{})
    flux=max(max(abs(float(r['flux_residual'])), abs(float(r['R_re'])**2+float(r['R_im'])**2+float(r['transmission'])-1)) for r in rows)
    initial=max(abs(float(r['initial_current_residual'])) for r in rows)
    for r in rows:
        ampkeys=('ain_re','ain_im','aout_re','aout_im')
        if require_master or any(k in r for k in ampkeys):
            if not all(k in r for k in ampkeys):raise ValueError('incomplete master amplitude diagnostics')
            if any(not math.isfinite(float(r[k])) for k in ampkeys):raise ValueError('nonfinite master amplitudes')
            ai=complex(float(r['ain_re']),float(r['ain_im']));ao=complex(float(r['aout_re']),float(r['aout_im']))
            if ai==0:raise ValueError('zero incoming amplitude')
            actual=(1 if r['parity']=='even' else -1)*ao/ai
            stored=complex(float(r['R_re']),float(r['R_im']))
            if abs(actual-stored)>1e-12 or abs(1/abs(ai)**2-float(r['transmission']))>1e-12:
                raise ValueError('physical R or transmission disagrees with raw master amplitudes')
    phase=reality=reltrans=abstrans=0.
    def R(r):return complex(float(r['R_re']),float(r['R_im']))
    for l in contract['multipoles']:
        beta=(l-1)*l*(l+1)*(l+2)/12
        for w in contract['frequencies']:
            e,b=keys[l,w,'even'],keys[l,w,'odd']
            phase=max(phase,abs(R(e)+(beta+1j*w)/(beta-1j*w)*R(b)))
            te,tb=float(e['transmission']),float(b['transmission'])
            if min(te,tb)<0:raise ValueError('negative transmission probability')
            if max(te,tb)>=threshold.get('transmission_switch',1e-6):reltrans=max(reltrans,abs(te-tb)/max(te,tb))
            else:abstrans=max(abstrans,abs(te-tb))
            for p in ('even','odd'):
                pos,neg=keys[l,w,p],keys[l,-w,p]
                reality=max(reality,abs(R(neg)-R(pos).conjugate()),abs(float(pos['transmission'])-float(neg['transmission'])))
    physical_pass=(initial<=threshold.get('flux_absolute',1e-6) and flux<=threshold.get('flux_absolute',1e-6) and reltrans<=threshold.get('transmission_relative',1e-4) and abstrans<=threshold.get('transmission_absolute',1e-10))
    return dict(row_count=len(rows),frequency_count=len(contract['frequencies']),flux_max=flux,
                initial_current_max=initial,transmission_relative_max=reltrans,transmission_small_absolute_max=abstrans,
                complex_phase_absolute_max=phase,signed_reality_absolute_max=reality,
                P4_2_numerical_thresholds_pass=physical_pass,
                complex_phase_pass=phase<=threshold.get('complex_phase_absolute',1e-6),
                signed_reality_pass=reality<=threshold.get('signed_reality_absolute',1e-8))


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',default='.');a=p.parse_args();root=Path(a.root)
    contract=yaml.safe_load((root/'configs/validation.yaml').read_text())['linear']
    summary={};loaded={}
    for spec in contract['hierarchy']:
        label=spec['name'];path=root/f'data/raw/p4/linear_{label}.csv'
        rows=list(csv.DictReader(path.open()));summary[label]=analyze_rows(rows,contract,require_master=True)
        loaded[label]={(int(r['ell']),float(r['omega']),r['parity']):r for r in rows}
    envelope=[]
    for key,f in loaded['fine'].items():
        z=lambda r:complex(float(r['R_re']),float(r['R_im']))
        # Add all variations conservatively, no sqrt(N) or cancellation reduction.
        uR=sum(abs(z(other[key])-z(f)) for label,other in loaded.items() if label!='fine')
        uT=sum(abs(float(other[key]['transmission'])-float(f['transmission'])) for label,other in loaded.items() if label!='fine')
        envelope.append(dict(ell=key[0],omega=key[1],parity=key[2],R_re=z(f).real,R_im=z(f).imag,
                             transmission=float(f['transmission']),uR_estimated=uR,uT_estimated=uT))
    out=root/'results/benchmarks';out.mkdir(parents=True,exist_ok=True)
    with (out/'linear_error_envelope.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(envelope[0]));w.writeheader();w.writerows(envelope)
    result=dict(status='EXECUTED_LINEAR_VALIDATION',variants=summary,
                uncertainty='empirical absolute envelope, not a rigorous enclosure',
                gate_scope='P4.2 only; no independent second-order time evolution inferred',
                full_grid_P4_2_pass=all(v['P4_2_numerical_thresholds_pass'] for v in summary.values()))
    (out/'linear_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
