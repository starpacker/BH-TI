"""Certified input-spectrum/stored-weight error at the actual numerical GL rule.

Conditional on saved numerical channels. This does not certify source/ODE
errors, Legendre root rounding, or the frequency quadrature remainder.
"""
from pathlib import Path
from functools import lru_cache
from flint import arb,ctx
import argparse,csv,json,hashlib
import numpy as np
from p4_packet_reference_analysis import analyze_fd
ROOT=Path(__file__).resolve().parents[4]

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False);ctx.prec=192
    table=ROOT/'data/raw/p4/input_fourier_envelope/fourier_attempt2/fourier.json';data=json.loads(table.read_text());coeff=[[arb(c) for c in r['coefficient_balls']] for r in data['records']];remainder=arb(data['Taylor_remainder']);step=arb.pi()/8;H=step/2
    @lru_cache(None)
    def transform(omega,carrier):
        tau=abs(64*(arb(omega)-arb(carrier)));j=int(round(float(tau/step)));h=tau-j*step;assert j<len(coeff) and abs(h)<H
        value=coeff[j][-1]
        for c in reversed(coeff[j][:-1]):value=value*h+c
        return value+arb(0,remainder.upper())
    def archive(record,name):
        p=Path(record['archived_inputs'][name]);p=ROOT/'data/raw/p4/packet_fd_source_versions'/p.name
        assert hashlib.sha256(p.read_bytes()).hexdigest()==record['input_sha256'][name]
        return p
    records=[]
    for case in ['T2','T1']:
        for label in ['band_coarse','band_medium','band_fine']:
            prefix=ROOT/f'data/raw/p4/packet_fd_bounded_{case}_{label}_attempt1';admitted=analyze_fd(prefix);respath=Path(str(prefix)+'_resources.json');res=json.loads(respath.read_text());name=res['command'][4]
            params=archive(res,'data/processed/p4/packet_input_parameters.csv')
            with params.open() as f:inputs=sorted((r for r in csv.DictReader(f) if r['case']==name),key=lambda r:int(r['slot']))
            profilepath=archive(res,'configs/p4_packet_bounded_fd_profiles.csv')
            with profilepath.open() as f:profile=next(r for r in csv.DictReader(f) if r['label']==label)
            n=int(profile['order']);half=float(profile['half_width']);x,w=np.polynomial.legendre.leggauss(n)
            with Path(str(prefix)+'_nodes.csv').open() as f:rows=list(csv.DictReader(f))
            errors=[arb(0) for _ in range(3)];direct=arb(0);maximum=arb(0);output=[]
            for row in rows:
                i,j=int(row['i'])-1,int(row['j'])-1;frequencies=[float(row['omega'+str(k)]) for k in (1,2,3)]
                assert frequencies[0]==float(float(inputs[0]['omega'])+half*x[i]) and frequencies[1]==float(float(inputs[1]['omega'])+half*x[j]) and frequencies[2]==-frequencies[0]-frequencies[1]
                weight=arb(half)**2*arb(float(w[i]))*arb(float(w[j]))/(2*arb.pi())**2
                for r,omega in zip(inputs,frequencies):weight*=arb(float(r['A']))*64*arb(omega)**2*transform(omega,float(r['omega']))
                delta=(abs(weight-arb(float(row['weight_re']))).upper()+abs(arb(float(row['weight_im'])))).upper()
                if maximum<delta:maximum=delta
                for k in range(3):errors[k]+=delta*(arb(float(row['C'+str(k+1)+'_re']))**2+arb(float(row['C'+str(k+1)+'_im']))**2).sqrt()
                direct+=delta*(arb(float(row['K_re']))**2+arb(float(row['K_im']))**2).sqrt()
                output.append(dict(i=i+1,j=j+1,absolute_weight_error_bound=str(delta)))
            safe=sum(errors)/(4*arb.pi());direct/=4*arb.pi();record=dict(case=case,profile=label,nodes=len(rows),conservative_constituent_gamma_input_error=str(safe.upper()),direct_saved_K_gamma_input_error=str(direct.upper()),max_weight_error=str(maximum.upper()),channel_weight_error_bounds=list(map(str,[e.upper() for e in errors])),source_solver_error_included=False,frequency_quadrature_error_included=False,input_archive_sha256=res['input_sha256']['data/processed/p4/packet_input_parameters.csv'],resources_sha256=hashlib.sha256(respath.read_bytes()).hexdigest(),nodes_sha256=hashlib.sha256(Path(str(prefix)+'_nodes.csv').read_bytes()).hexdigest(),weight_records=output)
            records.append(record);print(json.dumps({k:v for k,v in record.items() if k not in ['weight_records','channel_weight_error_bounds']}),flush=True)
    result=dict(status='CERTIFIED_INPUT_WEIGHT_ERROR_AT_SAVED_NUMERICAL_RULE_ONLY',scope=__doc__,fourier_sha256=hashlib.sha256(table.read_bytes()).hexdigest(),reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),numpy_version=np.__version__,records=records)
    with (a.out/'weight_audit.json').open('x') as f:json.dump(result,f,indent=2)
if __name__=='__main__':main()
