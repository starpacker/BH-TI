"""Admit completed TD controls and compare physical complex coefficients.

No live record is admitted; no phase gate is awarded. Coefficient changes
are empirical diagnostics, not interval errors or a future time-tail bound.
"""
from pathlib import Path
import csv,hashlib,json
import numpy as np
from p4_coupled_packet_analysis import analyze
from p4_packet_reference_analysis import analyze_fd,fourier_coefficients

ROOT=Path(__file__).resolve().parents[4]
OUT=Path(__file__).resolve().parent
profiles=['coarse','medium','fine','initial_order4','initial_order5','initial_margin60','primitive_half','time_half','time_extended','inner125','outer400']
records=[];hashes={}
for short in ('T2','T1'):
    fd=analyze_fd(ROOT/'data/raw/p4'/f'packet_fd_children_{short}_spectral_attempt1')
    case_records=[]
    for profile in profiles:
        prefix=ROOT/'data/raw/p4'/f'coupled_packet_{short}_{profile}_attempt1'
        result=analyze(prefix)
        with Path(str(prefix)+'_wave.csv').open() as f:
            rows=list(csv.DictReader(f))
        u=np.array([float(row['u']) for row in rows])
        news=np.array([[complex(float(row[f'child_news_{k}_re']),float(row[f'child_news_{k}_im'])) for k in (1,2,3)] for row in rows])
        coeff=fourier_coefficients(u,news,fd['coefficients'])
        record=dict(case=short,profile=profile,gamma3=result['gamma3'],complex_channel_integrals=result['complex_channel_integrals'],coefficients=coeff,
            parent_derivative_diagnostic=result['parent_news_derivative_relative_L2'],child_derivative_diagnostic=result['child_news_derivative_relative_L2'],
            last64_gamma3=result['last64_gamma3'],last64_integral_moduli=result['last64_integral_moduli'])
        case_records.append(record)
        hashes[prefix.name]=result['data_sha256']
        print(json.dumps(dict(case=short,profile=profile,gamma3=result['gamma3'])),flush=True)
        del rows,news,u
    fine=next(x for x in case_records if x['profile']=='fine')
    for record in case_records:
        changes=[abs(complex(*a['n2_hat'])-complex(*b['n2_hat'])) for a,b in zip(record['coefficients'],fine['coefficients'])]
        relative=[x/abs(complex(*b['n2_hat'])) for x,b in zip(changes,fine['coefficients'])]
        channel=[abs(complex(*a)-complex(*b)) for a,b in zip(record['complex_channel_integrals'],fine['complex_channel_integrals'])]
        record.update(absolute_child_changes_from_fine=changes,relative_child_changes_from_fine=relative,
            absolute_complex_channel_changes_from_fine=channel,conservative_channel_change_to_gamma=sum(channel)/(8*np.pi),
            absolute_gamma_change_from_fine=abs(record['gamma3']-fine['gamma3']))
    records.extend(case_records)
with (OUT/'coefficients.json').open('x') as f:json.dump(dict(scope='COMPLETED_TD_CONTROL_COMPLEX_DIAGNOSTICS_NOT_GATE_OR_RIGOROUS_ERROR',records=records,input_data_sha256=hashes,code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),limits='No refined64 partial record. No amplitude/phase alignment. Last64 is not a future-tail bound; initial controls are not a global corner certificate.'),f,indent=2)
