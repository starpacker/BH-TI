"""Recompute all twelve authenticated endpoint comparisons, absolute first."""
from pathlib import Path
import hashlib,json,math
from p4_packet_reference_analysis import analyze_fd
ROOT=Path(__file__).resolve().parents[4]
OUT=Path(__file__).resolve().parent
records=[]
for short in ('T2','T1'):
    for children in (False,True):
        stem='packet_fd_children_' if children else 'packet_fd_'
        base=analyze_fd(ROOT/'data/raw/p4'/f'{stem}{short}_medium_attempt1' if children else ROOT/'data/raw/p4'/f'{stem}{short}_medium_attempt2')
        for label in ('source4','source5','linear6'):
            prefix=ROOT/'data/raw/p4'/f'packet_fd_endpoint_{"children_" if children else ""}{short}_{label}_attempt1'
            result=analyze_fd(prefix)
            with Path(str(prefix)+'_analysis.json').open('x') as f:json.dump(result,f,indent=2)
            row=dict(case=short,children=children,profile=label,prefix=str(prefix.relative_to(ROOT)),nodes=result['nodes'])
            if children:
                differences=[abs(complex(*a['n2_hat'])-complex(*b['n2_hat'])) for a,b in zip(result['coefficients'],base['coefficients'])]
                relative=[x/abs(complex(*b['n2_hat'])) for x,b in zip(differences,base['coefficients'])]
                row.update(absolute_complex_coefficient_changes=differences,relative_complex_coefficient_changes=relative,max_relative_complex_change=max(relative))
            else:
                differences=[abs(complex(*a)-complex(*b)) for a,b in zip(result['weighted_C'],base['weighted_C'])]
                row.update(gamma3=result['gamma3'],absolute_gamma_change=abs(result['gamma3']-base['gamma3']),
                    weighted_C=result['weighted_C'],absolute_complex_channel_changes=differences,
                    conservative_channel_change_to_gamma=sum(differences)/(4*math.pi))
            records.append(row);print(json.dumps(row),flush=True)
with (OUT/'comparison.json').open('x') as f:json.dump(dict(scope='ACTUAL_PACKET_ENDPOINT_CONTROLS_EMPIRICAL_NOT_INTERVAL',baseline='old medium: horizon5 source3 R4000 tol1e-10 QuadGK8 n9',records=records,
    code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),preregistration='25647898f95130e30e9ae9b7b3a005dec5526f38',limits='Separate source cutoff and linear-start sensitivities; do not bound omitted horizon error by a rigorous claim or divide cancelled Gamma to infer waveform accuracy.'),f,indent=2)
