"""Admit four existing-profile child controls and retain all complex errors."""
from pathlib import Path
import hashlib,json
from p4_packet_reference_analysis import analyze_fd
ROOT=Path(__file__).resolve().parents[4];OUT=Path(__file__).resolve().parent
records=[]
for short in ('T2','T1'):
    base=analyze_fd(ROOT/'data/raw/p4'/f'packet_fd_children_{short}_medium_attempt1')
    for label in ('boundary','precision'):
        prefix=ROOT/'data/raw/p4'/f'packet_fd_children_{short}_{label}_attempt1'
        result=analyze_fd(prefix)
        with Path(str(prefix)+'_analysis.json').open('x') as f:json.dump(result,f,indent=2)
        errors=[abs(complex(*a['n2_hat'])-complex(*b['n2_hat'])) for a,b in zip(result['coefficients'],base['coefficients'])]
        relative=[e/abs(complex(*b['n2_hat'])) for e,b in zip(errors,base['coefficients'])]
        row=dict(case=short,profile=label,absolute_complex_changes=errors,relative_complex_changes=relative,
            max_relative_change=max(relative),data_sha256=result['data_sha256'])
        records.append(row);print(json.dumps(row),flush=True)
with (OUT/'comparison.json').open('x') as f:json.dump(dict(scope='ACTUAL_FIXED_N9_CHILD_RADIUS_TOLERANCE_SENSITIVITIES_EMPIRICAL',records=records,
    baseline='medium n9 R4000 tolerances1e-10 QuadGK8 horizon5/source3',code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    precision_label='Legacy precision profile varies tolerance and QuadGK order; arithmetic remains Float64.',source='Full actual published EEE source and physical mixed news2B; no new input or threshold.'),f,indent=2)
