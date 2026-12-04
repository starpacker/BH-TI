"""Verify v8 evidence and epistemic boundaries; never turn algebra into P3.2."""
from pathlib import Path
import json,csv,hashlib,subprocess
import numpy as np
R=Path(__file__).resolve().parents[1]
base='c6442b78dbf3400ad05a548061a1769d797e2ee5'
for name in ['PROJECT.md','theory/BLINDNESS.tex','results/p2_triads.csv','src/jl/bhti_qfactor.jl']:
 assert subprocess.check_output(['git','-C',str(R),'show',f'{base}:{name}'])==(R/name).read_bytes(),name
x=json.load(open(R/'data/processed/p3/v8/blindness_validation.json'))
runs={r['name']:r for r in x['runs']}
fine=runs['N8192_dw0.002_ang12x32_R4000']
assert fine['delta_news_norm_time']>1e-4
assert fine['waveform_relative_difference']<3e-5
assert abs(fine['delta_A3_time'])<fine['fd_contraction_error_bound']
assert abs(fine['delta_A3_frequency'])<1e-16
assert fine['angular_gram_error']<1e-10 and fine['projection_error']<1e-10
assert fine['cyclic_relative_defect']<1e-12
assert fine['memory_change_norm']<1e-12 and fine['boundary_relative_amplitude']<2e-6
seq=[runs[f'N{n}_dw0.002_ang12x32_R4000'] for n in [2048,4096,8192]]
for a,b in zip(seq,seq[1:]):assert abs(a['delta_A3_time'])/abs(b['delta_A3_time'])>12
# Physical angular quadrature refinement must agree at fixed time grid.
a=runs['N2048_dw0.002_ang12x32_R4000'];b=runs['N2048_dw0.002_ang24x64_R4000']
assert abs(a['delta_news_norm_time']-b['delta_news_norm_time'])<1e-13
# Source R comes from pinned physical solver; compare stored Phase2 l4 values.
rows=list(csv.DictReader(open(R/'data/raw/p3/v8/linear_R4000.csv')))
rd={(int(r['l']),round(float(r['omega']),8)):complex(float(r['R_re']),float(r['R_im'])) for r in rows}
p2=list(csv.DictReader(open(R/'data/raw/p2/v3/triads_R4000.csv')))
for r in p2:
 if int(r['cyclic'])!=3:continue
 w=round(float(r['w1'])+float(r['w2']),8)
 if (4,w) in rd:assert abs(rd[4,w]-complex(float(r['R_re']),float(r['R_im'])).conjugate())<1e-8
assert max(float(r['flux_error']) for r in rows)<1e-7
c=json.load(open(R/'data/processed/p3/v8/causality_audit.json'))
assert c['Gaussian_filter_causality']=='REFUTED' and c['RouteO']=='BLOCKED'
g=json.load(open(R/'reports/phase_03/gates.json'))
expected={'P3.1':'BLOCKED','P3.2':'BLOCKED','P3.3':'PASS','P3.4':'PASS','P3.5':'BLOCKED'}
assert {k:g['gates'][k]['status'] for k in expected}==expected
assert g['gates']['P3.GH']['status'] in {'BLOCKED','PASS'}
assert g['target']=='NOT_MET' and g['routes']=={'R':'CONDITIONAL_CANDIDATE_NOT_PROVED','O':'BLOCKED'}
assert '目标未达到' in (R/'reports/phase_03/EXECUTIVE_SUMMARY_ZH.md').read_text()
assert 'P3.2 BLOCKED' in (R/'STATUS.md').read_text()
assert 'BLOCKED' in (R/'reports/phase_03/ARTIFACTS.md').read_text()
assert 'WITHDRAWN_NO_PHYSICAL_REPLACEMENT' in (R/'configs/frozen_predictions.yaml').read_text()
print('PASS: accepted proof/PROJECT/Phase2 source/data unchanged; actual Schwarzschild R; independent time/angular/frequency checks; bounded FD errors; Gaussian rejection; P3.2 remains BLOCKED.')
print('This evidence does not establish either physical information loss or physical uniqueness.')
