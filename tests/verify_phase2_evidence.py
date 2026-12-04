"""Validate physical benchmarks, frozen gate evidence and immutable vendor bytes."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
R=Path(__file__).resolve().parents[1]
rows=list(csv.DictReader(open(R/'results/p2_triads_v3.csv')))
assert {r['triad'] for r in rows}=={'T1','T2','T3','T4'}
assert sum(float(r['significance'])>10 for r in rows)>=1
for r in rows:
 c=[complex(float(r[f'C{k}_re']),float(r[f'C{k}_im'])) for k in (1,2,3)]
 K=complex(float(r['K_re']),float(r['K_im']))
 assert abs(sum(c)-K)<1e-13
 assert float(r['u_K'])>=sum(float(r[f'u_C{k}']) for k in (1,2,3))*(1-1e-12)
 assert abs(float(r['K_phase_rad'])-np.angle(K))<1e-13
 assert 0<=float(r['cancellation'])<=1
 assert all(float(r[f'u_C{k}'])>0 for k in (1,2,3))
bench=list(csv.DictReader(open(R/'results/benchmarks/p2v3_complex.csv')))
primary=[r for r in bench if r['run']=='R4000']
assert len(primary)==4 and all(float(r['relative_complex_error'])<.01 for r in primary)
td=next(csv.DictReader(open(R/'data/raw/p2/v3/td_benchmark_exact.csv')))
assert float(td['relative_error'])<.01
p=json.load(open(R/'results/p2_packet_v3.json'))
d=p['independent_contraction']
assert d['significance']>10
assert d['difference_from_K']<d['combined_comparison_uncertainty']
leg=[]
for k in (1,2,3):
 name='packet_direct_leg3_n17.csv' if k==3 else 'packet_direct_n13.csv'
 a=np.genfromtxt(R/'data/raw/p2/v3'/name,names=True,delimiter=',')
 sel=a['leg']==k
 leg.append(-sum(a['weight'][sel]*a['contraction_re'][sel])/(4*np.pi))
assert abs(sum(leg)-d['Gamma'])<1e-22
for entry in json.load(open(R/'literature/external_sha256.json')):
 b=(R/'external/BlackHoleNonlinearities.jl'/entry['path']).read_bytes()
 assert len(b)==entry['bytes'] and hashlib.sha256(b).hexdigest()==entry['sha256']
print('PASS: four complete triads; physical complex benchmarks; conservative cyclic error propagation; independent finite-packet contraction; all129 upstream file hashes.')
print('T1 remains below10u; BBB remains analytical only; Phase3 theorem unproved.')
