"""Read-only packet-mesh and complete coarse-output review."""
from pathlib import Path
import csv,json,hashlib,subprocess
import sympy as s
import numpy as np
from scipy.integrate import simpson
from p4_packet_frequency_grid import grid,child_grid,packets
from p4_packet_fd_jobs import PREREGISTERED,inputs
root=Path.cwd();out=root/'data/raw/p4/packet_fd_component_review'
h1,h2,sigma=s.symbols('h1 h2 sigma',real=True,nonzero=True)
d1=(h1+h2/s.sqrt(3))/sigma;d2=(-h1+h2/s.sqrt(3))/sigma;d3=-d1-d2
assert s.simplify(s.det(s.Matrix([[s.diff(d1,h1),s.diff(d1,h2)],[s.diff(d2,h1),s.diff(d2,h2)]]))-2/(s.sqrt(3)*sigma**2))==0
assert s.simplify(sigma**2*(d1*d1+d2*d2+d3*d3)/2-h1*h1-h2*h2)==0
h,offset=s.symbols('h offset',real=True)
assert s.simplify(sigma**2*((offset/2+h/sigma)**2+(offset/2-h/sigma)**2)/2-h*h-sigma**2*offset**2/4)==0
constant=[];coarse=[];t=np.linspace(-384,384,15361)
for case,tag in [('packet_T2_generic','T2'),('packet_T1_cancellation','T1')]:
 p=packets(case);direct=simpson(np.prod([a.news(t) for a in p],axis=0),x=t)
 for order in (5,9,13,17):
  data=grid(case,order);path=root/f'data/raw/p4/fd_grid_{case}_n{order}.csv'
  assert path.read_bytes()==subprocess.check_output(['git','show',PREREGISTERED+':'+str(path.relative_to(root))],cwd=root)
  with path.open() as f:saved=list(csv.DictReader(f))
  assert len(saved)==order*order
  for actual,expected in zip(saved,data):
   for key in expected:assert (actual[key]==expected[key] if isinstance(expected[key],str) else float(actual[key])==expected[key])
  value=sum(complex(r['weight_re'],r['weight_im']) for r in data)
  constant.append(dict(case=case,order=order,relative_constant_kernel_error=float(abs(value-direct)/abs(direct))))
 # Independently test both cases' 1D child convolution measures, including offsets.
 for k,(i,j) in enumerate(((1,2),(0,2),(0,1)),1):
  rows=child_grid(case,9)
  for offset0 in (-1/64,0,1/64):
   selected=[a for a in rows if a['reference_slot']==k and a['offset']==offset0];freq=selected[0]['output_frequency']
   reference=2*simpson(p[i].news(t)*p[j].news(t)*np.exp(1j*freq*t),x=t)
   value=2*sum(complex(a['weight_re'],a['weight_im']) for a in selected)
   assert abs(value-reference)<1e-7*abs(reference)
 prefix=root/f'data/raw/p4/packet_fd_{tag}_coarse_attempt1'
 resource=json.loads(Path(str(prefix)+'_resources.json').read_text());claim=json.loads(Path(str(prefix)+'_claim.json').read_text())
 assert resource['returncode']==0 and resource['input_sha256']==claim['input_sha256'] and resource['command']==claim['command']
 job=dict(grid=f'data/raw/p4/fd_grid_{case}_n5.csv');assert set(resource['input_sha256'])==set(inputs(job))
 for name,digest in resource['input_sha256'].items():assert hashlib.sha256((root/resource['archived_inputs'][name]).read_bytes()).hexdigest()==digest
 with Path(str(prefix)+'_nodes.csv').open() as f:rows=list(csv.DictReader(f))
 assert len(rows)==25 and {(int(a['i']),int(a['j'])) for a in rows}=={(i,j) for i in range(1,6) for j in range(1,6)}
 registered=grid(case,5);weighted=np.zeros(3,complex);maxW=0
 for row,want in zip(rows,registered):
  for key in ('omega1','omega2','omega3','weight_re','weight_im'):assert float(row[key])==want[key]
  assert all(np.isfinite(float(value)) for key,value in row.items() if key not in ('case','profile'))
  z=lambda name:complex(float(row[name+'_re']),float(row[name+'_im']))
  C=np.array([z('C'+str(k)) for k in (1,2,3)]);assert abs(C.sum()-z('K'))<1e-13*max(1,abs(z('K')))
  weighted+=z('weight')*C;maxW=max(maxW,*(float(row['W_error'+str(k)]) for k in (1,2,3)))
 gamma=weighted.real.sum()/(4*np.pi)
 metadata=Path(str(prefix)+'_metadata.txt').read_text();recorded=float(metadata.split('Gamma3=')[1].split()[0]);assert abs(gamma-recorded)<1e-16
 coarse.append(dict(case=case,nodes=len(rows),weighted_C=[[z.real,z.imag] for z in weighted],Gamma3=gamma,max_W_error=maxW,archive_count=len(resource['input_sha256']),scope='archive bytes verified; unpinned BHN_ROOT environment selection remains a provenance gap'))
summary=dict(status='MESH_MEASURE_INPUT_GRID_AND_COARSE_RECONSTRUCTION_CHECKS_PASS',jacobian='2/(sqrt3 sigma²)',gaussian_exponent='h1²+h2²; mesh only, full compact input spectra retained',one_dimensional_child='1/(2pi sigma), mixed2B factor verified for both packets and all nine outputs',constant_kernel=constant,coarse=coarse,scope='No scattering rerun; no unsampled soft/spectral bound, child scattering runner or physical gate')
(out/'checks.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
files=['src/p4_packet_frequency_grid.py','src/p4_packet_fd_jobs.py','src/jl/p4_packet_fd_run.jl','src/jl/p4_production.jl','src/jl/bhti_qfactor.jl','configs/p4_packet_fd_profiles.csv','theory/phase4/PACKET_FD_COMPARISON_PREREGISTRATION.md']
(out/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
