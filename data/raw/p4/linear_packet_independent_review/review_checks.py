"""Read-only mathematical/data review; all fresh files stay in review directory."""
from pathlib import Path
import csv,json,hashlib,math,contextlib,io
import sympy as sp
import p4_linear_packet_analysis as a
ROOT=Path.cwd();OUT=ROOT/'data/raw/p4/linear_packet_independent_review';raw=ROOT/'data/raw/p4'
r,v=sp.symbols('r v',positive=True)
mathchecks=[]
for ell in (2,4):
 L=sp.Rational((ell-1)*(ell+2),2)
 U=2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r**2)+2/r**3
 coeff={j:sp.expand(sp.series(U,r,sp.oo,7).removeO()).coeff(r,-j) for j in range(2,7)}
 for j in range(2,7):
  direct=2*(2*L+3)/3*(-1)**(j-2)*(j-1)*(3/L)**(j-2)+(2*L/3 if j==2 else 0)+(2 if j==3 else 0)
  assert sp.factor(coeff[j]-direct)==0
 # Independently integrate the recurrence and verify cancellation in the original finite-series incoming residual.
 for N in (2,3,4):
  F=[v**4]
  for n in range(1,N+1):
   rhs=(n-1)*n*F[n-1]-(2*(n-2)*n*F[n-2] if n>=2 else 0)-sum(coeff[j]*F[n+1-j] for j in range(2,n+2))
   F.append(sp.integrate(rhs/(2*n),(v,0,v)))
  residual=sum(-2*n*r**(-n-1)*sp.diff(F[n],v)+n*(n+1)*r**(-n-2)*F[n]-2*n*(n+2)*r**(-n-3)*F[n]-U*r**(-n)*F[n] for n in range(N+1))
  ser=sp.series(residual,r,sp.oo,N+2).removeO()
  assert sp.factor(ser)==0
 mathchecks.append(dict(ell=ell,orders=[2,3,4],potential_coefficients='match exact rational Zerilli U',recurrence='all required residual coefficients vanish'))
# Independent characteristic and stencil checks.
f=1-2/r;c=(r-2)/(r+2)
for n in range(5):
 F,Fp,G,Gp=sp.symbols('F Fp G Gp')
 pi=(Fp+Gp)/r**n;D=(Fp-Gp/c)/r**n-n*(F+G)/r**(n+1)
 X=(1+c)*Fp/r**n-c*n*(F+G)/r**(n+1)
 Y=2/f*Gp/r**n+n*(F+G)/r**(n+1)
 assert sp.factor(pi+c*D-X)==0 and sp.factor(pi-D-Y)==0
for indices,weights in (([-2,-1,0,1,2,3],[3,-30,-20,60,-15,2]),([-3,-2,-1,0,1,2],[-2,15,-60,20,30,-3])):
 for k in range(6):assert sum(sp.Rational(w,60)*j**k for j,w in zip(indices,weights))==(1 if k==1 else 0)
causality=[]
for label,p in a.PROFILES.items():
 _,R,dr,dt,*_=p
 x=lambda rr:rr+2*math.log(rr/2-1)
 delays=[(R-2*x(R))-(R+j*dr-2*x(R+j*dr)) for j in (1,2,3)]
 assert min(delays)>dt
 causality.append(dict(profile=label,minimum_ghost_delay=min(delays),dt=dt))
# Read a terminal snapshot only; no process or existing output is changed.
records=[];resources=[]
required=set(__import__('p4_linear_packet_jobs').INPUTS)
for case,slot in a.PARENTS:
 for label in a.PROFILES:
  pref=raw/f'linear_packet_{case}_slot{slot}_{label}';res=Path(str(pref)+'_resources.json')
  if not res.exists():continue
  d=json.loads(res.read_text());assert d['returncode']==0 and set(d['input_sha256'])==required
  assert d['command'][-3:]==[case,label,str(slot)]
  for name,digest in d['input_sha256'].items():assert hashlib.sha256((ROOT/d['archived_inputs'][name]).read_bytes()).hexdigest()==digest
  records.append(a.analyze(case,slot,label));resources.append(str(res.relative_to(ROOT)))
# Adversarial provenance copy: no hashes or archived sources, wrong executable command.
fixture=OUT/'provenance_fixture';rp=fixture/'data/raw/p4';rp.mkdir(parents=True,exist_ok=True)
(fixture/'data/processed/p4').mkdir(parents=True,exist_ok=True)
for source,dest in [(ROOT/'data/processed/p4/packet_input_parameters.csv',fixture/'data/processed/p4/packet_input_parameters.csv'),(raw/'linear_fine.csv',rp/'linear_fine.csv')]:
 if not dest.exists():dest.symlink_to(source)
base='linear_packet_packet_T2_generic_slot1_fine'
for suffix in ('_wave.csv','_metadata.txt'):
 dest=rp/(base+suffix)
 if not dest.exists():dest.symlink_to(raw/(base+suffix))
d=json.loads((raw/(base+'_resources.json')).read_text());d['input_sha256']={};d['archived_inputs']={};d['command']=['not-the-PDE-worker']
(rp/(base+'_resources.json')).write_text(json.dumps(d,indent=2)+'\n')
original_root=a.ROOT;a.ROOT=fixture
try:
 accepted=a.analyze('packet_T2_generic',1,'fine');provenance_weakness=True
finally:a.ROOT=original_root
result=dict(status='SCOPED_LINEAR_REVIEW',exact_algebra=mathchecks,characteristic_map='verified orders0..4',upwind_stencils='exact through polynomial degree5',causal_history=causality,terminal_snapshot_count=len(records),terminal_snapshot_resources=resources,records=records,provenance_missing_hash_map_and_wrong_command_accepted=provenance_weakness,scope='linear only; no PDE rerun and no P4.5 claim')
(OUT/'checks.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ('records','terminal_snapshot_resources')},indent=2))
