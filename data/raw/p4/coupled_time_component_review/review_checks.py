"""One-pass exact source/constraint/chart/dependency checks; no author writes."""
from pathlib import Path
import json,csv,re,hashlib
import sympy as s
import mpmath as mp
from p4_ks_source import zeta_on_homogeneous_parent
from p3_v9_source import coefficients_eee,source_eee
from p4_time_source import angular_factor
from p4_coupled_packet_jobs import INPUTS
root=Path.cwd();out=root/'data/raw/p4/coupled_time_component_review'
r=s.symbols('r',positive=True);phi,Y,Yr,F,Z,U,UH=s.symbols('phi Y Yr F Z U UH');f=1-2/r;beta=2/r;c=(r-2)/(r+2)
G=(1+c)*Yr-(r+4)/(2*(r+2))*Y+((U-UH)/f+U/(1+beta))*phi
Yt=-c*Yr-U*phi/(1+beta)-2*Y/(r*(r+2))
constraint=f*Z+Y+2*UH*F
assert s.factor(f*(G/2-Z/4)+Yt+2*UH*(phi-F)/4+constraint/4)==0
# First-order reduction constraint is independent of that damped auxiliary identity.
X,Xr,pi,D=s.symbols('X Xr pi D');cp=s.diff(c,r);forcing=s.symbols('forcing')
Dt=(Xr+c*Yr-cp*D)/(1+c)
Pir=(Xr+c*Yr+cp*(Y-pi))/(1+c)
assert s.factor((Dt-Pir).subs({D:(X-Y)/(1+c),pi:(X+c*Y)/(1+c)}))==0
# Read every full rational coefficient and reconstruct the already authenticated exact inventories.
manifest=json.loads((root/'data/raw/p4/complete_time_source_manifest.json').read_text());records=[];inventories={}
for rec in manifest['records']:
 path=root/rec['file'];assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256']
 lines=path.read_text().splitlines();rows=list(csv.DictReader(lines[1:]));assert len(rows)==rec['operator_count']
 domain=rec['domain'];angles=tuple(rec['angles']);variable=s.Symbol('r' if domain=='KS' else 'q')
 original=json.loads((root/('data/raw/p4/ks_source_operators.json' if domain=='KS' else 'data/raw/p4/characteristic_source_operators.json')).read_text())
 orig=next(a for a in original['records'] if tuple(a['certificate']['angles'] if domain=='KS' else a['angles'])==angles)['operators']
 for row,op in zip(rows,orig):
  poly=lambda text:sum(s.Rational(coef)*variable**(len(text.split(';'))-j-1) for j,coef in enumerate(text.split(';')))
  expr=poly(row['numerator'])/poly(row['denominator'])
  assert s.cancel(expr-s.sympify(op['coefficient'],locals={str(variable):variable}))==0
  for key,new in [('basis1','basis1'),('basis2','basis2'),('parent1_order','parent1_order'),('parent2_order','parent2_order'),('primitive','output_primitive')]:assert int(row[key])==op[new]
  assert int(row['horizon1'])==op.get('parent1_horizon_filter',0) and int(row['horizon2'])==op.get('parent2_horizon_filter',0)
  row['expr']=expr
 inventories[domain,angles]=rows;records.append(dict(domain=domain,angles=angles,operators=len(rows)))
# Independent same-point, same-parent total-source joins and original generated evaluator.
mp.mp.dps=85;freqs=[(mp.mpc('.25','.12'),mp.mpc('-.43','.18')),(mp.mpc('.25'),mp.mpc('.35')),(mp.mpc('-.6'),mp.mpc('.35'))]
join=[]
for angles in ((2,2,4),(2,4,2),(4,2,2)):
 for u,v in freqs:
  R=mp.mpf(200);q=1/R;f0=1-2/R;alpha=angular_factor(angles,0,0)
  chi1,d1,chi2,d2=[mp.mpc(*z) for z in [('.4','.2'),('-.3','.6'),('.7','-.1'),('.2','.5')]]
  z1=zeta_on_homogeneous_parent(u,angles[0],R,chi1,d1);z2=zeta_on_homogeneous_parent(v,angles[1],R,chi2,d2)
  psi1=d1-2j*u*chi1/(R-2);psi2=d2-2j*v*chi2/(R-2)
  def evaluate(domain,coordinate,left,right):
   var=s.Symbol('r' if domain=='KS' else 'q');total=mp.mpc(0)
   for t in inventories[domain,angles]:
    coefficient=mp.mpf(str(s.N(t['expr'].subs(var,s.Rational(str(coordinate))),100)))
    total+=alpha*coefficient*(-1j*u)**(int(t['parent1_order'])+1)*(-1j*v)**(int(t['parent2_order'])+1)*(-1j*(u+v))**(-int(t['primitive']))*left[int(t['basis1'])]*right[int(t['basis2'])]/((1-4j*u)**int(t['horizon1'])*(1-4j*v)**int(t['horizon2']))
   return total
  K=evaluate('KS',R,(chi1,z1),(chi2,z2));E=evaluate('EXTERIOR',q,(chi1,psi1),(chi2,psi2))
  cf=coefficients_eee(*angles,0,0,u,v,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
  actual=source_eee(cf,-1j*u*chi1,-1j*u*psi1,-1j*v*chi2,-1j*v*psi2,R)/f0
  error=max(abs(K-actual),abs(q*q*E-actual));assert error<mp.mpf('1e-65')*max(1,abs(actual))
  join.append(dict(angles=angles,u=str(u),v=str(v),absolute_error=mp.nstr(error,30)))
# All transitive Julia includes are explicitly archived scientific dependencies.
seen=set()
def walk(path):
 path=path.resolve()
 if path in seen:return
 seen.add(path)
 for name in re.findall(r'include\("([^"]+\.jl)"\)',path.read_text()):walk(path.parent/name)
walk(root/'src/jl/p4_coupled_packet_run.jl')
assert all(str(p.relative_to(root)) in INPUTS for p in seen)
# Recorded live claims are read-only snapshots, not terminal-success evidence.
claims=[]
for path in sorted((root/'data/raw/p4').glob('coupled_packet_*_claim.json')):
 claim=json.loads(path.read_text());assert set(claim['input_sha256'])==set(INPUTS)
 for name,digest in claim['input_sha256'].items():assert hashlib.sha256(Path(claim['archived_inputs'][name]).read_bytes()).hexdigest()==digest
 claims.append(dict(file=str(path.relative_to(root)),source_files=len(claim['input_sha256']),scope=claim['scope']))
summary=dict(status='SCOPED_COUPLED_SOURCE_CONSTRAINT_CHART_AND_ARCHIVE_CHECKS_PASS',rational_inventories=records,total_source_joins=join,auxiliary_constraint='C_t=-C/4 exactly for source-free parent KS equations',first_order_reduction='dT(Phi_r-D)=0 in continuum; distinct diagnostic needed for discretization error',transitive_julia_files=len(seen),claim_snapshots=claims,scope='Candidate component only; no physical gate or new PDE production run')
(out/'checks.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
files=['src/jl/p4_complete_time_source.jl','src/jl/p4_coupled_time_evolution.jl','src/jl/p4_coupled_initial_data.jl','src/jl/p4_coupled_packet_run.jl','src/p4_complete_time_source_inventory.py','src/p4_coupled_packet_jobs.py','src/p4_coupled_packet_analysis.py','configs/p4_coupled_packet_profiles.csv','theory/phase4/COUPLED_PACKET_PREREGISTRATION.md','theory/phase4/TD_PACKET_CONTRACTION_NORMALIZATION.md']
(out/'reviewed_inputs.json').write_text(json.dumps({p:hashlib.sha256((root/p).read_bytes()).hexdigest() for p in files},indent=2)+'\n')
