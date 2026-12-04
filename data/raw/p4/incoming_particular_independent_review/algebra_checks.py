"""Read-only exact/compiler/probe audit for the finite initial hierarchy."""
from pathlib import Path
from collections import defaultdict
import csv,json,hashlib,io
import sympy as s
from p4_incoming_source_series import compile_incoming,descriptors
from p4_time_source import angular_factor
root=Path.cwd();out=root/'data/raw/p4/incoming_particular_independent_review';q,v,u,M,qR=s.symbols('q v u M qR',positive=True)
# Descriptor independently compared against fixed-t differentiation of a finite incoming series.
for order in (-1,0,1,2,3,4):
 J=s.symbols('J0:20'); degree=3
 expected=0
 # Independent derivative formula: sum q^n chi_n^(order+2)/f - sum n q^(n+1) chi_n^(order+1).
 # Encode formal chi jets as independent symbols and compare every coefficient.
 sym=lambda n,k:s.Symbol(f'F{n}d{k}')
 exact=sum(q**n*sym(n,order+2)/(1-2*q) for n in range(4))-sum(n*q**(n+1)*sym(n,order+1) for n in range(1,4))
 actual=sum(c*q**p*sym(n,k) for n,k,p,c in descriptors(1,order,degree))
 assert s.expand(s.series(exact,q,0,4).removeO()-actual)==0
# Exact leading and scri derivative formulas, independently differentiated.
for ell in (2,4):
 x=q*(u+4*(s.log(1-2*q)-s.log(2)-s.log(q)))
 F=M*(s.legendre(ell,1-(2+x))-1)/(ell*(ell+1));A=-2*M
 W=s.diff(F,q);Z=s.simplify(W-A*s.log(q/qR))
 expected=M/s.Integer(2)*(u-4*s.log(2)-4)+A*s.log(qR)
 assert s.simplify(s.limit(Z,q,0,dir='+')-expected)==0
 for n in range(1,5):
  for k in range(n):
   z=2+x;term=q**(n-k)*z**k
   zp=u+4*(s.log(1-2*q)-s.log(2))-4/(1-2*q)-4*s.log(q)
   expr=(n-k)*q**(n-k-1)*z**k+(0 if k==0 else q**(n-k)*k*z**(k-1)*zp)
   assert s.simplify(s.expand_log(s.diff(term,q)-expr,force=True))==0
# Recompile and reproduce the exact rational, ordered inventory bytes; source hash remains pinned.
manifest=json.loads((root/'data/raw/p4/incoming_initial_source_terms_manifest_order4.json').read_text());inventories=[]
for rec in manifest['records']:
 angles=tuple(rec['angles']);rows=compile_incoming(angles,4)
 fields=['power','primitive','radial1','jet1','radial2','jet2','numerator','denominator']
 b=io.StringIO();b.write(f'# BH_TI_INCOMING_INITIAL_SOURCE,4,{angles[0]},{angles[1]},{angles[2]},{manifest["source_sha256"]}\n');w=csv.DictWriter(b,fieldnames=fields,lineterminator='\n');w.writeheader()
 for term in rows:
  n,d=s.fraction(s.sympify(term['coefficient']));w.writerow({**{k:term[k] for k in fields[:6]},'numerator':str(n),'denominator':str(d)})
 data=b.getvalue().encode();assert data==(root/rec['file']).read_bytes();assert hashlib.sha256(data).hexdigest()==rec['sha256']
 inventories.append(dict(angles=angles,terms=len(rows),sha256=rec['sha256']))
# Saved probe values independently recomputed from serialized complex moments and references.
import mpmath as mp
mp.mp.dps=100
probes=[]
for row in csv.DictReader((root/'data/raw/p4/incoming_particular_probe.csv').open()):
 m=mp.mpc(float(row['memory_re']),float(row['memory_im']));ref=mp.mpf(row['reference_memory']);err=abs(m-ref)
 # Julia's output decimal corresponds to rounded Float64; tolerate the final decimal serialization uncertainty.
 assert abs(err-mp.mpf(row['absolute_memory_error']))<mp.mpf('1e-30')
 assert abs(mp.mpc(row['log_A_re'],row['log_A_im'])+2*m)<mp.mpf('1e-26')
 probes.append(dict(case=row['case'],slot=int(row['reference_slot']),step=float(row['step']),absolute_memory_error=mp.nstr(err,30),relative_memory_error=mp.nstr(err/abs(ref),30),initial_constraint=float(row['initial_constraint_N1600'])))
inputs=list(csv.DictReader((root/'data/raw/p4/incoming_particular_probe_inputs.csv').open()))
for row in inputs:
 angle=(int(row['left_ell']),int(row['right_ell']),int(row['ell_output']));ms=(2,2) if angle==(2,2,4) else (2,-4)
 assert abs(float(angular_factor(angle,*ms))-float(row['angular_factor']))<1e-15
 assert hashlib.sha256((root/row['inventory']).read_bytes()).hexdigest()==row['inventory_sha256']
result=dict(status='EXACT_FINITE_INITIAL_REVIEW_CHECKS_PASS',descriptors='exact fixed-t derivative expansion throughq3',field='analytic leading and lower-term derivatives; finite regular-W limit verified',inventories=inventories,probe_count=len(probes),probe_records=probes,limitations='Source inventory/compiler replay is not a new Einstein-source derivation; coefficient canonicalization is not an interval field-error bound; tiny source moments remain unresolved.')
(out/'checks.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
files=['src/jl/p4_incoming_particular.jl','src/jl/p4_incoming_initial_source.jl','src/jl/p4_incoming_particular_probe.jl','src/p4_incoming_initial_inventory.py','src/p4_incoming_source_series.py','theory/phase4/INITIAL_MEMORY_LOG.md','data/raw/p4/incoming_particular_probe.csv','data/raw/p4/incoming_particular_probe_inputs.csv']
(out/'reviewed_inputs.json').write_text(json.dumps({f:hashlib.sha256((root/f).read_bytes()).hexdigest() for f in files},indent=2)+'\n')
