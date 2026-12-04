"""Exact COMPLETE-source leading-primitive identity; not a physical PDE result."""
import hashlib,json,sys
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[4];sys.path.insert(0,str(ROOT/'src'))
from p4_incoming_source_series import compile_incoming
x,y=s.symbols('D1 D2');records=[]
for a,c in [((2,2,4),s.Rational(2,9)),((2,4,2),s.Integer(15)),((4,2,2),s.Integer(15))]:
 rows=[t for t in compile_incoming(a,4) if t['power']==0 and t['primitive']==1]
 assert all(t['radial1']==t['radial2']==0 for t in rows)
 polynomial=s.expand(sum(s.sympify(t['coefficient'])*x**t['jet1']*y**t['jet2'] for t in rows))
 local,remainder=s.div(polynomial-c*x*x*y*y,x+y,x,y)
 assert remainder==0
 assert all(z.is_Rational for z in s.Poly(local,x,y).coeffs())
 assert s.expand(polynomial-c*x*x*y*y-(x+y)*local)==0
 record=dict(angles=a,complete_leading_c1=str(polynomial),flux_coefficient=str(c),local_primitive=str(local),identity='c1=c*chi1_second*chi2_second+d_v local_primitive; P1=c*causal_flux_primitive+local_primitive',terms=[dict(jet1=j,jet2=k,coefficient=str(z)) for (j,k),z in s.Poly(local,x,y).terms()],status='EXACT_RATIONAL_IDENTITY_VERIFIED')
 records.append(record);print(json.dumps(dict(angles=a,local_terms=len(record['terms']),status=record['status'])),flush=True)
result=dict(scope='Exact leading source-primitive identity only; high-precision causal integration and its propagation still to implement',records=records,input_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [ROOT/'src/p4_incoming_source_series.py',ROOT/'data/raw/p4/characteristic_source_operators.json',Path(__file__)]})
Path(__file__).with_name('identities.json').write_text(json.dumps(result,indent=2)+'\n')
