"""Exact exterior coefficients from the full published time-source inventory.

No source term is truncated: coefficients of S/(f*q^2), q=1/r, are
converted as exact rational functions. This is not a physical PDE run.
"""
from pathlib import Path
import json,hashlib
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=ROOT/'data/raw/p4/time_radial_source_operators.json';d=json.loads(p.read_text())
 vendor=ROOT/'external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl'
 if hashlib.sha256(vendor.read_bytes()).hexdigest()!=d['source_sha256']:raise ValueError('complete source provenance changed')
 compiler=ROOT/'src/p4_time_radial_source.py'
 if hashlib.sha256(compiler.read_bytes()).hexdigest()!=d['compiler_sha256']:raise ValueError('complete time-source compiler changed')
 r=s.Symbol('r');q=s.Symbol('q');records=[]
 for record in d['records']:
  operators=[]
  for op in record['operators']:
   c=s.sympify(op['coefficient'],locals={'r':r});num,den=s.fraction(s.cancel(c))
   n=s.Poly(num,r);m=s.Poly(den,r);decay=m.degree()-n.degree()
   if decay<2:raise ValueError('individual operator needs exact regrouping before regular evaluation')
   def reversed_polynomial(poly):
    degree=poly.degree();return sum(coeff*q**(degree-power[0]) for power,coeff in poly.terms())
   converted=s.cancel(q**(decay-2)*reversed_polynomial(n)/(reversed_polynomial(m)*(1-2*q)))
   if s.cancel(converted-c.subs(r,1/q)/((1-2*q)*q*q))!=0:raise ValueError('full-source coordinate identity failed')
   limit=converted.subs(q,0)
   if not limit.is_finite:raise ValueError('full-source scri coefficient is not finite')
   operators.append(dict(op,coefficient=str(converted),rational_variable='q',r_decay_power=int(decay),scri_value=str(limit)))
  records.append(dict(angles=record['angles'],operators=operators,complete_operator_count=len(operators),minimum_decay_power=min(op['r_decay_power'] for op in operators)))
 result=dict(status='EXACT_COMPLETE_EXTERIOR_SOURCE_COEFFICIENTS_NOT_PDE_VALIDATION',source_sha256=d['source_sha256'],inventory_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),original_compiler_sha256=d['compiler_sha256'],conversion_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records,physical_radial_basis='psi_fixed_t=-q^2*W-Phi_u/f; every original time/soft operator retained',initial_primitive_requirement='actual retarded constants on the initial outgoing null slice; never reset nonzero past history')
 (ROOT/'data/raw/p4/characteristic_source_operators.json').write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps(dict(status=result['status'],inventory=[dict(angles=r['angles'],count=r['complete_operator_count'],minimum_decay=r['minimum_decay_power']) for r in records]),indent=2))
if __name__=='__main__':main()
