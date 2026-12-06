"""Exact incoming soft-memory audit of every complete EEE source ordering.

This derives a required static log subtraction, not a physical null response
or an information-loss result. No nonlinear held-out residue is evaluated.
"""
from pathlib import Path
import hashlib,json
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=ROOT/'data/raw/p4/characteristic_source_operators.json';d=json.loads(p.read_text())
 u,v,z,flux=s.symbols('u v z F');records=[]
 for row in d['records']:
  numerator=s.S.Zero
  for op in row['operators']:
   if op['output_primitive']!=1:continue
   n=op['parent1_order']+1+op['basis1'];m=op['parent2_order']+1+op['basis2']
   assert min(n,m)>=0
   numerator+=s.sympify(op['scri_value'])*(-s.I*u)**n*(-s.I*v)**m
  numerator=s.expand(numerator);remainder=s.expand(numerator.subs(v,-u))
  c=s.expand(remainder).coeff(u,4);assert c.is_real and c!=0 and s.expand(remainder-c*u**4)==0
  quotient,rem=s.div(numerator-c*u*u*v*v,u+v,u,v);assert rem==0
  ell=row['angles'][2];L=ell*(ell+1);F=flux*(s.legendre(ell,1-z)-1)/L
  a={0:s.S.Zero,1:-flux/2}
  for n in range(2,ell+1):a[n]=(s.Rational(n-1,2)-s.Rational(L,2*n))*a[n-1]/n
  assert s.expand(F-sum(a[n]*z**n for n in range(1,ell+1)))==0
  assert s.simplify(F.subs(z,2))==0
  assert s.simplify(s.diff(F,z).subs(z,2)-flux/2)==0
  A=s.simplify(-4*s.diff(F,z).subs(z,2));assert A==-2*flux
  records.append(dict(angles=row['angles'],incoming_primitive_DC_remainder=str(remainder),flux_coefficient=str(c),local_numerator_quotient=str(quotient),late_S2='angular_factor*flux_coefficient*integral chi1_second*chi2_second dv',leading_particular_polynomial=str(s.expand(F)),Phi_initial_scri_leading='0 for the complete even-ell leading hierarchy',static_W_log_coefficient_in_finite_initial_hierarchy=str(A),required_minimum_leading_order=ell))
 out=dict(status='EXACT_SOURCE_MEMORY_AND_FINITE_INITIAL_HIERARCHY_LOG',source_sha256=d['source_sha256'],input_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),records=records,scope='Known input/source-driven memory and exact finite initial-series logarithm; no uniform full-GR corner/remainder certification, no independent free response or information-loss theorem',coordinate='v=u+2r+4log(r/2-1); q=1/r; M=1')
 (ROOT/'data/raw/p4/initial_soft_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
