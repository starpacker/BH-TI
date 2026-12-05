"""Exact potential/constant checks for the real-frequency radial envelope.

ODE/energy/Volterra proof is in REAL_FREQUENCY_RADIAL_ENVELOPE.md.
This is not a full spectral-tail or numerical PDE certificate.
"""
from pathlib import Path
import sympy as s,json,hashlib,argparse
from fractions import Fraction as F

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--out',required=True,type=Path);a=parser.parse_args();a.out.mkdir(parents=True,exist_ok=False)
 root=Path(__file__).resolve().parents[4];r,y=s.symbols('r y');records=[]
 def positive_on_exterior(expr):
  n,d=s.fraction(s.cancel(expr));nc=s.Poly(n.subs(r,y+2),y).all_coeffs();dc=s.Poly(d.subs(r,y+2),y).all_coeffs()
  assert all(c>=0 for c in nc+dc) and nc[-1]>0 and dc[-1]>0
  return dict(numerator_shifted=list(map(str,nc)),denominator_shifted=list(map(str,dc)))
 for ell,C in [(2,17),(4,29)]:
  L=ell*(ell+1);lam=s.Rational((ell-1)*(ell+2),2)
  U=2*lam**2*(2*lam+3)/(3*(lam*r+3)**2)+2*lam/(3*r**2)+2/r**3;V=(1-2/r)*U
  Vpublished=(r-2)*(72+(ell**2+ell-2)*r*(36+(ell-1)*(ell+2)*r*(6+ell*(ell+1)*r)))/(r**4*(6+(ell**2+ell-2)*r)**2)
  assert s.cancel(V-Vpublished)==0
  upper=positive_on_exterior(L/r**2-U);lower=positive_on_exterior(U-L/(2*r**2))
  decreasing=positive_on_exterior(-s.diff(U,r));derivative=positive_on_exterior(3*U/r+s.diff(U,r))
  n,d=s.fraction(s.cancel(s.diff(V,r)));coeff=s.Poly(n.subs(r,y+2),y).all_coeffs();signs=[s.sign(c) for c in coeff if c]
  changes=sum(a!=b for a,b in zip(signs,signs[1:]));assert changes==1 and n.subs(r,3)>0 and n.subs(r,4)<0
  assert all(c>0 for c in s.Poly(d.subs(r,y+2),y).all_coeffs())
  UH=s.factor(U.subs(r,2));near=UH*(39+9*L)/4;far=s.Rational(3,2)*L+6*UH;assert near>far
  assert (C-3)**2>32*L and C>3
  if ell==2:assert 4*L<27 and C>12
  else:assert L<27 and C>22
  assert sum(F(4)**j/F(s.factorial(j)) for j in range(5))>32
  records.append(dict(ell=ell,L=L,unit_incident_amplitude_bound=C,U=str(s.factor(U)),U_horizon=str(UH),
   upper_inequality=upper,lower_inequality=lower,U_decreasing=decreasing,U_derivative_inequality=derivative,
   V_derivative_shifted=list(map(str,coeff)),descartes_sign_changes=changes,V_derivative_numerator_at3=str(n.subs(r,3)),V_derivative_numerator_at4=str(n.subs(r,4)),
   zeta_constant=str(near),zeta_frequency_coefficient=str(9*UH),far_constant=str(far)))
 names=['external/BlackHoleNonlinearities.jl/jl/HomogeneousSolutions.jl','src/jl/p4_ks_evolution.jl']
 result=dict(status='EXACT_REAL_FREQUENCY_RADIAL_ENVELOPE_ALGEBRA',scope='ell2/4, r>=2, real nonzero frequency, unit incident homogeneous master; not complex continuation, unknown response-class norm, full packet tail or numerical PDE error.',records=records,inputs_sha256={n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names},reproducer_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 with (a.out/'certificate.json').open('x') as f:json.dump(result,f,indent=2)
 print(json.dumps(dict(status=result['status'],records=[{k:v for k,v in a.items() if k in ['ell','unit_incident_amplitude_bound','U_horizon','zeta_constant','zeta_frequency_coefficient']} for a in records]),indent=2))
if __name__=='__main__':main()
