"""Validate exact finite-polynomial residual and causal transport bounds."""
import unittest,importlib.util
from pathlib import Path
from flint import acb,arb,ctx
P=Path(__file__).resolve().parents[1]/'src/p4_overlap_tail.py'
class TailSubtraction(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'controlled complex overlap tail missing')
  s=importlib.util.spec_from_file_location('p4_overlap_tail',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m);ctx.prec=384
 def test_residual_equals_direct_ode_substitution(self):
  r=acb(3,80);w=1/r;z=acb('.55917837753223914','-.09416396098892325')
  for ell,sign in [(2,-1),(4,1)]:
   coeff=self.m.polynomial_coefficients(z,ell,10,sign)
   residual=self.m.residual_coefficients(z,ell,coeff,sign)
   L=arb((ell-1)*(ell+2))/2
   poly=sum((c*w**k for k,c in enumerate(coeff)),acb(0))
   dr=sum((-k*c*w**(k+1) for k,c in enumerate(coeff) if k),acb(0))
   drr=sum((k*(k+1)*c*w**(k+2) for k,c in enumerate(coeff) if k),acb(0))
   U=2*L**2*(2*L+3)/(3*(L*r+3)**2)+2*L/(3*r*r)+2/r**3
   direct=(1-2/r)*drr+(2/r**2+sign*2*acb(0,1)*z)*dr-U*poly
   via=sum((c*w**k for k,c in enumerate(residual)),acb(0))/(L+3*w)**2
   self.assertTrue(direct.overlaps(via))
   self.assertTrue(abs(direct-via)<arb('1e-90'))
 def test_published_radius_covers_exact_serialized_artifact(self):
  import json
  r=json.loads((P.parents[1]/'data/raw/p4/overlap_tail_refined.json').read_text())
  B=self.m.parse_acb_ball(r['full_overlap'])
  actual=(B.real.rad()+B.imag.rad())/abs(B).lower()
  self.assertLessEqual(actual,arb(r['full_relative_rectangle_radius_upper']))
 def test_serialized_overlap_preserves_radius(self):
  z=acb(arb('1.23456789123456789','1e-12'),arb('-.3456789123456789','2e-12'))
  text=self.m.serialize_ball(z)
  reparsed=self.m.parse_acb_ball(text)
  self.assertTrue(reparsed.contains(z))
  self.assertLess(reparsed.real.rad()+reparsed.imag.rad(),(z.real.rad()+z.imag.rad())*arb('1.001'))
 def test_damped_transport_bound(self):
  # Exact scalar e(t)=.1 exp(-2t)+.7(exp(-t)-exp(-2t));
  # total forcing integral=.7 and initial=.1, so integral e=.4.
  bound=self.m.damped_transport_l1(arb('.1'),arb('.7'),arb(2))
  self.assertTrue(bound>=arb('.4'))
  with self.assertRaises(ValueError):self.m.damped_transport_l1(1,1,arb(0))
if __name__=='__main__':unittest.main()
