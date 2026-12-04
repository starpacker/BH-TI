"""Certificate-level physical conversion and provenance checks."""
import unittest,importlib.util
from pathlib import Path
from flint import acb,arb,ctx
P=Path(__file__).resolve().parents[1]/'src/p4_direct_certificate.py'
class DirectCertificate(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'direct physical residue interval conversion missing')
  s=importlib.util.spec_from_file_location('p4_direct_certificate',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m);ctx.prec=384
 def test_published_radius_covers_exact_serialized_artifact(self):
  import json
  r=json.loads((P.parents[1]/'data/raw/p4/direct_residue_certificate.json').read_text())
  B=self.m.parse_acb_ball(r['physical_B_residue'])
  actual=(B.real.rad()+B.imag.rad())/abs(B).lower()
  self.assertLessEqual(actual,arb(r['physical_B_relative_rectangle_radius_upper']))
 def test_direct_source_formula_reconstructs_master_news(self):
  I=acb('.7','-.8');Ao=acb('.4','1');dp=acb('-3','11');ai=acb('4','3');bi=acb('-.2','.5');a=acb('.25');b=acb('.55','-.09')
  B=self.m.news_residue(I,Ao,dp,ai,bi,a,b)
  g2=arb(12).sqrt();g4=arb(180).sqrt()
  measured=(-acb(0,1)*(a+b)*g4)*(Ao*I/dp)
  recovered=2*B*(-acb(0,1)*a*g2*ai)*(-acb(0,1)*b*g2*bi)
  self.assertTrue(recovered.overlaps(measured))
  with self.assertRaises(ArithmeticError):self.m.news_residue(I,Ao,acb(arb(0,1)),ai,bi,a,b)
if __name__=='__main__':unittest.main()
