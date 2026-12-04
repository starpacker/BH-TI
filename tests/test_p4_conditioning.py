"""Wronskian coefficient extraction; free basis is algebra only, not GR evidence."""
import unittest
from pathlib import Path
import importlib.util
from flint import acb,arb,ctx
P=Path(__file__).resolve().parents[1]/'src/p4_conditioning.py'
class Extraction(unittest.TestCase):
 def test_coefficients_from_independent_basis(self):
  self.assertTrue(P.exists(),'direct conditioning extraction missing')
  s=importlib.util.spec_from_file_location('p4_conditioning',P);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
  ctx.prec=256;z=acb('.8','.09');x=acb(2);ai=acb('1.3','.2');ao=acb('-.4','.7')
  e=(2*acb(0,1)*z*x).exp();H=[ai+ao*e,2*acb(0,1)*z*ao*e]
  a,b,W=m.scattering_coefficients(z,x,H,[acb(1),acb(0)],[acb(1),acb(0)])
  self.assertTrue(a.contains(ai));self.assertTrue(b.contains(ao));self.assertTrue(W.contains(2*acb(0,1)*z))
if __name__=='__main__':unittest.main()
