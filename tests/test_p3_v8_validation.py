"""Regression tests for physically normalized angular/time validation."""
import unittest,importlib.util
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1]/'src/p3_v8_validation.py'
class PhysicalValidationTests(unittest.TestCase):
 def test_physical_stf_basis_norm_and_gaunt(self):
  self.assertTrue(P.exists(),'missing physical STF validation implementation')
  spec=importlib.util.spec_from_file_location('v8',P);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
  modes,Y,Et,Ep,weights=m.angular_basis(12,32)
  gram=2*((Et*weights)@Et.conj().T+(Ep*weights)@Ep.conj().T)
  self.assertLess(np.max(abs(gram-np.eye(len(modes)))),1e-10)
  a=modes.index((2,2));b=modes.index((4,4))
  self.assertAlmostEqual(float(np.real(sum(weights*Y[a]**2*Y[b].conj()))),np.sqrt(5/(14*np.pi)),places=11)
 def test_non_circular_frequency_convolution(self):
  self.assertTrue(P.exists(),'missing signed-frequency convolution')
  spec=importlib.util.spec_from_file_location('v8',P);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
  a=np.zeros(32,complex);b=a.copy();a[18]=2;b[19]=3
  c=m.frequency_product(a,b,.2)
  self.assertAlmostEqual(c[21].real,6*.2/(2*np.pi),places=14)
  self.assertEqual(np.count_nonzero(abs(c)>1e-12),1)
if __name__=='__main__':unittest.main()
