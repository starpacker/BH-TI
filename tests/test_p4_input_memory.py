"""Independent high-precision input derivative check, not GR source evolution."""
import unittest,importlib.util
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_input_memory.py'
class InputMemory(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  if P.is_file():
   spec=importlib.util.spec_from_file_location('p4_input_memory',P);cls.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(cls.m)
 def test_analytic_second_derivative_matches_independent_differentiation(self):
  self.assertTrue(P.is_file(),'high-precision compact input derivative missing')
  mp.mp.dps=80;omega=mp.mpf('.25');A=mp.mpf('1.056076002197598');w=mp.mpf(64);g=mp.sqrt(12)
  def chi(v):
   if abs(v)>=6*w:return mp.mpc(0)
   if abs(v)<=5*w:window=mp.mpf(1)
   else:
    s=6-abs(v)/w;a=mp.exp(-1/s);b=mp.exp(-1/(1-s));window=a/(a+b)
   return -A/g*mp.exp(-v*v/(2*w*w)-1j*omega*v)*window
  for v in map(mp.mpf,('0','64','352','-352')):
   expected=mp.diff(chi,v,2);actual=self.m.chi_second(v,2,omega,A,w)
   self.assertLess(abs(actual-expected),mp.mpf('1e-60')*max(abs(expected),mp.mpf('1e-80')))
 def test_compact_support_is_retained(self):
  self.assertTrue(P.is_file(),'high-precision compact input derivative missing')
  for v in (-400,-384,384,400):self.assertEqual(self.m.chi_second(mp.mpf(v),2,mp.mpf('.25'),mp.mpf(1),mp.mpf(64)),0)
if __name__=='__main__':unittest.main()
