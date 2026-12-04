"""Independent damped-ray checks of analytic exterior moments."""
import unittest,importlib.util
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_tail_moments.py'
class Moments(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'complex scattering tail moment implementation missing')
  s=importlib.util.spec_from_file_location('p4_tail_moments',P);self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m);mp.mp.dps=65
 def test_physical_signed_branches_match_damped_ray(self):
  for tau in [mp.mpc('.7','-.1'),mp.mpc('-.7','.1'),mp.mpc('.5'),mp.mpc('-.5')]:
   R=mp.mpf(12);n=4;d=mp.exp(mp.sign(mp.re(tau))*1j*mp.pi/4)
   f=lambda t:d*mp.exp(1j*tau*(R+d*t))*(R+d*t)**(-n+2j*tau)*mp.power(2,-2j*tau)
   reference=mp.quad(f,[0,20,mp.inf]);got=self.m.tail_moment(tau,n,R)
   self.assertLess(abs(got-reference),mp.mpf('1e-50'))
 def test_zero_total_phase_is_not_discarded(self):
  self.assertEqual(self.m.tail_moment(mp.mpc(0),3,mp.mpf(12)),mp.mpf(12)**(-2)/2)
if __name__=='__main__':unittest.main()
