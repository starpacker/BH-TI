"""Independent direct-path conventions and physical normalization, not GR benchmarks."""
import unittest,importlib.util
from pathlib import Path
import cmath,math
P=Path(__file__).resolve().parents[1]/'src/p4_direct_residue.py'
class DirectResidue(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'independent direct gravitational residue path missing')
  s=importlib.util.spec_from_file_location('p4_direct_residue',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m)
 def test_unit_physical_news_conversion_from_green_pole(self):
  a=.25;b=.55-.09j;s=a+b;I=.7-.8j;Ao=.3-.8j;dp=-3+11j;aa=4+3j;ab=-.3+.5j
  got=self.m.physical_residue(I,Ao,dp,aa,ab,a,b)
  g2=math.sqrt(12);g4=math.sqrt(180)
  J1=-1j*a*g2*aa;J2=-1j*b*g2*ab
  master_res=Ao*I/dp
  measured_news_res=-1j*s*g4*master_res
  self.assertAlmostEqual(abs(2*got*J1*J2-measured_news_res),0,places=13)
 def test_actual_horizon_initial_data_accepts_complex_scaling(self):
  import mpmath as mp
  mp.mp.dps=60;z=mp.mpc('.55','-.09');scale=mp.mpc('1.3','.2')
  h=self.m.Horizon(z,2,1e-12,scale=scale)
  base=self.m.horizon_coefficients(z,2,64);r=mp.mpf('2.01')
  expected=sum(c*(r-2)**k for k,c in enumerate(base))*scale
  self.assertLess(abs(h(r)[0]-expected),mp.mpf('1e-50'))
 def test_horizon_and_jost_coefficients_satisfy_exact_equation(self):
  import mpmath as mp
  mp.mp.dps=60;z=mp.mpc('.55','-.09');c=self.m.horizon_coefficients(z,2,48)
  y=mp.mpf('.01');r=2+y;f=1-2/r
  n=sum(v*y**k for k,v in enumerate(c));nr=sum(k*v*y**(k-1) for k,v in enumerate(c) if k)
  nrr=sum(k*(k-1)*v*y**(k-2) for k,v in enumerate(c) if k>1)
  err=f*nrr+(2/r**2-2j*z)*nr-self.m.potential_u(r,2)*n
  self.assertLess(abs(err),mp.mpf('1e-45'))
  self.assertAlmostEqual(float(self.m.potential_u(3.,2)),110/243)
if __name__=='__main__':unittest.main()
