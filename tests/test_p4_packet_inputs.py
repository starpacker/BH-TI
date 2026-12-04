"""Physical compact input/primitive checks; no evolved waveform is synthesized."""
import unittest,importlib.util
from pathlib import Path
import numpy as np
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_packet_inputs.py'
class PacketInputs(unittest.TestCase):
 def module(self):
  self.assertTrue(P.is_file(),'registered physical input builder missing')
  spec=importlib.util.spec_from_file_location('p4_packet_inputs',P);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
 def test_analytic_derivatives_and_compact_support(self):
  m=self.module();mp.mp.dps=70;w=mp.mpf(64);omega=mp.mpf('.25')
  def base(v):
   s=6-abs(v)/w
   cutoff=1 if s>=1 else 0 if s<=0 else mp.exp(-1/s)/(mp.exp(-1/s)+mp.exp(-1/(1-s)))
   return mp.exp(-v*v/(2*w*w)-1j*omega*v)*cutoff
  for v in (0,128,352,377.6):
   actual=m.base_derivatives(v,.25,64,6)
   for k in range(7):
    expected=complex(mp.diff(base,mp.mpf(str(v)),k))
    self.assertLess(abs(actual[k]-expected),1e-10*abs(expected)+1e-18)
  self.assertTrue(np.all(m.base_derivatives(np.array([-400.,-384.,384.,400.]),.25,64,6)==0))
 def test_unit_news_energy_and_exact_zero_dc(self):
  m=self.module();p=m.Packet(2,.25)
  x,w=np.polynomial.legendre.leggauss(1024);v=384*x
  energy=2*384*np.sum(w*np.abs(p.news(v))**2)
  dc=384*np.sum(w*p.news(v))
  self.assertAlmostEqual(energy,1.,places=10)
  self.assertLess(abs(dc),1e-11)
  self.assertEqual(p.news_spectrum(np.array([0.]),1024)[0],0)
 def test_signed_reality_and_independent_news_primitive(self):
  m=self.module();positive=m.Packet(4,.6);negative=m.Packet(4,-.6)
  v=np.array([-350.,-15.,0.,18.,351.])
  np.testing.assert_allclose(negative.news(v),positive.news(v).conjugate(),rtol=1e-13,atol=1e-16)
  np.testing.assert_allclose(positive.news(v),positive.g*positive.chi_derivatives(v,2)[...,2],rtol=1e-13,atol=1e-16)
if __name__=='__main__':unittest.main()
