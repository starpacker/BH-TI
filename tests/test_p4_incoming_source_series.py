"""Incoming initial-series compiler vs COMPLETE original Einstein evaluator."""
import unittest,importlib.util
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_incoming_source_series.py'
class IncomingSeries(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  if P.is_file():
   spec=importlib.util.spec_from_file_location('p4_incoming_source_series',P);cls.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(cls.m)
 def test_no_extra_past_primitive_or_negative_chi_jet_is_introduced(self):
  self.assertTrue(P.is_file(),'complete incoming source series missing')
  for angles in ((2,2,4),(2,4,2),(4,2,2)):
   rows=self.m.compile_incoming(angles,4)
   self.assertTrue(rows)
   self.assertTrue(all(0<=r['power']<=3 and 0<=r['jet1']<=6 and 0<=r['jet2']<=6 and r['primitive'] in (0,1) for r in rows))
 def test_compiled_symbol_matches_full_source_through_registered_order(self):
  self.assertTrue(P.is_file(),'complete incoming source series missing')
  from p3_v9_source import coefficients_eee,source_eee
  from p4_time_source import angular_factor
  mp.mp.dps=90;u=mp.mpc('.25','.125');v=mp.mpc('-.5','.25')
  for angles in ((2,2,4),(2,4,2),(4,2,2)):
   rows=self.m.compile_incoming(angles,4)
   cf=coefficients_eee(*angles,0,0,u,v,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j));errors=[]
   for R in (4000,8000):
    r=mp.mpf(R);q=1/r;f=1-2*q
    def parent(z,ell):
     a=self.m.incoming_frequency_coefficients(z,ell,3)
     pol=sum(a[n]*q**n for n in range(4))
     return -1j*z*pol,(-1j*z)**2*pol/f-sum(n*(-1j*z)*a[n]*q**(n+1) for n in range(1,4))
    p1,d1=parent(u,angles[0]);p2,d2=parent(v,angles[1])
    actual=source_eee(cf,p1,d1,p2,d2,r)/(f*q*q)
    approx=self.m.evaluate_symbol(rows,u,v,angles,q)*angular_factor(angles,0,0)
    errors.append(abs(actual-approx))
    self.assertLess(abs(actual-approx),mp.mpf('1e-8')*max(1,abs(actual)))
   self.assertGreater(errors[0]/errors[1],12)
if __name__=='__main__':unittest.main()
