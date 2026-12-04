"""Exact on-shell KS source regularity; no packet evolution is asserted."""
import unittest,importlib.util
from pathlib import Path
import sympy as sp
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_ks_source.py'
class KSSource(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  if P.is_file():
   spec=importlib.util.spec_from_file_location('p4_ks_source',P);cls.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(cls.m)
 def test_all_three_full_source_matrices_are_regular(self):
  self.assertTrue(P.is_file(),'exact horizon-regular full source missing')
  for angles in ((2,2,4),(2,4,2),(4,2,2)):
   x=self.m.compile_ks(angles)
   self.assertEqual(x['certificate']['regularized_r2_pole_orders'],[0,0,0,0])
   self.assertEqual(x['certificate']['status'],'EXACT_KS_SOURCE_POLE_REMOVAL')
   for t in x['operators']:
    self.assertTrue(t['coefficient'].subs(self.m.RADIAL,2).is_finite)
    self.assertGreaterEqual(min(t['parent1_order'],t['parent2_order']),-1)
    self.assertLessEqual(max(t['parent1_horizon_filter'],t['parent2_horizon_filter']),1)
 def test_on_shell_source_equals_entire_original_source(self):
  self.assertTrue(P.is_file(),'exact horizon-regular full source missing')
  from p3_v9_source import coefficients_eee,source_eee
  from p4_time_source import angular_factor
  mp.mp.dps=90;u=mp.mpc('.25','.12');v=mp.mpc('-.43','.18')
  p1,d1,p2,d2=(mp.mpc('.4','.2'),mp.mpc('-.3','.6'),mp.mpc('.7','-.1'),mp.mpc('.2','.5'))
  for angles in ((2,2,4),(2,4,2),(4,2,2)):
   x=self.m.compile_ks(angles);cf=coefficients_eee(*angles,0,0,u,v,backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
   for radius in ('1.8','2.125','3','5'):
    r=mp.mpf(radius);f=1-2/r
    z1=self.m.zeta_on_homogeneous_parent(u,angles[0],r,p1,d1)
    z2=self.m.zeta_on_homogeneous_parent(v,angles[1],r,p2,d2)
    actual=source_eee(cf,p1,d1-2j*u*p1/(r-2),p2,d2-2j*v*p2/(r-2),r)/f
    converted=self.m.evaluate_frequency(x['operators'],u,v,p1,z1,p2,z2,r)*angular_factor(angles,0,0)
    self.assertLess(abs(actual-converted),mp.mpf('1e-60')*max(1,abs(actual)))
if __name__=='__main__':unittest.main()
