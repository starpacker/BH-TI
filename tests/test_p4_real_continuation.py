"""Analytic continuation tools; mathematical fixtures are not GR experiments."""
import unittest,importlib.util
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_real_continuation.py'
class AnalyticContinuation(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'bounded real-data continuation implementation missing')
  s=importlib.util.spec_from_file_location('p4_real_continuation',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m);mp.mp.dps=90
 def test_missing_real_cyclic_data_rejected(self):
  with self.assertRaises(ValueError):self.m.validate_real_rows([],[])
 def test_outside_frozen_interval_rejected(self):
  import csv
  root=P.parents[1]
  rows=list(csv.DictReader((root/'data/raw/p4/real_kernel_R4000.csv').read_text().splitlines()))
  rows[0]['s']='.799999999'
  with self.assertRaises(ValueError):self.m.validate_real_rows(rows,[])
 def test_invalid_noise_bounds_cannot_form_negative_disk(self):
  for errors in [[-1],[],[mp.nan]]:
   with self.assertRaises(ValueError):self.m.noisy_disk([mp.mpc(0)],[mp.mpc(0)],errors,mp.mpc('.2'),1)
 def test_rectangle_map_stays_inside_disk(self):
  for x,y in [('.81','-.0475'),('.809','0'),('.809','-.094'),('.781','-.11')]:
   self.assertLess(abs(self.m.rect_to_disk(mp.mpc(x,y))),1)
  self.assertLess(abs(mp.im(self.m.rect_to_disk(mp.mpc('.81','-.0475')))),mp.mpf('1e-75'))
 def test_zero_samples_have_exact_blaschke_radius(self):
  nodes=[mp.mpc('-.3'),mp.mpc('0'),mp.mpc('.4')];target=mp.mpc('.2','.1')
  r=self.m.schur_disk(nodes,[0,0,0],target,3)
  expected=3*mp.fprod(abs(self.m.blaschke(target,z)) for z in nodes)
  self.assertLess(abs(r['radius']-expected),mp.mpf('1e-75'))
  self.assertLess(abs(r['center']),mp.mpf('1e-75'))
 def test_boundary_extremal_constant_is_supported(self):
  nodes=[mp.mpc('-.3'),mp.mpc('0'),mp.mpc('.4')]
  result=self.m.schur_disk(nodes,[2,2,2],mp.mpc('.2','.1'),2)
  self.assertEqual(result['center'],2);self.assertEqual(result['radius'],0)
  with self.assertRaises(ValueError):self.m.schur_disk(nodes,[2,0,2],mp.mpc('.2','.1'),2)
 def test_known_bounded_function_is_contained(self):
  nodes=[mp.mpc('-.3'),mp.mpc('0'),mp.mpc('.4')];t=mp.mpc('.2','.1')
  fn=lambda z:(mp.mpf('.2')+mp.mpf('.1')*z)/(1+mp.mpf('.05')*z)
  r=self.m.schur_disk(nodes,[fn(z) for z in nodes],t,1)
  self.assertLess(abs(fn(t)-r['center']),r['radius'])
  with self.assertRaises(ValueError):self.m.schur_disk(nodes,[2,0,0],t,1)
if __name__=='__main__':unittest.main()
