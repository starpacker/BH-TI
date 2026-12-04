"""Comparison against complex external values; never fit a normalization."""
import unittest,importlib.util
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'src/p4_benchmark_analyze.py'
class Comparisons(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'benchmark analyzer missing')
  s=importlib.util.spec_from_file_location('p4_benchmark_analyze',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m)
 def test_duplicate_or_wrong_sector_rejected(self):
  row=dict(id='parity_eee',sector='eee',omega='.404589188766',Q_kernel_re='2',Q_kernel_im='0',Q_comparison_re='1',Q_comparison_im='0',wronskian_error='1e-10')
  contract=dict(fixed_parent_frequency=.404589188766,cases=[dict(id='parity_eee',sector='eee')])
  self.assertEqual(set(self.m.validate_benchmark_rows([row],contract)),{'parity_eee'})
  with self.assertRaises(ValueError):self.m.validate_benchmark_rows([row,row],contract)
  for name,value in [('sector','ooe'),('omega','.3'),('Q_comparison_re','2'),('wronskian_error','nan')]:
   bad=dict(row);bad[name]=value
   with self.assertRaises(ValueError):self.m.validate_benchmark_rows([bad],contract)
 def test_td_normalization_diagnostic_rejected(self):
  row=dict(omega='.2',Q_re='1',Q_im='.2',wronskian_error='1e-11')
  self.m.validate_td_rows([row],[.2])
  for name,value in [('omega','.3'),('wronskian_error','nan'),('wronskian_error','.01')]:
   bad=dict(row);bad[name]=value
   with self.assertRaises(ValueError):self.m.validate_td_rows([bad],[.2])
 def test_phase_failure_cannot_hide_in_magnitude(self):
  r=self.m.compare(1j,1+0j)
  self.assertEqual(r['magnitude_relative'],0)
  self.assertFalse(r['phase_pass'])
 def test_factor_two_cannot_pass(self):
  self.assertFalse(self.m.compare(2+.4j,1+.2j)['magnitude_pass'])
 def test_complex_close_case(self):
  self.assertTrue(self.m.compare(1.001+.201j,1+.2j)['complex_pass'])
if __name__=='__main__':unittest.main()
