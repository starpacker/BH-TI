"""Comparison against complex external values; never fit a normalization."""
import unittest,importlib.util
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'src/p4_benchmark_analyze.py'
class Comparisons(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'benchmark analyzer missing')
  s=importlib.util.spec_from_file_location('p4_benchmark_analyze',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m)
 def test_phase_failure_cannot_hide_in_magnitude(self):
  r=self.m.compare(1j,1+0j)
  self.assertEqual(r['magnitude_relative'],0)
  self.assertFalse(r['phase_pass'])
 def test_factor_two_cannot_pass(self):
  self.assertFalse(self.m.compare(2+.4j,1+.2j)['magnitude_pass'])
 def test_complex_close_case(self):
  self.assertTrue(self.m.compare(1.001+.201j,1+.2j)['complex_pass'])
if __name__=='__main__':unittest.main()
