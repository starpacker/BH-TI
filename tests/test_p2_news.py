"""Physical normalization examples, independent of GR solver numerics."""
import importlib.util
from pathlib import Path
import unittest
import numpy as np
P=Path(__file__).resolve().parents[1]/'src/p2_analyze.py'
class NewsTest(unittest.TestCase):
 def test_exchange_and_stf_map(self):
  self.assertTrue(P.exists(),'physical normalization module missing')
  spec=importlib.util.spec_from_file_location('p2_analyze',P)
  m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
  a,b=0.25,0.35; q=0.4+0.2j
  # two distinct incoming unit strain tones: n_i=-i*w_i*sqrt(2).
  n1=-1j*a*np.sqrt(2);n2=-1j*b*np.sqrt(2)
  measured=-1j*(a+b)*np.sqrt(2)*q
  self.assertAlmostEqual(abs(2*m.news_b(q,a,b)*n1*n2-measured),0,places=14)
  self.assertAlmostEqual(abs(m.news_b(q.conjugate(),-a,-b)-m.news_b(q,a,b).conjugate()),0,places=14)
 def test_incomplete_evidence_rejected(self):
  spec=importlib.util.spec_from_file_location('p2_analyze',P)
  m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
  self.assertTrue(hasattr(m,'validate_runs'),'missing evidence validator')
  with self.assertRaises(ValueError):m.validate_runs({})
if __name__=='__main__':unittest.main()
