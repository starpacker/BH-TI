"""Evidence requirements for the independent gravitational path."""
import unittest,importlib.util
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'src/p4_direct_analyze.py'
class DirectEvidence(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'direct path evidence audit missing')
  s=importlib.util.spec_from_file_location('p4_direct_analyze',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m)
 def test_missing_resolution_is_not_validated(self):
  with self.assertRaises(ValueError):self.m.validate_runs({})
 def test_target_identity_shortcut_rejected(self):
  import json
  rows={v:json.loads((P.parents[1]/f'data/raw/p4/direct_residue_{v}.json').read_text()) for v in ['coarse','medium','fine','boundary','regulator','rescaling']}
  self.m.validate_runs(rows)
  rows['fine']['target_identity_used']=True
  with self.assertRaises(ValueError):self.m.validate_runs(rows)
if __name__=='__main__':unittest.main()
