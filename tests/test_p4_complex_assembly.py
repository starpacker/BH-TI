"""Assembly preserves actual channels and rejects incomplete chunk evidence."""
import unittest,importlib.util,csv
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'src/p4_complex_assembly.py'
class Assembly(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.is_file(),'validated contour assembly missing')
  spec=importlib.util.spec_from_file_location('p4_complex_assembly',P);self.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(self.m)
  root=P.parents[1]/'data/raw/p4'
  self.rows=list(csv.DictReader((root/'complex_A_coarse_channels.csv').read_text().splitlines()))
  self.tails=list(csv.DictReader((root/'complex_A_coarse_tails.csv').read_text().splitlines()))
 def parts(self):
  return [[r for r in self.rows if int(r['node'])<8],[r for r in self.rows if int(r['node'])>=8]],[[r for r in self.tails if int(r['node'])<8],[r for r in self.tails if int(r['node'])>=8]]
 def test_disjoint_actual_chunks_reproduce_complete_inventory(self):
  rows,tails=self.parts();rr,tt=self.m.merge_records('coarse',rows,tails)
  self.assertEqual(rr,self.rows);self.assertEqual(tt,self.tails)
 def test_duplicate_chunk_is_rejected(self):
  rows,tails=self.parts()
  with self.assertRaises(ValueError):self.m.merge_records('coarse',rows+[rows[0]],tails+[tails[0]])
 def test_partial_chunk_is_rejected(self):
  rows,tails=self.parts()
  with self.assertRaises(ValueError):self.m.merge_records('coarse',rows[:-1],tails[:-1])
if __name__=='__main__':unittest.main()
