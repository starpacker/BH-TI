"""Fail-closed provenance of new matched linear PDE outputs, not physics gate."""
import unittest,importlib.util,json,copy
from pathlib import Path
P=Path(__file__).resolve().parents[1]/'src/p4_matched_packet_analysis.py'
class MatchedAdmission(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  if P.is_file():
   spec=importlib.util.spec_from_file_location('p4_matched_packet_analysis',P);cls.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(cls.m)
 def resource(self):
  return json.loads((P.parents[1]/'data/raw/p4/matched_packet_packet_T2_generic_slot3_coarse_resources.json').read_text())
 def test_actual_registered_resource_is_admitted(self):
  self.assertTrue(P.is_file(),'matched physical-data analysis missing')
  self.m.validate_resource(self.resource(),'packet_T2_generic',3,'coarse')
 def test_empty_source_map_is_rejected(self):
  self.assertTrue(P.is_file(),'matched physical-data analysis missing')
  r=self.resource();r['input_sha256']={};r['archived_inputs']={}
  with self.assertRaisesRegex(ValueError,'provenance'):self.m.validate_resource(r,'packet_T2_generic',3,'coarse')
 def test_wrong_command_is_rejected(self):
  self.assertTrue(P.is_file(),'matched physical-data analysis missing')
  r=self.resource();r['command']=['not-the-worker']
  with self.assertRaisesRegex(ValueError,'command'):self.m.validate_resource(r,'packet_T2_generic',3,'coarse')
if __name__=='__main__':unittest.main()
