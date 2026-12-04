import copy,json,unittest
from pathlib import Path
from p4_incoming_memory_analysis import validate_resource,analyze
ROOT=Path(__file__).resolve().parents[1]
class IncomingMemoryEvidence(unittest.TestCase):
 def resource(self):return json.loads((ROOT/'data/raw/p4/incoming_memory_v1_i3_medium_resources.json').read_text())
 def test_actual_registered_attempt(self):
  x=analyze(3,'medium');self.assertTrue(x['native_moment_resolved']);self.assertFalse(x['quadratic_packet_gate_pass']);self.assertLess(x['absolute_native_error'],1e-27)
 def test_missing_source_maps_rejected(self):
  for field in ('input_sha256','archived_inputs'):
   x=self.resource();x[field]={}
   with self.assertRaises(ValueError):validate_resource(x,3,'medium')
 def test_wrong_command_or_bad_archive_rejected(self):
  x=self.resource();x['command'][3]='2'
  with self.assertRaises(ValueError):validate_resource(x,3,'medium')
  x=self.resource();key=next(iter(x['archived_inputs']));x['archived_inputs'][key]='../../unrelated'
  with self.assertRaises(ValueError):validate_resource(x,3,'medium')
if __name__=='__main__':unittest.main()
