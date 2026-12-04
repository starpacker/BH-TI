import copy,tempfile,unittest
from pathlib import Path
from p4_incoming_memory_jobs import contract,validate_contract,plan
class IncomingMemoryAdmission(unittest.TestCase):
 def test_preregistered_profiles_and_pair(self):
  x=contract();self.assertEqual(len(x['profiles']),9);self.assertEqual(x['profiles']['order6']['initial_order'],6)
  with tempfile.TemporaryDirectory() as d:
   p=plan(3,'medium',Path(d)/'attempt')
   self.assertEqual(p['pair']['case'],'packet_T2_generic');self.assertEqual(p['pair']['reference_slot'],'3');self.assertEqual(p['profile']['bits'],256)
 def test_existing_partial_evidence_is_never_overwritten(self):
  with tempfile.TemporaryDirectory() as d:
   prefix=Path(d)/'attempt';partial=Path(str(prefix)+'_initial.csv');partial.write_text('preserve')
   with self.assertRaises(FileExistsError):plan(3,'medium',prefix)
   self.assertEqual(partial.read_text(),'preserve')
 def test_unregistered_parameters_and_contract_changes_rejected(self):
  with tempfile.TemporaryDirectory() as d:
   for index,label in [(0,'fine'),(7,'fine'),(3,'held_out_0.23')]:
    with self.assertRaises(ValueError):plan(index,label,Path(d)/'attempt')
  changed=copy.deepcopy(contract());changed['profiles']['medium']['bits']=64
  with self.assertRaises(ValueError):validate_contract(changed)
if __name__=='__main__':unittest.main()
