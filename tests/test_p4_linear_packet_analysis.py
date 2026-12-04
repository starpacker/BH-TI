"""Numerical news differentiation and carrier analysis guards; not GR benchmark."""
import unittest,importlib.util
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parents[1]/'src/p4_linear_packet_analysis.py'
class PacketAnalysis(unittest.TestCase):
 @classmethod
 def setUpClass(cls):
  if P.is_file():
   spec=importlib.util.spec_from_file_location('p4_linear_packet_analysis',P);cls.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(cls.m)
 def test_physical_news_derivative_on_irregular_last_step(self):
  self.assertTrue(P.is_file(),'independent PDE output analysis missing')
  x=np.r_[np.arange(0,2,.01),1.997];y=(1+2j)*x**4+.3*x**2
  dy=self.m.time_derivative(x,y)
  np.testing.assert_allclose(dy,4*(1+2j)*x**3+.6*x,rtol=1e-11,atol=1e-10)
 def test_nonfinite_or_duplicate_time_is_rejected(self):
  self.assertTrue(P.is_file(),'independent PDE output analysis missing')
  for x,y in ((np.array([0,1,1,2,3,4.]),np.ones(6)),(np.arange(6.),np.array([0,1,2,np.nan,4,5]))):
   with self.assertRaises(ValueError):self.m.time_derivative(x,y)
 def test_complete_source_map_and_registered_command_are_required(self):
  import json
  from unittest.mock import patch
  root=P.parents[1];path=root/'data/raw/p4/linear_packet_packet_T2_generic_slot1_fine_resources.json'
  original=Path.read_text;resource=json.loads(original(path))
  bads=[dict(resource,input_sha256={},archived_inputs={}),dict(resource,command=['not-the-PDE-worker'])]
  for bad in bads:
   def read_modified(p,*args,**kwargs):
    return json.dumps(bad) if p==path else original(p,*args,**kwargs)
   with self.subTest(bad=bad['command'],empty_map=not bad['input_sha256']):
    with patch.object(Path,'read_text',new=read_modified):
     with self.assertRaisesRegex(ValueError,'provenance|command'):self.m.analyze('packet_T2_generic',1,'fine')
 def test_physical_width_and_g_metadata_are_authenticated(self):
  from unittest.mock import patch
  path=P.parents[1]/'data/raw/p4/linear_packet_packet_T2_generic_slot1_fine_metadata.txt'
  original=Path.read_text;text=original(path)
  for bad in (text.replace('width=64.0','width=65.0'),text.replace('g=3.4641016151377544','g=4.0')):
   def read_modified(p,*args,**kwargs):return bad if p==path else original(p,*args,**kwargs)
   with self.subTest(metadata=bad.splitlines()[1]):
    with patch.object(Path,'read_text',new=read_modified):
     with self.assertRaisesRegex(ValueError,'physical input'):self.m.analyze('packet_T2_generic',1,'fine')
if __name__=='__main__':unittest.main()
