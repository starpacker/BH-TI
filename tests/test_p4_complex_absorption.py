"""Contour quadrature conventions; scalar fixtures are not GR evidence."""
import unittest,importlib.util,csv,copy
from pathlib import Path
import mpmath as mp
P=Path(__file__).resolve().parents[1]/'src/p4_complex_absorption.py'
class Contour(unittest.TestCase):
 def setUp(self):
  s=importlib.util.spec_from_file_location('p4_complex_absorption',P);self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m)
  mp.mp.dps=150
 def raw(self):
  root=P.parents[1]/'data/raw/p4'
  return tuple(list(csv.DictReader((root/f'complex_A_probe_{suffix}.csv').read_text().splitlines())) for suffix in ('channels','tails'))
 def test_actual_frozen_probe_geometry(self):
  rows,tails=self.raw();self.m.validate_raw_geometry('probe',rows,tails)
 def test_shifted_contour_is_rejected(self):
  rows,tails=self.raw()
  for r in rows:r['s_re']=mp.nstr(mp.mpf(r['s_re'])+mp.mpf('1e-20'),100)
  with self.assertRaisesRegex(ValueError,'frozen'):self.m.validate_raw_geometry('probe',rows,tails)
 def test_missing_or_duplicate_tail_order_is_rejected(self):
  rows,tails=self.raw()
  for altered in (tails[:-1],tails+[copy.deepcopy(tails[0])]):
   with self.assertRaisesRegex(ValueError,'tail'):self.m.validate_raw_geometry('probe',rows,altered)
 def test_wrong_signed_phase_is_rejected(self):
  rows,tails=self.raw();tails[0]['tau_re']='0.1'
  with self.assertRaisesRegex(ValueError,'phase'):self.m.validate_raw_geometry('probe',rows,tails)
 def test_nonfinite_raw_values_are_rejected(self):
  for name in ('coefficient_re','weight_im'):
   rows,tails=self.raw();tails[0][name]='NaN'
   with self.assertRaisesRegex(ValueError,'nonfinite'):self.m.validate_raw_geometry('probe',rows,tails)
  rows,tails=self.raw();rows[0]['Wronskian_error']='NaN'
  with self.assertRaisesRegex(ValueError,'nonfinite'):self.m.validate_raw_geometry('probe',rows,tails)
 def test_bad_wronskian_is_rejected(self):
  rows,tails=self.raw();rows[0]['Wronskian_error']='1000'
  with self.assertRaisesRegex(ValueError,'Wronskian'):self.m.validate_raw_geometry('probe',rows,tails)
 def test_source_provenance_is_checked(self):
  text=(P.parents[1]/'data/raw/p4/complex_A_probe_metadata.txt').read_text()
  self.m.validate_metadata('probe',text)
  for bad in (text.replace('source_sha256=f3e87','source_sha256=00000'),text.replace('both_feedbacks=true','both_feedbacks=false'),text.replace('R = 40','R = 400'),text.replace('horN = 260','horN = 261')):
   with self.assertRaises(ValueError):self.m.validate_metadata('probe',bad)
 def test_registered_fine_point_control_geometry(self):
  root=P.parents[1]/'data/raw/p4'
  rows=[r for r in csv.DictReader((root/'complex_A_fine_channels.csv').read_text().splitlines()) if r['node']=='0']
  tails=[r for r in csv.DictReader((root/'complex_A_fine_tails.csv').read_text().splitlines()) if r['node']=='0']
  # Geometry fixtures only; these copies do not claim a regulator/scaling run.
  for label in ('regulator','rescaling'):self.m.validate_raw_geometry(label,rows,tails)
 def test_control_intent_metadata_is_mandatory(self):
  text=(P.parents[1]/'data/raw/p4/complex_A_fine_metadata.txt').read_text().replace('nodes=64','nodes=1',1)
  for label,flags in (('regulator','cfree_c1m2=1 homogeneous_scale_case=unit parent_exchange=false'),('rescaling','cfree_c1m2=0 homogeneous_scale_case=arbitrary_v1 parent_exchange=false'),('exchange','cfree_c1m2=0 homogeneous_scale_case=unit parent_exchange=true')):
   scales='(1.3 + 0.2im, -0.7 + 0.4im, 0.8 - 0.3im)' if label=='rescaling' else '(1.0 + 0.0im, 1.0 + 0.0im, 1.0 + 0.0im)'
   self.m.validate_metadata(label,text+'\n'+flags+'\nhomogeneous_scales='+scales+'\n')
   with self.assertRaises(ValueError):self.m.validate_metadata(label,text)
 def test_homogeneous_scale_numbers_are_authenticated(self):
  text=(P.parents[1]/'data/raw/p4/complex_A_rescaling_metadata.txt').read_text()
  self.m.validate_metadata('rescaling',text)
  import re
  for replacement in ('(1.0 + 0.0im, 1.0 + 0.0im, 1.0 + 0.0im)','(NaN + 0im, 1 + 0im, 1 + 0im)'):
   bad=re.sub(r'homogeneous_scales=\([^\n]+\)',lambda m:'homogeneous_scales='+replacement,text)
   with self.assertRaisesRegex(ValueError,'scale'):self.m.validate_metadata('rescaling',bad)
 def test_oriented_complete_kernel_residue(self):
  self.assertTrue(P.exists(),'complete cyclic contour extraction missing')
  s=importlib.util.spec_from_file_location('p4_complex_absorption',P);m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
  mp.mp.dps=100;center=mp.mpc('.809','-.094');rho=mp.mpf('5e-25');r=mp.mpc(2,-3)
  values=[]
  for j in range(16):
   phase=mp.exp(2j*mp.pi*j/16);z=center+rho*phase
   values.append(r/(z-center-mp.mpf('.1')*rho)+2+z)
  self.assertLess(abs(m.contour_residue(values,rho)-r),2*abs(r)*mp.mpf('1e-16'))
if __name__=='__main__':unittest.main()
