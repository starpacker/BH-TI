"""Reject incomplete or physically inconsistent linear validation evidence."""
import unittest
from pathlib import Path
import importlib.util
import csv
P=Path(__file__).resolve().parents[1]/'src/p4_linear_analyze.py'
class LinearEvidence(unittest.TestCase):
 def setUp(self):
  self.assertTrue(P.exists(),'Phase4 linear evidence analyzer missing')
  s=importlib.util.spec_from_file_location('p4_linear_analyze',P)
  self.m=importlib.util.module_from_spec(s);s.loader.exec_module(self.m)
 def test_production_schema_requires_master_amplitudes(self):
  rows=[]
  for w in (.2,-.2):
   rho=(2+1j*w)/(2-1j*w)
   for p,R in [('even',rho*.8),('odd',-.8)]:
    rows.append(dict(ell='2',omega=str(w),parity=p,R_re=str(R.real),R_im=str(R.imag),transmission='.36',flux_residual='0',initial_current_residual='0',retcode='Success'))
  with self.assertRaises(ValueError):self.m.analyze_rows(rows,{'frequencies':[.2],'multipoles':[2]},require_master=True)
 def test_missing_grid_is_not_pass(self):
  with self.assertRaises(ValueError):self.m.analyze_rows([],{'frequencies':[.2],'multipoles':[2]})
 def test_forged_recorded_flux_cannot_pass(self):
  rows=[]
  for w in (.2,-.2):
   rho=(2+1j*w)/(2-1j*w)
   for p,R in [('even',rho*.8),('odd',-.8)]:
    rows.append(dict(ell='2',omega=str(w),parity=p,R_re=str(R.real),R_im=str(R.imag),transmission='.8',flux_residual='0',initial_current_residual='0',retcode='Success'))
  self.assertFalse(self.m.analyze_rows(rows,{'frequencies':[.2],'multipoles':[2]})['P4_2_numerical_thresholds_pass'])
 def test_wrong_axial_phase_detected(self):
  rows=[]
  for w in (.2,-.2):
   beta=2;rho=(beta+1j*w)/(beta-1j*w)
   for p,R in [('even',rho*.8),('odd',.8)]:
    rows.append(dict(ell='2',omega=str(w),parity=p,R_re=str(R.real),R_im=str(R.imag),transmission='.36',flux_residual='0',initial_current_residual='0',retcode='Success'))
  self.assertFalse(self.m.analyze_rows(rows,{'frequencies':[.2],'multipoles':[2]})['complex_phase_pass'])
 def test_valid_fixed_stf_phase_and_flux(self):
  rows=[]
  for w in (.2,-.2):
   rho=(2+1j*w)/(2-1j*w)
   for p,R in [('even',rho*.8),('odd',-.8)]:
    rows.append(dict(ell='2',omega=str(w),parity=p,R_re=str(R.real),R_im=str(R.imag),transmission='.36',flux_residual='0',initial_current_residual='0',retcode='Success'))
  r=self.m.analyze_rows(rows,{'frequencies':[.2],'multipoles':[2]})
  self.assertTrue(r['P4_2_numerical_thresholds_pass']);self.assertTrue(r['complex_phase_pass'])
  rows[0]['retcode']='MaxIters'
  with self.assertRaises(ValueError):self.m.analyze_rows(rows,{'frequencies':[.2],'multipoles':[2]})
if __name__=='__main__':unittest.main()
