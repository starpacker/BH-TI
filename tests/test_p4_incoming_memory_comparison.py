import unittest
import numpy as np
from p4_incoming_memory_analysis import compare_initial_fields
class CommonInitialGrid(unittest.TestCase):
 def fields(self,n):
  q=np.linspace(0,.005,n+1);return dict(q=q,Phi_re=q*q,Phi_im=-q**3,regular_Z_re=2*q+3*q*q,regular_Z_im=q**4)
 def test_same_smooth_field_has_no_artificial_interpolation_error(self):
  x=compare_initial_fields(self.fields(16),self.fields(32))
  self.assertEqual(x['common_points'],17);self.assertEqual(x['Phi_sup_difference'],0);self.assertEqual(x['regular_Z_sup_difference'],0)
 def test_mismatched_coordinates_rejected(self):
  a=self.fields(16);a['q'][2]+=1e-8
  with self.assertRaises(ValueError):compare_initial_fields(a,self.fields(32))
if __name__=='__main__':unittest.main()
