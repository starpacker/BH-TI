import unittest
import mpmath as mp
from p4_residue_error_ledger import propagate_kernel_error,validate_independence,build

class ResidueErrorLedgerTests(unittest.TestCase):
    def test_opposing_channel_errors_are_charged_before_contour_and_division(self):
        # Equal opposite channel perturbations would disappear in summed K.
        rho=mp.mpf('5e-25');errors=[mp.mpf('1e23'),mp.mpf('1e23'),mp.mpf(0)]
        self.assertAlmostEqual(float(propagate_kernel_error(errors,rho,mp.mpf('.2'))),.5)
        for bad in ([-1,1,1],[mp.inf,1,1],[1,1]):
            with self.assertRaises(ValueError):propagate_kernel_error(bad,rho,mp.mpf('.2'))
        with self.assertRaises(ValueError):propagate_kernel_error([1,1,1],rho,0)

    def test_a_direct_residue_or_target_identity_cannot_construct_K(self):
        valid={'target_identity_used_to_build_K':False,'direct_gravitational_residue_input':False}
        validate_independence(valid)
        for key in valid:
            with self.assertRaises(ValueError):validate_independence({**valid,key:True})
        with self.assertRaises(ValueError):validate_independence({})

    def test_actual_complete_contours_and_independent_references_remain_distinct(self):
        result=build()
        self.assertFalse(result['PathA_interval_certified'])
        self.assertTrue(result['finest_two_numerical_pass'])
        self.assertTrue(result['A_B_combined_error_consistency'])
        self.assertEqual(len(result['per_channel_kernel_error_components']),3)
        self.assertEqual(len(result['feedback_numerical_residue_moduli']),2)
        self.assertGreater(mp.mpf(result['estimated_A_residue_uncertainty']),0)
        self.assertFalse(result['overall_Phase4_gate_awarded'])

if __name__=='__main__':unittest.main()
