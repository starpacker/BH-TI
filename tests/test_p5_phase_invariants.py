"""Exact input-only non-symmetry certificate; not GR waveform evidence."""
import unittest
from p5_phase_invariants import certify
class InvariantCertificateTest(unittest.TestCase):
    def test_registered_two_phase_family_is_separated_by_true_invariants(self):
        r=certify()
        self.assertEqual(r['status'],'CERTIFIED_REGISTERED_INPUT_PHASE_INVARIANTS')
        self.assertTrue(r['normalization_bracket_proved'])
        self.assertTrue(r['cosine_matrix_strict_diagonal_dominance'])
        self.assertTrue(r['sine_matrix_strict_diagonal_dominance'])
        self.assertFalse(r['equal_A3_curve_proved'])
        self.assertFalse(r['outgoing_GR_waveform_difference_proved'])
