"""The stronger bound must retain physical soft news and original evidence."""
import copy
import json
import unittest
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx


class WeightedSoftBoundTests(unittest.TestCase):
    def test_physical_partition_constants_cover_both_fixed_potentials(self):
        from p5_soft_weighted_bound import weighted_radial_bound, verify_constants
        ctx.prec = 256
        result = verify_constants()
        self.assertTrue(result['all_fixed_potential_constants_verified'])
        self.assertFalse(result['inverse_response_prior_added'])
        # Independent worst-case partition estimate, including both allowed tails.
        for ell, C in [(2, 17), (4, 29)]:
            L = ell*(ell+1)
            for k in [arb(1)/64, arb(1)/10000, arb(1)/10**30]:
                partition = k*(arb(16)/L+C*(arb(12)/L).sqrt()+64*C*k/L)
                bound = weighted_radial_bound(ell, k)
                self.assertTrue(bound >= partition.upper())
                self.assertTrue(bound <= 32*k)
        for ell, k in [(2, 0), (2, -1), (2, '0.02'), (3, '0.001')]:
            with self.assertRaises(ValueError):
                weighted_radial_bound(ell, k)

    def test_complete_actual_parent_constants_transfer_without_a_logarithm(self):
        from p5_soft_weighted_bound import transfer_complete_source_bound
        ctx.prec = 256
        root = Path(__file__).resolve().parents[1]
        for name in ['main', 'V1b', 'V2']:
            old = json.loads((root/f'data/raw/p5/D2_N42_soft_source_{name}_v1/certificate.json').read_text())
            result = transfer_complete_source_bound(old)
            fraction = Fraction(old['soft_radius'])
            d = arb(fraction.numerator)/fraction.denominator
            M = (arb(old['K1']).upper()+d*arb(old['K0']).upper())/18
            expected = M*(2*d/arb.pi()).sqrt()
            # Serialized Arb endpoints enclose a dyadic upper bound; use
            # the enclosing upper endpoint rather than uncertain-ball order.
            self.assertTrue(arb(result['single_B_physical_real_pair_soft_L2_upper']).upper() >= expected.upper())
            self.assertTrue(arb(result['single_B_physical_real_pair_soft_L2_upper']) < arb(old['single_B_physical_real_pair_soft_L2_upper'])/100)
            self.assertFalse(result['scientific_gate_awarded'])
            self.assertEqual(result['parent_frequencies_omitted'], 0)

    def test_transfer_rejects_wrong_proof_scope_and_nonsoft_domain(self):
        from p5_soft_weighted_bound import transfer_complete_source_bound
        root = Path(__file__).resolve().parents[1]
        old = json.loads((root/'data/raw/p5/D2_N42_soft_source_main_v1/certificate.json').read_text())
        for key, value in [('status', 'EMPIRICAL'), ('soft_radius', '1/10'), ('ells', [2, 4, 3])]:
            wrong = copy.deepcopy(old)
            wrong[key] = value
            with self.assertRaises(ValueError):
                transfer_complete_source_bound(wrong)


if __name__ == '__main__':
    unittest.main()
