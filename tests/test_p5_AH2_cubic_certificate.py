"""A finite witness needs the actual full-continuum functional, not XYZ alone."""
import copy
import json
import unittest
from pathlib import Path

from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parents[1]


class AH2CubicCertificateTests(unittest.TestCase):
    def test_actual_frozen_native_value_has_a_complete_ten_error_margin(self):
        from p5_AH2_cubic_certificate import cubic_enclosure
        ctx.prec = 384
        f2 = json.loads((ROOT/'data/raw/p5/D2_complete_coefficients_v1/certificate.json').read_text())['coefficients']['f2']
        row = next(row for row in json.loads((ROOT/'results/phase05/A_compact_core_hierarchy_v1.json').read_text())['rows'] if row['pair'] == 'AH2')
        native = row['levels']['fine']['full_complex_A3_coefficient']
        result = cubic_enclosure(f2, 0, native)
        self.assertTrue(result['cubic_defect_exceeds_ten_complete_errors'])
        self.assertTrue(arb(result['actual_cubic_defect_lower']) > arb('0.000259'))
        self.assertTrue(arb(result['native_fine_absolute_error_upper']) < arb('0.0000091'))
        center = acb(arb(f2['center_real']), arb(f2['center_imag']))*arb(7).sqrt()
        radius = arb(f2['radius_upper']).upper()*arb(7).sqrt()
        # Every edge of the physical complex disk must be charged relative
        # to the separately produced native estimate, including centering.
        n = acb(*map(arb, native))
        for direction in [acb(1), acb(-1), acb(0, 1), acb(0, -1)]:
            edge = center+direction*radius
            self.assertTrue(arb(result['native_fine_complex_error_upper']).upper() >= abs(edge-n).upper())

    def test_bad_estimate_does_not_inherit_the_original_disk_radius(self):
        from p5_AH2_cubic_certificate import cubic_enclosure
        ctx.prec = 384
        f2 = json.loads((ROOT/'data/raw/p5/D2_complete_coefficients_v1/certificate.json').read_text())['coefficients']['f2']
        result = cubic_enclosure(f2, 0, ['0', '0'])
        self.assertFalse(result['cubic_defect_exceeds_ten_complete_errors'])
        self.assertTrue(arb(result['native_fine_absolute_error_upper']) > arb('0.00027'))

    def test_wrong_registered_history_cannot_reuse_the_AH2_conversion(self):
        from p5_AH2_cubic_certificate import validate_witness
        frozen = json.loads((ROOT/'configs/p5_A_frozen_phases_v1.json').read_text())
        good = next(row for row in frozen['rows'] if row['pair'] == 'AH2')
        validate_witness(good)
        for key, value in [('pair', 'A07'), ('width', 64), ('selected_phase_index', 1)]:
            wrong = copy.deepcopy(good)
            wrong[key] = value
            with self.assertRaises(ValueError):
                validate_witness(wrong)


if __name__ == '__main__':
    unittest.main()
