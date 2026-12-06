import json
import unittest
from pathlib import Path
from fractions import Fraction
from flint import arb, ctx


class CoherentComplementTests(unittest.TestCase):
    def test_translated_cell_pairs_cover_the_entire_parent_interval(self):
        from p5_A07_coherent_complement import shifted_indices
        ctx.prec = 256
        step = arb.pi()/8
        for index in [-651, -17, 0, 651]:
            for sign in [-1, 1]:
                indices = shifted_indices(index, sign)
                low = (index-arb(1)/2)*step+sign*arb(16)/5
                high = (index+arb(1)/2)*step+sign*arb(16)/5
                self.assertTrue((min(indices)-arb(1)/2)*step < low)
                self.assertTrue((max(indices)+arb(1)/2)*step > high)

    def test_far_translation_retains_all_three_original_input_triples(self):
        from p5_A07_coherent_complement import far_constants
        ctx.prec = 256
        value, rows = far_constants()
        self.assertTrue(value > 0)
        self.assertTrue(value < arb('0.000001'))
        self.assertEqual([r['kind'] for r in rows], ['XXZ', 'XYZ', 'YYZ'])
        self.assertEqual([r['coherent_weight'] for r in rows], ['1/2', '1', '1/2'])
        self.assertTrue(all(Fraction(r['own_coordinate_far_start']) == Fraction(1259, 5) for r in rows))


if __name__ == '__main__':
    unittest.main()
