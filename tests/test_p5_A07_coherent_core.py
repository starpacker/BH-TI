import json
import unittest
from fractions import Fraction
from pathlib import Path

from flint import acb, arb, ctx
from p5_frequency_taylor_model import TM
from p5_packet_input_models import packet_news_model


class CoherentA07CoreTests(unittest.TestCase):
    def setUp(self):
        ctx.prec = 384
        TM.DEGREE = 6
        TM.STRIDE = 13

    def test_coherent_cell_retains_both_cross_orders_and_both_repeated_terms(self):
        from p5_A07_coherent_core import physical_cell, coherent_weight, nearest_indices
        fs, H = physical_cell(-8, 8)
        weight = coherent_weight(fs, -8, 8)
        ia, ib = nearest_indices(-8)
        ja, jb = nearest_indices(8)
        A = packet_news_model(fs[0], '.25', 64, ia)
        B = packet_news_model(fs[0], '.35', 64, ib)
        C = packet_news_model(fs[1], '.25', 64, ja)
        D = packet_news_model(fs[1], '.35', 64, jb)
        Z = packet_news_model(fs[2], '-.60', 64, 0)
        # This nonsymmetric rectangle needs XY AND YX. Equality of those
        # integrals may be used only after exchange of the whole rectangle.
        expanded = (A*C+A*D+B*C+B*D)*Z
        for x, y in [(-1, -1), (0, 0), (1, 1), ('-.4', '.7')]:
            self.assertTrue(weight.value(arb(x), arb(y)).overlaps(expanded.value(arb(x), arb(y))))
        self.assertTrue(H > 0)
        self.assertTrue((fs[0]+fs[1]+fs[2]).value(0, 0).contains(0))

    def test_exchange_weights_reproduce_half_the_entire_ordered_square(self):
        from p5_A07_coherent_core import exchange_weight
        n = 29
        full = sum((Fraction(j*j+k*k+3*j*k+4000, 2)
                    for j in range(-n, n+1) for k in range(-n, n+1)), Fraction(0))
        reduced = sum((exchange_weight(j, k)*(j*j+k*k+3*j*k+4000)
                       for j in range(-n, n+1) for k in range(j, n+1)), Fraction(0))
        self.assertEqual(full, reduced)
        self.assertEqual(exchange_weight(0, 0), Fraction(1, 2))
        with self.assertRaises(ValueError):
            exchange_weight(1, 0)

    def test_failed_outer_profile_keeps_a_positive_complete_source_bound(self):
        from p5_A07_coherent_core import global_source_cell_bound
        value = global_source_cell_bound(29, 29)
        self.assertTrue(value > 0)
        self.assertTrue(value < arb('0.000001'))

    def test_manifest_cannot_substitute_the_computational_midpoint_as_input(self):
        from p5_A07_coherent_core import validate_manifest
        root = Path(__file__).resolve().parents[1]
        manifest = json.loads((root/'data/raw/p5/A07_coherent_gauss_v1/manifest.json').read_text())
        validate_manifest(manifest)
        manifest['cases'][0]['physical_packet_carriers'] = ['.30', '.30', '-.60']
        with self.assertRaises(ValueError):
            validate_manifest(manifest)

    def test_refined_exchange_keeps_the_whole_original_square(self):
        from p5_A07_coherent_core import physical_cell, exchange_weight
        total = Fraction(0)
        count = 0
        for j in range(-29, 30):
            for k in range(j, 30):
                for su in [0, 1]:
                    for sv in [0, 1]:
                        if j == k and su > sv:
                            continue
                        total += exchange_weight(j, k, (su, sv))
                        count += 1
        self.assertEqual(count, 7021)
        self.assertEqual(total/4, Fraction(59**2, 2))
        original, H = physical_cell(0, 0)
        lows, highs = [], []
        for subcell in [(0, 0), (0, 1), (1, 1)]:
            fs, h = physical_cell(0, 0, subcell)
            self.assertTrue((2*h).overlaps(H))
            lows.extend([fs[0].value(-1, 0).real, fs[1].value(0, -1).real])
            highs.extend([fs[0].value(1, 0).real, fs[1].value(0, 1).real])
        self.assertTrue(min(lows).overlaps(original[0].value(-1, 0).real))
        self.assertTrue(max(highs).overlaps(original[0].value(1, 0).real))

    def test_refined_weight_uses_actual_half_lattice_reference_frequency(self):
        from p5_A07_coherent_core import physical_cell, coherent_weight
        from p5_certified_packet_weights import spectrum
        for tile in [(0, 0), (0, 1), (1, 1)]:
            fs, _ = physical_cell(0, 0, tile)
            weight = coherent_weight(fs, 0, 0, tile)
            u, v, w = [f.value(0, 0).real for f in fs]
            expected = ((spectrum(u, '.25', 64)+spectrum(u, '.35', 64))
                        *(spectrum(v, '.25', 64)+spectrum(v, '.35', 64))
                        *spectrum(w, '-.60', 64))
            self.assertTrue(weight.value(0, 0).real.overlaps(expected))


if __name__ == '__main__':
    unittest.main()
