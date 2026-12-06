import csv
import unittest
import tempfile
from pathlib import Path
import numpy as np


class FiniteA2AnalysisTests(unittest.TestCase):
    def actual_fixture(self):
        root = Path(__file__).resolve().parents[1]
        path, = (root/'data/raw/p5/A/A07/EEE/fine').glob('*/data_linear.csv')
        actual = list(csv.DictReader(path.open()))
        grid = []
        rows = []
        for index in range(3):
            pair = [row for row in actual if int(row['mode']) == index+1]
            template = pair[0]
            weight = [.1, .2, .3][index]
            grid.append(dict(index=index, ell=int(template['ell']), omega=abs(float(template['omega'])), spectral_weight=weight))
            for row in pair:
                rows.append(dict(index=index, ell=int(row['ell']), omega=abs(float(row['omega'])),
                    spectral_weight=weight, parity={'E': 'even', 'B': 'odd'}[row['parity']],
                    T=row['T'], flux_residual=row['flux_balance_abs'], retcode='Success'))
        return grid, rows

    def test_replays_actual_independent_parity_probabilities_with_physical_measure(self):
        from p5_finite_A2_analysis import reduce_rows
        grid, rows = self.actual_fixture()
        result = reduce_rows(grid, rows)
        for parity, key in [('even', 'A2_core_E'), ('odd', 'A2_core_B')]:
            expected = sum(float(row['spectral_weight'])*float(row['T']) for row in rows if row['parity'] == parity)/(32*np.pi**2)
            self.assertAlmostEqual(result[key], expected, places=17)
        self.assertTrue(result['pointwise_original_P4_2_tolerance_met'])
        self.assertFalse(result['rigorous_total_error_certificate'])

    def test_missing_parity_and_changed_frequency_fail_closed(self):
        from p5_finite_A2_analysis import reduce_rows
        grid, rows = self.actual_fixture()
        with self.assertRaises(ValueError):
            reduce_rows(grid, rows[:-1])
        rows[0]['omega'] += .001
        with self.assertRaises(ValueError):
            reduce_rows(grid, rows)

    def test_actual_error_budget_charges_both_registered_resolution_differences(self):
        from p5_finite_A2_analysis import analyze
        root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as directory:
            result = analyze(root/'data/raw/p5/A_finite_A2_v1', Path(directory)/'replay.json')
        for case in result['cases']:
            for parity in ['E', 'B']:
                key = 'A2_core_'+parity
                coarse_medium = abs(case['levels']['coarse'][key]-case['levels']['medium'][key])
                medium_fine = abs(case['levels']['medium'][key]-case['levels']['fine'][key])
                components = case['absolute_error_ledger'][parity]['components']
                self.assertIn('coarse_medium', components)
                self.assertEqual(components['coarse_medium'], coarse_medium)
                self.assertEqual(components['medium_fine'], medium_fine)
                self.assertGreaterEqual(case['absolute_error_ledger'][parity]['positive_empirical_sum'],
                                        coarse_medium+medium_fine)


if __name__ == '__main__':
    unittest.main()
