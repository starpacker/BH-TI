import unittest
from pathlib import Path
from p5_absorption_jobs import build_plan
ROOT=Path(__file__).resolve().parents[1];REG='129dd04e8d224dac4bb8b8831b17540f6f5eeb02'
class AbsorptionRegistrationTests(unittest.TestCase):
    def test_flux_matched_news_modes_and_heldout_dispatch(self):
        p=build_plan(ROOT,REG,'AH2','EEE','fine')
        self.assertEqual(p['pair']['role'],'held_out')
        self.assertEqual([m[1:3] for m in p['modes']],[[2,2],[2,2],[4,-4]])
        from decimal import Decimal
        self.assertEqual(sum(Decimal(m[3]) for m in p['modes']),0)
        self.assertEqual(p['spec']['radius'],4000)
    def test_analytic_zero_cannot_be_dispatched_as_numeric_source(self):
        with self.assertRaises(ValueError):build_plan(ROOT,REG,'A07','BBB','coarse')
        with self.assertRaises(ValueError):build_plan(ROOT,REG,'unknown','EEE','coarse')
        with self.assertRaises(ValueError):build_plan(ROOT,REG,'A07','EEE','unregistered')
