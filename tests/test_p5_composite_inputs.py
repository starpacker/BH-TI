"""Registered D1 second width uses its own physically normalized history."""
import unittest
import yaml
from p5_campaign import ROOT
import p5_composite_pde_jobs as jobs


class CompositeInputsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = yaml.safe_load((ROOT/'configs/p5_preregister.yaml').read_text())
        cls.selected = dict(pair='A07', width=64, selected_phase_index=0)

    def test_second_registered_width_is_used_in_all_physical_components(self):
        self.assertTrue(callable(getattr(jobs, 'physical_components', None)),
                        'the launcher cannot yet construct the registered second width')
        original = jobs.physical_components(self.config, self.selected)
        second = jobs.physical_components(self.config, self.selected, width=96)
        self.assertEqual([p['width'] for p in original], [64, 64, 64])
        self.assertEqual([p['width'] for p in second], [96, 96, 96])
        self.assertEqual([p['omega'] for p in second], [.25, .35, -.60])
        self.assertEqual([p['ell'] for p in second], [2, 2, 4])
        self.assertTrue(all(p['A'] > 0 for p in second))
        self.assertTrue(all(a['A'] != b['A'] for a, b in zip(original, second)))
        self.assertEqual(self.selected['width'], 64)

    def test_unregistered_width_or_phase_cannot_change_the_registered_history(self):
        self.assertTrue(callable(getattr(jobs, 'physical_components', None)))
        for width in [63, 65, 128, 96.5]:
            with self.subTest(width=width), self.assertRaises(ValueError):
                jobs.physical_components(self.config, self.selected, width=width)
        with self.assertRaises(ValueError):
            jobs.physical_components(self.config, dict(self.selected, pair='AH2'), width=96)
        with self.assertRaises(ValueError):
            jobs.physical_components(self.config, dict(self.selected, selected_phase_index=1), width=96)
