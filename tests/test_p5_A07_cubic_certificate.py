import json
import copy
import tempfile
import unittest
from pathlib import Path
from flint import acb, arb, ctx


class A07CubicCertificateTests(unittest.TestCase):
    def test_native_center_requires_actual_frozen_phase_files_and_raw_replay(self):
        import p5_A07_cubic_certificate as cert
        self.assertTrue(callable(getattr(cert, 'verified_native_fine', None)),
                        'native fine center is not authenticated against its raw execution')
        root = Path(__file__).resolve().parents[1]
        path = root/'results/phase05/A_compact_core_hierarchy_v1.json'
        hierarchy = json.loads(path.read_text())
        value, lineage = cert.verified_native_fine(path)
        self.assertTrue(value.real > arb('.00014003'))
        self.assertTrue(value.real < arb('.00014004'))
        self.assertEqual(len(lineage), 36)
        with tempfile.TemporaryDirectory() as temp:
            changed = Path(temp)/'hierarchy.json'
            for defect in ['phase', 'native_file', 'native_value', 'missing_cyclic_run']:
                bad = copy.deepcopy(hierarchy)
                row = next(r for r in bad['rows'] if r['pair'] == 'A07')
                if defect == 'phase':
                    bad['phase_freeze_sha256'] = '0'*64
                elif defect == 'native_file':
                    row['lineage'][-1]['sha256']['data_nodes.csv'] = '0'*64
                elif defect == 'native_value':
                    row['levels']['fine']['full_complex_A3_coefficient'][0] = '1'
                else:
                    row['lineage'].pop()
                changed.write_text(json.dumps(bad))
                with self.subTest(defect=defect), self.assertRaises(ValueError):
                    cert.verified_native_fine(changed)

    def test_actual_saved_source_channels_replay_the_coherent_pilot(self):
        from p5_A07_cubic_certificate import replay_cyclic_cell
        ctx.prec = 384
        root = Path(__file__).resolve().parents[1]
        cell, = (root/'data/raw/p5/A07_coherent_complex_pilot_v1/cells').glob('*.json')
        actual = json.loads(cell.read_text())
        row = json.loads((root/'data/raw/p5/A07_coherent_norm_pilot_v1/certificate.json').read_text())
        values = replay_cyclic_cell(actual, row)
        self.assertEqual(len(values), 3)
        self.assertTrue(sum(values, acb(0)).overlaps(acb(arb(actual['real']), arb(actual['imag']))))

    def test_absolute_channel_errors_are_charged_before_cancellation(self):
        from p5_A07_cubic_certificate import combine_cyclic_enclosures
        ctx.prec = 256
        values = [acb(arb(10, '.001')), acb(arb('-10.00001', '.002')), acb(arb('.00002', '.003'))]
        result = combine_cyclic_enclosures(values, arb('.004'), acb('.00001'))
        self.assertTrue(arb(result['full_complex_disk_radius_upper']) >= arb('.009999'))
        self.assertFalse(result['cubic_defect_exceeds_ten_complete_errors'])
        self.assertEqual(len(result['per_cyclic_complex_error_upper']), 3)


if __name__ == '__main__':
    unittest.main()
