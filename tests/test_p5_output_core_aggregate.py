import shutil,tempfile,unittest
from pathlib import Path
from p5_campaign import ROOT

class OutputCoreAggregateTests(unittest.TestCase):
    def test_actual355_cells_certify_only_the_declared_core(self):
        from p5_output_core_aggregate import aggregate_core
        r=aggregate_core(ROOT/'data/raw/p5/D2_N42_B_core_norms_v1/selection_manifest.json',ROOT/'data/raw/p5/D2_N42_B_core_complex_v1')
        self.assertTrue(r['native_core_error_certified']);self.assertEqual(r['computed_cells'],355)
        self.assertFalse(r['whole_physical_waveform_error_certified']);self.assertFalse(r['scientific_gate_awarded'])

    def test_terminal_progress_cannot_replace_missing_actual_cells(self):
        from p5_output_core_aggregate import aggregate_core
        source=ROOT/'data/raw/p5/D2_N42_B_core_complex_v1'
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);(p/'cells').mkdir()
            for name in ['claim.json','progress.json']:shutil.copyfile(source/name,p/name)
            with self.assertRaises(ValueError):aggregate_core(ROOT/'data/raw/p5/D2_N42_B_core_norms_v1/selection_manifest.json',p)

if __name__=='__main__':unittest.main()
