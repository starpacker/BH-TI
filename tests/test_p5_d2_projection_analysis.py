import unittest,tempfile,shutil
from pathlib import Path
class ProjectionAnalysisTests(unittest.TestCase):
    def test_actual_coarse_data_preserve_partial_scope(self):
        from p5_d2_projection_analysis import analyze
        from p5_campaign import ROOT
        r=analyze(ROOT/'data/raw/p5/D2_N42_projection_main_coarse_v1')
        self.assertEqual(r['actual_nodes'],576)
        self.assertFalse(r['complete_waveform_difference_certified'])
        self.assertFalse(r['scientific_gate_awarded'])
    def test_truncated_native_output_is_rejected(self):
        from p5_d2_projection_analysis import analyze
        from p5_campaign import ROOT
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'data';shutil.copytree(ROOT/'data/raw/p5/D2_N42_projection_main_coarse_v1',p)
            q=p/'worker0/output.csv';q.write_text('\n'.join(q.read_text().splitlines()[:-1])+'\n')
            with self.assertRaises(ValueError):analyze(p)
if __name__=='__main__':unittest.main()
