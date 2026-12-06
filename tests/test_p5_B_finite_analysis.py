import shutil,tempfile,unittest
from pathlib import Path
from p5_campaign import ROOT

class BFiniteAnalysisTests(unittest.TestCase):
    def test_actual_complete_source_case_remains_unresolved_with_unknown_total_error(self):
        from p5_B_finite_analysis import analyze_case
        p=ROOT/'data/raw/p5/B_finite_coarse_v1/cases/a0.21_w64_n00'
        row=analyze_case(p)
        self.assertEqual(row['nodes'],576);self.assertIsNone(row['total_absolute_measurement_error'])
        self.assertFalse(row['pointwise_K_certified']);self.assertFalse(row['scientific_gate_awarded'])
        self.assertEqual(len(row['physical_cyclic_core_Gamma']),3)

    def test_truncated_native_output_is_rejected_even_if_completion_marker_survives(self):
        from p5_B_finite_analysis import analyze_case
        source=ROOT/'data/raw/p5/B_finite_coarse_v1/cases/a0.21_w64_n00'
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            for name in ['claim.json','input_sha256.json','grid.csv','profile.csv','data_nodes.csv','data_complete.txt']:shutil.copyfile(source/name,p/name)
            q=p/'data_nodes.csv';q.write_text('\n'.join(q.read_text().splitlines()[:-1])+'\n')
            with self.assertRaises(ValueError):analyze_case(p)

if __name__=='__main__':unittest.main()
