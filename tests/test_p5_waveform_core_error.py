import unittest
from fractions import Fraction as F

class WaveformCoreErrorTests(unittest.TestCase):
    def test_exact_full_triangle_squared_integral(self):
        from p5_waveform_core_error import overlap_error_squared
        row=dict(u=[-1,1],v=[-1,1],error=1)
        self.assertEqual(overlap_error_squared([row]),F(16,3))

    def test_overlapping_uncertainties_are_added_before_squaring(self):
        from p5_waveform_core_error import overlap_error_squared
        row=dict(u=[-1,1],v=[-1,1],error=1)
        self.assertEqual(overlap_error_squared([row,row]),F(64,3))
        second=dict(u=[9,11],v=[-1,1],error=1)
        self.assertEqual(overlap_error_squared([row,second]),F(32,3))

    def test_unknown_or_negative_errors_are_never_silently_zero(self):
        from p5_waveform_core_error import overlap_error_squared
        for e in [None,-1]:
            with self.assertRaises(ValueError):overlap_error_squared([dict(u=[-1,1],v=[-1,1],error=e)])

if __name__=='__main__':unittest.main()

class WaveformModelLibraryTests(unittest.TestCase):
    def test_completed_model_is_selected_once_even_if_two_libraries_overlap(self):
        import tempfile,json
        from pathlib import Path
        from p5_waveform_core_error import find_actual_cell
        with tempfile.TemporaryDirectory() as td:
            libraries=[]
            for index in [0,1]:
                path=Path(td)/str(index);(path/'cells').mkdir(parents=True)
                (path/'cells/20_20.json').write_text(json.dumps(dict(status='RIGOROUS_ACTUAL_SINGLE_OUTPUT_PAIRING_CELL',index=index)))
                libraries.append(dict(directory=path,selected={(0,0)}))
            record,path,library=find_actual_cell(dict(j=0,k=0),libraries)
            self.assertEqual(record['index'],0);self.assertEqual(path.parent.parent,libraries[0]['directory'])
            libraries[0]['selected']=set()
            record,path,library=find_actual_cell(dict(j=0,k=0),libraries)
            self.assertEqual(record['index'],1)
