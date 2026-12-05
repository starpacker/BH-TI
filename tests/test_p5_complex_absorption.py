"""Geometry rejection uses real archived GR rows, not synthetic physical evidence."""
import csv,copy,json,unittest
from pathlib import Path
import mpmath as mp
import yaml
from p5_campaign import complex_spec
from p5_complex_absorption import validate_geometry
ROOT=Path(__file__).resolve().parents[1]
class GeometryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec=complex_spec(yaml.safe_load((ROOT/'configs/p5_preregister.yaml').read_text()),'coarse')
        cls.rows=[r for r in csv.DictReader((ROOT/'data/raw/p4/complex_A_coarse_channels.csv').read_text().splitlines()) if r['node']=='0']
        cls.tails=[r for r in csv.DictReader((ROOT/'data/raw/p4/complex_A_coarse_tails.csv').read_text().splitlines()) if r['node']=='0']
    def test_actual_anchor_geometry_accepts_only_actual_a(self):
        with mp.workdps(150):
            validate_geometry('0.25',self.spec,0,1,self.rows,self.tails)
            with self.assertRaises(ValueError):validate_geometry('0.23',self.spec,0,1,self.rows,self.tails)
    def test_missing_feedback_and_missing_tail_fail_closed(self):
        with mp.workdps(150):
            with self.assertRaises(ValueError):validate_geometry('0.25',self.spec,0,1,self.rows[:-1],self.tails)
            with self.assertRaises(ValueError):validate_geometry('0.25',self.spec,0,1,self.rows,self.tails[:-1])
    def test_moved_contour_and_unsigned_feedback_rejected(self):
        with mp.workdps(150):
            rows=copy.deepcopy(self.rows);rows[0]['s_re']=str(mp.mpf(rows[0]['s_re'])+mp.mpf('1e-24'))
            with self.assertRaises(ValueError):validate_geometry('0.25',self.spec,0,1,rows,self.tails)
            rows=copy.deepcopy(self.rows);rows[0]['v_re']=str(-mp.mpf(rows[0]['v_re']))
            with self.assertRaises(ValueError):validate_geometry('0.25',self.spec,0,1,rows,self.tails)
    def test_duplicate_node_not_convergence_evidence(self):
        with mp.workdps(150):
            with self.assertRaises(ValueError):validate_geometry('0.25',self.spec,0,2,self.rows*2,self.tails*2)

class FullSourceAssemblyRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):GeometryTests.setUpClass.__func__(cls)
    def test_actual_anchor_three_complex_terms_reproduced(self):
        from p5_complex_absorption import assemble_values
        with mp.workdps(150):
            channels,points=assemble_values(self.rows,self.tails,self.spec)
            expected=json.loads((ROOT/'data/raw/p4/complex_A_coarse_evaluated.json').read_text())
            self.assertEqual(points[0]['C'],expected['points'][0]['C'])
            self.assertEqual(points[0]['K'],expected['points'][0]['K'])
            self.assertEqual([len(c['exterior_sectors']) for c in channels],[8,8,8])

class AttemptSafetyTests(unittest.TestCase):
    def test_incomplete_and_failed_runs_never_become_contour_data(self):
        from p5_complex_absorption import load_attempt
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            with self.assertRaises(ValueError):load_attempt(p)
            (p/'resources.json').write_text(json.dumps({'returncode':1}))
            with self.assertRaises(ValueError):load_attempt(p)

class ChunkMergeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec=complex_spec(yaml.safe_load((ROOT/'configs/p5_preregister.yaml').read_text()),'coarse')
        cls.rows=list(csv.DictReader((ROOT/'data/raw/p4/complex_A_coarse_channels.csv').read_text().splitlines()))
        cls.tails=list(csv.DictReader((ROOT/'data/raw/p4/complex_A_coarse_tails.csv').read_text().splitlines()))
    def parts(self):
        return [(dict(a='0.25',profile='coarse',spec=self.spec,first=f,stop=s,input_sha256={'science':'same'}),[r for r in self.rows if f<=int(r['node'])<s],[r for r in self.tails if f<=int(r['node'])<s]) for f,s in [(0,8),(8,16)]]
    def test_full_grid_requires_each_actual_node_once(self):
        from p5_complex_absorption import merge_payloads
        with mp.workdps(150):
            _,rows,tails=merge_payloads(self.parts(),science_keys=['science'])
            self.assertEqual(len(rows),48);self.assertEqual(len(tails),len(self.tails))
            with self.assertRaises(ValueError):merge_payloads(self.parts()[:1],science_keys=['science'])
            with self.assertRaises(ValueError):merge_payloads(self.parts()*2,science_keys=['science'])
    def test_mixed_parameter_or_scientific_version_rejected(self):
        from p5_complex_absorption import merge_payloads
        p=self.parts();p[1][0]['a']='0.23'
        with self.assertRaises(ValueError):merge_payloads(p,science_keys=['science'])
        p=self.parts();p[1][0]['input_sha256']['science']='changed'
        with self.assertRaises(ValueError):merge_payloads(p,science_keys=['science'])
