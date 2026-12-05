"""Actual temporary-git checks for preregistration and immutable job safety."""
import hashlib,json,subprocess,tempfile,unittest
from pathlib import Path
import yaml
from p5_campaign import load_registration, frozen_parameter, claim_attempt, exact_pole_center, direct_spec

ROOT=Path(__file__).resolve().parents[1]
class CampaignTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
        (self.root/'configs').mkdir();self.frozen=b'fixture immutable prediction\n'
        (self.root/'configs/frozen_predictions.yaml').write_bytes(self.frozen)
        self.config=yaml.safe_load((ROOT/'configs/p5_preregister.yaml').read_text());self.config['frozen_prediction_sha256']=hashlib.sha256(self.frozen).hexdigest()
        (self.root/'configs/p5_preregister.yaml').write_text(yaml.safe_dump(self.config))
        self.git('init','-q');self.git('add','.');self.git('-c','user.name=Test','-c','user.email=test@example.invalid','commit','-qm','registration')
        self.sha=self.git('rev-parse','HEAD').strip()
    def git(self,*args):return subprocess.check_output(['git','-C',str(self.root),*args],text=True,stderr=subprocess.DEVNULL)
    def test_uncommitted_registration_rejected(self):
        with self.assertRaises(ValueError):load_registration(self.root,'not-a-commit')
    def test_altered_registration_rejected(self):
        with (self.root/'configs/p5_preregister.yaml').open('a') as f:f.write('#changed\n')
        with self.assertRaises(ValueError):load_registration(self.root,self.sha)
    def test_changed_frozen_prediction_rejected(self):
        (self.root/'configs/frozen_predictions.yaml').write_bytes(b'changed')
        with self.assertRaises(ValueError):load_registration(self.root,self.sha)
    def test_descendant_accepts_exact_original_registration(self):
        (self.root/'progress.txt').write_text('implementation, not changed target');self.git('add','.');self.git('-c','user.name=Test','-c','user.email=test@example.invalid','commit','-qm','implementation')
        c=load_registration(self.root,self.sha);self.assertEqual(c['experiment_B']['parameters'][1],{'a':'0.23','role':'held_out'})
    def test_only_five_frozen_parameters(self):
        for a in ['.21','.23','.25','.27','.29']:self.assertEqual(frozen_parameter(a,self.config),format(float(a),'.2f'))
        for a in ['.24','NaN','Infinity','0.23000000000000001']:
            with self.assertRaises(ValueError):frozen_parameter(a,self.config)
    def test_no_overwrite_even_partial(self):
        p=self.root/'attempt';claim_attempt(p,{'preregistration':self.sha});(p/'partial.csv').write_text('failed partial preserved')
        with self.assertRaises(FileExistsError):claim_attempt(p,{'preregistration':self.sha})
        self.assertEqual((p/'partial.csv').read_text(),'failed partial preserved')
        self.assertEqual(json.loads((p/'claim.json').read_text())['preregistration'],self.sha)
    def test_exact_pole_binding(self):
        cert=json.loads((ROOT/'data/raw/p3/v9/jost_certificate_final.json').read_text())
        import mpmath as mp
        with mp.workdps(120):
            z=exact_pole_center(cert)
            for actual,(n,e) in zip((z.real,z.imag),cert['center_binary']):self.assertEqual(actual,mp.mpf(int(n))*mp.mpf(2)**int(e))
        with self.assertRaises(ValueError):exact_pole_center({'center_binary':[['1',0]]})
    def test_actual_tail_and_horizon_controls(self):
        s=direct_spec(self.config,'fine');self.assertEqual(s['source_tail_order'],10);self.assertEqual(s['horizon_start'],'1e-8')
        s=direct_spec(self.config,'tail16');self.assertEqual(s['source_tail_order'],16)
        s=direct_spec(self.config,'horizon1e-9');self.assertEqual(s['horizon_start'],'1e-9')
        with self.assertRaises(ValueError):direct_spec(self.config,'tail999')

if __name__=='__main__':unittest.main()

class DirectPreparationTests(unittest.TestCase):
    def test_authorization_precedes_nonlinear_evaluation(self):
        from p5_direct_residue import prepare
        with self.assertRaises(ValueError):prepare(ROOT,'uncommitted','.23','coarse')
    def test_nonfrozen_label_not_dispatched(self):
        from p5_direct_residue import prepare
        with self.assertRaises(ValueError):prepare(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02','.24','coarse')
    def test_actual_registered_controls_reach_integrator(self):
        from p5_direct_residue import prepare
        a,s=prepare(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02','.23','tail16')
        self.assertEqual(a,'0.23');self.assertEqual(s['source_tail_order'],16)
        a,s=prepare(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02','.27','horizon1e-9')
        self.assertEqual(s['horizon_start'],'1e-9')

class ComplexProfilesTests(unittest.TestCase):
    def test_registered_contour_profiles_and_controls(self):
        from p5_campaign import complex_spec
        c=yaml.safe_load((ROOT/'configs/p5_preregister.yaml').read_text())
        self.assertEqual(complex_spec(c,'fine')['nodes'],64)
        self.assertEqual(complex_spec(c,'precision')['bits'],640)
        self.assertEqual(complex_spec(c,'precision')['nodes'],1)
        self.assertEqual(complex_spec(c,'regulator')['c1m2'],1)
        self.assertTrue(complex_spec(c,'exchange')['exchange'])
        with self.assertRaises(ValueError):complex_spec(c,'custom_contour')

class ComplexJobTests(unittest.TestCase):
    def test_frozen_geometry_and_invalid_node_windows(self):
        from p5_complex_jobs import build_plan
        job=build_plan(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02','.23','fine',0,8)
        self.assertEqual(job['a'],'0.23');self.assertEqual(job['first'],0);self.assertEqual(job['stop'],8)
        self.assertEqual(job['julia_project'],'external/BlackHoleNonlinearities.jl')
        self.assertEqual(job['spec']['nodes'],64)
        for first,stop in [(-1,8),(8,8),(0,65)]:
            with self.assertRaises(ValueError):build_plan(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02','.23','fine',first,stop)
