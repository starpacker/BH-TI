import json,tempfile,unittest
from pathlib import Path
from p5_batch import make_b_jobs,run_one
from p5_campaign import ROOT,load_registration
REG='129dd04e8d224dac4bb8b8831b17540f6f5eeb02'
class BatchTests(unittest.TestCase):
    def test_all_registered_new_profiles_have_exact_disjoint_global_nodes(self):
        jobs=make_b_jobs(ROOT,REG)
        self.assertEqual(len(jobs),141)
        self.assertEqual(len({j['id'] for j in jobs}),141)
        self.assertEqual(len({j['outdir'] for j in jobs}),141)
        for a in ['0.21','0.23','0.27','0.29']:
            for label,N in [('medium',32),('fine',64),('boundary',64)]:
                part=[j for j in jobs if j.get('a')==a and j.get('profile')==label and j['kind']=='complex']
                nodes=[k for j in part for k in range(j['first'],j['stop'])]
                self.assertEqual(sorted(nodes),list(range(N)))
    def test_existing_partial_never_redispatched(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);out=p/'partial';out.mkdir();(out/'wave.csv').write_text('preserve me')
            result=run_one({'id':'fixture','outdir':str(out),'command':['false']},p,p/'logs')
            self.assertEqual(result['state'],'PREEXISTING_PARTIAL_NOT_REDISPATCHED')
            self.assertEqual((out/'wave.csv').read_text(),'preserve me')
    def test_existing_failed_attempt_not_turned_into_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);out=p/'failed';out.mkdir();(out/'resources.json').write_text(json.dumps({'returncode':1}))
            result=run_one({'id':'fixture','outdir':str(out),'command':['false']},p,p/'logs')
            self.assertEqual(result['returncode'],1)
            self.assertEqual(result['state'],'PREEXISTING_TERMINAL_NOT_REDISPATCHED')
