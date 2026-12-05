import json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import p4_packet_fd_jobs as jobs

class PacketEndpointTests(unittest.TestCase):
    def test_registered_independent_endpoint_changes_and_both_operations(self):
        with tempfile.TemporaryDirectory() as directory:
            for label,horizon,source in [('source4',5,4),('source5',5,5),('linear6',6,3)]:
                for children in (False,True):
                    job=jobs.plan('packet_T2_generic',label,Path(directory)/'new',children=children,endpoint=True)
                    self.assertEqual(job['profile_file'],jobs.ENDPOINT_PROFILE)
                    self.assertEqual(int(job['profile']['horizon_exponent']),horizon)
                    self.assertEqual(int(job['profile']['source_cutoff_exponent']),source)
                    self.assertIn('fd_child_grid_' if children else 'fd_grid_',job['grid'])
                    self.assertIn(jobs.ENDPOINT_PROFILE,jobs.inputs(job))
                    jobs.preregistered_inputs(job)

    def test_extrapolation_and_incompatible_operations_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix=Path(directory)/'new'
            with self.assertRaises(ValueError):jobs.plan('packet_T2_generic','source4',prefix,endpoint=True,bounded=True)
            original=jobs.profiles(endpoint=True)
            bad={**original,'source4':{**original['source4'],'source_cutoff_exponent':'6'}}
            with patch.object(jobs,'profiles',return_value=bad):
                with self.assertRaisesRegex(ValueError,'source cutoff'):jobs.plan('packet_T2_generic','source4',prefix,endpoint=True)
            for case,label in [('held_out','source4'),('packet_T2_generic','medium')]:
                with self.assertRaises(ValueError):jobs.plan(case,label,prefix,endpoint=True)

    def test_partial_endpoint_children_never_overwritten(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix=Path(directory)/'new'
            Path(str(prefix)+'_coefficients.csv').touch()
            with self.assertRaises(FileExistsError):jobs.plan('packet_T1_cancellation','source5',prefix,children=True,endpoint=True)

    def test_legacy_physics_cannot_be_relabelled_endpoint(self):
        from p4_packet_reference_analysis import analyze_fd
        root=Path(__file__).resolve().parents[1]
        for operation,stem in [('endpoint','packet_fd_T2_coarse_attempt2'),('endpoint_children','packet_fd_children_T2_coarse_attempt1')]:
            with tempfile.TemporaryDirectory() as directory:
                prefix=Path(directory)/stem
                for suffix in ['_claim.json','_resources.json']:
                    record=json.loads((root/'data/raw/p4'/(stem+suffix)).read_text())
                    record['command']=record['command'][:7]+[operation]
                    record['command'][5]='source4'
                    Path(str(prefix)+suffix).write_text(json.dumps(record))
                with self.assertRaisesRegex(ValueError,'unknown FD preregistration'):analyze_fd(prefix)

if __name__=='__main__':unittest.main()
