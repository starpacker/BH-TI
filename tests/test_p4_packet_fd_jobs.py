import tempfile,unittest,os,hashlib
from unittest.mock import patch
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from p4_packet_fd_jobs import plan,inputs,preregistered_inputs,runtime_environment,publish_input,ROOT

class PacketFDJobsTests(unittest.TestCase):
    def test_child_comparisons_use_frozen_1d_input_grids(self):
        with tempfile.TemporaryDirectory() as d:
            prefix=Path(d)/'children'
            job=plan('packet_T2_generic','fine',prefix,children=True)
            self.assertEqual(job['grid'],'data/raw/p4/fd_child_grid_packet_T2_generic_n13.csv')
            preregistered_inputs(job)
            Path(str(prefix)+'_coefficients.csv').write_text('partial')
            with self.assertRaises(FileExistsError):plan('packet_T2_generic','fine',prefix,children=True)

    def test_ambient_vendor_override_cannot_change_runtime_source(self):
        with patch.dict(os.environ,{'BHN_ROOT':'/tmp/unauthenticated_vendor'}):
            env=runtime_environment()
            self.assertEqual(env['BHN_ROOT'],str(ROOT/'external/BlackHoleNonlinearities.jl'))
            self.assertEqual(os.environ['BHN_ROOT'],'/tmp/unauthenticated_vendor')

    def test_concurrent_content_address_publication_is_complete(self):
        with tempfile.TemporaryDirectory() as d:
            data=bytes(range(256))*4096;directory=Path(d)
            def publish(_):
                target=publish_input(directory,data,'.jl')
                self.assertEqual(target.read_bytes(),data)
                return target
            with ThreadPoolExecutor(max_workers=16) as pool:paths=list(pool.map(publish,range(64)))
            self.assertEqual(len(set(paths)),1)
            self.assertEqual(list(directory.iterdir()),[paths[0]])
            paths[0].write_bytes(b'corrupted')
            with self.assertRaises(ValueError):publish_input(directory,data,'.jl')
            self.assertEqual(paths[0].read_bytes(),b'corrupted')

    def test_only_two_physical_cases_and_frozen_profiles(self):
        with tempfile.TemporaryDirectory() as d:
            prefix=Path(d)/'candidate'
            job=plan('packet_T2_generic','coarse',prefix)
            self.assertEqual(job['profile']['order'],'5')
            self.assertEqual(job['grid'],'data/raw/p4/fd_grid_packet_T2_generic_n5.csv')
            for case,label in [('held_out','coarse'),('packet_T2_generic','unknown')]:
                with self.assertRaises(ValueError):plan(case,label,prefix)
    def test_partial_attempt_preserved(self):
        with tempfile.TemporaryDirectory() as d:
            prefix=Path(d)/'candidate'
            for suffix in ('_claim.json','.log','_nodes.csv','_metadata.txt','_resources.json'):
                p=Path(str(prefix)+suffix);p.write_text('partial')
                with self.assertRaises(FileExistsError):plan('packet_T1_cancellation','coarse',prefix)
                p.unlink()
    def test_source_and_grid_bound_to_prior_checkpoint(self):
        job=plan('packet_T2_generic','coarse',Path(tempfile.gettempdir())/'bhti_unused_fd_prefix')
        names=inputs(job)
        self.assertIn('external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl',names)
        self.assertIn('src/jl/bhti_qfactor.jl',names)
        self.assertIn(job['grid'],names)
        preregistered_inputs(job)

if __name__=='__main__':unittest.main()
