import tempfile
import unittest
import os
from unittest.mock import patch
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from p4_coupled_packet_jobs import INPUTS, plan, profiles, archive_inputs,publish_input,runtime_environment,PARALLEL_PROFILE


class CoupledPacketJobTests(unittest.TestCase):
    def test_registered_parallel_controls_and_bounded_threads(self):
        with tempfile.TemporaryDirectory() as d:
            j=plan('packet_T2_generic','threaded_medium',Path(d)/'attempt',parallel=True)
            self.assertEqual(j['profile_file'],PARALLEL_PROFILE)
            self.assertEqual(j['profile']['threads'],'6')
        with patch.dict(os.environ,{'JULIA_NUM_THREADS':'24'}):
            self.assertEqual(runtime_environment({})['JULIA_NUM_THREADS'],'1')
            self.assertEqual(runtime_environment({'threads':'6'})['JULIA_NUM_THREADS'],'6')
            with self.assertRaises(ValueError):runtime_environment({'threads':'7'})

    def test_concurrent_immutable_archive_publication(self):
        with tempfile.TemporaryDirectory() as d:
            payload=bytes(range(256))*4096
            def publish(_):
                p=publish_input(Path(d),payload,'.jl');self.assertEqual(p.read_bytes(),payload);return p
            with ThreadPoolExecutor(max_workers=8) as pool:paths=list(pool.map(publish,range(32)))
            self.assertEqual(len(set(paths)),1)
            self.assertEqual(len(list(Path(d).iterdir())),1)

    def test_registered_cases_and_profiles(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'attempt'
            for case in ('packet_T2_generic','packet_T1_cancellation'):
                j=plan(case,'coarse',p)
                self.assertEqual(j['profile']['initial_order'],'6')
            for case,profile in [('held_out','coarse'),('packet_T2_generic','invented')]:
                with self.assertRaises(ValueError):plan(case,profile,p)
        self.assertEqual([profiles()[n]['dr'] for n in ('coarse','medium','fine')],['0.5','0.25','0.125'])

    def test_every_partial_output_preserved(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'attempt'
            for suffix in ('_claim.json','.log','_wave.csv','_initial.csv','_final.bin','_metadata.txt','_resources.json'):
                x=Path(str(p)+suffix);x.write_text('partial')
                with self.assertRaises(FileExistsError):plan('packet_T2_generic','coarse',p)
                self.assertEqual(x.read_text(),'partial');x.unlink()

    def test_complete_scientific_inputs_archived(self):
        self.assertIn('src/jl/p4_coupled_initial_data.jl',INPUTS)
        self.assertIn('external/BlackHoleNonlinearities.jl/jl/generated/SourceEEE.jl',INPUTS)
        for n in (4,5,6):
            for a in ('224','242','422'):
                self.assertIn(f'data/raw/p4/incoming_initial_source_terms_order{n}_{a}.csv',INPUTS)
        with tempfile.TemporaryDirectory() as d:
            hashes,paths=archive_inputs(Path(d))
            self.assertEqual(set(hashes),set(INPUTS))
            for name,path in paths.items():
                self.assertTrue(Path(path).is_file())

if __name__=='__main__':unittest.main()
