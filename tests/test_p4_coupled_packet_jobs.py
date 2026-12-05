import tempfile
import unittest
from pathlib import Path
from p4_coupled_packet_jobs import INPUTS, plan, profiles, archive_inputs


class CoupledPacketJobTests(unittest.TestCase):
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
