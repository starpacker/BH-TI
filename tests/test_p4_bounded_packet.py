import unittest,tempfile,json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from p4_packet_frequency_grid import bounded_grid,packets
from p4_packet_fd_jobs import plan,inputs,BOUNDED_PROFILE

class BoundedPacketTests(unittest.TestCase):
    def test_complete_compact_input_measure_matches_independent_time_product(self):
        t=np.linspace(-384,384,15361)
        for case in ['packet_T2_generic','packet_T1_cancellation']:
            rows=bounded_grid(case,'band_fine');p=packets(case)
            actual=sum(complex(r['weight_re'],r['weight_im']) for r in rows)
            expected=simpson(np.prod([v.news(t) for v in p],axis=0),x=t)
            self.assertLess(abs(actual-expected),2e-9*abs(expected))
            self.assertEqual(len(rows),48**2)

    def test_registered_bands_and_signed_closure(self):
        for label,n,half in [('band_coarse',24,.09375),('band_medium',32,.109375),('band_fine',48,.125)]:
            rows=bounded_grid('packet_T1_cancellation',label)
            self.assertEqual(len(rows),n*n)
            self.assertLess(max(abs(r['omega1']-.15) for r in rows),half)
            self.assertLess(max(abs(r['omega2']-.25) for r in rows),half)
            self.assertTrue(all(r['omega1']>0 and r['omega2']>0 and r['omega3']<0 for r in rows))
            self.assertTrue(all(abs(r['omega1']+r['omega2']+r['omega3'])<1e-15 for r in rows))
        with self.assertRaises(ValueError):bounded_grid('held_out','band_fine')
        with self.assertRaises(ValueError):bounded_grid('packet_T2_generic','unregistered')

    def test_launch_archive_and_partial_guard_bind_bounded_operation(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix=Path(directory)/'unused'
            job=plan('packet_T2_generic','band_fine',prefix,bounded=True)
            self.assertEqual(job['profile_file'],BOUNDED_PROFILE)
            self.assertIn('fd_bounded_grid_',job['grid'])
            self.assertIn(BOUNDED_PROFILE,inputs(job))
            with self.assertRaises(ValueError):plan('packet_T2_generic','band_fine',prefix,bounded=True,children=True)
            Path(str(prefix)+'_claim.json').touch()
            with self.assertRaises(FileExistsError):plan('packet_T2_generic','band_fine',prefix,bounded=True)

    def test_hermite_provenance_cannot_be_relabelled_as_bounded(self):
        from p4_packet_reference_analysis import analyze_fd
        root=Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as directory:
            source=root/'data/raw/p4/packet_fd_T2_coarse_attempt2'
            prefix=Path(directory)/source.name
            for suffix in ['_claim.json','_resources.json']:
                record=json.loads(Path(str(source)+suffix).read_text())
                record['command']=[*record['command'],'bounded']
                record['command'][5]='band_coarse'
                Path(str(prefix)+suffix).write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError,'unknown FD preregistration'):analyze_fd(prefix)

if __name__=='__main__':unittest.main()
