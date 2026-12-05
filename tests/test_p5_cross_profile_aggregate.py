import hashlib,json,tempfile,unittest
from pathlib import Path


class ProfileAggregateTests(unittest.TestCase):
    def test_completed_profile_tampering_is_rejected_before_use(self):
        from p5_cross_profile_aggregate import verified_profile_path
        with tempfile.TemporaryDirectory() as name:
            path=Path(name)/'profile.json';path.write_text('{"scope":"PROVENANCE_TEST_ONLY"}\n')
            entry=dict(directory=name,returncode=0,profile_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
            self.assertEqual(verified_profile_path(entry),path)
            path.write_text('{"scope":"TAMPERED_TEST_ONLY"}\n')
            with self.assertRaises(ValueError):verified_profile_path(entry)


if __name__=='__main__':unittest.main()
