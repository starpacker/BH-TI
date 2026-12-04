"""Independent checks of certificate primitives and two endpoint choices."""
import importlib.util
from pathlib import Path
import unittest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('jost',ROOT/'src/p3_v9_jost_certificate.py')
j=importlib.util.module_from_spec(spec);spec.loader.exec_module(j)

class JostCertificateTests(unittest.TestCase):
    def setUp(self):
        self.z=j.acb('.80917837753223914069378919549111390477277','-.09416396098892324940579979805425359618706')
    def test_residual_tail_and_convergent_horizon_majorant(self):
        _,eh,mh=j.horizon_initial(self.z)
        _,ef,mf=j.outgoing_initial(self.z)
        self.assertTrue(j.arb(mh['majorant'])<194)
        self.assertTrue(eh<j.arb('1e-57'))
        self.assertTrue(ef<j.arb('2e-51'))
    def test_domain_rejects_wrong_sheet_input(self):
        with self.assertRaises(ValueError):j.determinant(j.acb('.809','.094'))
    def test_certified_enclosures_overlap_with_different_tail_endpoint(self):
        # T=80 and T=100 have different asymptotic initial data and rigorous tails.
        d80,m80=j.determinant(self.z,T=80,N=60)
        d100,m100=j.determinant(self.z,T=100,N=60)
        self.assertTrue(d80.overlaps(d100))
        self.assertTrue(abs(d100)<j.arb('1e-34'))
        self.assertNotEqual(m80['outgoing']['residual_integral'],m100['outgoing']['residual_integral'])

if __name__=='__main__':unittest.main(verbosity=2)
