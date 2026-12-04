"""Checks of the actual l=2 determinant exclusion, including a second tail."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'src'))
import p3_v9_parent_certificate as p


class ParentTests(unittest.TestCase):
    def test_actual_zerilli_potential(self):
        r = p.acb(3)
        # V/f = [2λ²(λ+1)r³+6λ²r²+18λr+18]/[r³(λr+3)²].
        original = (24*r**3+24*r**2+36*r+18)/(r**3*(2*r+3)**2)
        self.assertTrue(p.ucoeff(r, 0).overlaps(original))

    def test_two_residual_endpoints_exclude_zero(self):
        z = p.acb('.5591783775322391406937891954911', '-.09416396098892324940579979805425')
        d80, _ = p.determinant(z, T=80)
        d100, _ = p.determinant(z, T=100)
        self.assertTrue(abs(d80).lower() > p.arb('.74'))
        self.assertTrue(d80.overlaps(d100))

    def test_wrong_domain_rejected(self):
        with self.assertRaises(ValueError):
            p.determinant(p.acb('.25'))


if __name__ == '__main__':
    unittest.main(verbosity=2)
