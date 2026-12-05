import unittest
from flint import acb,arb,ctx

class CompleteCoefficientTests(unittest.TestCase):
    def test_positive_resum_is_dominated_by_recorded_upper_not_required_to_overlap(self):
        from p5_d2_complete_coefficients import verify_positive_resum
        ctx.prec=384
        value=arb(1,arb('1e-30'))
        self.assertEqual(verify_positive_resum(value,'2'),arb(2))
        with self.assertRaises(ValueError):verify_positive_resum(value,'.5')

    def test_complete_disk_keeps_repeats_parent_complement_and_arithmetic(self):
        from p5_d2_complete_coefficients import combine_main_disk
        ctx.prec=384
        core=acb(arb(2,arb('0.01')),arb(3,arb('0.02')))
        d=combine_main_disk(core,arb('.1'),[arb('.2'),arb('.4')],arb('.3'),arb(0),arb(2))
        expected=(arb('.01')**2+arb('.02')**2).sqrt()/2+arb('.35')
        self.assertGreaterEqual(arb(d['radius_upper']).lower(),expected.lower())
        self.assertTrue(arb(d['center_real']).contains(1))
        self.assertTrue(arb(d['center_imag']).contains(arb(3)/2))
        self.assertLess(float(arb(d['radius_upper'])),.362)

    def test_actual_profile_lineage_must_equal_frozen_selection(self):
        from p5_d2_complete_coefficients import verify_lineage
        row=dict(paths=['/x','/y','/z'],kernel=dict(profile_sha256=['a','b','c']))
        good=dict(profile_lineage=[dict(path=p,sha256=s) for p,s in zip(row['paths'],['a','b','c'])])
        verify_lineage(good,row)
        bad=dict(profile_lineage=[dict(path=p,sha256=s) for p,s in zip(row['paths'],['a','b','d'])])
        with self.assertRaises(ValueError):verify_lineage(bad,row)

if __name__=='__main__':unittest.main()
