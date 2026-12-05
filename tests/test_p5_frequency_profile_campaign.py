import unittest
from flint import ctx


class ProfileCampaignTests(unittest.TestCase):
    def test_job_domain_must_cover_the_complete_requested_cell(self):
        from p5_frequency_profile_campaign import request_is_covered
        ctx.prec=256
        profile=dict(center_exact='3/16',scale_exact='1/512',ell=2)
        self.assertTrue(request_is_covered(profile,dict(center='.1875',scale='.001',ell=2)))
        self.assertFalse(request_is_covered(profile,dict(center='.1885',scale='.001',ell=2)))
        self.assertFalse(request_is_covered(profile,dict(center='.1875',scale='.001',ell=4)))


if __name__=='__main__':unittest.main()
