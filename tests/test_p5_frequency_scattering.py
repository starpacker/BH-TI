import json,unittest
from flint import acb,arb,ctx


class FrequencyScatteringTests(unittest.TestCase):
    def test_scattering_taylor_matches_the_independent_saved_real_certificate(self):
        from p5_frequency_scattering import scattering
        from p3_v9_overlap import parse_acb_ball
        from p5_campaign import ROOT
        ctx.prec=256
        data=scattering('.23','.0021',2,degree=24)
        reference=json.loads((ROOT/'data/raw/p5/D2_real_integrals/linear/attempt2/result.json').read_text())['metadata'][0]
        for key in ['Ain','Aout']:
            self.assertTrue(data[key][0].overlaps(parse_acb_ball(reference[key])))
        self.assertGreater(float(data['complex_Ain_modulus_lower']),0)
        R=data['reflection_range']
        self.assertTrue(R.overlaps(parse_acb_ball(reference['Aout'])/parse_acb_ball(reference['Ain'])))


if __name__=='__main__':unittest.main()
