import json,unittest
from flint import acb,arb,ctx


class MainFrequencyProfileTests(unittest.TestCase):
    def test_saved_gauss_fields_cover_independent_normalized_horizon_solution(self):
        from p5_main_frequency_profiles import gauss_profile,evaluate_saved_field
        from p5_frequency_scattering import scattering
        from p3_v9_overlap import parse_acb_ball
        from p5_real_integral_refinement import horizon_data,horizon_initial
        from p5_campaign import ROOT
        ctx.prec=256
        data=scattering('.23','.0021',2,degree=24)
        panels=gauss_profile(data,end=arb(35)/16,gauss=8,saved_degree=12)
        linear=json.loads((ROOT/'data/raw/p5/D2_real_integrals/linear/attempt2/result.json').read_text())['metadata'][0]
        Ai=parse_acb_ball(linear['Ain']);w=acb('.23');h=horizon_data([w],[2])[0]
        for panel in panels:
            for node in panel['nodes']:
                r=arb(node['r']);n,p=horizon_initial(h,r-2);f=1-2/r
                expected=[n/Ai,(p-acb(0,1)*w*n)/(f*Ai)]
                for field,value in zip([node['n'],node['psi']],expected):
                    self.assertTrue(evaluate_saved_field(field,arb(0)).overlaps(value))


if __name__=='__main__':unittest.main()
