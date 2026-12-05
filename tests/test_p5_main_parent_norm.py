import json,unittest
from flint import acb,arb,ctx


class ParentNormTests(unittest.TestCase):
    def test_real_energy_cell_bound_contains_the_independent_actual_kernel(self):
        from p5_main_parent_norm import parent_kernel_modulus
        from p3_v9_overlap import parse_acb_ball
        from p5_campaign import ROOT
        ctx.prec=384
        paths=[ROOT/f'data/raw/p5/D2_main_gauss_trials/AH2/{s}/attempt1/profile.json' for s in ['u','v','w']]
        fs=[acb(arb('.23','.002')),acb(arb('.41','.002'))];fs.append(-fs[0]-fs[1])
        result=parent_kernel_modulus(paths,fs,[2,2,4],[2,2,-4])
        reference=json.loads((ROOT/'data/raw/p5/D2_real_integrals/kernel_candidate_v2.json').read_text())
        self.assertGreater(float(arb(result['K_modulus_upper'])),float(abs(parse_acb_ball(reference['K'])).upper()))
        self.assertLess(float(arb(result['K_modulus_upper'])),1e4)


if __name__=='__main__':unittest.main()
