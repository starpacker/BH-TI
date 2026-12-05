import json,unittest
from flint import arb,ctx


class TaylorPacketKernelTests(unittest.TestCase):
    def test_correlated_box_contains_independent_full_real_kernel(self):
        from p5_taylor_packet_kernel import kernel_taylor
        from p5_frequency_taylor_model import TM
        from p3_v9_overlap import parse_acb_ball
        from p5_campaign import ROOT
        ctx.prec=384
        fs=[TM('.23')+TM('.002')*TM.variable(0),TM('.41')+TM('.002')*TM.variable(1)];fs.append(-fs[0]-fs[1])
        paths=[ROOT/f'data/raw/p5/D2_main_gauss_trials/AH2/{s}/attempt1/profile.json' for s in ['u','v','w']]
        model,metadata=kernel_taylor(paths,fs,[2,2,4],[2,2,-4])
        point=model.value(arb(0),arb(0));reference=json.loads((ROOT/'data/raw/p5/D2_real_integrals/kernel_candidate_v2.json').read_text())
        self.assertTrue(point.overlaps(parse_acb_ball(reference['K'])))
        self.assertFalse(point.contains(0))
        self.assertEqual(metadata['frequency_Taylor_degree'],TM.DEGREE)


if __name__=='__main__':unittest.main()
