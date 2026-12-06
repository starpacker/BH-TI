import json, unittest
from flint import acb, arb, ctx

class OutputPairingKernelTests(unittest.TestCase):
    def test_response_is_not_divided_out_of_absorption_at_a_reflection_zero(self):
        from p5_taylor_packet_kernel import physical_channel
        from p5_frequency_taylor_model import TM
        overlap=TM(acb(3,4));pref=TM(2)
        self.assertTrue(physical_channel(overlap,pref).value(arb(0),arb(0)).contains(acb(6,8)))
        self.assertTrue(physical_channel(overlap,pref,TM(0)).value(arb(0),arb(0)).is_zero())

    def test_invalid_target_rejected_before_loading_any_profiles(self):
        from p5_taylor_packet_kernel import kernel_taylor
        with self.assertRaises(ValueError):kernel_taylor([],[],[],[],response_target=3)

    def test_single_target_B_contains_independent_complete_real_source_result(self):
        from p5_taylor_packet_kernel import kernel_taylor
        from p5_frequency_taylor_model import TM
        from p5_campaign import ROOT
        from p3_v9_overlap import parse_acb_ball
        ctx.prec=384
        fs=[TM('.23'),TM('.41'),TM('-.64')]
        paths=[ROOT/f'data/raw/p5/D2_main_gauss_trials/AH2/{s}/attempt1/profile.json' for s in ['u','v','w']]
        B,meta=kernel_taylor(paths,fs,[2,2,4],[2,2,-4],response_target=2)
        independent=json.loads((ROOT/'data/raw/p5/D2_real_integrals/kernel_candidate_v2.json').read_text())
        self.assertTrue(B.value(arb(0),arb(0)).overlaps(parse_acb_ball(independent['channels'][2]['B'])))
        self.assertFalse(B.value(arb(0),arb(0)).contains(0))
        self.assertEqual(meta['physical_quantity'],'single_B')
        self.assertEqual([c['target'] for c in meta['channels']],[2])
        self.assertFalse(meta['scientific_gate_awarded'])

if __name__=='__main__':unittest.main()
