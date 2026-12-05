import json,unittest
from flint import acb,arb,ctx


class PacketKernelBoxTests(unittest.TestCase):
    def test_full_box_matches_independent_real_kernel_and_keeps_endpoints(self):
        from p5_packet_kernel_boxes import kernel_box
        from p3_v9_overlap import parse_acb_ball
        from p5_campaign import ROOT
        ctx.prec=256
        paths=[ROOT/f'data/raw/p5/D2_main_gauss_trials/AH2/{s}/attempt1/profile.json' for s in ['u','v','w']]
        fs=[acb(arb('.23',arb('1e-30'))),acb(arb('.41',arb('1e-30')))];fs.append(-fs[0]-fs[1])
        result=kernel_box(paths,fs,[2,2,4],[2,2,-4])
        K=parse_acb_ball(result['K']);reference=json.loads((ROOT/'data/raw/p5/D2_real_integrals/kernel_candidate_v2.json').read_text())
        self.assertTrue(K.overlaps(parse_acb_ball(reference['K'])))
        self.assertFalse(K.contains(0))
        self.assertTrue(all(arb(c['horizon_positive_overlap_bound'])>0 for c in result['channels']))
        self.assertTrue(all(c['infinity_sector_count']==8 for c in result['channels']))


if __name__=='__main__':unittest.main()
