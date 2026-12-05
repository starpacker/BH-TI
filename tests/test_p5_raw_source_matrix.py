import unittest
from flint import acb,arb,ctx


class RawSourceMatrixTests(unittest.TestCase):
    def test_published_full_source_matches_combined_exact_matrices(self):
        from p5_raw_source_matrix import RawSourceMatrix
        from p3_v9_source import coefficients_eee,source_eee
        ctx.prec=256
        vals=[acb('.4','.2'),acb('-.3','.6'),acb('.7','-.1'),acb('.2','.5')]
        for ls,ms,u,v in [((2,2,4),(2,2),'.23','.41'),((2,4,2),(2,-4),'.41','-.64'),
                ((4,2,2),(-4,2),'-.64','.23'),((2,4,4),(2,-4),'.15','-.50'),
                ((4,2,4),(2,2),'.64','.15'),((4,4,2),(-4,2),'-.50','.64'),((4,4,4),(2,2),'.64','.64')]:
            u=acb(u);v=acb(v);matrix=RawSourceMatrix(ls,ms,u,v)
            cf=coefficients_eee(*ls,*ms,u,v,backend='acb')
            for r in [arb(17)/8,arb(3),arb(80)]:
                original=source_eee(cf,*vals,acb(r))/(1-2/r)
                exported=matrix.source(*vals,acb(r))
                self.assertTrue(original.overlaps(exported),(ls,r,original,exported))
                self.assertLess(float(exported.real.rad()),1e-40)

    def test_matrix_has_proved_radial_decay(self):
        from p5_raw_source_matrix import RawSourceMatrix
        ctx.prec=256
        m=RawSourceMatrix((2,4,4),(2,-4),acb('.15'),acb('-.5'))
        self.assertTrue(all(r['radial_degree_gap']>=2 for r in m.record['records']))
        self.assertTrue(all(r['denominator_exponents'][-2:]==[0,0] for r in m.record['records']))


if __name__=='__main__':unittest.main()
