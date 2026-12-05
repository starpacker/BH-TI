import json,unittest
from flint import arb,ctx


class TaylorSignedTailTests(unittest.TestCase):
    def test_parameter_correlated_tail_contains_independent_saved_point(self):
        from p5_taylor_signed_tail import tail_taylor
        from p5_frequency_taylor_model import TM
        from p3_v9_overlap import parse_acb_ball
        from p5_campaign import ROOT
        ctx.prec=384;z=parse_acb_ball
        linear=json.loads((ROOT/'data/raw/p5/D2_real_integrals/linear/attempt2/result.json').read_text())['metadata']
        canonical=json.loads((ROOT/'data/raw/p5/D2_real_integrals/tail/attempt3/result.json').read_text())['integrals']
        Ai=[z(r['Ain']) for r in linear];S=[TM(z(r['Aout'])/a) for r,a in zip(linear,Ai)]
        fs=[TM('.23'),TM('.41')];fs.append(-fs[0]-fs[1])
        results,metadata=tail_taylor(fs,[2,2,4],[2,2,-4],S,radius=80)
        for k,model in enumerate(results):
            i,j=[s for s in range(3) if s!=k];reference=z(canonical[k])/(Ai[i]*Ai[j]*Ai[k].conjugate())
            self.assertTrue(model.value(arb(0),arb(0)).overlaps(reference))
            self.assertLess(float(model.error),1e-4)
            self.assertEqual(len(metadata[k]['sectors']),8)


if __name__=='__main__':unittest.main()
