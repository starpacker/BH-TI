import json,unittest
from flint import acb,arb,ctx


class NormalizedTailTests(unittest.TestCase):
    def test_normalized_sectors_match_the_saved_complete_canonical_tail(self):
        from p5_normalized_signed_tail import normalized_tail
        from p3_v9_overlap import parse_acb_ball
        from p5_campaign import ROOT
        ctx.prec=320;z=parse_acb_ball
        linear=json.loads((ROOT/'data/raw/p5/D2_real_integrals/linear/attempt2/result.json').read_text())['metadata']
        canonical=json.loads((ROOT/'data/raw/p5/D2_real_integrals/tail/attempt3/result.json').read_text())['integrals']
        Ai=[z(r['Ain']) for r in linear];S=[z(r['Aout'])/a for r,a in zip(linear,Ai)]
        fs=[acb(arb('.23',arb('1e-30'))),acb(arb('.41',arb('1e-30')))];fs.append(-fs[0]-fs[1])
        results,meta=normalized_tail(fs,[2,2,4],[2,2,-4],S,radius=80)
        for k,result in enumerate(results):
            i,j=[s for s in range(3) if s!=k]
            reference=z(canonical[k])/(Ai[i]*Ai[j]*Ai[k].conjugate())
            self.assertTrue(result.overlaps(reference),(k,result,reference))
            self.assertLess(float(result.real.rad()),1e-7)
        self.assertTrue(all(len(m['sectors'])==8 for m in meta))


if __name__=='__main__':unittest.main()
