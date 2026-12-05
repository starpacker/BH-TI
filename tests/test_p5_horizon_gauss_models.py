import json,unittest
import mpmath as mp
from flint import arb,acb,ctx


class HorizonGaussTests(unittest.TestCase):
    def test_regular_horizon_integral_covers_direct_published_source_quadrature(self):
        from p5_horizon_gauss_models import horizon_taylor
        from p5_frequency_taylor_model import TM
        from p3_v9_overlap import horizon_coeffs,horizon_initial,parse_acb_ball
        from p3_v9_source import coefficients_eee,source_eee
        from p5_campaign import ROOT
        ctx.prec=384;mp.mp.dps=90
        paths=[ROOT/f'data/raw/p5/D2_main_gauss_trials/AH2/{s}/attempt1/profile.json' for s in ['u','v','w']]
        frequencies=[TM('.23'),TM('.41'),TM('-.64')]
        result,metadata=horizon_taylor(paths,frequencies,[2,2,4],[2,2,-4])
        linear=json.loads((ROOT/'data/raw/p5/D2_real_integrals/linear/attempt2/result.json').read_text())['metadata']
        Ai=[]
        for r in linear:
            z=parse_acb_ball(r['Ain']);Ai.append(mp.mpc(z.real.mid().str(100,radius=False),z.imag.mid().str(100,radius=False)))
        ws=list(map(mp.mpf,['.23','.41','-.64']));cs=[horizon_coeffs(w,l,180) for w,l in zip(ws,[2,2,4])]
        cf=coefficients_eee(2,2,4,2,2,ws[0],ws[1],backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
        def integrand(y):
            r=2+y;f=1-2/r;hs=[horizon_initial(c,r) for c in cs]
            ns=[n/a for (n,p),a in zip(hs,Ai)];ds=[(p-mp.j*w*n)/(f*a) for (n,p),w,a in zip(hs,ws,Ai)]
            x=r+2*mp.log(r/2-1)
            return mp.conj(ns[2])*source_eee(cf,ns[0],ds[0],ns[1],ds[1],r)/f*mp.exp(2*mp.j*ws[2]*x)
        reference=mp.quad(integrand,[mp.mpf(1)/4096,mp.mpf(1)/128,mp.mpf(1)/8])
        actual=result[2].value(arb(0),arb(0))
        self.assertTrue(actual.overlaps(acb(str(reference.real),str(reference.imag))))
        self.assertLess(float(result[2].error),1e-3)
        self.assertGreater(float(arb(metadata[2]['omitted_horizon_positive_bound'])),0)


if __name__=='__main__':unittest.main()
