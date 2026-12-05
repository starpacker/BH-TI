import unittest
from flint import acb,arb,ctx


class MomentTaylorTests(unittest.TestCase):
    def test_factored_signed_moment_models_cover_direct_gamma_values(self):
        from p5_moment_taylor_models import moment_models
        from p5_frequency_taylor_model import TM
        from p5_real_integral_refinement import signed_moments
        ctx.prec=384
        x=TM.variable(0);y=TM.variable(1)
        for c,a,b in [('.46','.004','0'),('-1.28','.004','.004')]:
            tau=TM(c)+TM(a)*x+TM(b)*y;models=moment_models(tau,128,32)
            for xs,ys in [('-1','-1'),('0','0'),('1','1')]:
                t=arb(c)+arb(a)*arb(xs)+arb(b)*arb(ys);direct=signed_moments(t,128,31)
                for n in [2,8,20,31]:
                    self.assertTrue(models[n].value(arb(xs),arb(ys)).overlaps(direct[n]),(c,n,xs,models[n].value(arb(xs),arb(ys)),direct[n]))


if __name__=='__main__':unittest.main()
