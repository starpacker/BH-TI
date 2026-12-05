import unittest
from flint import arb,acb,ctx

class RstarMoments(unittest.TestCase):
    def test_actual_tortoise_phase_moments_against_independent_binomial_sum(self):
        from p5_moment_taylor_models import moment_models
        from p5_real_integral_refinement import signed_moments
        from p5_frequency_taylor_model import TM
        ctx.prec=384;I=acb(0,1);R=arb(128)
        t=TM('.46')+TM('.004')*TM.variable(0)-TM('.004')*TM.variable(1)
        models=moment_models(t,128,16,geometry='rstar')
        for x,y in [(-1,1),(0,0),(1,-1)]:
            tau=arb('.46')+arb('.004')*(x-y);old=signed_moments(tau,128,80)
            for n in [2,8,15]:
                bc=acb(1);direct=acb(0)
                for k in range(60):
                    direct+=bc*old[n+k];bc*=(-2)*(2*I*tau-k)/(k+1)
                self.assertTrue(models[n].value(arb(x),arb(y)).overlaps(direct),(n,x,y))

if __name__=='__main__':unittest.main()
