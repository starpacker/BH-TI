import unittest
from flint import arb,ctx


class FrequencyLaurentTests(unittest.TestCase):
    def test_radial_coefficients_retain_the_parameter_dependent_division(self):
        from p5_taylor_laurent import TaylorLaurent
        from p5_frequency_taylor_model import TM
        ctx.prec=256
        z=TaylorLaurent({1:1});x=TM.variable(0);y=TM.variable(1)
        u=TM('.23')+TM('.002')*x;v=TM('.41')+TM('.002')*y
        result=(1+u*z)/(1-v*z)
        for n in [0,1,4,10]:
            for xs,ys in [('-1','1'),('0','0'),('1','-1')]:
                a=arb('.23')+arb('.002')*arb(xs);b=arb('.41')+arb('.002')*arb(ys)
                exact=1 if n==0 else b**n+a*b**(n-1)
                self.assertTrue(result.terms[n].value(arb(xs),arb(ys)).real.overlaps(arb(exact)))


if __name__=='__main__':unittest.main()
