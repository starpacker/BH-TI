import unittest
from flint import arb,ctx

class SoftOutputBoundTests(unittest.TestCase):
    def test_all_fixed_physical_potential_constants_have_outward_positive_margins(self):
        from p5_soft_output_bound import verify_constants
        ctx.prec=256
        r=verify_constants()
        self.assertTrue(r['all_fixed_potential_constants_verified'])
        self.assertFalse(r['inverse_response_prior_added'])

    def test_log_square_moment_matches_independent_quadrature(self):
        import math
        from scipy.integrate import quad
        from p5_soft_output_bound import logarithmic_square_moment
        ctx.prec=256
        for d in [1/64,1e-4,1e-8]:
            value=logarithmic_square_moment(str(d))
            numerical,error=quad(lambda s:(1+math.log(1/s))**2,0,d,epsabs=1e-13)
            self.assertLess(abs(float(value.mid())-numerical),max(error*2,1e-12))

    def test_radial_bound_dominates_independent_integral_of_physical_envelopes(self):
        from scipy.integrate import quad
        from p5_soft_output_bound import radial_weight_bound
        for ell,C in [(2,17),(4,29)]:
            for k in [1e-8,.001,1/64,.1]:
                near=quad(lambda y:min(C,2048*k/y)/(y+2)**2,0,4,points=[min(4,2048*k/C)],epsabs=1e-12)[0]
                split=max(6,C/(64*k))
                far=quad(lambda r:min(C,64*k*r)/r**2,6,split,epsabs=1e-12)[0]+C/split
                self.assertGreaterEqual(float(radial_weight_bound(ell,str(k)).upper()),(near+far)*(1-1e-9))

if __name__=='__main__':unittest.main()
