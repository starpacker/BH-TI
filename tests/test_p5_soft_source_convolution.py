import unittest
from fractions import Fraction as F
from flint import arb,ctx,fmpq

class SoftSourceConvolutionTests(unittest.TestCase):
    def test_second_fourier_argument_covered_for_entire_soft_interval(self):
        from p5_soft_source_convolution import shift_cover
        ctx.prec=256
        nearest,band=shift_cover(F(3,20),F(-1,2),96,F(1,64))
        step=arb.pi()/8
        for j in [-651,-3,0,651]:
            center=nearest-j
            residual=abs(-96*arb(fmpq('-7/20'))-nearest*step).upper()+arb(96)/64+step/2
            self.assertTrue(residual<(band+arb(1)/2)*step)

    def test_far_integral_matches_independent_positive_integral(self):
        import mpmath as mp
        from p5_soft_source_convolution import far_parent_moment
        mp.mp.dps=70
        value,meta=far_parent_moment(5,F(3,20),F(1,64),96,[1]*13,255)
        p,q=meta['p'],meta['q'];a=mp.mpf(53)/320;W=mp.mpf(96)
        reference=2/W*2**q*mp.mpf(255)**(1-p-q)*mp.quad(lambda z:z**(p+q-7)*(a*z+255/W)**5,[0,1])
        got=mp.mpf(value.numerator)/value.denominator
        self.assertLess(abs(got/reference-1),mp.mpf('1e-50'))

    def test_source_rows_and_primitives_are_all_retained(self):
        from p5_soft_source_convolution import source_polynomials
        result,meta=source_polynomials([2,4,4],[2,-4,2])
        self.assertEqual(meta['complete_source_rows'],115)
        self.assertEqual(set(result),{0,1})
        self.assertTrue(all(c>=0 for P in result.values() for c in P.values()))

if __name__=='__main__':unittest.main()
