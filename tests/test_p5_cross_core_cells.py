import unittest
from flint import arb,ctx


class CoreCellTests(unittest.TestCase):
    def test_explicit_cells_equal_the_disjoint_convolution_coverage(self):
        from p5_cross_core_cells import core_cells
        ctx.prec=256;centers=['.15','-.50','.64'];w=96;step=arb.pi()/8;H=step/2
        direct=set()
        for j in range(-130,131):
            for k in range(-130,131):
                corej=abs(j*step)+H<=7;corek=abs(k*step)+H<=7
                core3=abs((j+k)*step+w*sum(map(arb,centers)))+step<=7
                safe=all(abs(c)-h>arb(1)/100 for c,h in [
                    (arb(centers[0])+j*step/w,H/w),(arb(centers[1])+k*step/w,H/w),
                    (-arb(centers[0])-arb(centers[1])-(j+k)*step/w,step/w)])
                if safe and ((corej and corek) or (core3 and (corej != corek))):direct.add((j,k))
        self.assertEqual(set(core_cells(centers,w)),direct)

    def test_native_kernel_mass_has_physical_news_and_fourier_factors(self):
        from p5_cross_core_cells import native_kernel_mass_factor
        ctx.prec=256
        g=arb(12).sqrt()*arb(180)
        self.assertTrue(native_kernel_mass_factor([2,4,4]).overlaps(g/(16*arb.pi()**3)))


if __name__=='__main__':unittest.main()
