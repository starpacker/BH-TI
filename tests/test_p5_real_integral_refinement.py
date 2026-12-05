import unittest
import mpmath as mp
from flint import arb,acb,ctx


class RefinedRealIntegralTests(unittest.TestCase):
    def module(self):
        import p5_real_integral_refinement as m
        return m

    def test_signed_and_zero_moments_against_independent_library(self):
        m=self.module();ctx.prec=320;mp.mp.dps=110
        for tau in ['0','.46','-.46','1.28','-1.28']:
            result=m.signed_moments(arb(tau),80,36)
            t=mp.mpf(tau)
            for n in [2,7,18,36]:
                value=(mp.mpf(80)**(1-n)/(n-1) if not t else
                    2**(-2j*t)*(-1j*t)**(n-1-2j*t)*mp.gammainc(1-n+2j*t,-1j*t*80,mp.inf))
                self.assertTrue(result[n].overlaps(acb(str(value.real),str(value.imag))))

    def test_gauss_actual_source_overlaps_independent_quadrature(self):
        m=self.module();ctx.prec=320;mp.mp.dps=95
        from p3_v9_overlap import horizon_coeffs,horizon_initial
        from p3_v9_source import coefficients_eee,source_eee
        ws=[mp.mpf('.23'),mp.mpf('.41'),mp.mpf('-.64')]
        values,meta=m.finite_gauss([acb(str(w)) for w in ws],end=arb(35)/16,epsilon='0.125',gauss=12)
        cs=[horizon_coeffs(w,l,180) for w,l in zip(ws,[2,2,4])]
        target=2;left,right=0,1
        cf=coefficients_eee(2,2,4,2,2,ws[0],ws[1],backend=(mp.mpc,mp.sqrt,mp.pi,mp.j))
        def fn(r):
            hs=[horizon_initial(c,r) for c in cs];f=1-2/r
            src=source_eee(cf,hs[0][0],(hs[0][1]-mp.j*ws[0]*hs[0][0])/f,
                           hs[1][0],(hs[1][1]-mp.j*ws[1]*hs[1][0])/f,r)
            x=r+2*mp.log(r/2-1)
            return mp.conj(hs[2][0])*src*mp.exp(2*mp.j*ws[2]*x)/f
        value=mp.quad(fn,[mp.mpf(17)/8,mp.mpf(35)/16])
        self.assertTrue(values[target].overlaps(acb(str(value.real),str(value.imag))))
        self.assertLess(float(abs(values[target]).rad()),1e-5)
        self.assertEqual(meta['method'],'Cauchy-Gauss with validated dense canonical fields')

    def test_real_parameter_moments_do_not_explode_in_the_recurrence(self):
        m=self.module();ctx.prec=384;mp.mp.dps=140
        box=arb('1.28','1e-6');result=m.signed_moments(box,80,64)
        for text in ['1.279999','1.28','1.280001']:
            t=mp.mpf(text)
            for n in [2,7,36,64]:
                v=2**(-2j*t)*(-1j*t)**(n-1-2j*t)*mp.gammainc(1-n+2j*t,-1j*t*80,mp.inf)
                self.assertTrue(result[n].overlaps(acb(str(v.real),str(v.imag))))
                self.assertLess(float(result[n].real.rad()),float(arb(80)**(1-n)/10))

    def test_energy_march_covers_the_independent_existing_march(self):
        m=self.module();ctx.prec=320
        import p5_certified_real_kernel as old
        w=acb('.23');initial,_=old.horizon_state(w,2,100)
        a,_=old._propagate(initial,arb(17)/8,3,w,2,1)
        b,meta=m.propagate_energy(initial,arb(17)/8,3,w,2,1)
        self.assertTrue(all(x.overlaps(y) for x,y in zip(a,b)))
        self.assertEqual(meta['method'],'physical oscillator energy')

    def test_horizon_retained_orders_have_consistent_enclosures(self):
        m=self.module();ctx.prec=320
        ws=[acb('.23'),acb('.41'),acb('-.64')]
        a,_=m.integrated_horizon(ws,terms=16)
        b,_=m.integrated_horizon(ws,terms=24)
        for x,y in zip(a,b):self.assertTrue(x.overlaps(y))


if __name__=='__main__':unittest.main()
