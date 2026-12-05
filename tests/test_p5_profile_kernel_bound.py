import unittest
from flint import acb,arb,ctx


class ProfileKernelBoundTests(unittest.TestCase):
    def test_incomplete_radial_coverage_is_rejected(self):
        from p5_profile_kernel_bound import validate_radial_partition
        good=dict(near_horizon=dict(left='2',right='2.125'),panels=[dict(left='2.125',right='8'),dict(left='8',right='80')])
        validate_radial_partition(good)
        bad=dict(good,panels=[dict(left='2.125',right='8'),dict(left='9',right='80')])
        with self.assertRaises(ValueError):validate_radial_partition(bad)

    def test_domain_uses_exact_profile_dyadics_not_the_rounded_display(self):
        from p5_profile_kernel_bound import profile_domain
        ctx.prec=256
        c,s,w=profile_domain(dict(center_exact='3/16',scale_exact='1/512',omega='[.19 +/- .003]'))
        self.assertEqual(c,arb(3)/16);self.assertEqual(s,arb(1)/512)
        self.assertTrue(w.real.contains(c-s));self.assertTrue(w.real.contains(c+s))

    def test_tail_envelopes_cover_independent_canonical_outgoing_data(self):
        from p5_profile_kernel_bound import normalized_tail_envelope
        from p5_exact_jost_asymptotic import outgoing_state
        ctx.prec=256
        for ell in [2,4]:
            n,z=normalized_tail_envelope(acb(arb('.35','.0042')),ell,80)
            w=acb('.35');state,_=outgoing_state(w,ell)
            # A normalized incident solution is m_minus+R exp(2iwx)m_plus,
            # with |R|<=1. Test the extremal R=1 canonical combinations.
            m,p=state;f=arb(1)-arb(2)/80;A=2*arb(27 if ell==2 else 121)/28/(1-4*acb(0,1)*w)
            self.assertLess(float(2*abs(m).upper()),float(n))
            combined=2*abs(p).upper()/f+2*abs(w*m).upper()/f+2*abs(A*m).upper()
            self.assertLess(float(combined/f),float(z))


if __name__=='__main__':unittest.main()
