"""Real signed-frequency horizon/source certificate regression."""
import importlib
import unittest
from flint import arb, acb, ctx


class RealKernelTests(unittest.TestCase):
    def module(self):
        try:
            return importlib.import_module('p5_certified_real_kernel')
        except ModuleNotFoundError:
            self.fail('real-frequency physical intermediate implementation missing')

    def test_horizon_series_encloses_independent_high_order_value(self):
        m = self.module()
        from p3_v9_overlap import horizon_coeffs, horizon_initial
        import mpmath as mp
        ctx.prec = 256
        mp.mp.dps = 90
        for w, ell in [('0.23', 2), ('0.41', 2), ('-0.64', 4)]:
            result, meta = m.horizon_state(acb(w), ell, order=100)
            independent = horizon_initial(horizon_coeffs(mp.mpf(w), ell, 180), mp.mpf(17)/8)
            for ball, value in zip(result, independent):
                reference = acb(str(mp.re(value)), str(mp.im(value)))
                self.assertTrue(ball.overlaps(reference))
            self.assertTrue(arb(meta['majorant']) < arb(meta['denominator_lower']))

    def test_box_covers_center_and_retains_kernel_block(self):
        m = self.module()
        ctx.prec = 256
        point = m.certify(radius='0', order=80)
        box = m.certify(radius='1e-24', order=80)
        self.assertFalse(box['full_physical_kernel_certified'])
        self.assertEqual(len(box['cyclic_sources']), 3)
        for a, b in zip(point['cyclic_sources'], box['cyclic_sources']):
            from p3_v9_overlap import parse_acb_ball
            self.assertTrue(parse_acb_ball(a['source_at_r3']).overlaps(parse_acb_ball(b['source_at_r3'])))

    def test_nonreal_frequency_rejected(self):
        m = self.module()
        with self.assertRaises(ValueError):
            m.horizon_state(acb('0.23', '0.01'), 2)

    def test_actual_outgoing_basis_normalizes_incident_news(self):
        m = self.module()
        from p3_v9_overlap import parse_acb_ball
        ctx.prec = 256
        result = m.certify(radius='1e-30', order=120, outgoing=True)
        for linear in result['outgoing_linear']:
            self.assertTrue(linear['incoming_amplitude_excludes_zero'])
            ain = parse_acb_ball(linear['Ain'])
            aout = parse_acb_ball(linear['Aout'])
            self.assertTrue((abs(ain)**2-abs(aout)**2).contains(1))
        for source in result['cyclic_sources']:
            value = parse_acb_ball(source['physical_unit_incoming_news_source_at_r3'])
            self.assertTrue(value.is_finite())

    def test_exterior_source_matrix_bound_covers_full_source(self):
        m = self.module()
        from p3_v9_source import coefficients_eee, source_eee
        ctx.prec = 256
        bounds, meta = m.source_matrix_tail_bound((2, 4, 2), (2, -4), acb('.41'), acb('-.64'))
        cf = coefficients_eee(2, 4, 2, 2, -4, acb('.41'), acb('-.64'), backend='acb')
        for bound, vals in zip(bounds, [(1,0,1,0), (1,0,0,1), (0,1,1,0), (0,1,0,1)]):
            self.assertTrue(abs(source_eee(cf, *vals, acb(160))).upper() < bound/arb(160)**2)
        self.assertEqual(meta['exact_source_sign_identity_count'], 4)

    def test_finite_real_radial_enclosure_covers_independent_quadrature(self):
        m = self.module()
        from p3_v9_overlap import horizon_coeffs, horizon_initial
        from p3_v9_source import coefficients_eee, source_eee
        import mpmath as mp
        ctx.prec = 256
        freq = [acb('.23'), acb('.41'), acb('-.64')]
        result, _ = m.finite_overlaps(freq, end=arb(35)/16)
        mp.mp.dps = 45
        ws = [mp.mpf('.23'), mp.mpf('.41'), mp.mpf('-.64')]
        cs = [horizon_coeffs(w, ell, 180) for w,ell in zip(ws,[2,2,4])]
        for target in range(3):
            left,right = [k for k in range(3) if k != target]
            cf = coefficients_eee([2,2,4][left], [2,2,4][right], [2,2,4][target],
                                  [2,2,-4][left], [2,2,-4][right], ws[left], ws[right],
                                  backend=(mp.mpc, mp.sqrt, mp.pi, mp.j))
            def fn(r):
                states = [horizon_initial(c,r) for c in cs]
                f = 1-2/r
                nl,pl = states[left]; nr,pr = states[right]
                src = source_eee(cf,nl,(pl-mp.j*ws[left]*nl)/f,nr,(pr-mp.j*ws[right]*nr)/f,r)
                x = r+2*mp.log(r/2-1)
                return mp.conj(states[target][0])*src*mp.exp(2*mp.j*ws[target]*x)/f
            l=mp.mpf(17)/8; h=mp.mpf(1)/128
            approx = h/3*sum((1 if k in (0,8) else 4 if k%2 else 2)*fn(l+k*h) for k in range(9))
            self.assertTrue(result[target].contains(acb(str(mp.re(approx)),str(mp.im(approx)))))


if __name__ == '__main__':
    unittest.main()
