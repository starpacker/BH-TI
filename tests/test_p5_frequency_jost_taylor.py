import unittest
from flint import acb,arb,ctx


class FrequencyTaylorTests(unittest.TestCase):
    def test_scattering_normalization_lower_replays_from_the_saved_ball(self):
        from p5_frequency_profiles import save_normalization
        from p3_v9_overlap import parse_acb_ball
        ctx.prec=256
        value=acb(arb(70,80),arb(100,5))
        result=save_normalization(value)
        saved=parse_acb_ball(result['Ain']);lower=arb(result['Ain_modulus_lower'])
        self.assertGreater(float(lower),90)
        self.assertLessEqual(float(lower),float(saved.abs_lower()))

    def test_outgoing_complex_remainder_covers_real_initialization(self):
        from p5_frequency_jost_taylor import outgoing_disk
        from p5_exact_jost_asymptotic import outgoing_state
        ctx.prec=256
        result=outgoing_disk(arb('.23'),arb('.016'),2,80,40)
        self.assertLess(float(result['error_n']),1e-14)
        for w in ['.214','.23','.246']:
            state,_=outgoing_state(acb(w),2)
            self.assertLess(float(abs(state[0]).upper()),float(result['bound_n']))

    def test_real_interval_jet_covers_independent_frobenius_at_all_parameters(self):
        from p5_frequency_jost_taylor import FrequencyState
        from p5_real_integral_refinement import horizon_data,horizon_initial
        ctx.prec=256
        state=FrequencyState.incoming('.23','.002',2,degree=16)
        state.advance(arb(35)/16)
        enclosed=state.enclosure()
        for w in ['.228','.229','.23','.231','.232']:
            meta=horizon_data([acb(w)],[2])[0]
            direct=horizon_initial(meta,arb(3)/16)
            self.assertTrue(all(x.overlaps(y) for x,y in zip(enclosed,direct)))
        self.assertLess(float(enclosed[0].real.rad()),.05)

    def test_dense_zeta_range_covers_direct_canonical_solutions(self):
        from p5_frequency_jost_taylor import FrequencyState
        from p5_real_integral_refinement import horizon_data,horizon_initial
        from p3_v9_overlap import parse_acb_ball
        ctx.prec=256;segments=[]
        state=FrequencyState.incoming('.23','.002',2,degree=16)
        state.advance(arb(35)/16,observer=segments.append)
        for segment in segments:
            left=arb(segment['left']);right=arb(segment['right']);box=parse_acb_ball(segment['zeta'])
            for ws in ['.228','.23','.232']:
                w=acb(ws);meta=horizon_data([w],[2])[0]
                for r in [left,(left+right)/2,right]:
                    n,p=horizon_initial(meta,r-2);f=1-2/r;a=2*arb(27)/28/(1-4*acb(0,1)*w)
                    exact=(p-a*f*n)/f**2
                    self.assertTrue(box.overlaps(exact),(ws,r,box,exact))

    def test_horizon_segment_keeps_the_exact_regular_limit(self):
        from p5_frequency_profiles import near_horizon
        from p5_frequency_jost_taylor import horizon_coefficients
        from p5_real_integral_refinement import horizon_data,horizon_initial
        from p3_v9_overlap import parse_acb_ball
        ctx.prec=256
        h=near_horizon(arb('.15'),arb('.0021'),2,arb('.0168'))
        box=parse_acb_ball(h['zeta'])
        for ws in ['.1479','.15','.1521']:
            w=acb(ws);a=2*arb(27)/28/(1-4*acb(0,1)*w)
            cs,_,_,_=horizon_coefficients(w,2,160)
            self.assertTrue(box.overlaps(2*(2*cs[2]-a*cs[1])))
            for eps in [arb(1)/1024,arb(1)/16,arb(1)/8]:
                meta=horizon_data([w],[2])[0];n,p=horizon_initial(meta,eps);f=eps/(2+eps)
                self.assertTrue(box.overlaps((p-a*f*n)/f**2))


if __name__=='__main__':unittest.main()
