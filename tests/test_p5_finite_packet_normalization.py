import unittest
from flint import arb,ctx

class FinitePacketNormalizationTests(unittest.TestCase):
    def test_exact_compact_overlap_contains_independent_time_integral_on_B_inputs(self):
        import numpy as np
        from p4_packet_inputs import Packet
        from p5_finite_packet_normalization import compact_overlap
        from fractions import Fraction as F
        ctx.prec=256
        x,w=np.polynomial.legendre.leggauss(1024)
        for a,width,s in [('0.21',64,'0.800'),('0.23',96,'0.809'),('0.29',64,'0.818')]:
            carriers=[F(a),F(s)-F(a),-F(s)]
            Z,meta=compact_overlap(carriers,width)
            t=6*width*x;native=6*width*np.sum(w*np.prod([Packet(l,float(c),width).news(t) for l,c in zip([2,2,4],carriers)],axis=0))
            self.assertTrue(Z>0);self.assertLess(abs(native.imag),1e-12)
            self.assertLess(abs(float(Z.mid())-native.real),float(Z.rad())+1e-12)
            self.assertFalse(meta['uniform_inverse_response_prior'])

    def test_nonclosed_carrier_triple_cannot_use_the_closed_overlap_formula(self):
        from p5_finite_packet_normalization import compact_overlap
        with self.assertRaises(ValueError):compact_overlap(['.21','.60','-.80'],64)

    def test_unknown_measurement_error_cannot_be_assigned_zero(self):
        from p5_finite_packet_normalization import normalize_measurement
        from flint import acb
        with self.assertRaises(ValueError):normalize_measurement(acb(1),None,arb(2))
        r=normalize_measurement(acb(1),arb('.1'),arb('2','.01'))
        self.assertTrue(r.contains(4*arb.pi()*arb('1.1')/arb('1.99')))

if __name__=='__main__':unittest.main()
