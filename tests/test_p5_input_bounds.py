import unittest
from flint import arb,ctx
from p4_packet_inputs import Packet
from p5_input_bounds import normalization_interval,far_moment_bound,soft_moment_bound
class CompactInputBoundsTests(unittest.TestCase):
    def test_exact_normalization_encloses_existing_native_inputs(self):
        ctx.prec=256
        for width in [64,96]:
            for omega in ['0.15','0.18','0.23','0.25','0.35','0.41','0.64','0.70']:
                box=normalization_interval(omega,width)
                self.assertTrue(box.contains(arb(Packet(2,float(omega),width).A)))
                self.assertLess(float(box.rad()/box.mid()),1e-9)
    def test_unbounded_tail_bound_tightens_without_removing_physical_tail(self):
        ctx.prec=256
        a=far_moment_bound('0.64',64,'1.25',moment=0,power=1)
        b=far_moment_bound('0.64',64,'1.5',moment=0,power=1)
        self.assertTrue(b>0);self.assertTrue(a>b)
        self.assertTrue(soft_moment_bound('0.18',64,'0.005',moment=0,power=2)>0)
        with self.assertRaises(ValueError):far_moment_bound('0.64',64,'0.5')
