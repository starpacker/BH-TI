import unittest
from flint import arb,ctx


class PacketInputModelTests(unittest.TestCase):
    def test_signed_cell_fourier_models_cover_independent_offcenter_evaluation(self):
        from p5_packet_input_models import fourier_model
        from p5_certified_packet_weights import input_fourier
        from p5_frequency_taylor_model import TM
        ctx.prec=384;x=TM.variable(0);y=TM.variable(1);step=arb.pi()/8
        for index in [-3,0,4]:
            tau=TM(index*step)+TM(step/2)*x+TM(step/2)*y
            model=fourier_model(tau,index)
            for xs,ys in [('-1','-1'),('-.4','.7'),('0','0'),('1','1')]:
                t=index*step+(arb(xs)+arb(ys))*step/2
                self.assertTrue(model.value(arb(xs),arb(ys)).real.overlaps(input_fourier(t)))
            self.assertLess(float(model.error),.001)


if __name__=='__main__':unittest.main()
