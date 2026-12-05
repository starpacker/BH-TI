import unittest
import numpy as np
from p5_response_packet import signed_packet,angular_response,spectral_response,inverse_quadrature
from p4_packet_inputs import Packet

class ResponseConvolutionTests(unittest.TestCase):
    def test_odd_m_reality_is_retained(self):
        w=np.linspace(-1,1,101)
        x=signed_packet(dict(width=64,modes=[[2,1,'0.18']],phases_pi=['0.25']),w,512)
        modes=[(l,m) for l in (2,4) for m in range(-l,l+1)]
        np.testing.assert_allclose(x[:,modes.index((2,-1))],-x[::-1,modes.index((2,1))].conj(),rtol=0,atol=1e-12)
        self.assertEqual(np.max(abs(x[len(w)//2])),0)
    def test_full_non_circular_convolution_matches_independent_tensor_quadrature(self):
        # Arithmetic fixture only; no GR reflection or scientific gate claim.
        rng=np.random.default_rng(4);x=rng.normal(size=(9,14))+1j*rng.normal(size=(9,14))
        w=np.arange(-4,5)*.1;t=np.array([-.7,.2,1.3])
        of,df=spectral_response(w,x)
        self.assertEqual(len(of),17)
        X=inverse_quadrature(w,x,t);Xd=inverse_quadrature(w,-1j*w[:,None]*x,t)
        D,_,_=angular_response(X,Xd,12,32)
        np.testing.assert_allclose(D,inverse_quadrature(of,df,t),rtol=2e-11,atol=2e-12)
