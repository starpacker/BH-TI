"""Physical convention tests; these are not independent GR benchmarks."""
import unittest
import importlib.util
import math
from pathlib import Path
import numpy as np

P=Path(__file__).resolve().parents[1]/'src/p4_physical.py'

class PhysicalMaps(unittest.TestCase):
    def setUp(self):
        self.assertTrue(P.exists(), 'Phase4 physical production map missing')
        spec=importlib.util.spec_from_file_location('p4_physical',P)
        self.m=importlib.util.module_from_spec(spec);spec.loader.exec_module(self.m)

    def test_axial_map_from_tensor_rotation(self):
        # Fixed orientation epsilon_theta,phi=+1, T_B=epsilon T_E.
        E=np.array([[.7+.2j,.3-.1j],[.3-.1j,-.7-.2j]])
        eps=np.array([[0,1],[-1,0]])
        mb=np.array([1,-1j])/math.sqrt(2)
        self.assertAlmostEqual(abs(mb@(eps@E)@mb-1j*(mb@E@mb)),0)
        w=.35; A=.4+.2j; g=math.sqrt(12)
        self.assertAlmostEqual(abs(self.m.master_to_news('B',2,w,'in')*A-(-1j*w*g*A)),0)
        self.assertAlmostEqual(abs(self.m.master_to_news('B',2,w,'out')*A-(1j*w*g*A)),0)
        self.assertAlmostEqual(abs(self.m.physical_reflection('B',A,2)-(-A/2)),0)

    def test_signed_master_reality(self):
        for p in ('E','B'):
            for d in ('in','out'):
                self.assertEqual(self.m.master_to_news(p,4,-.4,d),self.m.master_to_news(p,4,.4,d).conjugate())

    def test_mixed_conversion_against_direct_physical_tones(self):
        # Construct a physical two-tone experiment from master amplitudes,
        # rather than comparing two copies of the conversion formula.
        w1,w2=.25,.35; w=w1+w2
        for p1,p2,po in [('E','E','E'),('E','B','B'),('B','B','E')]:
            A1=.3+.4j; A2=-.2+.1j; Aout=.7-.2j
            f=lambda p,d: 1 if p=='E' else (1 if d=='in' else -1)
            g=lambda l: math.sqrt(math.factorial(l+2)/(2*math.factorial(l-2)))
            n1=-1j*w1*g(2)*f(p1,'in')*A1
            n2=-1j*w2*g(2)*f(p2,'in')*A2
            no=-1j*w*g(4)*f(po,'out')*Aout
            phase=lambda p,d: 1 if p=='E' else (1j if d=='in' else -1j)
            astrain=lambda p,l,d,A: g(l)/math.sqrt(2)*phase(p,d)*A
            Q=astrain(po,4,'out',Aout)/(astrain(p1,2,'in',A1)*astrain(p2,2,'in',A2))
            B=self.m.strain_q_to_news_b(Q,w1,w2,(p1,p2,po))
            self.assertAlmostEqual(abs(2*B*n1*n2-no),0,places=12)

    def test_all_three_cyclic_terms_and_angular_sign(self):
        B=[1+2j,3-1j,-2+.4j]; R=[.2+.1j,-.3+.5j,.8-.2j]
        c,k=self.m.cyclic_kernel(B,R,[1,-2,1])
        expected=[R[0]*B[0],-R[1]*B[1],R[2]*B[2]]
        self.assertEqual(c,expected); self.assertEqual(k,sum(expected))
        with self.assertRaises(ValueError):self.m.cyclic_kernel(B[:2],R,[1,-2,1])

    def test_heldout_and_invalid_input_guard(self):
        for a in ('.23','.27','.29','0.230000'):
            with self.assertRaises(ValueError):self.m.require_development_a(a)
        for a in ('.21','.25'):self.m.require_development_a(a)
        with self.assertRaises(ValueError):self.m.master_to_news('X',2,.2,'in')
        with self.assertRaises(ValueError):self.m.master_to_news('B',2,.2,'side')
        with self.assertRaises(ValueError):self.m.strain_q_to_news_b(1,.2,-.2,('E','E','E'))

if __name__=='__main__':unittest.main()
