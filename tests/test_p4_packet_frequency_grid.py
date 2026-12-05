import unittest
import numpy as np
from scipy.integrate import simpson
from p4_packet_frequency_grid import grid,packets


class PacketFrequencyGridTests(unittest.TestCase):
    def test_constant_kernel_matches_independent_time_product(self):
        t=np.linspace(-384,384,15361)
        for case in ('packet_T2_generic','packet_T1_cancellation'):
            p=packets(case);data=grid(case,9)
            reference=simpson(np.prod([x.news(t) for x in p],axis=0),x=t)
            value=sum(r['weight_re']+1j*r['weight_im'] for r in data)
            self.assertLess(abs(value-reference),1e-7*abs(reference))
            self.assertEqual(len(data),81)
            self.assertTrue(all(abs(r['omega1']+r['omega2']+r['omega3'])<1e-15 for r in data))

    def test_inputs_and_orders_bound(self):
        with self.assertRaises(ValueError):grid('held_out',9)
        with self.assertRaises(ValueError):grid('packet_T2_generic',4)
        self.assertTrue(all(r['omega1']>0 and r['omega2']>0 and r['omega3']<0 for r in grid('packet_T1_cancellation',17)))

if __name__=='__main__':unittest.main()
