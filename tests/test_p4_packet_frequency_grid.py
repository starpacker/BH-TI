import unittest
import numpy as np
from scipy.integrate import simpson
from p4_packet_frequency_grid import grid,packets,child_grid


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

    def test_child_coefficients_have_fixed_mixed_factor_and_measure(self):
        t=np.linspace(-384,384,15361);case='packet_T2_generic';p=packets(case)
        rows=child_grid(case,9)
        self.assertEqual(len(rows),3*3*9)
        for k,(i,j) in enumerate(((1,2),(0,2),(0,1)),1):
            for offset in (-1/64,0.,1/64):
                selected=[r for r in rows if r['reference_slot']==k and r['offset']==offset]
                s=selected[0]['output_frequency']
                reference=2*simpson(p[i].news(t)*p[j].news(t)*np.exp(1j*s*t),x=t)
                value=2*sum(r['weight_re']+1j*r['weight_im'] for r in selected)
                self.assertLess(abs(value-reference),1e-7*abs(reference))

if __name__=='__main__':unittest.main()
