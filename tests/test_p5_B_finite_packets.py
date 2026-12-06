import unittest
from p5_campaign import ROOT,load_registration

class BFinitePacketTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')

    def test_inventory_uses_all_frozen_parameters_nodes_and_both_bandwidths(self):
        from p5_B_finite_packets import packet_jobs
        jobs=packet_jobs(self.c)
        self.assertEqual(len(jobs),170)
        self.assertEqual({j['a'] for j in jobs},{'0.21','0.23','0.25','0.27','0.29'})
        self.assertEqual({j['width'] for j in jobs},{64,96})
        self.assertEqual({j['node_index'] for j in jobs},set(range(17)))
        self.assertTrue(all(.800<=float(j['s'])<=.818 for j in jobs))
        self.assertEqual({j['a'] for j in jobs if j['held_out']},{'0.23','0.27','0.29'})

    def test_native_profile_is_registered_B_real_hierarchy(self):
        from p5_B_finite_packets import packet_profile
        self.assertEqual([(packet_profile(self.c,n)['radius'],packet_profile(self.c,n)['order']) for n in ['coarse','medium','fine']],[(2000,8),(4000,12),(8000,16)])
        with self.assertRaises(ValueError):packet_profile(self.c,'tuned')

    def test_actual_s_node_lattice_matches_independently_computed_real_data(self):
        import csv
        from p5_B_finite_packets import packet_jobs
        rows=list(csv.DictReader((ROOT/'data/raw/p5/B/a0.23/real/R8000/attempt1/data_kernel.csv').open()))
        jobs=[j for j in packet_jobs(self.c) if j['a']=='0.23' and j['width']==64]
        self.assertEqual([float(j['s']) for j in jobs],[float(r['s']) for r in rows])

if __name__=='__main__':unittest.main()
