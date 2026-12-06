import unittest
class OutputPreflightTests(unittest.TestCase):
    def test_inventory_retains_all_variable_output_interactions(self):
        from p5_d2_output_preflight import channels
        c=channels();self.assertEqual(len(c),6)
        self.assertEqual({r['component'] for r in c},{'U1a','U1b','U2','V1a','V1b','V2'})
        self.assertEqual(sum(r['physical_polarization_weight']==1 for r in c),1)
        self.assertEqual(sum(r['ell1']==4 and r['ell2']==4 for r in c),2)
        for r in c:self.assertEqual(r['m1']+r['m2'],r['mout'])
    def test_no_pilot_is_a_packet_waveform_or_acceptance_claim(self):
        from p5_d2_output_preflight import scope
        c=scope();self.assertFalse(c['finite_packet_waveform_computed']);self.assertFalse(c['scientific_gate_awarded'])
if __name__=='__main__':unittest.main()
