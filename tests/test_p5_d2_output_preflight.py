import unittest
class OutputPreflightTests(unittest.TestCase):
    def test_inventory_retains_all_variable_output_interactions(self):
        from p5_d2_output_preflight import channels
        c=channels();self.assertEqual(len(c),6)
        self.assertEqual({r['component'] for r in c},{'U1a','U1b','U2','V1a','V1b','V2'})
        self.assertEqual(sum(r['physical_polarization_weight']==1 for r in c),1)
        self.assertEqual(sum(r['ell1']==4 and r['ell2']==4 for r in c),2)
        for r in c:self.assertEqual(r['m1']+r['m2'],r['mout'])
    def test_packet_projection_measure_matches_time_domain_parseval(self):
        import numpy as np
        from p5_d2_output_preflight import main_packet_grid
        from p4_packet_inputs import Packet
        rows=main_packet_grid();self.assertEqual(len(rows),24**2)
        value=sum(complex(r['pairing_weight_re'],r['pairing_weight_im']) for r in rows)
        x,w=np.polynomial.legendre.leggauss(2048);t=576*x
        a,b,q=[Packet(l,f,96) for l,f in [(2,-.15),(4,.50),(4,.35)]]
        direct=576*np.sum(w*a.news(t)*b.news(t)*q.news(t).conjugate())
        self.assertLess(abs(value-direct),1e-5*abs(direct))
        self.assertTrue(all(float(r['omega1'])+float(r['omega2'])>.2 for r in rows))

    def test_packet_levels_use_frozen_quadrature_inventory(self):
        from p5_d2_output_preflight import main_packet_grid
        self.assertEqual(len(main_packet_grid('medium')),32**2)
        with self.assertRaises(ValueError):main_packet_grid('unregistered')

    def test_projection_configuration_drift_is_rejected(self):
        from unittest.mock import patch
        import p5_d2_output_preflight as p
        spec=dict(p.projection_spec());spec['carrier_exact']='0.36'
        with patch.object(p,'projection_spec',return_value=spec):
            with self.assertRaises(ValueError):p.main_packet_grid()

    def test_boundary_control_changes_native_profile_but_keeps_fine_packet_grid(self):
        from p5_d2_output_preflight import packet_quadrature_level
        self.assertEqual(packet_quadrature_level('boundary'),2)
        self.assertEqual(packet_quadrature_level('horizon_regulator'),2)
        self.assertEqual(packet_quadrature_level('coarse'),0)
        with self.assertRaises(ValueError):packet_quadrature_level('unregistered')

    def test_no_pilot_is_a_packet_waveform_or_acceptance_claim(self):
        from p5_d2_output_preflight import scope
        c=scope();self.assertFalse(c['finite_packet_waveform_computed']);self.assertFalse(c['scientific_gate_awarded'])
if __name__=='__main__':unittest.main()
