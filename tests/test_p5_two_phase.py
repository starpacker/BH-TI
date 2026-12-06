import unittest
from flint import arb,acb,ctx

class TwoPhaseTests(unittest.TestCase):
    def test_common_coefficient_error_vanishes_for_identical_phases(self):
        from p5_two_phase import difference
        ctx.prec=384
        c={k:dict(center_real='.3',center_imag='.2',radius_upper='.01') for k in ['f1','f2','f12','f122']}
        self.assertTrue(difference(c,arb(0),arb(0)).is_zero())
        self.assertLess(float(abs(difference(c,arb('1e-5'),arb(0))).upper()),1e-4)

    def test_shared_disk_difference_contains_actual_perturbed_coefficients(self):
        from p5_two_phase import difference
        ctx.prec=384
        c={k:dict(center_real='.3',center_imag='.2',radius_upper='.01') for k in ['f1','f2','f12','f122']}
        x=arb('.01');y=arb('-.003');v=difference(c,x,y);z=acb('.306','.206')
        exact=2*sum((z*((acb(0,1)*t).exp()-1) for t in [x,y,x-y,x-2*y]),acb(0)).real
        self.assertTrue(v.contains(exact))

    def test_registered_freeze_keeps_exact_root_and_midpoint_uncertainty_distinct(self):
        from p5_two_phase import build_freeze
        c=build_freeze()
        self.assertEqual(c['history_B']['Phi1_exact'],'pi/2048')
        self.assertGreater(arb(c['history_B']['Phi2_phase_radius_upper']),0)
        self.assertGreater(arb(c['history_B']['Phi1_phase_radius_upper']),0)
        self.assertEqual(len(c['history_B']['root_isolation_radius_exact_dyadic']),2)
        self.assertLess(arb(c['midpoint_absorption_difference_upper']),arb('1.4e-7'))
        self.assertTrue(c['exact_A3_equality_proved'])
        self.assertFalse(c['independent_waveform_confirmed'])
        self.assertFalse(c['scientific_gate_awarded'])

if __name__=='__main__':unittest.main()

class FrozenArtifactTests(unittest.TestCase):
    def test_checked_in_frozen_artifact_equals_verified_generator(self):
        import json
        from p5_campaign import ROOT
        from p5_two_phase import build_freeze
        self.assertEqual(json.loads((ROOT/'configs/p5_D2_frozen_histories.yaml').read_text()),build_freeze())
