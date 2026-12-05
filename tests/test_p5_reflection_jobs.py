import unittest
from decimal import Decimal
from p5_reflection_jobs import reflection_plan
from p5_campaign import ROOT,load_registration
class ReflectionJobTests(unittest.TestCase):
    def test_registered_grid_is_actual_positive_real_frequency_without_soft_call(self):
        p=reflection_plan('fine',0,100)
        self.assertEqual(p['frequencies'][0],'0.00125')
        self.assertEqual(p['frequencies'][-1],'0.12500')
        self.assertEqual(p['profile']['radius'],4000)
        self.assertTrue(all(Decimal(x)>0 for x in p['frequencies']))
        q=reflection_plan('midpoint',0,1)
        self.assertEqual(Decimal(q['frequencies'][0]),Decimal('0.000625'))
    def test_profile_and_complete_index_range_fail_closed(self):
        with self.assertRaises(ValueError):reflection_plan('toy',0,1)
        with self.assertRaises(ValueError):reflection_plan('fine',0,1201)
        with self.assertRaises(ValueError):reflection_plan('coarse',2,1)
    def test_actual_immutable_registration_agrees_with_every_grid_profile(self):
        c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
        for label in ['coarse','medium','fine','boundary','horizon_regulator','midpoint']:
            self.assertEqual(reflection_plan(label,0,1,c)['ells'],[2,4])
