import unittest
from p5_campaign import ROOT,load_registration
from p5_absorption_batch import stationary_jobs

class StationaryInventoryTests(unittest.TestCase):
    def test_complete_registered_inventory_no_analytic_zero_dispatch(self):
        c=load_registration(ROOT,'129dd04e8d224dac4bb8b8831b17540f6f5eeb02')
        jobs=stationary_jobs(c)
        self.assertEqual(len(jobs),240)
        self.assertEqual(len(set(jobs)),240)
        self.assertEqual({p for _,p,_ in jobs},{'EEE','BBE','EBB','BEB'})
        for heldout in ['AH1','AH2','AH3']:
            self.assertEqual(sum(pair==heldout for pair,_,_ in jobs),20)
